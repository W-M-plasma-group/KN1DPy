from dataclasses import dataclass
import warnings

import numpy as np

from .common import constants as CONST
from .distribution_integration import (
    integrate_distribution_moments,
    pchip_nonnegative_second_moment_lower_bounds,
    validate_distribution_integration_method,
)
from .make_dvr_dvx import VSpace_Differentials


class PchipCompensationError(RuntimeError):
    """Raised when PCHIP compensation cannot attain the requested moments."""

    def __init__(
        self, message, *, iterations=None, pchip_reconstructions=None,
        forward_jacobians=0, central_jacobians=0,
        jacobian_residual_evaluations=0, line_search_evaluations=0,
        jacobian_fallbacks=0,
    ):
        super().__init__(message)
        self.iterations = iterations
        self.pchip_reconstructions = pchip_reconstructions
        self.forward_jacobians = forward_jacobians
        self.central_jacobians = central_jacobians
        self.jacobian_residual_evaluations = jacobian_residual_evaluations
        self.line_search_evaluations = line_search_evaluations
        self.jacobian_fallbacks = jacobian_fallbacks


@dataclass(frozen=True)
class PchipCompensationDiagnostics:
    iterations: int
    pchip_reconstructions: int
    center_seed_scale: float
    normalization_factor: float
    normalized_velocity_residual: float
    normalized_energy_residual: float
    used_center_seed: bool
    alpha: float = 0.0
    beta: float = 0.0
    forward_jacobians: int = 0
    central_jacobians: int = 0
    jacobian_residual_evaluations: int = 0
    line_search_evaluations: int = 0
    jacobian_fallbacks: int = 0


class PchipMaxwellianCache:
    """Simulation-owned cache of successful PCHIP Maxwellian solutions."""

    def __init__(self):
        self._solutions = {}
        self._corrections = {}
        self.cache_hits = 0
        self.compensation_calls = 0
        self.newton_iterations = 0
        self.pchip_reconstructions = 0
        self.forward_jacobians = 0
        self.central_jacobians = 0
        self.jacobian_residual_evaluations = 0
        self.line_search_evaluations = 0
        self.jacobian_fallbacks = 0

    @staticmethod
    def _array_key(values):
        array = np.ascontiguousarray(values)
        return array.shape, array.dtype.str, array.tobytes()

    @classmethod
    def grid_key(cls, vr, vx, vdiff):
        return tuple(cls._array_key(values) for values in (
            vr, vx, vdiff.vr_left_bound, vdiff.vr_right_bound,
            vdiff.vx_left_bound, vdiff.vx_right_bound,
        ))

    def solution_key(self, temperature, drift, mu, mol, tnorm, grid_key):
        return (float(temperature), float(drift), int(mu), int(mol), float(tnorm), grid_key)

    def get_solution(self, key):
        distribution = self._solutions.get(key)
        if distribution is None:
            return None
        self.cache_hits += 1
        return distribution.copy()

    def store_solution(self, key, distribution):
        self._solutions[key] = np.array(distribution, dtype=float, copy=True)

    def correction_key(self, context, spatial_index, mu, mol, tnorm, grid_key):
        return (context, int(spatial_index), int(mu), int(mol), float(tnorm), grid_key)

    def get_correction(self, key):
        return self._corrections.get(key)

    def store_correction(self, key, alpha, beta):
        self._corrections[key] = (float(alpha), float(beta))

    def record_compensation(self, iterations, reconstructions, diagnostics=None):
        self.compensation_calls += 1
        self.newton_iterations += int(iterations or 0)
        self.pchip_reconstructions += int(reconstructions or 0)
        if diagnostics is not None:
            self.forward_jacobians += int(diagnostics.forward_jacobians or 0)
            self.central_jacobians += int(diagnostics.central_jacobians or 0)
            self.jacobian_residual_evaluations += int(
                diagnostics.jacobian_residual_evaluations or 0
            )
            self.line_search_evaluations += int(
                diagnostics.line_search_evaluations or 0
            )
            self.jacobian_fallbacks += int(diagnostics.jacobian_fallbacks or 0)

    def info(self):
        return {
            "cache_hits": self.cache_hits,
            "compensation_calls": self.compensation_calls,
            "newton_iterations": self.newton_iterations,
            "pchip_reconstructions": self.pchip_reconstructions,
            "forward_jacobians": self.forward_jacobians,
            "central_jacobians": self.central_jacobians,
            "jacobian_residual_evaluations": self.jacobian_residual_evaluations,
            "line_search_evaluations": self.line_search_evaluations,
            "jacobian_fallbacks": self.jacobian_fallbacks,
            "stored_solutions": len(self._solutions),
            "stored_corrections": len(self._corrections),
        }


def _positivity_scale(weighted_dist, correction):
    nonzero = np.nonzero(weighted_dist)
    if nonzero[0].size == 0:
        return 1.0

    ratios = -correction[nonzero] / weighted_dist[nonzero]
    if not np.all(np.isfinite(ratios)):
        raise FloatingPointError("Nonfinite positivity-limiter ratio")

    max_ratio = np.max(ratios)
    if max_ratio <= 1.0:
        return 1.0
    return 1.0 / max_ratio


def compensate_distribution(f_slice, vdiff, vr, vx, vth, target_vx, target_energy, nb = 1, assume_pos = True):
    '''
    Custom Compensation scheme to give a distribution desired moments. Performs on one slice of the distribution.

    Parameters
    ----------
        f_slice : ndarray
            Slice of distribution fucntion
        vdiff : VSpace_Differentials
            Velocity space differentials for distribution function
        vr : ndarray
            Radial Velocities
        vx : ndarray
            Axial Velocities
        vth : ndarray
            Thermal Velocities
        target_vx : ndarray
            Target vx moment for distribution slice
        target_energy : ndarray
            Target energy moment for distribution slice
        nb : ndarray
            Density factor (Used in interp_fvrvxx)
        assume_pos : bool
            Sets whether the function assumes the distribution is positive
            Defaults to (True)

    Returns
    -------
        f_slice : ndarray
            Adjusted distribution function
        s : float
            Correction scalar (Used in interp_fvrvxx)

    Notes
    -----
        Moment residuals within a floating-point accumulation bound leave the
        input distribution unchanged. The bound uses gamma_n = n*eps/(1-n*eps),
        where n is the number of velocity-space terms plus the moment arithmetic,
        scaled by the absolute moment contributions and the target/current moments.
    '''

    #NOTE Get nb name checked

    vth_diffs = np.zeros((vr.size, vx.size, 2), float)
    vrvx_diffs = np.zeros((vr.size, vx.size, 2), float)
    sign = [1,-1]

    # Compute present moments of Maxwell, WxMax, and EMax (x_moment, energy_moment)
    compensation_moments = integrate_distribution_moments(
        f_slice,
        vr,
        vx,
        ("axial_flux", "total_random_energy"),
        vdiff=vdiff,
        reference_velocity=0.0,
    )
    vx_moment = vth*compensation_moments["axial_flux"] / nb
    energy_moment = (vth**2)*compensation_moments["total_random_energy"] / nb

    eps = np.finfo(float).eps
    operation_count = f_slice.size + 4
    operation_product = operation_count * eps
    roundoff_factor = operation_product / (1.0 - operation_product)
    vx_contributions = (
        vdiff.dvr_vol[:, np.newaxis]
        * f_slice
        * (vx * vdiff.dvx)[np.newaxis, :]
    )
    energy_contributions = (
        vdiff.dvr_vol[:, np.newaxis]
        * f_slice
        * vdiff.vmag_squared
        * vdiff.dvx[np.newaxis, :]
    )
    vx_scale = abs(vth / nb) * np.sum(np.abs(vx_contributions))
    energy_scale = abs(vth**2 / nb) * np.sum(np.abs(energy_contributions))
    vx_tolerance = roundoff_factor * max(
        abs(vx_moment), abs(target_vx), vx_scale
    )
    energy_tolerance = roundoff_factor * max(
        abs(energy_moment), abs(target_energy), energy_scale
    )
    if (
        np.isfinite(vx_moment)
        and np.isfinite(energy_moment)
        and np.isfinite(target_vx)
        and np.isfinite(target_energy)
        and np.isfinite(vx_tolerance)
        and np.isfinite(energy_tolerance)
        and abs(target_vx - vx_moment) <= vx_tolerance
        and abs(target_energy - energy_moment) <= energy_tolerance
    ):
        return f_slice.copy(), 1.0

    # Compute weighted function from distribution, padded with zeros
    weighted_dist = np.zeros((vr.size+2, vx.size+2), dtype=np.float64) #NOTE Check with someone if this name is accurate

    #Shorthand slices for center of padded distribution
    vr_center = slice(1, vr.size+1)
    vx_center = slice(1, vx.size+1)

    weighted_dist[vr_center, vx_center] = f_slice*vdiff.volume / nb

    # Used for interp_fvrvxx
    # Run additional correction if the distribution is not assumed to be positive
    allow_neg = False
    if not assume_pos:
        cutoff = 1.0e-6*np.max(weighted_dist)
        ii = np.where((abs(weighted_dist) < cutoff) & (abs(weighted_dist) > 0))
        if ii[0].size > 0:
            weighted_dist[ii] = 0.0

        if max(weighted_dist[2,:]) <= 0:
            allow_neg = True

    vx_dist = weighted_dist*vdiff.vx_dvx
    vr_dist = weighted_dist*vdiff.vr_dvr
    vth_dist = weighted_dist*vdiff.vth_dvx

    # Compute Ap, Am, Bp, and Bm (0=p 1=m)

    diff_padded = np.roll(vth_dist, shift=1, axis=1) - vth_dist
    vth_diffs[:,:,0]   = np.copy(diff_padded[vr_center, vx_center])

    diff_padded = -np.roll(vth_dist, shift=-1, axis=1) + vth_dist
    vth_diffs[:,:,1]   = np.copy(diff_padded[vr_center, vx_center])

    # Indices for pos/neg vx values
    pos_start = vdiff.vx_pos_start  # First positive vx index
    pos_end   = vdiff.vx_pos_end    # Last positive vx index
    neg_start = vdiff.vx_neg_start  # First negative vx index
    neg_end   = vdiff.vx_neg_end    # Last negative vx index

    vrvx_diffs[:, pos_start+1:pos_end+1, 0] =  vx_dist[vr_center, pos_start+1:pos_end+1] - vx_dist[vr_center, pos_start+2:pos_end+2]
    vrvx_diffs[:, pos_start, 0]             = -vx_dist[vr_center, pos_start+1]
    vrvx_diffs[:, neg_end, 0]               =  vx_dist[vr_center, neg_end+1]
    vrvx_diffs[:, neg_start:neg_end, 0]     = -vx_dist[vr_center, neg_start+2:neg_end+2] + vx_dist[vr_center, neg_start+1:neg_end+1]
    vrvx_diffs[:,:,0]                      +=  vr_dist[0:vr.size, vx_center]             - vr_dist[vr_center, vx_center     ]

    vrvx_diffs[:, pos_start+1:pos_end+1, 1] = -vx_dist[vr_center, pos_start+3:pos_end+3] + vx_dist[vr_center, pos_start+2:pos_end+2]
    vrvx_diffs[:, pos_start, 1]             = -vx_dist[vr_center, pos_start+2]
    vrvx_diffs[:, neg_end, 1]               =  vx_dist[vr_center, neg_end]
    vrvx_diffs[:, neg_start:neg_end, 1]     =  vx_dist[vr_center, neg_start:neg_end]     - vx_dist[vr_center, neg_start+1:neg_end+1]
    vrvx_diffs[1:vr.size, :, 1]            +=  vr_dist[2:vr.size+1, vx_center]           - vr_dist[3:vr.size+2, vx_center]
    vrvx_diffs[0,:,1]                      -=  vr_dist[2, vx_center]

    #   If negative values for weighted distribution must be allowed, then add postive particles to i=0 and negative particles to i=1 (beta is negative here)
    if allow_neg:
        vrvx_diffs[0,:,1] = vrvx_diffs[0,:,1] - vr_dist[1,vx_center]
        vrvx_diffs[1,:,1] = vrvx_diffs[1,:,1] + vr_dist[1,vx_center]

    # Remove padded zeros in weighted distribution
    weighted_dist = weighted_dist[vr_center,vx_center]

    # Cycle through 4 possibilies of sign(a_Max),sign(b_Max)
    TB1 = np.zeros(2, float)
    TB2 = np.zeros(2, float)

    for ia in range(2):

        # Compute TA1, TA2
        TA1 = vth*np.sum(np.matmul(vth_diffs[:,:,ia], vx))
        TA2 = (vth**2)*np.sum(vdiff.vmag_squared*vth_diffs[:,:,ia])

        for ib in range(2):

            # Compute TB1, TB2
            if TB1[ib] == 0:
                TB1[ib] = vth*np.sum(np.matmul(vrvx_diffs[:,:,ib], vx))

            if TB2[ib] == 0:
                TB2[ib] = (vth**2)*np.sum(vdiff.vmag_squared*vrvx_diffs[:,:,ib])

            denom = TA2*TB1[ib] - TA1*TB2[ib]

            vrvx_scalar = 0
            vth_scalar = 0
            if (denom != 0) and (TA1 != 0):
                vrvx_scalar = (TA2*(target_vx - vx_moment) - TA1*(target_energy - energy_moment)) / denom
                vth_scalar = (target_vx - vx_moment - TB1[ib]*vrvx_scalar) / TA1

            do_break = (vth_scalar*sign[ia] > 0) and (vrvx_scalar*sign[ib] > 0)
            if do_break:
                break
        if do_break:
            break

    correction = vth_diffs[:,:,ia]*vth_scalar + vrvx_diffs[:,:,ib]*vrvx_scalar

    # Additional stuff for interp_fvrvxx
    s = 1
    if (not assume_pos) and (not allow_neg):
        s = _positivity_scale(weighted_dist, correction)

    f_slice = nb*(weighted_dist + s*correction) / vdiff.volume

    return f_slice, s


def compensate_distribution_pchip(
    f_slice,
    vdiff,
    vr,
    vx,
    vth,
    mass,
    target_density,
    target_momentum,
    target_kinetic_energy,
    *,
    max_iterations=30,
    tolerance=1.0e-10,
    finite_difference_step=1.0e-4,
    use_center_seed=False,
    maxwellian_parameters=None,
    initial_maxwellian_correction=None,
):
    """Compensate a sampled distribution against PCHIP full-space moments.

    The returned distribution has the requested physical density, axial
    momentum, and total kinetic-energy density under PCHIP integration.
    Subsequent exponential velocity-space tilts are solved using finite
    differences of the nonlinear PCHIP moments. Positive uniform scaling sets
    the final density without changing normalized moments. The optional
    ``use_center_seed`` switch is retained for controlled comparison; it is
    disabled by default because grid-refinement tests found no general benefit.
    When ``maxwellian_parameters=(a, u)`` is supplied, trial distributions are
    regenerated as floored analytical Maxwellians instead of tilting the sampled
    input, which is needed to keep an artificial tail floor out of the shape fit.
    ``initial_maxwellian_correction`` may supply a previous successful ``(alpha,
    beta)`` correction for a changed target Maxwellian.

    Returns ``(distribution, diagnostics)``. Failure to converge or a
    singular nonlinear response raises :class:`PchipCompensationError`.
    """
    distribution = np.asarray(f_slice, dtype=float)
    vr = np.asarray(vr, dtype=float)
    vx = np.asarray(vx, dtype=float)
    scalars = (
        vth,
        mass,
        target_density,
        target_momentum,
        target_kinetic_energy,
        tolerance,
        finite_difference_step,
    )
    if distribution.shape != (vr.size, vx.size):
        raise ValueError("Distribution shape must match the velocity grids")
    if not np.all(np.isfinite(distribution)):
        raise ValueError("Distribution samples must be finite")
    if not np.all(np.isfinite(scalars)):
        raise ValueError("Compensation inputs must be finite")
    if vth <= 0.0 or mass <= 0.0:
        raise ValueError("vth and mass must be positive")
    if target_density < 0.0 or target_kinetic_energy < 0.0:
        raise ValueError("Target density and kinetic energy must be nonnegative")
    nonnegative_input = bool(np.all(distribution >= 0.0))
    def density_within_tolerance(density):
        if not np.isfinite(density):
            return False
        scale = max(abs(target_density), abs(float(density)))
        if scale == 0.0:
            return True
        return abs(float(density) - target_density) <= tolerance * scale

    if maxwellian_parameters is not None:
        if len(maxwellian_parameters) != 2:
            raise ValueError("maxwellian_parameters must contain (a, u)")
        maxwellian_a, maxwellian_u = map(float, maxwellian_parameters)
        if (not np.isfinite(maxwellian_a) or maxwellian_a <= 0.0
                or not np.isfinite(maxwellian_u)):
            raise ValueError("Maxwellian parameters must be finite with a > 0")
    else:
        maxwellian_a = maxwellian_u = None
    if initial_maxwellian_correction is not None:
        if maxwellian_parameters is None or len(initial_maxwellian_correction) != 2:
            raise ValueError(
                "initial_maxwellian_correction requires maxwellian_parameters and (alpha, beta)"
            )
        initial_maxwellian_correction = tuple(
            float(value) for value in initial_maxwellian_correction
        )
        if not np.all(np.isfinite(initial_maxwellian_correction)):
            raise ValueError("Initial Maxwellian correction must be finite")
        if maxwellian_a - initial_maxwellian_correction[1] <= 0.0:
            raise PchipCompensationError(
                "Initial Maxwellian correction is inadmissible because a_new <= 0"
            )
    if max_iterations < 0 or tolerance <= 0.0 or finite_difference_step <= 0.0:
        raise ValueError(
            "Iteration limit must be nonnegative and solver tolerances positive"
        )

    if target_density == 0.0:
        if target_momentum != 0.0 or target_kinetic_energy != 0.0:
            raise ValueError("Zero target density requires zero momentum and energy")
        return np.zeros_like(distribution), PchipCompensationDiagnostics(
            iterations=0,
            pchip_reconstructions=0,
            center_seed_scale=1.0,
            normalization_factor=0.0,
            normalized_velocity_residual=0.0,
            normalized_energy_residual=0.0,
            used_center_seed=False,
        )

    bulk_velocity = target_momentum / target_density / mass
    minimum_energy = 0.5 * target_momentum * bulk_velocity
    if not np.isfinite(bulk_velocity) or not np.isfinite(minimum_energy):
        raise ValueError("Derived bulk-flow energy is nonfinite")
    energy_roundoff = 64.0 * np.finfo(float).eps * max(
        target_kinetic_energy, minimum_energy, np.finfo(float).tiny
    )
    if (
        nonnegative_input
        and target_kinetic_energy + energy_roundoff < minimum_energy
    ):
        raise ValueError(
            "Target kinetic energy is below the bulk-flow energy implied by "
            "the target density and momentum"
        )

    target_velocity = target_momentum / (mass * target_density * vth)
    target_second_moment = (
        2.0 * target_kinetic_energy / (mass * target_density * vth**2)
    )
    if not np.isfinite(target_velocity) or not np.isfinite(target_second_moment):
        raise ValueError("Derived target moments are nonfinite")
    if nonnegative_input:
        moment_bounds = pchip_nonnegative_second_moment_lower_bounds(
            vr, vx, vdiff, target_velocity
        )
        if moment_bounds is None:
            raise PchipCompensationError(
                "Target axial mean is outside the nonnegative PCHIP "
                "quadrature support",
                iterations=0,
                pchip_reconstructions=0,
            )
        axial_bound, radial_bound = moment_bounds
        second_moment_bound = axial_bound + radial_bound
        bound_roundoff = 64.0 * np.finfo(float).eps * max(
            target_second_moment,
            second_moment_bound,
            np.finfo(float).tiny,
        )
        if target_second_moment + bound_roundoff < second_moment_bound:
            raise PchipCompensationError(
                "Target total second moment is below the nonnegative PCHIP "
                "grid lower bound "
                f"(target={target_second_moment:.17g}, "
                f"axial_bound={axial_bound:.17g}, "
                f"radial_bound={radial_bound:.17g})",
                iterations=0,
                pchip_reconstructions=0,
            )

    velocity_feature = np.broadcast_to(vx, distribution.shape)
    energy_feature = np.asarray(vdiff.vmag_squared, dtype=float)

    thermal_scale = np.sqrt(
        max(target_second_moment - target_velocity**2, 0.0) / 3.0
    )
    velocity_scale = max(
        abs(target_velocity), thermal_scale, np.finfo(float).tiny
    )
    energy_scale = max(
        abs(target_second_moment), velocity_scale**2, np.finfo(float).tiny
    )
    reconstruction_count = 0

    def evaluate_candidate(candidate):
        nonlocal reconstruction_count
        moments = integrate_distribution_moments(
            candidate,
            vr,
            vx,
            ("density", "axial_flux", "total_random_energy"),
            vdiff=vdiff,
            method="pchip",
            reference_velocity=0.0,
        )
        reconstruction_count += 1
        density = moments["density"]
        if not np.isfinite(density) or density <= 0.0:
            raise PchipCompensationError(
                "PCHIP candidate has nonpositive or nonfinite density"
            )
        residual = np.array(
            (
                (moments["axial_flux"] / density - target_velocity)
                / velocity_scale,
                (
                    moments["total_random_energy"] / density
                    - target_second_moment
                )
                / energy_scale,
            ),
            dtype=float,
        )
        if not np.all(np.isfinite(residual)):
            raise PchipCompensationError("PCHIP residual is nonfinite")
        return moments, residual

    center_seed_scale = 1.0
    if use_center_seed:
        center_density = integrate_distribution_moments(
            distribution,
            vr,
            vx,
            ("density",),
            vdiff=vdiff,
        )["density"]
        if not np.isfinite(center_density) or center_density <= 0.0:
            raise ValueError("Input distribution must have positive center density")

        density_scale = target_density / center_density
        if not np.isfinite(density_scale):
            raise ValueError("Input-to-target density scale is nonfinite")
        center_normalized = distribution * density_scale
        if not np.all(np.isfinite(center_normalized)):
            raise ValueError("Density-normalized input contains nonfinite samples")
        base_distribution, center_seed_scale = compensate_distribution(
            center_normalized,
            vdiff,
            vr,
            vx,
            vth,
            target_velocity * vth,
            target_second_moment * vth**2,
            nb=target_density,
            assume_pos=False,
        )
        if nonnegative_input and np.any(base_distribution < 0.0):
            delta = base_distribution - center_normalized
            decreasing = delta < 0.0
            if not np.any(decreasing):
                raise PchipCompensationError(
                    "Could not identify a positivity-preserving center seed"
                )
            if np.any(center_normalized[decreasing] == 0.0):
                positivity_fraction = 0.0
            else:
                positivity_fraction = min(
                    1.0,
                    float(np.min(
                        center_normalized[decreasing] / -delta[decreasing]
                    )),
                )
            positivity_fraction *= 1.0 - 32.0 * np.finfo(float).eps
            base_distribution = (
                center_normalized + max(0.0, positivity_fraction) * delta
            )
        if nonnegative_input and np.any(base_distribution < 0.0):
            raise PchipCompensationError("Center seed violated input positivity")
        if not np.all(np.isfinite(base_distribution)):
            raise PchipCompensationError("Center seed contains nonfinite samples")
    else:
        base_distribution = distribution.copy()

    support = base_distribution != 0.0
    if not np.any(support):
        raise ValueError("Input distribution has no nonzero support")

    class _InadmissibleMaxwellianTrial(Exception):
        pass

    def distribution_at(parameters):
        if maxwellian_parameters is not None:
            a_new = maxwellian_a - parameters[1]
            if not np.isfinite(a_new) or a_new <= 0.0:
                raise _InadmissibleMaxwellianTrial
            u_new = (2.0 * maxwellian_a * maxwellian_u + parameters[0]) / (2.0 * a_new)
            if not np.isfinite(u_new):
                raise _InadmissibleMaxwellianTrial
            arg = -a_new * (
                vr[:, None] ** 2 + (vx[None, :] - u_new) ** 2
            )
            arg = np.where((arg > -80.0) & (arg < 0.0), arg, -80.0)
            return np.exp(arg)

        log_weight = (
            parameters[0] * velocity_feature[support]
            + parameters[1] * energy_feature[support]
        )
        if not np.all(np.isfinite(log_weight)):
            raise PchipCompensationError("Nonfinite PCHIP compensation step")
        shift = float(np.max(log_weight))
        candidate = np.zeros_like(base_distribution)
        with np.errstate(under="ignore", over="raise", invalid="raise"):
            candidate[support] = base_distribution[support] * np.exp(
                log_weight - shift
            )
        return candidate

    def evaluate(parameters):
        candidate = distribution_at(parameters)
        moments, residual = evaluate_candidate(candidate)
        return candidate, moments, residual

    solver_counts = {
        "forward_jacobians": 0,
        "central_jacobians": 0,
        "jacobian_residual_evaluations": 0,
        "line_search_evaluations": 0,
        "jacobian_fallbacks": 0,
    }

    def solver_error(message, iterations):
        return PchipCompensationError(
            message,
            iterations=iterations,
            pchip_reconstructions=reconstruction_count,
            **solver_counts,
        )

    def build_jacobian(parameters, residual, forward):
        count_name = "forward_jacobians" if forward else "central_jacobians"
        solver_counts[count_name] += 1
        jacobian = np.empty((2, 2), dtype=float)
        offset = np.zeros(2, dtype=float)
        for column in range(2):
            offset.fill(0.0)
            offset[column] = finite_difference_step
            plus_parameters = parameters + offset
            try:
                if plus_parameters[column] == parameters[column]:
                    raise _InadmissibleMaxwellianTrial
                _, _, residual_plus = evaluate(plus_parameters)
                solver_counts["jacobian_residual_evaluations"] += 1
            except _InadmissibleMaxwellianTrial:
                residual_plus = None
            if forward:
                if residual_plus is not None:
                    jacobian[:, column] = (
                        residual_plus - residual
                    ) / finite_difference_step
                    continue
                minus_parameters = parameters - offset
                try:
                    if minus_parameters[column] == parameters[column]:
                        raise _InadmissibleMaxwellianTrial
                    _, _, residual_minus = evaluate(minus_parameters)
                    solver_counts["jacobian_residual_evaluations"] += 1
                except _InadmissibleMaxwellianTrial:
                    raise solver_error(
                        "PCHIP compensation has no representable finite-difference trial",
                        iterations,
                    )
                jacobian[:, column] = (residual - residual_minus) / finite_difference_step
                continue

            minus_parameters = parameters - offset
            try:
                if minus_parameters[column] == parameters[column]:
                    raise _InadmissibleMaxwellianTrial
                _, _, residual_minus = evaluate(minus_parameters)
                solver_counts["jacobian_residual_evaluations"] += 1
            except _InadmissibleMaxwellianTrial:
                residual_minus = None
            if residual_plus is not None and residual_minus is not None:
                jacobian[:, column] = (
                    residual_plus - residual_minus
                ) / (2.0 * finite_difference_step)
            elif residual_plus is not None:
                jacobian[:, column] = (
                    residual_plus - residual
                ) / finite_difference_step
            elif residual_minus is not None:
                jacobian[:, column] = (
                    residual - residual_minus
                ) / finite_difference_step
            else:
                raise solver_error(
                    "PCHIP compensation has no admissible finite-difference trial",
                    iterations,
                )
        return jacobian

    def solve_update(jacobian):
        try:
            condition = np.linalg.cond(jacobian)
        except np.linalg.LinAlgError:
            return None
        if not np.isfinite(condition) or condition > 1.0e12:
            return None
        try:
            update = np.linalg.solve(jacobian, -residual)
        except np.linalg.LinAlgError:
            return None
        return update if np.all(np.isfinite(update)) else None

    def search_line(parameters, update, current_norm):
        for backtrack in range(21):
            fraction = 0.5**backtrack
            trial_parameters = parameters + fraction * update
            if np.array_equal(trial_parameters, parameters):
                continue
            solver_counts["line_search_evaluations"] += 1
            try:
                trial_distribution, trial_moments, trial_residual = evaluate(
                    trial_parameters
                )
            except _InadmissibleMaxwellianTrial:
                continue
            if np.linalg.norm(trial_residual, ord=np.inf) < current_norm:
                return trial_parameters, trial_distribution, trial_moments, trial_residual
        return None

    if initial_maxwellian_correction is not None:
        parameters = np.asarray(initial_maxwellian_correction, dtype=float)
        try:
            current_distribution, current_moments, residual = evaluate(parameters)
        except _InadmissibleMaxwellianTrial as error:
            raise PchipCompensationError(
                "Initial Maxwellian correction is inadmissible",
                iterations=0,
                pchip_reconstructions=reconstruction_count,
            ) from error
        density_matches = density_within_tolerance(
            current_moments["density"]
        )
        residual_norm = float(np.linalg.norm(residual, ord=np.inf))
        if density_matches and residual_norm <= tolerance:
            return current_distribution, PchipCompensationDiagnostics(
                iterations=0,
                pchip_reconstructions=reconstruction_count,
                center_seed_scale=1.0,
                normalization_factor=1.0,
                normalized_velocity_residual=float(residual[0]),
                normalized_energy_residual=float(residual[1]),
                used_center_seed=False,
                alpha=float(parameters[0]),
                beta=float(parameters[1]),
            )
        if residual_norm <= tolerance:
            normalization_factor = target_density / current_moments["density"]
            normalized_distribution = current_distribution * normalization_factor
            if not np.all(np.isfinite(normalized_distribution)):
                raise PchipCompensationError(
                    "Density-normalized warm start is nonfinite",
                    iterations=0,
                    pchip_reconstructions=reconstruction_count,
                )
            return normalized_distribution, PchipCompensationDiagnostics(
                iterations=0,
                pchip_reconstructions=reconstruction_count,
                center_seed_scale=1.0,
                normalization_factor=float(normalization_factor),
                normalized_velocity_residual=float(residual[0]),
                normalized_energy_residual=float(residual[1]),
                used_center_seed=False,
                alpha=float(parameters[0]),
                beta=float(parameters[1]),
            )
    else:
        original_moments, original_residual = evaluate_candidate(distribution)
        original_density = original_moments["density"]
        density_matches = density_within_tolerance(original_density)
        residual_norm = float(np.linalg.norm(original_residual, ord=np.inf))
        if density_matches and residual_norm <= tolerance:
            return distribution.copy(), PchipCompensationDiagnostics(
                iterations=0,
                pchip_reconstructions=reconstruction_count,
                center_seed_scale=1.0,
                normalization_factor=1.0,
                normalized_velocity_residual=float(original_residual[0]),
                normalized_energy_residual=float(original_residual[1]),
                used_center_seed=False,
            )
        if residual_norm <= tolerance:
            normalization_factor = target_density / original_density
            normalized_distribution = distribution * normalization_factor
            if not np.all(np.isfinite(normalized_distribution)):
                raise PchipCompensationError(
                    "Density-normalized input is nonfinite",
                    iterations=0,
                    pchip_reconstructions=reconstruction_count,
                )
            return normalized_distribution, PchipCompensationDiagnostics(
                iterations=0,
                pchip_reconstructions=reconstruction_count,
                center_seed_scale=1.0,
                normalization_factor=float(normalization_factor),
                normalized_velocity_residual=float(original_residual[0]),
                normalized_energy_residual=float(original_residual[1]),
                used_center_seed=False,
            )
        parameters = np.zeros(2, dtype=float)
        if use_center_seed:
            current_distribution, current_moments, residual = evaluate(parameters)
        else:
            current_distribution = distribution.copy()
            current_moments = original_moments
            residual = original_residual
    iterations = 0
    while np.linalg.norm(residual, ord=np.inf) > tolerance:
        if iterations >= max_iterations:
            raise PchipCompensationError(
                "PCHIP compensation did not converge within "
                f"{max_iterations} iterations; normalized residual="
                f"{residual.tolist()}",
                iterations=iterations,
                pchip_reconstructions=reconstruction_count,
            )

        forward = maxwellian_parameters is not None
        jacobian = build_jacobian(parameters, residual, forward)
        update = solve_update(jacobian)
        central_fallback_used = False
        if update is None and forward:
            solver_counts["jacobian_fallbacks"] += 1
            jacobian = build_jacobian(parameters, residual, forward=False)
            update = solve_update(jacobian)
            central_fallback_used = True
        if update is None:
            raise solver_error(
                "PCHIP compensation response is singular or nonfinite",
                iterations,
            )

        current_norm = float(np.linalg.norm(residual, ord=np.inf))
        accepted = search_line(parameters, update, current_norm)
        if accepted is None and forward and not central_fallback_used:
            solver_counts["jacobian_fallbacks"] += 1
            jacobian = build_jacobian(parameters, residual, forward=False)
            update = solve_update(jacobian)
            central_fallback_used = True
            if update is not None:
                accepted = search_line(parameters, update, current_norm)
        if accepted is None:
            raise solver_error(
                "PCHIP compensation line search stalled; normalized residual="
                f"{residual.tolist()}",
                iterations,
            )
        parameters, current_distribution, current_moments, residual = accepted
        iterations += 1

    normalization_factor = target_density / current_moments["density"]
    compensated = current_distribution * normalization_factor
    if nonnegative_input and np.any(compensated < 0.0):
        raise PchipCompensationError("PCHIP compensation violated input positivity")
    if not np.all(np.isfinite(compensated)):
        raise PchipCompensationError("Compensated distribution is nonfinite")
    # Positive uniform scaling preserves the normalized PCHIP moments; avoid
    # rebuilding the hybrid reconstruction solely to recheck roundoff-level drift.
    final_residual = residual
    if np.linalg.norm(final_residual, ord=np.inf) > tolerance:
        raise solver_error(
            "Final normalized PCHIP distribution does not meet moment tolerance",
            iterations,
        )

    diagnostics = PchipCompensationDiagnostics(
        iterations=iterations,
        pchip_reconstructions=reconstruction_count,
        center_seed_scale=float(center_seed_scale),
        normalization_factor=float(normalization_factor),
        normalized_velocity_residual=float(residual[0]),
        normalized_energy_residual=float(residual[1]),
        used_center_seed=bool(use_center_seed),
        alpha=float(parameters[0]),
        beta=float(parameters[1]),
        **solver_counts,
    )
    return compensated, diagnostics


# NOTE Look at PlasmaPy, specifically plasmapy.formulary.distribution.Maxwellian_velocity_2D
# NOTE Adjust Docstring for accuracy
def create_shifted_maxwellian(
    vr,
    vx,
    Tmaxwell,
    vx_shift,
    mu,
    mol,
    Tnorm,
    distribution_integration="center",
    vdiff=None,
    compensation_cache=None,
    compensation_context=None,
    cache_solution=True,
):
    '''
    Creates a shifted maxwellian distrubution with a desired temperature and vx moment

    Parameters
    ----------
        vr : ndarray
            radial velocities
        vx : ndarray
            axial velocities
        Tmaxwell : ndarray
            Desired temperature moments, (eV)
        vx_shift : ndarray
            Desired vx moments, (m s^-1)
        mu : int
            1=hydrogen, 2=deuterium
        mol : int
            1=atom, 2=diatomic molecule
        Tnorm : ndarray
            Average Temperatures
        distribution_integration : {"center", "pchip"}
            Moment integration and compensation method
        vdiff : VSpace_Differentials, optional
            Precomputed differentials for the unchanged velocity grid.

    Returns
    -------
        Maxwell : ndarray
           3D array of shape (len(vr), len(vx), len(vx_shift))
           Shifted Maxwellian distribution function having numerically
           evaluated vx moment close to Vx_shift and temperature close to Tmaxwell

    Notes
    -------
        One might think that Maxwell could be simply computed by a direct evaluation of the EXP function:

            for i=0,nvr-1 do begin
                arg=-(vr(i)^2+(vx-Vx_shift/vth)^2) * mol*Tnorm/Tmaxwell
                Maxwell(i,*,k)=exp(arg > (-80))
            endfor

        But owing to the discrete velocity space bins, this method does not necessarily lead to a digital representation
        of a shifted Maxwellian (Maxwell) that when integrated numerically has the desired vx moment of Vx_shift
        and temperature, Tmaxwell.

        In order to insure that Maxwell has the desired vx and T moments when evaluated numerically, a compensation
        scheme is employed - similar to that used in Interp_fVrVxX. See compensate_distribution()
    '''

    distribution_integration = validate_distribution_integration_method(
        distribution_integration
    )
    vr = np.asarray(vr, dtype=float)
    vx = np.asarray(vx, dtype=float)
    Tmaxwell = np.atleast_1d(np.asarray(Tmaxwell, dtype=float))
    vx_shift = np.atleast_1d(np.asarray(vx_shift, dtype=float))
    if vr.ndim != 1 or vx.ndim != 1 or vr.size < 2 or vx.size < 2:
        raise ValueError("vr and vx must be one-dimensional grids with at least two nodes")
    if not np.all(np.isfinite(vr)) or not np.all(np.isfinite(vx)):
        raise ValueError("Velocity grids must contain only finite values")
    if Tmaxwell.ndim != 1 or vx_shift.ndim != 1:
        raise ValueError("Tmaxwell and vx_shift must be scalars or one-dimensional arrays")
    if not np.all(np.isfinite(Tmaxwell)) or not np.all(np.isfinite(vx_shift)):
        raise ValueError("Maxwellian temperatures and drift velocities must be finite")
    try:
        Tmaxwell, vx_shift = np.broadcast_arrays(Tmaxwell, vx_shift)
    except ValueError as error:
        raise ValueError("Tmaxwell and vx_shift must have compatible lengths") from error
    if not np.isfinite(Tnorm) or Tnorm <= 0.0:
        raise ValueError("Tnorm must be finite and strictly positive")
    if not np.isfinite(mu) or mu <= 0 or not np.isfinite(mol) or mol <= 0:
        raise ValueError("mu and mol must be finite and strictly positive")
    maxwell = np.zeros((vr.size, vx.size, vx_shift.size), float)
    vth = np.sqrt(2*CONST.Q*Tnorm / (mu*CONST.H_MASS)) #Thermal Velocity

    # Reuse fixed velocity-grid differentials when the caller already owns them.
    if vdiff is None:
        vdiff = VSpace_Differentials(vr, vx)
    elif (
        np.shape(vdiff.dvr_vol) != (vr.size,)
        or np.shape(vdiff.dvx) != (vx.size,)
        or not np.all(np.isfinite(vdiff.dvr_vol))
        or not np.all(np.isfinite(vdiff.dvx))
        or np.any(np.asarray(vdiff.dvr_vol) <= 0.0)
        or np.any(np.asarray(vdiff.dvx) <= 0.0)
    ):
        raise ValueError("vdiff must contain finite positive geometry matching vr and vx")

    target_energy = np.zeros(vx_shift.size)
    temperature_limit = None
    grid_key = None
    if distribution_integration == "pchip":
        if compensation_cache is None:
            compensation_cache = PchipMaxwellianCache()
        grid_key = PchipMaxwellianCache.grid_key(vr, vx, vdiff)
        radial_max = float(vdiff.vr_right_bound[-1])
        axial_max = max(
            abs(float(vdiff.vx_left_bound[0])),
            abs(float(vdiff.vx_right_bound[-1])),
        )
        temperature_limit = float(
            (2.0 * mol * Tnorm / 3.0)
            * (radial_max**2 / 2.0 + axial_max**2 / 3.0)
        )

    for k in range(vx_shift.size):
        if Tmaxwell[k] <= 0:
            continue
        if distribution_integration == "pchip" and Tmaxwell[k] >= temperature_limit:
            warnings.warn(
                "Skipping PCHIP Maxwellian at spatial index "
                f"{k}: target temperature={Tmaxwell[k]:.17g} eV, "
                f"drift velocity={vx_shift[k]:.17g} m/s, "
                f"finite-domain temperature limit={temperature_limit:.17g} eV",
                RuntimeWarning,
                stacklevel=2,
            )
            continue
        solution_key = None
        correction_key = None
        if distribution_integration == "pchip":
            solution_key = compensation_cache.solution_key(
                Tmaxwell[k], vx_shift[k], mu, mol, Tnorm, grid_key
            )
            cached = (
                compensation_cache.get_solution(solution_key)
                if cache_solution else None
            )
            if cached is not None:
                maxwell[:, :, k] = cached
                continue
            if compensation_context is not None:
                correction_key = compensation_cache.correction_key(
                    compensation_context, k, mu, mol, Tnorm, grid_key
                )

        arg = -((vr[:, np.newaxis]**2 + (vx - (vx_shift[k] / vth))**2)*mol*Tnorm) / Tmaxwell[k]
        arg = np.where(np.logical_and((arg > -80), (arg < 0.0)), arg, -80)
        maxwell[:,:,k] = np.exp(arg)

        if distribution_integration == "center":
            variable = np.matmul(maxwell[:, :, k], vdiff.dvx)
            maxwell[:, :, k] = maxwell[:, :, k] / np.nansum(
                vdiff.dvr_vol * variable
            )

            target_energy = (vx_shift[k] ** 2) + (
                3
                * CONST.Q
                * Tmaxwell[k]
                / (mol * mu * CONST.H_MASS)
            )
            maxwell[:, :, k], _ = compensate_distribution(
                maxwell[:, :, k],
                vdiff,
                vr,
                vx,
                vth,
                vx_shift[k],
                target_energy,
            )
            maxwell[:, :, k] /= integrate_distribution_moments(
                maxwell[:, :, k],
                vr,
                vx,
                ("density",),
                vdiff=vdiff,
            )["density"]
        else:
            mass = mol * mu * CONST.H_MASS
            target_kinetic_energy = (
                0.5 * mass * vx_shift[k] ** 2
                + 1.5 * CONST.Q * Tmaxwell[k]
            )
            maxwellian_parameters = (
                mol * Tnorm / Tmaxwell[k],
                vx_shift[k] / vth,
            )
            warm_correction = (
                compensation_cache.get_correction(correction_key)
                if correction_key is not None else None
            )
            if (warm_correction is not None
                    and maxwellian_parameters[0] - warm_correction[1] <= 0.0):
                warm_correction = None
            try:
                compensated, diagnostics = compensate_distribution_pchip(
                    maxwell[:, :, k],
                    vdiff,
                    vr,
                    vx,
                    vth,
                    mass,
                    1.0,
                    mass * vx_shift[k],
                    target_kinetic_energy,
                    maxwellian_parameters=maxwellian_parameters,
                    initial_maxwellian_correction=warm_correction,
                )
            except PchipCompensationError as error:
                if warm_correction is None:
                    raise
                compensation_cache.record_compensation(
                    error.iterations, error.pchip_reconstructions, error
                )
                compensated, diagnostics = compensate_distribution_pchip(
                    maxwell[:, :, k],
                    vdiff,
                    vr,
                    vx,
                    vth,
                    mass,
                    1.0,
                    mass * vx_shift[k],
                    target_kinetic_energy,
                    maxwellian_parameters=maxwellian_parameters,
                )
            compensation_cache.record_compensation(
                diagnostics.iterations, diagnostics.pchip_reconstructions, diagnostics
            )
            maxwell[:, :, k] = compensated
            if cache_solution:
                compensation_cache.store_solution(solution_key, compensated)
            if correction_key is not None:
                compensation_cache.store_correction(
                    correction_key, diagnostics.alpha, diagnostics.beta
                )

    return maxwell
