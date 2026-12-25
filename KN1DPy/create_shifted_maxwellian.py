from dataclasses import dataclass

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

    def __init__(self, message, *, iterations=None, pchip_reconstructions=None):
        super().__init__(message)
        self.iterations = iterations
        self.pchip_reconstructions = pchip_reconstructions


@dataclass(frozen=True)
class PchipCompensationDiagnostics:
    iterations: int
    pchip_reconstructions: int
    center_seed_scale: float
    normalization_factor: float
    normalized_velocity_residual: float
    normalized_energy_residual: float
    used_center_seed: bool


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
                #End While Loops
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
):
    """Compensate a sampled distribution against PCHIP full-space moments.

    The returned distribution has the requested physical density, axial
    momentum, and total kinetic-energy density under PCHIP integration.
    Subsequent exponential velocity-space tilts are solved using finite
    differences of the nonlinear PCHIP moments. Positive uniform scaling sets
    the final density without changing normalized moments. The optional
    ``use_center_seed`` switch is retained for controlled comparison; it is
    disabled by default because grid-refinement tests found no general benefit.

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

    original_moments, original_residual = evaluate_candidate(distribution)
    original_density = original_moments["density"]
    density_residual = original_density / target_density - 1.0
    original_residual_norm = float(
        np.linalg.norm(original_residual, ord=np.inf)
    )
    if max(abs(density_residual), original_residual_norm) <= tolerance:
        return distribution.copy(), PchipCompensationDiagnostics(
            iterations=0,
            pchip_reconstructions=reconstruction_count,
            center_seed_scale=1.0,
            normalization_factor=1.0,
            normalized_velocity_residual=float(original_residual[0]),
            normalized_energy_residual=float(original_residual[1]),
            used_center_seed=False,
        )
    if original_residual_norm <= tolerance:
        normalization_factor = target_density / original_density
        return distribution * normalization_factor, PchipCompensationDiagnostics(
            iterations=0,
            pchip_reconstructions=reconstruction_count,
            center_seed_scale=1.0,
            normalization_factor=float(normalization_factor),
            normalized_velocity_residual=float(original_residual[0]),
            normalized_energy_residual=float(original_residual[1]),
            used_center_seed=False,
        )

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

    def distribution_at(parameters):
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

        jacobian = np.empty((2, 2), dtype=float)
        for column in range(2):
            offset = np.zeros(2, dtype=float)
            offset[column] = finite_difference_step
            _, _, residual_plus = evaluate(parameters + offset)
            _, _, residual_minus = evaluate(parameters - offset)
            jacobian[:, column] = (
                residual_plus - residual_minus
            ) / (2.0 * finite_difference_step)
        condition = np.linalg.cond(jacobian)
        if not np.isfinite(condition) or condition > 1.0e12:
            raise PchipCompensationError(
                f"PCHIP compensation response is singular (condition={condition})",
                iterations=iterations,
                pchip_reconstructions=reconstruction_count,
            )
        try:
            update = np.linalg.solve(jacobian, -residual)
        except np.linalg.LinAlgError as error:
            raise PchipCompensationError(
                "PCHIP compensation response is singular",
                iterations=iterations,
                pchip_reconstructions=reconstruction_count,
            ) from error
        if not np.all(np.isfinite(update)):
            raise PchipCompensationError("PCHIP compensation step is nonfinite")

        current_norm = float(np.linalg.norm(residual, ord=np.inf))
        accepted = False
        for backtrack in range(21):
            fraction = 0.5**backtrack
            trial_parameters = parameters + fraction * update
            trial_distribution, trial_moments, trial_residual = evaluate(
                trial_parameters
            )
            trial_norm = float(np.linalg.norm(trial_residual, ord=np.inf))
            if trial_norm < current_norm:
                parameters = trial_parameters
                current_distribution = trial_distribution
                current_moments = trial_moments
                residual = trial_residual
                accepted = True
                iterations += 1
                break
        if not accepted:
            raise PchipCompensationError(
                "PCHIP compensation line search stalled; normalized residual="
                f"{residual.tolist()}",
                iterations=iterations,
                pchip_reconstructions=reconstruction_count,
            )

    normalization_factor = target_density / current_moments["density"]
    compensated = current_distribution * normalization_factor
    if nonnegative_input and np.any(compensated < 0.0):
        raise PchipCompensationError("PCHIP compensation violated input positivity")
    if not np.all(np.isfinite(compensated)):
        raise PchipCompensationError("Compensated distribution is nonfinite")

    diagnostics = PchipCompensationDiagnostics(
        iterations=iterations,
        pchip_reconstructions=reconstruction_count,
        center_seed_scale=float(center_seed_scale),
        normalization_factor=float(normalization_factor),
        normalized_velocity_residual=float(residual[0]),
        normalized_energy_residual=float(residual[1]),
        used_center_seed=bool(use_center_seed),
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
    maxwell = np.zeros((vr.size, vx.size, vx_shift.size), float)
    vth = np.sqrt(2*CONST.Q*Tnorm / (mu*CONST.H_MASS)) #Thermal Velocity

    #--- Generate Velocity Differentials ---
    vdiff = VSpace_Differentials(vr, vx)

    target_energy = np.zeros(vx_shift.size)
    for k in range(vx_shift.size):
        if Tmaxwell[k] <= 0:
            continue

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
            maxwell[:, :, k], _ = compensate_distribution_pchip(
                maxwell[:, :, k],
                vdiff,
                vr,
                vx,
                vth,
                mass,
                1.0,
                mass * vx_shift[k],
                target_kinetic_energy,
            )

    return maxwell
