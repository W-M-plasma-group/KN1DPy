from warnings import warn

import numpy as np

from .create_shifted_maxwellian import compensate_distribution
from .kinetic_mesh import KineticMesh
from .make_dvr_dvx import VSpace_Differentials
from .utils import Bound, interp_1d, locate, sval


class DensityRescaleError(RuntimeError):
    """Raised when a required remap density cannot be safely rescaled."""

    def __init__(self, status, plane, target_density, current_density=None,
                 absolute_sum=None, relative_error_bound=None):
        self.status = status
        self.plane = plane
        self.target_density = target_density
        self.current_density = current_density
        self.absolute_sum = absolute_sum
        self.relative_error_bound = relative_error_bound
        context = (
            f"NUM-009 density rescaling rejected at spatial plane {plane}: "
            f"{status}; target density {target_density:.17g}"
        )
        if current_density is not None:
            context += f"; current density {current_density:.17g}"
        if absolute_sum is not None:
            context += f"; absolute weighted sum {absolute_sum:.17g}"
        if relative_error_bound is not None:
            context += f"; estimated relative bound {relative_error_bound:.17g}"
        super().__init__(context)


def _get_interpolation_bounds(a, b, a_name="a", b_name="b"):
    '''
    Internal method for usage in interp_fvrvxx
    Generates bounds for where b is within the range of a

    Parameters
    ----------
        a : ndarray
            array that determines bounds of b
        b : ndarray
            array being bounded
        a_name, b_name : str (optional)
            variable names for exception message

    Returns
    -------
        tuple : (int, int)
            start, end of the interpolation range

    Raises
    -------
        Exception if interpolation range is 0
    '''

    ii = np.where((min(a) <= b) & (b <= max(a)))[0]
    if len(ii) < 1:
        raise Exception(f"No values of {b_name} are within range of {a_name}")
    return Bound(ii[0], ii[-1])


def _test_bounds(fb, test_bound : Bound, var_len, test_axis, iter_bound1 : Bound, iter_bound2 : Bound, do_warn, var_name="a"):
    '''
    Internal method for usage in interp_fvrvxx
    Tests boundaries for vr, vx, x

    Parameters
    ----------
        fb : ndarray
            3D array, distribution function
        test_bound : Bound
            boundary being tested
        var_len : int
            Length of the variable distribution whose bound is being tested
        test_axis : int
            Determines axis for slicing fb, 0, 1, or 2
        iter_bound1, iter_bound2 : Bound
            Boundaries being tested over
        do_warn : float
            Acceptable truncation level
        var_name : str (optional)
            variable name for warning message

    Issues
    -------
        Warning if 0 found at boundary edge
    '''

    big = np.max(fb)
    start_error = 0
    end_error = 0
    if (test_bound.start > 0) or (test_bound.end < var_len-1):
        iter_slice1 = iter_bound1.slice(0,1)
        iter_slice2 = iter_bound2.slice(0,1)
        if test_axis == 0:
            min_slice = fb[test_bound.start, iter_slice1, iter_slice2]
            max_slice = fb[test_bound.end, iter_slice1, iter_slice2]
        elif test_axis == 1:
            min_slice = fb[iter_slice1, test_bound.start, iter_slice2]
            max_slice = fb[iter_slice1, test_bound.end, iter_slice2]
        elif test_axis == 2:
            min_slice = fb[iter_slice1, iter_slice2, test_bound.start]
            max_slice = fb[iter_slice1, iter_slice2, test_bound.end]
        else:
            raise Exception("Invalid test axis")

        if (start_error == 0) and (test_bound.start > 0) and np.any(min_slice > do_warn*big):
            warn(f"Non-zero value of fb detected at min({var_name}) boundary", stacklevel=2)
        if (end_error == 0) and (test_bound.end < var_len-1) and np.any(max_slice > do_warn*big):
            warn(f"Non-zero value of fb detected at max({var_name}) boundary", stacklevel=2)


def _raw_velocity_projection(fa, mesh_a, mesh_b, *, overlap_factor=np.pi):
    """Return projection on source x nodes before correction/rescaling (diagnostic seam)."""
    v_scale = np.sqrt(mesh_b.Tnorm / mesh_a.Tnorm)
    va = VSpace_Differentials(mesh_a.vr, mesh_a.vx)
    vb = VSpace_Differentials(mesh_b.vr, mesh_b.vx)
    rlo = np.maximum(v_scale*vb.vr_left_bound[:, None], va.vr_left_bound[None, :])
    rhi = np.minimum(v_scale*vb.vr_right_bound[:, None], va.vr_right_bound[None, :])
    xlo = np.maximum(v_scale*vb.vx_left_bound[:, None], va.vx_left_bound[None, :])
    xhi = np.minimum(v_scale*vb.vx_right_bound[:, None], va.vx_right_bound[None, :])
    # Keep the production expression and operation order as the default path.
    overlap = overlap_factor*(rhi**2-rlo**2)[:, None, :, None]*(xhi-xlo)[None, :, None, :]
    positive = (rhi > rlo)[:, None, :, None] & (xhi > xlo)[None, :, None, :]
    denom = (vb.dvr_vol[:, None]*vb.dvx[None, :])[:, :, None, None]
    weights = np.where(positive, overlap / denom, 0.0)
    weights = np.reshape(weights, (mesh_b.vr.size*mesh_b.vx.size, mesh_a.vr.size*mesh_a.vx.size), order="F")
    flat = np.reshape(fa, (mesh_a.vr.size*mesh_a.vx.size, mesh_a.x.size), order="F")
    return weights @ flat


def _density_rescale_decision(f_slice, vdiff, target_density):
    """Return a justified uniform-density scale or an explicit failure status.

    The accumulation bound covers the floating-point weighted terms and their
    sum.  It is a numerical-separation bound, not a physical error budget.
    """
    target = float(target_density)
    values = np.asarray(f_slice, dtype=float)
    weighted = values * vdiff.volume

    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(weighted)):
        return "nonfinite", None
    if not np.isfinite(target) or target < 0.0:
        return "invalid_target", None

    current = float(np.sum(weighted, dtype=np.float64))
    absolute_sum = float(np.sum(np.abs(weighted), dtype=np.float64))
    term_count = int(weighted.size + 4)
    eps = np.finfo(np.float64).eps
    gamma = term_count * eps / (1.0 - term_count * eps)

    if not np.isfinite(current) or not np.isfinite(absolute_sum):
        return "nonfinite", None

    if np.any(values < 0.0) and abs(current) <= gamma * absolute_sum:
        return "cancellation_unreliable", None

    if target == 0.0:
        if current == 0.0 and absolute_sum == 0.0:
            return "already_satisfied", 1.0
        if current < 0.0:
            return "invalid_negative_current", None
        if current > 0.0:
            scale = 0.0
        else:
            return "cancellation_unreliable", None
    else:
        if current == 0.0:
            if absolute_sum == 0.0:
                return "zero_current", None
            return "cancellation_unreliable", None
        if current < 0.0:
            return "invalid_negative_current", None

        if abs(target - current) <= gamma * max(abs(target), abs(current), absolute_sum):
            return "already_satisfied", 1.0
        scale = target / current

    if not np.isfinite(scale) or scale < 0.0:
        return "invalid_scale", None

    scaled = values * scale
    if not np.all(np.isfinite(scaled)):
        return "overflow", None
    if scale != 0.0 and np.any((values != 0.0) & (scaled == 0.0)):
        return "underflow", None

    scaled_weighted = scaled * vdiff.volume
    scaled_density = float(np.sum(scaled_weighted, dtype=np.float64))
    scaled_absolute_sum = float(np.sum(np.abs(scaled_weighted), dtype=np.float64))
    tolerance = gamma * max(abs(target), abs(scaled_density), scaled_absolute_sum)
    if not np.isfinite(scaled_density) or abs(scaled_density - target) > tolerance:
        return "density_not_reliable", None

    return "rescale", scale


def _density_relative_error_bound(f_slice, vdiff):
    """Estimate accumulated relative error from the absolute weighted sum."""
    weighted = np.asarray(f_slice, dtype=float) * vdiff.volume
    current = float(np.sum(weighted, dtype=np.float64))
    absolute_sum = float(np.sum(np.abs(weighted), dtype=np.float64))
    term_count = int(weighted.size + 4)
    eps = np.finfo(np.float64).eps
    gamma = term_count * eps / (1.0 - term_count * eps)
    if current == 0.0:
        return None
    return gamma * absolute_sum / abs(current)


def interp_fvrvxx(fa: np.ndarray, mesh_a : KineticMesh, mesh_b : KineticMesh, do_warn=None, debug=False, correct=1):
    '''
    Interpolates distribution functions used by kinetic neutral procedures

    Parameters
    ----------
        fa : ndarray
            Input distribution function, 3D array of shape (vra, vxa, xa)
        mesh_a : KineticMesh
            Mesh information for input distribution
        mesh_b : KineticMesh
            Mesh information for desired output distribution
        do_warn : float or None (optional)
            Accebtable truncation level. If None, warnings are not generated
                For interpolations outside the phase space set by
                (Vra, Vxa, Xa), the values of fb are set to zero.
                This may not be acceptable. A test is performed on
                fb at the boundaries. If fb at the boundaries is greater
                than do_warn times the maximum value of fb,
                a warning message is generated.
        debug : bool
            If True, generate debug statements

    Returns
    -------
        fb : ndarray
            Interpolated distribution function, scaled if necessary to make its
            digital integral over all velocity space equal to that of fa
            3D array of of shape (vrb, vxb, xb)
    '''

    prompt = 'INTERP_FVRVXX => '

    v_scale = np.sqrt(mesh_b.Tnorm / mesh_a.Tnorm) # velocity ratio (scales velocities from mesh_a to mesh_b)

    # Check shape agreement for fa
    if fa.shape != (mesh_a.vr.size, mesh_a.vx.size, mesh_a.x.size):
        raise Exception('fa (' + str(fa.shape) + ') does not have shape (vra, vxa, xa)' + str((mesh_a.vr.size, mesh_a.vx.size, mesh_a.x.size)))


    # --- Get interpolation Bounds ---

    vr_bound = _get_interpolation_bounds(mesh_a.vr, v_scale*mesh_b.vr, "Vra", "Vrb")
    vx_bound = _get_interpolation_bounds(mesh_a.vx, v_scale*mesh_b.vx, "Vxa", "Vxb")
    x_bound = _get_interpolation_bounds(mesh_a.x, mesh_b.x, "Xa", "Xb")

    fb = np.zeros((mesh_b.vr.size, mesh_b.vx.size, mesh_b.x.size))


    # --- Generate differentials ---

    vdiff_a = VSpace_Differentials(mesh_a.vr, mesh_a.vx)
    vdiff_b = VSpace_Differentials(mesh_b.vr, mesh_b.vx)


    # --- Compute raw projection ---

    if debug:
        print(prompt+'computing new weight')

    fb_on_xa = _raw_velocity_projection(fa, mesh_a, mesh_b)


    # --- Correct fb so that it has the same Wx and E moments as fa ---

    if correct:

        # --- Compute Desired Moments ---

        # Determine fb distribution on mesh_a.x grid from weight array
        #   Compute desired vx_moment and energy_moments of fb, but on the xa grid
        vx_moment_on_xa = np.zeros(mesh_a.x.size)
        energy_moment_on_xa = np.zeros(mesh_a.x.size)

        for k in range(mesh_a.x.size):
            density_a = np.sum(vdiff_a.dvr_vol*(np.matmul(fa[:,:,k], vdiff_a.dvx)))
            if density_a > 0:
                vx_moment_on_xa[k] = np.sqrt(mesh_a.Tnorm)*np.sum(vdiff_a.dvr_vol*(np.matmul(fa[:,:,k], (mesh_a.vx*vdiff_a.dvx)))) / density_a
                energy_moment_on_xa[k] = mesh_a.Tnorm*np.sum(vdiff_a.dvr_vol*(np.matmul((vdiff_a.vmag_squared*fa[:,:,k]), vdiff_a.dvx))) / density_a

        # Compute desired moments on xb grid
        target_vx = np.zeros(mesh_b.x.size)
        target_energy = np.zeros(mesh_b.x.size)

        for k in range(x_bound.start, x_bound.end+1):
            position = np.maximum(locate(mesh_a.x, mesh_b.x[k]), 0)
            kr = np.minimum(position+1, mesh_a.x.size-1)
            kl = np.minimum(position, kr-1)

            interp_fraction = (mesh_b.x[k] - mesh_a.x[kl]) / (mesh_a.x[kr] - mesh_a.x[kl])
            fb[:,:,k] = np.reshape((fb_on_xa[:,kl] + interp_fraction*(fb_on_xa[:,kr] - fb_on_xa[:,kl])), fb[:,:,k].shape, order='F')
            target_vx[k] = vx_moment_on_xa[kl] + interp_fraction*(vx_moment_on_xa[kr] - vx_moment_on_xa[kl])
            target_energy[k] = energy_moment_on_xa[kl] + interp_fraction*(energy_moment_on_xa[kr] - energy_moment_on_xa[kl])

        #   Process each spatial location
        for k in range(mesh_b.x.size):
            if target_energy[k] is None:
                continue

            #   Compute nb, Wxb, and Eb - these are the current moments of fb

            nb = np.sum(vdiff_b.dvr_vol*(np.matmul(fb[:,:,k], vdiff_b.dvx)))
            if nb <= 0:
                continue

            while True:

                # --- Adjust fb for desired weights ---

                fb[:,:,k], s = compensate_distribution(fb[:,:,k], vdiff_b, mesh_b.vr, mesh_b.vx, np.sqrt(mesh_b.Tnorm), target_vx[k], target_energy[k], nb=nb, assume_pos=False)
                if s >= 1:
                    break


    # --- Test Boundaries ---

    if do_warn is not None:
        # vr_bound
        _test_bounds(fb, vr_bound, mesh_b.vr.size, 0, vx_bound, x_bound, do_warn, var_name="Vra")
        # vx_bound
        _test_bounds(fb, vx_bound, mesh_b.vx.size, 1, vr_bound, x_bound, do_warn, var_name="Vxa")
        # x_bound
        _test_bounds(fb, x_bound, mesh_b.x.size, 2, vr_bound, vx_bound, do_warn, var_name="Xa")


    # --- Rescale ---

    tot_a = np.zeros(mesh_a.x.size)
    for k in range(mesh_a.x.size):
        tot_a[k] = np.sum(vdiff_a.dvr_vol*(np.matmul(fa[:,:,k], vdiff_a.dvx)))

    tot_b = np.zeros(mesh_b.x.size)
    tot_b[x_bound.slice(0,1)] = interp_1d(mesh_a.x, tot_a, mesh_b.x[x_bound.slice(0,1)], fill_value="extrapolate")

    if correct:
        for k in x_bound.range():
            status, scale = _density_rescale_decision(fb[:, :, k], vdiff_b, tot_b[k])
            if status == "already_satisfied":
                continue
            if status == "rescale":
                if debug:
                    print(prompt + 'Density renormalization factor =' + sval(scale))
                fb[:, :, k] = fb[:, :, k] * scale
                continue
            weighted = fb[:, :, k] * vdiff_b.volume
            current = float(np.sum(weighted, dtype=np.float64))
            absolute = float(np.sum(np.abs(weighted), dtype=np.float64))
            relative_bound = _density_relative_error_bound(fb[:, :, k], vdiff_b)
            raise DensityRescaleError(
                status=status,
                plane=k,
                target_density=tot_b[k],
                current_density=current,
                absolute_sum=absolute,
                relative_error_bound=relative_bound,
            )


    # NOTE Plotting/Debugging was here in the original code
    # May be added later, but has been left out for now

    return fb
