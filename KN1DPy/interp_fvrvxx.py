from time import perf_counter
from warnings import warn

import numpy as np

from .create_shifted_maxwellian import (
    PchipCompensationError,
    compensate_distribution,
    compensate_distribution_pchip,
)
from .distribution_integration import (
    HybridPCHIPDistribution,
    integrate_center_distribution_batch,
    integrate_distribution_moments,
    validate_distribution_integration_method,
)
from .kinetic_mesh import KineticMesh
from .make_dvr_dvx import VSpace_Differentials
from .utils import Bound, interp_1d, locate, sval


_PCHIP_REMAP_DENSITY_TOLERANCE = 1.0e-10


def _pchip_compensation_status(diagnostics, target_density=None, input_is_zero=False):
    if diagnostics.iterations > 0:
        return "exponential_shape_compensation"
    if diagnostics.normalization_factor == 1.0 or (
        target_density == 0 and input_is_zero
    ):
        return "no_correction"
    return "density_only_normalization"


class DensityRescaleError(RuntimeError):
    """Raised when a required remap density cannot be safely rescaled."""

    def __init__(self, status, plane, target_density, current_density=None,
                 absolute_sum=None, relative_error_bound=None,
                 distribution=None):
        self.status = status
        self.plane = plane
        self.target_density = target_density
        self.current_density = current_density
        self.absolute_sum = absolute_sum
        self.relative_error_bound = relative_error_bound
        self.distribution = (
            None if distribution is None
            else np.array(distribution, dtype=float, copy=True)
        )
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


class RemappingCompensationError(RuntimeError):
    """Retain the exact projected slice and target when remap correction fails."""

    def __init__(self, plane, distribution, target_density, target_velocity,
                 target_energy, method, cause):
        self.plane = int(plane)
        self.distribution = np.array(distribution, dtype=float, copy=True)
        self.target_density = float(target_density)
        self.target_velocity = float(target_velocity)
        self.target_energy = float(target_energy)
        self.method = method
        self.cause = cause
        super().__init__(
            f"{method} remap compensation failed at plane {plane}: "
            f"density={target_density:.17g}, velocity={target_velocity:.17g}, "
            f"energy={target_energy:.17g}; {cause}"
        )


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


def _face_support_bounds(source_differentials, destination_differentials,
                         v_scale, radial=True):
    """Return destination-cell indices having positive face overlap.

    Unlike center-range preflight, this is based on reconstructed physical
    cell faces and does not reject an otherwise valid geometric intersection.
    """
    if radial:
        source_left = source_differentials.vr_left_bound
        source_right = source_differentials.vr_right_bound
        destination_left = v_scale*destination_differentials.vr_left_bound
        destination_right = v_scale*destination_differentials.vr_right_bound
    else:
        source_left = source_differentials.vx_left_bound
        source_right = source_differentials.vx_right_bound
        destination_left = v_scale*destination_differentials.vx_left_bound
        destination_right = v_scale*destination_differentials.vx_right_bound

    supported = np.where(
        (np.minimum(destination_right[:, None], source_right[None, :])
         > np.maximum(destination_left[:, None], source_left[None, :])).any(axis=1)
    )[0]
    if supported.size == 0:
        return Bound(0, destination_left.size-1)
    return Bound(supported[0], supported[-1])


def _positive_face_overlap(source_differentials, destination_differentials,
                           v_scale, radial=True):
    """Return True only for a strictly positive reconstructed-face interval."""
    if radial:
        source_left = source_differentials.vr_left_bound
        source_right = source_differentials.vr_right_bound
        destination_left = v_scale*destination_differentials.vr_left_bound
        destination_right = v_scale*destination_differentials.vr_right_bound
    else:
        source_left = source_differentials.vx_left_bound
        source_right = source_differentials.vx_right_bound
        destination_left = v_scale*destination_differentials.vx_left_bound
        destination_right = v_scale*destination_differentials.vx_right_bound
    overlap_left = np.maximum(destination_left[:,None], source_left[None,:])
    overlap_right = np.minimum(destination_right[:,None], source_right[None,:])
    return bool(np.any(overlap_right > overlap_left))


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


def _raw_pchip_velocity_projection(fa, mesh_a, mesh_b):
    """Directly evaluate each source-x PCHIP slice on the destination grid."""
    scale = np.sqrt(mesh_b.Tnorm / mesh_a.Tnorm)
    radial, axial = np.meshgrid(mesh_b.vr, mesh_b.vx, indexing="ij")
    source_radial = scale * radial
    source_axial = scale * axial
    projected = np.zeros(
        (mesh_b.vr.size * mesh_b.vx.size, mesh_a.x.size), dtype=float
    )
    source_moments = {
        name: np.zeros(mesh_a.x.size, dtype=float)
        for name in ("density", "axial_flux", "total_random_energy")
    }
    source_differentials = VSpace_Differentials(mesh_a.vr, mesh_a.vx)

    for k in range(mesh_a.x.size):
        reconstruction = HybridPCHIPDistribution(
            fa[:, :, k], mesh_a.vr, mesh_a.vx, source_differentials,
        )
        inside = (
            (source_radial >= 0.0)
            & (source_radial <= reconstruction.rface)
            & (source_axial >= reconstruction.xleft)
            & (source_axial <= reconstruction.xright)
        )
        remapped = np.zeros(radial.shape, dtype=float)
        if np.any(inside):
            remapped[inside] = scale**3 * reconstruction.evaluate(
                source_radial[inside], source_axial[inside]
            )
        projected[:, k] = np.ravel(remapped, order="F")
        moments = reconstruction.moments(
            tuple(source_moments), reference_velocity=0.0
        )
        for name in source_moments:
            source_moments[name][k] = moments[name]

    return projected, source_moments


def _velocity_coverage(fa, mesh_a, mesh_b):
    """Independent exact-face velocity coverage before compensation/rescaling."""
    v_scale = np.sqrt(mesh_b.Tnorm/mesh_a.Tnorm)
    va = VSpace_Differentials(mesh_a.vr, mesh_a.vx)
    vb = VSpace_Differentials(mesh_b.vr, mesh_b.vx)
    destination_volume = np.pi*(vb.vr_right_bound**2-vb.vr_left_bound**2)[:,None]*vb.dvx[None,:]
    source_volume = np.pi*(va.vr_right_bound**2-va.vr_left_bound**2)[:,None]*va.dvx[None,:]

    overlap_normalized_physical_source = 0.0
    for i in range(mesh_a.vr.size):
        r0, r1 = va.vr_left_bound[i], va.vr_right_bound[i]
        for j in range(mesh_a.vx.size):
            x0, x1 = va.vx_left_bound[j], va.vx_right_bound[j]
            for a in range(mesh_b.vr.size):
                dr0 = v_scale*vb.vr_left_bound[a]
                dr1 = v_scale*vb.vr_right_bound[a]
                rr0, rr1 = max(r0,dr0), min(r1,dr1)
                if rr1 <= rr0:
                    continue
                for b in range(mesh_b.vx.size):
                    dx0 = v_scale*vb.vx_left_bound[b]
                    dx1 = v_scale*vb.vx_right_bound[b]
                    xx0, xx1 = max(x0,dx0), min(x1,dx1)
                    if xx1 <= xx0:
                        continue
                    overlap_normalized_physical_source += (
                        np.pi*(rr1*rr1-rr0*rr0)*(xx1-xx0)
                    )
    overlap_normalized_destination = overlap_normalized_physical_source/(v_scale**3)

    plane_rows = []
    for k in range(mesh_a.x.size):
        source_density = source_momentum = source_energy = 0.0
        source_abs_density = source_abs_momentum = source_abs_energy = 0.0
        retained_density = retained_momentum = retained_energy = 0.0
        retained_abs_density = retained_abs_momentum = retained_abs_energy = 0.0
        center_source_density = center_retained_density = 0.0
        center_source_energy = center_retained_energy = 0.0

        for i in range(mesh_a.vr.size):
            r0, r1 = va.vr_left_bound[i], va.vr_right_bound[i]
            for j in range(mesh_a.vx.size):
                x0, x1 = va.vx_left_bound[j], va.vx_right_bound[j]
                source_volume_ij = np.pi*(r1*r1-r0*r0)*(x1-x0)
                value = float(fa[i,j,k])
                mean_x = 0.5*(x0+x1)
                mean_energy = 0.5*(r0*r0+r1*r1)+(x0*x0+x0*x1+x1*x1)/3.0
                source_density += source_volume_ij*value
                source_abs_density += source_volume_ij*abs(value)
                source_momentum += source_volume_ij*value*mean_x
                source_abs_momentum += source_volume_ij*abs(value*mean_x)
                source_energy += source_volume_ij*value*mean_energy
                source_abs_energy += source_volume_ij*abs(value*mean_energy)
                vr_center = mesh_a.vr[i]
                vx_center = mesh_a.vx[j]
                center_source_density += source_volume_ij*value
                center_source_energy += source_volume_ij*value*(vr_center*vr_center+vx_center*vx_center)

                for a in range(mesh_b.vr.size):
                    dr0 = v_scale*vb.vr_left_bound[a]
                    dr1 = v_scale*vb.vr_right_bound[a]
                    rr0, rr1 = max(r0,dr0), min(r1,dr1)
                    if rr1 <= rr0:
                        continue
                    for b in range(mesh_b.vx.size):
                        dx0 = v_scale*vb.vx_left_bound[b]
                        dx1 = v_scale*vb.vx_right_bound[b]
                        xx0, xx1 = max(x0,dx0), min(x1,dx1)
                        if xx1 <= xx0:
                            continue
                        overlap = np.pi*(rr1*rr1-rr0*rr0)*(xx1-xx0)
                        retained_density += overlap*value
                        retained_abs_density += overlap*abs(value)
                        retained_momentum += overlap*value*0.5*(xx0+xx1)
                        retained_abs_momentum += overlap*abs(value*0.5*(xx0+xx1))
                        retained_energy += overlap*value*(0.5*(rr0*rr0+rr1*rr1)+(xx0*xx0+xx0*xx1+xx1*xx1)/3.0)
                        retained_abs_energy += overlap*abs(value*(0.5*(rr0*rr0+rr1*rr1)+(xx0*xx0+xx0*xx1+xx1*xx1)/3.0))
                        center_retained_density += overlap*value
                        center_retained_energy += overlap*value*(mesh_a.vr[i]*mesh_a.vr[i]+mesh_a.vx[j]*mesh_a.vx[j])

        def fraction(retained, source):
            return float(retained/source) if source != 0.0 else None

        plane_rows.append({
            "source_x_index": k,
            "source_density_normalized": source_density,
            "retained_density_normalized": retained_density,
            "omitted_density_normalized": source_density-retained_density,
            "signed_density_retention": fraction(retained_density,source_density),
            "absolute_density_retention": fraction(retained_abs_density,source_abs_density),
            "source_axial_momentum_normalized": source_momentum,
            "retained_signed_axial_momentum_normalized": retained_momentum,
            "retained_absolute_axial_momentum_normalized": retained_abs_momentum,
            "signed_axial_momentum_retention": fraction(retained_momentum,source_momentum),
            "absolute_axial_momentum_retention": fraction(retained_abs_momentum,source_abs_momentum),
            "source_kinetic_energy_normalized": source_energy,
            "retained_signed_kinetic_energy_normalized": retained_energy,
            "retained_absolute_kinetic_energy_normalized": retained_abs_energy,
            "signed_kinetic_energy_retention": fraction(retained_energy,source_energy),
            "absolute_kinetic_energy_retention": fraction(retained_abs_energy,source_abs_energy),
            "center_source_density_normalized": center_source_density,
            "center_retained_density_normalized": center_retained_density,
            "center_source_energy_normalized": center_source_energy,
            "center_retained_energy_normalized": center_retained_energy,
        })

    return {
        "thermal_speed_scale": v_scale,
        "source_normalized_velocity_volume": float(np.sum(source_volume)),
        "destination_normalized_velocity_volume": float(np.sum(destination_volume)),
        "source_vth": float(np.sqrt(mesh_a.Tnorm)),
        "destination_vth": float(np.sqrt(mesh_b.Tnorm)),
        "source_physical_velocity_volume": float(np.sum(source_volume)*mesh_a.Tnorm**1.5),
        "destination_physical_velocity_volume": float(np.sum(destination_volume)*mesh_b.Tnorm**1.5),
        "overlap_normalized_volume_source": float(overlap_normalized_physical_source),
        "overlap_normalized_volume_destination": float(overlap_normalized_destination),
        "overlap_physical_volume_source": float(overlap_normalized_physical_source*mesh_a.Tnorm**1.5),
        "overlap_physical_volume_destination": float(overlap_normalized_destination*mesh_b.Tnorm**1.5),
        "geometric_overlap_fraction_source": (
            overlap_normalized_physical_source/np.sum(source_volume)
            if np.sum(source_volume) != 0.0 else None),
        "geometric_overlap_fraction_destination": (
            overlap_normalized_destination/np.sum(destination_volume)
            if np.sum(destination_volume) != 0.0 else None),
        "planes": plane_rows,
    }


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


def _pchip_density_rescale_decision(
    f_slice, vdiff, vr, vx, target_density
):
    """Return a uniform scale based on PCHIP-integrated density."""
    target = float(target_density)
    values = np.asarray(f_slice, dtype=float)
    weighted = values * vdiff.volume
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(weighted)):
        return "nonfinite", None
    if not np.isfinite(target) or target < 0.0:
        return "invalid_target", None

    moments = integrate_distribution_moments(
        values,
        vr,
        vx,
        ("density",),
        vdiff=vdiff,
        method="pchip",
    )
    current = float(moments["density"])
    absolute_sum = float(np.sum(np.abs(weighted), dtype=np.float64))
    term_count = int(weighted.size + 4)
    eps = np.finfo(np.float64).eps
    gamma = term_count * eps / (1.0 - term_count * eps)

    if not np.isfinite(current) or not np.isfinite(absolute_sum):
        return "nonfinite", None
    if np.any(values < 0.0) and abs(current) <= gamma * absolute_sum:
        return "cancellation_unreliable", None

    if target == 0.0:
        if current == 0.0:
            return "already_satisfied", 1.0
        if current < 0.0:
            return "invalid_negative_current", None
        scale = 0.0
    else:
        if current == 0.0:
            if absolute_sum == 0.0:
                return "zero_current", None
            return "cancellation_unreliable", None
        if current < 0.0:
            return "invalid_negative_current", None
        if abs(current - target) <= _PCHIP_REMAP_DENSITY_TOLERANCE * abs(target):
            return "already_satisfied", 1.0
        scale = target / current

    if not np.isfinite(scale) or scale < 0.0:
        return "invalid_scale", None
    scaled = values * scale
    if not np.all(np.isfinite(scaled)):
        return "overflow", None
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


def interp_fvrvxx(fa: np.ndarray, mesh_a : KineticMesh, mesh_b : KineticMesh,
                  do_warn=None, debug=False, correct=1, coverage=False,
                  distribution_integration="center", remapping_method="center",
                  compensation_diagnostics=False):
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
        correct : bool
            If True, apply the selected moment compensation and density
            normalization. If False, return only the velocity-projected and
            spatially interpolated distribution.
        coverage : bool
            If True, return (fb, coverage), preserving the public ndarray return
            for ordinary calls. Coverage is exact-face, pre-compensation data.
        distribution_integration : {"center", "pchip"}
            Select the moment integration and compensation method. Defaults to
            the historical center-weighted remapping.
        remapping_method : {"center", "pchip"}
            Select historical cell overlap (default) or direct PCHIP evaluation.
        compensation_diagnostics : bool
            When true, return per-plane PCHIP compensation status, iterations,
            reconstruction count, runtime, normalization, and residuals.

    Returns
    -------
        fb : ndarray
            Interpolated distribution function. With ``correct=True`` it is
            compensated and density-normalized; with ``correct=False`` it is
            the raw projected and spatially interpolated distribution.
            3D array of of shape (vrb, vxb, xb). When
            ``compensation_diagnostics=True``, return ``(fb, report)`` or
            ``(fb, coverage_report, report)`` when coverage is also requested.
    '''

    prompt = 'INTERP_FVRVXX => '
    distribution_integration = validate_distribution_integration_method(
        distribution_integration
    )
    if remapping_method not in ("center", "pchip"):
        raise ValueError(f"Unsupported remapping method: {remapping_method}")
    integration_method = (
        "pchip" if remapping_method == "pchip" else distribution_integration
    )

    v_scale = np.sqrt(mesh_b.Tnorm / mesh_a.Tnorm) # velocity ratio (scales velocities from mesh_a to mesh_b)

    # Check shape agreement for fa
    if fa.shape != (mesh_a.vr.size, mesh_a.vx.size, mesh_a.x.size):
        raise Exception('fa (' + str(fa.shape) + ') does not have shape (vra, vxa, xa)' + str((mesh_a.vr.size, mesh_a.vx.size, mesh_a.x.size)))


    # --- Get interpolation Bounds ---

    vdiff_a = VSpace_Differentials(mesh_a.vr, mesh_a.vx)
    vdiff_b = VSpace_Differentials(mesh_b.vr, mesh_b.vx)
    try:
        vr_bound = _get_interpolation_bounds(mesh_a.vr, v_scale*mesh_b.vr, "Vra", "Vrb")
    except Exception:
        vr_bound = _face_support_bounds(vdiff_a, vdiff_b, v_scale, radial=True)
    try:
        vx_bound = _get_interpolation_bounds(mesh_a.vx, v_scale*mesh_b.vx, "Vxa", "Vxb")
    except Exception:
        vx_bound = _face_support_bounds(vdiff_a, vdiff_b, v_scale, radial=False)
    x_bound = _get_interpolation_bounds(mesh_a.x, mesh_b.x, "Xa", "Xb")

    fb = np.zeros((mesh_b.vr.size, mesh_b.vx.size, mesh_b.x.size))
    destination_indices = np.arange(x_bound.start, x_bound.end + 1)
    positions = np.asarray(
        locate(mesh_a.x, mesh_b.x[destination_indices]), dtype=np.intp
    ).reshape(-1)
    positions = np.maximum(positions, 0)
    right_indices = np.minimum(positions + 1, mesh_a.x.size - 1)
    left_indices = np.minimum(positions, right_indices - 1)
    interpolation_fraction = (
        (mesh_b.x[destination_indices] - mesh_a.x[left_indices])
        / (mesh_a.x[right_indices] - mesh_a.x[left_indices])
    )


    # --- Compute raw projection ---

    if debug:
        print(prompt+'computing new weight')

    if remapping_method == "pchip":
        fb_on_xa, pchip_source_moments = _raw_pchip_velocity_projection(
            fa, mesh_a, mesh_b
        )
    else:
        fb_on_xa = _raw_velocity_projection(fa, mesh_a, mesh_b)
        pchip_source_moments = None
    coverage_report = _velocity_coverage(fa, mesh_a, mesh_b) if coverage else None


    # --- Project onto destination spatial planes; compensation is optional ---

    if correct:

        # --- Compute Desired Moments ---

        # Determine fb distribution on mesh_a.x grid from weight array
        #   Compute desired vx_moment and energy_moments of fb, but on the xa grid
        vx_moment_on_xa = np.zeros(mesh_a.x.size)
        energy_moment_on_xa = np.zeros(mesh_a.x.size)
        density_a = np.zeros(mesh_a.x.size)

        if pchip_source_moments is not None:
            density_a[:] = pchip_source_moments["density"]
            flux_a = pchip_source_moments["axial_flux"]
            energy_a = pchip_source_moments["total_random_energy"]
        elif integration_method == "center":
            density_a[:] = integrate_center_distribution_batch(
                fa, vdiff_a.dvr_vol, vdiff_a.dvx
            )
            flux_a = integrate_center_distribution_batch(
                fa, vdiff_a.dvr_vol, mesh_a.vx * vdiff_a.dvx
            )
            energy_coefficients = (
                mesh_a.vr[:, None] ** 2 + mesh_a.vx[None, :] ** 2
            )
            energy_a = integrate_center_distribution_batch(
                fa * energy_coefficients[:, :, None],
                vdiff_a.dvr_vol, vdiff_a.dvx,
            )
        else:
            density_a = np.zeros(mesh_a.x.size)
            flux_a = np.zeros(mesh_a.x.size)
            energy_a = np.zeros(mesh_a.x.size)
            for k in range(mesh_a.x.size):
                source_moments = integrate_distribution_moments(
                    fa[:, :, k], mesh_a.vr, mesh_a.vx,
                    ("density", "axial_flux", "total_random_energy"),
                    vdiff=vdiff_a,
                    reference_velocity=0.0,
                    method="pchip",
                )
                density_a[k] = source_moments["density"]
                flux_a[k] = source_moments["axial_flux"]
                energy_a[k] = source_moments["total_random_energy"]

        positive_density = density_a > 0.0
        vx_moment_on_xa[positive_density] = (
            np.sqrt(mesh_a.Tnorm) * flux_a[positive_density]
            / density_a[positive_density]
        )
        energy_moment_on_xa[positive_density] = (
            mesh_a.Tnorm * energy_a[positive_density]
            / density_a[positive_density]
        )

        # Compute desired moments on xb grid
        target_vx = np.zeros(mesh_b.x.size)
        target_energy = np.zeros(mesh_b.x.size)

        interpolated_projection = (
            fb_on_xa[:, left_indices]
            + interpolation_fraction[None, :]
            * (fb_on_xa[:, right_indices] - fb_on_xa[:, left_indices])
        )
        fb[:, :, destination_indices] = np.reshape(
            interpolated_projection,
            (mesh_b.vr.size, mesh_b.vx.size, destination_indices.size),
            order="F",
        )
        target_vx[destination_indices] = (
            vx_moment_on_xa[left_indices]
            + interpolation_fraction
            * (vx_moment_on_xa[right_indices] - vx_moment_on_xa[left_indices])
        )
        target_energy[destination_indices] = (
            energy_moment_on_xa[left_indices]
            + interpolation_fraction
            * (energy_moment_on_xa[right_indices] - energy_moment_on_xa[left_indices])
        )

    if not correct:
        interpolated_projection = (
            fb_on_xa[:, left_indices]
            + interpolation_fraction[None, :]
            * (fb_on_xa[:, right_indices] - fb_on_xa[:, left_indices])
        )
        fb[:, :, destination_indices] = np.reshape(
            interpolated_projection,
            (mesh_b.vr.size, mesh_b.vx.size, destination_indices.size),
            order="F",
        )
        if pchip_source_moments is not None:
            density_a = pchip_source_moments["density"].copy()
        elif integration_method == "center":
            density_a = integrate_center_distribution_batch(
                fa, vdiff_a.dvr_vol, vdiff_a.dvx
            )
        else:
            density_a = np.zeros(mesh_a.x.size)
            for k in range(mesh_a.x.size):
                density_a[k] = integrate_distribution_moments(
                    fa[:, :, k], mesh_a.vr, mesh_a.vx, ("density",),
                    vdiff=vdiff_a,
                    method="pchip",
                )["density"]

    tot_a = density_a
    tot_b = np.zeros(mesh_b.x.size)
    tot_b[x_bound.slice(0,1)] = interp_1d(
        mesh_a.x,
        tot_a,
        mesh_b.x[x_bound.slice(0,1)],
        fill_value="extrapolate",
    )

    compensation_report = []
    if correct:
        for k in range(mesh_b.x.size):
            if target_energy[k] is None:
                continue

            if integration_method == "center":
                nb = integrate_distribution_moments(
                    fb[:,:,k], mesh_b.vr, mesh_b.vx, ("density",),
                    vdiff=vdiff_b,
                )["density"]
                if nb <= 0:
                    continue
                for _ in range(100):
                    fb[:, :, k], s = compensate_distribution(
                        fb[:, :, k],
                        vdiff_b,
                        mesh_b.vr,
                        mesh_b.vx,
                        np.sqrt(mesh_b.Tnorm),
                        target_vx[k],
                        target_energy[k],
                        nb=nb,
                        assume_pos=False,
                    )
                    if s >= 1:
                        break
                else:
                    raise RemappingCompensationError(
                        k, fb[:, :, k], nb, target_vx[k], target_energy[k],
                        "center", "compensation retry limit (100) reached",
                    )
            else:
                started = perf_counter() if compensation_diagnostics else 0.0
                input_is_zero = not np.any(fb[:, :, k])
                projected_slice = fb[:, :, k].copy()
                try:
                    fb[:, :, k], diagnostics = compensate_distribution_pchip(
                        projected_slice,
                        vdiff_b,
                        mesh_b.vr,
                        mesh_b.vx,
                        np.sqrt(mesh_b.Tnorm),
                        1.0,
                        tot_b[k],
                        tot_b[k] * target_vx[k],
                        0.5 * tot_b[k] * target_energy[k],
                    )
                except PchipCompensationError as error:
                    raise RemappingCompensationError(
                        k, projected_slice, tot_b[k], target_vx[k],
                        target_energy[k], "pchip", str(error),
                    ) from error
                if compensation_diagnostics and k in x_bound.range():
                    compensation_report.append({
                        "plane": k,
                        "status": _pchip_compensation_status(
                            diagnostics, target_density=tot_b[k],
                            input_is_zero=input_is_zero,
                        ),
                        "iterations": diagnostics.iterations,
                        "pchip_reconstructions": diagnostics.pchip_reconstructions,
                        "runtime_seconds": perf_counter() - started,
                        "normalization_factor": diagnostics.normalization_factor,
                        "normalized_velocity_residual": diagnostics.normalized_velocity_residual,
                        "normalized_energy_residual": diagnostics.normalized_energy_residual,
                    })


    # --- Test Boundaries ---

    if do_warn is not None:
        # vr_bound
        _test_bounds(fb, vr_bound, mesh_b.vr.size, 0, vx_bound, x_bound, do_warn, var_name="Vra")
        # vx_bound
        _test_bounds(fb, vx_bound, mesh_b.vx.size, 1, vr_bound, x_bound, do_warn, var_name="Vxa")
        # x_bound
        _test_bounds(fb, x_bound, mesh_b.x.size, 2, vr_bound, vx_bound, do_warn, var_name="Xa")


    # --- Rescale ---

    if correct:
        for k in x_bound.range():
            if integration_method == "center":
                status, scale = _density_rescale_decision(
                    fb[:, :, k], vdiff_b, tot_b[k]
                )
            else:
                status, scale = _pchip_density_rescale_decision(
                    fb[:, :, k],
                    vdiff_b,
                    mesh_b.vr,
                    mesh_b.vx,
                    tot_b[k],
                )
            if status == "already_satisfied":
                continue
            if status == "rescale":
                if debug:
                    print(prompt + 'Density renormalization factor =' + sval(scale))
                fb[:, :, k] = fb[:, :, k] * scale
                continue
            if integration_method == "center":
                weighted = fb[:, :, k] * vdiff_b.volume
                current = float(np.sum(weighted, dtype=np.float64))
                absolute = float(np.sum(np.abs(weighted), dtype=np.float64))
                relative_bound = _density_relative_error_bound(
                    fb[:, :, k], vdiff_b
                )
            else:
                current = float(
                    integrate_distribution_moments(
                        fb[:, :, k],
                        mesh_b.vr,
                        mesh_b.vx,
                        ("density",),
                        vdiff=vdiff_b,
                        method="pchip",
                    )["density"]
                )
                absolute = None
                relative_bound = None
            raise DensityRescaleError(
                status=status,
                plane=k,
                target_density=tot_b[k],
                current_density=current,
                absolute_sum=absolute,
                relative_error_bound=relative_bound,
                distribution=fb[:, :, k],
            )


    # NOTE Plotting/Debugging was here in the original code
    # May be added later, but has been left out for now

    if coverage and compensation_diagnostics:
        return fb, coverage_report, compensation_report
    if coverage:
        return fb, coverage_report
    if compensation_diagnostics:
        return fb, compensation_report
    return fb
