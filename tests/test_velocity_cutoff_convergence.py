from math import erf, exp, pi, sqrt

import numpy as np

from KN1DPy.make_dvr_dvx import VSpace_Differentials


CUTOFFS = (3.5, 5.0, 7.0, 10.0)
FIXED_GRID_SIZES = (32, 64, 128)
REFERENCE_CUTOFF = 3.5
REFERENCE_GRID_SIZE = 64
REFERENCE_SPACING = REFERENCE_CUTOFF / REFERENCE_GRID_SIZE
ALPHAS = (0.1, 1.0, 5.0)
DRIFTS = (0.0, 0.5)


def _uniform_cutoff_grid(nv, cutoff):
    """Reproduce create_vr_vx_mesh's narrow-profile branch for a chosen cutoff."""
    centers = np.arange(nv + 1, dtype=float) * cutoff / nv
    vr = centers[1:]
    vx = np.concatenate((-vr[::-1], vr))
    return vr, vx


def _finite_reference(alpha, drift, radial_outer, axial_left, axial_right):
    scale = sqrt(alpha)
    left = axial_left - drift
    right = axial_right - drift
    erf_delta = erf(right / scale) - erf(left / scale)
    exp_left = exp(-(left**2) / alpha)
    exp_right = exp(-(right**2) / alpha)

    axial_zero = 0.5 * sqrt(pi * alpha) * erf_delta
    axial_one = drift * axial_zero + 0.5 * alpha * (exp_left - exp_right)
    centered_one = 0.5 * alpha * (exp_left - exp_right)
    centered_two = (
        alpha**1.5 * sqrt(pi) * erf_delta / 4.0
        - 0.5 * alpha * (right * exp_right - left * exp_left)
    )
    axial_two = drift**2 * axial_zero + 2.0 * drift * centered_one + centered_two

    radial_zero = pi * alpha * (1.0 - exp(-(radial_outer**2) / alpha))
    radial_two = pi * alpha**2 * (
        1.0 - (1.0 + radial_outer**2 / alpha) * exp(-(radial_outer**2) / alpha)
    )
    normalization = 1.0 / (pi**1.5 * alpha**1.5)
    density = normalization * radial_zero * axial_zero
    flux = normalization * radial_zero * axial_one
    raw_second = normalization * (radial_two * axial_zero + radial_zero * axial_two)
    central_second = raw_second - flux**2 / density
    return {
        "density": density,
        "flux": flux,
        "temperature": 2.0 * central_second / (3.0 * density),
    }


def _numerical_moments(vr, vx, alpha, drift):
    differentials = VSpace_Differentials(vr, vx)
    weights = differentials.dvr_vol[:, np.newaxis] * differentials.dvx[np.newaxis, :]
    distribution = np.exp(
        -((vx[np.newaxis, :] - drift) ** 2 + vr[:, np.newaxis] ** 2) / alpha
    ) / (pi**1.5 * alpha**1.5)

    density = np.sum(weights * distribution)
    flux = np.sum(weights * vx[np.newaxis, :] * distribution)
    mean_velocity = flux / density
    central_second = np.sum(
        weights
        * ((vx[np.newaxis, :] - mean_velocity) ** 2 + vr[:, np.newaxis] ** 2)
        * distribution
    )
    return {
        "density": density,
        "flux": flux,
        "temperature": 2.0 * central_second / (3.0 * density),
    }


def _relative_error(value, reference):
    return abs(value - reference) / abs(reference) if reference != 0.0 else abs(value)


def _assert_grid(vr, vx, differentials, cutoff):
    spacing = cutoff / len(vr)
    np.testing.assert_allclose(vr[-1], cutoff, rtol=0.0, atol=1e-14)
    np.testing.assert_allclose(differentials.vr_right_bound[-1], cutoff + spacing / 2.0)
    np.testing.assert_allclose(differentials.vx_left_bound[0], -cutoff - spacing / 2.0)
    np.testing.assert_allclose(differentials.vx_right_bound[-1], cutoff + spacing / 2.0)
    assert np.all(np.isfinite(vr))
    assert np.all(np.isfinite(vx))
    assert np.all(vr > 0.0)
    assert np.all(np.diff(vr) > 0.0)
    assert np.all(np.diff(vx) > 0.0)
    assert np.any(vx < 0.0) and np.any(vx > 0.0)
    assert np.all(differentials.dvr_vol > 0.0)
    assert np.all(differentials.dvx > 0.0)


def _print_case(experiment, nv, cutoff, alpha, drift, numerical, finite):
    infinite_density = 1.0
    infinite_flux = drift
    infinite_temperature = alpha
    density_total = _relative_error(numerical["density"], infinite_density)
    density_truncation = _relative_error(finite["density"], infinite_density)
    density_quadrature = _relative_error(numerical["density"], finite["density"])
    flux_total = _relative_error(numerical["flux"], infinite_flux)
    temperature_total = _relative_error(numerical["temperature"], infinite_temperature)
    temperature_truncation = _relative_error(finite["temperature"], infinite_temperature)
    temperature_quadrature = _relative_error(numerical["temperature"], finite["temperature"])
    print(
        f"{experiment:12s} {nv:3d} {cutoff:5.1f} {alpha:3.1f} {drift:3.1f} "
        f"{density_total:.3e} {density_truncation:.3e} {density_quadrature:.3e} "
        f"{flux_total:.3e} {temperature_total:.3e} "
        f"{temperature_truncation:.3e} {temperature_quadrature:.3e}"
    )
    return density_quadrature, temperature_quadrature


def test_velocity_cutoff_convergence():
    print(
        "\nexperiment nv cutoff alpha drift density_total density_trunc density_quad "
        "flux_total temperature_total temperature_trunc temperature_quad"
    )
    resolved_quadrature_errors = []

    for nv in FIXED_GRID_SIZES:
        for cutoff in CUTOFFS:
            vr, vx = _uniform_cutoff_grid(nv, cutoff)
            differentials = VSpace_Differentials(vr, vx)
            _assert_grid(vr, vx, differentials, cutoff)
            print(
                f"grid fixed-nv nv={nv} cutoff={cutoff:.1f} nvr={vr.size} nvx={vx.size} "
                f"spacing={cutoff / nv:.8f} radial=[{differentials.vr_left_bound[0]:.8f},"
                f" {differentials.vr_right_bound[-1]:.8f}] "
                f"axial=[{differentials.vx_left_bound[0]:.8f},"
                f" {differentials.vx_right_bound[-1]:.8f}]"
            )
            for alpha in ALPHAS:
                for drift in DRIFTS:
                    numerical = _numerical_moments(vr, vx, alpha, drift)
                    finite = _finite_reference(
                        alpha,
                        drift,
                        differentials.vr_right_bound[-1],
                        differentials.vx_left_bound[0],
                        differentials.vx_right_bound[-1],
                    )
                    _print_case("fixed-nv", nv, cutoff, alpha, drift, numerical, finite)
                    assert np.all(np.isfinite(list(numerical.values())))

    for cutoff in CUTOFFS:
        nv = max(2, round(cutoff / REFERENCE_SPACING))
        vr, vx = _uniform_cutoff_grid(nv, cutoff)
        differentials = VSpace_Differentials(vr, vx)
        _assert_grid(vr, vx, differentials, cutoff)
        actual_spacing = cutoff / nv
        print(
            f"grid fixed-dx nv={nv} cutoff={cutoff:.1f} nvr={vr.size} nvx={vx.size} "
            f"spacing={actual_spacing:.8f} radial=[{differentials.vr_left_bound[0]:.8f},"
            f" {differentials.vr_right_bound[-1]:.8f}] "
            f"axial=[{differentials.vx_left_bound[0]:.8f},"
            f" {differentials.vx_right_bound[-1]:.8f}]"
        )
        for alpha in ALPHAS:
            for drift in DRIFTS:
                numerical = _numerical_moments(vr, vx, alpha, drift)
                finite = _finite_reference(
                    alpha,
                    drift,
                    differentials.vr_right_bound[-1],
                    differentials.vx_left_bound[0],
                    differentials.vx_right_bound[-1],
                )
                quadrature_errors = _print_case(
                    "fixed-dx", nv, cutoff, alpha, drift, numerical, finite
                )
                if cutoff == 10.0:
                    resolved_quadrature_errors.append(quadrature_errors)

    assert max(error[0] for error in resolved_quadrature_errors) < 1e-2
    assert max(error[1] for error in resolved_quadrature_errors) < 1e-2