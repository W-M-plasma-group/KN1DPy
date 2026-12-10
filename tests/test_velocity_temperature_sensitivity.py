from math import erf, exp, pi, sqrt

import numpy as np

from KN1DPy.kinetic_mesh import KineticMesh
from KN1DPy.make_dvr_dvx import VSpace_Differentials


DOMAIN_CASES = {
    "narrow": np.array([10.0, 10.5, 11.0]),
    "broad": np.array([1.0, 10.0, 100.0]),
}
ENERGY_CASES = {
    "none": np.array([]),
    "bins": np.array([1.0, 3.0]),
}
GRID_SIZES = (8, 16, 32, 64)
ALPHAS = (0.01, 0.1, 0.5, 1.0, 2.0, 5.0)
DRIFTS = (0.0, 0.5)


def _production_grid(nv, temperatures, energy_bins):
    mesh = KineticMesh.__new__(KineticMesh)
    return mesh.create_vr_vx_mesh(nv, temperatures, E0=energy_bins)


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
    recovered_alpha = 2.0 * central_second / (3.0 * density)
    return {
        "density": density,
        "flux": flux,
        "mean_velocity": flux / density,
        "raw_second": raw_second,
        "recovered_alpha": recovered_alpha,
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
    raw_second = np.sum(
        weights * (vx[np.newaxis, :] ** 2 + vr[:, np.newaxis] ** 2) * distribution
    )
    central_second = np.sum(
        weights
        * ((vx[np.newaxis, :] - mean_velocity) ** 2 + vr[:, np.newaxis] ** 2)
        * distribution
    )
    return {
        "density": density,
        "flux": flux,
        "mean_velocity": mean_velocity,
        "raw_second": raw_second,
        "recovered_alpha": 2.0 * central_second / (3.0 * density),
    }


def _relative_error(value, reference):
    return abs(value - reference) / abs(reference) if reference != 0.0 else abs(value)


def _assert_grid(vr, vx, differentials):
    assert np.all(np.isfinite(vr))
    assert np.all(np.isfinite(vx))
    assert np.all(vr > 0.0)
    assert np.all(np.diff(vr) > 0.0)
    assert np.all(np.diff(vx) > 0.0)
    assert np.any(vx < 0.0)
    assert np.any(vx > 0.0)
    assert np.all(differentials.dvr_vol > 0.0)
    assert np.all(differentials.dvx > 0.0)
    assert differentials.vr_left_bound[0] == 0.0
    assert differentials.vr_right_bound[-1] > vr[-1]
    assert differentials.vx_left_bound[0] < vx[0]
    assert differentials.vx_right_bound[-1] > vx[-1]


def test_production_grid_neutral_temperature_sensitivity():
    print(
        "\ncase bins nv nvr nvx Tnorm vr_max vx_min vx_max alpha drift "
        "density_total density_trunc density_quad temp_total temp_trunc temp_quad"
    )
    for domain_name, temperatures in DOMAIN_CASES.items():
        for energy_name, energy_bins in ENERGY_CASES.items():
            for nv in GRID_SIZES:
                vx, vr, tnorm = _production_grid(nv, temperatures, energy_bins)
                differentials = VSpace_Differentials(vr, vx)
                _assert_grid(vr, vx, differentials)

                radial_outer = differentials.vr_right_bound[-1]
                axial_left = differentials.vx_left_bound[0]
                axial_right = differentials.vx_right_bound[-1]
                for alpha in ALPHAS:
                    for drift in DRIFTS:
                        numerical = _numerical_moments(vr, vx, alpha, drift)
                        finite = _finite_reference(
                            alpha, drift, radial_outer, axial_left, axial_right
                        )
                        infinite = {
                            "density": 1.0,
                            "flux": drift,
                            "mean_velocity": drift,
                            "raw_second": drift**2 + 1.5 * alpha,
                            "recovered_alpha": alpha,
                        }

                        density_total = _relative_error(numerical["density"], infinite["density"])
                        density_trunc = _relative_error(finite["density"], infinite["density"])
                        density_quad = _relative_error(numerical["density"], finite["density"])
                        temp_total = _relative_error(
                            numerical["recovered_alpha"], infinite["recovered_alpha"]
                        )
                        temp_trunc = _relative_error(
                            finite["recovered_alpha"], infinite["recovered_alpha"]
                        )
                        temp_quad = _relative_error(
                            numerical["recovered_alpha"], finite["recovered_alpha"]
                        )
                        print(
                            f"{domain_name:6s} {energy_name:4s} {nv:2d} {vr.size:3d} {vx.size:3d} "
                            f"{tnorm:6.2f} {radial_outer:7.4f} {axial_left:7.4f} {axial_right:7.4f} "
                            f"{alpha:4.2f} {drift:4.1f} {density_total:.3e} {density_trunc:.3e} "
                            f"{density_quad:.3e} {temp_total:.3e} {temp_trunc:.3e} {temp_quad:.3e}"
                        )

                        assert np.isfinite(numerical["density"])
                        assert np.isfinite(numerical["recovered_alpha"])
                        assert numerical["density"] > 0.0
                        assert numerical["recovered_alpha"] > 0.0