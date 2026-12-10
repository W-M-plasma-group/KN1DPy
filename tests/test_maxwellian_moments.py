import numpy as np
import pytest

from KN1DPy.make_dvr_dvx import VSpace_Differentials


DOMAIN_LIMIT = 6.0
GRID_SIZES = (8, 16, 32, 64)
DRIFTS = (0.0, 0.5)


def _uniform_grid(nvr):
    spacing = DOMAIN_LIMIT / nvr
    vr = (np.arange(nvr) + 0.5) * spacing
    vx = (np.arange(2 * nvr) - nvr + 0.5) * spacing
    return vr, vx


def _nonuniform_grid(nvr):
    # Quadratic index spacing clusters cell centers near zero.
    indices = np.arange(1, nvr + 1, dtype=float)
    positive = indices**2
    radial_scale = DOMAIN_LIMIT / (positive[-1] + 0.5 * (positive[-1] - positive[-2]))
    vr = radial_scale * positive

    positive_scale = DOMAIN_LIMIT / (positive[-1] + 0.5 * (positive[-1] - positive[-2]))
    positive_vx = positive_scale * positive
    vx = np.concatenate((-positive_vx[::-1], positive_vx))
    return vr, vx


def _moments(vr, vx, drift):
    differentials = VSpace_Differentials(vr, vx)
    weights = differentials.dvr_vol[:, np.newaxis] * differentials.dvx[np.newaxis, :]
    distribution = np.exp(-((vx[np.newaxis, :] - drift) ** 2 + vr[:, np.newaxis] ** 2)) / np.pi**1.5

    density = np.sum(weights * distribution)
    flux = np.sum(weights * vx[np.newaxis, :] * distribution)
    mean_velocity = flux / density
    raw_second = np.sum(weights * (vx[np.newaxis, :] ** 2 + vr[:, np.newaxis] ** 2) * distribution)
    central_second = np.sum(
        weights * ((vx[np.newaxis, :] - drift) ** 2 + vr[:, np.newaxis] ** 2) * distribution
    )
    numerical_central_second = np.sum(
        weights
        * ((vx[np.newaxis, :] - mean_velocity) ** 2 + vr[:, np.newaxis] ** 2)
        * distribution
    )

    return differentials, {
        "density": density,
        "flux": flux,
        "mean_velocity": mean_velocity,
        "raw_second": raw_second,
        "central_second": central_second,
        "numerical_central_second": numerical_central_second,
    }


def _errors(moments, drift):
    expected = {
        "density": 1.0,
        "flux": drift,
        "mean_velocity": drift,
        "raw_second": drift**2 + 1.5,
        "central_second": 1.5,
        "numerical_central_second": 1.5,
    }
    errors = {}
    for name, value in moments.items():
        target = expected[name]
        if target == 0.0:
            errors[name] = abs(value - target)
        else:
            errors[name] = abs(value - target) / abs(target)
    return errors


def _observed_orders(errors):
    errors = np.asarray(errors)
    return np.log(errors[:-1] / errors[1:]) / np.log(2.0)


def _assert_domain(differentials):
    np.testing.assert_allclose(differentials.vr_left_bound[0], 0.0, atol=1e-14)
    np.testing.assert_allclose(differentials.vr_right_bound[-1], DOMAIN_LIMIT, atol=1e-14)
    np.testing.assert_allclose(differentials.vx_left_bound[0], -DOMAIN_LIMIT, atol=1e-14)
    np.testing.assert_allclose(differentials.vx_right_bound[-1], DOMAIN_LIMIT, atol=1e-14)


@pytest.mark.parametrize("grid_name, grid_builder", [("uniform", _uniform_grid), ("nonuniform", _nonuniform_grid)])
def test_analytical_maxwellian_moments_converge(grid_name, grid_builder):
    finest_errors = []
    errors_by_case = {}

    print(f"\n{grid_name} Maxwellian moment errors")
    print("nvr drift density flux mean_velocity raw_second central_second numerical_central_second")
    for nvr in GRID_SIZES:
        for drift in DRIFTS:
            vr, vx = grid_builder(nvr)
            differentials, moments = _moments(vr, vx, drift)
            _assert_domain(differentials)
            errors = _errors(moments, drift)
            errors_by_case[drift, nvr] = errors
            print(
                f"{nvr:3d} {drift:5.2f} "
                f"{errors['density']:.3e} {errors['flux']:.3e} "
                f"{errors['mean_velocity']:.3e} {errors['raw_second']:.3e} "
                f"{errors['central_second']:.3e} {errors['numerical_central_second']:.3e}"
            )
            if nvr == GRID_SIZES[-1]:
                finest_errors.append(errors)

    for drift in DRIFTS:
        density_errors = [errors_by_case[drift, nvr]["density"] for nvr in GRID_SIZES]
        raw_second_errors = [errors_by_case[drift, nvr]["raw_second"] for nvr in GRID_SIZES]
        density_orders = _observed_orders(density_errors)
        raw_second_orders = _observed_orders(raw_second_errors)
        print(f"u={drift:.2f} density orders: " + " ".join(f"{order:.3f}" for order in density_orders))
        print(f"u={drift:.2f} raw second orders: " + " ".join(f"{order:.3f}" for order in raw_second_orders))

        assert np.all(np.diff(density_errors) < 0)
        assert np.all(np.diff(raw_second_errors) < 0)
        np.testing.assert_allclose(density_orders[-2:], 2.0, atol=0.5)
        np.testing.assert_allclose(raw_second_orders[-2:], 2.0, atol=0.5)

    resolved_tolerance = 5e-3
    for errors in finest_errors:
        assert max(errors.values()) < resolved_tolerance