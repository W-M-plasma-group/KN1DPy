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
DRIFTS = (0.0, 0.5)


def _production_grid(nv, temperatures, energy_bins):
    mesh = KineticMesh.__new__(KineticMesh)
    return mesh.create_vr_vx_mesh(nv, temperatures, E0=energy_bins)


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
    return {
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
        errors[name] = abs(value - target) if target == 0.0 else abs(value - target) / abs(target)
    return errors


def _observed_orders(errors):
    errors = np.asarray(errors)
    if np.any(errors <= 0.0):
        return None
    return np.log(errors[:-1] / errors[1:]) / np.log(2.0)


def _assert_grid_properties(vr, vx, differentials, energy_bins, tnorm):
    assert np.all(np.isfinite(vr))
    assert np.all(np.isfinite(vx))
    assert np.all(vr > 0.0)
    assert np.all(np.diff(vr) > 0.0)
    assert np.all(np.diff(vx) > 0.0)
    assert np.any(vx < 0.0)
    assert np.any(vx > 0.0)
    assert np.all(np.isfinite(differentials.dvr_vol))
    assert np.all(differentials.dvr_vol > 0.0)
    assert np.all(np.isfinite(differentials.dvx))
    assert np.all(differentials.dvx > 0.0)
    assert np.all(np.isfinite(differentials.vr_left_bound))
    assert np.all(np.isfinite(differentials.vr_right_bound))
    assert np.all(np.isfinite(differentials.vx_left_bound))
    assert np.all(np.isfinite(differentials.vx_right_bound))
    assert differentials.vr_left_bound[0] == 0.0
    assert differentials.vr_right_bound[-1] > vr[-1]
    assert differentials.vx_left_bound[0] < vx[0]
    assert differentials.vx_right_bound[-1] > vx[-1]
    assert np.unique(vr).size == vr.size
    assert np.unique(vx).size == vx.size
    assert tnorm > 0.0

    for energy in energy_bins:
        target = np.sqrt(energy / tnorm)
        assert np.any(np.isclose(vr, target, atol=1e-14, rtol=1e-14))


def test_production_velocity_grid_properties_and_moments():
    all_errors = {}
    for domain_name, temperatures in DOMAIN_CASES.items():
        for energy_name, energy_bins in ENERGY_CASES.items():
            case = (domain_name, energy_name)
            all_errors[case] = {}
            print(f"\n{domain_name}, {energy_name}")
            print("nv nvr nvx Tnorm vr_max vx_min vx_max drift density flux mean raw central numerical_central")
            for nv in GRID_SIZES:
                vx, vr, tnorm = _production_grid(nv, temperatures, energy_bins)
                differentials = VSpace_Differentials(vr, vx)
                _assert_grid_properties(vr, vx, differentials, energy_bins, tnorm)

                for drift in DRIFTS:
                    moments = _moments(vr, vx, drift)
                    errors = _errors(moments, drift)
                    all_errors[case][nv, drift] = errors
                    print(
                        f"{nv:2d} {vr.size:3d} {vx.size:3d} {tnorm:6.2f} "
                        f"{differentials.vr_right_bound[-1]:7.4f} "
                        f"{differentials.vx_left_bound[0]:7.4f} "
                        f"{differentials.vx_right_bound[-1]:7.4f} "
                        f"{drift:4.1f} {errors['density']:.3e} {errors['flux']:.3e} "
                        f"{errors['mean_velocity']:.3e} {errors['raw_second']:.3e} "
                        f"{errors['central_second']:.3e} {errors['numerical_central_second']:.3e}"
                    )

            for drift in DRIFTS:
                density_errors = [all_errors[case][nv, drift]["density"] for nv in GRID_SIZES]
                raw_errors = [all_errors[case][nv, drift]["raw_second"] for nv in GRID_SIZES]
                density_orders = _observed_orders(density_errors)
                raw_orders = _observed_orders(raw_errors)
                print(
                    f"{domain_name}, {energy_name}, u={drift:.1f}, "
                    f"density orders={density_orders}, raw orders={raw_orders}"
                )
