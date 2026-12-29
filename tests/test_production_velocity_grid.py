import importlib
from pathlib import Path

import numpy as np
from scipy.io import readsav

kn1d_module = importlib.import_module("KN1DPy.kn1d")
from KN1DPy.common import constants as CONST
from KN1DPy.kinetic_mesh import KineticMesh
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from KN1DPy.rates.johnson_hinnov.johnson_hinnov import Johnson_Hinnov
from KN1DPy.utils import convert_config_file_to_dataclasses
from KN1DPy.velocity_grid_diagnostics import (
    assess_distribution_energy_resolution,
    distribution_energy_weights,
)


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


def test_reference_energy_bins_forward_through_config_and_mesh_constructor():
    config_path = Path(__file__).resolve().parents[1] / "config.toml"
    cfg_h, _, _, _ = convert_config_file_to_dataclasses(config_path)
    assert cfg_h.distribution_integration == "pchip"
    assert cfg_h.extra_energy_bins_eV.size == 0

    molecular = KineticMesh.__new__(KineticMesh)
    vx_m, vr_m, tnorm_m = molecular.create_vr_vx_mesh(
        6, np.array([20.0, 30.0]),
        E0=np.array([0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0]),
    )
    molecular_diff = VSpace_Differentials(vr_m, vx_m)
    _, reference_nodes = kn1d_module._wall_maxwellian_and_atomic_e0(
        vr_m, vx_m, tnorm_m, 2, CONST.TWALL, "pchip", molecular_diff
    )
    extra_energy_bins = np.array([0.25])
    atomic_nodes = kn1d_module._atomic_grid_energy_nodes(
        cfg_h.distribution_integration, extra_energy_bins, reference_nodes
    )
    np.testing.assert_array_equal(
        atomic_nodes, np.unique(np.concatenate((extra_energy_bins, reference_nodes)))
    )
    center_nodes = kn1d_module._atomic_grid_energy_nodes(
        "center", extra_energy_bins, reference_nodes
    )
    np.testing.assert_array_equal(center_nodes, extra_energy_bins)

    atomic = KineticMesh.__new__(KineticMesh)
    vx_a, vr_a, tnorm_a = atomic.create_vr_vx_mesh(
        cfg_h.mesh_size, np.array([40.0, 80.0]), E0=extra_energy_bins
    )
    x_before = np.array([0.0, 1.0])
    atomic.vx = vx_a.copy()
    atomic.vr = vr_a.copy()
    atomic.x = x_before.copy()
    atomic.Tnorm = tnorm_a
    original_vx = atomic.vx.copy()
    original_vr = atomic.vr.copy()
    atomic.insert_radial_velocity_nodes(np.sqrt(reference_nodes / tnorm_a))
    assert atomic.Tnorm == tnorm_a
    np.testing.assert_array_equal(atomic.x, x_before)
    assert np.all(np.isin(original_vr, atomic.vr))
    assert np.all(np.isin(original_vx, atomic.vx))
    for energy in atomic_nodes:
        target_velocity = np.sqrt(energy / tnorm_a)
        assert np.any(np.isclose(atomic.vr, target_velocity, rtol=1e-13, atol=1e-14))
    for energy in reference_nodes:
        target_velocity = np.sqrt(energy / tnorm_a)
        assert np.any(np.isclose(atomic.vx, -target_velocity, rtol=1e-13, atol=1e-14))


def test_cmod_pchip_nodes_preserve_native_spatial_grid_and_tnorm():
    project_root = Path(__file__).resolve().parents[1]
    sav = readsav(str(project_root / "tests" / "input" / "cmod_test_in.sav"))
    cfg_h, coll_h, cfg_h2, _ = convert_config_file_to_dataclasses(
        project_root / "config.toml"
    )
    x = sav["x"]
    ti = sav["Ti"] * 1e3
    te = sav["Te"] * 1e3
    density = sav["n"] * 1e20
    pipe_diameter = sav["PipeDia"]
    mu = int(sav["mu"])
    gauge_h2 = float(sav["GaugeH2"])

    molecular_e0 = np.unique(np.concatenate((
        np.array([0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0]),
        cfg_h2.extra_energy_bins_eV,
    )))
    molecular = KineticMesh(
        "h2", mu, x, ti, te, density, pipe_diameter,
        E0=molecular_e0, nv=cfg_h2.mesh_size,
        fctr=cfg_h2.grid_fctr, h2_rate=cfg_h2.h2_rate,
    )
    molecular_diff = VSpace_Differentials(molecular.vr, molecular.vx)
    _, targeted_e0 = kn1d_module._wall_maxwellian_and_atomic_e0(
        molecular.vr, molecular.vx, molecular.Tnorm, mu, CONST.TWALL,
        "pchip", molecular_diff,
    )

    native_e0 = kn1d_module._atomic_grid_energy_nodes(
        "center", cfg_h.extra_energy_bins_eV, np.array([])
    )
    fctr = cfg_h.grid_fctr
    if gauge_h2 > 30.0:
        fctr *= 30.0 / gauge_h2
    atomic = KineticMesh(
        "h", mu, x, ti, te, density, pipe_diameter,
        jh=Johnson_Hinnov(), E0=native_e0, nv=cfg_h.mesh_size,
        fctr=fctr, ion_rate=cfg_h.ion_rate, cx_rate=cfg_h.cx_rate,
        simple_cx=coll_h.SIMPLE_CX,
    )
    native_x = atomic.x.copy()
    native_vr = atomic.vr.copy()
    native_vx = atomic.vx.copy()
    native_tnorm = atomic.Tnorm
    atomic.insert_radial_velocity_nodes(np.sqrt(targeted_e0 / native_tnorm))
    augmented_diff = VSpace_Differentials(atomic.vr, atomic.vx)

    assert molecular.x.size == 52
    assert atomic.x.size == 62
    assert molecular.vr.size == 13
    assert molecular.vx.size == 26
    assert atomic.vr.size == 14
    assert atomic.vx.size == 28
    np.testing.assert_allclose(molecular.Tnorm, 18.975268292970483, rtol=1e-12)
    np.testing.assert_allclose(atomic.Tnorm, 220.36257660020053, rtol=1e-12)
    np.testing.assert_allclose([molecular.vr[-1], molecular.vx[-1]], [3.5, 3.5])
    np.testing.assert_allclose([atomic.vr[-1], atomic.vx[-1]], [3.5, 3.5])
    np.testing.assert_allclose(
        targeted_e0, [0.006, 0.012899558863838525, 0.033, 0.04], rtol=1e-12
    )
    assert targeted_e0[-1] < native_tnorm * native_vr[0] ** 2
    assert atomic.Tnorm == native_tnorm
    np.testing.assert_array_equal(atomic.x, native_x)
    assert np.all(np.isin(native_vr, atomic.vr))
    assert np.all(np.isin(native_vx, atomic.vx))
    assert np.all(augmented_diff.dvr_vol > 0.0)
    assert np.all(augmented_diff.dvx > 0.0)
    for energy in targeted_e0:
        node = np.sqrt(energy / native_tnorm)
        assert np.any(np.isclose(atomic.vr, node, rtol=1e-13, atol=1e-14))
        assert np.any(np.isclose(atomic.vx, -node, rtol=1e-13, atol=1e-14))


def test_wall_temperature_changes_calculated_energy_nodes_monotonically():
    molecular = KineticMesh.__new__(KineticMesh)
    vx, vr, tnorm = molecular.create_vr_vx_mesh(
        6,
        np.array([20.0, 30.0]),
        E0=np.array([0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0]),
    )
    differentials = VSpace_Differentials(vr, vx)
    _, nominal = kn1d_module._wall_maxwellian_and_atomic_e0(
        vr, vx, tnorm, 2, CONST.TWALL, "pchip", differentials
    )
    _, hotter = kn1d_module._wall_maxwellian_and_atomic_e0(
        vr, vx, tnorm, 2, 4.0 * CONST.TWALL, "pchip", differentials
    )
    assert nominal.size == hotter.size
    assert np.all(hotter > nominal)


def test_energy_resolution_diagnostic_uses_atomic_reference_convention():
    mesh = KineticMesh.__new__(KineticMesh)
    vx, vr, tnorm = mesh.create_vr_vx_mesh(
        8, np.array([20.0, 30.0]), E0=np.array([0.02, 0.2])
    )
    differentials = VSpace_Differentials(vr, vx)
    distribution = np.exp(-(vr[:, None] ** 2 + vx[None, :] ** 2))
    energy, weights = distribution_energy_weights(
        distribution, vr, vx, differentials, tnorm
    )
    np.testing.assert_allclose(
        energy, tnorm * (vr[:, None] ** 2 + vx[None, :] ** 2), rtol=0.0, atol=0.0
    )
    diagnostic = assess_distribution_energy_resolution(
        distribution, vr, vx, differentials, tnorm, np.array([0.02, 0.2])
    )
    assert diagnostic["positive_energy_weight"] == np.sum(weights)
    assert diagnostic["selected_node_count"] == 2
    assert np.isfinite(diagnostic["nearest_log_distance_to_peak"])
