from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from KN1DPy.kinetic_h import CollisionType as HCollisionType
from KN1DPy.kinetic_h import KineticH
from KN1DPy.kinetic_h2 import KineticH2
from KN1DPy.kinetic_mesh import KineticMesh
from KN1DPy.kn1d import kn1d
from KN1DPy.make_dvr_dvx import VSpace_Differentials


VR = np.array([0.5, 1.5])
VX = np.array([-2.0, -1.0, 1.0, 2.0])


def _build_solver(solver_name, x, nu, source_strength):
    nvr = VR.size
    nvx = VX.size
    nx = x.size
    differentials = VSpace_Differentials(VR, VX)
    mesh = SimpleNamespace(x=x, vr=VR, vx=VX)
    no_collisions_h = SimpleNamespace(
        H_H_EL=False, H_P_EL=False, H2_H_EL=False, H_P_CX=False, SIMPLE_CX=False
    )
    no_collisions_h2 = SimpleNamespace(
        H2_H2_EL=False, H2_P_EL=False, H2_H_EL=False, H2_P_CX=False, SIMPLE_CX=False
    )
    boundary = np.where(VX > 0.0, 0.8 + 0.1 * VX, 0.0)
    incoming = np.zeros((nvr, nvx, nx))
    incoming[:, VX > 0, 0] = boundary[VX > 0]
    zero = np.zeros(nx)
    gamma_wall = np.zeros((nvr, nvx, nx))

    if solver_name == "H":
        solver = KineticH.__new__(KineticH)
        solver.mesh = mesh
        solver.nvr, solver.nvx, solver.nx = nvr, nvx, nx
        solver.vx_pos = np.flatnonzero(VX > 0)
        solver.vx_neg = np.flatnonzero(VX < 0)
        solver.vth = 1.0
        solver.dvr_vol = differentials.dvr_vol
        solver.dvx = differentials.dvx
        solver.vdiff = differentials
        solver.distribution_integration = "center"
        solver.COLLISIONS = no_collisions_h
        solver.original_H2_H_EL = False
        solver.Internal = SimpleNamespace(
            alpha_ion=np.full(nx, nu),
            Sn=np.full((nvr, nvx, nx), source_strength / (np.sum(differentials.volume))),
        )
        solver.Errors = SimpleNamespace()
        solver.debrief = 0
        solver.debug = 0
        solver.max_gen = 2
        solver.max_seed_iter = 20
        solver.truncate = 1e-8
        solver.ni_correct = False
        solver.return_f_gen0 = False
        solver.return_all_generations = False
        solver.return_fH_gen0 = False

        def run():
            with np.errstate(divide="ignore", invalid="ignore"):
                return solver._run_iteration_scheme(incoming.copy(), zero.copy(), gamma_wall)[0]

        return solver, incoming, boundary, run

    solver = KineticH2.__new__(KineticH2)
    solver.mesh = mesh
    solver.nvr, solver.nvx, solver.nx = nvr, nvx, nx
    solver.vx_pos = np.flatnonzero(VX > 0)
    solver.vx_neg = np.flatnonzero(VX < 0)
    solver.vth = 1.0
    solver.dvr_vol = differentials.dvr_vol
    solver.dvx = differentials.dvx
    solver.vdiff = differentials
    solver.distribution_integration = "center"
    solver.COLLISIONS = no_collisions_h2
    solver.original_H2_H_EL = False
    # Keep this transport-only fixture out of the internal collision-seed loop.
    solver.ni_correct = False
    solver.max_gen = 2
    solver.max_seed_iter = 20
    solver.truncate = 1e-8
    solver.debrief = 0
    solver.debug = 0
    solver.NuLoss = zero.copy()
    fw_hat = np.ones((nvr, nvx)) / np.sum(differentials.volume)
    solver.Internal = SimpleNamespace(
        Alpha_Loss=np.full(nx, nu),
        fw_hat=fw_hat,
    )
    solver.Errors = SimpleNamespace()

    def no_physics_iteration_results(_distribution, method=None):
        return (
            np.ones(nx),
            zero.copy(),
            zero.copy(),
            np.zeros((nvr, nvx, nx)),
            np.ones(nx),
            np.ones(nx),
            zero.copy(),
            zero.copy(),
            zero.copy(),
            np.ones(nx),
        )

    solver._compute_iteration_results = no_physics_iteration_results

    def no_collision_generations(
        fH2, nH2, fH2G, NH2G, _nHP, _gamma_wall, _meq_coeffs, _collision_freqs, _fH2_iterate,
        _generation_representations=None,
    ):
        zero_3d = np.zeros((nvr, nvx, nx))
        moments = SimpleNamespace(
            H2_H2=zero_3d.copy(),
            H2_P=zero_3d.copy(),
            H2_H=zero_3d.copy(),
        )
        return fH2, nH2, fH2G, NH2G, zero_3d.copy(), zero_3d.copy(), moments, 0, None

    solver._run_generations = no_collision_generations

    def run():
        with np.errstate(divide="ignore", invalid="ignore"):
            return solver._run_iteration_scheme(
                incoming.copy(), np.ones(nx), zero.copy(), np.ones(nx),
                np.full(nx, source_strength), gamma_wall, False, False,
            )[0]

    return solver, incoming, boundary, run


def test_velocity_differentials_string_uses_existing_index_ranges():
    text = str(VSpace_Differentials(VR, VX))
    assert "pos index range: 2, 3" in text
    assert "neg index range: 0, 1" in text


def test_h2_side_wall_source_is_written_to_each_spatial_plane():
    solver = KineticH2.__new__(KineticH2)
    solver.nvr, solver.nvx, solver.nx = 2, 4, 3
    solver.Internal = SimpleNamespace(fw_hat=np.ones((2, 4)))
    solver.dvr_vol = np.array([0.5, 1.5])
    solver.dvx = np.ones(4)
    solver.vdiff = VSpace_Differentials(VR, VX)
    solver._debrief_msg = lambda *_args: None
    fH2G = np.ones((2, 4, 3))
    gamma_wall = np.zeros_like(fH2G)
    gamma_wall[:, :, 1] = 2.0
    actual = solver._compute_swall(fH2G, gamma_wall)
    assert np.count_nonzero(actual[:, :, 0]) == 0
    assert np.all(actual[:, :, 1] == actual[0, 0, 1])
    assert np.count_nonzero(actual[:, :, 2]) == 0


def _exact_transport(x, velocity, boundary_value, source, nu, inflow_x):
    distance = np.abs(x - inflow_x)
    if nu == 0.0:
        return boundary_value + source * distance / abs(velocity)
    equilibrium = source / nu
    return equilibrium + (boundary_value - equilibrium) * np.exp(
        -nu * distance / abs(velocity)
    )


def _source_by_velocity(solver_name, solver, source_strength):
    if solver_name == "H":
        return solver.Internal.Sn[:, :, 0]
    return solver.Internal.fw_hat * source_strength


def _check_profile(result, source_by_velocity, boundary, x, nu, inflow_position):
    for velocity_index, velocity in enumerate(VX):
        expected = _exact_transport(
            x,
            velocity,
            boundary[velocity_index],
            source_by_velocity[0, velocity_index],
            nu,
            inflow_position if velocity > 0 else x[-1],
        )
        np.testing.assert_allclose(
            result[0, velocity_index], expected,
            rtol=2e-12,
            atol=64 * np.finfo(float).eps * max(1.0, float(np.max(np.abs(expected)))),
        )


def test_collisionless_propagation_preserves_both_inflow_directions():
    x = np.linspace(0.0, 1.0, 6)

    for solver_name in ("H", "H2"):
        solver, _, boundary, run = _build_solver(solver_name, x, 0.0, 0.0)
        result = run()
        _check_profile(result, _source_by_velocity(solver_name, solver, 0.0), boundary, x, 0.0, x[0])


def test_absorption_uses_trapezoidal_attenuation_and_positivity_guard():
    dx = 1.8
    x = np.array([0.0, dx, 2.0 * dx])
    nu = 1.0
    eta = nu * dx / np.min(np.abs(VX))
    attenuation = (1.0 - eta / 2.0) / (1.0 + eta / 2.0)
    assert attenuation > 0.0

    for solver_name in ("H", "H2"):
        _, _, boundary, run = _build_solver(solver_name, x, nu, 0.0)
        result = run()
        for velocity_index, velocity in enumerate(VX):
            steps = np.arange(x.size) if velocity > 0 else np.arange(x.size - 1, -1, -1)
            velocity_eta = nu * dx / abs(velocity)
            velocity_attenuation = (1.0 - velocity_eta / 2.0) / (1.0 + velocity_eta / 2.0)
            expected = boundary[velocity_index] * velocity_attenuation**steps
            np.testing.assert_allclose(result[0, velocity_index], expected, rtol=2e-13, atol=0.0)
            assert np.all(result[0, velocity_index] >= 0.0)
            if boundary[velocity_index] > 0.0:
                assert np.all(result[0, velocity_index] > 0.0)

    excessive_x = np.array([0.0, 2.1])
    for solver_name in ("H", "H2"):
        _, _, _, run = _build_solver(solver_name, excessive_x, nu, 0.0)
        with pytest.raises(Exception, match="x mesh spacing is too large"):
            run()


@pytest.mark.parametrize("solver_name", ["H", "H2"])
@pytest.mark.parametrize("direction", [-1, 1])
def test_spacing_guard_checks_upstream_loss_and_nonuniform_cells(solver_name, direction):
    x = np.array([0.0, 0.4, 1.4])
    solver, _, _, _ = _build_solver(solver_name, x, 0.0, 0.0)
    loss = np.ones((VR.size, VX.size, x.size))
    j = np.flatnonzero(VX == direction)[0]
    upstream = 2 if direction < 0 else 1
    loss[0, j, upstream] = 2.0
    solver._test_grid_spacing(loss)
    assert solver.Errors.Max_dx[1] == pytest.approx(1.0)
    loss[0, j, upstream] = 2.01
    with pytest.raises(Exception, match="x mesh spacing is too large"):
        solver._test_grid_spacing(loss)


@pytest.mark.parametrize("solver_name", ["H", "H2"])
def test_spacing_guard_symmetric_loss_boundary_and_zero_loss(solver_name):
    x = np.array([0.0, 0.5, 1.5])
    solver, _, _, _ = _build_solver(solver_name, x, 0.0, 0.0)
    loss = np.full((VR.size, VX.size, x.size), 2.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        solver._test_grid_spacing(np.zeros_like(loss))
        solver._test_grid_spacing(loss)
    np.testing.assert_allclose(solver.Errors.Max_dx, [1.0, 1.0])
    loss[:, :, :] = 2.02
    with pytest.raises(Exception, match="x mesh spacing is too large"):
        solver._test_grid_spacing(loss)


def test_atomic_spacing_warn_policy_is_explicit_and_compact():
    x = np.array([0.0, 0.5, 1.5])
    solver, _, _, _ = _build_solver("H", x, 0.0, 0.0)
    solver.grid_spacing_policy = "warn"
    solver.grid_spacing_history = []
    loss = np.full((VR.size, VX.size, x.size), 2.02)
    with pytest.warns(RuntimeWarning, match="1/2 intervals") as captured:
        solver._test_grid_spacing(loss)
        solver._test_grid_spacing(loss)
    assert len(captured) == 1
    assert len(solver.grid_spacing_history) == 2
    assert solver.grid_spacing_history[0]["violating_intervals"] == [1]
    assert solver.grid_spacing_history[0]["max_ratio"] == pytest.approx(1.01)


def test_public_spacing_warning_policy_is_explicit_for_center(monkeypatch):
    import importlib

    kn1d_module = importlib.import_module("KN1DPy.kn1d")
    x = np.array([0.0, 1.0])
    config_path = Path(__file__).resolve().parents[2] / "config.toml"
    mesh_reached = []

    def stop_at_mesh(*args, **kwargs):
        mesh_reached.append(True)
        raise RuntimeError("mesh construction reached")

    monkeypatch.setattr(kn1d_module, "KineticMesh", stop_at_mesh)
    with pytest.raises(RuntimeError, match="mesh construction reached"):
        kn1d(
            x=x,
            xlimiter=1.0,
            xsep=0.5,
            GaugeH2=0.0,
            mu=2,
            Ti=np.ones_like(x),
            Te=np.ones_like(x),
            n=np.ones_like(x),
            vxi=np.zeros_like(x),
            LC=np.ones_like(x),
            PipeDia=np.zeros_like(x),
            config_path=str(config_path),
            distribution_integration="center",
            atomic_spacing_policy="warn",
        )
    assert mesh_reached == [True]


def test_constant_source_and_combined_source_loss_match_analytic_transport():
    x = np.linspace(0.0, 1.0, 9)
    source_strength = 0.6

    for solver_name in ("H", "H2"):
        for nu in (0.0, 0.4):
            solver, _, boundary, run = _build_solver(solver_name, x, nu, source_strength)
            result = run()
            source_by_velocity = _source_by_velocity(solver_name, solver, source_strength)
            if nu == 0.0:
                _check_profile(result, source_by_velocity, boundary, x, nu, x[0])
                continue

            dx = x[1] - x[0]
            for velocity_index, velocity in enumerate(VX):
                eta = nu * dx / abs(velocity)
                attenuation = (1.0 - eta / 2.0) / (1.0 + eta / 2.0)
                equilibrium = source_by_velocity[0, velocity_index] / nu
                steps = np.arange(x.size) if velocity > 0 else np.arange(x.size - 1, -1, -1)
                expected = equilibrium + (boundary[velocity_index] - equilibrium) * attenuation**steps
                np.testing.assert_allclose(result[0, velocity_index], expected, rtol=2e-12, atol=0.0)


def test_combined_source_loss_converges_under_spatial_refinement():
    source_strength = 0.6
    nu = 0.5

    for solver_name in ("H", "H2"):
        maximum_errors = []
        for intervals in (8, 16, 32):
            x = np.linspace(0.0, 1.0, intervals + 1)
            solver, _, boundary, run = _build_solver(solver_name, x, nu, source_strength)
            result = run()
            source_by_velocity = _source_by_velocity(solver_name, solver, source_strength)
            errors = []
            for velocity_index, velocity in enumerate(VX):
                expected = _exact_transport(
                    x,
                    velocity,
                    boundary[velocity_index],
                    source_by_velocity[0, velocity_index],
                    nu,
                    x[0] if velocity > 0 else x[-1],
                )
                errors.append(np.max(np.abs(result[0, velocity_index] - expected)))
            maximum_errors.append(max(errors))

        assert all(
            maximum_errors[index + 1] < maximum_errors[index]
            for index in range(len(maximum_errors) - 1)
        )
from importlib import import_module


@pytest.mark.parametrize("solver_name", ["H", "H2"])
@pytest.mark.parametrize("method", ["center", "pchip"])
def test_signed_generation_density_preserved_and_zero_lines_skipped(monkeypatch, solver_name, method):
    module = import_module("KN1DPy.kinetic_h" if solver_name == "H" else "KN1DPy.kinetic_h2")
    solver_type = KineticH if solver_name == "H" else KineticH2
    solver = solver_type.__new__(solver_type)
    solver.nvr, solver.nvx, solver.nx = VR.size, VX.size, 3
    solver.mesh = SimpleNamespace(vr=VR, vx=VX, Tnorm=1.0, Ti=np.ones(3))
    solver.vth, solver.mu = 2.0, 2
    solver.dvr_vol = VSpace_Differentials(VR, VX).dvr_vol
    solver.dvx = VSpace_Differentials(VR, VX).dvx
    solver.vdiff = VSpace_Differentials(VR, VX)
    solver.distribution_integration = method
    solver._pchip_maxwellian_cache = None
    solver._debrief_msg = lambda *_args, **_kwargs: None
    solver.vxi = np.zeros(3)
    solver.COLLISIONS = (
        SimpleNamespace(H_H_EL=True, H_P_EL=True, H2_H_EL=False)
        if solver_name == "H"
        else SimpleNamespace(H2_H2_EL=True, H2_P_EL=True, H2_H_EL=False)
    )
    generation_density = np.array([-2.0, 0.0, 3.0])
    generation = np.empty((VR.size, VX.size, 3))
    generation[:, :, 0] = -1.0
    generation[:, :, 1] = 0.0
    generation[:, :, 2] = 1.5
    if solver_name == "H":
        target_density = generation_density.copy()
    else:
        target_density = generation_density.copy()

    def moments(line, *_args, **kwargs):
        assert kwargs["method"] == "center"
        density = 2.0 * line[0, 0]
        return {
            "density": density,
            "axial_flux": 0.5 * density,
            "total_random_energy": 0.75 * density,
        }

    captured = []

    def maxwellian(_vr, _vx, temperature, drift, *_args, **_kwargs):
        captured.append((np.array(temperature), np.array(drift)))
        return np.ones((VR.size, VX.size, 3))

    monkeypatch.setattr(module, "integrate_distribution_moments", moments)
    monkeypatch.setattr(module, "create_shifted_maxwellian", maxwellian)
    result = (
        solver._compute_mh_values(generation, target_density)
        if solver_name == "H"
        else solver._compute_mh_values(generation, target_density)
    )
    distributions = (result.H_H, result.H_P) if solver_name == "H" else (result.H2_H2, result.H2_P)
    assert len(captured) == 2
    expected_drifts = (
        ([1.0, 0.0, 1.0], [0.5, 0.0, 0.5])
        if solver_name == "H"
        else ([1.0, 0.0, 1.0], [2.0 / 3.0, 0.0, 2.0 / 3.0])
    )
    for (temperature, drift), expected_drift in zip(captured, expected_drifts):
        assert temperature.shape == (3,)
        np.testing.assert_allclose(drift, expected_drift)
        assert temperature[0] == pytest.approx(temperature[2])
    for distribution in distributions:
        assert np.all(distribution[:, :, 0] == -2.0)
        assert np.all(distribution[:, :, 1] == 0.0)
        assert np.all(distribution[:, :, 2] == 3.0)


@pytest.mark.parametrize("solver_name", ["H", "H2"])
def test_background_moments_retain_negative_density_without_normalizing(monkeypatch, solver_name):
    module = import_module("KN1DPy.kinetic_h" if solver_name == "H" else "KN1DPy.kinetic_h2")
    solver_type = KineticH if solver_name == "H" else KineticH2
    solver = solver_type.__new__(solver_type)
    solver.nx = 2
    solver.mesh = SimpleNamespace(vr=VR, vx=VX)
    solver.dvr_vol = VSpace_Differentials(VR, VX).dvr_vol
    solver.dvx = VSpace_Differentials(VR, VX).dvx
    solver.vdiff = VSpace_Differentials(VR, VX)
    solver.distribution_integration = "center"
    solver.vth, solver.mu = 1.0, 2
    solver._debrief_msg = lambda *_args, **_kwargs: None
    moments = SimpleNamespace(nH=np.zeros(2), VxH=np.zeros(2), TH=np.ones(2))
    if solver_name == "H":
        solver.H2_Moments = SimpleNamespace(nH2=np.zeros(2), VxH2=np.zeros(2), TH2=np.ones(2))
    else:
        solver.H_Moments = moments
    distribution = np.zeros((VR.size, VX.size, 2))
    distribution[:, :, 0] = -1.0

    def negative_moments(line, *_args, **_kwargs):
        if not np.any(line):
            return {"density": 0.0, "axial_flux": 0.0}
        return {"density": -2.0, "axial_flux": -0.5}

    monkeypatch.setattr(module, "integrate_distribution_moments", negative_moments)
    if solver_name == "H":
        solver._compute_fh2_moments(distribution)
        background = solver.H2_Moments
        density_name, drift_name, temperature_name = "nH2", "VxH2", "TH2"
    else:
        solver._compute_fh_moments(distribution)
        background = solver.H_Moments
        density_name, drift_name, temperature_name = "nH", "VxH", "TH"
    assert getattr(background, density_name)[0] == -2.0
    assert getattr(background, drift_name)[0] == 0.0
    assert getattr(background, temperature_name)[0] == 1.0


@pytest.mark.parametrize("solver_name", ["H", "H2"])
def test_elastic_frequency_activation_uses_profile_level_positive_condition(monkeypatch, solver_name):
    module = import_module("KN1DPy.kinetic_h" if solver_name == "H" else "KN1DPy.kinetic_h2")
    solver_type = KineticH if solver_name == "H" else KineticH2
    solver = solver_type.__new__(solver_type)
    solver.nvr, solver.nvx, solver.nx = VR.size, VX.size, 2
    solver.COLLISIONS = SimpleNamespace(H_P_EL=True, H2_H_EL=True, H_H_EL=True,
                                        H2_P_EL=True, H2_H2_EL=True)
    monkeypatch.setattr(module, "integrate_distribution_moments", lambda *_a, **_k: pytest.fail("moments should not run"))
    result = solver._compute_omega_values(np.ones((VR.size, VX.size, 2)), np.array([1.0, -0.1]))
    fields = (
        (result.H_H, result.H_P, result.H_H2)
        if solver_name == "H"
        else (result.H2_H2, result.H2_P, result.H2_H)
    )
    assert all(np.all(value == 0.0) for value in fields)


def test_atomic_h2_activity_mask_still_limits_only_h_h2_frequency(monkeypatch):
    import KN1DPy.kinetic_h as module

    solver = KineticH.__new__(KineticH)
    solver.nvr, solver.nvx, solver.nx = VR.size, VX.size, 3
    solver.mesh = SimpleNamespace(vr=VR, vx=VX)
    solver.vth = 1.0
    solver.dvr_vol = VSpace_Differentials(VR, VX).dvr_vol
    solver.dvx = VSpace_Differentials(VR, VX).dvx
    solver.vdiff = VSpace_Differentials(VR, VX)
    solver.distribution_integration = "center"
    solver.DeltaVx_tol = 1e-8
    solver.vxi = np.zeros(3)
    solver._debrief_msg = lambda *_args, **_kwargs: None
    solver.COLLISIONS = SimpleNamespace(H_P_EL=False, H2_H_EL=True, H_H_EL=False)
    solver.H2_Moments = SimpleNamespace(nH2=np.array([10.0, 0.0, 2.0]), VxH2=np.zeros(3))
    solver.Internal = SimpleNamespace(Alpha_H_H2=np.ones((VR.size, VX.size, 3)))
    result = solver._compute_omega_values(np.ones((VR.size, VX.size, 3)), np.ones(3))
    assert result.H_H2[0] > 0.0
    assert result.H_H2[1] == 0.0
    assert result.H_H2[2] > 0.0
