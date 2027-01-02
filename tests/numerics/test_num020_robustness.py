from types import SimpleNamespace

import numpy as np
import pytest

from KN1DPy.kinetic_h import KineticH
from KN1DPy.kinetic_h2 import KineticH2
from scripts.num020_certified_projection import certified_face_projection, exact_hull, residual_metrics
from scripts.num020_feasibility_audit import moment_bounds
from scripts.num020_projection_study import project_positive
from scripts.num020_shifted_experiment import RemapProjectionExperiment, ShiftedProjectionExperiment
from scripts.num020_transport_audit import transport_metrics
from scripts.num020_transport_comparison import slab


def test_transport_audit_checks_both_directions_and_upwind_endpoint():
    x = np.array([0.0, 1.0])
    vx = np.array([-1.0, 1.0])
    alpha = np.array([[[1.0, 3.0], [1.0, 1.0]]])
    result = transport_metrics(x, vx, alpha)
    assert result["violations_positive"] == 0
    assert result["violations_negative"] == 1
    assert result["negative_attenuation_negative"] == 1
    assert result["minimum_attenuation"] < 0


def test_combined_positive_losses_can_cross_trapezoid_positivity_limit():
    x = np.array([0.0, 1.0])
    vx = np.array([-1.0, 1.0])
    loss = np.full((1, 2, 2), 1.2)
    assert transport_metrics(x, vx, loss)["minimum_attenuation"] > 0
    result = transport_metrics(x, vx, loss + loss)
    assert result["negative_attenuation_positive"] == 1
    assert result["negative_attenuation_negative"] == 1


@pytest.mark.parametrize("solver_class", [KineticH, KineticH2])
def test_guard_rejects_negative_direction_violation(solver_class):
    solver = solver_class.__new__(solver_class)
    solver.mesh = SimpleNamespace(x=np.array([0.0, 1.0]), vx=np.array([-1.0, 1.0]))
    solver.nvr, solver.nvx, solver.nx = 1, 2, 2
    solver.vx_pos, solver.vx_neg = np.array([1]), np.array([0])
    solver.Errors = SimpleNamespace()
    solver.debrief = 0
    solver.prompt = ""
    solver.vth = 1.0
    solver.Internal = SimpleNamespace(Sn=np.zeros((1, 2, 2)), fw_hat=np.ones((1, 2)))
    alpha = np.array([[[1.0, 3.0], [1.0, 1.0]]])
    with pytest.raises(Exception, match="x mesh spacing is too large"):
        solver._test_grid_spacing(alpha)
    if solver_class is KineticH:
        coeffs = solver._compute_mesh_equation_coefficients(alpha)
    else:
        coeffs = solver._compute_mesh_equation_coefficients(alpha, np.zeros(2))
    assert coeffs.C[0, 0, 1] < 0


@pytest.mark.parametrize("solver_class", [KineticH, KineticH2])
def test_vectorized_mesh_coefficients_match_original_scalar_recurrence(solver_class):
    solver = solver_class.__new__(solver_class)
    solver.nvr, solver.nvx, solver.nx = 2, 5, 4
    solver.mesh = SimpleNamespace(
        x=np.array([0.0, 0.2, 0.65, 1.4]),
        vx=np.array([-2.0, -0.7, 0.0, 0.4, 1.8]),
    )
    solver.vx_pos = np.flatnonzero(solver.mesh.vx > 0)
    solver.vx_neg = np.flatnonzero(solver.mesh.vx < 0)
    solver.Internal = SimpleNamespace(
        Sn=np.arange(40, dtype=float).reshape(2, 5, 4) / 13,
        fw_hat=np.arange(10, dtype=float).reshape(2, 5) / 7,
    )
    alpha = np.arange(40, dtype=float).reshape(2, 5, 4) / 19 + 0.3
    source = np.array([0.2, 0.7, 0.1, 0.5])
    if solver_class is KineticH2:
        solver.vth = 1.7
        actual = solver._compute_mesh_equation_coefficients(alpha, source)
    else:
        actual = solver._compute_mesh_equation_coefficients(alpha)

    expected = [np.zeros((2, 5, 4)) for _ in range(6)]
    Ak, Bk, Ck, Dk, Fk, Gk = expected
    for k in range(3):
        dx = solver.mesh.x[k + 1] - solver.mesh.x[k]
        for j in solver.vx_pos:
            denom = 2 * solver.mesh.vx[j] + dx * alpha[:, j, k + 1]
            Ak[:, j, k] = (2 * solver.mesh.vx[j] - dx * alpha[:, j, k]) / denom
            Bk[:, j, k] = dx / denom
            if solver_class is KineticH2:
                Fk[:, j, k] = dx * solver.Internal.fw_hat[:, j] * (source[k + 1] + source[k]) / (solver.vth * denom)
            else:
                Fk[:, j, k] = dx * (solver.Internal.Sn[:, j, k + 1] + solver.Internal.Sn[:, j, k]) / denom
        for j in solver.vx_neg:
            denom = -2 * solver.mesh.vx[j] + dx * alpha[:, j, k]
            Ck[:, j, k + 1] = (-2 * solver.mesh.vx[j] - dx * alpha[:, j, k + 1]) / denom
            Dk[:, j, k + 1] = dx / denom
            if solver_class is KineticH2:
                Gk[:, j, k + 1] = dx * solver.Internal.fw_hat[:, j] * (source[k + 1] + source[k]) / (solver.vth * denom)
            else:
                Gk[:, j, k + 1] = dx * (solver.Internal.Sn[:, j, k + 1] + solver.Internal.Sn[:, j, k]) / denom
    for actual_array, expected_array in zip(
        (actual.A, actual.B, actual.C, actual.D, actual.F, actual.G), expected
    ):
        np.testing.assert_array_equal(actual_array, expected_array)


def test_positive_projection_preserves_feasible_moments_and_detects_infeasible():
    vr = np.array([0.3, 0.8])
    vx = np.array([-0.8, -0.3, 0.3, 0.8])
    velocity = np.broadcast_to(vx, (vr.size, vx.size)).ravel()
    energy = (vr[:, None] ** 2 + vx**2).ravel()
    positive = np.arange(1, 9, dtype=float)
    positive /= positive.sum()
    u, e = positive @ velocity, positive @ energy
    status, unchanged, _ = project_positive(positive, vr, vx, u, e)
    assert status == "optimal"
    np.testing.assert_array_equal(unchanged, positive)
    signed = positive.copy()
    signed[0] -= 0.2
    signed[-1] += 0.2
    status, output, _ = project_positive(signed, vr, vx, u, e)
    assert status.startswith("optimal")
    assert np.min(output) >= 0
    np.testing.assert_allclose([output.sum(), output @ velocity, output @ energy],
                               [1, u, e], atol=1e-10, rtol=0)
    status, output, _ = project_positive(signed, vr, vx, 0.0, 0.1)
    assert status == "infeasible"
    assert output is None


def test_positive_projection_reports_targets_just_below_the_moment_hull():
    vr = np.array([0.3, 0.8])
    vx = np.array([-0.8, -0.3, 0.3, 0.8])
    weights = np.full(vr.size * vx.size, 1 / (vr.size * vx.size))
    minimum_energy = vr[0]**2 + vx[1]**2
    status, result, _ = project_positive(weights, vr, vx, 0.0, minimum_energy - 1e-11)
    assert status == "infeasible"
    assert result is None


def test_positive_projection_reports_roundoff_boundary_ambiguity():
    vr = np.array([0.3, 0.8])
    vx = np.array([-0.8, -0.3, 0.3, 0.8])
    weights = np.full(vr.size * vx.size, 1 / (vr.size * vx.size))
    low, _ = moment_bounds(vr, vx, 0.0)
    status, result, _ = project_positive(weights, vr, vx, 0.0, np.nextafter(low, -np.inf))
    assert status == "boundary_indeterminate"
    assert result is None


@pytest.mark.parametrize("gap", [0.0, 1e-14, 1e-12, 1.0])
def test_certified_projection_preserves_moments_and_satisfies_kkt(gap):
    vr = np.array([0.25, 0.5, 1.0])
    vx = np.array([-1.0, -0.5, -0.25, 0.25, 0.5, 1.0])
    rng = np.random.default_rng(42)
    before = rng.random(vr.size * vx.size)
    before /= before.sum()
    u = 0.1
    low, high = exact_hull(vr, vx, u)
    energy_target = float(low + gap * (high - low))
    status, result = certified_face_projection(before, vr, vx, u, energy_target)
    assert status == "certified_optimal"
    velocity = np.broadcast_to(vx, (vr.size, vx.size)).ravel()
    energy = (vr[:, None]**2 + vx**2).ravel()
    residual, tolerance = residual_metrics(result, velocity, energy, u, energy_target)
    assert result.min() >= 0
    assert np.all(np.abs(residual) <= tolerance)
    if 0 < gap < 1:
        support = np.flatnonzero(result)
        a = np.vstack((np.ones(result.size), velocity, energy))
        dual = np.linalg.solve(a[:, support].T, result[support] - before[support])
        assert np.max((before + a.T @ dual)[result == 0]) < 1e-12


def test_certified_projection_separates_infeasibility_and_unsupported_face():
    vr = np.array([0.25, 0.5, 1.0])
    vx = np.array([-1.0, -0.5, -0.25, 0.25, 0.5, 1.0])
    before = np.random.default_rng(42).random(vr.size * vx.size)
    before /= before.sum()
    low, high = exact_hull(vr, vx, 0.1)
    status, result = certified_face_projection(
        before, vr, vx, 0.1, np.nextafter(float(low), -np.inf))
    assert status == "energy_outside_hull" and result is None
    status, result = certified_face_projection(before, vr, vx, 0.1, float((low + high) / 2))
    assert status.startswith("uncertified") and result is None


def test_certified_projection_handles_more_than_three_active_nodes():
    vr = np.array([0.25, 0.5, 0.75, 0.99, 1.0])
    vx = np.array([-1.0, -0.99, -0.5, 0.5, 0.99, 1.0])
    before = np.random.default_rng(0).random(vr.size * vx.size)
    before /= before.sum()
    u = 0.1
    low, high = exact_hull(vr, vx, u)
    target = float(high - 1e-4 * (high - low))
    status, result = certified_face_projection(before, vr, vx, u, target)
    assert status == "certified_optimal"
    support = np.flatnonzero(result)
    assert support.size > 3
    velocity = np.broadcast_to(vx, (vr.size, vx.size)).ravel()
    energy = (vr[:, None]**2 + vx**2).ravel()
    residual, tolerance = residual_metrics(result, velocity, energy, u, target)
    assert np.all(np.abs(residual) <= tolerance) and result.min() >= 0
    a = np.vstack((np.ones(result.size), velocity, energy))
    dual, *_ = np.linalg.lstsq(a[:, support].T, result[support] - before[support], rcond=None)
    np.testing.assert_allclose(a[:, support].T @ dual, result[support] - before[support],
                               atol=1e-12, rtol=0)
    assert np.max((before + a.T @ dual)[result == 0]) < 1e-12


def test_shifted_diagnostic_records_small_negatives_and_preserves_noop(tmp_path):
    positive = np.array([[0.5, 0.5], [0.0, 0.0]])
    small_negative = positive.copy()
    small_negative[1, 0] = -1e-14
    results = iter([(small_negative, 1.0), (small_negative, 1.0)])
    module = SimpleNamespace(compensate_distribution=lambda *args, **kwargs: next(results))
    experiment = ShiftedProjectionExperiment(tmp_path / "stats.json")
    experiment.install(module)
    vdiff = SimpleNamespace(volume=np.ones((2, 2)))
    vr, vx = np.array([0.3, 0.8]), np.array([-0.3, 0.3])

    def create(f):
        k = 7
        return module.compensate_distribution(f, vdiff, vr, vx, 1.0, 0.0, 1.0)

    first, _ = create(positive)
    second, _ = create(small_negative)
    experiment.save()
    assert first is small_negative and second is small_negative
    assert experiment.stats["roundoff_negative_unmodified"] == 1
    assert experiment.stats["negative_noop"] == 1
    assert experiment.small_negatives[0]["spatial_index"] == 7
    assert experiment.small_negatives[0]["negative_particle_weight"] == pytest.approx(1e-14)
    assert (tmp_path / "small_negative_slices.csv").is_file()
    assert (tmp_path / "worst_small_negative.npz").is_file()


def test_remap_projection_experiment_preserves_feasible_target(tmp_path):
    vr = np.array([0.3, 0.8])
    vx = np.array([-0.8, -0.3, 0.3, 0.8])
    before = np.full((vr.size, vx.size), 1 / (vr.size * vx.size))
    signed = before.copy()
    signed[0, 0] = -0.05
    module = SimpleNamespace(compensate_distribution=lambda *args, **kwargs: (signed, 0.5))
    experiment = RemapProjectionExperiment(tmp_path / "stats.json")
    experiment.install(module)
    target_energy = 0.6
    output, scale = module.compensate_distribution(
        before, SimpleNamespace(volume=np.ones_like(before)), vr, vx, 1.0, 0.1, target_energy)
    assert scale == 1
    assert output.min() >= 0
    np.testing.assert_allclose([output.sum(), np.sum(output * vx),
                                np.sum(output * (vr[:, None]**2 + vx**2))],
                               [1, 0.1, target_energy], rtol=0, atol=1e-12)
    assert experiment.stats["projected"] == 1


def test_remap_projection_experiment_rejects_infeasible_target(tmp_path):
    vr = np.array([0.3, 0.8])
    vx = np.array([-0.8, -0.3, 0.3, 0.8])
    before = np.full((vr.size, vx.size), 1 / (vr.size * vx.size))
    signed = before.copy()
    signed[0, 0] = -0.05
    module = SimpleNamespace(compensate_distribution=lambda *args, **kwargs: (signed, 0.5))
    experiment = RemapProjectionExperiment(tmp_path / "stats.json")
    experiment.install(module)
    with pytest.raises(RuntimeError, match="target infeasible"):
        module.compensate_distribution(
            before, SimpleNamespace(volume=np.ones_like(before)), vr, vx, 1.0, 0.0, 0.1)
    assert experiment.stats["failure"] == "infeasible"


def test_remap_projection_can_experimentally_include_small_negatives(tmp_path):
    vr = np.array([0.3, 0.8])
    vx = np.array([-0.8, -0.3, 0.3, 0.8])
    before = np.full((vr.size, vx.size), 1 / (vr.size * vx.size))
    signed = before.copy()
    signed[0, 0] = -1e-14
    module = SimpleNamespace(compensate_distribution=lambda *args, **kwargs: (signed, 0.5))
    experiment = RemapProjectionExperiment(tmp_path / "stats.json", project_small=True)
    experiment.install(module)
    output, scale = module.compensate_distribution(
        before, SimpleNamespace(volume=np.ones_like(before)), vr, vx, 1.0, 0.1, 0.6)
    assert scale == 1 and output.min() >= 0
    assert experiment.stats["small_negative_projected"] == 1


def test_shifted_experiment_leaves_existing_roundoff_noop_unchanged(tmp_path):
    calls = []

    def original(f, *_args, **_kwargs):
        calls.append(True)
        return f.copy(), 1.0

    module = SimpleNamespace(compensate_distribution=original)
    experiment = ShiftedProjectionExperiment(tmp_path / "audit.json")
    experiment.install(module)
    f = np.array([[0.2, 0.8]])
    result, scale = module.compensate_distribution(
        f, SimpleNamespace(volume=np.ones((1, 2))), np.array([0.5]),
        np.array([-1.0, 1.0]), 1.0, 0.0, 1.0,
    )
    np.testing.assert_array_equal(result, f)
    assert scale == 1.0
    assert len(calls) == 1 and experiment.stats["projected"] == 0


def test_scalar_transport_alternatives_preserve_positivity_above_trapezoid_limit():
    rows = {row["method"]: row for row in slab(1)}
    assert rows["trapezoid"]["attenuation"] < 0
    assert rows["trapezoid"]["terminal"] < 0
    assert rows["backward_euler"]["terminal"] > 0
    assert rows["exponential"]["terminal"] > 0
    assert rows["exponential"]["absolute_error"] == 0
