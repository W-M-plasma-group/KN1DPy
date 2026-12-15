from types import SimpleNamespace

import numpy as np
import pytest

from KN1DPy.kinetic_h import KineticH
from KN1DPy.kinetic_h2 import KineticH2
from scripts.num020_projection_study import project_positive
from scripts.num020_shifted_experiment import ShiftedProjectionExperiment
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
