import numpy as np
import pytest
from scipy.linalg import null_space
from scipy.optimize import linprog

from scripts.num020_compensation_prototype import evaluate
from scripts.num020_feasibility_audit import feasible, inserted_grid, moment_bounds


@pytest.mark.parametrize("u", [-1.4, -0.3, 0.0, 0.7, 1.4])
def test_discrete_moment_bounds_match_independent_linear_program(u):
    vr = np.array([0.3, 0.8, 1.4])
    vx = np.array([-1.4, -0.8, -0.3, 0.3, 0.8, 1.4])
    velocities = np.broadcast_to(vx, (vr.size, vx.size)).ravel()
    energies = (vr[:, None] ** 2 + vx**2).ravel()
    a = np.vstack((np.ones(velocities.size), velocities))
    low = linprog(energies, A_eq=a, b_eq=[1, u], method="highs")
    high = linprog(-energies, A_eq=a, b_eq=[1, u], method="highs")
    assert low.success and high.success
    np.testing.assert_allclose(moment_bounds(vr, vx, u), [low.fun, -high.fun], rtol=1e-12)
    assert not feasible(vr, vx, u, low.fun - 1e-5)
    assert feasible(vr, vx, u, low.fun)
    assert not feasible(vr, vx, u, -high.fun + 1e-5)


def test_existing_energy_node_does_not_duplicate_candidate_grid():
    vr = np.array([0.3, 0.8])
    vx = np.array([-0.8, -0.3, 0.3, 0.8])
    new_vr, new_vx = inserted_grid(vr, vx, 10.0, 0.9)
    np.testing.assert_allclose(new_vr, vr)
    np.testing.assert_allclose(new_vx, vx)


def test_positive_lp_conserves_feasible_moments_and_rejects_infeasible(tmp_path):
    vr = np.array([0.3, 0.8])
    vx = np.array([-0.8, -0.3, 0.3, 0.8])
    volume = np.ones((vr.size, vx.size))
    velocities = np.broadcast_to(vx, volume.shape).ravel()
    energies = (vr[:, None] ** 2 + vx**2).ravel()
    constraints = np.vstack((np.ones(velocities.size), velocities, energies))
    before = np.full(velocities.size, 1 / velocities.size)
    direction = null_space(constraints)[:, 0]
    after = before + direction
    assert np.min(after) < 0
    target = constraints @ before

    sample = tmp_path / "captured.npz"
    np.savez(sample, vr=vr, vx=vx, volume=volume, before=before.reshape(volume.shape),
             after=after.reshape(volume.shape), vth=1.0, nb=1.0,
             target_vx=target[1], target_energy=target[2])
    rows, _ = evaluate(sample)
    result = next(row for row in rows if row["algorithm"] == "l1_redistribution")
    assert result["status"] == "optimal"
    assert result["negative_cells"] == 0
    assert max(abs(result[k]) for k in ("density_residual", "velocity_residual", "energy_residual")) < 1e-10

    np.savez(sample, vr=vr, vx=vx, volume=volume, before=before.reshape(volume.shape),
             after=after.reshape(volume.shape), vth=1.0, nb=1.0,
             target_vx=0.0, target_energy=0.1)
    rows, _ = evaluate(sample)
    result = next(row for row in rows if row["algorithm"] == "l1_redistribution")
    assert result["status"] == "infeasible"
