from types import SimpleNamespace

import numpy as np
import pytest

import KN1DPy.kinetic_h as atomic_module
import KN1DPy.kinetic_h2 as molecular_module
from KN1DPy.distribution_integration import HybridPCHIPDistribution, integrate_distribution_moments
from test_simplified_cx_hybrid import (
    VDIFF, VR, VX, _atomic_solver, _molecular_solver, _nonmaxwellian,
)


@pytest.mark.parametrize("kind", ("atomic", "molecular"))
def test_internal_generation_is_identical_for_both_outer_methods(kind):
    def run(method):
        solver = _atomic_solver(method=method) if kind == "atomic" else _molecular_solver(method=method)
        if kind == "atomic":
            solver._compute_alpha_cx()
        else:
            nHP = np.array([1.6e18, 2.3e18])
            THP = np.array([1.5, 2.0])
            solver._compute_alpha_cx(nHP, THP)
            solver._compute_swall = lambda *args, **kwargs: np.zeros(
                (solver.nvr, solver.nvx, solver.nx)
            )
        solver.vx_pos = np.flatnonzero(VX > 0.0)
        solver.vx_neg = np.flatnonzero(VX < 0.0)
        solver.max_gen = 8
        solver.truncate = 0.005
        solver._debrief_msg = lambda *args, **kwargs: None
        shape = (solver.nvr, solver.nvx, solver.nx)
        zero = np.zeros(shape)
        solver._compute_mh_values = lambda *args, **kwargs: SimpleNamespace(
            H_H=zero, H_P=zero, H_H2=zero,
            H2_H=zero, H2_P=zero, H2_H2=zero,
        )
        coefficients = SimpleNamespace(
            A=zero, C=zero, B=np.full(shape, 1e-3), D=np.full(shape, 1e-3),
        )
        frequencies = SimpleNamespace(
            H_H=zero, H_P=zero, H_H2=zero,
            H2_H=zero, H2_P=zero, H2_H2=zero,
        )
        initial = _nonmaxwellian()
        density = np.array([
            integrate_distribution_moments(
                initial[:, :, k], VR, VX, ("density",), vdiff=VDIFF,
                method="center",
            )["density"] for k in range(solver.nx)
        ])
        history = np.zeros((solver.nx, solver.max_gen + 1))
        history[:, 0] = density
        if kind == "atomic":
            result = solver._run_generations(
                initial.copy(), density.copy(), initial.copy(), history,
                coefficients, frequencies, False,
            )
            generation_count = result[6]
        else:
            result = solver._run_generations(
                initial.copy(), density.copy(), initial.copy(), history,
                nHP, zero, coefficients, frequencies, True,
            )
            generation_count = result[7]
        return result, generation_count

    center, center_count = run("center")
    hybrid, hybrid_count = run("pchip")
    assert center_count == hybrid_count
    assert center_count > 0
    for center_value, hybrid_value in zip(center, hybrid):
        if isinstance(center_value, np.ndarray):
            np.testing.assert_array_equal(hybrid_value, center_value)


@pytest.mark.parametrize("kind", ("atomic", "molecular"))
def test_center_generation_loop_keeps_center_density_path(kind):
    solver = _atomic_solver(method="center") if kind == "atomic" else _molecular_solver(method="center")
    nHP = None
    if kind == "atomic":
        solver._compute_alpha_cx()
    else:
        nHP = np.array([1.6e18, 2.3e18])
        solver._compute_alpha_cx(nHP, np.array([1.5, 2.0]))
        solver._compute_swall = lambda *args, **kwargs: np.zeros(
            (solver.nvr, solver.nvx, solver.nx)
        )
    solver.vx_pos = np.flatnonzero(VX > 0.0)
    solver.vx_neg = np.flatnonzero(VX < 0.0)
    solver.max_gen = 8
    solver.truncate = 0.005
    solver._debrief_msg = lambda *args, **kwargs: None
    zero = np.zeros((solver.nvr, solver.nvx, solver.nx))
    solver._compute_mh_values = lambda *args, **kwargs: SimpleNamespace(
        H_H=zero, H_P=zero, H_H2=zero,
        H2_H=zero, H2_P=zero, H2_H2=zero,
    )
    coefficients = SimpleNamespace(
        A=zero, C=zero, B=np.full_like(zero, 1e-3), D=np.full_like(zero, 1e-3),
    )
    collision_freqs = SimpleNamespace(
        H_H=zero, H_P=zero, H_H2=zero,
        H2_H=zero, H2_P=zero, H2_H2=zero,
    )
    initial = _nonmaxwellian()
    density = np.array([
        integrate_distribution_moments(
            initial[:, :, k], VR, VX, ("density",),
            vdiff=VDIFF, method="center",
        )["density"] for k in range(solver.nx)
    ])
    accumulated = initial.copy()
    density_history = np.zeros((solver.nx, solver.max_gen + 1))
    density_history[:, 0] = density
    if kind == "atomic":
        result = solver._run_generations(
            accumulated, density.copy(), initial.copy(), density_history,
            coefficients, collision_freqs, False, None,
        )
        generations, final_density = result[6], result[1]
    else:
        result = solver._run_generations(
            accumulated, density.copy(), initial.copy(), density_history,
            nHP, zero, coefficients, collision_freqs, True, None,
        )
        generations, final_density = result[7], result[1]
    assert generations > 0
    for k in range(solver.nx):
        direct = integrate_distribution_moments(
            accumulated[:, :, k], VR, VX, ("density",),
            vdiff=VDIFF, method="center",
        )["density"]
        np.testing.assert_allclose(final_density[k], direct, rtol=2e-13)


@pytest.mark.parametrize("kind", ("atomic", "molecular"))
def test_pchip_outer_selection_keeps_generation_bookkeeping_center(
    kind, monkeypatch,
):
    solver = _atomic_solver(method="pchip") if kind == "atomic" else _molecular_solver(method="pchip")
    module = atomic_module if kind == "atomic" else molecular_module
    calls = []
    original_integrator = module.integrate_distribution_moments

    def recording_integrator(*args, **kwargs):
        calls.append(kwargs.get("method", "center"))
        return original_integrator(*args, **kwargs)

    monkeypatch.setattr(module, "integrate_distribution_moments", recording_integrator)
    original_batch_integrator = module.integrate_center_distribution_batch

    def recording_batch_integrator(*args, **kwargs):
        calls.append("center")
        return original_batch_integrator(*args, **kwargs)

    monkeypatch.setattr(
        module, "integrate_center_distribution_batch", recording_batch_integrator
    )
    solver.vx_pos = np.flatnonzero(VX > 0.0)
    solver.vx_neg = np.flatnonzero(VX < 0.0)
    solver.max_gen = 2
    solver.truncate = 0.0
    solver._debrief_msg = lambda *args, **kwargs: None
    shape = (solver.nvr, solver.nvx, solver.nx)
    zero = np.zeros(shape)
    solver._compute_beta_cx = lambda *args, **kwargs: zero.copy()
    solver._compute_mh_values = lambda *args, **kwargs: SimpleNamespace(
        H_H=zero, H_P=zero, H_H2=zero,
        H2_H=zero, H2_P=zero, H2_H2=zero,
    )
    if kind == "molecular":
        solver._compute_swall = lambda *args, **kwargs: zero.copy()
    coefficients = SimpleNamespace(
        A=zero, C=zero, B=np.full(shape, 1.0e-3), D=np.full(shape, 1.0e-3),
    )
    frequencies = SimpleNamespace(
        H_H=zero, H_P=zero, H_H2=zero,
        H2_H=zero, H2_P=zero, H2_H2=zero,
    )
    initial = _nonmaxwellian()
    density = np.ones(solver.nx)
    history = np.zeros((solver.nx, solver.max_gen + 1))
    history[:, 0] = density
    if kind == "atomic":
        solver._run_generations(
            initial.copy(), density.copy(), initial.copy(), history,
            coefficients, frequencies, False, None,
        )
    else:
        solver._run_generations(
            initial.copy(), density.copy(), initial.copy(), history,
            np.ones(solver.nx), zero, coefficients, frequencies, True, None,
        )

    assert calls
    assert set(calls) == {"center"}
