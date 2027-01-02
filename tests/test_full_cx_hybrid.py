from types import SimpleNamespace

import numpy as np
import pytest

from KN1DPy.common import constants as CONST
from KN1DPy.common.Kinetic_H import Kinetic_H_Internal
from KN1DPy.common.Kinetic_H2 import Kinetic_H2_Internal
from KN1DPy.create_shifted_maxwellian import create_shifted_maxwellian
from KN1DPy.kinetic_h import KineticH
from KN1DPy.kinetic_h2 import KineticH2
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from KN1DPy.utils import KH2Collisions, KHCollisions


VR = np.array([0.5, 1.5, 2.5, 3.5])
VX = np.array([-3.0, -2.0, -1.0, 1.0, 2.0, 3.0])
VDIFF = VSpace_Differentials(VR, VX)
T_NORM = 2.0
VTH = np.sqrt(2.0 * CONST.Q * T_NORM / CONST.H_MASS)
COS_THETA = np.cos(np.pi * (np.arange(5) + 0.5) / 5.0)
DTHETA = np.full(5, 0.2)


def _full_solver(kind, method):
    solver = KineticH.__new__(KineticH) if kind == "atomic" else KineticH2.__new__(KineticH2)
    solver.nvr, solver.nvx, solver.nx = VR.size, VX.size, 2
    solver.mu, solver.vth = 1.0, VTH
    solver.vxi = np.array([0.0, 2500.0])
    solver.mesh = SimpleNamespace(vr=VR, vx=VX, Ti=np.array([2.0, 3.0]), Tnorm=T_NORM)
    solver.vdiff = VDIFF
    solver.dvr_vol, solver.dvx = VDIFF.dvr_vol, VDIFF.dvx
    solver.cos_theta, solver.dtheta, solver.ntheta = COS_THETA, DTHETA, 5
    solver.debrief, solver.prompt = 0, "test "
    solver._debrief_msg = lambda *args, **kwargs: None
    solver.distribution_integration = method
    solver.Do_Alpha_CX_Test = False
    solver._pchip_maxwellian_cache = None
    if kind == "atomic":
        solver.Internal = Kinetic_H_Internal()
        solver.Internal.ni = np.array([2.1e18, 2.8e18])
        solver.Internal.fi_hat = create_shifted_maxwellian(
            VR, VX, solver.mesh.Ti, solver.vxi, solver.mu, 1, T_NORM,
            distribution_integration="center", vdiff=VDIFF,
        )
        solver.COLLISIONS = KHCollisions(H_P_CX=True, SIMPLE_CX=False)
    else:
        solver.Internal = Kinetic_H2_Internal()
        solver.COLLISIONS = KH2Collisions(H2_P_CX=True, SIMPLE_CX=False)
    return solver


def _neutral_slices():
    radial, axial = np.meshgrid(VR, VX, indexing="ij")
    return np.stack((
        np.exp(-0.35 * (radial - 1.2)**2 - 0.25 * (axial + 0.8)**2),
        0.7 * np.exp(-0.5 * (radial - 2.2)**2 - 0.4 * (axial - 1.1)**2),
    ), axis=2)


def test_molecular_final_full_cx_gain_uses_loss_background_before_seed_update():
    solver = _full_solver("molecular", "center")
    solver._init_v_v2()
    solver._init_sig_cx()
    solver.COLLISIONS.H2_P_CX = True
    solver.COLLISIONS.H2_H2_EL = False
    solver.COLLISIONS.H2_H_EL = False
    solver.COLLISIONS.H2_P_EL = False
    solver.vx_pos = np.flatnonzero(VX > 0.0)
    solver.vx_neg = np.flatnonzero(VX < 0.0)
    solver.max_gen = 2
    solver.max_seed_iter = 2
    solver.truncate = 1.0e-3
    solver.Internal.Alpha_Loss = np.zeros(solver.nx)
    old_nHP = np.array([1.7e18, 2.4e18])
    old_THP = np.array([2.0, 3.0])
    shape = (solver.nvr, solver.nvx, solver.nx)
    zero = np.zeros(shape)
    solver._compute_omega_values = lambda *_args: SimpleNamespace(
        H2_P=np.zeros(solver.nx), H2_H=zero, H2_H2=zero,
    )
    solver._compute_collision_frequency = lambda *_args: zero
    coeffs = SimpleNamespace(
        A=np.ones(shape), C=np.ones(shape), F=zero, G=zero,
    )
    solver._compute_mesh_equation_coefficients = lambda *_args: coeffs
    m_sums = SimpleNamespace(H2_H=zero, H2_P=zero, H2_H2=zero)

    def no_generation(fH2, nH2, fH2G, NH2G, *_args):
        return fH2, nH2, fH2G, NH2G, zero, zero, m_sums, 0, None

    solver._run_generations = no_generation
    initial = np.zeros(shape)
    initial[:, solver.vx_pos, :] = np.broadcast_to(
        np.exp(-0.2 * VR[:, None, None] ** 2 - 0.1 * VX[None, solver.vx_pos, None] ** 2),
        (solver.nvr, solver.vx_pos.size, solver.nx),
    )
    center_density = np.array([
        np.sum(solver.dvr_vol[:, None] * solver.dvx[None, :] * initial[:, :, k])
        for k in range(solver.nx)
    ])
    new_nHP = old_nHP * 2.0
    solver._compute_iteration_results = lambda fH2, method=None: (
        center_density.copy(), None, None, None, None, None, None, None,
        new_nHP.copy(), old_THP.copy(),
    )
    gamma_wall = zero.copy()
    result = solver._run_iteration_scheme(
        initial.copy(), np.zeros(solver.nx), old_nHP, old_THP,
        np.zeros(solver.nx), gamma_wall, True, False,
    )

    beta = result[2]
    target = solver.Internal.fHp_hat
    for k in range(solver.nx):
        source = initial[:, :, k].reshape(-1, order="F")
        expected_old = old_nHP[k] * target[:, :, k] * (
            solver.Internal.SIG_CX @ source
        ).reshape((solver.nvr, solver.nvx), order="F")
        expected_new = new_nHP[k] * target[:, :, k] * (
            solver.Internal.SIG_CX @ source
        ).reshape((solver.nvr, solver.nvx), order="F")
        np.testing.assert_allclose(beta[:, :, k], expected_old, rtol=2e-14, atol=1e-30)
        assert not np.allclose(beta[:, :, k], expected_new, rtol=1e-3, atol=0.0)


@pytest.mark.parametrize(
    ("kind", "density"),
    (("atomic", None), ("molecular", np.array([1.7e18, 2.4e18]))),
)
def test_full_cx_internal_gain_and_loss_are_center_for_both_outer_methods(kind, density):
    neutral = _neutral_slices()
    methods = []
    for method in ("center", "pchip"):
        solver = _full_solver(kind, method)
        solver._init_v_v2()
        solver._init_sig_cx()
        if kind == "atomic":
            solver._compute_alpha_cx()
            beta = solver._compute_beta_cx(neutral)
            target = solver.Internal.fi_hat
            density_factor = solver.Internal.ni
        else:
            solver._compute_alpha_cx(density, np.array([2.0, 3.0]))
            beta = solver._compute_beta_cx(neutral, density)
            target = solver.Internal.fHp_hat
            density_factor = density
        methods.append((solver, beta, target, density_factor))

    center, hybrid = methods
    np.testing.assert_array_equal(hybrid[1], center[1])
    np.testing.assert_array_equal(hybrid[2], center[2])
    np.testing.assert_array_equal(hybrid[0].Internal.Alpha_CX, center[0].Internal.Alpha_CX)
    assert not hasattr(hybrid[0], "_full_cx_hybrid_kernel_cache")

    for k in range(center[0].nx):
        source = neutral[:, :, k].reshape(-1, order="F")
        target_nodes = center[2][:, :, k].reshape(-1, order="F")
        direct_gain = (density_factor[k] * target_nodes
                       * (center[0].Internal.SIG_CX @ source))
        direct_loss = center[0].Internal.SIG_CX @ (density_factor[k] * target_nodes)
        np.testing.assert_allclose(
            center[1][:, :, k].reshape(-1, order="F"), direct_gain,
            rtol=2e-14, atol=1e-30,
        )
        np.testing.assert_allclose(
            center[0].Internal.Alpha_CX[:, :, k].reshape(-1, order="F"),
            direct_loss, rtol=2e-14, atol=1e-30,
        )
