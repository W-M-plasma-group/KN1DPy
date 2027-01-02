from types import SimpleNamespace

import numpy as np
import pytest

import KN1DPy.kinetic_h as atomic_module
import KN1DPy.kinetic_h2 as molecular_module
from KN1DPy.common import constants as CONST
from KN1DPy.common.Kinetic_H import Kinetic_H_Internal
from KN1DPy.common.Kinetic_H2 import Kinetic_H2_Internal
from KN1DPy.distribution_integration import integrate_distribution_moments
from KN1DPy.kinetic_h import KineticH
from KN1DPy.kinetic_h2 import KineticH2
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from KN1DPy.utils import KH2Collisions, KHCollisions

VR = np.array([0.18, 0.51, 1.2])
VX = np.array([-1.7, -0.58, 0.16, 0.83, 1.9])
VTH = 82.0
MU = 1.0
VXI = np.array([19.0, -13.0])
VDIFF = VSpace_Differentials(VR, VX)


def _ion_distribution(nspecies=2):
    values = np.exp(-0.7 * VR[:, None, None] ** 2 - 0.35 * (VX[None, :, None] - 0.2) ** 2)
    values = np.broadcast_to(values, (VR.size, VX.size, nspecies)).copy()
    volume = np.sum(VDIFF.dvr_vol[:, None] * VDIFF.dvx[None, :])
    return values / volume


def _atomic_solver(rate_option="janev", method="pchip"):
    solver = KineticH.__new__(KineticH)
    solver.nvr, solver.nvx, solver.nx = VR.size, VX.size, VXI.size
    solver.mu, solver.vth, solver.vxi = MU, VTH, VXI.copy()
    solver.distribution_integration = method
    solver.mesh = SimpleNamespace(vr=VR, vx=VX, Ti=np.array([45.0, 73.0]), Tnorm=1.0)
    solver.vdiff = VDIFF
    solver.dvr_vol, solver.dvx = VDIFF.dvr_vol, VDIFF.dvx
    solver.Internal = Kinetic_H_Internal()
    solver.Internal.ni = np.array([2.4e18, 3.1e18])
    solver.Internal.Ti_mu = np.broadcast_to((solver.mesh.Ti / MU)[None, None, :], (solver.nvr, solver.nvx, solver.nx)).copy()
    relative2 = VR[:, None, None] ** 2 + (VX[None, :, None] - VXI[None, None, :] / VTH) ** 2
    solver.Internal.vr2vx_vxi2 = relative2.copy()
    solver.Internal.ErelH_P = np.clip(0.5 * CONST.H_MASS * VTH**2 * relative2 / CONST.Q, 0.1, 2e4)
    solver.Internal.fi_hat = _ion_distribution()
    solver.COLLISIONS = KHCollisions(H_P_CX=True, SIMPLE_CX=True)
    solver.cx_rate_option = rate_option
    solver.Do_Alpha_CX_Test = False
    solver.debrief, solver.prompt = 0, "test "
    solver._debrief_msg = lambda *args, **kwargs: None
    return solver


def _molecular_solver(method="pchip"):
    solver = KineticH2.__new__(KineticH2)
    solver.nvr, solver.nvx, solver.nx = VR.size, VX.size, VXI.size
    solver.mu, solver.vth, solver.vxi = MU, VTH, VXI.copy()
    solver.distribution_integration = method
    solver.mesh = SimpleNamespace(vr=VR, vx=VX, Ti=np.array([45.0, 73.0]), Tnorm=1.0)
    solver.vdiff = VDIFF
    solver.dvr_vol, solver.dvx = VDIFF.dvr_vol, VDIFF.dvx
    solver.Internal = Kinetic_H2_Internal()
    solver.Internal.EH2_P = np.clip(CONST.H_MASS * VTH**2 * (VR[:, None, None] ** 2 + (VX[None, :, None] - VXI[None, None, :] / VTH) ** 2) / CONST.Q, 0.1, 2e4)
    solver.Internal.fHp_hat = _ion_distribution()
    solver.COLLISIONS = KH2Collisions(H2_P_CX=True, SIMPLE_CX=True)
    solver._pchip_maxwellian_cache = None
    solver.debrief, solver.prompt = 0, "test "
    solver._debrief_msg = lambda *args, **kwargs: None
    return solver


def _nonmaxwellian():
    r, x = np.meshgrid(VR, VX, indexing="ij")
    first = np.exp(-3.5 * (r - 0.38) ** 2 - 1.4 * (x + 0.7) ** 2)
    second = 0.42 * np.exp(-1.8 * (r - 0.95) ** 2 - 4.0 * (x - 1.1) ** 2)
    return np.stack((first + second, 0.7 * first + 1.2 * second), axis=2)


@pytest.mark.parametrize("rate_option", ("janev", "hydhel", "degas2"))
def test_atomic_simplified_cx_gain_is_center_for_both_outer_methods(rate_option, monkeypatch):
    if rate_option == "degas2":
        monkeypatch.setattr(atomic_module, "degas2_cx", lambda temperature, energy: 1e-14 * (1 + 1e-4 * energy) * (1 + 1e-3 * temperature))
    outputs = []
    neutral = _nonmaxwellian()
    for method in ("center", "pchip"):
        solver = _atomic_solver(rate_option, method)
        solver._compute_alpha_cx()
        beta = solver._compute_beta_cx(neutral)
        direct = np.stack([solver.Internal.fi_hat[:, :, k] * np.sum(solver.dvr_vol * ((solver.Internal.Alpha_CX[:, :, k] * neutral[:, :, k]) @ solver.dvx)) for k in range(solver.nx)], axis=2)
        np.testing.assert_allclose(beta, direct, rtol=2e-14, atol=1e-30)
        outputs.append((solver.Internal.Alpha_CX.copy(), beta.copy()))
    np.testing.assert_array_equal(outputs[0][0], outputs[1][0])
    np.testing.assert_array_equal(outputs[0][1], outputs[1][1])


@pytest.mark.parametrize("kind", ("atomic", "molecular"))
def test_simple_cx_gain_is_center_for_both_outer_methods(kind):
    neutral = _nonmaxwellian()
    outputs = []
    for method in ("center", "pchip"):
        if kind == "atomic":
            solver = _atomic_solver(method=method)
            solver._compute_alpha_cx()
            beta = solver._compute_beta_cx(neutral)
        else:
            solver = _molecular_solver(method)
            nHP, THP = np.array([1.6e18, 2.3e18]), np.array([1.5, 2.0])
            solver._compute_alpha_cx(nHP, THP)
            beta = solver._compute_beta_cx(neutral, nHP)
        outputs.append((solver.Internal.Alpha_CX.copy(), beta.copy()))
    np.testing.assert_array_equal(outputs[0][0], outputs[1][0])
    np.testing.assert_array_equal(outputs[0][1], outputs[1][1])


def test_simple_cx_gain_batches_spatial_integrals_against_scalar_reference():
    neutral = _nonmaxwellian()
    cases = []
    atomic = _atomic_solver(method="center")
    atomic._compute_alpha_cx()
    cases.append((atomic, neutral, None, atomic.Internal.fi_hat))

    molecular = _molecular_solver("center")
    nHP, THP = np.array([1.6e18, 2.3e18]), np.array([1.5, 2.0])
    molecular._compute_alpha_cx(nHP, THP)
    cases.append((molecular, neutral, nHP, molecular.Internal.fHp_hat))

    for solver, distribution, density, target in cases:
        actual = (
            solver._compute_beta_cx(distribution)
            if density is None
            else solver._compute_beta_cx(distribution, density)
        )
        reference = np.stack([
            target[:, :, k] * np.sum(
                solver.dvr_vol
                * ((solver.Internal.Alpha_CX[:, :, k] * distribution[:, :, k]) @ solver.dvx)
            )
            for k in range(solver.nx)
        ], axis=2)
        np.testing.assert_allclose(actual, reference, rtol=2e-14, atol=1e-30)


def test_cross_species_collision_moments_use_center_on_incoming_nodes():
    neutral = _nonmaxwellian()
    atomic = _atomic_solver(method="pchip")
    atomic.H2_Moments = SimpleNamespace(nH2=np.zeros(2), VxH2=np.zeros(2), TH2=np.ones(2))
    atomic._compute_fh2_moments(neutral)
    for k in range(atomic.nx):
        moments = integrate_distribution_moments(neutral[:, :, k], VR, VX, ("density", "axial_flux"), vdiff=VDIFF, method="center")
        density = moments["density"]
        drift = VTH * moments["axial_flux"] / density
        energy = integrate_distribution_moments(neutral[:, :, k], VR, VX, ("total_random_energy",), vdiff=VDIFF, method="center", reference_velocity=drift / VTH)["total_random_energy"]
        np.testing.assert_allclose(atomic.H2_Moments.nH2[k], density)
        np.testing.assert_allclose(atomic.H2_Moments.VxH2[k], drift)
        np.testing.assert_allclose(atomic.H2_Moments.TH2[k], 2 * MU * CONST.H_MASS * VTH**2 * energy / (3 * CONST.Q * density))


@pytest.mark.parametrize("kind", ("atomic", "molecular"))
def test_all_collision_target_maxwellians_request_center_compensation(kind, monkeypatch):
    methods = []

    def fake_maxwellian(vr, vx, temperature, drift, mu, molecular, tnorm, **kwargs):
        methods.append(kwargs["distribution_integration"])
        if np.ndim(temperature) == 0:
            return np.ones((vr.size, vx.size))
        return np.ones((vr.size, vx.size, 2))

    monkeypatch.setattr(atomic_module, "create_shifted_maxwellian", fake_maxwellian)
    monkeypatch.setattr(molecular_module, "create_shifted_maxwellian", fake_maxwellian)
    distribution = _nonmaxwellian()
    if kind == "atomic":
        solver = _atomic_solver(method="pchip")
        solver._pchip_maxwellian_cache = None
        solver.COLLISIONS.H_H_EL = solver.COLLISIONS.H_P_EL = solver.COLLISIONS.H2_H_EL = True
        solver.H2_Moments = SimpleNamespace(
            nH2=np.ones(2), VxH2=np.zeros(2), TH2=np.full(2, 30.0)
        )
        solver._compute_mh_values(distribution, np.ones(2))
    else:
        solver = _molecular_solver("pchip")
        solver.COLLISIONS.H2_H2_EL = solver.COLLISIONS.H2_P_EL = solver.COLLISIONS.H2_H_EL = True
        solver.H_Moments = SimpleNamespace(
            nH=np.ones(2), VxH=np.zeros(2), TH=np.full(2, 30.0)
        )
        solver._compute_mh_values(distribution, np.ones(2))
    assert len(methods) >= 3
    assert set(methods) == {"center"}


@pytest.mark.parametrize("kind", ("atomic", "molecular"))
def test_all_elastic_collision_frequencies_are_center_for_both_outer_methods(kind):
    distributions = []
    for method in ("center", "pchip"):
        if kind == "atomic":
            solver = _atomic_solver(method=method)
            solver.Internal.Alpha_H_P = np.ones((VR.size, VX.size, 2))
            solver.Internal.Alpha_H_H2 = np.ones((VR.size, VX.size, 2))
            solver.Internal.SIG_H_H = np.zeros((VR.size * VX.size,) * 2)
            solver.Internal.MH_H_sum = np.zeros((VR.size, VX.size, 2))
            solver.H2_Moments = SimpleNamespace(
                nH2=np.ones(2), VxH2=np.full(2, 4.0), TH2=np.full(2, 30.0)
            )
            solver.DeltaVx_tol, solver.Wpp_tol = 1e-6, 1e-6
            solver.COLLISIONS.H_P_EL = solver.COLLISIONS.H2_H_EL = solver.COLLISIONS.H_H_EL = True
            result = solver._compute_omega_values(_nonmaxwellian(), np.ones(2))
        else:
            solver = _molecular_solver(method)
            solver.Internal.Alpha_H2_P = np.ones((VR.size, VX.size, 2))
            solver.Internal.Alpha_H2_H = np.ones((VR.size, VX.size, 2))
            solver.Internal.SIG_H2_H2 = np.zeros((VR.size * VX.size,) * 2)
            solver.Internal.MH2_H2_sum = np.zeros((VR.size, VX.size, 2))
            solver.vr2_2vx2_2D = np.zeros((VR.size, VX.size))
            solver.H_Moments = SimpleNamespace(
                nH=np.ones(2), VxH=np.full(2, 4.0), TH=np.full(2, 30.0)
            )
            solver.DeltaVx_tol, solver.Wpp_tol = 1e-6, 1e-6
            solver.COLLISIONS.H2_P_EL = solver.COLLISIONS.H2_H_EL = solver.COLLISIONS.H2_H2_EL = True
            result = solver._compute_omega_values(_nonmaxwellian(), np.ones(2))
        distributions.append(result)
    fields = ("H_H", "H_P", "H_H2") if kind == "atomic" else ("H2_H2", "H2_P", "H2_H")
    for field in fields:
        np.testing.assert_array_equal(
            getattr(distributions[0], field), getattr(distributions[1], field)
        )


def test_molecular_wall_recycling_is_center_normalized_and_conservative():
    solver = _molecular_solver("pchip")
    solver.mesh.PipeDia = np.ones(solver.nx)
    solver._init_grid(np.zeros(solver.nx))
    wall_density = integrate_distribution_moments(
        solver.Internal.fw_hat, VR, VX, ("density",),
        dvr_vol=solver.dvr_vol, dvx=solver.dvx, vdiff=VDIFF, method="center",
    )["density"]
    np.testing.assert_allclose(wall_density, 1.0, rtol=2e-14, atol=2e-14)

    neutral = _nonmaxwellian()
    gamma_wall = np.full_like(neutral, 0.7)
    swall = solver._compute_swall(neutral, gamma_wall)
    for k in range(solver.nx):
        loss = integrate_distribution_moments(
            gamma_wall[:, :, k] * neutral[:, :, k], VR, VX, ("density",),
            dvr_vol=solver.dvr_vol, dvx=solver.dvx, vdiff=VDIFF, method="center",
        )["density"]
        gain = integrate_distribution_moments(
            swall[:, :, k], VR, VX, ("density",),
            dvr_vol=solver.dvr_vol, dvx=solver.dvx, vdiff=VDIFF, method="center",
        )["density"]
        np.testing.assert_allclose(gain, loss, rtol=2e-14, atol=2e-14)
        source = (k + 1.0) * solver.Internal.fw_hat
        source_density = integrate_distribution_moments(
            source, VR, VX, ("density",), dvr_vol=solver.dvr_vol,
            dvx=solver.dvx, vdiff=VDIFF, method="center",
        )["density"]
        np.testing.assert_allclose(source_density, k + 1.0, rtol=2e-14, atol=2e-14)


def test_late_molecular_source_initializes_center_wall_maxwellian():
    solver = _molecular_solver("pchip")
    solver.mesh.PipeDia = np.zeros(solver.nx)
    solver._init_grid(np.zeros(solver.nx))
    assert not solver._fw_hat_initialized
    solver.original_H2_H_EL = False
    solver.fH2BC_input = np.zeros((solver.nvr, solver.nvx))
    solver.vx_pos = np.flatnonzero(VX > 0)
    solver.Input = SimpleNamespace()
    solver.compute_errors = 0
    solver.ni_correct = False
    solver._test_input_parameters = lambda *_args: None
    solver._compute_dynamic_internals = lambda *_args: (False, False)
    solver._run_iteration_scheme = lambda fH2, _nH2, nHP, THP, *_args: (
        fH2, np.zeros((solver.nvr, solver.nvx, solver.nx)),
        np.zeros((solver.nvr, solver.nvx, solver.nx)),
        np.zeros((solver.nvr, solver.nvx, solver.nx)), None, None,
    )
    solver._compile_results = lambda fH2, *_args: SimpleNamespace(
        fH2=fH2, nHP=np.zeros(solver.nx), THP=np.ones(solver.nx),
    )
    source_profile = np.array([1.0, -1.0])
    solver.run_procedure(
        fH=np.zeros((solver.nvr, solver.nvx, solver.nx)),
        SH2=source_profile,
        fH2=np.zeros((solver.nvr, solver.nvx, solver.nx)),
    )
    density = integrate_distribution_moments(
        solver.Internal.fw_hat, VR, VX, ("density",),
        dvr_vol=solver.dvr_vol, dvx=solver.dvx, vdiff=VDIFF, method="center",
    )["density"]
    assert solver._fw_hat_initialized
    np.testing.assert_allclose(density, 1.0, rtol=2e-14, atol=2e-14)
    for k, source_value in enumerate(source_profile):
        source_density = integrate_distribution_moments(
            source_value * solver.Internal.fw_hat, VR, VX, ("density",),
            dvr_vol=solver.dvr_vol, dvx=solver.dvx, vdiff=VDIFF, method="center",
        )["density"]
        np.testing.assert_allclose(source_density, source_value, rtol=2e-14, atol=2e-14)


def test_molecular_simple_final_gain_uses_same_loss_and_target_state():
    solver = _molecular_solver("pchip")
    nHP, THP = np.array([1.0e18, 2.0e18]), np.array([40.0, 70.0])
    solver._compute_alpha_cx(nHP, THP)
    neutral = _nonmaxwellian()
    loss, target = solver.Internal.Alpha_CX.copy(), solver.Internal.fHp_hat.copy()
    gain = solver._compute_beta_cx(neutral, nHP)
    expected = np.stack([target[:, :, k] * np.sum(solver.dvr_vol * ((loss[:, :, k] * neutral[:, :, k]) @ solver.dvx)) for k in range(solver.nx)], axis=2)
    np.testing.assert_array_equal(gain, expected)
    np.testing.assert_array_equal(solver.Internal.Alpha_CX, loss)
    np.testing.assert_array_equal(solver.Internal.fHp_hat, target)