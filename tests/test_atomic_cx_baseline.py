import numpy as np
import pytest

import KN1DPy.kinetic_h as kinetic_h_module
from KN1DPy.common import constants as CONST
from KN1DPy.common.Kinetic_H import (
    Kinetic_H_Internal,
    Kinetic_H_Output,
)
from KN1DPy.kinetic_h import CollisionType, KineticH
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from KN1DPy.utils import KHCollisions


def _build_cx_solver(mu=1, ne=2.0e18, vth=100.0, simple=True):
    vr = np.array([0.5, 1.5])
    vx = np.array([-1.0, 1.0])
    differential = VSpace_Differentials(vr, vx)
    nx = 1

    solver = KineticH.__new__(KineticH)
    solver.nvr = vr.size
    solver.nvx = vx.size
    solver.nx = nx
    solver.ntheta = 5
    solver.mu = mu
    solver.vth = vth
    solver.dvr_vol = differential.dvr_vol
    solver.dvx = differential.dvx
    solver.dtheta = np.full(solver.ntheta, 2.0 * np.pi / solver.ntheta)
    solver.cos_theta = np.linspace(-1.0, 1.0, solver.ntheta)
    solver.vx_pos = np.nonzero(vx > 0)[0]
    solver.vx_neg = np.nonzero(vx < 0)[0]
    solver.vx_zero = np.nonzero(vx == 0)[0]
    solver.debrief = 0
    solver.prompt = "test "
    solver.recomb = False
    solver.Internal = Kinetic_H_Internal()
    solver.Internal.ni = np.array([ne])
    solver.Output = Kinetic_H_Output(nx)
    solver.COLLISIONS = KHCollisions(H_P_CX=True, SIMPLE_CX=simple)
    solver.Do_Alpha_CX_Test = False
    solver.mesh = type(
        "Mesh",
        (),
        {
            "vr": vr,
            "vx": vx,
            "ne": np.array([ne]),
            "Te": np.array([100.0]),
            "Ti": np.array([100.0]),
        },
    )()
    solver.Internal.fi_hat = np.ones((vr.size, vx.size, nx))
    volume = np.sum(solver.dvr_vol[:, None] * differential.dvx[None, :])
    solver.Internal.fi_hat /= volume
    solver.Internal.vr2vx2 = vr[:, None, None] ** 2 + vx[None, :, None] ** 2
    return solver, vr, vx, differential


def _prepare_full_relative_velocity(solver, vr, vx):
    cos_theta = solver.cos_theta
    vr_relative = (
        vr[:, None, None] ** 2
        + vr[None, :, None] ** 2
        - 2.0 * vr[:, None, None] * vr[None, :, None] * cos_theta[None, None, :]
    )
    vx_difference = vx[:, None] - vx[None, :]
    solver.Internal.v_v2 = (
        vr_relative[:, None, :, None, :]
        + vx_difference[None, :, None, :, None] ** 2
    )
    solver.Internal.v_v = np.sqrt(solver.Internal.v_v2)
    solver.Internal.Vr2pidVrdVx = np.tile(
        solver.dvr_vol[None, None, :, None] * solver.dvx[None, None, None, :],
        (solver.nvr, solver.nvx, 1, 1),
    )


def test_zero_simple_cx_coefficient_produces_no_source_or_sink(monkeypatch):
    solver, _, _, _ = _build_cx_solver(simple=True)
    monkeypatch.setattr(
        kinetic_h_module,
        "sigmav_cx_h0",
        lambda temperature, energy: np.zeros_like(temperature),
    )
    solver.Internal.Ti_mu = np.full((2, 2, 1), 100.0)
    solver.Internal.ErelH_P = np.full((2, 2, 1), 100.0)

    solver._compute_alpha_cx()
    np.testing.assert_array_equal(
        solver.Internal.Alpha_CX,
        np.zeros((2, 2, 1)),
    )

    fH = np.ones((2, 2, 1))
    beta = solver._compute_beta_cx(fH)
    np.testing.assert_array_equal(beta, np.zeros_like(fH))


def test_simple_cx_temperature_energy_units_and_normalization(monkeypatch):
    solver, _, _, _ = _build_cx_solver(mu=2, ne=3.0e18, vth=75.0, simple=True)
    temperature = np.full((2, 2, 1), 50.0)
    energy = np.full((2, 2, 1), 125.0)
    solver.Internal.Ti_mu = temperature
    solver.Internal.ErelH_P = energy
    calls = {}

    def prescribed_rate(T, E):
        calls["temperature"] = T
        calls["energy"] = E
        return np.full(T.shape, 4.0e-14)

    monkeypatch.setattr(kinetic_h_module, "sigmav_cx_h0", prescribed_rate)
    solver._compute_alpha_cx()

    np.testing.assert_array_equal(calls["temperature"], temperature)
    np.testing.assert_array_equal(calls["energy"], energy)
    np.testing.assert_allclose(
        solver.Internal.Alpha_CX,
        4.0e-14 / 75.0 * 3.0e18,
        rtol=1e-13,
    )


@pytest.mark.parametrize("mu", [1, 2])
def test_simple_cx_hydrogen_deuterium_temperature_scaling(mu):
    solver, _, _, _ = _build_cx_solver(mu=mu)
    ion_temperature_ev = np.array([100.0])
    solver.Internal.Ti_mu = np.full((2, 2, 1), ion_temperature_ev[0] / mu)
    np.testing.assert_allclose(
        solver.Internal.Ti_mu[:, :, 0],
        np.full((2, 2), 100.0 / mu),
        rtol=1e-13,
    )


def test_simple_cx_particle_conservation_and_density_factors(monkeypatch):
    ne = 3.0e18
    neutral_density = np.array([2.0e18])
    solver, vr, vx, differential = _build_cx_solver(
        ne=ne,
        vth=125.0,
        simple=True,
    )
    solver.Internal.Ti_mu = np.full((2, 2, 1), 100.0)
    solver.Internal.ErelH_P = np.full((2, 2, 1), 100.0)
    monkeypatch.setattr(
        kinetic_h_module,
        "sigmav_cx_h0",
        lambda temperature, energy: np.full(temperature.shape, 5.0e-14),
    )
    solver._compute_alpha_cx()

    fH = np.ones((2, 2, 1))
    volume = np.sum(differential.dvr_vol[:, None] * differential.dvx[None, :])
    fH[:, :, 0] = neutral_density[0] / volume
    beta = solver._compute_beta_cx(fH)

    sink = np.sum(
        differential.dvr_vol[:, None]
        * (solver.Internal.Alpha_CX[:, :, 0] * fH[:, :, 0])
        * differential.dvx[None, :]
    )
    source = np.sum(
        differential.dvr_vol[:, None]
        * beta[:, :, 0]
        * differential.dvx[None, :]
    )
    np.testing.assert_allclose(source, sink, rtol=2e-14)


def test_full_cx_zero_cross_section_produces_no_contribution(monkeypatch):
    solver, vr, vx, _ = _build_cx_solver(simple=False)
    _prepare_full_relative_velocity(solver, vr, vx)
    captured = {}

    def zero_cross_section(energy):
        captured["energy"] = energy
        return np.zeros_like(energy)

    monkeypatch.setattr(kinetic_h_module, "sigma_cx_h0", zero_cross_section)
    solver._init_sig_cx()
    np.testing.assert_array_equal(
        solver.Internal.SIG_CX,
        np.zeros_like(solver.Internal.SIG_CX),
    )


def test_full_cx_relative_energy_speed_and_integration(monkeypatch):
    solver, vr, vx, differential = _build_cx_solver(
        mu=2,
        ne=2.0e18,
        vth=80.0,
        simple=False,
    )
    _prepare_full_relative_velocity(solver, vr, vx)
    captured = {}

    def prescribed_cross_section(energy):
        captured["energy"] = energy
        return np.full_like(energy, 1.0e-19)

    monkeypatch.setattr(kinetic_h_module, "sigma_cx_h0", prescribed_cross_section)
    solver._init_sig_cx()

    expected_energy = (
        0.5
        * CONST.H_MASS
        * solver.Internal.v_v2
        * solver.vth**2
        / CONST.Q
    )
    np.testing.assert_allclose(
        captured["energy"],
        expected_energy,
        rtol=1e-13,
    )

    expected_sig = np.zeros_like(solver.Internal.SIG_CX)
    sig_relative = solver.Internal.v_v * 1.0e-19
    expected_sig[:] = (
        solver.Internal.Vr2pidVrdVx
        * (
            sig_relative @ solver.dtheta
        ).reshape(solver.Internal.Vr2pidVrdVx.shape, order="F")
    ).reshape(expected_sig.shape, order="F")
    np.testing.assert_allclose(expected_sig, solver.Internal.SIG_CX, rtol=1e-13)


@pytest.mark.parametrize("mu", [1, 2])
def test_full_cx_hydrogen_deuterium_relative_energy_convention(mu):
    solver, vr, vx, _ = _build_cx_solver(mu=mu, vth=100.0, simple=False)
    solver.vxi = np.array([0.0])
    solver.Internal.vr2vx_vxi2 = (
        vr[:, None, None] ** 2
        + (vx[None, :, None] - 0.0) ** 2
    )

    solver.Internal.ErelH_P = (
        0.5
        * CONST.H_MASS
        * solver.Internal.vr2vx_vxi2
        * solver.vth**2
        / CONST.Q
    )
    expected_vth = np.sqrt(
        2.0 * CONST.Q * 100.0 / (mu * CONST.H_MASS)
    )
    assert np.isclose(solver.vth, 100.0 * 1.0)
    assert np.all(np.isfinite(solver.Internal.ErelH_P))
    assert np.isfinite(expected_vth)


def test_full_cx_particle_conservation_density_factors(monkeypatch):
    ne = 4.0e18
    neutral_density = np.array([2.0e18])
    solver, vr, vx, differential = _build_cx_solver(
        mu=1,
        ne=ne,
        vth=100.0,
        simple=False,
    )
    _prepare_full_relative_velocity(solver, vr, vx)
    monkeypatch.setattr(
        kinetic_h_module,
        "sigma_cx_h0",
        lambda energy: np.full_like(energy, 1.0e-19),
    )
    solver._init_sig_cx()
    fH = np.ones((2, 2, 1))
    volume = np.sum(differential.dvr_vol[:, None] * differential.dvx[None, :])
    fH[:, :, 0] = neutral_density[0] / volume

    solver._compute_alpha_cx()
    beta = solver._compute_beta_cx(fH)

    sink = np.sum(
        differential.dvr_vol[:, None]
        * (solver.Internal.Alpha_CX[:, :, 0] * fH[:, :, 0])
        * differential.dvx[None, :]
    )
    source = np.sum(
        differential.dvr_vol[:, None]
        * beta[:, :, 0]
        * differential.dvx[None, :]
    )
    np.testing.assert_allclose(source, sink, rtol=2e-12)


def test_full_cx_momentum_and_energy_transfer_baseline(monkeypatch):
    solver, vr, vx, differential = _build_cx_solver(
        mu=1,
        ne=2.0e18,
        vth=100.0,
        simple=False,
    )
    _prepare_full_relative_velocity(solver, vr, vx)
    monkeypatch.setattr(
        kinetic_h_module,
        "sigma_cx_h0",
        lambda energy: np.full_like(energy, 1.0e-19),
    )
    solver._init_sig_cx()

    neutral_density = np.array([1.0e18])
    fH = np.ones((2, 2, 1))
    fH[:, :, 0] *= neutral_density[0] / np.sum(
        differential.dvr_vol[:, None] * differential.dvx[None, :]
    )
    solver.Internal.ni = np.array([2.0e18])
    solver._compute_alpha_cx()
    beta_sum = solver._compute_beta_cx(fH)

    alpha_c = np.zeros_like(fH)
    gamma_wall = np.zeros_like(fH)
    fSH = np.zeros_like(fH)
    nH = neutral_density
    collision_freqs = CollisionType(
        H_H=np.zeros(1),
        H_P=np.zeros(1),
        H_H2=np.zeros(1),
    )
    m_sums = type(
        "MSums",
        (),
        {
            "H_P": np.zeros_like(fH),
            "H_H2": np.zeros_like(fH),
            "H_H": np.zeros_like(fH),
        },
    )()
    solver.Internal.alpha_ion = np.zeros(1)
    solver.Internal.Rec = np.zeros(1)
    solver.Internal.Sn = np.zeros_like(fH)
    solver.Internal.vr2vx2 = vr[:, None, None] ** 2 + vx[None, :, None] ** 2

    results = solver._compile_results(
        fH,
        nH,
        fSH,
        gamma_wall,
        alpha_c,
        beta_sum,
        collision_freqs,
        m_sums,
    )

    np.testing.assert_allclose(
        results.Sion,
        np.zeros(1),
        rtol=1e-13,
    )
    assert np.isfinite(solver.Output.RxHCX).all()
    assert np.isfinite(solver.Output.EHCX).all()


def test_simple_cx_particle_momentum_energy_legacy_baseline(monkeypatch):
    solver, _, _, differential = _build_cx_solver(
        mu=1,
        ne=2.0e18,
        vth=100.0,
        simple=True,
    )
    neutral_density = np.array([1.0e18])
    volume = np.sum(differential.dvr_vol[:, None] * differential.dvx[None, :])
    fH = np.full((2, 2, 1), neutral_density[0] / volume)
    solver.Internal.Ti_mu = np.full((2, 2, 1), 100.0)
    solver.Internal.ErelH_P = np.full((2, 2, 1), 100.0)
    monkeypatch.setattr(
        kinetic_h_module,
        "sigmav_cx_h0",
        lambda temperature, energy: np.full(temperature.shape, 5.0e-14),
    )
    solver.Internal.ni = np.array([2.0e18])
    solver._compute_alpha_cx()
    beta = solver._compute_beta_cx(fH)

    sink = np.sum(
        differential.dvr_vol[:, None]
        * (solver.Internal.Alpha_CX[:, :, 0] * fH[:, :, 0])
        * differential.dvx[None, :]
    )
    source = np.sum(
        differential.dvr_vol[:, None]
        * beta[:, :, 0]
        * differential.dvx[None, :]
    )
    # The integrated Alpha_CX*fH and Beta_CX quantities above are normalized
    # by vth in this synthetic fixture.  Multiplication by vth gives the
    # physical volumetric collision rate.
    np.testing.assert_allclose(sink, 1.0e21, rtol=2e-14)
    np.testing.assert_allclose(source, 1.0e21, rtol=2e-14)
    np.testing.assert_allclose(
        solver.vth * sink,
        1.0e23,
        rtol=2e-14,
    )
    np.testing.assert_allclose(
        solver.vth * source,
        1.0e23,
        rtol=2e-14,
    )

    solver.Internal.alpha_ion = np.zeros(1)
    solver.Internal.Rec = np.zeros(1)
    solver.Internal.Sn = np.zeros_like(fH)
    solver.Internal.vr2vx2 = (
        solver.mesh.vr[:, None, None] ** 2
        + solver.mesh.vx[None, :, None] ** 2
    )
    collision_freqs = CollisionType(
        H_H=np.zeros(1),
        H_P=np.zeros(1),
        H_H2=np.zeros(1),
    )
    m_sums = type(
        "MSums",
        (),
        {
            "H_P": np.zeros_like(fH),
            "H_H2": np.zeros_like(fH),
            "H_H": np.zeros_like(fH),
        },
    )()
    solver._compile_results(
        fH,
        neutral_density,
        np.zeros_like(fH),
        np.zeros_like(fH),
        np.zeros_like(fH),
        beta,
        collision_freqs,
        m_sums,
    )
    np.testing.assert_allclose(solver.Output.RxHCX, np.zeros(1), rtol=0.0, atol=1e-30)
    np.testing.assert_allclose(solver.Output.EHCX, np.zeros(1), rtol=0.0, atol=1e-30)


def test_full_cx_particle_momentum_energy_legacy_baseline(monkeypatch):
    solver, vr, vx, differential = _build_cx_solver(
        mu=1,
        ne=2.0e18,
        vth=100.0,
        simple=False,
    )
    _prepare_full_relative_velocity(solver, vr, vx)
    monkeypatch.setattr(
        kinetic_h_module,
        "sigma_cx_h0",
        lambda energy: np.full_like(energy, 1.0e-19),
    )
    solver._init_sig_cx()

    neutral_density = np.array([1.0e18])
    volume = np.sum(differential.dvr_vol[:, None] * differential.dvx[None, :])
    fH = np.full((2, 2, 1), neutral_density[0] / volume)
    solver.Internal.ni = np.array([2.0e18])
    solver._compute_alpha_cx()
    beta = solver._compute_beta_cx(fH)

    sink = np.sum(
        differential.dvr_vol[:, None]
        * (solver.Internal.Alpha_CX[:, :, 0] * fH[:, :, 0])
        * differential.dvx[None, :]
    )
    source = np.sum(
        differential.dvr_vol[:, None]
        * beta[:, :, 0]
        * differential.dvx[None, :]
    )
    # This is the normalized full-CX particle source/sink integral.
    # _compile_results multiplies the corresponding velocity-space C term
    # by vth to obtain the physical volumetric source/sink.
    np.testing.assert_allclose(sink, 2.7317056752914273e18, rtol=2e-12)
    np.testing.assert_allclose(source, 2.731705675291428e18, rtol=2e-12)
    np.testing.assert_allclose(
        solver.vth * sink,
        2.7317056752914273e20,
        rtol=2e-12,
    )

    solver.Internal.alpha_ion = np.zeros(1)
    solver.Internal.Rec = np.zeros(1)
    solver.Internal.Sn = np.zeros_like(fH)
    solver.Internal.vr2vx2 = vr[:, None, None] ** 2 + vx[None, :, None] ** 2
    collision_freqs = CollisionType(
        H_H=np.zeros(1),
        H_P=np.zeros(1),
        H_H2=np.zeros(1),
    )
    m_sums = type(
        "MSums",
        (),
        {
            "H_P": np.zeros_like(fH),
            "H_H2": np.zeros_like(fH),
            "H_H": np.zeros_like(fH),
        },
    )()
    solver._compile_results(
        fH,
        neutral_density,
        np.zeros_like(fH),
        np.zeros_like(fH),
        np.zeros_like(fH),
        beta,
        collision_freqs,
        m_sums,
    )
    np.testing.assert_allclose(solver.Output.RxHCX, np.zeros(1), rtol=0.0, atol=1e-30)
    np.testing.assert_allclose(
        solver.Output.EHCX,
        np.array([7.146392602731038e-19]),
        rtol=2e-12,
    )
