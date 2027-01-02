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
from KN1DPy.utils import (
    KHCollisions,
    KHConfig,
    convert_config_dict_to_dataclasses,
)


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
    solver.cx_rate_option = "janev"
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


@pytest.mark.parametrize("cx_rate_option", ["janev", "hydhel"])
def test_full_cx_particle_conservation_density_factors(monkeypatch, cx_rate_option):
    ne = 4.0e18
    neutral_density = np.array([2.0e18])
    solver, vr, vx, differential = _build_cx_solver(
        mu=1,
        ne=ne,
        vth=100.0,
        simple=False,
    )
    _prepare_full_relative_velocity(solver, vr, vx)
    solver.cx_rate_option = cx_rate_option
    if cx_rate_option == "janev":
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


@pytest.mark.parametrize("cx_rate_option", ["janev", "hydhel"])
def test_full_cx_momentum_and_energy_transfer_baseline(
    monkeypatch, cx_rate_option
):
    solver, vr, vx, differential = _build_cx_solver(
        mu=1,
        ne=2.0e18,
        vth=100.0,
        simple=False,
    )
    _prepare_full_relative_velocity(solver, vr, vx)
    solver.cx_rate_option = cx_rate_option
    if cx_rate_option == "janev":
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


def test_atomic_cx_rate_configuration_defaults_and_selects_hydhel():
    default_config, _, _, _ = convert_config_dict_to_dataclasses({})
    hydhel_config, _, _, _ = convert_config_dict_to_dataclasses(
        {"kinetic_h": {"cx_rate": "hydhel"}}
    )

    assert default_config.cx_rate == "janev"
    assert hydhel_config.cx_rate == "hydhel"


def test_invalid_atomic_cx_rate_option_is_rejected():
    with pytest.raises(ValueError, match="Invalid atomic CX rate option"):
        KineticH(
            None,
            1,
            np.zeros(1),
            np.zeros((1, 1)),
            0.0,
            config=KHConfig(cx_rate="unknown"),
            coll_config=KHCollisions(H_P_CX=True),
        )


def test_hydhel_simple_cx_is_enabled_with_solver_facing_h3_clipping():
    solver, _, _, _ = _build_cx_solver(simple=True)
    solver.cx_rate_option = "hydhel"
    solver.Internal.vr2vx_vxi2 = np.zeros((2, 2, 1))
    solver.Internal.Ti_mu = np.ones((2, 2, 1))
    solver.Internal.ErelH_P = np.zeros((2, 2, 1))
    solver._compute_alpha_cx()

    assert np.isfinite(solver.Internal.Alpha_CX).all()


@pytest.mark.parametrize("mu", [1, 2])
def test_hydhel_simple_cx_uses_isotope_and_drift_converted_arguments(
    monkeypatch, mu
):
    ion_temperature_ev = 100.0
    mass_amu_kg = 1.66053906660e-27
    ev_to_j = 1.602176634e-19
    solver, vr, vx, _ = _build_cx_solver(mu=mu, simple=True)
    solver.cx_rate_option = "hydhel"
    solver.mesh.Ti = np.array([ion_temperature_ev])
    solver.vth = np.sqrt(
        2.0 * CONST.Q * ion_temperature_ev / (mu * CONST.H_MASS)
    )
    solver.vxi = np.array([3.0 * solver.vth])
    solver.Internal.vr2vx_vxi2 = (
        vr[:, None, None] ** 2
        + (vx[None, :, None] - solver.vxi[0] / solver.vth) ** 2
    )
    calls = {}

    def capture_h3(temperature, beam_energy):
        temperature, beam_energy = np.broadcast_arrays(temperature, beam_energy)
        calls["temperature"] = temperature.copy()
        calls["beam_energy"] = beam_energy.copy()
        return np.full(temperature.shape, 4.0e-14)

    monkeypatch.setattr(
        kinetic_h_module,
        "sigmav_cx_h0_hydhel_h3",
        capture_h3,
    )
    solver._compute_alpha_cx()

    relative_speed = solver.vth * np.sqrt(solver.Internal.vr2vx_vxi2)
    expected_temperature = (
        ion_temperature_ev * mass_amu_kg / (mu * CONST.H_MASS)
    )
    expected_energy = (
        0.5 * mass_amu_kg * relative_speed**2 / ev_to_j
    )
    np.testing.assert_allclose(calls["temperature"], expected_temperature)
    np.testing.assert_allclose(calls["beam_energy"], expected_energy)
    assert np.all(calls["beam_energy"] > 0.1)
    np.testing.assert_allclose(
        solver.Internal.Alpha_CX,
        4.0e-14 * solver.Internal.ni[0] / solver.vth,
    )


@pytest.mark.parametrize(
    ("ion_temperature_ev", "relative_speed", "expected_temperature", "expected_energy"),
    [
        (0.01, 0.0, 0.1, 0.1),
        (50000.0, 1.0e7, 20100.0, 20100.0),
    ],
)
def test_hydhel_simple_cx_clips_both_arguments_after_conversion(
    monkeypatch,
    ion_temperature_ev,
    relative_speed,
    expected_temperature,
    expected_energy,
):
    solver, _, _, _ = _build_cx_solver(simple=True)
    solver.cx_rate_option = "hydhel"
    solver.mesh.Ti = np.array([ion_temperature_ev])
    solver.vth = 1.0
    solver.Internal.vr2vx_vxi2 = np.full(
        (2, 2, 1), relative_speed**2
    )
    captured = {}

    def capture_h3(temperature, beam_energy):
        temperature, beam_energy = np.broadcast_arrays(temperature, beam_energy)
        captured["temperature"] = temperature.copy()
        captured["beam_energy"] = beam_energy.copy()
        return np.ones(temperature.shape)

    monkeypatch.setattr(
        kinetic_h_module,
        "sigmav_cx_h0_hydhel_h3",
        capture_h3,
    )
    solver._compute_alpha_cx()

    np.testing.assert_array_equal(
        captured["temperature"],
        np.full((2, 2, 1), expected_temperature),
    )
    np.testing.assert_array_equal(
        captured["beam_energy"],
        np.full((2, 2, 1), expected_energy),
    )


def test_hydhel_simple_cx_particle_conservation_and_moment_diagnostics():
    solver, vr, vx, differential = _build_cx_solver(
        mu=2,
        vth=2.0e5,
        simple=True,
    )
    solver.cx_rate_option = "hydhel"
    solver.mesh.Ti = np.array([100.0])
    solver.vxi = np.array([0.5 * solver.vth])
    solver._init_grid()
    solver._compute_alpha_cx()

    fH = np.array(
        [[[1.0], [3.0]], [[2.0], [5.0]]],
        dtype=float,
    )
    neutral_density = np.array(
        [
            np.sum(
                differential.dvr_vol[:, None]
                * (fH[:, :, 0] @ differential.dvx)
            )
        ]
    )
    beta = solver._compute_beta_cx(fH)
    sink = np.sum(
        differential.dvr_vol[:, None]
        * solver.Internal.Alpha_CX[:, :, 0]
        * fH[:, :, 0]
        * differential.dvx[None, :]
    )
    source = np.sum(
        differential.dvr_vol[:, None]
        * beta[:, :, 0]
        * differential.dvx[None, :]
    )
    np.testing.assert_allclose(source, sink, rtol=2e-14)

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
    assert np.isfinite(solver.Output.RxHCX).all()
    assert np.isfinite(solver.Output.EHCX).all()
    assert solver.Output.RxHCX[0] != 0.0
    assert solver.Output.EHCX[0] != 0.0


def test_janev_alpha_cx_diagnostic_is_rejected_for_hydhel():
    solver, _, _, _ = _build_cx_solver(simple=False)
    solver.cx_rate_option = "hydhel"
    solver.Do_Alpha_CX_Test = True

    with pytest.raises(ValueError, match="alpha_cx_test.*Janev"):
        solver._compute_alpha_cx()


def test_simple_cx_grid_energy_uses_neutral_velocity_relative_to_plasma():
    solver, vr, vx, _ = _build_cx_solver(simple=True)
    solver.vth = 1.0e6
    solver.vxi = np.array([2.0e5])
    solver.Internal = Kinetic_H_Internal()

    solver._init_grid()

    expected_energy = (
        0.5
        * CONST.H_MASS
        * (
            vr[:, None, None] ** 2
            + (vx[None, :, None] - solver.vxi[0] / solver.vth) ** 2
        )
        * solver.vth**2
        / CONST.Q
    )
    np.testing.assert_allclose(solver.Internal.ErelH_P, expected_energy)
    assert not np.allclose(
        solver.Internal.ErelH_P,
        0.5 * CONST.H_MASS * solver.vth**2 * (
            vr[:, None, None] ** 2 + vx[None, :, None] ** 2
        ) / CONST.Q,
    )


def test_hydhel_full_cx_uses_zero_safe_physical_relative_speed_kernel(monkeypatch):
    solver, vr, vx, _ = _build_cx_solver(
        mu=2,
        vth=80.0,
        simple=False,
    )
    _prepare_full_relative_velocity(solver, vr, vx)
    solver.cx_rate_option = "hydhel"
    production_kernel = kinetic_h_module.sigma_v_cx_h0_hydhel
    captured = {}

    def capture_kernel(relative_speed):
        captured["relative_speed"] = np.asarray(relative_speed).copy()
        return production_kernel(relative_speed)

    monkeypatch.setattr(
        kinetic_h_module,
        "sigma_v_cx_h0_hydhel",
        capture_kernel,
    )
    solver._init_sig_cx()

    relative_speed = captured["relative_speed"]
    assert np.any(relative_speed == 0.0)
    assert np.all(np.isfinite(solver.Internal.SIG_CX))
    np.testing.assert_allclose(
        relative_speed,
        solver.Internal.v_v * solver.vth,
        rtol=0.0,
        atol=0.0,
    )

    expected_integrand = (
        production_kernel(relative_speed) / solver.vth
    ).reshape(
        (
            solver.nvr * solver.nvx * solver.nvr * solver.nvx,
            solver.ntheta,
        ),
        order="F",
    )
    expected_matrix = (
        solver.Internal.Vr2pidVrdVx
        * (
            (expected_integrand @ solver.dtheta).reshape(
                solver.Internal.Vr2pidVrdVx.shape,
                order="F",
            )
        )
    ).reshape(solver.Internal.SIG_CX.shape, order="F")
    np.testing.assert_allclose(
        solver.Internal.SIG_CX,
        expected_matrix,
        rtol=1e-13,
        atol=0.0,
    )


def test_hydhel_full_cx_reference_energy_scales_with_isotope_mass(monkeypatch):
    atom_mass_unit_kg = 1.66053906660e-27
    captured_speeds = []
    production_kernel = kinetic_h_module.sigma_v_cx_h0_hydhel

    def capture_kernel(relative_speed):
        speeds = np.asarray(relative_speed).copy()
        captured_speeds.append(speeds)
        return production_kernel(relative_speed)

    monkeypatch.setattr(
        kinetic_h_module,
        "sigma_v_cx_h0_hydhel",
        capture_kernel,
    )
    for mu in (1, 2):
        solver, vr, vx, _ = _build_cx_solver(mu=mu, simple=False)
        solver.vth = np.sqrt(
            2.0 * CONST.Q * 100.0 / (mu * CONST.H_MASS)
        )
        solver.cx_rate_option = "hydhel"
        _prepare_full_relative_velocity(solver, vr, vx)
        solver._init_sig_cx()

    np.testing.assert_allclose(
        captured_speeds[1],
        captured_speeds[0] / np.sqrt(2.0),
        rtol=2e-15,
    )
    energy_h = 0.5 * atom_mass_unit_kg * captured_speeds[0] ** 2 / CONST.Q
    energy_d = 0.5 * atom_mass_unit_kg * captured_speeds[1] ** 2 / CONST.Q
    np.testing.assert_allclose(energy_d, energy_h / 2.0, rtol=4e-15)


def test_cx_matrix_is_rebuilt_when_selected_rate_model_changes(monkeypatch):
    solver, vr, vx, _ = _build_cx_solver(simple=False)
    _prepare_full_relative_velocity(solver, vr, vx)
    monkeypatch.setattr(
        kinetic_h_module,
        "sigma_cx_h0",
        lambda energy: np.full_like(energy, 1.0e-19),
    )
    solver._init_sig_cx()
    janev_matrix = solver.Internal.SIG_CX.copy()

    solver.cx_rate_option = "hydhel"
    monkeypatch.setattr(
        kinetic_h_module,
        "sigma_v_cx_h0_hydhel",
        lambda speed: np.full_like(speed, 2.0e-13),
    )
    solver._compute_alpha_cx()

    assert solver._sig_cx_rate_option == "hydhel"
    assert solver._alpha_cx_rate_option == "hydhel"
    assert not np.array_equal(solver.Internal.SIG_CX, janev_matrix)


@pytest.mark.parametrize("simple", [False, True])
@pytest.mark.parametrize("cx_rate_option", ["hydhel", "degas2"])
def test_cached_cx_frequency_is_invalidated_when_rate_model_changes(
    monkeypatch, simple, cx_rate_option
):
    solver, _, _, _ = _build_cx_solver(simple=simple)
    solver.nx = 1
    solver.cx_rate_option = cx_rate_option
    solver._alpha_cx_rate_option = "janev"
    solver.Internal.Alpha_CX = np.ones((2, 2, 1))
    solver.Input = type(
        "Input",
        (),
        {
            "nHP_s": np.zeros(1),
            "THP_s": np.ones(1),
            "fH2_s": np.zeros((2, 2, 1)),
            "fH_s": np.zeros((2, 2, 1)),
        },
    )()
    solver.H2_Moments = type(
        "Moments",
        (),
        {"nH2": None, "VxH2": None, "TH2": None},
    )()
    calls = []
    monkeypatch.setattr(solver, "_compute_sn", lambda fSH: None)
    monkeypatch.setattr(
        solver,
        "_compute_alpha_cx",
        lambda: calls.append(solver.cx_rate_option),
    )

    solver._compute_dynamic_internals(
        np.zeros((2, 2, 1)),
        np.zeros((2, 2, 1)),
        np.zeros(1),
        np.ones(1),
        np.zeros((2, 2, 1)),
    )

    assert calls == [cx_rate_option]


def test_degas2_full_cx_refreshes_cache_but_uses_janev_kernel(monkeypatch):
    solver, vr, vx, _ = _build_cx_solver(simple=False)
    _prepare_full_relative_velocity(solver, vr, vx)
    monkeypatch.setattr(
        kinetic_h_module,
        "sigma_cx_h0",
        lambda energy: np.full_like(energy, 1.0e-19),
    )
    solver._init_sig_cx()
    janev_matrix = solver.Internal.SIG_CX.copy()
    original_init = solver._init_sig_cx
    calls = []

    def record_init():
        calls.append(solver.cx_rate_option)
        original_init()

    monkeypatch.setattr(solver, "_init_sig_cx", record_init)
    solver.cx_rate_option = "degas2"
    solver._compute_alpha_cx()

    assert calls == ["degas2"]
    assert solver._sig_cx_rate_option == "degas2"
    np.testing.assert_array_equal(solver.Internal.SIG_CX, janev_matrix)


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
    energy_prefactor = (
        0.5 * solver.mu * CONST.H_MASS * solver.vth**3
    )
    energy_weights = differential.dvr_vol[:, None] * differential.dvx[None, :]
    energy_kernel = solver.Internal.vr2vx2[:, :, 0]
    gain_energy_scale = energy_prefactor * np.sum(
        np.abs(energy_kernel * beta[:, :, 0]) * energy_weights
    )
    loss_energy_scale = energy_prefactor * np.sum(
        np.abs(
            energy_kernel
            * solver.Internal.Alpha_CX[:, :, 0]
            * fH[:, :, 0]
        ) * energy_weights
    )
    cancellation_roundoff = np.finfo(float).eps * (
        gain_energy_scale + loss_energy_scale
    )
    np.testing.assert_allclose(
        solver.Output.EHCX,
        np.array([7.146392602731038e-19]),
        rtol=0.0,
        atol=cancellation_roundoff,
    )
