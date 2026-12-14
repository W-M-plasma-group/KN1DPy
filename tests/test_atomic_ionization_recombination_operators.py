import numpy as np

import KN1DPy.kinetic_h as kinetic_h_module
from KN1DPy.common.Kinetic_H import (
    Kinetic_H_Internal,
    Kinetic_H_Output,
)
from KN1DPy.kinetic_h import CollisionType, KineticH
from KN1DPy.make_dvr_dvx import VSpace_Differentials


def _build_operator_solver(ne, ni=None, vth=100.0, recomb=True, ni_correct=False):
    vr = np.array([0.5, 1.5])
    vx = np.array([-1.5, -0.5, 0.5, 1.5])
    differential = VSpace_Differentials(vr, vx)

    nx = np.asarray(ne).size
    solver = KineticH.__new__(KineticH)
    solver.nvr = vr.size
    solver.nvx = vx.size
    solver.nx = nx
    solver.vx_pos = np.nonzero(vx > 0)[0]
    solver.vx_neg = np.nonzero(vx < 0)[0]
    solver.vx_zero = np.nonzero(vx == 0)[0]
    solver.mu = 1
    solver.vth = vth
    solver.recomb = recomb
    solver.ni_correct = ni_correct
    solver.debrief = 0
    solver.prompt = "test "
    solver.dvr_vol = differential.dvr_vol
    solver.dvx = differential.dvx
    solver.mesh = type(
        "Mesh",
        (),
        {
            "vr": vr,
            "vx": vx,
            "ne": np.asarray(ne),
            "Te": np.full(nx, 100.0),
        },
    )()
    solver.Internal = Kinetic_H_Internal()
    solver.Internal.ni = np.asarray(ne if ni is None else ni)
    solver.Internal.vr2vx2 = (
        vr[:, None, None] ** 2
        + vx[None, :, None] ** 2
        + np.zeros((1, 1, nx))
    )
    solver.Internal.Alpha_CX = np.zeros((vr.size, vx.size, nx))
    solver.Output = Kinetic_H_Output(nx)
    solver.COLLISIONS = type(
        "Collisions",
        (),
        {
            "H_P_CX": False,
            "H_H_EL": False,
            "H_P_EL": False,
            "H2_H_EL": False,
        },
    )()
    return solver, vr, vx, differential


def _constant_unit_normalized_distribution(solver, neutral_density):
    volume = np.sum(solver.dvr_vol[:, None] * solver.dvx[None, :])
    f = np.empty((solver.nvr, solver.nvx, solver.nx))
    for k in range(solver.nx):
        f[:, :, k] = neutral_density[k] / volume
    return f


def test_zero_and_constant_ionization_normalized_and_physical_rates(monkeypatch):
    ne = np.array([1.0e18, 2.0e18])
    nH = np.array([3.0e18, 4.0e18])
    vth = 125.0
    kion = 2.0e-14
    solver, _, _, _ = _build_operator_solver(ne, vth=vth)

    def prescribed_ionization(te):
        return np.full(te.shape, kion)

    monkeypatch.setattr(
        kinetic_h_module,
        "sigmav_ion_h0",
        prescribed_ionization,
    )
    solver.ion_rate_option = "janev"
    solver._init_sigv()

    np.testing.assert_allclose(
        solver.Internal.alpha_ion,
        ne * kion / vth,
        rtol=1e-13,
    )

    fH = _constant_unit_normalized_distribution(solver, nH)
    alpha_c = np.broadcast_to(
        solver.Internal.alpha_ion[None, None, :],
        fH.shape,
    )
    Beta_CX_sum = np.zeros_like(fH)
    gamma_wall = np.zeros_like(fH)
    collision_freqs = CollisionType(
        H_H=np.zeros(solver.nx),
        H_P=np.zeros(solver.nx),
        H_H2=np.zeros(solver.nx),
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
    solver.Internal.Sn = np.zeros_like(fH)
    solver.Internal.Rec = np.zeros(solver.nx)
    solver.Internal.fi_hat = np.ones_like(fH)
    solver.Internal.fi_hat /= np.sum(
        solver.dvr_vol[:, None] * solver.Internal.fi_hat[:, :, 0]
        * solver.dvx[None, :]
    )
    for k in range(solver.nx):
        solver.Internal.fi_hat[:, :, k] = solver.Internal.fi_hat[:, :, 0]

    results = solver._compile_results(
        fH,
        nH,
        np.zeros_like(fH),
        gamma_wall,
        alpha_c,
        Beta_CX_sum,
        collision_freqs,
        m_sums,
    )
    np.testing.assert_allclose(
        results.Sion,
        ne * nH * kion,
        rtol=2e-14,
    )

    solver.Internal.alpha_ion[:] = 0.0
    np.testing.assert_array_equal(
        solver.Internal.alpha_ion,
        np.zeros(solver.nx),
    )


def test_spatially_varying_ionization_and_neutral_density_scaling(monkeypatch):
    ne = np.array([1.0e18, 2.0e18, 4.0e18])
    nH = np.array([5.0e17, 1.0e18, 2.0e18])
    kion = np.array([1.0e-20, 3.0e-20, 7.0e-20])
    vth = 80.0
    solver, _, _, _ = _build_operator_solver(ne, vth=vth)

    monkeypatch.setattr(
        kinetic_h_module,
        "sigmav_ion_h0",
        lambda te: kion,
    )
    solver.ion_rate_option = "janev"
    solver._init_sigv()

    np.testing.assert_allclose(
        solver.Internal.alpha_ion,
        ne * kion / vth,
        rtol=1e-13,
    )

    double_neutral = nH * 2.0
    fH = _constant_unit_normalized_distribution(solver, nH)
    fH_double = _constant_unit_normalized_distribution(solver, double_neutral)
    alpha_c = np.broadcast_to(
        solver.Internal.alpha_ion[None, None, :],
        fH.shape,
    )
    Beta_CX_sum = np.zeros_like(fH)
    gamma_wall = np.zeros_like(fH)
    collision_freqs = CollisionType(
        H_H=np.zeros(solver.nx),
        H_P=np.zeros(solver.nx),
        H_H2=np.zeros(solver.nx),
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
    solver.Internal.Sn = np.zeros_like(fH)
    solver.Internal.Rec = np.zeros(solver.nx)
    solver.Internal.fi_hat = np.ones_like(fH)
    solver.Internal.fi_hat /= np.sum(
        solver.dvr_vol[:, None] * solver.Internal.fi_hat[:, :, 0]
        * solver.dvx[None, :]
    )
    for k in range(solver.nx):
        solver.Internal.fi_hat[:, :, k] = solver.Internal.fi_hat[:, :, 0]

    base = solver._compile_results(
        fH,
        nH,
        np.zeros_like(fH),
        gamma_wall,
        alpha_c,
        Beta_CX_sum,
        collision_freqs,
        m_sums,
    )
    doubled = solver._compile_results(
        fH_double,
        double_neutral,
        np.zeros_like(fH),
        gamma_wall,
        alpha_c,
        Beta_CX_sum,
        collision_freqs,
        m_sums,
    )
    np.testing.assert_allclose(
        doubled.Sion,
        2.0 * base.Sion,
        rtol=2e-14,
    )


def test_ionization_is_invariant_to_consistent_thermal_normalization(monkeypatch):
    ne = np.array([1.0e18])
    nH = np.array([3.0e18])
    kion = 2.0e-14

    for vth in (50.0, 200.0):
        solver, _, _, _ = _build_operator_solver(ne, vth=vth)
        monkeypatch.setattr(
            kinetic_h_module,
            "sigmav_ion_h0",
            lambda te: np.full(te.shape, kion),
        )
        solver.ion_rate_option = "janev"
        solver._init_sigv()
        np.testing.assert_allclose(
            solver.Internal.alpha_ion,
            ne * kion / vth,
            rtol=1e-13,
        )

        fH = _constant_unit_normalized_distribution(solver, nH)
        alpha_c = np.broadcast_to(
            solver.Internal.alpha_ion[None, None, :],
            fH.shape,
        )
        Beta_CX_sum = np.zeros_like(fH)
        gamma_wall = np.zeros_like(fH)
        collision_freqs = CollisionType(
            H_H=np.zeros(solver.nx),
            H_P=np.zeros(solver.nx),
            H_H2=np.zeros(solver.nx),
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
        solver.Internal.Sn = np.zeros_like(fH)
        solver.Internal.Rec = np.zeros(solver.nx)
        solver.Internal.fi_hat = np.ones_like(fH)
        solver.Internal.fi_hat /= np.sum(
            solver.dvr_vol[:, None] * solver.Internal.fi_hat[:, :, 0]
            * solver.dvx[None, :]
        )
        results = solver._compile_results(
            fH,
            nH,
            np.zeros_like(fH),
            gamma_wall,
            alpha_c,
            Beta_CX_sum,
            collision_freqs,
            m_sums,
        )
        np.testing.assert_allclose(
            results.Sion,
            ne * nH * kion,
            rtol=2e-14,
        )


def test_zero_and_constant_recombination_and_ion_density_correction(monkeypatch):
    ne = np.array([1.0e18, 2.0e18])
    nHP = np.array([0.25e18, 1.5e18])
    krec = 3.0e-19
    vth = 140.0
    solver, _, _, differential = _build_operator_solver(
        ne,
        ni=nHP,
        vth=vth,
        ni_correct=True,
    )

    solver._compute_ni(nHP)
    np.testing.assert_allclose(
        solver.Internal.ni,
        np.maximum(ne - nHP, 0.01 * ne),
        rtol=1e-13,
    )

    monkeypatch.setattr(
        kinetic_h_module,
        "sigmav_rec_h1s_amjuel",
        lambda ne, te: np.full(te.shape, krec),
    )
    solver.ion_rate_option = "janev"
    solver.recomb_rate_option = "amjuel"
    solver._init_sigv()
    np.testing.assert_allclose(
        solver.Internal.Rec,
        ne * krec / vth,
        rtol=1e-13,
    )

    volume = np.sum(differential.dvr_vol[:, None] * differential.dvx[None, :])
    fi_hat = np.ones((solver.nvr, solver.nvx, solver.nx)) / volume
    solver.Internal.fi_hat = fi_hat

    fSH = np.zeros_like(fi_hat)
    solver._compute_sn(fSH)
    integrated_source = np.empty(solver.nx)
    for k in range(solver.nx):
        integrated_source[k] = np.sum(
            solver.dvr_vol
            * (solver.Internal.Sn[:, :, k] @ solver.dvx)
        )

    physical_source = solver.vth * solver.Internal.ni * solver.Internal.Rec
    np.testing.assert_allclose(
        solver.vth * integrated_source,
        physical_source,
        rtol=2e-14,
    )

    solver.recomb = False
    solver._compute_sn(fSH)
    np.testing.assert_array_equal(
        solver.Internal.Sn,
        np.zeros_like(solver.Internal.Sn),
    )
    solver.recomb = True


def test_recombination_disablement_zeroes_reported_source():
    ne = np.array([1.0e18, 2.0e18])
    solver, _, _, _ = _build_operator_solver(ne, vth=100.0)
    solver.Internal.ni = ne
    solver.Internal.Rec = np.array([1.0e-19, 2.0e-19])

    solver.recomb = True
    fH = _constant_unit_normalized_distribution(solver, ne)
    nH = ne
    alpha_c = np.zeros_like(fH)
    Beta_CX_sum = np.zeros_like(fH)
    gamma_wall = np.zeros_like(fH)
    collision_freqs = CollisionType(
        H_H=np.zeros(solver.nx),
        H_P=np.zeros(solver.nx),
        H_H2=np.zeros(solver.nx),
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
    solver.Internal.alpha_ion = np.zeros(solver.nx)
    solver.Internal.Sn = np.zeros_like(fH)
    solver.Internal.fi_hat = np.ones_like(fH)
    volume = np.sum(solver.dvr_vol[:, None] * solver.dvx[None, :])
    solver.Internal.fi_hat /= volume

    solver.recomb = True
    solver._compile_results(
        fH,
        nH,
        np.zeros_like(fH),
        gamma_wall,
        alpha_c,
        Beta_CX_sum,
        collision_freqs,
        m_sums,
    )
    np.testing.assert_allclose(
        solver.Output.SRecomb,
        solver.vth * solver.Internal.ni * solver.Internal.Rec,
        rtol=1e-13,
    )

    solver.recomb = False
    solver._compile_results(
        fH,
        nH,
        np.zeros_like(fH),
        gamma_wall,
        alpha_c,
        Beta_CX_sum,
        collision_freqs,
        m_sums,
    )
    np.testing.assert_array_equal(
        solver.Output.SRecomb,
        np.zeros(solver.nx),
    )


def test_combined_ionization_recombination_particle_balance(monkeypatch):
    ne = np.array([1.0e18, 1.0e18])
    ni = ne
    nH = np.array([2.0e18, 2.0e18])
    kion = 1.0e-14
    krec = 2.0e-19
    vth = 125.0
    solver, _, _, differential = _build_operator_solver(
        ne,
        ni=ni,
        vth=vth,
        recomb=True,
    )

    monkeypatch.setattr(
        kinetic_h_module,
        "sigmav_ion_h0",
        lambda te: np.full(te.shape, kion),
    )
    monkeypatch.setattr(
        kinetic_h_module,
        "sigmav_rec_h1s",
        lambda te: np.full(te.shape, krec),
    )
    solver.ion_rate_option = "janev"
    solver._init_sigv()

    volume = np.sum(differential.dvr_vol[:, None] * differential.dvx[None, :])
    fi_hat = np.ones((solver.nvr, solver.nvx, solver.nx)) / volume
    solver.Internal.fi_hat = fi_hat
    fH = _constant_unit_normalized_distribution(solver, nH)
    solver._compute_sn(np.zeros_like(fH))

    alpha_c = np.broadcast_to(
        solver.Internal.alpha_ion[None, None, :],
        fH.shape,
    )
    Beta_CX_sum = np.zeros_like(fH)
    gamma_wall = np.zeros_like(fH)
    collision_freqs = CollisionType(
        H_H=np.zeros(solver.nx),
        H_P=np.zeros(solver.nx),
        H_H2=np.zeros(solver.nx),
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

    results = solver._compile_results(
        fH,
        nH,
        np.zeros_like(fH),
        gamma_wall,
        alpha_c,
        Beta_CX_sum,
        collision_freqs,
        m_sums,
    )

    recombination = solver.vth * ni * solver.Internal.Rec
    ionization = ne * nH * kion
    net = recombination - ionization
    np.testing.assert_allclose(
        results.NetHSource,
        net,
        rtol=2e-14,
    )
    np.testing.assert_allclose(
        results.Sion,
        ionization,
        rtol=2e-14,
    )
    np.testing.assert_allclose(
        solver.Output.SRecomb,
        recombination,
        rtol=2e-14,
    )
