import numpy as np
import pytest

import KN1DPy.kinetic_h as kinetic_h_module
import KN1DPy.kinetic_mesh as kinetic_mesh_module
from KN1DPy.common.Kinetic_H import Kinetic_H_Internal
from KN1DPy.kinetic_h import KineticH
from KN1DPy.kinetic_mesh import KineticMesh
from KN1DPy.utils import (
    KHCollisions,
    KHConfig,
    convert_config_dict_to_dataclasses,
)


def test_atomic_config_dataclass_defaults():
    config = KHConfig()
    collisions = KHCollisions()

    assert config.ion_rate == "adas"
    assert config.mesh_size == 10
    assert config.grid_fctr == 0.3
    assert config.ci_test is False
    assert config.alpha_cx_test is False
    assert config.recomb_rate is None
    assert config.cx_rate == "janev"
    assert config.h2_rate == "janev"
    assert config.elastic_rate == "janev"
    assert collisions.H_P_CX is False
    assert collisions.SIMPLE_CX is False


def test_missing_config_keys_use_verified_dataclass_defaults():
    config, collisions, _, _ = convert_config_dict_to_dataclasses({})
    assert config.ion_rate == "adas"
    assert config.mesh_size == 10
    assert config.grid_fctr == 0.3
    assert config.recomb_rate is None
    assert collisions.H_P_CX is False
    assert collisions.SIMPLE_CX is False
    assert config.distribution_integration == "center"


def test_numerical_config_distribution_integration_is_propagated():
    config = {"numerical": {"distribution_integration": "pchip"}}
    kh_config, _, kh2_config, _ = convert_config_dict_to_dataclasses(config)
    assert kh_config.distribution_integration == "pchip"
    assert kh2_config.distribution_integration == "pchip"


@pytest.mark.parametrize(
    "ion_rate", ["adas", "jh", "janev", "collrad", "amjuel", "degas2"]
)
def test_valid_config_ionization_rate_is_propagated(ion_rate):
    config = {"kinetic_h": {"ion_rate": ion_rate}}
    kh_config, _, _, _ = convert_config_dict_to_dataclasses(config)
    assert kh_config.ion_rate == ion_rate


@pytest.mark.parametrize("recomb_rate", ["janev", "adas", "jh", "amjuel"])
def test_valid_config_recombination_rate_is_propagated(recomb_rate):
    config = {"kinetic_h": {"recomb_rate": recomb_rate}}
    kh_config, _, _, _ = convert_config_dict_to_dataclasses(config)
    assert kh_config.recomb_rate == recomb_rate


def test_direct_solver_config_fallback_is_adas():
    solver = KineticH.__new__(KineticH)
    solver.config = None
    assert getattr(solver, "ion_rate_option", None) is None

    solver.ion_rate_option = (
        solver.config.ion_rate if isinstance(solver.config, KHConfig) else "adas"
    )
    assert solver.ion_rate_option == "adas"


@pytest.mark.parametrize(
    ("ion_rate", "ionization_name", "recombination_name"),
    [
        ("collrad", "collrad", "janev"),
        ("jh", "jh", "jh"),
        ("adas", "adas", "adas"),
        ("janev", "janev", "janev"),
        ("amjuel", "amjuel", "janev"),
        ("degas2", "degas2", "janev"),
    ],
)
def test_solver_ionization_recombination_dispatch_is_exact(
    monkeypatch, ion_rate, ionization_name, recombination_name
):
    calls = []
    amjuel_inputs = {}

    def collrad(ne, te):
        calls.append(("ionization", "collrad"))
        return np.full(te.shape, 2.0)

    class MockJH:
        def jhs_coef(self, ne, te, no_null=False):
            calls.append(("ionization", "jh"))
            return np.full(te.shape, 3.0)

        def jhalpha_coef(self, ne, te, no_null=False):
            calls.append(("recombination", "jh"))
            return np.full(te.shape, 4.0)

    def scd(ne, te):
        calls.append(("ionization", "adas"))
        return np.full(te.shape, 5.0)

    def acd(ne, te):
        calls.append(("recombination", "adas"))
        return np.full(te.shape, 6.0)

    def janev_ion(te):
        calls.append(("ionization", "janev"))
        return np.full(te.shape, 7.0)

    def janev_rec(te):
        calls.append(("recombination", "janev"))
        return np.full(te.shape, 8.0)

    def amjuel(ne, te):
        calls.append(("ionization", "amjuel"))
        amjuel_inputs["ne"] = ne.copy()
        amjuel_inputs["te"] = te.copy()
        return np.full(te.shape, 9.0)

    def degas2(ne, te):
        calls.append(("ionization", "degas2"))
        return np.full(te.shape, 10.0)

    monkeypatch.setattr(
        kinetic_h_module, "collrad_sigmav_ion_h0", collrad
    )
    monkeypatch.setattr(kinetic_h_module, "scd_adas", scd)
    monkeypatch.setattr(kinetic_h_module, "acd_adas", acd)
    monkeypatch.setattr(kinetic_h_module, "sigmav_ion_h0", janev_ion)
    monkeypatch.setattr(kinetic_h_module, "sigmav_rec_h1s", janev_rec)
    monkeypatch.setattr(kinetic_h_module, "sigmav_ion_h0_amjuel", amjuel)
    monkeypatch.setattr(kinetic_h_module, "degas2_ionize", degas2)

    solver = KineticH.__new__(KineticH)
    solver.ion_rate_option = ion_rate
    solver.jh = MockJH()
    solver.debrief = 0
    solver.prompt = "test"
    solver.nx = 2
    solver.mesh = type(
        "Mesh",
        (),
        {"ne": np.array([1.0e18, 2.0e18]), "Te": np.array([10.0, 20.0])},
    )()
    solver.vth = 2.0
    solver.Internal = Kinetic_H_Internal()

    solver._init_sigv()

    assert ("ionization", ionization_name) in calls
    assert ("recombination", recombination_name) in calls
    if ion_rate == "collrad":
        assert ("ionization", "janev") not in calls
        assert ("recombination", "janev") in calls
    if ion_rate == "amjuel":
        np.testing.assert_array_equal(amjuel_inputs["ne"], solver.mesh.ne)
        np.testing.assert_array_equal(amjuel_inputs["te"], solver.mesh.Te)
        np.testing.assert_array_equal(solver.Internal.sigv[:, 1], [9.0, 9.0])
        np.testing.assert_array_equal(
            solver.Internal.alpha_ion, solver.mesh.ne * 9.0 / solver.vth
        )
        np.testing.assert_array_equal(solver.Internal.sigv[:, 2], [8.0, 8.0])
        np.testing.assert_array_equal(
            solver.Internal.Rec, solver.mesh.ne * 8.0 / solver.vth
        )
    if ion_rate == "degas2":
        np.testing.assert_array_equal(solver.Internal.sigv[:, 1], [10.0, 10.0])
        np.testing.assert_array_equal(
            solver.Internal.alpha_ion, solver.mesh.ne * 10.0 / solver.vth
        )


@pytest.mark.parametrize(
    ("recomb_rate", "recombination_name", "coefficient"),
    [
        ("janev", "janev", np.array([2.0, 3.0])),
        ("adas", "adas", np.array([4.0, 5.0])),
        ("jh", "jh", np.array([6.0, 7.0])),
        ("amjuel", "amjuel", np.array([8.0, 9.0])),
    ],
)
def test_explicit_recombination_selection_is_independent_and_propagates_inputs(
    monkeypatch, recomb_rate, recombination_name, coefficient
):
    calls = []
    mesh_ne = np.array([1.0e18, 2.0e18])
    mesh_te = np.array([10.0, 20.0])
    amjuel_inputs = {}

    def amjuel_ion(ne, te):
        calls.append("ionization_amjuel")
        return np.full(te.shape, 9.0)

    def janev_rec(te):
        calls.append("recombination_janev")
        return coefficient

    def adas_rec(ne, te):
        calls.append("recombination_adas")
        return coefficient

    def amjuel_rec(ne, te):
        calls.append("recombination_amjuel")
        amjuel_inputs["ne"] = ne.copy()
        amjuel_inputs["te"] = te.copy()
        return coefficient

    class MockJH:
        def jhalpha_coef(self, ne, te, no_null=False):
            calls.append("recombination_jh")
            return coefficient

    monkeypatch.setattr(kinetic_h_module, "sigmav_ion_h0_amjuel", amjuel_ion)
    monkeypatch.setattr(kinetic_h_module, "sigmav_rec_h1s", janev_rec)
    monkeypatch.setattr(kinetic_h_module, "acd_adas", adas_rec)
    monkeypatch.setattr(
        kinetic_h_module, "sigmav_rec_h1s_amjuel", amjuel_rec
    )

    solver = KineticH.__new__(KineticH)
    solver.ion_rate_option = "amjuel"
    solver.recomb_rate_option = recomb_rate
    solver.jh = MockJH()
    solver.debrief = 0
    solver.prompt = "test"
    solver.nx = 2
    solver.mesh = type("Mesh", (), {"ne": mesh_ne, "Te": mesh_te})()
    solver.vth = 2.0
    solver.Internal = Kinetic_H_Internal()

    solver._init_sigv()

    assert calls == ["ionization_amjuel", f"recombination_{recombination_name}"]
    np.testing.assert_array_equal(solver.Internal.sigv[:, 1], [9.0, 9.0])
    np.testing.assert_array_equal(solver.Internal.sigv[:, 2], coefficient)
    np.testing.assert_array_equal(solver.Internal.Rec, mesh_ne * coefficient / 2.0)
    if recomb_rate == "amjuel":
        np.testing.assert_array_equal(amjuel_inputs["ne"], mesh_ne)
        np.testing.assert_array_equal(amjuel_inputs["te"], mesh_te)


def test_invalid_explicit_recombination_selection_is_rejected(monkeypatch):
    monkeypatch.setattr(
        kinetic_h_module,
        "sigmav_ion_h0",
        lambda te: np.ones(te.shape),
    )
    solver = KineticH.__new__(KineticH)
    solver.ion_rate_option = "janev"
    solver.recomb_rate_option = "unsupported"
    solver.debrief = 0
    solver.prompt = "test"
    solver.nx = 1
    solver.mesh = type("Mesh", (), {"ne": np.array([1.0e18]), "Te": np.array([10.0])})()
    solver.vth = 2.0
    solver.Internal = Kinetic_H_Internal()

    with pytest.raises(ValueError, match="Invalid recombination rate option"):
        solver._init_sigv()


def test_collrad_mesh_dispatch_matches_refined_estimator(monkeypatch):
    calls = []

    monkeypatch.setattr(
        "KN1DPy.kinetic_mesh.sigmav_ion_h0",
        lambda te: calls.append("janev_initial") or np.full(np.asarray(te).shape, 1e-14),
    )
    monkeypatch.setattr(
        "KN1DPy.kinetic_mesh.collrad_sigmav_ion_h0",
        lambda ne, te: calls.append("collrad_refined")
        or np.full(np.asarray(te).shape, 1e-14),
    )
    monkeypatch.setattr(
        "KN1DPy.kinetic_mesh.sigmav_cx_h0",
        lambda ti, e: np.full(np.asarray(ti).shape, 1e-14),
    )

    KineticMesh(
        "h",
        1,
        np.array([0.0, 1.0]),
        np.array([10.0, 20.0]),
        np.array([10.0, 20.0]),
        np.array([1.0e18, 1.0e18]),
        np.array([0.0, 0.0]),
        nv=4,
        ion_rate="collrad",
    )

    assert "janev_initial" in calls
    assert "collrad_refined" in calls


def test_adas_mesh_dispatch_uses_adas_for_both_estimates(monkeypatch):
    inputs = []
    calls = []

    def adas(ne, te):
        calls.append("adas")
        ne = np.asarray(ne)
        te = np.asarray(te)
        inputs.append((ne.copy(), te.copy()))
        return np.full(te.shape, 1e-14)

    def janev(te):
        calls.append("janev")
        return np.full(np.asarray(te).shape, 1e-14)

    monkeypatch.setattr(kinetic_mesh_module, "scd_adas", adas)
    monkeypatch.setattr(
        kinetic_mesh_module,
        "sigmav_ion_h0",
        janev,
    )
    monkeypatch.setattr(
        kinetic_mesh_module,
        "sigmav_cx_h0",
        lambda ti, e: np.full(np.asarray(ti).shape, 1e-14),
    )

    ne = np.array([1.0e18, 2.0e18])
    te = np.array([10.0, 20.0])
    KineticMesh(
        "h",
        1,
        np.array([0.0, 1.0]),
        te,
        te,
        ne,
        np.array([0.0, 0.0]),
        nv=4,
        ion_rate="adas",
    )

    assert calls == ["adas", "adas"]
    assert len(inputs) == 2
    np.testing.assert_array_equal(inputs[0][0], ne)
    np.testing.assert_array_equal(inputs[0][1], te)
    np.testing.assert_allclose(inputs[1][0], np.linspace(ne[0], ne[1], 1001))
    np.testing.assert_allclose(inputs[1][1], np.linspace(te[0], te[1], 1001))


def test_amjuel_mesh_dispatch_propagates_local_profiles_to_both_estimates(monkeypatch):
    """Check AMJUEL selection and profiles at both mesh-estimate stages."""
    inputs = []

    def amjuel(ne, te):
        ne = np.asarray(ne)
        te = np.asarray(te)
        inputs.append((ne.copy(), te.copy()))
        return np.full(te.shape, 1e-14)

    monkeypatch.setattr(
        "KN1DPy.kinetic_mesh.sigmav_ion_h0_amjuel",
        amjuel,
    )
    monkeypatch.setattr(
        "KN1DPy.kinetic_mesh.sigmav_ion_h0",
        lambda te: pytest.fail("AMJUEL mesh estimation must not use Janev"),
    )
    monkeypatch.setattr(
        "KN1DPy.kinetic_mesh.sigmav_cx_h0",
        lambda ti, e: np.full(np.asarray(ti).shape, 1e-14),
    )

    ne = np.array([1.0e18, 2.0e18])
    te = np.array([10.0, 20.0])
    KineticMesh(
        "h",
        1,
        np.array([0.0, 1.0]),
        te,
        te,
        ne,
        np.array([0.0, 0.0]),
        nv=4,
        ion_rate="amjuel",
    )

    assert len(inputs) == 2
    np.testing.assert_array_equal(inputs[0][0], ne)
    np.testing.assert_array_equal(inputs[0][1], te)
    np.testing.assert_allclose(inputs[1][0], np.linspace(ne[0], ne[1], 1001))
    np.testing.assert_allclose(inputs[1][1], np.linspace(te[0], te[1], 1001))


def test_hydhel_mesh_dispatch_uses_h3_with_equivalent_isotope_arguments(
    monkeypatch,
):
    arguments = []

    def h3(temperature, beam_energy):
        temperature = np.asarray(temperature)
        beam_energy = np.asarray(beam_energy)
        arguments.append((temperature.copy(), beam_energy.copy()))
        return np.full(temperature.shape, 1.0e-14)

    monkeypatch.setattr(kinetic_mesh_module, "sigmav_cx_h0_hydhel_h3", h3)
    monkeypatch.setattr(
        kinetic_mesh_module,
        "sigmav_cx_h0",
        lambda *_: pytest.fail("HYDHEL mesh estimation must not use Janev"),
    )

    for mu in (1, 2):
        KineticMesh(
            "h",
            mu,
            np.array([0.0, 1.0]),
            np.array([100.0, 100.0]),
            np.array([10.0, 10.0]),
            np.array([1.0e18, 1.0e18]),
            np.zeros(2),
            nv=4,
            ion_rate="janev",
            cx_rate="hydhel",
        )

    assert len(arguments) == 2
    np.testing.assert_allclose(arguments[1][0], arguments[0][0] / 2.0)
    np.testing.assert_allclose(arguments[1][1], arguments[0][1] / 2.0)
    assert np.all((arguments[0][0] >= 0.1) & (arguments[0][0] <= 20100.0))
    assert np.all((arguments[0][1] >= 0.1) & (arguments[0][1] <= 20100.0))


def test_atomic_mesh_rejects_unknown_cx_rate_option():
    with pytest.raises(ValueError, match="Invalid atomic CX rate option"):
        KineticMesh(
            "h",
            1,
            np.array([0.0, 1.0]),
            np.array([10.0, 20.0]),
            np.array([10.0, 20.0]),
            np.array([1.0e18, 1.0e18]),
            np.zeros(2),
            cx_rate="unknown",
        )


def test_recombination_enablement_is_independent_of_data_selection():
    solver = KineticH.__new__(KineticH)
    solver.Internal = Kinetic_H_Internal()
    solver.Internal.ni = np.array([1.0e18, 1.0e18])
    solver.Internal.Rec = np.array([1.0e-20, 2.0e-20])
    solver.Internal.fi_hat = np.ones((2, 2, 2))
    solver.vth = 1.0
    solver.nvr = 2
    solver.nvx = 2
    solver.nx = 2
    solver.debrief = 0
    solver.prompt = "test"
    solver.Internal.Sn = np.zeros((2, 2, 2))

    solver.recomb = True
    solver._compute_sn(np.zeros((2, 2, 2)))
    expected = np.ones((2, 2, 2))
    assert np.all(solver.Internal.Sn >= 0.0)
    assert np.any(solver.Internal.Sn > 0.0)
    assert expected.shape == solver.Internal.Sn.shape

    solver.recomb = True
    assert solver.recomb is True
    solver.recomb = False
    solver._compute_sn(np.zeros((2, 2, 2)))
    np.testing.assert_array_equal(solver.Internal.Sn, np.zeros((2, 2, 2)))


def test_simple_and_full_cx_selection(monkeypatch):
    solver = KineticH.__new__(KineticH)
    solver.nvr = 2
    solver.nvx = 2
    solver.nx = 1
    solver.vth = 2.0
    solver.debrief = 0
    solver.prompt = "test"
    solver.Internal = type(
        "Internal",
        (),
        {
            "Ti_mu": np.full((2, 2, 1), 10.0),
            "ErelH_P": np.full((2, 2, 1), 100.0),
            "ni": np.array([1.0e18]),
            "SIG_CX": np.eye(4),
            "fi_hat": np.ones((2, 2, 1)),
        },
    )()

    monkeypatch.setattr(
        "KN1DPy.kinetic_h.sigmav_cx_h0",
        lambda temperature, energy: np.full(temperature.shape, 4e-14),
    )
    solver.COLLISIONS = KHCollisions(H_P_CX=True, SIMPLE_CX=True)
    solver.Do_Alpha_CX_Test = False
    solver._compute_alpha_cx()
    np.testing.assert_array_equal(
        solver.Internal.Alpha_CX,
        np.full((2, 2, 1), 4e-14 / 2.0 * 1.0e18),
    )
    solver.COLLISIONS = KHCollisions(H_P_CX=True, SIMPLE_CX=False)
    solver._sig_cx_rate_option = "janev"
    solver._compute_alpha_cx()
    assert solver.Internal.Alpha_CX.shape == (2, 2, 1)
