from types import SimpleNamespace

import numpy as np
import pytest

import KN1DPy.kinetic_h as kinetic_h_module
import KN1DPy.kinetic_h2 as kinetic_h2_module
import KN1DPy.kinetic_mesh as kinetic_mesh_module
import KN1DPy.rates.degas2.degas2_rates as degas2_module
from KN1DPy.kinetic_h import KineticH
from KN1DPy.kinetic_h2 import KineticH2
from KN1DPy.kinetic_mesh import KineticMesh
from KN1DPy.utils import KHCollisions, KHConfig, convert_config_dict_to_dataclasses


def test_rate_config_conversion_preserves_existing_fields_and_adds_degas2():
    config, _, h2_config, _ = convert_config_dict_to_dataclasses(
        {
            "kinetic_h": {
                "ion_rate": "amjuel",
                "recomb_rate": "amjuel",
                "cx_rate": "hydhel",
            },
            "kinetic_h2": {
                "h2_rate": "degas2",
                "elastic_rate": "degas2",
            },
        }
    )

    assert config.ion_rate == "amjuel"
    assert config.recomb_rate == "amjuel"
    assert config.cx_rate == "hydhel"
    assert h2_config.h2_rate == "degas2"
    assert h2_config.elastic_rate == "degas2"

    legacy_positional_config = KHConfig(
        12, 0.4, "amjuel", np.array([3.0]), True, False, "amjuel", "hydhel"
    )
    assert legacy_positional_config.extra_energy_bins_eV.tolist() == [3.0]
    assert legacy_positional_config.recomb_rate == "amjuel"
    assert legacy_positional_config.cx_rate == "hydhel"
    assert legacy_positional_config.h2_rate == "janev"


def test_degas2_simple_cx_dispatch_preserves_per_amu_solver_arguments(monkeypatch):
    solver = KineticH.__new__(KineticH)
    solver.nvr = 2
    solver.nvx = 2
    solver.nx = 1
    solver.vth = 5.0
    solver.debrief = 0
    solver.prompt = "test "
    solver.cx_rate_option = "degas2"
    solver.COLLISIONS = KHCollisions(H_P_CX=True, SIMPLE_CX=True)
    solver.Do_Alpha_CX_Test = False
    temperature = np.full((2, 2, 1), 50.0)
    energy = np.full((2, 2, 1), 125.0)
    solver.Internal = SimpleNamespace(
        Ti_mu=temperature,
        ErelH_P=energy,
        ni=np.array([2.0e18]),
    )
    calls = {}

    def rate(ti_per_amu, energy_per_amu):
        calls["temperature"] = ti_per_amu.copy()
        calls["energy"] = energy_per_amu.copy()
        return np.full(ti_per_amu.shape, 4.0e-14)

    monkeypatch.setattr(kinetic_h_module, "degas2_cx", rate)
    monkeypatch.setattr(
        kinetic_h_module,
        "sigmav_cx_h0",
        lambda *_: pytest.fail("DEGAS-2 simple CX must not dispatch to Janev"),
    )
    solver._compute_alpha_cx()

    np.testing.assert_array_equal(calls["temperature"], temperature)
    np.testing.assert_array_equal(calls["energy"], energy)
    np.testing.assert_allclose(
        solver.Internal.Alpha_CX,
        np.full((2, 2, 1), 4.0e-14 * 2.0e18 / 5.0),
    )


def test_degas2_full_cx_retains_janev_cross_section_kernel(monkeypatch):
    solver = KineticH.__new__(KineticH)
    solver.vth = 2.0
    solver.cx_rate_option = "degas2"
    solver.Internal = SimpleNamespace(
        v_v=np.full((1, 1, 1, 1, 1), 3.0),
        v_v2=np.full((1, 1, 1, 1, 1), 9.0),
    )
    energies = []

    def janev_cross_section(energy):
        energies.append(energy.copy())
        return np.full(energy.shape, 7.0)

    monkeypatch.setattr(kinetic_h_module, "sigma_cx_h0", janev_cross_section)
    result = solver._cx_kernel_normalized()

    assert len(energies) == 1
    np.testing.assert_allclose(result, np.full((1, 1, 1, 1, 1), 21.0))


def test_degas2_hydrogen_molecule_channels_replace_combined_janev_channels(
    monkeypatch,
):
    values = {
        "h2ion": 1.0,
        "h2dis": 2.0,
        "h2dision": 3.0,
        "h2pdis": 4.0,
        "h2pdision": 5.0,
        "h2pdisrec": 6.0,
    }
    calls = []

    for name, value in values.items():
        def rate(ne, te, *, _name=name, _value=value):
            calls.append(_name)
            return np.full(te.shape, _value)

        monkeypatch.setattr(kinetic_h2_module, f"degas2_{name}", rate)

    for name in (
        "sigmav_ion_hh",
        "sigmav_h1s_h1s_hh",
        "sigmav_h1s_h2s_hh",
        "sigmav_p_h1s_hh",
        "sigmav_h2p_h2s_hh",
        "sigmav_h1s_hn3_hh",
        "sigmav_p_h1s_hp",
        "sigmav_p_hn2_hp",
        "sigmav_p_p_hp",
        "sigmav_h1s_hn_hp",
    ):
        monkeypatch.setattr(
            kinetic_h2_module,
            name,
            lambda *_: pytest.fail(f"{name} must not be used by DEGAS-2"),
        )

    solver = KineticH2.__new__(KineticH2)
    solver.h2_rate_option = "degas2"
    solver.elastic_rate_option = "janev"
    solver.sawada = False
    solver.debrief = 0
    solver.prompt = "test "
    solver.nx = 2
    solver.vth = 2.0
    solver.mesh = SimpleNamespace(
        ne=np.array([1.0e18, 2.0e18]),
        Te=np.array([10.0, 20.0]),
    )
    solver.Internal = SimpleNamespace()
    solver._init_sigv()

    np.testing.assert_array_equal(
        solver.Internal.sigv[0, 1:11],
        [1.0, 2.0, 0.0, 3.0, 0.0, 0.0, 4.0, 0.0, 5.0, 6.0],
    )
    np.testing.assert_array_equal(calls, list(values))
    np.testing.assert_allclose(
        solver.Internal.Alpha_Loss,
        solver.mesh.ne * 6.0 / solver.vth,
    )


def test_degas2_atomic_mesh_uses_selected_ionization_and_cx_models(
    monkeypatch,
):
    cx_arguments = []
    ionization_calls = []

    def ionize(ne, te):
        ionization_calls.append((np.asarray(ne).copy(), np.asarray(te).copy()))
        return np.full(np.asarray(te).shape, 1.0e-14)

    def cx(ti_per_amu, energy_per_amu):
        cx_arguments.append(
            (np.asarray(ti_per_amu).copy(), np.asarray(energy_per_amu).copy())
        )
        return np.full(np.broadcast_shapes(np.shape(ti_per_amu), np.shape(energy_per_amu)), 1.0e-14)

    monkeypatch.setattr(kinetic_mesh_module, "degas2_ionize", ionize)
    monkeypatch.setattr(kinetic_mesh_module, "degas2_cx", cx)

    def build_mesh(mu):
        return KineticMesh(
            "h",
            mu,
            np.array([0.0, 1.0]),
            np.array([100.0, 100.0]),
            np.array([20.0, 20.0]),
            np.array([1.0e18, 1.0e18]),
            np.zeros(2),
            nv=4,
            ion_rate="degas2",
            cx_rate="degas2",
            simple_cx=True,
        )

    build_mesh(1)
    hydrogen_cx_temperature, hydrogen_cx_energy = cx_arguments[-1]
    build_mesh(2)
    deuterium_cx_temperature, deuterium_cx_energy = cx_arguments[-1]

    assert len(ionization_calls) == 4
    assert len(cx_arguments) == 2
    assert hydrogen_cx_temperature.shape == (1001,)
    assert hydrogen_cx_energy.shape == (1001,)
    np.testing.assert_allclose(
        deuterium_cx_temperature,
        hydrogen_cx_temperature / 2.0,
    )
    np.testing.assert_allclose(
        deuterium_cx_energy,
        hydrogen_cx_energy / 2.0,
    )


def test_degas2_mesh_uses_janev_proxy_for_full_cx(monkeypatch):
    janev_calls = []

    def janev_rate(temperature, energy):
        janev_calls.append((np.asarray(temperature), np.asarray(energy)))
        return np.full(np.asarray(temperature).shape, 1.0e-14)

    monkeypatch.setattr(kinetic_mesh_module, "sigmav_cx_h0", janev_rate)
    monkeypatch.setattr(
        kinetic_mesh_module,
        "degas2_cx",
        lambda *_: pytest.fail("Full DEGAS-2 CX retains the Janev kernel"),
    )

    KineticMesh(
        "h",
        1,
        np.array([0.0, 1.0]),
        np.array([100.0, 100.0]),
        np.array([20.0, 20.0]),
        np.array([1.0e18, 1.0e18]),
        np.zeros(2),
        nv=4,
        ion_rate="janev",
        cx_rate="degas2",
        simple_cx=False,
    )

    assert len(janev_calls) == 1


def test_degas2_molecular_mesh_uses_selected_effective_rates(monkeypatch):
    calls = []

    for name in ("h2ion", "h2dis", "h2dision"):
        def rate(ne, te, *, _name=name):
            calls.append(_name)
            return np.full(np.asarray(te).shape, 1.0e-14)

        monkeypatch.setattr(kinetic_mesh_module, f"degas2_{name}", rate)
    monkeypatch.setattr(
        kinetic_mesh_module,
        "sigmav_cx_hh",
        lambda temperature, *_: np.zeros(np.asarray(temperature).shape),
    )

    KineticMesh(
        "h2",
        1,
        np.array([0.0, 1.0]),
        np.array([10.0, 10.0]),
        np.array([10.0, 10.0]),
        np.array([1.0e18, 1.0e18]),
        np.zeros(2),
        nv=4,
        h2_rate="degas2",
    )

    assert calls.count("h2ion") == 2
    assert calls.count("h2dis") == 2
    assert calls.count("h2dision") == 2


def test_degas2_tables_fail_with_actionable_error_when_unavailable(
    monkeypatch, tmp_path
):
    monkeypatch.setattr(degas2_module, "DEGAS2_DIR", tmp_path)
    degas2_module._interp.cache_clear()

    with pytest.raises(FileNotFoundError, match="DEGAS2 data are not distributed"):
        degas2_module.degas2_ionize(np.array([1.0e18]), np.array([10.0]))


def test_degas2_elastic_dispatch_is_used_for_atomic_and_molecular_operators(
    monkeypatch,
):
    shape_5d = (1, 1, 1, 1, 1)
    shape_4d = (1, 1, 1, 1)

    atomic = KineticH.__new__(KineticH)
    atomic.debrief = 0
    atomic.prompt = "test "
    atomic.nvr = atomic.nvx = atomic.ntheta = 1
    atomic.vth = 1.0
    atomic.elastic_rate_option = "degas2"
    atomic.dtheta = np.ones(1)
    atomic.Internal = SimpleNamespace(
        v_v=np.ones(shape_5d),
        v_v2=np.ones(shape_5d),
        Vr2pidVrdVx=np.ones(shape_4d),
        vx_vx=np.ones(shape_4d),
    )

    molecular = KineticH2.__new__(KineticH2)
    molecular.debrief = 0
    molecular.prompt = "test "
    molecular.nvr = molecular.nvx = molecular.ntheta = 1
    molecular.vth = 1.0
    molecular.elastic_rate_option = "degas2"
    molecular.dtheta = np.ones(1)
    molecular.Internal = SimpleNamespace(
        v_v=np.ones(shape_5d),
        v_v2=np.ones(shape_5d),
        Vr2pidVrdVx=np.ones(shape_4d),
        vx_vx=np.ones(shape_4d),
    )
    calls = []

    monkeypatch.setattr(
        kinetic_h_module,
        "degas2_elastic_p_h",
        lambda energy: calls.append("h") or np.full(energy.shape, 2.0),
    )
    monkeypatch.setattr(
        kinetic_h2_module,
        "degas2_elastic_p_hh",
        lambda energy: calls.append("h2") or np.full(energy.shape, 3.0),
    )

    atomic._init_sig_h_p()
    molecular._init_sig_h2_p()

    assert calls == ["h", "h2"]
    np.testing.assert_array_equal(atomic.Internal.SIG_H_P, [[2.0]])
    np.testing.assert_array_equal(molecular.Internal.SIG_H2_P, [[3.0]])
