from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("chex")
pytest.importorskip("jax")
pytest.importorskip("torax")
import KN1DPy.interfaces.kn1d_source as kn1d_source


def test_source_config_defaults_to_janev_and_accepts_hydhel():
    assert kn1d_source.KN1DGasPuffSourceConfig().cx_rate == "janev"
    assert kn1d_source.KN1DGasPuffSourceConfig().elastic_rate == "janev"
    assert (
        kn1d_source.KN1DGasPuffSourceConfig(cx_rate="hydhel").cx_rate
        == "hydhel"
    )
    assert (
        kn1d_source.KN1DGasPuffSourceConfig(cx_rate="degas2").cx_rate
        == "degas2"
    )
    assert (
        kn1d_source.KN1DGasPuffSourceConfig(elastic_rate="degas2").elastic_rate
        == "degas2"
    )


def test_source_runtime_config_and_callback_propagate_hydhel(monkeypatch):
    source_config = kn1d_source.KN1DGasPuffSourceConfig(cx_rate="hydhel")
    runtime_params = source_config.build_runtime_params(t=0.0)
    assert runtime_params.cx_rate_hydhel is True
    captured = {}

    def fake_kn1d_lite(**kwargs):
        captured.update(kwargs)
        return SimpleNamespace(
            xH=np.array([0.0, 1.0]),
            Sion=np.array([2.0, 4.0]),
        )

    monkeypatch.setattr(kn1d_source, "kn1d_lite", fake_kn1d_lite)
    result = kn1d_source.calc_kn1d_lite(
        x=np.array([0.0, 1.0]),
        mu=2,
        Ti=np.array([10.0, 20.0]),
        Te=np.array([10.0, 20.0]),
        n=np.array([1.0e18, 1.0e18]),
        vxi=np.zeros(2),
        incident_n0=1.0e15,
        energy_eV=3.0,
        mesh_size=4,
        grid_fctr=0.2,
        h2_h_el=True,
        h_h_el=True,
        h_p_el=True,
        h_p_cx=True,
        simple=True,
        use_hydhel_cx=runtime_params.cx_rate_hydhel,
    )

    assert captured["config"]["kinetic_h"]["cx_rate"] == "hydhel"
    np.testing.assert_array_equal(result, np.array([2.0, 4.0]))


def test_source_runtime_config_and_callback_propagate_degas2(monkeypatch):
    source_config = kn1d_source.KN1DGasPuffSourceConfig(
        cx_rate="degas2",
        elastic_rate="degas2",
    )
    runtime_params = source_config.build_runtime_params(t=0.0)
    assert runtime_params.cx_rate_hydhel is False
    assert runtime_params.cx_rate_degas2 is True
    assert runtime_params.elastic_rate_degas2 is True
    captured = {}

    def fake_kn1d_lite(**kwargs):
        captured.update(kwargs)
        return SimpleNamespace(
            xH=np.array([0.0, 1.0]),
            Sion=np.array([2.0, 4.0]),
        )

    monkeypatch.setattr(kn1d_source, "kn1d_lite", fake_kn1d_lite)
    kn1d_source.calc_kn1d_lite(
        x=np.array([0.0, 1.0]),
        mu=2,
        Ti=np.array([10.0, 20.0]),
        Te=np.array([10.0, 20.0]),
        n=np.array([1.0e18, 1.0e18]),
        vxi=np.zeros(2),
        incident_n0=1.0e15,
        energy_eV=3.0,
        mesh_size=4,
        grid_fctr=0.2,
        h2_h_el=True,
        h_h_el=True,
        h_p_el=True,
        h_p_cx=True,
        simple=True,
        use_degas2_cx=runtime_params.cx_rate_degas2,
        use_degas2_elastic=runtime_params.elastic_rate_degas2,
    )

    assert captured["config"]["kinetic_h"]["cx_rate"] == "degas2"
    assert captured["config"]["kinetic_h"]["elastic_rate"] == "degas2"
