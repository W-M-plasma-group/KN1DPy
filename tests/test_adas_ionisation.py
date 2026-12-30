import importlib

import numpy as np
import pytest


def test_adf11_interpolator_broadcasts_paired_inputs_and_preserves_shape(monkeypatch):
    module = importlib.import_module("KN1DPy.rates.adas.adas_ionisation")
    ne = np.array([1.0, 10.0, 100.0, 1000.0])
    Te = np.array([1.0, 10.0, 100.0, 1000.0])
    rate = ne[:, None] * Te[None, :] ** 2
    monkeypatch.setattr(
        module,
        "read_adf11",
        lambda filename: {"Te": Te, "ne": ne, "data": [rate]},
    )

    interpolate = module.make_adf11_interpolator("unused")
    result = interpolate(
        np.array([[10.0], [100.0]]),
        np.array([[1.0, 10.0, 100.0]]),
    )

    assert result.shape == (2, 3)
    np.testing.assert_allclose(
        result,
        np.array([[100.0, 1000.0, 10000.0], [10000.0, 100000.0, 1000000.0]]),
        rtol=1e-12,
    )
    assert interpolate(10.0, 1.0) == pytest.approx(100.0)


def test_adf11_interpolator_rejects_nonpositive_and_unbroadcastable_inputs(monkeypatch):
    module = importlib.import_module("KN1DPy.rates.adas.adas_ionisation")
    ne = np.array([1.0, 10.0, 100.0, 1000.0])
    Te = np.array([1.0, 10.0, 100.0, 1000.0])
    monkeypatch.setattr(
        module,
        "read_adf11",
        lambda filename: {"Te": Te, "ne": ne, "data": [np.ones((4, 4))]},
    )
    interpolate = module.make_adf11_interpolator("unused")

    with pytest.raises(ValueError, match="strictly positive"):
        interpolate(0.0, 1.0)
    with pytest.raises(ValueError, match="broadcast-compatible"):
        interpolate(np.ones(2), np.ones(3))
