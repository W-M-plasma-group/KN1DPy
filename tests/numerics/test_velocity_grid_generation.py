import numpy as np

from KN1DPy.kinetic_mesh import KineticMesh


def _build_velocity_grid(nv, temperatures, energy_bins=None):
    mesh = KineticMesh.__new__(KineticMesh)
    vx, vr, tnorm = mesh.create_vr_vx_mesh(nv, np.asarray(temperatures), E0=energy_bins)
    return vx, vr, tnorm


def _assert_generated_grid(vx, vr):
    assert np.all(np.isfinite(vr))
    assert np.all(np.isfinite(vx))
    assert np.all(vr > 0.0)
    assert np.all(np.diff(vr) > 0.0)
    assert np.all(np.diff(vx) > 0.0)
    np.testing.assert_allclose(vx[: vr.size], -vr[::-1], rtol=0.0, atol=8 * np.finfo(float).eps)
    np.testing.assert_allclose(vx[vr.size :], vr, rtol=0.0, atol=8 * np.finfo(float).eps)


def test_uniform_velocity_grid_and_temperature_normalization():
    vx, vr, tnorm = _build_velocity_grid(4, [2.0, 2.2])

    expected_vr = np.array([7 / 8, 7 / 4, 21 / 8, 7 / 2])
    expected_vx = np.concatenate((-expected_vr[::-1], expected_vr))
    np.testing.assert_allclose(vr, expected_vr, rtol=0.0, atol=8 * np.finfo(float).eps)
    np.testing.assert_allclose(vx, expected_vx, rtol=0.0, atol=8 * np.finfo(float).eps)
    np.testing.assert_allclose(tnorm, 2.1, rtol=0.0, atol=8 * np.finfo(float).eps)
    _assert_generated_grid(vx, vr)


def test_nonuniform_velocity_grid_and_temperature_normalization():
    vx, vr, tnorm = _build_velocity_grid(2, [1.0, 4.0])

    expected_vr = np.array([35 / 24, 7 / 2])
    expected_vx = np.concatenate((-expected_vr[::-1], expected_vr))
    np.testing.assert_allclose(vr, expected_vr, rtol=0.0, atol=8 * np.finfo(float).eps)
    np.testing.assert_allclose(vx, expected_vx, rtol=0.0, atol=8 * np.finfo(float).eps)
    np.testing.assert_allclose(tnorm, 2.5, rtol=0.0, atol=8 * np.finfo(float).eps)
    _assert_generated_grid(vx, vr)


def test_energy_bins_are_inserted_at_their_normalized_speeds():
    energy_bins = np.array([1.0, 4.0])
    vx, vr, tnorm = _build_velocity_grid(2, [1.0, 4.0], energy_bins)

    expected_vr = np.array([np.sqrt(2 / 5), np.sqrt(8 / 5), 35 / 24, 7 / 2])
    expected_vx = np.concatenate((-expected_vr[::-1], expected_vr))
    np.testing.assert_allclose(vr, expected_vr, rtol=0.0, atol=8 * np.finfo(float).eps)
    np.testing.assert_allclose(vx, expected_vx, rtol=0.0, atol=8 * np.finfo(float).eps)
    np.testing.assert_allclose(tnorm, 2.5, rtol=0.0, atol=8 * np.finfo(float).eps)
    np.testing.assert_allclose(tnorm * vr[: energy_bins.size] ** 2, energy_bins, rtol=0.0, atol=16 * np.finfo(float).eps)
    _assert_generated_grid(vx, vr)


def test_energy_bins_do_not_change_ion_temperature_normalization():
    _, _, tnorm = _build_velocity_grid(2, [1.0, 4.0], np.array([1.5, 2.5]))

    np.testing.assert_allclose(tnorm, 2.5, rtol=0.0, atol=8 * np.finfo(float).eps)
