import numpy as np
import pytest

from KN1DPy.common import constants as CONST
from KN1DPy.kinetic_mesh import KineticMesh
from scripts.num015_normalization_experiment import profile_only_method


def _build_velocity_grid(nv, temperatures, energy_bins=None, tmax=0.0):
    mesh = KineticMesh.__new__(KineticMesh)
    vx, vr, tnorm = mesh.create_vr_vx_mesh(
        nv, np.asarray(temperatures), E0=energy_bins, Tmax=tmax
    )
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


def test_positive_energy_bins_contribute_to_filtered_temperature_normalization():
    ion_temperatures = np.array([1.0, 4.0])
    energy_bins = np.array([1.5, 2.5])
    temperature_limit = 3.0
    samples = np.concatenate((ion_temperatures, energy_bins[energy_bins > 0.0]))
    expected = np.mean(samples[samples < temperature_limit])

    _, _, tnorm = _build_velocity_grid(
        2, ion_temperatures, energy_bins, tmax=temperature_limit
    )

    np.testing.assert_allclose(
        tnorm, expected, rtol=0.0, atol=8 * np.finfo(float).eps
    )


@pytest.mark.parametrize(
    "energy_bins",
    (
        np.array([1.5]),
        np.array([1.5, 2.5]),
        np.array([20.0, 100.0, 500.0]),
    ),
)
def test_experimental_profile_normalization_is_invariant_to_energy_bins(
    energy_bins,
):
    _, _, tnorm = profile_only_method(None, 2, np.array([1.0, 4.0]), E0=energy_bins)

    np.testing.assert_allclose(tnorm, 2.5, rtol=0.0, atol=8 * np.finfo(float).eps)


def test_experimental_profile_temperature_cutoff():
    vx, vr, tnorm = profile_only_method(
        None,
        2,
        np.array([1.0, 4.0, 10.0]),
        np.array([2.0, 3.0]),
        Tmax=5.0,
    )

    expected_vr = np.array([np.sqrt(2.0 / 2.5), np.sqrt(3.0 / 2.5), 35 / 24, 3.5])
    expected_vx = np.concatenate((-expected_vr[::-1], expected_vr))
    np.testing.assert_allclose(tnorm, 2.5, rtol=0.0, atol=8 * np.finfo(float).eps)
    np.testing.assert_allclose(vr, expected_vr, rtol=0.0, atol=8 * np.finfo(float).eps)
    np.testing.assert_allclose(vx, expected_vx, rtol=0.0, atol=8 * np.finfo(float).eps)


def test_legacy_temperature_normalization_includes_energy_bins_after_cutoff():
    _, _, tnorm = _build_velocity_grid(
        2, [1.0, 4.0, 10.0], np.array([2.0, 2.4, 8.0]), tmax=5.0
    )
    np.testing.assert_allclose(tnorm, 2.35, rtol=0.0, atol=8 * np.finfo(float).eps)


@pytest.mark.parametrize("mu", [1, 2])
def test_inserted_energy_bins_have_correct_hydrogen_and_deuterium_energy(mu):
    energy_bins = np.array([1.0, 4.0])
    _, vr, tnorm = _build_velocity_grid(2, [1.0, 4.0], energy_bins)
    vth = np.sqrt(2.0 * CONST.Q * tnorm / (mu * CONST.H_MASS))
    physical_energy = (
        0.5 * mu * CONST.H_MASS * (vr[: energy_bins.size] * vth) ** 2 / CONST.Q
    )

    np.testing.assert_allclose(
        physical_energy,
        energy_bins,
        rtol=0.0,
        atol=32 * np.finfo(float).eps * np.max(energy_bins),
    )


def test_deuterium_velocity_normalization_scales_by_sqrt_mass():
    _, vr_h, tnorm_h = _build_velocity_grid(2, [1.0, 4.0], np.array([1.0, 4.0]))
    _, vr_d, tnorm_d = _build_velocity_grid(2, [1.0, 4.0], np.array([1.0, 4.0]))
    vth_h = np.sqrt(2.0 * CONST.Q * tnorm_h / CONST.H_MASS)
    vth_d = np.sqrt(2.0 * CONST.Q * tnorm_d / (2.0 * CONST.H_MASS))

    np.testing.assert_allclose(vr_d, vr_h, rtol=0.0, atol=0.0)
    np.testing.assert_allclose(tnorm_d, tnorm_h, rtol=0.0, atol=0.0)
    np.testing.assert_allclose(vth_h / vth_d, np.sqrt(2.0), rtol=2e-15)
    np.testing.assert_allclose(vr_d * vth_d, vr_h * vth_h / np.sqrt(2.0), rtol=2e-15)
