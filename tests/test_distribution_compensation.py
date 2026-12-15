import numpy as np
import pytest

from KN1DPy.common import constants as CONST
from KN1DPy.create_shifted_maxwellian import (
    _positivity_scale,
    compensate_distribution,
    create_shifted_maxwellian,
)
from KN1DPy.make_dvr_dvx import VSpace_Differentials


def _velocity_grid(nvr=12, limit=6.0):
    spacing = limit / nvr
    vr = (np.arange(nvr, dtype=float) + 0.5) * spacing
    vx = (np.arange(2 * nvr, dtype=float) - nvr + 0.5) * spacing
    return vr, vx


def _maxwellian(vr, vx):
    return np.exp(-(vr[:, np.newaxis] ** 2 + vx[np.newaxis, :] ** 2)) / np.pi**1.5


def _moments(distribution, differentials, vx, mass=2.0, vth=1.0):
    volume = differentials.dvr_vol[:, np.newaxis] * differentials.dvx[np.newaxis, :]
    density = np.sum(distribution * volume)
    flux = vth * np.sum(distribution * volume * vx[np.newaxis, :])
    mean_velocity = flux / density
    second_moment = np.sum(distribution * volume * differentials.vmag_squared)
    energy = 0.5 * mass * vth**2 * second_moment
    central_second = np.sum(
        distribution
        * volume
        * (
            differentials.vmag_squared
            - 2.0 * mean_velocity * vx[np.newaxis, :] / vth
            + (mean_velocity / vth) ** 2
        )
    )
    return {
        "density": density,
        "flux": flux,
        "momentum": mass * flux,
        "mean_velocity": mean_velocity,
        "pressure": mass * vth**2 * central_second / 3.0,
        "energy": energy,
    }


def _compensation_moments(distribution, differentials, vx, vth, density):
    vx_moment = (
        vth
        * np.sum(
            differentials.dvr_vol
            * np.matmul(distribution, vx * differentials.dvx)
        )
        / density
    )
    energy_moment = (
        vth**2
        * np.sum(
            differentials.dvr_vol
            * np.matmul(differentials.vmag_squared * distribution, differentials.dvx)
        )
        / density
    )
    return density, vx_moment, energy_moment


def test_roundoff_sized_residual_near_zero_flow_preserves_all_moments():
    vr, vx = _velocity_grid()
    differentials = VSpace_Differentials(vr, vx)
    distribution = _maxwellian(vr, vx)
    before = _moments(distribution, differentials, vx)
    density, _, energy = _compensation_moments(
        distribution, differentials, vx, 1.0, before["density"]
    )

    with np.errstate(divide="raise", invalid="raise"):
        compensated, scale = compensate_distribution(
            distribution,
            differentials,
            vr,
            vx,
            1.0,
            target_vx=1.0e-15,
            target_energy=energy,
            nb=density,
            assume_pos=False,
        )

    assert scale == 1.0
    np.testing.assert_array_equal(compensated, distribution)
    after = _moments(compensated, differentials, vx)
    for name in ("density", "flux", "momentum", "pressure", "energy"):
        assert after[name] == before[name]
    assert abs(after["mean_velocity"]) < 1.0e-14


def test_genuine_moment_residual_still_uses_compensation():
    vr, vx = _velocity_grid()
    differentials = VSpace_Differentials(vr, vx)
    distribution = _maxwellian(vr, vx)
    before = _moments(distribution, differentials, vx)
    density, vx_moment, energy_moment = _compensation_moments(
        distribution, differentials, vx, 1.0, before["density"]
    )
    target_vx = vx_moment + 0.1
    target_energy = energy_moment - 0.1

    compensated, scale = compensate_distribution(
        distribution,
        differentials,
        vr,
        vx,
        1.0,
        target_vx,
        target_energy,
        nb=density,
    )

    assert scale == 1.0
    assert np.all(np.isfinite(compensated))
    assert not np.array_equal(compensated, distribution)
    after = _moments(compensated, differentials, vx)
    assert abs(after["density"] / before["density"] - 1.0) < 1.0e-7
    expected_flux = density * target_vx
    expected_energy = 0.5 * 2.0 * density * target_energy
    expected_pressure = (
        2.0 * density * (target_energy - target_vx**2) / 3.0
    )
    np.testing.assert_allclose(after["flux"], expected_flux, rtol=1.0e-7)
    np.testing.assert_allclose(after["momentum"], 2.0 * expected_flux, rtol=1.0e-7)
    np.testing.assert_allclose(after["energy"], expected_energy, rtol=1.0e-7)
    np.testing.assert_allclose(after["pressure"], expected_pressure, rtol=1.0e-7)


def test_positivity_limiter_scales_only_when_needed_and_rejects_nonfinite_ratios():
    with np.errstate(divide="raise", invalid="raise"):
        assert _positivity_scale(np.array([1.0, 2.0]), np.zeros(2)) == 1.0
        assert _positivity_scale(np.array([1.0, 2.0]), np.array([1.0, 2.0])) == 1.0
        assert _positivity_scale(np.array([1.0, 1.0]), np.array([-2.0, 1.0])) == 0.5
        assert _positivity_scale(np.zeros(2), np.ones(2)) == 1.0

    with pytest.raises(FloatingPointError, match="Nonfinite positivity-limiter ratio"):
        _positivity_scale(np.ones(2), np.array([np.inf, 0.0]))


def test_positivity_limited_correction_remains_finite_and_nonnegative():
    vr, vx = _velocity_grid(nvr=4)
    differentials = VSpace_Differentials(vr, vx)
    distribution = _maxwellian(vr, vx)
    before = _moments(distribution, differentials, vx)
    density, vx_moment, energy_moment = _compensation_moments(
        distribution, differentials, vx, 1.0, before["density"]
    )

    compensated, scale = compensate_distribution(
        distribution,
        differentials,
        vr,
        vx,
        1.0,
        vx_moment + 1.0,
        energy_moment + 1.0,
        nb=density,
        assume_pos=False,
    )

    assert 0.0 < scale < 1.0
    assert np.all(np.isfinite(compensated))
    assert np.all(compensated >= 0.0)
    after = _moments(compensated, differentials, vx)
    assert abs(after["flux"]) < abs(density * (vx_moment + 1.0))
    assert abs(after["energy"] - before["energy"]) < abs(
        0.5 * 2.0 * density * (energy_moment + 1.0) - before["energy"]
    )


def test_shifted_maxwellian_caller_handles_zero_and_near_zero_drift():
    vr, vx = _velocity_grid()
    tnorm = 2.0
    thermal_speed = np.sqrt(2.0 * CONST.Q * tnorm / CONST.H_MASS)
    temperatures = np.array([3.0, 3.0])
    drifts = np.array([0.0, 1.0e-14 * thermal_speed])

    distributions = create_shifted_maxwellian(
        vr, vx, temperatures, drifts, 1, 1, tnorm
    )

    differentials = VSpace_Differentials(vr, vx)
    density = np.sum(
        distributions
        * differentials.dvr_vol[:, np.newaxis, np.newaxis]
        * differentials.dvx[np.newaxis, :, np.newaxis],
        axis=(0, 1),
    )
    assert np.all(np.isfinite(distributions))
    assert np.all(distributions >= 0.0)
    np.testing.assert_allclose(density, np.ones(2), rtol=1.0e-14)
