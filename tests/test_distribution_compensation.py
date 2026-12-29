import numpy as np
import pytest

from KN1DPy.common import constants as CONST
from KN1DPy.create_shifted_maxwellian import (
    PchipCompensationError,
    _positivity_scale,
    compensate_distribution,
    compensate_distribution_pchip,
    create_shifted_maxwellian,
)
from KN1DPy.distribution_integration import (
    integrate_distribution_moments,
    pchip_nonnegative_second_moment_lower_bounds,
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


def test_shifted_maxwellian_pchip_method_matches_analytical_targets():
    vr, vx = _velocity_grid(nvr=32, limit=8.0)
    mu = 2
    mol = 2
    tnorm = 20.0
    temperatures = np.array([8.0, 8.0])
    vth = np.sqrt(2.0 * CONST.Q * tnorm / (mu * CONST.H_MASS))
    drifts = np.array([-0.25, 0.25]) * vth
    mass = mol * mu * CONST.H_MASS

    distributions = create_shifted_maxwellian(
        vr,
        vx,
        temperatures,
        drifts,
        mu,
        mol,
        tnorm,
        distribution_integration="pchip",
    )
    differentials = VSpace_Differentials(vr, vx)

    assert np.all(np.isfinite(distributions))
    assert np.all(distributions >= 0.0)
    for index, drift in enumerate(drifts):
        moments = integrate_distribution_moments(
            distributions[:, :, index],
            vr,
            vx,
            ("density", "axial_flux", "total_random_energy"),
            vdiff=differentials,
            method="pchip",
            reference_velocity=0.0,
        )
        actual_momentum = mass * vth * moments["axial_flux"]
        actual_kinetic_energy = (
            0.5 * mass * vth**2 * moments["total_random_energy"]
        )
        expected_kinetic_energy = (
            0.5 * mass * drift**2
            + 1.5 * CONST.Q * temperatures[index]
        )
        np.testing.assert_allclose(moments["density"], 1.0, rtol=2e-10)
        np.testing.assert_allclose(
            actual_momentum, mass * drift, rtol=2e-9, atol=1e-30
        )
        np.testing.assert_allclose(
            actual_kinetic_energy, expected_kinetic_energy, rtol=2e-9
        )


def test_shifted_maxwellian_center_method_remains_the_default():
    vr, vx = _velocity_grid()
    temperatures = np.array([3.0])
    tnorm = 2.0
    vth = np.sqrt(2.0 * CONST.Q * tnorm / CONST.H_MASS)
    drifts = np.array([0.2 * vth])

    default = create_shifted_maxwellian(
        vr, vx, temperatures, drifts, 1, 1, tnorm
    )
    explicit_center = create_shifted_maxwellian(
        vr,
        vx,
        temperatures,
        drifts,
        1,
        1,
        tnorm,
        distribution_integration="center",
    )

    np.testing.assert_array_equal(default, explicit_center)


def test_shifted_maxwellian_center_matches_historical_compensation():
    vr, vx = _velocity_grid(nvr=10, limit=6.0)
    differentials = VSpace_Differentials(vr, vx)
    tnorm = 4.0
    temperature = 1.25
    mu = 2
    mol = 2
    vth = np.sqrt(2.0 * CONST.Q * tnorm / (mu * CONST.H_MASS))
    drift = 0.15 * vth

    arg = -(
        (vr[:, np.newaxis] ** 2 + (vx - drift / vth) ** 2)
        * mol
        * tnorm
    ) / temperature
    arg = np.where(np.logical_and(arg > -80.0, arg < 0.0), arg, -80.0)
    historical = np.exp(arg)
    variable = np.matmul(historical, differentials.dvx)
    historical /= np.nansum(differentials.dvr_vol * variable)
    target_energy = drift**2 + (
        3.0 * CONST.Q * temperature / (mol * mu * CONST.H_MASS)
    )
    historical, _ = compensate_distribution(
        historical,
        differentials,
        vr,
        vx,
        vth,
        drift,
        target_energy,
    )
    historical /= integrate_distribution_moments(
        historical,
        vr,
        vx,
        ("density",),
        vdiff=differentials,
    )["density"]

    actual = create_shifted_maxwellian(
        vr,
        vx,
        np.array([temperature]),
        np.array([drift]),
        mu,
        mol,
        tnorm,
        distribution_integration="center",
    )[:, :, 0]

    np.testing.assert_array_equal(actual, historical)


@pytest.mark.parametrize("amplitude", (1.0e-12, 1.0, 1.0e12))
@pytest.mark.parametrize("use_center_seed", (None, True, False))
def test_pchip_compensation_attains_general_positive_distribution_targets(
    amplitude, use_center_seed
):
    vr, vx = _velocity_grid(nvr=8, limit=4.0)
    differentials = VSpace_Differentials(vr, vx)
    radial, axial = np.meshgrid(vr, vx, indexing="ij")
    distribution = amplitude * np.exp(
        -0.7 * radial**2 - 0.9 * axial**2
    ) * (1.0 + 0.12 * np.tanh(axial) + 0.08 * radial / (1.0 + radial))
    expected_shape = distribution * np.exp(
        0.08 * axial + 0.025 * (radial**2 + axial**2)
    )
    vth = 2.3
    mass = 3.4
    expected = integrate_distribution_moments(
        expected_shape,
        vr,
        vx,
        ("density", "axial_flux", "total_random_energy"),
        vdiff=differentials,
        method="pchip",
    )
    target_momentum = mass * vth * expected["axial_flux"]
    target_kinetic_energy = (
        0.5 * mass * vth**2 * expected["total_random_energy"]
    )
    seed_options = (
        {} if use_center_seed is None else {"use_center_seed": use_center_seed}
    )

    compensated, diagnostics = compensate_distribution_pchip(
        distribution,
        differentials,
        vr,
        vx,
        vth,
        mass,
        expected["density"],
        target_momentum,
        target_kinetic_energy,
        **seed_options,
    )
    result = integrate_distribution_moments(
        compensated,
        vr,
        vx,
        ("density", "axial_flux", "total_random_energy"),
        vdiff=differentials,
        method="pchip",
    )

    assert np.all(compensated >= 0.0)
    assert diagnostics.iterations <= 30
    assert diagnostics.pchip_reconstructions > 0
    assert diagnostics.used_center_seed is (use_center_seed is True)
    assert diagnostics.forward_jacobians == 0
    assert diagnostics.central_jacobians == diagnostics.iterations
    np.testing.assert_allclose(result["density"], expected["density"], rtol=2e-14)
    np.testing.assert_allclose(
        mass * vth * result["axial_flux"],
        target_momentum,
        rtol=2e-9,
    )
    np.testing.assert_allclose(
        0.5 * mass * vth**2 * result["total_random_energy"],
        target_kinetic_energy,
        rtol=2e-9,
    )


def _known_maxwellian_compensation_case():
    vr, vx = _velocity_grid(nvr=8, limit=4.0)
    differentials = VSpace_Differentials(vr, vx)
    radial, axial = np.meshgrid(vr, vx, indexing="ij")
    a, u = 0.7, 0.12
    alpha, beta = 0.03, 0.02
    base = np.exp(-a * (radial**2 + (axial-u)**2))
    a_new = a - beta
    u_new = (2.0*a*u + alpha) / (2.0*a_new)
    target_shape = np.exp(-a_new * (radial**2 + (axial-u_new)**2))
    target = integrate_distribution_moments(
        target_shape,
        vr,
        vx,
        ("density", "axial_flux", "total_random_energy"),
        vdiff=differentials,
        method="pchip",
    )
    mass, vth = 2.0, 1.0
    target_momentum = mass*vth*target["axial_flux"]
    target_energy = 0.5*mass*vth**2*target["total_random_energy"]
    return (
        vr, vx, differentials, base, (a, u), target,
        mass, vth, target_momentum, target_energy,
    )


def test_maxwellian_compensation_uses_forward_jacobian_and_matches_central_moments():
    (vr, vx, differentials, base, maxwellian_parameters, target,
     mass, vth, target_momentum, target_energy) = _known_maxwellian_compensation_case()
    forward, forward_diagnostics = compensate_distribution_pchip(
        base, differentials, vr, vx, vth, mass, target["density"],
        target_momentum, target_energy, maxwellian_parameters=maxwellian_parameters,
    )
    central, central_diagnostics = compensate_distribution_pchip(
        base, differentials, vr, vx, vth, mass, target["density"],
        target_momentum, target_energy,
    )
    assert forward_diagnostics.forward_jacobians == forward_diagnostics.iterations
    assert forward_diagnostics.central_jacobians == 0
    assert central_diagnostics.forward_jacobians == 0
    assert central_diagnostics.central_jacobians == central_diagnostics.iterations
    for distribution in (forward, central):
        moments = integrate_distribution_moments(
            distribution, vr, vx,
            ("density", "axial_flux", "total_random_energy"),
            vdiff=differentials, method="pchip",
        )
        np.testing.assert_allclose(moments["density"], target["density"], rtol=2e-14)
        np.testing.assert_allclose(mass*vth*moments["axial_flux"], target_momentum, rtol=2e-8)
        np.testing.assert_allclose(
            0.5*mass*vth**2*moments["total_random_energy"], target_energy, rtol=2e-8
        )

    scale = 7.25
    scaled, _ = compensate_distribution_pchip(
        base, differentials, vr, vx, vth, mass, scale*target["density"],
        scale*target_momentum, scale*target_energy,
        maxwellian_parameters=maxwellian_parameters,
    )
    np.testing.assert_allclose(scaled, scale*forward, rtol=3e-13, atol=1e-15)


@pytest.mark.parametrize("fallback_kind", ("ill_conditioned", "line_search"))
def test_maxwellian_jacobian_uses_central_fallback(monkeypatch, fallback_kind):
    (vr, vx, differentials, base, maxwellian_parameters, target,
     mass, vth, target_momentum, target_energy) = _known_maxwellian_compensation_case()
    if fallback_kind == "ill_conditioned":
        original_condition = np.linalg.cond
        calls = 0

        def condition(matrix):
            nonlocal calls
            calls += 1
            if calls == 1:
                return np.inf
            return original_condition(matrix)

        monkeypatch.setattr(np.linalg, "cond", condition)
    else:
        original_solve = np.linalg.solve
        calls = 0

        def solve(matrix, rhs):
            nonlocal calls
            calls += 1
            if calls == 1:
                return np.zeros_like(rhs)
            return original_solve(matrix, rhs)

        monkeypatch.setattr(np.linalg, "solve", solve)

    _, diagnostics = compensate_distribution_pchip(
        base, differentials, vr, vx, vth, mass, target["density"],
        target_momentum, target_energy, maxwellian_parameters=maxwellian_parameters,
    )
    assert diagnostics.forward_jacobians >= 1
    assert diagnostics.central_jacobians >= 1
    assert diagnostics.jacobian_fallbacks >= 1


def test_pchip_compensation_returns_already_correct_distribution_unchanged():
    vr, vx = _velocity_grid(nvr=8, limit=4.0)
    differentials = VSpace_Differentials(vr, vx)
    distribution = _maxwellian(vr, vx)
    moments = integrate_distribution_moments(
        distribution,
        vr,
        vx,
        ("density", "axial_flux", "total_random_energy"),
        vdiff=differentials,
        method="pchip",
    )
    mass = 2.0
    vth = 1.7
    compensated, diagnostics = compensate_distribution_pchip(
        distribution,
        differentials,
        vr,
        vx,
        vth,
        mass,
        moments["density"],
        mass * vth * moments["axial_flux"],
        0.5 * mass * vth**2 * moments["total_random_energy"],
    )

    np.testing.assert_array_equal(compensated, distribution)
    assert diagnostics.iterations == 0
    assert diagnostics.pchip_reconstructions == 1
    assert diagnostics.normalization_factor == 1.0
    assert not diagnostics.used_center_seed


def test_pchip_compensation_uses_amplitude_scaling_for_density_only_residual():
    vr, vx = _velocity_grid(nvr=8, limit=4.0)
    differentials = VSpace_Differentials(vr, vx)
    distribution = _maxwellian(vr, vx)
    moments = integrate_distribution_moments(
        distribution,
        vr,
        vx,
        ("density", "axial_flux", "total_random_energy"),
        vdiff=differentials,
        method="pchip",
    )
    mass = 2.0
    vth = 1.7
    target_density = 2.5 * moments["density"]
    compensated, diagnostics = compensate_distribution_pchip(
        distribution,
        differentials,
        vr,
        vx,
        vth,
        mass,
        target_density,
        2.5 * mass * vth * moments["axial_flux"],
        1.25 * mass * vth**2 * moments["total_random_energy"],
    )

    np.testing.assert_allclose(compensated, distribution * 2.5, rtol=0.0, atol=0.0)
    assert diagnostics.iterations == 0
    assert diagnostics.pchip_reconstructions == 1
    assert diagnostics.normalization_factor == 2.5
    assert not diagnostics.used_center_seed


def test_pchip_compensation_rejects_unattainable_bulk_energy():
    vr, vx = _velocity_grid(nvr=4)
    differentials = VSpace_Differentials(vr, vx)
    distribution = _maxwellian(vr, vx)
    with pytest.raises(ValueError, match="below the bulk-flow energy"):
        compensate_distribution_pchip(
            distribution,
            differentials,
            vr,
            vx,
            vth=1.0,
            mass=2.0,
            target_density=1.0,
            target_momentum=2.0,
            target_kinetic_energy=0.5,
        )


def test_pchip_compensation_rejects_energy_below_positive_grid_resolution_bound():
    vr, vx = _velocity_grid(nvr=10, limit=3.5)
    differentials = VSpace_Differentials(vr, vx)
    bounds = pchip_nonnegative_second_moment_lower_bounds(
        vr, vx, differentials, axial_mean=0.0
    )
    assert bounds is not None
    axial_bound, radial_bound = bounds
    target_second_moment = 0.9 * (axial_bound + radial_bound)

    with pytest.raises(
        PchipCompensationError,
        match="below the nonnegative PCHIP grid lower bound",
    ) as exc_info:
        compensate_distribution_pchip(
            _maxwellian(vr, vx),
            differentials,
            vr,
            vx,
            vth=1.0,
            mass=2.0,
            target_density=1.0,
            target_momentum=0.0,
            target_kinetic_energy=0.5 * 2.0 * target_second_moment,
        )
    assert exc_info.value.iterations == 0
    assert exc_info.value.pchip_reconstructions == 0


def test_positive_pchip_profiles_satisfy_second_moment_grid_bound():
    vr, vx = _velocity_grid(nvr=10, limit=3.5)
    differentials = VSpace_Differentials(vr, vx)
    rng = np.random.default_rng(20260624)
    profiles = (
        _maxwellian(vr, vx),
        np.exp(rng.normal(scale=0.8, size=(vr.size, vx.size))),
    )
    for distribution in profiles:
        moments = integrate_distribution_moments(
            distribution,
            vr,
            vx,
            ("density", "axial_flux", "radial_second", "axial_second"),
            vdiff=differentials,
            method="pchip",
        )
        mean = moments["axial_flux"] / moments["density"]
        second = (
            moments["radial_second"] + moments["axial_second"]
        ) / moments["density"]
        bounds = pchip_nonnegative_second_moment_lower_bounds(
            vr, vx, differentials, mean
        )
        assert bounds is not None
        assert second >= sum(bounds) - 1e-12


def test_pchip_compensation_zero_target_returns_zero_distribution():
    vr, vx = _velocity_grid(nvr=4)
    differentials = VSpace_Differentials(vr, vx)
    distribution = _maxwellian(vr, vx)
    compensated, diagnostics = compensate_distribution_pchip(
        distribution,
        differentials,
        vr,
        vx,
        vth=1.0,
        mass=2.0,
        target_density=0.0,
        target_momentum=0.0,
        target_kinetic_energy=0.0,
    )

    np.testing.assert_array_equal(compensated, np.zeros_like(distribution))
    assert diagnostics.iterations == 0
    assert diagnostics.pchip_reconstructions == 0


def test_pchip_compensation_preserves_exact_zero_support_for_attainable_targets():
    vr, vx = _velocity_grid(nvr=16, limit=5.0)
    differentials = VSpace_Differentials(vr, vx)
    radial, axial = np.meshgrid(vr, vx, indexing="ij")
    distribution = np.exp(
        -0.8 * (radial**2 + (axial + 1.5) ** 2)
    ) * (axial <= -0.75)
    target_distribution = distribution * (
        1.0 + 0.12 * np.tanh(axial) + 0.08 * radial / (1.0 + radial)
    )
    target = integrate_distribution_moments(
        target_distribution,
        vr,
        vx,
        ("density", "axial_flux", "radial_second", "axial_second"),
        vdiff=differentials,
        method="pchip",
    )
    mass = 2.0
    vth = 1.0

    compensated, diagnostics = compensate_distribution_pchip(
        distribution,
        differentials,
        vr,
        vx,
        vth,
        mass,
        target["density"],
        mass * vth * target["axial_flux"],
        0.5
        * mass
        * vth**2
        * (target["radial_second"] + target["axial_second"]),
    )
    actual = integrate_distribution_moments(
        compensated,
        vr,
        vx,
        ("density", "axial_flux", "radial_second", "axial_second"),
        vdiff=differentials,
        method="pchip",
    )

    assert diagnostics.iterations > 0
    assert diagnostics.pchip_reconstructions > 1
    assert np.all(compensated >= 0.0)
    np.testing.assert_array_equal(compensated[distribution == 0.0], 0.0)
    np.testing.assert_allclose(actual["density"], target["density"], rtol=2e-10)
    np.testing.assert_allclose(
        mass * vth * actual["axial_flux"],
        mass * vth * target["axial_flux"],
        rtol=2e-9,
    )
    np.testing.assert_allclose(
        actual["radial_second"] + actual["axial_second"],
        target["radial_second"] + target["axial_second"],
        rtol=2e-9,
    )


def test_pchip_compensation_reports_targets_outside_exact_zero_support():
    vr, vx = _velocity_grid(nvr=16, limit=5.0)
    differentials = VSpace_Differentials(vr, vx)
    radial, axial = np.meshgrid(vr, vx, indexing="ij")
    distribution = np.exp(
        -0.8 * (radial**2 + (axial + 1.5) ** 2)
    ) * (axial <= -0.75)
    target_distribution = 0.9 * np.exp(
        -(radial**2 + (axial - 0.8) ** 2)
    )
    target = integrate_distribution_moments(
        target_distribution,
        vr,
        vx,
        ("density", "axial_flux", "radial_second", "axial_second"),
        vdiff=differentials,
        method="pchip",
    )
    target_mean = target["axial_flux"] / target["density"]
    maximum_supported_velocity = float(
        vx[np.any(distribution != 0.0, axis=0)].max()
    )
    assert target_mean > maximum_supported_velocity

    with pytest.raises(PchipCompensationError):
        compensate_distribution_pchip(
            distribution,
            differentials,
            vr,
            vx,
            vth=1.0,
            mass=2.0,
            target_density=target["density"],
            target_momentum=2.0 * target["axial_flux"],
            target_kinetic_energy=(
                target["radial_second"] + target["axial_second"]
            ),
        )


@pytest.mark.parametrize("drift", (-0.25, 0.25))
def test_pchip_compensation_attains_shifted_maxwellian_targets(drift):
    vr, vx = _velocity_grid(nvr=40, limit=6.0)
    differentials = VSpace_Differentials(vr, vx)
    density = 1.2
    alpha = 4.0
    vth = 1.5
    mass = 4.0
    distribution = density * (alpha / np.pi) ** 1.5 * np.exp(
        -alpha * (vr[:, None] ** 2 + (vx[None, :] - drift) ** 2)
    )
    target_momentum = mass * density * vth * drift
    target_kinetic_energy = (
        0.5
        * mass
        * density
        * vth**2
        * (drift**2 + 3.0 / (2.0 * alpha))
    )

    compensated, diagnostics = compensate_distribution_pchip(
        distribution,
        differentials,
        vr,
        vx,
        vth,
        mass,
        density,
        target_momentum,
        target_kinetic_energy,
    )
    moments = integrate_distribution_moments(
        compensated,
        vr,
        vx,
        ("density", "axial_flux", "radial_second", "axial_second"),
        vdiff=differentials,
        method="pchip",
    )
    actual_momentum = mass * vth * moments["axial_flux"]
    actual_kinetic_energy = (
        0.5
        * mass
        * vth**2
        * (moments["radial_second"] + moments["axial_second"])
    )

    assert np.all(np.isfinite(compensated))
    assert np.all(compensated >= 0.0)
    assert diagnostics.iterations <= 30
    assert diagnostics.pchip_reconstructions > 0
    np.testing.assert_allclose(moments["density"], density, rtol=2e-9)
    np.testing.assert_allclose(
        actual_momentum, target_momentum, rtol=2e-8, atol=1e-12
    )
    np.testing.assert_allclose(
        actual_kinetic_energy, target_kinetic_energy, rtol=2e-8
    )


def test_pchip_signed_self_targets_are_not_rejected_by_positive_measure_bound():
    vr, vx = _velocity_grid(nvr=12, limit=6.0)
    differentials = VSpace_Differentials(vr, vx)
    radial, axial = np.meshgrid(vr, vx, indexing="ij")
    distribution = 2.0 * np.exp(
        -10.0 * (radial**2 + (axial - 1.0) ** 2)
    ) - np.exp(-10.0 * (radial**2 + axial**2))
    mass = 2.0
    vth = 1.0
    moments = integrate_distribution_moments(
        distribution,
        vr,
        vx,
        ("density", "axial_flux", "radial_second", "axial_second"),
        vdiff=differentials,
        method="pchip",
    )
    target_momentum = mass * vth * moments["axial_flux"]
    target_kinetic_energy = (
        0.5
        * mass
        * vth**2
        * (moments["radial_second"] + moments["axial_second"])
    )
    positive_measure_energy_bound = (
        0.5 * target_momentum**2 / (mass * moments["density"])
    )
    assert np.any(distribution < 0.0)
    assert target_kinetic_energy < positive_measure_energy_bound

    compensated, diagnostics = compensate_distribution_pchip(
        distribution,
        differentials,
        vr,
        vx,
        vth,
        mass,
        moments["density"],
        target_momentum,
        target_kinetic_energy,
    )

    np.testing.assert_array_equal(compensated, distribution)
    assert diagnostics.iterations == 0
    assert diagnostics.pchip_reconstructions == 1
