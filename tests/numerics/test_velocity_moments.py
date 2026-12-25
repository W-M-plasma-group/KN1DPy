from math import erf, exp, pi, sqrt
from types import SimpleNamespace

import numpy as np

from KN1DPy.common import constants as CONST
from KN1DPy.distribution_integration import integrate_distribution_moments
from KN1DPy.kinetic_h2 import KineticH2
from KN1DPy.make_dvr_dvx import VSpace_Differentials


def _physical_grid(nvr, radial_limit, axial_left, axial_right, vth):
    vr_physical = (np.arange(nvr, dtype=float) + 0.5) * radial_limit / nvr
    nvx = 2 * nvr
    dvx_physical = (axial_right - axial_left) / nvx
    vx_physical = axial_left + (np.arange(nvx, dtype=float) + 0.5) * dvx_physical
    return vr_physical / vth, vx_physical / vth


def _maxwellian_in_normalized_coordinates(vr, vx, density, temperature_eV, drift, mass_kg, vth):
    thermal_speed = sqrt(2 * CONST.Q * temperature_eV / mass_kg)
    physical_distribution = density / (pi**1.5 * thermal_speed**3) * np.exp(
        -((vth * vx[np.newaxis, :] - drift) ** 2 + (vth * vr[:, np.newaxis]) ** 2)
        / thermal_speed**2
    )
    return vth**3 * physical_distribution


def _finite_domain_reference(density, temperature_eV, drift, mass_kg, radial_limit, axial_left, axial_right):
    thermal_speed = sqrt(2 * CONST.Q * temperature_eV / mass_kg)
    left = axial_left - drift
    right = axial_right - drift
    erf_difference = erf(right / thermal_speed) - erf(left / thermal_speed)
    exp_left = exp(-(left / thermal_speed) ** 2)
    exp_right = exp(-(right / thermal_speed) ** 2)

    axial_zero = 0.5 * thermal_speed * sqrt(pi) * erf_difference
    axial_centered_one = 0.5 * thermal_speed**2 * (exp_left - exp_right)
    axial_one = drift * axial_zero + axial_centered_one
    axial_centered_two = (
        thermal_speed**3 * sqrt(pi) * erf_difference / 4.0
        - 0.5
        * thermal_speed**2
        * (right * exp_right - left * exp_left)
    )
    axial_two = (
        drift**2 * axial_zero
        + 2.0 * drift * axial_centered_one
        + axial_centered_two
    )

    radial_exponent = (radial_limit / thermal_speed) ** 2
    radial_zero = pi * thermal_speed**2 * (1.0 - exp(-radial_exponent))
    radial_two = pi * thermal_speed**4 * (
        1.0 - (1.0 + radial_exponent) * exp(-radial_exponent)
    )
    normalization = density / (pi**1.5 * thermal_speed**3)
    finite_density = normalization * radial_zero * axial_zero
    finite_flux = normalization * radial_zero * axial_one
    mean_velocity = finite_flux / finite_density
    central_second_integral = normalization * (
        radial_two * axial_zero
        + radial_zero * (axial_two - axial_one**2 / axial_zero)
    )
    pressure_eV = mass_kg * central_second_integral / (3.0 * CONST.Q)
    finite_temperature = pressure_eV / finite_density
    return {
        "density": finite_density,
        "flux": finite_flux,
        "mean_velocity": mean_velocity,
        "temperature": finite_temperature,
        "pressure_eV": pressure_eV,
    }


def _production_moments(vr, vx, distribution, mu, tnorm, method="center"):
    differentials = VSpace_Differentials(vr, vx)
    solver = KineticH2.__new__(KineticH2)
    solver.mesh = SimpleNamespace(
        vr=vr,
        vx=vx,
        ne=np.zeros(1),
        Ti=np.ones(1),
    )
    solver.nvr = vr.size
    solver.nvx = vx.size
    solver.nx = 1
    solver.vdiff = differentials
    solver.dvr_vol = differentials.dvr_vol
    solver.dvx = differentials.dvx
    solver.vth = sqrt(2.0 * CONST.Q * tnorm / (mu * CONST.H_MASS))
    solver.mu = mu
    solver.distribution_integration = method
    solver.Internal = SimpleNamespace(sigv=np.zeros((1, 11)))
    solver.NuLoss = np.ones(1)

    result = solver._compute_iteration_results(distribution[:, :, np.newaxis])
    return {
        "density": result[0][0],
        "flux": result[1][0],
        "mean_velocity": result[2][0],
        "pressure_eV": result[4][0],
        "temperature": result[5][0],
    }


def test_production_iteration_moments_accept_pchip_velocity_grid_context():
    vr, vx = _physical_grid(16, 6.0, -12.0, 12.0, 1.0)
    distribution = np.exp(-vr[:, None] ** 2 - vx[None, :] ** 2)
    mu = 2.0
    tnorm = 1.0
    actual = _production_moments(
        vr, vx, distribution, mu, tnorm, method="pchip"
    )
    vdiff = VSpace_Differentials(vr, vx)
    expected = integrate_distribution_moments(
        distribution,
        vr,
        vx,
        ("density", "axial_flux"),
        vdiff=vdiff,
        method="pchip",
    )
    vth = sqrt(2.0 * CONST.Q * tnorm / (mu * CONST.H_MASS))

    np.testing.assert_allclose(actual["density"], expected["density"])
    np.testing.assert_allclose(
        actual["flux"], vth * expected["axial_flux"]
    )


def _assert_moments_close(actual, expected, rtol=1.5e-3, speed_scale=1.0, density_scale=1.0):
    for name in ("density", "flux", "mean_velocity", "pressure_eV", "temperature"):
        if name == "flux":
            scale = density_scale * speed_scale
        elif name in ("density", "pressure_eV"):
            scale = density_scale
        else:
            scale = speed_scale
        np.testing.assert_allclose(
            actual[name],
            expected[name],
            rtol=rtol,
            atol=32 * np.finfo(float).eps * max(1.0, abs(scale)),
            err_msg=f"Mismatch in {name}",
        )


def _run_case(nvr, mu, tnorm, density, temperature_eV, drift, radial_limit, axial_left, axial_right):
    vth = sqrt(2.0 * CONST.Q * tnorm / (mu * CONST.H_MASS))
    vr, vx = _physical_grid(nvr, radial_limit, axial_left, axial_right, vth)
    mass_kg = 2.0 * mu * CONST.H_MASS
    distribution = _maxwellian_in_normalized_coordinates(
        vr, vx, density, temperature_eV, drift, mass_kg, vth
    )
    actual = _production_moments(vr, vx, distribution, mu, tnorm)
    expected = _finite_domain_reference(
        density, temperature_eV, drift, mass_kg, radial_limit, axial_left, axial_right
    )
    return actual, expected, vth


def test_stationary_maxwellian_recovers_density_flux_temperature_and_pressure():
    mu = 1
    density = 2.0e18
    temperature_eV = 4.0
    mass_kg = 2.0 * mu * CONST.H_MASS
    thermal_speed = sqrt(2.0 * CONST.Q * temperature_eV / mass_kg)
    radial_limit = 5.0 * thermal_speed
    axial_left = -6.0 * thermal_speed
    axial_right = 6.0 * thermal_speed

    actual, expected, _ = _run_case(
        64, mu, 3.0, density, temperature_eV, 0.0,
        radial_limit, axial_left, axial_right,
    )

    _assert_moments_close(actual, expected, speed_scale=thermal_speed, density_scale=density)
    np.testing.assert_allclose(actual["flux"], 0.0, rtol=0.0, atol=1e-12 * density * thermal_speed)
    np.testing.assert_allclose(actual["mean_velocity"], 0.0, rtol=0.0, atol=1e-12 * thermal_speed)


def test_drifting_maxwellian_separates_thermal_and_directed_motion():
    mu = 2
    density = 1.5e18
    temperature_eV = 3.0
    mass_kg = 2.0 * mu * CONST.H_MASS
    thermal_speed = sqrt(2.0 * CONST.Q * temperature_eV / mass_kg)
    drift = 0.4 * thermal_speed
    radial_limit = 5.0 * thermal_speed
    axial_left = -6.0 * thermal_speed
    axial_right = 6.0 * thermal_speed

    actual, expected, _ = _run_case(
        64, mu, 2.0, density, temperature_eV, drift,
        radial_limit, axial_left, axial_right,
    )

    _assert_moments_close(actual, expected, speed_scale=thermal_speed, density_scale=density)
    assert actual["mean_velocity"] > 0.0
    assert actual["flux"] > 0.0
    assert actual["temperature"] < temperature_eV
    assert abs(actual["temperature"] - temperature_eV) < abs(
        actual["temperature"] - (temperature_eV + drift**2 * mass_kg / (3.0 * CONST.Q))
    )


def test_hydrogen_deuterium_moments_are_invariant_to_velocity_normalization():
    mu_h = 1
    temperature_eV = 2.5
    mass_h2 = 2.0 * mu_h * CONST.H_MASS
    thermal_speed_h = sqrt(2.0 * CONST.Q * temperature_eV / mass_h2)
    density = 2.4e18
    drift = 0.25 * thermal_speed_h
    radial_limit = 5.0 * thermal_speed_h
    axial_left = -6.0 * thermal_speed_h
    axial_right = 6.0 * thermal_speed_h

    for mu in (1, 2):
        normalization_results = []
        mass_kg = 2.0 * mu * CONST.H_MASS
        thermal_speed = sqrt(2.0 * CONST.Q * temperature_eV / mass_kg)
        expected = _finite_domain_reference(
            density, temperature_eV, drift, mass_kg,
            radial_limit, axial_left, axial_right,
        )
        for tnorm in (1.0, 5.0):
            actual, _, _ = _run_case(
                64, mu, tnorm, density, temperature_eV, drift,
                radial_limit, axial_left, axial_right,
            )
            _assert_moments_close(
                actual, expected, speed_scale=thermal_speed, density_scale=density
            )
            normalization_results.append(actual)

        for name in ("density", "flux", "mean_velocity", "pressure_eV", "temperature"):
            np.testing.assert_allclose(
                normalization_results[0][name],
                normalization_results[1][name],
                rtol=1e-10,
                atol=32 * np.finfo(float).eps * max(1.0, abs(expected[name])),
            )

    deuterium_speed = sqrt(2.0 * CONST.Q * temperature_eV / (2.0 * 2.0 * CONST.H_MASS))
    np.testing.assert_allclose(deuterium_speed / thermal_speed_h, 1.0 / sqrt(2.0), rtol=1e-15)


def test_velocity_refinement_reduces_finite_domain_moment_errors():
    mu = 1
    density = 1.0e18
    temperature_eV = 2.0
    mass_kg = 2.0 * mu * CONST.H_MASS
    thermal_speed = sqrt(2.0 * CONST.Q * temperature_eV / mass_kg)
    drift = 0.3 * thermal_speed
    radial_limit = 5.0 * thermal_speed
    axial_left = -6.0 * thermal_speed
    axial_right = 6.0 * thermal_speed
    errors = []

    for nvr in (8, 16, 32, 64):
        actual, expected, _ = _run_case(
            nvr, mu, temperature_eV, density, temperature_eV, drift,
            radial_limit, axial_left, axial_right,
        )
        errors.append(
            {
                name: abs(actual[name] - expected[name]) / abs(expected[name])
                for name in ("density", "flux", "temperature")
            }
        )

    for name in ("density", "flux", "temperature"):
        assert all(errors[index + 1][name] < errors[index][name] for index in range(len(errors) - 1))
