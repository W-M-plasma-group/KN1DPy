import math

import numpy as np
import pytest
from scipy.integrate import quad

from KN1DPy.rates.hydhel import (
    sigmav_cx_h0_hydhel_h2,
    sigmav_cx_h0_hydhel_h3,
    sigma_v_cx_h0_hydhel,
)
from scripts.plot_hydhel_h2_h3_cx import (
    _h1_maxwellian_average,
    _relative_speed_pdf_shifted,
)
from KN1DPy.rates.hydhel.h2_cx_h0_data import (
    COEFFICIENT_ORDER,
    DOCUMENTED_TEMPERATURE_BOUNDS_EV as H2_DOCUMENTED_TEMPERATURE_BOUNDS_EV,
    INPUT_UNITS as H2_INPUT_UNITS,
    LOGARITHM as H2_LOGARITHM,
    REACTION_IDENTIFIER as H2_REACTION_IDENTIFIER,
    SOURCE_PDF_PAGE as H2_SOURCE_PDF_PAGE,
    SOURCE_RATE_UNITS as H2_SOURCE_RATE_UNITS,
    SOURCE_SECTION as H2_SOURCE_SECTION,
    SOURCE_VERSION as H2_SOURCE_VERSION,
    TEMPERATURE_SCALE_MASS,
    COEFFICIENTS as H2_COEFFICIENTS,
)
from KN1DPy.rates.hydhel.h3_cx_h0_data import (
    BEAM_ENERGY_ARGUMENT,
    COEFFICIENT_AXES,
    DOCUMENTED_BEAM_ENERGY_BOUNDS_EV,
    DOCUMENTED_TEMPERATURE_BOUNDS_EV as H3_DOCUMENTED_TEMPERATURE_BOUNDS_EV,
    INPUT_UNITS as H3_INPUT_UNITS,
    LOGARITHM as H3_LOGARITHM,
    REACTION_IDENTIFIER as H3_REACTION_IDENTIFIER,
    SOURCE_PDF_PAGE as H3_SOURCE_PDF_PAGE,
    SOURCE_RATE_UNITS as H3_SOURCE_RATE_UNITS,
    SOURCE_SECTION as H3_SOURCE_SECTION,
    SOURCE_VERSION as H3_SOURCE_VERSION,
    TEMPERATURE_ARGUMENT,
    COEFFICIENTS as H3_COEFFICIENTS,
)


_REFERENCE_H2 = np.array(
    [
        -1.850280000000e1,
        3.708409000000e-1,
        7.949876000000e-3,
        -6.143769000000e-4,
        -4.698969000000e-4,
        -4.096807000000e-4,
        1.440382000000e-4,
        -1.514243000000e-5,
        5.122435000000e-7,
    ]
)
_REFERENCE_H3 = np.array(
    [
        [
            -1.831670498376e1,
            1.650239332070e-1,
            5.025740610454e-2,
            5.288358515136e-3,
            -2.437122342843e-3,
            -4.461891214720e-4,
            1.731631548110e-4,
            -1.588434781959e-5,
            4.482291414386e-7,
        ],
        [
            2.143624996483e-1,
            -1.067658289373e-1,
            -5.304993033743e-3,
            8.289383645942e-3,
            -9.698773663345e-5,
            -4.470180279338e-4,
            7.944326905066e-5,
            -5.303688417551e-6,
            1.235167254501e-7,
        ],
        [
            5.139117192662e-2,
            9.536923957409e-3,
            -1.306075129405e-2,
            -1.033166370333e-3,
            1.280464204775e-3,
            -8.453294908907e-5,
            -3.040874906105e-5,
            4.747888095498e-6,
            -1.923953750574e-7,
        ],
        [
            -9.896180369559e-4,
            6.315097684976e-3,
            2.655464630308e-3,
            -1.365781346175e-3,
            -1.859939123743e-4,
            1.237942304972e-4,
            -1.588253432932e-5,
            6.603560345800e-7,
            -1.970606344918e-9,
        ],
        [
            -2.495327546080e-3,
            -1.265503371044e-3,
            7.569269700468e-4,
            2.756946036257e-4,
            -1.107375149384e-4,
            -7.217379426085e-6,
            5.769971321188e-6,
            -6.717311113584e-7,
            2.440961351104e-8,
        ],
        [
            -2.417046684097e-5,
            -6.945512319613e-5,
            -2.956984088728e-4,
            2.318277483195e-5,
            3.704494397140e-5,
            -6.066558692480e-6,
            -4.951573401626e-7,
            1.437520597154e-7,
            -6.998724470004e-9,
        ],
        [
            1.177406072793e-4,
            3.698501620365e-5,
            3.424317896619e-5,
            -9.815693511794e-6,
            -4.285719813022e-6,
            1.169257650609e-6,
            -4.968953461875e-10,
            -1.618948982477e-8,
            9.440094842562e-10,
        ],
        [
            -1.483036457978e-5,
            -3.348172574417e-6,
            -1.527018819072e-6,
            8.362050692462e-7,
            2.058392726953e-7,
            -7.463594884928e-8,
            5.924370389093e-10,
            1.078208689229e-9,
            -6.619767848464e-11,
        ],
        [
            5.351909441226e-7,
            9.728230870242e-8,
            1.676354786072e-8,
            -2.237567830699e-8,
            -3.081685803820e-9,
            1.450862501121e-9,
            4.434231893204e-11,
            -3.324377862622e-11,
            1.935019679501e-12,
        ],
    ]
)

_AMU_KG = 1.66053906660e-27
_EV_TO_J = 1.602176634e-19
_GL_NODES, _GL_WEIGHTS = np.polynomial.legendre.leggauss(256)


def _direct_h2_rate(temperature_ev):
    log_temperature = math.log(temperature_ev)
    log_rate = math.fsum(
        coefficient * log_temperature**power
        for power, coefficient in enumerate(_REFERENCE_H2)
    )
    return math.exp(log_rate) * 1.0e-6


def _direct_h3_rate(temperature_ev, energy_ev, coefficients=_REFERENCE_H3):
    log_temperature = math.log(temperature_ev)
    log_energy = math.log(energy_ev)
    log_rate = math.fsum(
        coefficients[i, j]
        * log_temperature**i
        * log_energy**j
        for i in range(9)
        for j in range(9)
    )
    return math.exp(log_rate) * 1.0e-6


def _relative_speed_pdf_dimensionless(x, drift_ratio):
    if drift_ratio == 0.0:
        return 4.0 / math.sqrt(math.pi) * x**2 * math.exp(-x**2)
    return (
        x
        / (math.sqrt(math.pi) * drift_ratio)
        * math.exp(-(x - drift_ratio) ** 2)
        * (-math.expm1(-4.0 * x * drift_ratio))
    )


def _direct_h1_maxwellian_rate(temperature_ev, beam_energy_ev):
    thermal_speed = math.sqrt(
        2.0 * _EV_TO_J * temperature_ev / _AMU_KG
    )
    drift_ratio = math.sqrt(beam_energy_ev / temperature_ev)

    def integrand(dimensionless_speed):
        return sigma_v_cx_h0_hydhel(
            thermal_speed * dimensionless_speed
        ) * _relative_speed_pdf_dimensionless(
            dimensionless_speed, drift_ratio
        )

    bounds = [
        0.0,
        math.sqrt(0.1 / temperature_ev),
        math.sqrt(500_000.0 / temperature_ev),
        math.inf,
    ]
    integral = 0.0
    error = 0.0
    for lower, upper in zip(bounds[:-1], bounds[1:]):
        value, estimated_error = quad(
            integrand,
            lower,
            upper,
            epsabs=0.0,
            epsrel=3.0e-9,
            limit=250,
        )
        integral += value
        error += estimated_error
    return integral, error


def _fixed_shifted_integral(function, drift_ratio, critical_points=()):
    lower = -min(drift_ratio, 12.0)
    upper = 12.0
    points = [lower, upper, 0.0, 1.0]
    points.extend(
        point for point in critical_points if lower < point < upper
    )
    points = sorted(point for point in set(points) if lower <= point <= upper)
    result = 0.0
    for left, right in zip(points[:-1], points[1:]):
        if right <= left:
            continue
        z = (right - left) * 0.5 * _GL_NODES + (right + left) * 0.5
        result += (
            (right - left)
            * 0.5
            * np.dot(_GL_WEIGHTS, function(z))
        )
    return result


def _fixed_shifted_h1_rate(temperature_ev, beam_energy_ev):
    thermal_speed = math.sqrt(
        2.0 * _EV_TO_J * temperature_ev / _AMU_KG
    )
    drift_ratio = math.sqrt(beam_energy_ev / temperature_ev)
    critical_points = (
        math.sqrt(0.1 / temperature_ev) - drift_ratio,
        math.sqrt(500_000.0 / temperature_ev) - drift_ratio,
    )

    def integrand(z):
        x = drift_ratio + z
        if drift_ratio == 0.0:
            density = 4.0 / math.sqrt(math.pi) * x**2 * np.exp(-x**2)
        else:
            density = (
                x
                / (math.sqrt(math.pi) * drift_ratio)
                * np.exp(-z**2)
                * (-np.expm1(-4.0 * x * drift_ratio))
            )
        kernel = np.array(
            [
                sigma_v_cx_h0_hydhel(thermal_speed * float(value))
                for value in x
            ]
        )
        return kernel * density

    return _fixed_shifted_integral(
        integrand, drift_ratio, critical_points
    )


def _direct_stationary_h1_rate(temperature_ev):
    thermal_speed = math.sqrt(
        2.0 * _EV_TO_J * temperature_ev / _AMU_KG
    )

    def integrand(x):
        return (
            sigma_v_cx_h0_hydhel(thermal_speed * x)
            * 4.0
            / math.sqrt(math.pi)
            * x**2
            * math.exp(-x**2)
        )

    bounds = (
        0.0,
        math.sqrt(0.1 / temperature_ev),
        math.sqrt(500_000.0 / temperature_ev),
        math.inf,
    )
    return sum(
        quad(
            integrand,
            left,
            right,
            epsabs=0.0,
            epsrel=2.0e-11,
            limit=250,
        )[0]
        for left, right in zip(bounds[:-1], bounds[1:])
    )


def test_h2_and_h3_coefficients_match_independent_source_transcription():
    np.testing.assert_array_equal(H2_COEFFICIENTS, _REFERENCE_H2)
    np.testing.assert_array_equal(H3_COEFFICIENTS, _REFERENCE_H3)
    assert H2_COEFFICIENTS.shape == (9,)
    assert H3_COEFFICIENTS.shape == (9, 9)
    assert (
        H2_REACTION_IDENTIFIER
        == H3_REACTION_IDENTIFIER
        == "3.1.8"
    )
    assert H2_SOURCE_VERSION == H3_SOURCE_VERSION == "January 13, 2020"
    assert H2_SOURCE_SECTION == "H.2"
    assert H3_SOURCE_SECTION == "H.3"
    assert H2_SOURCE_PDF_PAGE == 169
    assert H3_SOURCE_PDF_PAGE == 176
    assert H2_INPUT_UNITS == H3_INPUT_UNITS == "eV"
    assert H2_SOURCE_RATE_UNITS == H3_SOURCE_RATE_UNITS == "cm^3/s"
    assert H2_LOGARITHM == H3_LOGARITHM == "natural"
    assert COEFFICIENT_ORDER == ("temperature_power",)
    assert COEFFICIENT_AXES == (
        "temperature_power",
        "beam_energy_power",
    )
    assert TEMPERATURE_SCALE_MASS == "proton mass"
    assert "reference mass and frame unstated" in BEAM_ENERGY_ARGUMENT
    assert "inferred from reaction species" in TEMPERATURE_ARGUMENT
    assert H2_DOCUMENTED_TEMPERATURE_BOUNDS_EV is None
    assert H3_DOCUMENTED_TEMPERATURE_BOUNDS_EV is None
    assert DOCUMENTED_BEAM_ENERGY_BOUNDS_EV is None


@pytest.mark.parametrize("temperature_ev", [1.0, 10.0, 100.0, 1000.0, 4000.0])
def test_h2_matches_independent_direct_natural_log_sum(temperature_ev):
    assert sigmav_cx_h0_hydhel_h2(temperature_ev) == pytest.approx(
        _direct_h2_rate(temperature_ev), rel=3.0e-14
    )


@pytest.mark.parametrize(
    ("temperature_ev", "energy_ev"),
    [(1.0, 0.1), (10.0, 10.0), (100.0, 1000.0), (4000.0, 100.0)],
)
def test_h3_matches_independent_direct_double_sum(temperature_ev, energy_ev):
    assert sigmav_cx_h0_hydhel_h3(
        temperature_ev, energy_ev
    ) == pytest.approx(
        _direct_h3_rate(temperature_ev, energy_ev), rel=4.0e-14
    )


def test_h3_temperature_rows_and_energy_columns_are_not_transposed():
    temperature_ev = 37.0
    energy_ev = 830.0
    expected = _direct_h3_rate(temperature_ev, energy_ev)
    transposed = _direct_h3_rate(
        temperature_ev, energy_ev, _REFERENCE_H3.T
    )
    assert not math.isclose(expected, transposed, rel_tol=1.0e-3)
    assert sigmav_cx_h0_hydhel_h3(
        temperature_ev, energy_ev
    ) == pytest.approx(expected, rel=4.0e-14)


def test_h2_and_h3_scalar_and_array_behavior_and_si_units():
    temperatures = np.array([1.0, 10.0, 100.0])
    beam_energies = np.array([0.1, 10.0, 1000.0])
    h2 = sigmav_cx_h0_hydhel_h2(temperatures)
    h3 = sigmav_cx_h0_hydhel_h3(temperatures, beam_energies)

    assert isinstance(sigmav_cx_h0_hydhel_h2(100.0), float)
    assert isinstance(sigmav_cx_h0_hydhel_h3(100.0, 10.0), float)
    assert h2.shape == temperatures.shape
    assert h3.shape == temperatures.shape
    np.testing.assert_allclose(
        h2,
        [_direct_h2_rate(value) for value in temperatures],
        rtol=3.0e-14,
    )
    np.testing.assert_allclose(
        h3,
        [
            _direct_h3_rate(temperature, energy)
            for temperature, energy in zip(temperatures, beam_energies)
        ],
        rtol=4.0e-14,
    )
    assert sigmav_cx_h0_hydhel_h2(100.0) == pytest.approx(
        math.exp(
            math.fsum(
                coefficient * math.log(100.0) ** power
                for power, coefficient in enumerate(_REFERENCE_H2)
            )
        )
        * 1.0e-6,
        rel=3.0e-14,
    )


def test_h3_broadcasts_inputs_without_changing_database_arguments():
    temperatures = np.array([[10.0], [100.0]])
    energies = np.array([0.1, 1.0, 10.0])
    rates = sigmav_cx_h0_hydhel_h3(temperatures, energies)

    assert rates.shape == (2, 3)
    for i, temperature in enumerate(temperatures[:, 0]):
        for j, energy in enumerate(energies):
            assert rates[i, j] == pytest.approx(
                _direct_h3_rate(temperature, energy), rel=4.0e-14
            )


@pytest.mark.parametrize("temperature_ev", [0.05, 0.1, 20_100.0, 1.0e5])
def test_h2_mathematically_evaluates_without_janev_clipping(temperature_ev):
    assert sigmav_cx_h0_hydhel_h2(temperature_ev) == pytest.approx(
        _direct_h2_rate(temperature_ev), rel=3.0e-14
    )


def test_h3_mathematically_evaluates_without_janev_clipping():
    temperature_ev = 20_100.0
    energy_ev = 50_000.0
    assert sigmav_cx_h0_hydhel_h3(
        temperature_ev, energy_ev
    ) == pytest.approx(
        _direct_h3_rate(temperature_ev, energy_ev), rel=4.0e-14
    )


def test_unrepresentable_finite_input_results_are_reported():
    with pytest.raises(ValueError, match="not representable"):
        sigmav_cx_h0_hydhel_h2(1.0e100)
    with pytest.raises(ValueError, match="not representable"):
        sigmav_cx_h0_hydhel_h3(1.0e100, 1.0e100)


@pytest.mark.parametrize("bad_value", [0.0, -1.0, np.nan, np.inf, -np.inf])
def test_h2_rejects_nonpositive_or_nonfinite_temperature(bad_value):
    with pytest.raises(ValueError):
        sigmav_cx_h0_hydhel_h2(bad_value)


@pytest.mark.parametrize(
    ("temperature_ev", "energy_ev"),
    [
        (0.0, 1.0),
        (-1.0, 1.0),
        (1.0, 0.0),
        (1.0, -1.0),
        (np.nan, 1.0),
        (1.0, np.inf),
        (1.0 + 1.0j, 1.0),
        (1.0, 1.0 + 1.0j),
    ],
)
def test_h3_rejects_nonpositive_nonfinite_or_complex_arguments(
    temperature_ev, energy_ev
):
    with pytest.raises(ValueError):
        sigmav_cx_h0_hydhel_h3(temperature_ev, energy_ev)


@pytest.mark.parametrize("temperature_ev", [1.0, 10.0, 100.0, 1000.0, 4000.0])
def test_h2_and_h3_agree_at_the_published_0p1_ev_beam_energy(
    temperature_ev,
):
    h2 = sigmav_cx_h0_hydhel_h2(temperature_ev)
    h3 = sigmav_cx_h0_hydhel_h3(temperature_ev, 0.1)
    assert h2 == pytest.approx(_direct_h2_rate(temperature_ev), rel=3e-14)
    assert h3 == pytest.approx(
        _direct_h3_rate(temperature_ev, 0.1), rel=4e-14
    )
    assert h2 == pytest.approx(h3, rel=2.1e-5)


@pytest.mark.parametrize(
    ("temperature_ev", "beam_energy_ev", "expected_rate"),
    [
        (100.0, 100.0, 5.12556167e-14),
        (1000.0, 10.0, 8.07959915e-14),
        (2000.0, 1000.0, 1.02165392e-13),
    ],
)
def test_h1_maxwellian_integral_independently_reproduces_reference_rates(
    temperature_ev, beam_energy_ev, expected_rate
):
    thermal_rate, estimated_error = _direct_h1_maxwellian_rate(
        temperature_ev, beam_energy_ev
    )
    assert thermal_rate == pytest.approx(expected_rate, rel=3.0e-8)
    assert estimated_error / thermal_rate < 3.0e-8
    assert abs(
        thermal_rate
        / sigmav_cx_h0_hydhel_h3(temperature_ev, beam_energy_ev)
        - 1.0
    ) < 0.015


def test_relative_speed_distribution_is_normalized_and_uses_1_amu_energy():
    for drift_ratio in [0.0, math.sqrt(0.1), 1.0, 10.0]:
        normalization, error = quad(
            lambda x: _relative_speed_pdf_dimensionless(x, drift_ratio),
            0.0,
            math.inf,
            epsabs=0.0,
            epsrel=1.0e-11,
        )
        assert normalization == pytest.approx(1.0, abs=2.0e-11)
        assert error < 2.0e-11

    energy_ev = 100.0
    beam_speed = math.sqrt(2.0 * energy_ev * _EV_TO_J / _AMU_KG)
    reconstructed_energy = (
        0.5 * _AMU_KG * beam_speed**2 / _EV_TO_J
    )
    assert reconstructed_energy == pytest.approx(energy_ev, rel=2.0e-15)
    thermal_speed = math.sqrt(2.0 * 100.0 * _EV_TO_J / _AMU_KG)
    drift_speed = math.sqrt(2.0 * 25.0 * _EV_TO_J / _AMU_KG)
    assert drift_speed / thermal_speed == pytest.approx(
        math.sqrt(25.0 / 100.0), rel=2.0e-15
    )


@pytest.mark.parametrize(
    ("temperature_ev", "beam_energy_ev", "expected_rate"),
    [
        (0.1, 100.0, 4.367305940538e-14),
        (0.1, 1000.0, 7.661657936902e-14),
    ],
)
def test_peak_centered_h1_quadrature_matches_independent_fixed_order_sum(
    temperature_ev, beam_energy_ev, expected_rate
):
    rate, estimated_error = _h1_maxwellian_average(
        temperature_ev, beam_energy_ev
    )
    independent_rate = _fixed_shifted_h1_rate(
        temperature_ev, beam_energy_ev
    )

    assert rate == pytest.approx(expected_rate, rel=2.0e-10)
    assert rate == pytest.approx(independent_rate, rel=2.0e-10)
    assert estimated_error / rate < 1.0e-8


@pytest.mark.parametrize(
    "drift_ratio", [0.0, 0.01, 1.0, 10.0, 100.0, 1000.0]
)
def test_shifted_relative_speed_density_normalizes_at_large_drift(
    drift_ratio,
):
    def independent_density(z):
        x = drift_ratio + z
        if drift_ratio == 0.0:
            return 4.0 / math.sqrt(math.pi) * x**2 * np.exp(-x**2)
        return (
            x
            / (math.sqrt(math.pi) * drift_ratio)
            * np.exp(-z**2)
            * (-np.expm1(-4.0 * x * drift_ratio))
        )

    normalized = _fixed_shifted_integral(
        independent_density, drift_ratio
    )
    production_density_integral = _fixed_shifted_integral(
        lambda z: np.array(
            [_relative_speed_pdf_shifted(float(value), drift_ratio) for value in z]
        ),
        drift_ratio,
    )

    assert normalized == pytest.approx(1.0, abs=2.0e-13)
    assert production_density_integral == pytest.approx(
        normalized, abs=2.0e-13
    )


def test_h1_peak_quadrature_converges_with_tail_and_tolerance():
    reference = _fixed_shifted_h1_rate(0.1, 1000.0)
    shorter_tail, shorter_error = _h1_maxwellian_average(
        0.1, 1000.0, tail_sigmas=8.0, epsrel=1.0e-8
    )
    longer_tail, longer_error = _h1_maxwellian_average(
        0.1, 1000.0, tail_sigmas=12.0, epsrel=1.0e-11
    )

    assert shorter_tail == pytest.approx(reference, rel=2.0e-10)
    assert longer_tail == pytest.approx(reference, rel=2.0e-10)
    assert shorter_error / shorter_tail < 1.0e-8
    assert longer_error / longer_tail < 1.0e-8


def test_h1_stationary_neutral_limit_matches_direct_maxwellian_integral():
    stationary_rate, _ = _h1_maxwellian_average(100.0, 0.0)
    small_drift_rate, _ = _h1_maxwellian_average(100.0, 1.0e-8)
    direct_rate = _direct_stationary_h1_rate(100.0)

    assert stationary_rate == pytest.approx(direct_rate, rel=3.0e-10)
    assert small_drift_rate == pytest.approx(stationary_rate, rel=1.0e-8)


def test_h1_cold_ion_finite_beam_limit_is_sigma_v_at_beam_speed():
    temperature_ev = 1.0e-4
    beam_energy_ev = 1000.0
    rate, _ = _h1_maxwellian_average(temperature_ev, beam_energy_ev)
    beam_speed = math.sqrt(
        2.0 * beam_energy_ev * _EV_TO_J / _AMU_KG
    )
    cold_limit = sigma_v_cx_h0_hydhel(beam_speed)

    assert rate == pytest.approx(7.661458899244e-14, rel=2.0e-10)
    assert rate == pytest.approx(cold_limit, rel=5.0e-8)


@pytest.mark.parametrize(
    ("temperature_ev", "beam_energy_ev"),
    [(0.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (np.inf, 1.0), (1.0, np.nan)],
)
def test_h1_maxwellian_diagnostic_rejects_invalid_inputs(
    temperature_ev, beam_energy_ev
):
    with pytest.raises(ValueError):
        _h1_maxwellian_average(temperature_ev, beam_energy_ev)
