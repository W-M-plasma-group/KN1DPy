"""Verify AMJUEL H.4 source data and the evaluator's scientific contract.

The source coefficient matrix is transcribed independently below and compared
exactly with production data. The direct double-sum reference avoids the
production polynomial helper; ``rtol=1e-10`` permits floating evaluation-order
differences over the fit domain, while the asymmetric synthetic case uses
``rtol=2e-15`` to catch index transposition. Other tests cover units,
normalization, broadcasting, limits, and rejected inputs.
"""

import numpy as np
import pytest

from KN1DPy.rates.amjuel.h4 import evaluate_h4
from KN1DPy.rates.amjuel.h4_ion_h0_data import (
    COEFFICIENTS,
    DENSITY_MAX_M3,
    DENSITY_MIN_M3,
    MODEL,
    REACTION,
    REACTION_IDENTIFIER,
    SOURCE_AUTHOR,
    SOURCE_PDF_PAGE,
    SOURCE_PRINTED_PAGE,
    SOURCE_SECTION,
    SOURCE_VERSION,
    TEMPERATURE_MAX_EV,
    TEMPERATURE_MIN_EV,
)
from KN1DPy.rates.amjuel.sigmav_ion_h0 import sigmav_ion_h0_amjuel


SOURCE_COEFFICIENTS = np.array(
    [
        [
            -3.248025330340e1, -5.440669186583e-2, 9.048888225109e-2,
            -4.054078993576e-2, 8.976513750477e-3, -1.060334011186e-3,
            6.846238436472e-5, -2.242955329604e-6, 2.890437688072e-8,
        ],
        [
            1.425332391510e1, -3.594347160760e-2, -2.014729121556e-2,
            1.039773615730e-2, -1.771792153042e-3, 1.237467264294e-4,
            -3.130184159149e-6, -3.051994601527e-8, 1.888148175469e-9,
        ],
        [
            -6.632235026785e0, 9.255558353174e-2, -5.580210154625e-3,
            -5.902218748238e-3, 1.295609806553e-3, -1.056721622588e-4,
            4.646310029498e-6, -1.479612391848e-7, 2.852251258320e-9,
        ],
        [
            2.059544135448e0, -7.562462086943e-2, 1.519595967433e-2,
            5.803498098354e-4, -3.527285012725e-4, 3.201533740322e-5,
            -1.835196889733e-6, 9.474014343303e-8, -2.342505583774e-9,
        ],
        [
            -4.425370331410e-1, 2.882634019199e-2, -7.285771485050e-3,
            4.643389885987e-4, 1.145700685235e-6, 8.493662724988e-7,
            -1.001032516512e-8, -1.476839184318e-8, 6.047700368169e-10,
        ],
        [
            6.309381861496e-2, -5.788686535780e-3, 1.507382955250e-3,
            -1.201550548662e-4, 6.574487543511e-6, -9.678782818849e-7,
            5.176265845225e-8, 1.291551676860e-9, -9.685157340473e-11,
        ],
        [
            -5.620091829261e-3, 6.329105568040e-4, -1.527777697951e-4,
            8.270124691336e-6, 3.224101773605e-8, 4.377402649057e-8,
            -2.622921686955e-9, -2.259663431436e-10, 1.161438990709e-11,
        ],
        [
            2.812016578355e-4, -3.564132950345e-5, 7.222726811078e-6,
            1.433018694347e-7, -1.097431215601e-7, 7.789031791949e-9,
            -4.197728680251e-10, 3.032260338723e-11, -8.911076930014e-13,
        ],
        [
            -6.011143453374e-6, 8.089651265488e-7, -1.186212683668e-7,
            -2.381080756307e-8, 6.271173694534e-9, -5.483010244930e-10,
            3.064611702159e-11, -1.355903284487e-12, 2.935080031599e-14,
        ],
    ],
    dtype=np.float64,
)


def _direct_h4_reference(ne_m3, te_ev, coefficients):
    """Evaluate the published fit by independent scalar double summation."""
    density, temperature = np.broadcast_arrays(
        np.asarray(ne_m3, dtype=np.float64),
        np.asarray(te_ev, dtype=np.float64),
    )
    density = np.clip(density, DENSITY_MIN_M3, DENSITY_MAX_M3)
    log_density = np.log(density / 1.0e14)
    log_temperature = np.log(temperature)
    result = np.empty(density.shape, dtype=np.float64)

    for index in np.ndindex(density.shape):
        log_rate = 0.0
        for temperature_power in range(coefficients.shape[0]):
            for density_power in range(coefficients.shape[1]):
                log_rate += (
                    coefficients[temperature_power, density_power]
                    * log_temperature[index] ** temperature_power
                    * log_density[index] ** density_power
                )
        result[index] = np.exp(log_rate) * 1.0e-6

    return float(result) if result.ndim == 0 else result


def test_published_coefficients_match_h4_2_1_5_source_order():
    assert SOURCE_COEFFICIENTS.shape == (9, 9)
    np.testing.assert_array_equal(COEFFICIENTS, SOURCE_COEFFICIENTS)
    assert SOURCE_AUTHOR == "D. Reiter"
    assert SOURCE_VERSION == "January 13, 2020"
    assert SOURCE_SECTION == "H.4"
    assert SOURCE_PRINTED_PAGE == 135
    assert SOURCE_PDF_PAGE == 167
    assert REACTION_IDENTIFIER == "2.1.5"
    assert REACTION == "H + e -> H+ + 2e"
    assert MODEL == "Sawada-Fujimoto effective hydrogen ionization"


def test_h4_synthetic_asymmetric_matrix_uses_temperature_then_density_powers():
    coefficients = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
    ne_m3 = 1.0e14 * np.e**2
    te_ev = np.e
    expected = np.exp(1 + 2 * 2 + 3 * 2**2 + 4 + 5 * 2 + 6 * 2**2) * 1.0e-6

    actual = evaluate_h4(
        ne_m3,
        te_ev,
        coefficients,
        temperature_min_ev=0.1,
        temperature_max_ev=10.0,
        density_min_m3=1.0e14,
        density_max_m3=1.0e17,
    )

    np.testing.assert_allclose(actual, expected, rtol=2e-15)


@pytest.mark.parametrize(
    ("density", "temperature"),
    [
        (1.0e14, 0.1),
        (1.0e15, 1.0),
        (1.0e18, 13.6),
        (1.0e20, 100.0),
        (1.0e21, 1000.0),
        (1.0e22, 4000.0),
        (1.0e22, 20000.0),
    ],
)
def test_amjuel_ionization_matches_independent_full_domain_sum(density, temperature):
    expected = _direct_h4_reference(density, temperature, SOURCE_COEFFICIENTS)
    actual = sigmav_ion_h0_amjuel(density, temperature)

    np.testing.assert_allclose(actual, expected, rtol=1e-10)


def test_amjuel_ionization_scalar_array_and_broadcast_shapes():
    scalar = sigmav_ion_h0_amjuel(1.0e18, 100.0)
    assert isinstance(scalar, float)

    density = np.array([[1.0e14], [1.0e18]])
    temperature = np.array([1.0, 100.0, 4000.0])
    array = sigmav_ion_h0_amjuel(density, temperature)
    assert array.shape == (2, 3)
    np.testing.assert_allclose(
        array,
        _direct_h4_reference(density, temperature, SOURCE_COEFFICIENTS),
        rtol=1e-10,
    )


def test_amjuel_density_limits_apply_corona_and_high_density_fit():
    temperatures = np.array([1.0, 100.0, 4000.0])
    zero_and_low = sigmav_ion_h0_amjuel(
        np.array([0.0, 1.0e12, DENSITY_MIN_M3])[:, None],
        temperatures,
    )
    np.testing.assert_array_equal(zero_and_low[0], zero_and_low[1])
    np.testing.assert_array_equal(zero_and_low[1], zero_and_low[2])

    high = sigmav_ion_h0_amjuel(
        np.array([DENSITY_MAX_M3, 1.0e25])[:, None],
        temperatures,
    )
    np.testing.assert_array_equal(high[0], high[1])

    corona_reference = _direct_h4_reference(
        DENSITY_MIN_M3, temperatures, SOURCE_COEFFICIENTS
    )
    np.testing.assert_allclose(zero_and_low[0], corona_reference, rtol=1e-10)


@pytest.mark.parametrize("temperature", [TEMPERATURE_MIN_EV, TEMPERATURE_MAX_EV])
def test_amjuel_temperature_fit_boundaries_are_inclusive(temperature):
    assert np.isfinite(sigmav_ion_h0_amjuel(1.0e18, temperature))


@pytest.mark.parametrize(
    ("density", "temperature"),
    [
        (-1.0, 100.0),
        (np.nan, 100.0),
        (np.inf, 100.0),
        (1.0e18, 0.0),
        (1.0e18, -1.0),
        (1.0e18, np.nan),
        (1.0e18, np.inf),
        (1.0e18, 0.099),
        (1.0e18, 20000.1),
    ],
)
def test_amjuel_rejects_invalid_inputs(density, temperature):
    with pytest.raises(ValueError):
        sigmav_ion_h0_amjuel(density, temperature)


def test_amjuel_rejects_unbroadcastable_input_shapes():
    with pytest.raises(ValueError, match="broadcast"):
        sigmav_ion_h0_amjuel(np.ones(2) * 1.0e18, np.ones(3) * 100.0)
