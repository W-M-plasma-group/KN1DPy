import numpy as np
import pytest

from KN1DPy.rates.amjuel.h4_rec_h1s_data import (
    COEFFICIENTS,
    DENSITY_MAX_M3,
    DENSITY_MIN_M3,
    MODEL,
    REACTION,
    REACTION_IDENTIFIER,
    SOURCE_AUTHOR,
    SOURCE_MAX_RELATIVE_ERROR_PERCENT,
    SOURCE_MEAN_RELATIVE_ERROR_PERCENT,
    SOURCE_PDF_PAGE,
    SOURCE_PRINTED_PAGE,
    SOURCE_REFERENCE,
    SOURCE_SECTION,
    SOURCE_VERSION,
    TEMPERATURE_MAX_EV,
    TEMPERATURE_MIN_EV,
)
from KN1DPy.rates.amjuel.sigmav_rec_h1s import sigmav_rec_h1s_amjuel


SOURCE_COEFFICIENTS = np.array(
    [
        [
            -2.858858570847e+01, 2.068671746773e-02, -7.868331504755e-03,
            3.843362133859e-03, -7.411492158905e-04, 9.273687892997e-05,
            -7.063529824805e-06, 3.026539277057e-07, -5.373940838104e-09,
        ],
        [
            -7.676413320499e-01, 1.278006032590e-02, -1.870326896978e-02,
            3.828555048890e-03, -3.627770385335e-04, 4.401007253801e-07,
            1.932701779173e-06, -1.176872895577e-07, 2.215851843121e-09,
        ],
        [
            2.823851790251e-03, -1.907812518731e-03, 1.121251125171e-02,
            -3.711328186517e-03, 6.617485083301e-04, -6.860774445002e-05,
            4.508046989099e-06, -1.723423509284e-07, 2.805361431741e-09,
        ],
        [
            -1.062884273731e-02, -1.010719783828e-02, 4.208412930611e-03,
            -1.005744410540e-03, 1.013652422369e-04, -2.044691594727e-06,
            -4.431181498017e-07, 3.457903389784e-08, -7.374639775683e-10,
        ],
        [
            1.582701550903e-03, 2.794099401979e-03, -2.024796037098e-03,
            6.250304936976e-04, -9.224891301052e-05, 7.546853961575e-06,
            -3.682709551169e-07, 1.035928615391e-08, -1.325312585168e-10,
        ],
        [
            -1.938012790522e-04, 2.148453735781e-04, 3.393285358049e-05,
            -3.746423753955e-05, 7.509176112468e-06, -8.688365258514e-07,
            7.144767938783e-08, -3.367897014044e-09, 6.250111099227e-11,
        ],
        [
            6.041794354114e-06, -1.421502819671e-04, 6.143879076080e-05,
            -1.232549226121e-05, 1.394562183496e-06, -6.434833988001e-08,
            -2.746804724917e-09, 3.564291012995e-10, -8.551708197610e-12,
        ],
        [
            1.742316850715e-06, 1.595051038326e-05, -7.858419208668e-06,
            1.774935420144e-06, -2.187584251561e-07, 1.327090702659e-08,
            -1.386720240985e-10, -1.946206688519e-11, 5.745422385081e-13,
        ],
        [
            -1.384927774988e-07, -5.664673433879e-07, 2.886857762387e-07,
            -6.591743182569e-08, 8.008790343319e-09, -4.805837071646e-10,
            6.459706573699e-12, 5.510729582791e-13, -1.680871303639e-14,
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


def test_published_coefficients_match_h4_2_1_8_source_order():
    assert SOURCE_COEFFICIENTS.shape == (9, 9)
    np.testing.assert_array_equal(COEFFICIENTS, SOURCE_COEFFICIENTS)
    assert not COEFFICIENTS.flags.writeable
    assert SOURCE_AUTHOR == "D. Reiter"
    assert SOURCE_VERSION == "January 13, 2020"
    assert SOURCE_SECTION == "H.4"
    assert SOURCE_PRINTED_PAGE == 141
    assert SOURCE_PDF_PAGE == 173
    assert REACTION_IDENTIFIER == "2.1.8"
    assert REACTION == "H+ + e -> H(1s)"
    assert MODEL == "Effective hydrogenic recombination, radiative plus three-body"
    assert SOURCE_REFERENCE == (
        "K. Sawada and T. Fujimoto, J. Appl. Phys. 78(5) (1995), p. 2913"
    )
    assert SOURCE_MAX_RELATIVE_ERROR_PERCENT == pytest.approx(9.31)
    assert SOURCE_MEAN_RELATIVE_ERROR_PERCENT == pytest.approx(0.745)


@pytest.mark.parametrize(
    ("density", "temperature"),
    [
        (1.0e14, 0.1),
        (1.0e15, 1.0),
        (1.0e18, 13.6),
        (1.0e19, 100.0),
        (1.0e20, 1000.0),
        (1.0e22, 4000.0),
        (1.0e14, 20000.0),
        (1.0e22, 20000.0),
    ],
)
def test_recombination_matches_independent_full_domain_sum(density, temperature):
    expected = _direct_h4_reference(density, temperature, SOURCE_COEFFICIENTS)
    actual = sigmav_rec_h1s_amjuel(density, temperature)
    assert np.isfinite(actual)
    assert actual > 0.0
    np.testing.assert_allclose(actual, expected, rtol=1e-10)


def test_recombination_scalar_array_and_broadcast_shapes():
    scalar = sigmav_rec_h1s_amjuel(1.0e19, 100.0)
    assert isinstance(scalar, float)

    density = np.array([[0.0], [1.0e19]])
    temperature = np.array([1.0, 100.0, 4000.0])
    array = sigmav_rec_h1s_amjuel(density, temperature)
    assert array.shape == (2, 3)
    np.testing.assert_allclose(
        array,
        _direct_h4_reference(density, temperature, SOURCE_COEFFICIENTS),
        rtol=1e-10,
    )


def test_recombination_density_boundaries_use_fit_boundary_values():
    temperatures = np.array([0.1, 1.0, 100.0, 4000.0, 20000.0])
    below_range = sigmav_rec_h1s_amjuel(
        np.array([0.0, 1.0e12, DENSITY_MIN_M3])[:, None],
        temperatures,
    )
    np.testing.assert_array_equal(below_range[0], below_range[1])
    np.testing.assert_array_equal(below_range[1], below_range[2])
    np.testing.assert_allclose(
        below_range[0],
        _direct_h4_reference(
            DENSITY_MIN_M3, temperatures, SOURCE_COEFFICIENTS
        ),
        rtol=1e-10,
    )

    above_range = sigmav_rec_h1s_amjuel(
        np.array([DENSITY_MAX_M3, 1.0e25])[:, None],
        temperatures,
    )
    np.testing.assert_array_equal(above_range[0], above_range[1])


@pytest.mark.parametrize("temperature", [TEMPERATURE_MIN_EV, TEMPERATURE_MAX_EV])
def test_recombination_temperature_fit_boundaries_are_inclusive(temperature):
    assert np.isfinite(sigmav_rec_h1s_amjuel(1.0e19, temperature))


@pytest.mark.parametrize(
    ("density", "temperature"),
    [
        (-1.0, 100.0),
        (np.nan, 100.0),
        (np.inf, 100.0),
        (1.0e19, 0.0),
        (1.0e19, -1.0),
        (1.0e19, np.nan),
        (1.0e19, np.inf),
        (1.0e19, 0.099),
        (1.0e19, 20000.1),
    ],
)
def test_recombination_rejects_invalid_inputs(density, temperature):
    with pytest.raises(ValueError):
        sigmav_rec_h1s_amjuel(density, temperature)


def test_recombination_rejects_unbroadcastable_input_shapes():
    with pytest.raises(ValueError, match="broadcast"):
        sigmav_rec_h1s_amjuel(np.ones(2) * 1.0e19, np.ones(3) * 100.0)
