import numpy as np
import pytest

from KN1DPy.rates.adas.adas_ionisation import acd_adas, scd_adas
from KN1DPy.rates.collrad.collrad_sigmav_ion_h0 import (
    collrad_sigmav_ion_h0,
)
from KN1DPy.rates.janev.sigmav_ion_h0 import sigmav_ion_h0
from KN1DPy.rates.janev.sigmav_rec_h1s import sigmav_rec_h1s
from KN1DPy.rates.janev.sigma_cx_h0 import sigma_cx_h0
from KN1DPy.rates.janev.sigmav_cx_h0 import sigmav_cx_h0
from KN1DPy.rates.johnson_hinnov.johnson_hinnov import Johnson_Hinnov


TEMPERATURES_EV = np.array([1.0, 10.0, 100.0, 4000.0])
ELECTRON_DENSITY_M3 = np.array([1.0e18])


def _janev_ionization_reference(te_ev):
    coefficients = [
        -3.271396786375e1,
        1.353655609057e1,
        -5.739328757388e0,
        1.563154982022e0,
        -2.877056004391e-1,
        3.482559773737e-2,
        -2.631976175590e-3,
        1.119543953861e-4,
        -2.039149852002e-6,
    ]
    te_ev = np.asarray(te_ev)
    clipped = np.clip(te_ev, 0.1, 2.01e4)
    polynomial = sum(
        coefficient * np.log(clipped) ** power
        for power, coefficient in enumerate(coefficients)
    )
    return np.exp(polynomial) * 1e-6


def _janev_recombination_reference(te_ev):
    te_ev = np.asarray(te_ev)
    clipped = np.clip(te_ev, 0.1, 2.01e4)
    rydberg_ev = 13.58
    ground_state_ionization_ev = rydberg_ev
    coefficient = 3.92e-14
    dimensionless = ground_state_ionization_ev / clipped
    return (
        coefficient
        * np.sqrt(ground_state_ionization_ev / rydberg_ev)
        * dimensionless**1.5
        / (dimensionless + 0.35)
        * 1e-6
    )


def _janev_cx_cross_section_reference(energy_ev):
    coefficients = [
        -3.274123792568e1,
        -8.916456579806e-2,
        -3.016990732025e-2,
        9.205482406462e-3,
        2.400266568315e-3,
        -1.927122311323e-3,
        3.654750340106e-4,
        -2.788866460622e-5,
        7.422296363524e-7,
    ]
    energy_ev = np.asarray(energy_ev)
    clipped = np.clip(energy_ev, 0.1, 2.01e4)
    polynomial = sum(
        coefficient * np.log(clipped) ** power
        for power, coefficient in enumerate(coefficients)
    )
    return np.exp(polynomial) * 1e-4


@pytest.mark.parametrize(
    ("temperature_ev", "expected"),
    [
        (1.0, 6.201607490833009e-21),
        (100.0, 3.082100081945746e-14),
        (4000.0, 1.2675364299610159e-14),
    ],
)
def test_janev_ionization_matches_independent_documented_polynomial(
    temperature_ev, expected
):
    actual = sigmav_ion_h0(temperature_ev)
    np.testing.assert_allclose(actual, expected, rtol=2e-13)
    np.testing.assert_allclose(
        sigmav_ion_h0(temperature_ev),
        _janev_ionization_reference(temperature_ev),
        rtol=2e-13,
    )


def test_janev_ionization_scalar_array_and_clipping_characterization():
    scalar = sigmav_ion_h0(100.0)
    array = sigmav_ion_h0(TEMPERATURES_EV)
    assert np.ndim(scalar) == 0
    assert array.shape == TEMPERATURES_EV.shape
    assert np.all(np.isfinite(array))
    assert np.all(array >= 0.0)
    np.testing.assert_array_equal(
        sigmav_ion_h0(np.array([1e-6, 1.0e6])), sigmav_ion_h0(np.array([0.1, 20100.0]))
    )


@pytest.mark.parametrize(
    ("temperature_ev", "expected"),
    [
        (1.0, 1.4082657125240181e-19),
        (100.0, 4.038110616603453e-21),
        (4000.0, 2.1942460960108596e-23),
    ],
)
def test_janev_h1s_recombination_matches_independent_formula(
    temperature_ev, expected
):
    np.testing.assert_allclose(
        sigmav_rec_h1s(temperature_ev),
        expected,
        rtol=2e-15,
    )
    np.testing.assert_allclose(
        sigmav_rec_h1s(temperature_ev),
        _janev_recombination_reference(temperature_ev),
        rtol=2e-15,
    )


def test_janev_recombination_scalar_array_units_and_clipping():
    scalar = sigmav_rec_h1s(100.0)
    array = sigmav_rec_h1s(TEMPERATURES_EV)
    assert np.ndim(scalar) == 0
    assert array.shape == TEMPERATURES_EV.shape
    assert np.all(np.isfinite(array))
    assert np.all(array >= 0.0)
    np.testing.assert_array_equal(
        sigmav_rec_h1s(np.array([1e-9, 1e7])),
        sigmav_rec_h1s(np.array([0.1, 20100.0]),
        )
    )


def test_collrad_density_temperature_characterization():
    ne = np.full(TEMPERATURES_EV.shape, 1.0e18)
    te = TEMPERATURES_EV
    result = collrad_sigmav_ion_h0(ne, te)
    assert result.shape == te.shape
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)

    with pytest.raises(Exception, match="Number of elements"):
        collrad_sigmav_ion_h0(np.array([1e18, 2e18]), np.array([10.0]))


def test_collrad_clamps_density_and_temperature_grid_coordinates():
    ne = np.array([1.0e10, 1.0e18, 1.0e30])
    te = np.array([1e-6, 10.0, 1e6])
    result = collrad_sigmav_ion_h0(ne, te)
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)


def test_jh_ionization_and_recombination_characterization_at_database_energies():
    jh = Johnson_Hinnov()
    ionization = jh.jhs_coef(
        np.full(TEMPERATURES_EV.shape, 1.0e18),
        TEMPERATURES_EV,
        no_null=True,
    )
    recombination = jh.jhalpha_coef(
        np.full(TEMPERATURES_EV.shape, 1.0e18),
        TEMPERATURES_EV,
        no_null=True,
    )
    assert ionization.shape == TEMPERATURES_EV.shape
    assert recombination.shape == TEMPERATURES_EV.shape
    assert np.all(np.isfinite(ionization))
    assert np.all(np.isfinite(recombination))
    assert np.all(ionization >= 0.0)
    assert np.all(recombination >= 0.0)

    # Characterization baseline for the bundled JH spline data; 4000 eV is
    # clipped to the installed JH knot ceiling.
    np.testing.assert_allclose(
        ionization,
        [9.798905608338432e-21, 6.46475916040383e-15,
         3.642583176448177e-14, 2.4866900761341116e-14],
        rtol=2e-12,
    )
    np.testing.assert_allclose(
        recombination,
        [6.235200185132816e-19, 6.233845388557946e-20,
         6.258164501346895e-21, 5.414313257233221e-22],
        rtol=2e-12,
    )


def test_adas_scd_acd_characterization_at_database_energies():
    ionization = scd_adas(
        np.full(TEMPERATURES_EV.shape, 1.0e18),
        TEMPERATURES_EV,
    )
    recombination = acd_adas(
        np.full(TEMPERATURES_EV.shape, 1.0e18),
        TEMPERATURES_EV,
    )
    assert ionization.shape == TEMPERATURES_EV.shape
    assert recombination.shape == TEMPERATURES_EV.shape
    assert np.all(np.isfinite(ionization))
    assert np.all(np.isfinite(recombination))
    assert np.all(ionization >= 0.0)
    assert np.all(recombination >= 0.0)

    # Characterization baseline for the bundled ADAS ADF11 files.
    np.testing.assert_allclose(
        ionization,
        [2.041032875134441e-20, 6.649515458732218e-15,
         3.40918053392337e-14, 1.4732528859882277e-14],
        rtol=2e-12,
    )
    np.testing.assert_allclose(
        recombination,
        [5.936903638806975e-19, 6.272779188919284e-20,
         6.167085933200965e-21, 5.535423304916529e-23],
        rtol=2e-12,
    )


@pytest.mark.parametrize(
    ("energy_ev", "expected"),
    [
        (1.0, 6.034774383818398e-19),
        (100.0, 3.1434441364053976e-19),
        (4000.0, 1.2868946155765016e-19),
    ],
)
def test_janev_cx_cross_section_matches_independent_polynomial(
    energy_ev, expected
):
    actual = sigma_cx_h0(energy_ev)
    np.testing.assert_allclose(actual, expected, rtol=2e-15)
    np.testing.assert_allclose(
        actual,
        _janev_cx_cross_section_reference(energy_ev),
        rtol=2e-15,
    )


def test_janev_cx_cross_section_scalar_array_and_clipping():
    scalar = sigma_cx_h0(100.0)
    array = sigma_cx_h0(TEMPERATURES_EV)
    assert np.ndim(scalar) == 0
    assert array.shape == TEMPERATURES_EV.shape
    assert np.all(np.isfinite(array))
    assert np.all(array >= 0.0)
    np.testing.assert_array_equal(
        sigma_cx_h0(np.array([1e-9, 1e6])),
        sigma_cx_h0(np.array([0.1, 20100.0])),
    )


@pytest.mark.parametrize(
    ("temperature_ev", "energy_ev", "bundled_value"),
    [
        (100.0, 100.0, 5.295889e-14),
        (10.0, 100.0, 4.38209e-14),
        (100.0, 10.0, 4.420073e-14),
        (4000.0, 4000.0, 1.116327e-13),
    ],
)
def test_janev_maxwellian_cx_characterization_baseline(
    temperature_ev, energy_ev, bundled_value
):
    actual = sigmav_cx_h0(temperature_ev, energy_ev)
    np.testing.assert_allclose(actual, bundled_value, rtol=2e-5)


def test_janev_maxwellian_cx_array_shape_finiteness_and_clipping():
    temperature = np.array([1.0, 100.0, 4000.0])
    energy = np.array([1.0, 100.0, 4000.0])
    result = sigmav_cx_h0(temperature, energy)
    assert result.shape == temperature.shape
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)

    clipped = sigmav_cx_h0(
        np.array([1e-9, 1e6]),
        np.array([1e-9, 1e6]),
    )
    np.testing.assert_array_equal(
        clipped,
        sigmav_cx_h0(
            np.array([0.1, 20100.0]),
            np.array([0.1, 20100.0]),
        ),
    )

    with pytest.raises(Exception, match="number of elements"):
        sigmav_cx_h0(np.array([100.0]), np.array([100.0, 200.0]))
