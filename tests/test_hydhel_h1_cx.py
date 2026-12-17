import math

import numpy as np
import pytest

from KN1DPy.common import constants as LEGACY_CONSTANTS
from KN1DPy.rates.hydhel import (
    hydhel_reference_energy_ev,
    sigma_cx_h0_hydhel,
    sigma_v_cx_h0_hydhel,
)
from KN1DPy.rates.hydhel.h1_cx_h0_data import (
    CROSS_SECTION_MASS_AMU,
    ELAB_MAX_EV,
    ELAB_MIN_EV,
    HIGH_ENERGY_COEFFICIENTS,
    LOW_ENERGY_COEFFICIENTS,
    MAIN_COEFFICIENTS,
    THRESHOLD_EV,
)
from KN1DPy.rates.janev.sigma_cx_h0 import sigma_cx_h0 as sigma_cx_h0_janev


_REFERENCE_MAIN = np.array(
    [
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
)
_REFERENCE_LOW = np.array([-3.294589600000e1, -1.713112000000e-1, 0.0])
_REFERENCE_HIGH = np.array(
    [-5.787734011000e1, 7.671416829000e0, -5.208376804000e-1]
)
_AMU_KG = 1.66053906660e-27
_EXACT_EV_TO_J = 1.602176634e-19
_CM2_TO_M2 = 1.0e-4


def _reference_sigma(energy_ev):
    if energy_ev == 0.0:
        return math.inf
    if energy_ev < 0.1:
        coefficients = _REFERENCE_LOW
    elif energy_ev <= 5.0e5:
        coefficients = _REFERENCE_MAIN
    else:
        coefficients = _REFERENCE_HIGH
    log_energy = math.log(energy_ev)
    log_sigma = sum(
        coefficient * log_energy**power
        for power, coefficient in enumerate(coefficients)
    )
    return math.exp(log_sigma) * _CM2_TO_M2


def _reference_log_sigma(energy_ev, coefficients):
    log_energy = math.log(energy_ev)
    return sum(
        coefficient * log_energy**power
        for power, coefficient in enumerate(coefficients)
    )


def test_h1_coefficients_and_metadata_match_published_transcription():
    np.testing.assert_array_equal(MAIN_COEFFICIENTS, _REFERENCE_MAIN)
    np.testing.assert_array_equal(LOW_ENERGY_COEFFICIENTS, _REFERENCE_LOW)
    np.testing.assert_array_equal(HIGH_ENERGY_COEFFICIENTS, _REFERENCE_HIGH)
    assert ELAB_MIN_EV == 0.1
    assert ELAB_MAX_EV == 500_000.0
    assert THRESHOLD_EV == 0.0
    assert CROSS_SECTION_MASS_AMU == 1.0


@pytest.mark.parametrize(
    "energy_ev",
    [1.0e-8, 1.0e-3, 0.1, 1.0, 13.6, 100.0, 1.0e4, 5.0e5, 1.0e6],
)
def test_h1_matches_independent_direct_polynomial_evaluation(energy_ev):
    assert sigma_cx_h0_hydhel(energy_ev) == pytest.approx(
        _reference_sigma(energy_ev), rel=3e-15
    )


def test_h1_scalar_array_shape_and_si_conversion():
    energy = np.array([[0.01, 0.1], [100.0, 1.0e6]])
    result = sigma_cx_h0_hydhel(energy)

    assert isinstance(sigma_cx_h0_hydhel(100.0), float)
    assert result.shape == energy.shape
    np.testing.assert_allclose(
        result,
        np.array([[_reference_sigma(value) for value in row] for row in energy]),
        rtol=1e-14,
    )
    log_sigma = _reference_log_sigma(100.0, _REFERENCE_MAIN)
    assert sigma_cx_h0_hydhel(100.0) == pytest.approx(
        math.exp(log_sigma) * 1.0e-4, rel=3e-15
    )


def test_h1_uses_each_published_energy_branch_at_its_boundaries():
    energies = np.array(
        [
            np.nextafter(0.1, 0.0),
            0.1,
            100.0,
            500_000.0,
            np.nextafter(500_000.0, math.inf),
        ]
    )
    np.testing.assert_allclose(
        sigma_cx_h0_hydhel(energies),
        [_reference_sigma(float(value)) for value in energies],
        rtol=3e-14,
    )


def test_h1_published_branches_are_continuous_to_coefficient_precision():
    low_at_boundary = math.exp(
        _reference_log_sigma(0.1, _REFERENCE_LOW)
    ) * _CM2_TO_M2
    main_at_lower_boundary = math.exp(
        _reference_log_sigma(0.1, _REFERENCE_MAIN)
    ) * _CM2_TO_M2
    main_at_upper_boundary = math.exp(
        _reference_log_sigma(5.0e5, _REFERENCE_MAIN)
    ) * _CM2_TO_M2
    high_at_boundary = math.exp(
        _reference_log_sigma(5.0e5, _REFERENCE_HIGH)
    ) * _CM2_TO_M2

    assert abs(main_at_lower_boundary / low_at_boundary - 1.0) < 3.0e-6
    assert abs(high_at_boundary / main_at_upper_boundary - 1.0) < 1.0e-7
    assert sigma_cx_h0_hydhel(0.1) == pytest.approx(
        main_at_lower_boundary, rel=3e-15
    )
    assert sigma_cx_h0_hydhel(5.0e5) == pytest.approx(
        main_at_upper_boundary, rel=3e-15
    )


@pytest.mark.parametrize("bad_energy", [-1.0, np.nan, np.inf, -np.inf])
def test_h1_rejects_negative_or_nonfinite_energies(bad_energy):
    with pytest.raises(ValueError):
        sigma_cx_h0_hydhel(bad_energy)


def test_h1_rejects_complex_energy():
    with pytest.raises(ValueError, match="real"):
        sigma_cx_h0_hydhel(1.0 + 1.0j)


def test_h1_low_energy_cross_section_diverges_but_kernel_tends_to_zero():
    energy_1 = 1.0e-6
    energy_2 = 1.0e-8
    ratio = sigma_cx_h0_hydhel(energy_2) / sigma_cx_h0_hydhel(energy_1)
    expected_ratio = (energy_2 / energy_1) ** -0.1713112
    assert ratio == pytest.approx(expected_ratio, rel=2e-14)
    assert np.isposinf(sigma_cx_h0_hydhel(0.0))

    speed_1 = math.sqrt(2.0 * energy_1 * _EXACT_EV_TO_J / _AMU_KG)
    speed_2 = math.sqrt(2.0 * energy_2 * _EXACT_EV_TO_J / _AMU_KG)
    kernel_ratio = sigma_v_cx_h0_hydhel(speed_2) / sigma_v_cx_h0_hydhel(speed_1)
    assert kernel_ratio == pytest.approx(
        (speed_2 / speed_1) ** (1.0 - 2.0 * 0.1713112),
        rel=2e-14,
    )
    assert sigma_v_cx_h0_hydhel(0.0) == 0.0


def test_relative_speed_uses_reference_amu_not_isotope_or_reduced_mass():
    energy_ev = 125.0
    speed = math.sqrt(2.0 * energy_ev * _EXACT_EV_TO_J / _AMU_KG)
    expected = _reference_sigma(energy_ev) * speed
    assert sigma_v_cx_h0_hydhel(speed) == pytest.approx(expected, rel=3e-14)
    assert CROSS_SECTION_MASS_AMU == 1.0

    legacy_energy = (
        0.5 * LEGACY_CONSTANTS.H_MASS * speed**2 / LEGACY_CONSTANTS.Q
    )
    source_energy = 0.5 * _AMU_KG * speed**2 / _EXACT_EV_TO_J
    assert legacy_energy / source_energy == pytest.approx(
        LEGACY_CONSTANTS.H_MASS
        / _AMU_KG
        * _EXACT_EV_TO_J
        / LEGACY_CONSTANTS.Q,
        rel=2e-15,
    )
    assert not math.isclose(legacy_energy, source_energy, rel_tol=1e-4)


def test_hydhel_main_fit_matches_janev_in_shared_documented_energy_interval():
    energy = np.geomspace(0.1, 2.01e4, 201)
    independent_reference = np.array([_reference_sigma(value) for value in energy])
    np.testing.assert_allclose(
        sigma_cx_h0_hydhel(energy),
        independent_reference,
        rtol=1e-13,
        atol=0.0,
    )
    np.testing.assert_allclose(
        sigma_cx_h0_janev(energy),
        independent_reference,
        rtol=1e-13,
        atol=0.0,
    )
    np.testing.assert_allclose(
        sigma_cx_h0_hydhel(energy),
        sigma_cx_h0_janev(energy),
        rtol=3e-14,
        atol=0.0,
    )


def test_janev_clipping_and_hydhel_published_branches_outside_shared_range():
    energy = np.array([0.01, 0.1, 2.01e4, 3.0e4, 5.0e5, 1.0e6])
    janev = sigma_cx_h0_janev(energy)
    hydhel = sigma_cx_h0_hydhel(energy)

    assert janev[0] == sigma_cx_h0_janev(0.1)
    assert janev[-3] == sigma_cx_h0_janev(2.01e4)
    np.testing.assert_allclose(
        hydhel,
        [_reference_sigma(float(value)) for value in energy],
        rtol=1e-13,
    )
    assert hydhel[0] != janev[0]
    assert hydhel[3] != janev[3]
    assert hydhel[5] != janev[5]


@pytest.mark.parametrize("reference_energy_ev", [0.1, 100.0, 10_000.0])
def test_same_physical_speed_uses_database_and_legacy_energy_conventions(
    reference_energy_ev,
):
    speed = math.sqrt(
        2.0 * reference_energy_ev * _EXACT_EV_TO_J / _AMU_KG
    )
    hydhel_energy = (
        0.5 * _AMU_KG * speed**2 / _EXACT_EV_TO_J
    )
    janev_energy = (
        0.5
        * LEGACY_CONSTANTS.H_MASS
        * speed**2
        / LEGACY_CONSTANTS.Q
    )
    assert hydhel_energy == pytest.approx(reference_energy_ev, rel=3e-15)
    assert janev_energy / hydhel_energy == pytest.approx(
        LEGACY_CONSTANTS.H_MASS
        / _AMU_KG
        * _EXACT_EV_TO_J
        / LEGACY_CONSTANTS.Q,
        rel=2e-15,
    )

    hydhel_sigma = sigma_cx_h0_hydhel(hydhel_energy)
    janev_sigma = sigma_cx_h0_janev(janev_energy)
    assert hydhel_sigma == pytest.approx(
        _reference_sigma(hydhel_energy), rel=3e-14
    )
    assert janev_sigma == pytest.approx(
        _reference_sigma(janev_energy), rel=3e-14
    )
    assert janev_sigma != hydhel_sigma


def test_reference_mass_energy_for_fixed_physical_isotope_energy():
    physical_energy_ev = 200.0
    reference_energies = []
    for mass_number in (1, 2):
        isotope_mass_kg = mass_number * LEGACY_CONSTANTS.H_MASS
        speed = math.sqrt(
            2.0 * physical_energy_ev * LEGACY_CONSTANTS.Q / isotope_mass_kg
        )
        reference_energies.append(
            0.5 * _AMU_KG * speed**2 / _EXACT_EV_TO_J
        )

    assert reference_energies[1] / reference_energies[0] == pytest.approx(
        0.5, rel=2e-15
    )


def test_collision_kernel_scalar_and_array_behavior():
    speeds = np.array([[0.0, 100.0], [1.0e3, 1.0e4]])
    result = sigma_v_cx_h0_hydhel(speeds)

    assert isinstance(sigma_v_cx_h0_hydhel(100.0), float)
    assert result.shape == speeds.shape
    assert result[0, 0] == 0.0
    energy = hydhel_reference_energy_ev(speeds)
    expected_energy = 0.5 * _AMU_KG * speeds**2 / _EXACT_EV_TO_J
    np.testing.assert_allclose(energy, expected_energy, rtol=2e-15, atol=0.0)
    assert hydhel_reference_energy_ev(0.0) == 0.0
    assert np.all(np.isfinite(result))
    assert np.all(result[1:, :] >= 0.0)


@pytest.mark.parametrize("bad_speed", [-1.0, np.nan, np.inf, -np.inf])
def test_h1_collision_kernel_rejects_negative_or_nonfinite_speeds(bad_speed):
    with pytest.raises(ValueError):
        sigma_v_cx_h0_hydhel(bad_speed)


def test_hydhel_package_exports_completed_h1_h2_and_h3_evaluators():
    from KN1DPy import rates
    import KN1DPy.rates.hydhel as hydhel

    assert rates is not None
    assert hydhel.__all__ == [
        "sigma_cx_h0_hydhel",
        "sigma_v_cx_h0_hydhel",
        "hydhel_reference_energy_ev",
        "sigmav_cx_h0_hydhel_h2",
        "sigmav_cx_h0_hydhel_h3",
    ]
