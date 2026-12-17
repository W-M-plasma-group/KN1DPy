"""HYDHEL H.1 resonant hydrogen charge-exchange cross section."""

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .h1_cx_h0_data import (
    CROSS_SECTION_MASS_AMU,
    ELAB_MAX_EV,
    ELAB_MIN_EV,
    HIGH_ENERGY_COEFFICIENTS,
    LOW_ENERGY_COEFFICIENTS,
    MAIN_COEFFICIENTS,
)


_CM2_TO_M2 = 1.0e-4
AMU_KG = 1.66053906660e-27
EV_TO_J = 1.602176634e-19


def _validated_nonnegative(values: ArrayLike, name: str) -> NDArray[np.float64]:
    if np.iscomplexobj(values):
        raise ValueError(f"{name} must be real")
    result = np.asarray(values, dtype=np.float64)
    if not np.all(np.isfinite(result)):
        raise ValueError(f"{name} must contain only finite values")
    if np.any(result < 0.0):
        raise ValueError(f"{name} must be nonnegative")
    return result


def hydhel_reference_energy_ev(
    relative_speed_m_s: ArrayLike,
) -> float | NDArray[np.float64]:
    """Map physical relative speed to the HYDHEL 1-amu laboratory energy."""
    speed = _validated_nonnegative(relative_speed_m_s, "relative speed")
    scalar = speed.ndim == 0
    with np.errstate(over="ignore", invalid="ignore"):
        energy = (
            0.5
            * CROSS_SECTION_MASS_AMU
            * AMU_KG
            * np.square(speed)
            / EV_TO_J
        )
    if not np.all(np.isfinite(energy)):
        raise ValueError("HYDHEL reference energy is not representable as finite")
    return float(energy) if scalar else energy


def _log_sigma_cm2(
    log_energy_ev: NDArray[np.float64],
    energy_ev: NDArray[np.float64] | None = None,
) -> NDArray[np.float64]:
    lower = np.log(ELAB_MIN_EV)
    upper = np.log(ELAB_MAX_EV)
    result = np.empty_like(log_energy_ev, dtype=np.float64)
    if energy_ev is None:
        low_mask = log_energy_ev < lower
        main_mask = (log_energy_ev >= lower) & (log_energy_ev <= upper)
        high_mask = log_energy_ev > upper
    else:
        low_mask = energy_ev < ELAB_MIN_EV
        main_mask = (energy_ev >= ELAB_MIN_EV) & (energy_ev <= ELAB_MAX_EV)
        high_mask = energy_ev > ELAB_MAX_EV
    result[low_mask] = np.polynomial.polynomial.polyval(
        log_energy_ev[low_mask], LOW_ENERGY_COEFFICIENTS
    )
    result[main_mask] = np.polynomial.polynomial.polyval(
        log_energy_ev[main_mask], MAIN_COEFFICIENTS
    )
    result[high_mask] = np.polynomial.polynomial.polyval(
        log_energy_ev[high_mask], HIGH_ENERGY_COEFFICIENTS
    )
    return result


def sigma_cx_h0_hydhel(
    energy_lab_ev: ArrayLike,
) -> float | NDArray[np.float64]:
    """Return HYDHEL H.1 p + H(1s) resonant-CX cross section in m².

    For laboratory energy ``E`` in eV, the source fit is
    ``ln(sigma / cm²) = sum(a_i * ln(E)**i)`` between 0.1 and 500,000 eV.
    The published low- and high-energy polynomials are evaluated below and
    above those bounds. The energy logarithm is natural. At ``E=0`` this
    low-energy fit diverges as ``E**(-0.1713112)``, so the cross section is
    positive infinity; use :func:`sigma_v_cx_h0_hydhel` for the regular
    zero-relative-speed collision kernel. Negative and nonfinite energies
    are rejected.

    Scalar inputs return a Python float. Array inputs return an ndarray with
    the same shape.
    """
    energy = _validated_nonnegative(energy_lab_ev, "laboratory energy")
    scalar = energy.ndim == 0
    flat_energy = energy.reshape(-1)
    result = np.empty_like(flat_energy)
    zero_mask = flat_energy == 0.0
    result[zero_mask] = np.inf
    positive_mask = ~zero_mask
    if np.any(positive_mask):
        positive_energy = flat_energy[positive_mask]
        log_sigma_cm2 = _log_sigma_cm2(
            np.log(positive_energy),
            energy_ev=positive_energy,
        )
        result[positive_mask] = np.exp(log_sigma_cm2) * _CM2_TO_M2
    result = result.reshape(energy.shape)
    return float(result) if scalar else result


def sigma_v_cx_h0_hydhel(
    relative_speed_m_s: ArrayLike,
) -> float | NDArray[np.float64]:
    """Return ``sigma(g) * g`` in m³/s for a physical relative speed in m/s.

    HYDHEL H.1 specifies ``Mcross=1 amu``. Its laboratory-energy argument is
    therefore ``E[eV] = 0.5 * (1 amu) * g² / e``; this uses the atomic-mass
    unit, not the physical isotope mass or the two-body reduced mass. The
    logarithmic low-energy branch is evaluated directly in log space, so
    ``g=0`` returns exactly zero without forming ``0 * inf``.
    """
    speed = _validated_nonnegative(relative_speed_m_s, "relative speed")
    scalar = speed.ndim == 0
    flat_speed = speed.reshape(-1)
    result = np.zeros_like(flat_speed)
    positive_mask = flat_speed > 0.0
    if np.any(positive_mask):
        positive_speed = flat_speed[positive_mask]
        log_energy_ev = (
            np.log(
                0.5
                * CROSS_SECTION_MASS_AMU
                * AMU_KG
                / EV_TO_J
            )
            + 2.0 * np.log(positive_speed)
        )
        log_kernel_m3_s = (
            _log_sigma_cm2(log_energy_ev)
            + np.log(_CM2_TO_M2)
            + np.log(positive_speed)
        )
        with np.errstate(over="ignore", under="ignore"):
            result[positive_mask] = np.exp(log_kernel_m3_s)
    if not np.all(np.isfinite(result)):
        raise ValueError("HYDHEL collision kernel is not representable as finite")
    result = result.reshape(speed.shape)
    return float(result) if scalar else result
