"""HYDHEL H.2 and H.3 hydrogen charge-exchange rate coefficients."""

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .h2_cx_h0_data import COEFFICIENTS as H2_COEFFICIENTS
from .h3_cx_h0_data import COEFFICIENTS as H3_COEFFICIENTS


_LOG_CM3_TO_M3 = np.log(1.0e-6)


def _positive_finite(values: ArrayLike, name: str) -> NDArray[np.float64]:
    if np.iscomplexobj(values):
        raise ValueError(f"{name} must be real")
    result = np.asarray(values, dtype=np.float64)
    if not np.all(np.isfinite(result)):
        raise ValueError(f"{name} must contain only finite values")
    if np.any(result <= 0.0):
        raise ValueError(f"{name} must be positive")
    return result


def _rate_m3_s(log_rate_cm3_s: NDArray[np.float64]) -> NDArray[np.float64]:
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        result = np.exp(log_rate_cm3_s + _LOG_CM3_TO_M3)
    if not np.all(np.isfinite(result)) or np.any(result <= 0.0):
        raise ValueError("HYDHEL rate coefficient is not representable as finite")
    return result


def sigmav_cx_h0_hydhel_h2(
    proton_temperature_ev: ArrayLike,
) -> float | NDArray[np.float64]:
    """Evaluate the HYDHEL H.2 stationary-target rate fit in m³/s.

    The source gives a natural-log polynomial in proton temperature, with the
    rate represented in cm³/s. Inputs must be positive and finite. The source
    specifies no validity interval or clipping rule: this function evaluates
    the polynomial without clipping, and evaluation alone does not establish
    physical validity. Scalar input returns a Python float; array input
    preserves its shape.
    """
    temperature = _positive_finite(
        proton_temperature_ev, "proton temperature"
    )
    scalar = temperature.ndim == 0
    log_rate_cm3_s = np.polynomial.polynomial.polyval(
        np.log(temperature), H2_COEFFICIENTS
    )
    result = _rate_m3_s(np.asarray(log_rate_cm3_s, dtype=np.float64))
    return float(result) if scalar else result


def sigmav_cx_h0_hydhel_h3(
    proton_temperature_ev: ArrayLike,
    beam_energy_ev: ArrayLike,
) -> float | NDArray[np.float64]:
    """Evaluate the HYDHEL H.3 beam-Maxwellian rate fit in m³/s.

    The coefficient matrix is indexed ``[temperature_power, energy_power]``.
    Both arguments are database variables in eV; no isotope scaling is
    performed. Inputs must be positive and finite and follow NumPy
    broadcasting. The source specifies no validity interval or clipping rule:
    this function evaluates the polynomial without clipping, and evaluation
    alone does not establish physical validity. Scalar inputs return a Python
    float; array inputs return the broadcast shape.
    """
    temperature = _positive_finite(
        proton_temperature_ev, "proton temperature"
    )
    energy = _positive_finite(beam_energy_ev, "beam energy")
    temperature, energy = np.broadcast_arrays(temperature, energy)
    scalar = temperature.ndim == 0
    log_temperature = np.log(temperature)
    log_energy = np.log(energy)

    log_rate_cm3_s = np.zeros_like(log_temperature, dtype=np.float64)
    for temperature_power in range(H3_COEFFICIENTS.shape[0] - 1, -1, -1):
        energy_polynomial = np.polynomial.polynomial.polyval(
            log_energy, H3_COEFFICIENTS[temperature_power, :]
        )
        log_rate_cm3_s = (
            log_rate_cm3_s * log_temperature + energy_polynomial
        )

    result = _rate_m3_s(log_rate_cm3_s)
    return float(result) if scalar else result
