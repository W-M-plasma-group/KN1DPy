"""Evaluation of AMJUEL H.4 rate-coefficient fits."""

import numpy as np
from numpy.typing import ArrayLike, NDArray


_DENSITY_SCALE_M3 = 1.0e14
_CM3_TO_M3 = 1.0e-6


def evaluate_h4(
    ne_m3: ArrayLike,
    te_ev: ArrayLike,
    coefficients: ArrayLike,
    *,
    temperature_min_ev: float,
    temperature_max_ev: float,
    density_min_m3: float,
    density_max_m3: float,
) -> float | NDArray[np.float64]:
    """Evaluate an H.4 polynomial and return the coefficient in m^3/s.

    The coefficient matrix is indexed ``[temperature_power, density_power]``.
    Inputs are broadcast using NumPy rules. Scalar inputs return a Python
    ``float``; otherwise the result is an ndarray with the broadcast shape.
    Densities outside the tabulated range use the corresponding limiting fit.
    """
    density = np.asarray(ne_m3, dtype=np.float64)
    temperature = np.asarray(te_ev, dtype=np.float64)
    coeffs = np.asarray(coefficients, dtype=np.float64)

    if coeffs.ndim != 2 or not np.all(np.isfinite(coeffs)):
        raise ValueError("coefficients must be a finite two-dimensional array")
    if not (
        np.isfinite(temperature_min_ev)
        and np.isfinite(temperature_max_ev)
        and 0.0 < temperature_min_ev <= temperature_max_ev
    ):
        raise ValueError("temperature limits must be finite, positive, and ordered")
    if not (
        np.isfinite(density_min_m3)
        and np.isfinite(density_max_m3)
        and 0.0 < density_min_m3 <= density_max_m3
    ):
        raise ValueError("density limits must be finite, positive, and ordered")
    if not np.all(np.isfinite(density)) or not np.all(np.isfinite(temperature)):
        raise ValueError("electron density and temperature must be finite")
    if np.any(density < 0.0):
        raise ValueError("electron density must be nonnegative")
    if np.any(temperature <= 0.0):
        raise ValueError("electron temperature must be positive")
    if np.any(
        (temperature < temperature_min_ev) | (temperature > temperature_max_ev)
    ):
        raise ValueError(
            "electron temperature is outside the documented H.4 fit range "
            f"[{temperature_min_ev}, {temperature_max_ev}] eV"
        )

    density, temperature = np.broadcast_arrays(density, temperature)
    density_for_fit = np.clip(density, density_min_m3, density_max_m3)
    log_density = np.log(density_for_fit / _DENSITY_SCALE_M3)
    log_temperature = np.log(temperature)
    log_rate_cm3_s = np.polynomial.polynomial.polyval2d(
        log_temperature, log_density, coeffs
    )
    result = np.exp(log_rate_cm3_s) * _CM3_TO_M3

    return float(result) if result.ndim == 0 else result
