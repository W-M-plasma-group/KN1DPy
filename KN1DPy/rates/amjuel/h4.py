"""Evaluate AMJUEL H.4 logarithmic rate-coefficient fits.

For coefficients a[i, j], the fit is ln(kappa / (cm^3 s^-1)) =
sum(a[i, j] * ln(Te / eV)**i * ln(ne_fit / (1e14 m^-3))**j). The first matrix
index is temperature power and the second is density power. The exponentiated
fit is converted from cm^3/s to m^3/s by the evaluator.
"""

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

    The polynomial uses natural logarithms of electron temperature in eV and
    electron density normalized by 1e14 m^-3. The coefficient matrix is
    indexed ``[temperature_power, density_power]`` and its exponential is in
    cm^3/s before SI conversion. Density is clipped to the supplied fit limits:
    values outside the fitted density interval are evaluated at the
    corresponding boundary. Zero density therefore uses the lower-density
    boundary without taking log(0).
    Temperatures within the inclusive fit range are accepted; values outside
    that range raise ``ValueError`` rather than being extrapolated.

    Inputs are broadcast using NumPy rules. Scalar inputs return a Python
    ``float``; otherwise the result is an ndarray with the broadcast shape.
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
