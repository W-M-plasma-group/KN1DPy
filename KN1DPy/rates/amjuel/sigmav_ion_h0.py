"""AMJUEL effective electron-impact ionization rate for atomic hydrogen."""

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .h4 import evaluate_h4
from .h4_ion_h0_data import (
    COEFFICIENTS,
    DENSITY_MAX_M3,
    DENSITY_MIN_M3,
    TEMPERATURE_MAX_EV,
    TEMPERATURE_MIN_EV,
)


def sigmav_ion_h0_amjuel(
    ne_m3: ArrayLike, Te_eV: ArrayLike
) -> float | NDArray[np.float64]:
    """Return AMJUEL H.4 2.1.5 hydrogen ionization in m^3/s.

    Electron density is in m^-3 and electron temperature is in eV. Inputs are
    broadcast using NumPy rules: two scalar inputs return a Python float;
    otherwise an ndarray with the broadcast shape is returned. Temperatures
    must be within 0.1–20,000 eV. Densities below 1e14 m^-3 use the corona
    limit; densities above 1e22 m^-3 use the high-density LTE limit.
    Negative/nonfinite densities and nonpositive/nonfinite temperatures raise
    ``ValueError``.
    """
    return evaluate_h4(
        ne_m3,
        Te_eV,
        COEFFICIENTS,
        temperature_min_ev=TEMPERATURE_MIN_EV,
        temperature_max_ev=TEMPERATURE_MAX_EV,
        density_min_m3=DENSITY_MIN_M3,
        density_max_m3=DENSITY_MAX_M3,
    )
