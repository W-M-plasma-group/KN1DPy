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
    """Return Sawada-Fujimoto effective H ionization from AMJUEL H.4 2.1.5.

    Source: D. Reiter, January 13, 2020, AMJUEL H.4 reaction 2.1.5. Electron
    density is in m^-3, electron temperature in eV, and the returned coefficient
    in m^3/s. The source polynomial uses natural logarithms and density scaled
    by 1e14 m^-3, with coefficients ordered
    ``[temperature_power, density_power]``.

    Temperatures from 0.1 through 20,000 eV are accepted; outside that range
    raises ``ValueError``. Densities below 1e14 m^-3 evaluate at the corona
    boundary, while densities above 1e22 m^-3 evaluate at the high-density LTE
    boundary. Negative or nonfinite densities and nonpositive or nonfinite
    temperatures raise ``ValueError``. Inputs use NumPy broadcasting; scalar
    inputs return a Python float and array inputs return an ndarray.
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
