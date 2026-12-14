"""AMJUEL effective recombination rate for hydrogen in the 1s state."""

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .h4 import evaluate_h4
from .h4_rec_h1s_data import (
    COEFFICIENTS,
    DENSITY_MAX_M3,
    DENSITY_MIN_M3,
    TEMPERATURE_MAX_EV,
    TEMPERATURE_MIN_EV,
)


def sigmav_rec_h1s_amjuel(
    ne_m3: ArrayLike, Te_eV: ArrayLike
) -> float | NDArray[np.float64]:
    """Return AMJUEL H.4 2.1.8 effective hydrogen recombination.

    Source: D. Reiter, January 13, 2020, H.4 reaction 2.1.8 (PDF p. 173,
    printed p. 141), citing Sawada and Fujimoto. The effective coefficient
    includes radiative and three-body recombination to H(1s); it is distinct
    from the Lyman-opaque and separate radiative-only fits.

    Electron density is in m^-3, electron temperature in eV, and the returned
    coefficient in m^3/s. The natural-log polynomial uses density scaled by
    1e14 m^-3 and coefficients ordered ``[temperature_power, density_power]``.
    Temperatures from 0.1 through 20,000 eV are accepted; values outside that
    range raise ``ValueError``. Below 1e14 m^-3, the source-defined corona
    boundary is used. Densities above 1e22 m^-3 use the upper fit-boundary
    evaluation. Zero density therefore uses the corona limit without taking
    ``log(0)``. Negative or nonfinite densities and nonpositive or nonfinite
    temperatures raise ``ValueError``. Inputs follow NumPy broadcasting;
    scalar inputs return a Python float and array inputs return an ndarray.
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
