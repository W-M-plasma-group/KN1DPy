"""HYDHEL H.2 data for stationary-target hydrogen charge exchange."""

import numpy as np
from numpy.typing import NDArray


SOURCE_AUTHOR = "D. Reiter"
SOURCE_VERSION = "January 13, 2020"
SOURCE_SECTION = "H.2"
SOURCE_PRINTED_PAGE = 158
SOURCE_PDF_PAGE = 169
REACTION_IDENTIFIER = "3.1.8"
REACTION = "p + H(1s) -> H(1s) + p"
TARGET_STATE = "stationary H(1s)"
TEMPERATURE_SCALE_MASS = "proton mass"
INPUT_UNITS = "eV"
SOURCE_RATE_UNITS = "cm^3/s"
LOGARITHM = "natural"
COEFFICIENT_ORDER = ("temperature_power",)
DOCUMENTED_TEMPERATURE_BOUNDS_EV = None

COEFFICIENTS: NDArray[np.float64] = np.array(
    [
        -1.850280000000e1,
        3.708409000000e-1,
        7.949876000000e-3,
        -6.143769000000e-4,
        -4.698969000000e-4,
        -4.096807000000e-4,
        1.440382000000e-4,
        -1.514243000000e-5,
        5.122435000000e-7,
    ],
    dtype=np.float64,
)
