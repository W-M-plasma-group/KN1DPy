"""HYDHEL H.1 data for resonant hydrogen charge exchange.

Source: D. Reiter, *The data file HYDHEL: Atomic and Molecular Data for
EIRENE*, version January 13, 2020, reaction 3.1.8, printed p. 57 / PDF p. 68.
The source coefficients are reproduced at their published precision. The
Forschungszentrum Jülich Impressum permits scientific excerpts with source
attribution unless a specific contrary notice applies:
https://www.eirene.de/old_eirene/html/impressum.html
"""

import numpy as np
from numpy.typing import NDArray


SOURCE_AUTHOR = "D. Reiter"
SOURCE_VERSION = "January 13, 2020"
SOURCE_SECTION = "H.1"
SOURCE_PRINTED_PAGE = 57
SOURCE_PDF_PAGE = 68
REACTION_IDENTIFIER = "3.1.8"
REACTION = "p + H(1s) -> H(1s) + p"
ELAB_MIN_EV = 0.1
ELAB_MAX_EV = 5.0e5
THRESHOLD_EV = 0.0
CROSS_SECTION_MASS_AMU = 1.0

MAIN_COEFFICIENTS: NDArray[np.float64] = np.array(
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
    ],
    dtype=np.float64,
)
LOW_ENERGY_COEFFICIENTS: NDArray[np.float64] = np.array(
    [-3.294589600000e1, -1.713112000000e-1, 0.0],
    dtype=np.float64,
)
HIGH_ENERGY_COEFFICIENTS: NDArray[np.float64] = np.array(
    [-5.787734011000e1, 7.671416829000e0, -5.208376804000e-1],
    dtype=np.float64,
)
