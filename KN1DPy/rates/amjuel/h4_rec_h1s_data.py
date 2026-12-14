"""Published fit data for Reiter's AMJUEL H.4 reaction 2.1.8.

The January 13, 2020 source (PDF p. 173, printed p. 141) identifies effective
hydrogenic recombination to H(1s), including radiative and three-body
contributions, from Sawada and Fujimoto [7]. The 9-by-9 matrix maps source
T-index rows and E-index columns to ``[temperature_power, density_power]``.
The source reports 0.1–20,000 eV and 1e8–1e16 cm^-3 fit limits.
"""

import numpy as np
from numpy.typing import NDArray


SOURCE_AUTHOR = "D. Reiter"
SOURCE_VERSION = "January 13, 2020"
SOURCE_SECTION = "H.4"
SOURCE_PRINTED_PAGE = 141
SOURCE_PDF_PAGE = 173
REACTION_IDENTIFIER = "2.1.8"
REACTION = "H+ + e -> H(1s)"
MODEL = "Effective hydrogenic recombination, radiative plus three-body"
SOURCE_REFERENCE = (
    "K. Sawada and T. Fujimoto, J. Appl. Phys. 78(5) (1995), p. 2913"
)
TEMPERATURE_MIN_EV = 0.1
TEMPERATURE_MAX_EV = 2.0e4
DENSITY_MIN_M3 = 1.0e14
DENSITY_MAX_M3 = 1.0e22
SOURCE_MAX_RELATIVE_ERROR_PERCENT = 9.31
SOURCE_MEAN_RELATIVE_ERROR_PERCENT = 0.745

COEFFICIENTS: NDArray[np.float64] = np.array(
    [
        [
            -2.858858570847e+01, 2.068671746773e-02, -7.868331504755e-03,
            3.843362133859e-03, -7.411492158905e-04, 9.273687892997e-05,
            -7.063529824805e-06, 3.026539277057e-07, -5.373940838104e-09,
        ],
        [
            -7.676413320499e-01, 1.278006032590e-02, -1.870326896978e-02,
            3.828555048890e-03, -3.627770385335e-04, 4.401007253801e-07,
            1.932701779173e-06, -1.176872895577e-07, 2.215851843121e-09,
        ],
        [
            2.823851790251e-03, -1.907812518731e-03, 1.121251125171e-02,
            -3.711328186517e-03, 6.617485083301e-04, -6.860774445002e-05,
            4.508046989099e-06, -1.723423509284e-07, 2.805361431741e-09,
        ],
        [
            -1.062884273731e-02, -1.010719783828e-02, 4.208412930611e-03,
            -1.005744410540e-03, 1.013652422369e-04, -2.044691594727e-06,
            -4.431181498017e-07, 3.457903389784e-08, -7.374639775683e-10,
        ],
        [
            1.582701550903e-03, 2.794099401979e-03, -2.024796037098e-03,
            6.250304936976e-04, -9.224891301052e-05, 7.546853961575e-06,
            -3.682709551169e-07, 1.035928615391e-08, -1.325312585168e-10,
        ],
        [
            -1.938012790522e-04, 2.148453735781e-04, 3.393285358049e-05,
            -3.746423753955e-05, 7.509176112468e-06, -8.688365258514e-07,
            7.144767938783e-08, -3.367897014044e-09, 6.250111099227e-11,
        ],
        [
            6.041794354114e-06, -1.421502819671e-04, 6.143879076080e-05,
            -1.232549226121e-05, 1.394562183496e-06, -6.434833988001e-08,
            -2.746804724917e-09, 3.564291012995e-10, -8.551708197610e-12,
        ],
        [
            1.742316850715e-06, 1.595051038326e-05, -7.858419208668e-06,
            1.774935420144e-06, -2.187584251561e-07, 1.327090702659e-08,
            -1.386720240985e-10, -1.946206688519e-11, 5.745422385081e-13,
        ],
        [
            -1.384927774988e-07, -5.664673433879e-07, 2.886857762387e-07,
            -6.591743182569e-08, 8.008790343319e-09, -4.805837071646e-10,
            6.459706573699e-12, 5.510729582791e-13, -1.680871303639e-14,
        ],
    ],
    dtype=np.float64,
)
COEFFICIENTS.setflags(write=False)
