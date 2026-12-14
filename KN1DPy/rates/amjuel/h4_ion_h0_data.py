"""Published fit data and metadata for AMJUEL H.4 hydrogen ionization.

The coefficients are from D. Reiter's January 13, 2020 AMJUEL H.4 reaction
2.1.5 (Sawada-Fujimoto effective hydrogen ionization; printed page 135, PDF
page 167). The 9-by-9 matrix stores ``a[i, j]`` at
``[temperature_power, density_power]`` for the natural-log fit described in
``h4.py``. The original coefficient precision is retained.
"""

import numpy as np
from numpy.typing import NDArray


SOURCE_AUTHOR = "D. Reiter"
SOURCE_VERSION = "January 13, 2020"
SOURCE_SECTION = "H.4"
SOURCE_PRINTED_PAGE = 135
SOURCE_PDF_PAGE = 167
REACTION_IDENTIFIER = "2.1.5"
REACTION = "H + e -> H+ + 2e"
MODEL = "Sawada-Fujimoto effective hydrogen ionization"
TEMPERATURE_MIN_EV = 0.1
TEMPERATURE_MAX_EV = 2.0e4
DENSITY_MIN_M3 = 1.0e14
DENSITY_MAX_M3 = 1.0e22

COEFFICIENTS: NDArray[np.float64] = np.array(
    [
        [
            -3.248025330340e1,
            -5.440669186583e-2,
            9.048888225109e-2,
            -4.054078993576e-2,
            8.976513750477e-3,
            -1.060334011186e-3,
            6.846238436472e-5,
            -2.242955329604e-6,
            2.890437688072e-8,
        ],
        [
            1.425332391510e1,
            -3.594347160760e-2,
            -2.014729121556e-2,
            1.039773615730e-2,
            -1.771792153042e-3,
            1.237467264294e-4,
            -3.130184159149e-6,
            -3.051994601527e-8,
            1.888148175469e-9,
        ],
        [
            -6.632235026785e0,
            9.255558353174e-2,
            -5.580210154625e-3,
            -5.902218748238e-3,
            1.295609806553e-3,
            -1.056721622588e-4,
            4.646310029498e-6,
            -1.479612391848e-7,
            2.852251258320e-9,
        ],
        [
            2.059544135448e0,
            -7.562462086943e-2,
            1.519595967433e-2,
            5.803498098354e-4,
            -3.527285012725e-4,
            3.201533740322e-5,
            -1.835196889733e-6,
            9.474014343303e-8,
            -2.342505583774e-9,
        ],
        [
            -4.425370331410e-1,
            2.882634019199e-2,
            -7.285771485050e-3,
            4.643389885987e-4,
            1.145700685235e-6,
            8.493662724988e-7,
            -1.001032516512e-8,
            -1.476839184318e-8,
            6.047700368169e-10,
        ],
        [
            6.309381861496e-2,
            -5.788686535780e-3,
            1.507382955250e-3,
            -1.201550548662e-4,
            6.574487543511e-6,
            -9.678782818849e-7,
            5.176265845225e-8,
            1.291551676860e-9,
            -9.685157340473e-11,
        ],
        [
            -5.620091829261e-3,
            6.329105568040e-4,
            -1.527777697951e-4,
            8.270124691336e-6,
            3.224101773605e-8,
            4.377402649057e-8,
            -2.622921686955e-9,
            -2.259663431436e-10,
            1.161438990709e-11,
        ],
        [
            2.812016578355e-4,
            -3.564132950345e-5,
            7.222726811078e-6,
            1.433018694347e-7,
            -1.097431215601e-7,
            7.789031791949e-9,
            -4.197728680251e-10,
            3.032260338723e-11,
            -8.911076930014e-13,
        ],
        [
            -6.011143453374e-6,
            8.089651265488e-7,
            -1.186212683668e-7,
            -2.381080756307e-8,
            6.271173694534e-9,
            -5.483010244930e-10,
            3.064611702159e-11,
            -1.355903284487e-12,
            2.935080031599e-14,
        ],
    ],
    dtype=np.float64,
)
COEFFICIENTS.setflags(write=False)
