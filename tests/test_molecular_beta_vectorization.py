from types import SimpleNamespace

import numpy as np

from KN1DPy.kinetic_h2 import KineticH2


def test_molecular_full_cx_gain_batches_spatial_columns_in_fortran_order():
    solver = KineticH2.__new__(KineticH2)
    solver.nvr, solver.nvx, solver.nx = 3, 4, 5
    solver.Internal = SimpleNamespace(
        SIG_CX=np.arange(144, dtype=float).reshape(12, 12) / 137.0,
        fHp_hat=np.arange(60, dtype=float).reshape(3, 4, 5) / 53.0,
    )
    solver.COLLISIONS = SimpleNamespace(H2_P_CX=True, SIMPLE_CX=False)
    solver._debrief_msg = lambda *args, **kwargs: None
    neutral = np.arange(60, dtype=float).reshape(3, 4, 5) / 41.0
    density = np.array([1.0, 2.0, 0.5, 3.0, 1.5])

    actual = solver._compute_beta_cx(neutral, density)
    expected = np.empty_like(neutral)
    for k in range(solver.nx):
        source = neutral[:, :, k].reshape(-1, order="F")
        expected[:, :, k] = (
            density[k] * solver.Internal.fHp_hat[:, :, k]
            * (solver.Internal.SIG_CX @ source).reshape((3, 4), order="F")
        )

    np.testing.assert_allclose(actual, expected, rtol=2e-15, atol=0.0)
