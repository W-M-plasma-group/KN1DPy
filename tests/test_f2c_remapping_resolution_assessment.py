import numpy as np

from KN1DPy.make_dvr_dvx import VSpace_Differentials
from scripts.f2c_remapping_resolution_assessment import _refine_nonuniform_grid


def test_refined_nonuniform_grid_retains_domain_and_improves_zero_resolution():
    vr = np.array((0.05, 0.12, 0.3, 0.8, 1.6))
    vx = np.array((-1.6, -0.8, -0.3, -0.12, -0.05, 0.05, 0.12, 0.3, 0.8, 1.6))
    source = VSpace_Differentials(vr, vx)

    refined_vr, refined_vx, refined = _refine_nonuniform_grid(vr, vx)

    assert np.all(np.isin(vr, refined_vr))
    assert np.all(np.isin(vx, refined_vx))
    np.testing.assert_allclose(
        (
            refined.vr_left_bound[0],
            refined.vr_right_bound[-1],
            refined.vx_left_bound[0],
            refined.vx_right_bound[-1],
        ),
        (
            source.vr_left_bound[0],
            source.vr_right_bound[-1],
            source.vx_left_bound[0],
            source.vx_right_bound[-1],
        ),
        rtol=0.0,
        atol=1e-14,
    )
    assert refined_vr[0] == vr[0] / 2.0
    source_zero_gap = vx[vx > 0.0][0] - vx[vx < 0.0][-1]
    zero = np.flatnonzero(refined_vx == 0.0)[0]
    refined_zero_gap = max(
        refined_vx[zero] - refined_vx[zero - 1],
        refined_vx[zero + 1] - refined_vx[zero],
    )
    assert refined_zero_gap == source_zero_gap / 2.0
