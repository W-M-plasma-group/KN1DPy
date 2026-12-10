import numpy as np

from KN1DPy.make_dvr_dvx import VSpace_Differentials


def test_constant_distribution_integrates_to_cylindrical_volume():
    vr = np.array([0.5, 1.25, 2.5])
    vx = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
    distribution = np.ones((vr.size, vx.size))

    differentials = VSpace_Differentials(vr, vx)
    integral = np.sum(differentials.dvr_vol * (distribution @ differentials.dvx))

    r_inner = differentials.vr_left_bound[0]
    r_outer = differentials.vr_right_bound[-1]
    vx_left = differentials.vx_left_bound[0]
    vx_right = differentials.vx_right_bound[-1]
    exact_volume = np.pi * (r_outer**2 - r_inner**2) * (vx_right - vx_left)

    np.testing.assert_allclose(integral, exact_volume, rtol=1e-14, atol=1e-14)