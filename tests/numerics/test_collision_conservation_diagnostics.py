import numpy as np

from KN1DPy.create_shifted_maxwellian import create_shifted_maxwellian
from KN1DPy.distribution_integration import (
    integrate_center_distribution,
    integrate_distribution_moments,
    relative_particle_conservation_error,
)
from KN1DPy.make_dvr_dvx import VSpace_Differentials


VR = np.array([0.5, 1.5, 2.5, 3.5])
VX = np.array([-3.0, -2.0, -1.0, 1.0, 2.0, 3.0])
VDIFF = VSpace_Differentials(VR, VX)


def _density(distribution, method):
    return integrate_distribution_moments(
        distribution, VR, VX, ("density",), vdiff=VDIFF, method=method,
    )["density"]


def test_center_particle_diagnostic_preserves_existing_weighted_sums():
    gain = np.arange(1.0, VR.size * VX.size + 1.0).reshape(VR.size, VX.size)
    loss = 0.7 * gain
    gain_integral = integrate_center_distribution(gain, VDIFF.dvr_vol, VDIFF.dvx)
    loss_integral = integrate_center_distribution(loss, VDIFF.dvr_vol, VDIFF.dvx)
    expected = abs(gain_integral - loss_integral) / max(abs(gain_integral), abs(loss_integral))

    actual = relative_particle_conservation_error(
        gain, loss, VR, VX, vdiff=VDIFF, method="center",
    )

    assert actual == expected


def test_hybrid_maxwellian_and_zero_collision_terms_have_zero_particle_error():
    maxwellian = create_shifted_maxwellian(
        VR, VX, 0.5, 0.0, 2.0, 1, 1.0,
        distribution_integration="pchip", vdiff=VDIFF,
    )[:, :, 0]
    density = _density(maxwellian, "pchip")

    assert np.isclose(density, 1.0, rtol=0.0, atol=1e-14)
    assert relative_particle_conservation_error(
        maxwellian, maxwellian, VR, VX, vdiff=VDIFF, method="pchip",
    ) == 0.0
    assert relative_particle_conservation_error(
        np.zeros_like(maxwellian), np.zeros_like(maxwellian),
        VR, VX, vdiff=VDIFF, method="pchip",
    ) == 0.0


def test_hybrid_particle_imbalance_is_detected_without_assuming_additivity():
    gain = np.exp(-0.7 * (VR[:, None] ** 2 + (VX[None, :] - 0.4) ** 2))
    loss = np.exp(-0.5 * (VR[:, None] ** 2 + (VX[None, :] + 0.7) ** 2))
    loss *= _density(gain, "pchip") / _density(loss, "pchip")
    gain_before = gain.copy()
    loss_before = loss.copy()

    balanced_error = relative_particle_conservation_error(
        gain, loss, VR, VX, vdiff=VDIFF, method="pchip",
    )
    separately_integrated_difference = _density(gain, "pchip") - _density(loss, "pchip")
    integrated_net_distribution = _density(gain - loss, "pchip")
    imbalanced_error = relative_particle_conservation_error(
        gain, 1.001 * loss, VR, VX, vdiff=VDIFF, method="pchip",
    )

    assert balanced_error < 1e-14
    assert abs(separately_integrated_difference) < 1e-12
    assert abs(integrated_net_distribution) > 1e-3
    assert np.isclose(imbalanced_error, 1.0 - 1.0 / 1.001, rtol=1e-12)
    np.testing.assert_array_equal(gain, gain_before)
    np.testing.assert_array_equal(loss, loss_before)
