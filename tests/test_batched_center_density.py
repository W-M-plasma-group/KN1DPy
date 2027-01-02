import numpy as np

from KN1DPy.distribution_integration import (
    compute_sidewall_source,
    integrate_center_distribution,
    integrate_center_distribution_batch,
)


def test_batched_center_density_matches_slice_integrals():
    rng = np.random.default_rng(6421)
    distributions = rng.random((17, 29, 13))
    radial_weights = rng.random(17)
    axial_weights = rng.random(29)

    expected = np.array([
        integrate_center_distribution(distributions[:, :, k], radial_weights, axial_weights)
        for k in range(distributions.shape[2])
    ])
    actual = integrate_center_distribution_batch(
        distributions, radial_weights, axial_weights
    )

    np.testing.assert_array_equal(actual, expected)


def test_batched_sidewall_source_matches_spatial_loop_exactly():
    rng = np.random.default_rng(9012)
    distribution = rng.random((7, 11, 9))
    gamma_wall = rng.random((7, 11, 9))
    gamma_wall[:, :, ::3] = 0.0
    fw_hat = rng.random((7, 11))
    radial_weights = rng.random(7)
    axial_weights = rng.random(11)
    expected = np.zeros_like(distribution)
    for k in range(distribution.shape[2]):
        expected[:, :, k] = fw_hat * np.sum(
            radial_weights * ((gamma_wall[:, :, k] * distribution[:, :, k]) @ axial_weights)
        )

    actual = compute_sidewall_source(
        distribution, gamma_wall, fw_hat, radial_weights, axial_weights
    )

    np.testing.assert_allclose(actual, expected, rtol=4e-16, atol=0.0)
