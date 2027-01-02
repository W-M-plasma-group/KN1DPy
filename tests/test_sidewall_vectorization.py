import numpy as np

from KN1DPy.sidewall import sidewall_collision_frequency


def test_sidewall_collision_frequency_matches_spatial_loop_exactly():
    vr = np.array([0.0, 1.3, 2.75, 11.0])
    pipe_diameter = np.array([0.7, 2.1, 0.0, -3.0, np.nan, 5.2])

    expected = np.zeros((vr.size, 3, pipe_diameter.size))
    for k in range(pipe_diameter.size):
        if pipe_diameter[k] > 0:
            expected[:, :, k] = 2 * vr[:, None] / pipe_diameter[k]

    actual = sidewall_collision_frequency(vr, 3, pipe_diameter)

    np.testing.assert_array_equal(actual, expected)
    assert actual.dtype == np.float64
