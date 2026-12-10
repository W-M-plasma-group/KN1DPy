import numpy as np
import pytest

from KN1DPy.make_dvr_dvx import VSpace_Differentials


UNIFORM_VR = np.array([0.5, 1.5])
UNIFORM_VX = np.array([-1.5, -0.5, 0.5, 1.5])
NONUNIFORM_VR = np.array([0.5, 1.5, 3.0])
NONUNIFORM_VX = np.array([-3.0, -1.0, 2.0, 5.0])


def _assert_roundoff_equal(actual, expected):
    expected = np.asarray(expected, dtype=float)
    scale = max(1.0, float(np.max(np.abs(expected))))
    atol = 16 * np.finfo(float).eps * scale
    np.testing.assert_allclose(actual, expected, rtol=0.0, atol=atol)


def test_a01_uniform_grid_geometry_and_output_shapes():
    differentials = VSpace_Differentials(UNIFORM_VR, UNIFORM_VX)

    _assert_roundoff_equal(differentials.vr_left_bound, [0.0, 1.0])
    _assert_roundoff_equal(differentials.vr_right_bound, [1.0, 2.0])
    _assert_roundoff_equal(differentials.dvr, [1.0, 1.0])
    _assert_roundoff_equal(differentials.vx_left_bound, [-2.0, -1.0, 0.0, 1.0])
    _assert_roundoff_equal(differentials.vx_right_bound, [-1.0, 0.0, 1.0, 2.0])
    _assert_roundoff_equal(differentials.dvx, [1.0, 1.0, 1.0, 1.0])

    assert differentials.dvr_vol.shape == (2,)
    assert differentials.dvr_vol_h_order.shape == (2,)
    assert differentials.dvx.shape == (4,)
    assert differentials.volume.shape == (2, 4)
    assert differentials.vmag_squared.shape == (2, 4)


def test_a02_nonuniform_grid_geometry():
    differentials = VSpace_Differentials(NONUNIFORM_VR, NONUNIFORM_VX)

    _assert_roundoff_equal(differentials.vr_left_bound, [0.0, 1.0, 2.25])
    _assert_roundoff_equal(differentials.vr_right_bound, [1.0, 2.25, 3.75])
    _assert_roundoff_equal(differentials.dvr, [1.0, 1.25, 1.5])
    _assert_roundoff_equal(differentials.vx_left_bound, [-4.0, -2.0, 0.5, 3.5])
    _assert_roundoff_equal(differentials.vx_right_bound, [-2.0, 0.5, 3.5, 6.5])
    _assert_roundoff_equal(differentials.dvx, [2.0, 2.5, 3.0, 3.0])


def test_a03_radial_domain_starts_at_the_origin():
    for vr, vx in (
        (UNIFORM_VR, UNIFORM_VX),
        (NONUNIFORM_VR, NONUNIFORM_VX),
    ):
        differentials = VSpace_Differentials(vr, vx)
        _assert_roundoff_equal(differentials.vr_left_bound[0], 0.0)
        _assert_roundoff_equal(differentials.dvr_vol[0], np.pi)


def test_a04_exact_cylindrical_cell_volumes():
    uniform = VSpace_Differentials(UNIFORM_VR, UNIFORM_VX)
    nonuniform = VSpace_Differentials(NONUNIFORM_VR, NONUNIFORM_VX)

    expected_uniform = np.array(
        [
            [np.pi, np.pi, np.pi, np.pi],
            [3 * np.pi, 3 * np.pi, 3 * np.pi, 3 * np.pi],
        ]
    )
    expected_nonuniform = np.pi * np.array(
        [
            [2.0, 2.5, 3.0, 3.0],
            [65 / 8, 325 / 32, 195 / 16, 195 / 16],
            [18.0, 45 / 2, 27.0, 27.0],
        ]
    )

    _assert_roundoff_equal(uniform.volume, expected_uniform)
    _assert_roundoff_equal(nonuniform.volume, expected_nonuniform)


def test_a05_exact_total_velocity_domain_volume():
    uniform = VSpace_Differentials(UNIFORM_VR, UNIFORM_VX)
    nonuniform = VSpace_Differentials(NONUNIFORM_VR, NONUNIFORM_VX)

    _assert_roundoff_equal(np.sum(uniform.volume), 16 * np.pi)
    _assert_roundoff_equal(np.sum(nonuniform.volume), (4725 / 32) * np.pi)


def test_a06_symmetric_axial_grid_has_mirrored_faces_and_volumes():
    vx = np.array([-2.0, -0.5, 0.5, 2.0])
    differentials = VSpace_Differentials(UNIFORM_VR, vx)

    _assert_roundoff_equal(differentials.vx_left_bound, [-2.75, -1.25, 0.0, 1.25])
    _assert_roundoff_equal(differentials.vx_right_bound, [-1.25, 0.0, 1.25, 2.75])
    _assert_roundoff_equal(differentials.dvx, [1.5, 1.25, 1.25, 1.5])
    _assert_roundoff_equal(differentials.vx_left_bound, -differentials.vx_right_bound[::-1])
    _assert_roundoff_equal(differentials.dvx, differentials.dvx[::-1])
    _assert_roundoff_equal(differentials.volume, differentials.volume[:, ::-1])


def test_velocity_magnitude_squared_matches_analytical_values():
    uniform = VSpace_Differentials(UNIFORM_VR, UNIFORM_VX)
    nonuniform = VSpace_Differentials(NONUNIFORM_VR, NONUNIFORM_VX)

    expected_uniform = np.array(
        [
            [2.5, 0.5, 0.5, 2.5],
            [4.5, 2.5, 2.5, 4.5],
        ]
    )
    expected_nonuniform = np.array(
        [
            [9.25, 1.25, 4.25, 25.25],
            [11.25, 3.25, 6.25, 27.25],
            [18.0, 10.0, 13.0, 34.0],
        ]
    )

    _assert_roundoff_equal(uniform.vmag_squared, expected_uniform)
    _assert_roundoff_equal(nonuniform.vmag_squared, expected_nonuniform)


def test_zero_axial_center_is_valid_velocity_geometry():
    vx = np.array([-1.5, -0.5, 0.0, 0.5, 1.5])
    differentials = VSpace_Differentials(UNIFORM_VR, vx)

    _assert_roundoff_equal(differentials.vx_left_bound, [-2.0, -1.0, -0.25, 0.25, 1.0])
    _assert_roundoff_equal(differentials.vx_right_bound, [-1.0, -0.25, 0.25, 1.0, 2.0])
    _assert_roundoff_equal(differentials.dvx, [1.0, 0.75, 0.5, 0.75, 1.0])


@pytest.mark.parametrize(
    ("vr", "vx"),
    [
        pytest.param(np.array([]), UNIFORM_VX, id="empty-radial-grid"),
        pytest.param(np.array([0.5, 0.5]), UNIFORM_VX, id="duplicate-radial-centers"),
        pytest.param(np.array([1.5, 0.5]), UNIFORM_VX, id="decreasing-radial-centers"),
        pytest.param(np.array([-0.5, 0.5]), UNIFORM_VX, id="nonpositive-radial-center"),
        pytest.param(
            UNIFORM_VR,
            np.array([-1.5, 0.5, -0.5, 1.5]),
            id="nonmonotone-axial-centers",
        ),
        pytest.param(
            UNIFORM_VR,
            np.array([-1.5, -0.5, 1.5, 1.5]),
            id="duplicate-axial-centers",
        ),
        pytest.param(UNIFORM_VR, np.array([-1.5, -0.5, np.nan, 1.5]), id="nan-axial-center"),
        pytest.param(UNIFORM_VR, np.array([-1.5, -0.5, 0.5, np.inf]), id="infinite-axial-center"),
        pytest.param(np.array([0.5, np.nan]), UNIFORM_VX, id="nan-radial-center"),
        pytest.param(np.array([0.5, np.inf]), UNIFORM_VX, id="infinite-radial-center"),
    ],
)
def test_invalid_velocity_geometry_is_rejected(vr, vx):
    """Rejection of malformed geometry is proposed, not currently documented."""
    with pytest.raises(ValueError):
        VSpace_Differentials(vr, vx)


@pytest.mark.parametrize(
    ("vr", "vx"),
    [
        pytest.param(np.array([1.0]), UNIFORM_VX, id="single-radial-center"),
        pytest.param(UNIFORM_VR, np.array([]), id="empty-axial-grid"),
        pytest.param(UNIFORM_VR, np.array([0.5]), id="single-axial-center"),
        pytest.param(UNIFORM_VR, np.array([0.5, 1.5]), id="no-negative-axial-centers"),
        pytest.param(UNIFORM_VR, np.array([-1.5, -0.5]), id="no-positive-axial-centers"),
    ],
)
def test_grids_unsupported_by_current_indexing_raise(vr, vx):
    """Characterize unsupported inputs without prescribing a ValueError contract."""
    with pytest.raises((IndexError, ValueError)):
        VSpace_Differentials(vr, vx)


@pytest.mark.parametrize(
    ("vr", "vx"),
    [
        pytest.param(UNIFORM_VR.reshape(1, 2), UNIFORM_VX, id="two-dimensional-radial-array"),
        pytest.param(UNIFORM_VR, UNIFORM_VX.reshape(1, 4), id="two-dimensional-axial-array"),
    ],
)
def test_non_1d_inputs_require_explicit_validation(vr, vx):
    """One-dimensional input validation is a proposed, undocumented contract."""
    with pytest.raises(ValueError, match="one-dimensional"):
        VSpace_Differentials(vr, vx)
