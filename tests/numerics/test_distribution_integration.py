import numpy as np
import pytest
import KN1DPy.distribution_integration as distribution_integration

from KN1DPy.distribution_integration import (
    integrate_center_distribution,
    integrate_distribution_moments,
    validate_distribution_integration_method,
)


def test_weighted_integrals_match_original_expressions_for_signed_samples():
    distribution = np.array(
        [
            [1.25, -0.5, 2.0, -1.75, 0.125],
            [-2.5, 3.25, -0.75, 0.5, -1.0],
            [0.375, -1.5, 2.25, -0.25, 1.75],
        ]
    )
    radial_weights = np.array([0.75, 1.5, 2.25])
    axial_weights = np.array([0.5, 1.25, 0.75, 1.5, 2.0])
    vx = np.array([-2.0, -0.75, 0.25, 1.5, 3.0])
    vr = np.array([0.4, 1.1, 2.3])

    energy_weight = vr[:, None] ** 2 + vx**2
    centered_energy_weight = vr[:, None] ** 2 + (vx - 0.35) ** 2
    cases = (
        (
            distribution,
            radial_weights,
            axial_weights,
            np.sum(radial_weights * (distribution @ axial_weights)),
        ),
        (
            distribution,
            radial_weights,
            vx * axial_weights,
            np.sum(radial_weights * (distribution @ (vx * axial_weights))),
        ),
        (
            distribution,
            radial_weights * vr**2,
            axial_weights,
            np.sum((radial_weights * vr**2) * (distribution @ axial_weights)),
        ),
        (
            distribution,
            radial_weights,
            (vx - 0.35) ** 2 * axial_weights,
            np.sum(
                radial_weights
                * (distribution @ ((vx - 0.35) ** 2 * axial_weights))
            ),
        ),
        (
            energy_weight * distribution,
            radial_weights,
            axial_weights,
            np.sum(radial_weights * ((energy_weight * distribution) @ axial_weights)),
        ),
        (
            centered_energy_weight * distribution,
            radial_weights,
            axial_weights,
            np.sum(
                radial_weights
                * ((centered_energy_weight * distribution) @ axial_weights)
            ),
        ),
    )

    for values, radial, axial, original_expression in cases:
        np.testing.assert_array_equal(
            integrate_center_distribution(values, radial, axial),
            original_expression,
        )


def test_partial_velocity_domain_matches_original_sliced_expression():
    distribution = np.array(
        [
            [1.0, -0.25, 0.5, -1.5, 2.0],
            [-0.75, 1.25, -2.0, 0.375, 0.5],
        ]
    )
    radial_weights = np.array([1.5, 0.625])
    axial_weights = np.array([0.5, 0.75, 1.25, 1.5, 2.0])
    domain = np.array([False, False, True, True, True])

    original_expression = np.sum(
        radial_weights * (distribution[:, domain] @ axial_weights[domain])
    )

    np.testing.assert_array_equal(
        integrate_center_distribution(
            distribution[:, domain],
            radial_weights,
            axial_weights[domain],
        ),
        original_expression,
    )


def test_zero_distribution_integrates_to_zero():
    distribution = np.zeros((2, 4))

    assert integrate_center_distribution(
        distribution, np.array([1.0, 2.0]), np.array([0.5, 1.0, 1.5, 2.0])
    ) == 0.0


def test_grouped_moment_interface_matches_independent_center_integrals():
    vr = np.array([0.4, 1.1])
    vx = np.array([-1.5, -0.5, 0.5, 1.5])
    radial_weights = np.array([0.75, 1.25])
    dvx = np.array([1.0, 1.0, 1.0, 1.0])
    distribution = np.array(
        [
            [1.0, -0.25, 0.5, -1.5],
            [-0.75, 1.25, -2.0, 0.375],
        ]
    )

    moments = integrate_distribution_moments(
        distribution,
        vr,
        vx,
        ("density", "axial_flux", "radial_second", "axial_second"),
        dvr_vol=radial_weights,
        dvx=dvx,
    )

    np.testing.assert_array_equal(
        moments["density"],
        integrate_center_distribution(distribution, radial_weights, dvx),
    )
    np.testing.assert_array_equal(
        moments["axial_flux"],
        integrate_center_distribution(distribution, radial_weights, vx * dvx),
    )
    np.testing.assert_array_equal(
        moments["radial_second"],
        integrate_center_distribution(
            distribution, radial_weights * vr**2, dvx
        ),
    )
    np.testing.assert_array_equal(
        moments["axial_second"],
        integrate_center_distribution(
            distribution, radial_weights, vx**2 * dvx
        ),
    )


def test_grouped_interface_supports_full_and_partial_domains():
    vr = np.array([0.25, 1.0])
    vx = np.array([-1.0, 0.0, 1.0])
    dvx = np.array([0.8, 1.1, 0.9])
    radial_weights = np.array([0.5, 1.5])
    distribution = np.array(
        [
            [1.0, -0.5, 2.0],
            [-1.25, 0.75, -0.125],
        ]
    )

    full = integrate_distribution_moments(
        distribution,
        vr,
        vx,
        ("density", "axial_flux"),
        dvr_vol=radial_weights,
        dvx=dvx,
    )
    positive = integrate_distribution_moments(
        distribution,
        vr,
        vx,
        ("density", "axial_flux"),
        dvr_vol=radial_weights,
        dvx=dvx,
        axial_indices=vx > 0,
    )

    np.testing.assert_array_equal(
        positive["density"],
        integrate_center_distribution(
            distribution[:, vx > 0],
            radial_weights,
            dvx[vx > 0],
        ),
    )
    np.testing.assert_array_equal(
        positive["axial_flux"],
        integrate_center_distribution(
            distribution[:, vx > 0],
            radial_weights,
            vx[vx > 0] * dvx[vx > 0],
        ),
    )
    assert full["density"] != positive["density"]


def test_grouped_interface_preserves_direct_centered_moments():
    vr = np.array([0.25, 1.0])
    vx = np.array([-1.0, 0.0, 1.0])
    dvx = np.array([0.8, 1.1, 0.9])
    radial_weights = np.array([0.5, 1.5])
    distribution = np.array(
        [
            [1.0, -0.5, 2.0],
            [-1.25, 0.75, -0.125],
        ]
    )
    reference_velocity = 0.25

    moments = integrate_distribution_moments(
        distribution,
        vr,
        vx,
        (
            "axial_second_centered",
            "total_random_energy",
            "axial_energy_flux",
        ),
        dvr_vol=radial_weights,
        dvx=dvx,
        reference_velocity=reference_velocity,
    )

    centered_axial = integrate_center_distribution(
        distribution,
        radial_weights,
        (vx - reference_velocity)**2 * dvx,
    )
    random_energy = vr[:, None]**2 + (vx[None, :] - reference_velocity)**2
    total_random = integrate_center_distribution(
        random_energy * distribution,
        radial_weights,
        dvx,
    )
    heat_flux = integrate_center_distribution(
        random_energy * distribution,
        radial_weights,
        (vx - reference_velocity) * dvx,
    )

    np.testing.assert_array_equal(
        moments["axial_second_centered"], centered_axial
    )
    np.testing.assert_array_equal(
        moments["total_random_energy"], total_random
    )
    np.testing.assert_array_equal(
        moments["axial_energy_flux"], heat_flux
    )


def test_center_reference_velocity_is_derived_from_same_moments():
    vr=np.array([0.25,1.0])
    vx=np.array([-1.0,0.0,1.0])
    dvx=np.array([0.8,1.1,0.9])
    radial_weights=np.array([0.5,1.5])
    distribution=np.array([[1.0,-0.5,2.0],[-1.25,0.75,-0.125]])
    moments=integrate_distribution_moments(
        distribution,vr,vx,
        ("density","axial_flux","axial_second_centered"),
        dvr_vol=radial_weights,dvx=dvx,reference_velocity=None,
    )
    density=moments["density"]
    flux=moments["axial_flux"]
    expected=flux/density
    direct=integrate_center_distribution(
        distribution,radial_weights,(vx-expected)**2*dvx
    )
    np.testing.assert_array_equal(moments["axial_second_centered"],direct)
    with pytest.raises(ValueError,match="zero density"):
        integrate_distribution_moments(
            np.zeros_like(distribution),vr,vx,
            ("total_random_energy",),
            dvr_vol=radial_weights,dvx=dvx,reference_velocity=None,
        )


def test_grouped_interface_rejects_unknown_method_and_moment():
    distribution = np.ones((2, 3))
    vr = np.array([0.25, 1.0])
    vx = np.array([-1.0, 0.0, 1.0])

    with pytest.raises(ValueError, match="Unsupported distribution integration method"):
        integrate_distribution_moments(
            distribution,
            vr,
            vx,
            ("density",),
            method="unknown",
            dvr_vol=np.ones(2),
            dvx=np.ones(3),
        )

    with pytest.raises(ValueError, match="Unsupported moment names"):
        integrate_distribution_moments(
            distribution,
            vr,
            vx,
            ("not_a_moment",),
            dvr_vol=np.ones(2),
            dvx=np.ones(3),
        )


def test_grouped_interface_recalculates_when_distribution_changes():
    vr = np.array([0.25, 1.0])
    vx = np.array([-1.0, 0.0, 1.0])
    radial_weights = np.array([0.5, 1.5])
    dvx = np.array([0.8, 1.1, 0.9])
    first = np.array(
        [
            [1.0, -0.5, 2.0],
            [-1.25, 0.75, -0.125],
        ]
    )

    before = integrate_distribution_moments(
        first,
        vr,
        vx,
        ("density", "axial_flux"),
        dvr_vol=radial_weights,
        dvx=dvx,
    )
    changed = np.vstack((first, np.array([[-0.5, 1.5, 0.25]])))
    changed_vr = np.array([0.25, 1.0, 1.75])
    changed_radial_weights = np.array([0.5, 1.5, 2.5])
    after = integrate_distribution_moments(
        changed,
        changed_vr,
        vx,
        ("density", "axial_flux"),
        dvr_vol=changed_radial_weights,
        dvx=dvx,
    )

    np.testing.assert_allclose(
        after["density"],
        integrate_center_distribution(changed, changed_radial_weights, dvx),
        rtol=8 * np.finfo(float).eps,
        atol=8 * np.finfo(float).eps,
    )
    np.testing.assert_allclose(
        after["axial_flux"],
        integrate_center_distribution(changed, changed_radial_weights, vx * dvx),
        rtol=8 * np.finfo(float).eps,
        atol=8 * np.finfo(float).eps,
    )
    assert after["density"] != before["density"]


def test_positive_amplitude_recalculation_preserves_normalized_moments():
    vr = np.array([0.25, 1.0])
    vx = np.array([-1.0, 0.0, 1.0])
    radial_weights = np.array([0.5, 1.5])
    dvx = np.array([0.8, 1.1, 0.9])
    distribution = np.array(
        [
            [1.0, -0.5, 2.0],
            [-1.25, 0.75, -0.125],
        ]
    )
    scale = 37.5

    base = integrate_distribution_moments(
        distribution,
        vr,
        vx,
        ("density", "axial_flux", "radial_second", "axial_second"),
        dvr_vol=radial_weights,
        dvx=dvx,
    )
    scaled = integrate_distribution_moments(
        scale * distribution,
        vr,
        vx,
        ("density", "axial_flux", "radial_second", "axial_second"),
        dvr_vol=radial_weights,
        dvx=dvx,
    )

    for name in ("density", "axial_flux", "radial_second", "axial_second"):
        np.testing.assert_allclose(
            scaled[name],
            scale * base[name],
            rtol=8 * np.finfo(float).eps,
            atol=8 * np.finfo(float).eps * max(1.0, abs(scale * base[name]))
        )


def test_full_domain_passes_original_distribution_layout(monkeypatch):
    vr = np.array([0.25, 1.0])
    vx = np.array([-1.0, 0.0, 1.0])
    distribution = np.array(
        [
            [1.0, -0.5, 2.0],
            [-1.25, 0.75, -0.125],
        ]
    )
    dvx = np.array([0.8, 1.1, 0.9])
    radial_weights = np.array([0.5, 1.5])
    received = []
    original = distribution_integration.integrate_center_distribution

    def capture(values, radial, axial):
        received.append(values)
        return original(values, radial, axial)

    monkeypatch.setattr(
        distribution_integration,
        "integrate_center_distribution",
        capture,
    )

    moments = integrate_distribution_moments(
        distribution,
        vr,
        vx,
        ("density", "axial_flux"),
        dvr_vol=radial_weights,
        dvx=dvx,
    )

    assert all(values is distribution for values in received)
    np.testing.assert_array_equal(
        moments["density"],
        original(distribution, radial_weights, dvx),
    )


def test_spatial_slice_layout_matches_3d_original_expression():
    vr = np.array([0.25, 1.0])
    vx = np.array([-1.0, 0.0, 1.0])
    dvx = np.array([0.8, 1.1, 0.9])
    radial_weights = np.array([0.5, 1.5])
    distributions = np.array(
        [
            [
                [1.0, 2.0, -1.0],
                [-0.5, 0.75, 1.25],
                [0.25, -1.5, 0.5],
            ],
            [
                [-1.25, 0.5, 0.125],
                [0.25, -2.0, 1.5],
                [1.5, 0.375, -0.75],
            ],
        ]
    )

    for k in range(distributions.shape[2]):
        slice_2d = distributions[:, :, k]
        moments = integrate_distribution_moments(
            slice_2d,
            vr,
            vx,
            ("density", "axial_flux", "radial_second"),
            dvr_vol=radial_weights,
            dvx=dvx,
        )
        np.testing.assert_array_equal(
            moments["density"],
            integrate_center_distribution(slice_2d, radial_weights, dvx),
        )
        np.testing.assert_array_equal(
            moments["axial_flux"],
            integrate_center_distribution(
                slice_2d, radial_weights, vx * dvx
            ),
        )
        np.testing.assert_array_equal(
            moments["radial_second"],
            integrate_center_distribution(
                slice_2d, radial_weights * vr**2, dvx
            ),
        )


def test_pchip_grid_cache_reuses_reference_rule(monkeypatch):
    vr = np.array([0.25, 1.0])
    vx = np.array([-1.0, 0.0, 1.0])
    vdiff = __import__("KN1DPy.make_dvr_dvx", fromlist=["VSpace_Differentials"]).VSpace_Differentials(vr, vx)
    distribution = np.array(
        [
            [1.0, -0.5, 2.0],
            [-1.25, 0.75, -0.125],
        ]
    )

    distribution_integration._LEGENDRE_REFERENCE_CACHE.clear()
    original_leggauss = np.polynomial.legendre.leggauss
    call_count = {"count": 0}

    def counted(order):
        call_count["count"] += 1
        return original_leggauss(order)

    monkeypatch.setattr(np.polynomial.legendre, "leggauss", counted)

    first = distribution_integration.PCHIPDistribution(distribution, vr, vx, vdiff)
    first._prepare_x_grid(first.xleft, first.xright)
    first._prepare_x_grid(first.xleft, first.xright)
    second = distribution_integration.PCHIPDistribution(
        2.0 * distribution, vr, vx, vdiff
    )
    second._prepare_x_grid(second.xleft, second.xright)

    assert call_count["count"] == 1


def test_nonnegative_moment_bounds_reuse_pchip_grid_setup(monkeypatch):
    vr = np.array([0.25, 1.0])
    vx = np.array([-1.0, 0.0, 1.0])
    vdiff = __import__(
        "KN1DPy.make_dvr_dvx", fromlist=["VSpace_Differentials"]
    ).VSpace_Differentials(vr, vx)
    original_grid_data = distribution_integration.PCHIPGridData
    call_count = {"count": 0}

    def counted_grid_data(*args, **kwargs):
        call_count["count"] += 1
        return original_grid_data(*args, **kwargs)

    monkeypatch.setattr(
        distribution_integration, "PCHIPGridData", counted_grid_data
    )

    first = distribution_integration.pchip_nonnegative_second_moment_lower_bounds(
        vr, vx, vdiff, axial_mean=0.0
    )
    second = distribution_integration.pchip_nonnegative_second_moment_lower_bounds(
        vr, vx, vdiff, axial_mean=0.0
    )

    assert first == second
    assert call_count["count"] == 1
    assert distribution_integration.gauss_legendre_cache_info() == (4,)


def test_grid_cache_does_not_reuse_across_different_grids():
    first_vr = np.array([0.25, 1.0])
    first_vx = np.array([-1.0, 0.0, 1.0])
    second_vr = np.array([0.5, 1.25])
    second_vx = np.array([-1.5, -0.5, 0.5, 1.5])
    module = __import__("KN1DPy.make_dvr_dvx", fromlist=["VSpace_Differentials"])
    first = module.VSpace_Differentials(first_vr, first_vx)
    second = module.VSpace_Differentials(second_vr, second_vx)

    first_distribution = np.ones((first_vr.size, first_vx.size))
    second_distribution = np.ones((second_vr.size, second_vx.size))

    first_backend = distribution_integration.PCHIPDistribution(
        first_distribution, first_vr, first_vx, first
    )
    second_backend = distribution_integration.PCHIPDistribution(
        second_distribution, second_vr, second_vx, second
    )
    first_backend._prepare_x_grid(first_backend.xleft, first_backend.xright)
    second_backend._prepare_x_grid(second_backend.xleft, second_backend.xright)

    assert first_backend.grid_data is not second_backend.grid_data
    assert first_backend.x_points.size != 0
    assert second_backend.x_points.size != 0


def test_distribution_integration_method_validation():
    assert validate_distribution_integration_method("center") == "center"
    assert validate_distribution_integration_method("pchip") == "pchip"
    with pytest.raises(ValueError, match="Unsupported distribution_integration"):
        validate_distribution_integration_method("linear")
