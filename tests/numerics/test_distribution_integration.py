import numpy as np
import pytest
import KN1DPy.distribution_integration as distribution_integration

from KN1DPy.distribution_integration import (
    integrate_center_distribution,
    _HybridAxialSpline,
    integrate_distribution_moments,
    integrate_half_space_flux,
    integrate_boundary_distribution_moments,
    remap_distribution_pchip,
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


def test_pchip_evaluate_matches_scalar_reconstruction_on_nonuniform_grid():
    vr = np.array([0.2, 0.55, 1.4, 2.1])
    vx = np.array([-2.0, -0.8, 0.1, 1.7])
    module = __import__("KN1DPy.make_dvr_dvx", fromlist=["VSpace_Differentials"])
    vdiff = module.VSpace_Differentials(vr, vx)
    distribution = np.exp(-vr[:, None]**2 - vx[None, :]**2)
    backend = distribution_integration.PCHIPDistribution(distribution, vr, vx, vdiff)

    radial = np.array([0.0, vr[0], 0.37, vr[-1], backend.rface])
    axial = np.array([backend.xleft, vx[0], -0.35, vx[-1], backend.xright])
    actual = backend.evaluate(radial, axial)
    expected = np.array([
        backend.reconstruct(float(r), float(x)) for r, x in zip(radial, axial)
    ])
    np.testing.assert_allclose(actual, expected, rtol=2e-13, atol=2e-14)

    radial_nodes, axial_nodes = np.meshgrid(vr, vx, indexing="ij")
    np.testing.assert_allclose(
        backend.evaluate(radial_nodes, axial_nodes), distribution, rtol=2e-13, atol=2e-14
    )
    assert backend.evaluate(0.3, 0.2).shape == ()


def test_direct_pchip_remap_identity_and_temperature_normalization():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.2, 0.6, 1.25, 2.0])
    vx = np.array([-2.0, -0.7, 0.15, 1.6])
    f = np.exp(-vr[:, None]**2 - vx[None, :]**2)
    vdiff = VSpace_Differentials(vr, vx)
    identity = remap_distribution_pchip(f, vr, vx, vdiff, vr, vx, 3.0, 3.0)
    np.testing.assert_allclose(identity, f, rtol=2e-13, atol=2e-14)

    vr = np.linspace(0.08, 4.8, 45)
    vx = np.linspace(-5.0, 5.0, 81)
    f = np.exp(-vr[:, None]**2 - vx[None, :]**2)
    vdiff = VSpace_Differentials(vr, vx)
    s = np.sqrt(5.0 / 2.0)
    dst_r = np.linspace(0.1, 2.7, 24)
    dst_x = np.linspace(-2.7, 2.7, 27)
    remapped = remap_distribution_pchip(
        f, vr, vx, vdiff, dst_r, dst_x, 2.0, 5.0
    )
    expected = s**3 * np.exp(-(s*dst_r[:, None])**2 - (s*dst_x[None, :])**2)
    np.testing.assert_allclose(remapped, expected, rtol=0.012, atol=2.1e-3)


def test_direct_pchip_remap_matches_shifted_and_smooth_analytic_shapes():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.linspace(0.05, 4.5, 43)
    vx = np.linspace(-5.0, 5.0, 87)
    dst_r = np.linspace(0.12, 2.5, 19)
    dst_x = np.linspace(-2.4, 2.8, 23)
    rr, xx = np.meshgrid(dst_r, dst_x, indexing="ij")
    scale = np.sqrt(1.7 / 0.8)
    vdiff = VSpace_Differentials(vr, vx)

    shifted = np.exp(-vr[:, None]**2 - (vx[None, :] - 0.65)**2)
    shifted_remap = remap_distribution_pchip(
        shifted, vr, vx, vdiff, dst_r, dst_x, 0.8, 1.7
    )
    shifted_exact = scale**3 * np.exp(
        -(scale*rr)**2 - (scale*xx - 0.65)**2
    )
    np.testing.assert_allclose(shifted_remap, shifted_exact, rtol=0.025, atol=2e-3)

    non_maxwellian = (
        np.exp(-0.45*vr[:, None]**2 - 0.28*(vx[None, :] - 0.2)**2)
        * (1.0 + 0.15*np.sin(0.8*vx[None, :]))
    )
    remapped = remap_distribution_pchip(
        non_maxwellian, vr, vx, vdiff, dst_r, dst_x, 0.8, 1.7
    )
    exact = scale**3 * np.exp(
        -0.45*(scale*rr)**2 - 0.28*(scale*xx - 0.2)**2
    ) * (1.0 + 0.15*np.sin(0.8*scale*xx))
    np.testing.assert_allclose(remapped, exact, rtol=0.035, atol=3e-3)


def test_direct_pchip_remap_uses_s_cubed_and_zeros_outside_source_faces():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.25, 0.75, 1.5])
    vx = np.array([-1.0, 0.0, 1.0])
    f = np.full((vr.size, vx.size), 2.0)
    vdiff = VSpace_Differentials(vr, vx)
    result = remap_distribution_pchip(
        f, vr, vx, vdiff,
        np.array([0.0, 0.4, 2.0]), np.array([-2.0, 0.0, 2.0]), 4.0, 9.0,
    )
    np.testing.assert_allclose(result[1, 1], 2.0 * 1.5**3)
    assert result[2, 1] == 0.0
    assert result[1, 0] == 0.0
    assert result[1, 2] == 0.0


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


def test_pchip_full_flux_matches_consistently_partitioned_half_spaces():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.2, 0.65, 1.4])
    vx = np.array([-1.8, -0.2, 0.3, 1.5])
    vdiff = VSpace_Differentials(vr, vx)
    distribution = np.exp(-vr[:, None] ** 2 - vx[None, :] ** 2) * (
        1.0 + 0.15 * vx[None, :]
    )

    full = integrate_distribution_moments(
        distribution, vr, vx, ("axial_flux",), vdiff=vdiff, method="pchip"
    )["axial_flux"]
    incoming = integrate_half_space_flux(
        distribution, vr, vx, positive=True, vdiff=vdiff, method="pchip"
    )
    outgoing = integrate_half_space_flux(
        distribution, vr, vx, positive=False, vdiff=vdiff, method="pchip"
    )
    np.testing.assert_allclose(incoming + outgoing, full, rtol=5e-14, atol=1e-14)


def test_pchip_integral_of_generation_sum_is_not_assumed_additive():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.2, 0.6, 1.3])
    vx = np.array([-1.7, -0.4, 0.35, 1.6])
    vdiff = VSpace_Differentials(vr, vx)
    first = np.exp(-vr[:, None] ** 2 - (vx[None, :] - 0.25) ** 2)
    second = 0.7 * np.exp(-0.8 * vr[:, None] ** 2 - (vx[None, :] + 0.55) ** 2)
    integrate = lambda f: integrate_distribution_moments(  # noqa: E731
        f, vr, vx, ("density",), vdiff=vdiff, method="pchip"
    )["density"]

    summed_reconstruction = integrate(first + second)
    separate_reconstructions = integrate(first) + integrate(second)
    assert abs(summed_reconstruction - separate_reconstructions) > 1e-6


def test_speed_moment_is_available_for_both_integration_methods():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.2, 0.55, 1.2])
    vx = np.array([-1.4, -0.25, 0.45, 1.3])
    distribution = np.exp(-vr[:, None]**2-vx[None, :]**2)
    vdiff = VSpace_Differentials(vr, vx)
    center = integrate_distribution_moments(
        distribution, vr, vx, ("speed",), dvr_vol=vdiff.dvr_vol,
        dvx=vdiff.dvx, method="center",
    )["speed"]
    pchip = integrate_distribution_moments(
        distribution, vr, vx, ("speed",), vdiff=vdiff, method="pchip",
    )["speed"]
    backend = distribution_integration.HybridPCHIPDistribution(
        distribution, vr, vx, vdiff
    )
    radial = np.linspace(0.0, backend.rface, 801)
    axial = np.linspace(backend.xleft, backend.xright, 1601)
    values = backend.evaluate(radial[:, None], axial[None, :])
    integrand = (
        2*np.pi*radial[:, None]
        *np.sqrt(radial[:, None]**2+axial[None, :]**2)
        *values
    )
    high_resolution = np.trapezoid(
        np.trapezoid(integrand, axial, axis=1), radial
    )
    assert np.isfinite(center) and center > 0.0
    np.testing.assert_allclose(pchip, high_resolution, rtol=4.0e-4)


def test_shifted_maxwellian_reuses_precomputed_velocity_differentials():
    from KN1DPy.create_shifted_maxwellian import create_shifted_maxwellian
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.15, 0.45, 0.9, 1.6])
    vx = np.array([-2.0, -1.1, -0.3, 0.4, 1.2, 2.1])
    vdiff = VSpace_Differentials(vr, vx)
    for method in ("center", "pchip"):
        args = (vr, vx, np.array([0.6]), np.array([0.0]), 1, 1, 1.0)
        internal = create_shifted_maxwellian(
            *args, distribution_integration=method
        )
        reused = create_shifted_maxwellian(
            *args, distribution_integration=method, vdiff=vdiff
        )
        np.testing.assert_array_equal(reused, internal)


def test_hybrid_axial_reconstruction_preserves_nodes_scale_and_nonnegative_values():
    x = np.linspace(-4.0, 4.0, 17)
    line = np.exp(-0.5*x*x)
    reconstruction = _HybridAxialSpline(x, line[None, :])
    np.testing.assert_allclose(reconstruction(x)[0], line, rtol=2e-15, atol=0.0)
    assert reconstruction(0.125).shape == (1,)
    points = np.linspace(-4.0, 4.0, 1001)
    values = reconstruction(points)[0]
    assert np.min(values) >= 0.0
    scaled = _HybridAxialSpline(x, (7.25*line)[None, :])
    np.testing.assert_allclose(scaled(points)[0], 7.25*values, rtol=3e-14, atol=1e-15)


def test_hybrid_peak_bounds_match_scalar_roundoff_plateau_classification():
    epsilon = np.finfo(float).eps
    lines = np.array([
        [0.5, 1.0, 1.0 + 24*epsilon, 0.5, 0.2, 0.2],
        [0.5, 1.0, 1.0 + 48*epsilon, 0.5, 0.2, 0.2],
        [0.5, 1.0, 0.5, 0.7, 1.2, 0.2],
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        [1.0, 0.8, 0.6, 0.4, 0.2, 0.1],
    ])
    expected = np.array([
        (_HybridAxialSpline._peak_indices(line)[0],
         _HybridAxialSpline._peak_indices(line)[-1])
        for line in lines
    ])
    actual = _HybridAxialSpline._peak_bounds(lines)
    scaled = _HybridAxialSpline._peak_bounds(lines * 1.0e-12)
    np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(scaled, expected)
    np.testing.assert_array_equal(actual[0], (1, 2))
    np.testing.assert_array_equal(actual[1], (2, 2))


def test_hybrid_axial_nonpositive_line_falls_back_to_ordinary_pchip():
    x = np.linspace(-2.0, 2.0, 9)
    lines = np.array([
        [1.0, 0.7, 0.2, 0.0, -0.1, 0.3, 0.5, 0.2, 0.1],
        [1.0, 0.7, 0.2, 0.0, 0.1, 0.3, 0.5, 0.2, 0.1],
    ])
    points = np.linspace(-2.0, 2.0, 101)
    hybrid = _HybridAxialSpline(x, lines)
    ordinary = distribution_integration.PchipInterpolator(x, lines, axis=1, extrapolate=False)
    np.testing.assert_array_equal(hybrid(points)[0], ordinary(points)[0])


def test_hybrid_keeps_interpeak_and_nonpositive_regions_ordinary_pchip():
    x = np.linspace(-4.0, 4.0, 17)
    positive = np.exp(-0.5*(x-2.0)**2) + 0.8*np.exp(-0.5*(x+2.0)**2)
    signed = positive.copy()
    signed[8] = 0.0
    samples = np.vstack((positive, signed))
    points = np.linspace(-0.7, 0.7, 71)
    hybrid = _HybridAxialSpline(x, samples)
    ordinary = distribution_integration.PchipInterpolator(x, samples, axis=1, extrapolate=False)
    np.testing.assert_array_equal(hybrid(points)[0], ordinary(points)[0])
    np.testing.assert_array_equal(hybrid(points)[1], ordinary(points)[1])


def test_hybrid_paired_evaluation_matches_full_value_and_derivative():
    x = np.linspace(-4.0, 4.0, 17)
    lines = np.vstack((
        np.exp(-0.5*x*x),
        np.exp(-0.5*(x - 0.45)**2) + 0.2*np.exp(-0.5*(x + 1.1)**2),
    ))
    spline = _HybridAxialSpline(x, lines)
    points = np.linspace(-3.7, 3.7, 301)
    line_indices = np.repeat(np.arange(lines.shape[0]), points.size)
    paired_points = np.tile(points, lines.shape[0])
    for nu in (0, 1):
        full = spline(points, nu=nu)
        expected = full[line_indices, np.tile(np.arange(points.size), lines.shape[0])]
        actual = spline.evaluate_pairs(paired_points, line_indices, nu=nu)
        np.testing.assert_allclose(actual, expected, rtol=2e-13, atol=2e-14)


def test_reusable_hybrid_representation_matches_existing_moments_and_integrals():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.18, 0.43, 0.95, 1.72])
    vx = np.array([-2.1, -1.0, -0.24, 0.38, 1.05, 2.35])
    vdiff = VSpace_Differentials(vr, vx)
    rr, xx = np.meshgrid(vr, vx, indexing="ij")
    cases = (
        np.exp(-0.7 * (rr**2 + (xx - 0.3)**2)),
        np.exp(-18.0 * (rr - 0.72)**2 - 24.0 * (xx + 0.17)**2),
        np.exp(-2.0 * (rr - 0.45)**2 - 5.0 * (xx + 0.9)**2)
        + 0.65 * np.exp(-3.0 * (rr - 1.3)**2 - 7.0 * (xx - 1.1)**2),
        np.maximum(0.0, 1.0 - 0.25 * rr + 0.08 * xx),
    )
    moments = (
        "density", "axial_flux", "radial_second", "axial_second",
        "axial_second_centered", "total_random_energy", "axial_energy_flux", "speed",
    )
    maximum_difference = 0.0
    for distribution in cases:
        backend = distribution_integration.HybridPCHIPDistribution(
            distribution, vr, vx, vdiff
        )
        representation = backend.quadrature_representation()
        reference = integrate_distribution_moments(
            distribution, vr, vx, moments, vdiff=vdiff, method="pchip",
            reference_velocity=0.27,
        )
        actual = representation.moments(moments, reference_velocity=0.27)
        for name in moments:
            difference = abs(actual[name] - reference[name])
            maximum_difference = max(maximum_difference, difference)
            assert actual[name] == pytest.approx(reference[name], rel=2e-13, abs=2e-14)

        coefficients = (
            lambda r, x: np.exp(-0.2 * r**2) * (1.0 + 0.15 * x**2),
            lambda r, x: np.hypot(r, x) / (1.0 + 0.3 * (r**2 + x**2)),
        )
        direct_values = backend.evaluate(
            representation.radial_velocity, representation.axial_velocity
        )
        for coefficient in coefficients:
            direct = np.sum(
                representation.weights * direct_values
                * coefficient(representation.radial_velocity, representation.axial_velocity)
            )
            assert representation.integrate(coefficient) == pytest.approx(
                direct, rel=2e-14, abs=2e-14
            )

        kernel = (
            np.sin(0.31 * representation.radial_velocity[None, :]
                   * np.arange(1.0, 4.0)[:, None])
            + np.cos(0.23 * representation.axial_velocity[None, :]
                     + np.arange(1.0, 4.0)[:, None] ** 2)
        )
        expected = np.sum(
            kernel * (representation.weights * direct_values)[None, :], axis=1
        )
        np.testing.assert_allclose(representation.contract(kernel), expected, rtol=2e-14)

        pair_kernel = (
            np.sin(0.11 * representation.radial_velocity[:, None]
                   * representation.axial_velocity[None, :])
            + np.cos(0.07 * representation.axial_velocity[:, None]
                     - representation.radial_velocity[None, :])
        )
        weighted = representation.weighted_values
        direct_pair = weighted @ pair_kernel @ weighted
        assert representation.bilinear(pair_kernel) == pytest.approx(
            direct_pair, rel=2e-14, abs=2e-14
        )

    assert maximum_difference < 2e-13


def test_hybrid_representation_reuses_cached_geometry_across_distributions():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.2, 0.55, 1.15])
    vx = np.array([-1.8, -0.6, 0.25, 1.4])
    vdiff = VSpace_Differentials(vr, vx)
    first_f = np.exp(-vr[:, None] ** 2 - vx[None, :] ** 2)
    second_f = np.exp(-2.0 * vr[:, None] ** 2 - 0.5 * vx[None, :] ** 2)
    first = distribution_integration.HybridPCHIPDistribution(
        first_f, vr, vx, vdiff
    ).quadrature_representation()
    grid = vdiff._pchip_grid_data
    assert grid.geometry_build_count == 1

    second = distribution_integration.HybridPCHIPDistribution(
        second_f, vr, vx, vdiff
    ).quadrature_representation()
    assert grid.geometry_build_count == 1
    assert first.radial_velocity is second.radial_velocity
    assert first.axial_velocity is second.axial_velocity
    assert first.weights is second.weights
    assert first.values is not second.values
    assert not np.array_equal(first.values, second.values)
    assert not first.radial_velocity.flags.writeable
    assert not first.axial_velocity.flags.writeable
    assert not first.weights.flags.writeable

    first_snapshot = first.values.copy()
    first_f *= 4.0
    np.testing.assert_array_equal(first.values, first_snapshot)

    other_vr = np.array([0.25, 0.7, 1.3])
    other_vdiff = VSpace_Differentials(other_vr, vx)
    other = distribution_integration.HybridPCHIPDistribution(
        np.ones((other_vr.size, vx.size)), other_vr, vx, other_vdiff
    ).quadrature_representation()
    assert other.radial_velocity is not first.radial_velocity
    assert other_vdiff._pchip_grid_data.geometry_build_count == 1


def test_hybrid_representation_partial_axial_domains_match_existing_quadrature():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.16, 0.42, 0.91, 1.63])
    vx = np.array([-2.2, -1.1, -0.3, 0.45, 1.2, 2.4])
    vdiff = VSpace_Differentials(vr, vx)
    rr, xx = np.meshgrid(vr, vx, indexing="ij")
    distribution = np.exp(-0.8 * rr**2 - 0.35 * (xx - 0.2)**2)
    domains = (
        (None, None),
        (-1.35, 0.92),
        (-2.05, -0.48),
        (0.18, 2.05),
    )
    moment_names = (
        "density", "axial_flux", "radial_second", "axial_second",
        "total_random_energy", "speed",
    )
    coefficient = lambda r, x: np.exp(-0.12 * r**2) * (1.0 + 0.2 * x**2)
    for left, right in domains:
        backend = distribution_integration.HybridPCHIPDistribution(
            distribution, vr, vx, vdiff
        )
        representation = backend.quadrature_representation(left, right)
        grid = vdiff._pchip_grid_data
        build_count = grid.geometry_build_count
        repeated = distribution_integration.HybridPCHIPDistribution(
            distribution.copy(), vr, vx, vdiff
        ).quadrature_representation(left, right)
        assert grid.geometry_build_count == build_count
        assert repeated.weights is representation.weights
        limits = None if left is None else (left, right)
        expected = integrate_distribution_moments(
            distribution, vr, vx, moment_names, vdiff=vdiff,
            method="pchip", axial_limits=limits, reference_velocity=0.15,
        )
        actual = representation.moments(moment_names, reference_velocity=0.15)
        for name in moment_names:
            assert actual[name] == pytest.approx(expected[name], rel=3e-13, abs=3e-14)

        direct_values = backend.evaluate(
            representation.radial_velocity, representation.axial_velocity
        )
        direct = np.sum(
            representation.weights * direct_values
            * coefficient(representation.radial_velocity, representation.axial_velocity)
        )
        assert representation.integrate(coefficient) == pytest.approx(
            direct, rel=2e-14, abs=2e-14
        )
        assert np.any(representation.radial_velocity < vr[0])
        assert np.any(
            (representation.radial_velocity >= vr[0])
            & (representation.radial_velocity <= vr[-1])
        )
        assert np.any(representation.radial_velocity > vr[-1])
        if left is not None and left < 0 < right:
            assert np.any(representation.axial_velocity < 0)
            assert np.any(representation.axial_velocity > 0)


def test_production_shaped_kernel_contraction_preserves_fortran_node_order():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    for nvr, nvx in ((45, 81), (43, 87)):
        vr = np.linspace(0.05, 5.0, nvr)
        vx = np.linspace(-5.2, 5.2, nvx)
        vdiff = VSpace_Differentials(vr, vx)
        rr, xx = np.meshgrid(vr, vx, indexing="ij")
        distribution = np.exp(-0.35 * rr**2 - 0.22 * (xx - 0.4)**2)
        backend = distribution_integration.HybridPCHIPDistribution(
            distribution, vr, vx, vdiff
        )
        representation = backend.quadrature_representation()
        direct_values = backend.evaluate(
            representation.radial_velocity, representation.axial_velocity
        )
        weighted = representation.weights * direct_values
        ntransport = nvr * nvx
        output = np.empty(ntransport)
        expected_matrix = np.empty((nvr, nvx))
        chunk_size = 9
        for start in range(0, ntransport, chunk_size):
            flat_nodes = np.arange(start, min(start + chunk_size, ntransport))
            node = flat_nodes[:, None]
            kernel = (
                np.sin((node + 1) * representation.radial_velocity[None, :] * 1e-3)
                + np.cos((node + 1) * representation.axial_velocity[None, :] * 2e-3
                         + representation.radial_velocity[None, :] * 3e-3)
            )
            terms = kernel * weighted[None, :]
            direct_chunk = np.sum(terms, axis=1)
            output[start:start + kernel.shape[0]] = direct_chunk
            expected_matrix[flat_nodes % nvr, flat_nodes // nvr] = direct_chunk
            contracted = representation.contract(kernel)
            summation_depth = int(np.ceil(np.log2(terms.shape[1])))
            eps = np.finfo(float).eps
            gamma_depth = (summation_depth * eps) / (1.0 - summation_depth * eps)
            roundoff_bound = 2.0 * gamma_depth * np.sum(np.abs(terms), axis=1)
            assert np.all(np.abs(contracted - direct_chunk) <= roundoff_bound)
        direct_matrix = output.reshape((nvr, nvx), order="F")
        np.testing.assert_allclose(direct_matrix, expected_matrix, rtol=0.0, atol=0.0)


def test_hybrid_representation_is_snapshot_and_reuses_reconstruction(monkeypatch):
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.2, 0.55, 1.15])
    vx = np.array([-1.8, -0.6, 0.25, 1.4])
    vdiff = VSpace_Differentials(vr, vx)
    distribution = np.exp(-vr[:, None] ** 2 - vx[None, :] ** 2)
    backend = distribution_integration.HybridPCHIPDistribution(
        distribution, vr, vx, vdiff
    )
    calls = 0
    original_setup = backend._setup_radial

    def counted_setup():
        nonlocal calls
        calls += 1
        return original_setup()

    monkeypatch.setattr(backend, "_setup_radial", counted_setup)
    representation = backend.quadrature_representation()
    assert calls == 1
    first = representation.integrate(lambda r, x: 1.0 + x**2)
    second = representation.integrate(lambda r, x: r**2 + 0.5 * x)
    assert calls == 1
    distribution *= 3.0
    assert representation.integrate(lambda r, x: 1.0 + x**2) == first
    assert representation.integrate(lambda r, x: r**2 + 0.5 * x) == second
    with pytest.raises(ValueError):
        representation.weighted_values[0] = 0.0


def test_center_moments_remain_the_existing_weighted_sum():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.2, 0.7, 1.4])
    vx = np.array([-1.3, -0.2, 0.6, 1.8])
    vdiff = VSpace_Differentials(vr, vx)
    distribution = np.arange(vr.size * vx.size, dtype=float).reshape(vr.size, vx.size)
    expected = np.sum(vdiff.dvr_vol * (distribution @ vdiff.dvx))
    actual = integrate_distribution_moments(
        distribution, vr, vx, ("density",), dvr_vol=vdiff.dvr_vol,
        dvx=vdiff.dvx, method="center",
    )["density"]
    assert actual == expected


def test_hybrid_reconstruction_is_first_derivative_continuous_at_nodes():
    x = np.linspace(-4.0, 4.0, 17)
    line = np.exp(-0.5*x*x)[None, :]
    spline = _HybridAxialSpline(x, line)
    derivative_at_nodes = spline(x, nu=1)[0]
    step = 1e-7
    left = (spline(x[1:-1])[0] - spline(x[1:-1]-step)[0]) / step
    right = (spline(x[1:-1]+step)[0] - spline(x[1:-1])[0]) / step
    np.testing.assert_allclose(left, derivative_at_nodes[1:-1], rtol=2e-6, atol=2e-7)
    np.testing.assert_allclose(right, derivative_at_nodes[1:-1], rtol=2e-6, atol=2e-7)


def test_factorized_hybrid_product_reuses_geometry_and_integrates_moments():
    from KN1DPy.distribution_integration import (
        HybridPCHIPDistribution,
        HybridQuadratureRepresentation,
        factorized_hybrid_product,
    )
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.5, 1.5, 2.5])
    vx = np.array([-1.5, -0.5, 0.5, 1.5])
    vdiff = VSpace_Differentials(vr, vx)
    radial, axial = np.meshgrid(vr, vx, indexing="ij")
    ion = np.exp(-0.3 * radial**2 - 0.2 * axial**2)
    amplitude = 1.0 + 0.1 * radial + 0.05 * axial**2
    ion_distribution = HybridPCHIPDistribution(ion, vr, vx, vdiff)
    amplitude_distribution = HybridPCHIPDistribution(amplitude, vr, vx, vdiff)
    ion_representation = ion_distribution.quadrature_representation()
    amplitude_representation = amplitude_distribution.quadrature_representation()

    class CountingDistribution:
        def __init__(self, representation):
            self.representation = representation
            self.calls = 0

        def quadrature_representation(self):
            self.calls += 1
            return self.representation

    counted_amplitude = CountingDistribution(amplitude_representation)
    first = factorized_hybrid_product(ion_representation, counted_amplitude)
    second = factorized_hybrid_product(ion_representation, counted_amplitude)
    expected = ion_representation.values * amplitude_representation.values
    np.testing.assert_array_equal(first.values, expected)
    np.testing.assert_allclose(first.integrate(), np.sum(first.weights * expected))
    np.testing.assert_allclose(
        first.integrate(first.axial_velocity),
        np.sum(first.weights * first.axial_velocity * expected),
        atol=1.0e-14,
    )
    np.testing.assert_allclose(
        first.integrate(first.radial_velocity**2 + first.axial_velocity**2),
        np.sum(first.weights * (first.radial_velocity**2 + first.axial_velocity**2) * expected),
    )
    assert np.all(first.values >= 0.0)
    assert first.radial_velocity is ion_representation.radial_velocity
    assert amplitude_representation.radial_velocity is ion_representation.radial_velocity
    assert second.weights is ion_representation.weights
    independent_amplitude = HybridQuadratureRepresentation(
        amplitude_representation.radial_velocity.copy(),
        amplitude_representation.axial_velocity.copy(),
        amplitude_representation.weights.copy(),
        amplitude_representation.values,
    )
    equal_value_geometry_product = factorized_hybrid_product(
        ion_representation, independent_amplitude
    )
    np.testing.assert_array_equal(equal_value_geometry_product.values, expected)
    assert independent_amplitude.radial_velocity is not ion_representation.radial_velocity
    assert counted_amplitude.calls == 2
    assert not first.values.flags.writeable


def test_factorized_hybrid_product_rejects_different_quadrature_geometry():
    from KN1DPy.distribution_integration import (
        HybridPCHIPDistribution,
        factorized_hybrid_product,
    )
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.5, 1.5, 2.5])
    vx = np.array([-1.5, -0.5, 0.5, 1.5])
    first_vdiff = VSpace_Differentials(vr, vx)
    second_vdiff = VSpace_Differentials(vr, vx + 0.1)
    values = np.ones((vr.size, vx.size))
    first = HybridPCHIPDistribution(values, vr, vx, first_vdiff)
    second = HybridPCHIPDistribution(values, vr, vx, second_vdiff)

    with pytest.raises(ValueError, match="identical hybrid quadrature geometry"):
        factorized_hybrid_product(first, second)


def test_boundary_pchip_populations_are_independent_at_zero_velocity():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.15, 0.45, 0.9, 1.5])
    vx = np.array([-2.0, -0.8, -0.25, 0.3, 0.85, 1.8])
    vdiff = VSpace_Differentials(vr, vx)
    incoming = np.exp(-vr[:, None]**2 - (vx[None, :] - 0.75)**2)
    incoming[:, vx <= 0.0] = 0.0
    returning_a = np.exp(-0.7*vr[:, None]**2 - (vx[None, :] + 0.35)**2)
    returning_b = 2.3*np.exp(-1.4*vr[:, None]**2 - (vx[None, :] + 1.1)**2)
    returning_a[:, vx >= 0.0] = 0.0
    returning_b[:, vx >= 0.0] = 0.0
    incoming_b = 1.7*np.exp(-0.5*vr[:, None]**2 - (vx[None, :] - 1.2)**2)
    incoming_b[:, vx <= 0.0] = 0.0
    names = ("density", "axial_flux", "radial_second", "axial_second", "speed")

    moments_a = integrate_boundary_distribution_moments(
        incoming, returning_a, vr, vx, names, vdiff=vdiff, return_components=True
    )
    moments_return_changed = integrate_boundary_distribution_moments(
        incoming, returning_b, vr, vx, names, vdiff=vdiff, return_components=True
    )
    moments_incoming_changed = integrate_boundary_distribution_moments(
        incoming_b, returning_a, vr, vx, names, vdiff=vdiff, return_components=True
    )
    for name in names:
        assert np.isfinite(moments_a["total"][name])
        assert moments_a["incoming"][name] == moments_return_changed["incoming"][name]
        assert moments_a["returning"][name] == moments_incoming_changed["returning"][name]


def test_boundary_pchip_half_space_maxwellian_moments_converge():
    from scipy.special import erf, erfc
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    errors = []
    for width in (0.45, 1.0, 1.8):
        drift = 0.4*width
        positive_axial_integral = width*0.5*np.sqrt(np.pi)*(1.0 + erf(drift/width))
        positive_flux_integral = (
            0.5*width**2*np.exp(-(drift/width)**2)
            + drift*positive_axial_integral
        )
        negative_axial_integral = width*0.5*np.sqrt(np.pi)*erfc(drift/width)
        negative_flux_integral = (
            drift*negative_axial_integral
            - 0.5*width**2*np.exp(-(drift/width)**2)
        )
        width_errors = []
        for radial_count in (17, 33, 65):
            vr = np.linspace(0.08, 5.0, radial_count)
            vx = np.linspace(-6.0*width, 6.0*width, 2*radial_count + 1)
            vdiff = VSpace_Differentials(vr, vx)
            parent = np.exp(
                -vr[:, None]**2 - ((vx[None, :] - drift)/width)**2
            )
            returning = parent.copy()
            returning[:, vx >= 0.0] = 0.0
            incoming = integrate_boundary_distribution_moments(
                parent, np.zeros_like(parent), vr, vx, ("density", "axial_flux"),
                vdiff=vdiff, incoming_full_distribution=parent,
            )
            outgoing = integrate_boundary_distribution_moments(
                np.zeros_like(parent), returning, vr, vx, ("density", "axial_flux"),
                vdiff=vdiff,
            )
            width_errors.append((
                abs(incoming["density"]/(np.pi*positive_axial_integral) - 1.0),
                abs(incoming["axial_flux"]/(np.pi*positive_flux_integral) - 1.0),
                abs(outgoing["density"]/(np.pi*negative_axial_integral) - 1.0),
                abs(outgoing["axial_flux"]/(np.pi*negative_flux_integral) - 1.0),
            ))
        assert all(width_errors[-1][i] < width_errors[0][i] for i in range(4))
        assert max(width_errors[-1]) < 2e-3
        errors.append(width_errors[-1])
    assert np.all(np.isfinite(errors))


def test_parent_free_pchip_normalization_uses_one_sided_evaluation():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials
    from KN1DPy.distribution_integration import normalize_incoming_boundary

    vr = np.array([0.10, 0.22, 0.41, 0.69, 1.08, 1.60, 2.30, 3.20])
    vx = np.array([-4.0, -2.3, -1.2, -0.45, 0.35, 1.10, 2.20, 3.70])
    vdiff = VSpace_Differentials(vr, vx)
    vth = 2.3
    target_flux = 7.5

    for drift, width in ((-0.6, 0.45), (0.15, 0.75), (0.65, 1.25)):
        parent = np.exp(-0.4 * vr[:, None] ** 2 - ((vx[None, :] - drift) / width) ** 2)
        supplied = np.zeros_like(parent)
        supplied[:, vx > 0.0] = parent[:, vx > 0.0]
        normalized, scale, density, evaluated_flux = normalize_incoming_boundary(
            supplied, vr, vx, vdiff, target_flux, method="pchip", vth=vth,
        )
        independent = integrate_boundary_distribution_moments(
            normalized, np.zeros_like(normalized), vr, vx,
            ("density", "axial_flux"), vdiff=vdiff,
        )
        assert scale > 0.0
        assert density == pytest.approx(independent["density"], rel=2e-14)
        assert evaluated_flux == pytest.approx(vth * independent["axial_flux"], rel=2e-14)
        assert evaluated_flux == pytest.approx(target_flux, rel=3e-14)
        assert np.all(normalized[:, vx <= 0.0] == 0.0)


def test_boundary_normalization_and_incoming_evaluation_share_parent_representation():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials
    from KN1DPy.distribution_integration import normalize_incoming_boundary

    vr = np.linspace(0.1, 3.0, 17)
    vx = np.linspace(-4.0, 4.0, 33)
    vdiff = VSpace_Differentials(vr, vx)
    parent = np.exp(-vr[:, None]**2 - (vx[None, :] - 0.35)**2)
    supplied = np.zeros_like(parent)
    supplied[:, vx > 0.0] = parent[:, vx > 0.0]
    target_flux = 7.5
    vth = 2.3
    normalized, scale, _, _ = normalize_incoming_boundary(
        supplied, vr, vx, vdiff, target_flux, method="pchip",
        full_distribution=parent, vth=vth,
    )
    evaluated = integrate_boundary_distribution_moments(
        normalized, np.zeros_like(normalized), vr, vx, ("axial_flux",),
        vdiff=vdiff, incoming_full_distribution=parent*scale,
    )["axial_flux"]*vth
    np.testing.assert_allclose(evaluated, target_flux, rtol=5e-14, atol=1e-13)


def test_boundary_pchip_handles_empty_populations_without_cross_filling():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.2, 0.5, 1.0])
    vx = np.array([-1.4, -0.3, 0.0, 0.4, 1.2])
    vdiff = VSpace_Differentials(vr, vx)
    zeros = np.zeros((vr.size, vx.size))
    moments = integrate_boundary_distribution_moments(
        zeros, zeros, vr, vx, ("density", "axial_flux", "radial_second"),
        vdiff=vdiff, return_components=True,
    )
    assert all(value == 0.0 for component in moments.values() for value in component.values())

    returning = np.zeros_like(zeros)
    returning[:, vx < 0.0] = 1.0
    moments = integrate_boundary_distribution_moments(
        zeros, returning, vr, vx, ("density", "axial_flux"),
        vdiff=vdiff, return_components=True,
    )
    assert moments["incoming"]["density"] == 0.0
    assert moments["incoming"]["axial_flux"] == 0.0
    assert moments["returning"]["density"] > 0.0
    assert moments["returning"]["axial_flux"] < 0.0


def test_boundary_one_sided_reconstruction_stays_nonnegative():
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    vr = np.array([0.1, 0.3, 0.65, 1.0, 1.5])
    vx = np.linspace(-2.5, 2.5, 11)
    vdiff = VSpace_Differentials(vr, vx)
    returning = np.exp(-0.8*vr[:, None]**2 - (vx[None, :] + 0.55)**2)
    indices = np.flatnonzero(vx < 0.0)
    side_vdiff = distribution_integration._BoundaryHalfSpaceDifferentials(
        vdiff, indices, False
    )
    reconstruction = distribution_integration.HybridPCHIPDistribution(
        returning[:, indices], vr, vx[indices], side_vdiff
    )
    sample_x = np.linspace(side_vdiff.vx_left_bound[0], 0.0, 101)
    sample_r = np.full_like(sample_x, 0.5)
    assert np.min(reconstruction.evaluate(sample_r, sample_x)) >= 0.0
