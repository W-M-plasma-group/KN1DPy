import numpy as np
import pytest
import KN1DPy.distribution_integration as distribution_integration

from KN1DPy.distribution_integration import (
    integrate_center_distribution,
    _HybridAxialSpline,
    integrate_distribution_moments,
    integrate_half_space_flux,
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
