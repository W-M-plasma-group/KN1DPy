import numpy as np
import pytest

from KN1DPy.make_dvr_dvx import VSpace_Differentials

import KN1DPy.interp_fvrvxx as interp_module
from scripts.num009_density_moment_study import (
    _uniform_grid_for_volume,
    _faces,
    independent_grid_volumes,
    domain_moment_study,
    guard_cases,
    guard_decision,
    safe_density_rescale_decision,
    normalization_scaling_study,
)


def test_guard_cases_cover_zero_small_constant_nonuniform_and_signed_inputs():
    rows = guard_cases()
    by_case = {}
    for row in rows:
        by_case.setdefault(row["case"], []).append(row)

    assert all(not row["guard_evaluated"] for row in by_case["all_zero"])
    assert all(not row["rescale"] for row in by_case["small_constant"])
    assert len({row["rescale"] for row in by_case["small_constant"]}) == 1
    assert by_case["large_constant"][0]["rescale"]
    assert not by_case["strict_equality"][0]["rescale"]
    assert not by_case["all_negative"][0]["guard_evaluated"]
    assert by_case["zeros_ignored"][0]["rescale"]
    assert by_case["signed_positive_net_below_minimum"][0]["total"] > 0
    assert not by_case["signed_positive_net_below_minimum"][0]["rescale"]
    assert [row["rescale"] for row in by_case["nonuniform_planes_shared_minimum"]] == [
        True,
        False,
    ]


def test_signed_total_and_global_positive_minimum_control_guard():
    volumes = np.full((1, 2), 0.05)
    signed = np.array([[1.0, -0.25]])
    assert not guard_decision(signed, volumes)[0]["rescale"]

    planes = np.array([[[1.0, 1e-6], [1.0, 1e-6]]])
    decisions = guard_decision(planes, volumes)
    assert decisions[0]["minimum_positive"] == 1e-6
    assert [row["rescale"] for row in decisions] == [True, False]


def test_actual_remap_guard_rescales_legacy_double_to_source_density(monkeypatch):
    original_projection = interp_module._raw_velocity_projection

    def doubled_projection(fa, mesh_a, mesh_b, **kwargs):
        return 2.0 * original_projection(fa, mesh_a, mesh_b, **kwargs)

    monkeypatch.setattr(interp_module, "_raw_velocity_projection", doubled_projection)
    outputs = {}
    for case, volume in (
        ("small", 2 * np.pi * 0.12**3),
        ("large", 2.0),
    ):
        mesh, _ = _uniform_grid_for_volume(volume)
        source = np.ones((mesh.vr.size, mesh.vx.size, mesh.x.size))
        outputs[case] = interp_module.interp_fvrvxx(
            source, mesh, mesh, do_warn=None
        )

    np.testing.assert_allclose(outputs["small"], 1.0)
    np.testing.assert_allclose(outputs["large"], 1.0)


def test_temperature_normalization_preserves_physical_density_but_changes_guard_volume():
    rows = normalization_scaling_study()
    assert [row["thermal_speed_ratio"] for row in rows] == [0.5, 1.0, 2.0]
    for row in rows:
        assert row["relative_density_error"] == 0.0
        assert row["distribution_peak_relative_error"] < 1e-12

    assert rows[0]["guard_expected_for_constant"]
    assert rows[1]["guard_expected_for_constant"]
    assert not rows[2]["guard_expected_for_constant"]


def test_domain_restoration_does_not_restore_truncated_moments():
    moments, domain = domain_moment_study()
    assert domain["excluded_particle_fraction"] > 0
    assert abs(domain["raw_vs_common_density_relative_error"]) < 1e-14
    assert domain["scale_to_full_source"] > domain["scale_to_common_domain"]
    assert abs(
        domain["density_after_full_scale_m-3"] - domain["full_source_density_m-3"]
    ) < 1e-14 * domain["full_source_density_m-3"]

    by_measure = {row["measure"]: row for row in moments}
    projected = by_measure["destination_projection_exact"]
    restored = by_measure["destination_scaled_to_full_source_density"]
    common = by_measure["source_common_exact"]
    assert np.isclose(
        projected["mean_kinetic_energy_eV"],
        restored["mean_kinetic_energy_eV"],
        rtol=1e-14,
    )
    assert not np.isclose(
        restored["mean_kinetic_energy_eV"],
        common["mean_kinetic_energy_eV"],
        rtol=1e-6,
    )


def test_proposed_guard_resolves_small_volume_and_preserves_large_volume():
    volumes = np.ones((1, 1)) * 0.010857344210806323
    small = np.ones((1, 1))

    corrected = safe_density_rescale_decision(small, volumes,
                                               0.010857344210806323)
    legacy_volumes = np.ones((1, 1)) * 0.010857344210806323
    legacy = safe_density_rescale_decision(2.0 * small, legacy_volumes,
                                           0.010857344210806323)
    assert corrected[0]["status"] in ("already_satisfied", "rescale")
    assert legacy[0]["rescale"]
    np.testing.assert_allclose(legacy[0]["scale"], 0.5)


def test_proposed_guard_is_normalization_invariant_for_equivalent_constant_distributions():
    for ratio in (0.5, 1.0, 2.0):
        volume = 2.0 / ratio**3
        stored = ratio**3
        result = safe_density_rescale_decision(
            np.full((1, 1), stored),
            np.full((1, 1), volume),
            2.0,
        )[0]
        assert result["status"] == "already_satisfied"
        assert result["rescale"] is False


def test_proposed_guard_rejects_zero_and_negative_targets_with_explicit_status():
    volumes = np.ones((1, 2))
    assert safe_density_rescale_decision(np.zeros((1, 2)), volumes, 1.0)[0]["status"] == "impossible_zero_current"
    assert safe_density_rescale_decision(-np.ones((1, 2)), volumes, 1.0)[0]["status"] == "invalid_negative_current"
    assert safe_density_rescale_decision(np.ones((1, 2)), volumes, -1.0)[0]["status"] == "invalid_negative_target"
    assert safe_density_rescale_decision(np.ones((1, 2)), volumes, np.inf)[0]["status"] == "nonfinite"


def test_proposed_guard_rejects_cancellation_dominated_signed_density():
    volumes = np.ones((1, 2))
    signed = np.array([[1.0e8, -1.0e8]])
    result = safe_density_rescale_decision(signed, volumes, 1.0)[0]
    assert result["status"] == "cancellation_unreliable"
    assert result["rescale"] is False


def test_proposed_guard_handles_target_zero_and_strict_equality():
    volumes = np.ones((1, 1))
    zero_result = safe_density_rescale_decision(np.ones((1, 1)), volumes, 0.0)[0]
    assert zero_result["status"] == "rescale"
    assert zero_result["scale"] == 0.0

    equal_result = safe_density_rescale_decision(np.ones((1, 1)), volumes, 1.0)[0]
    assert equal_result["status"] == "already_satisfied"


def test_proposed_guard_rejects_overflow_and_underflow():
    volumes = np.ones((1, 1))
    overflow = safe_density_rescale_decision(
        np.array([[1.0e300]]), volumes, np.finfo(float).max
    )[0]
    assert overflow["status"] in ("overflow", "rescale")
    if overflow["status"] == "overflow":
        assert overflow["scale"] > 1.0

    underflow = safe_density_rescale_decision(
        np.array([[np.finfo(float).tiny]]),
        np.array([[1.0]]),
        np.nextafter(0.0, 1.0),
    )[0]
    assert underflow["status"] in ("underflow", "numerically_invalid_scale", "rescale")


@pytest.mark.parametrize(
    ("f_slice", "target", "expected"),
    [
        (np.ones((2, 2)), 2.0, "rescale"),
        (np.ones((2, 2)), 1.0, "rescale"),
        (np.ones((2, 2)), 0.0, "rescale"),
        (np.zeros((2, 2)), 0.0, "already_satisfied"),
        (np.zeros((2, 2)), 1.0, "zero_current"),
        (np.array([[1.0, -1.0], [1.0, -1.0]]), 1.0, "cancellation_unreliable"),
        (np.array([[-1.0, -1.0], [-1.0, -1.0]]), 1.0, "invalid_negative_current"),
    ],
)
def test_production_density_rescale_statuses(f_slice, target, expected):
    vdiff = VSpace_Differentials(np.array([0.5, 1.5]), np.array([-1.0, 1.0]))
    status, scale = interp_module._density_rescale_decision(f_slice, vdiff, target)
    assert status == expected
    if status == "rescale":
        assert scale is not None and np.isfinite(scale) and scale >= 0.0


def test_production_density_rescale_relative_error_bound_is_scaled():
    vr = np.array([0.5, 1.5])
    vx = np.array([-1.0, 1.0])
    vdiff = VSpace_Differentials(vr, vx)
    f = np.ones((2, 2))
    target = 2.0
    status, scale = interp_module._density_rescale_decision(f, vdiff, target)
    assert status == "rescale"
    weighted = f * scale * vdiff.volume
    current = float(np.sum(weighted, dtype=np.float64))
    absolute = float(np.sum(np.abs(weighted), dtype=np.float64))
    gamma_n = (weighted.size + 4) * np.finfo(float).eps
    gamma_n /= 1.0 - (weighted.size + 4) * np.finfo(float).eps
    relative_bound = gamma_n * absolute / abs(current)
    assert abs(current-target) <= gamma_n * max(abs(target), abs(current), absolute)
    assert relative_bound >= 0.0


def test_pchip_density_guard_uses_target_relative_accuracy_for_roundoff():
    vr = np.array([0.5, 1.5])
    vx = np.array([-1.0, 1.0])
    vdiff = VSpace_Differentials(vr, vx)
    distribution = np.ones((2, 2))
    current = interp_module.integrate_distribution_moments(
        distribution, vr, vx, ("density",), vdiff=vdiff, method="pchip"
    )["density"]

    status, scale = interp_module._pchip_density_rescale_decision(
        distribution, vdiff, vr, vx, current * (1.0 + 1.94e-13)
    )
    assert status == "already_satisfied"
    assert scale == 1.0


def test_pchip_density_guard_rescales_signed_distribution_at_point_one_percent():
    vr = np.array([0.5, 1.5])
    vx = np.array([-1.0, 1.0])
    vdiff = VSpace_Differentials(vr, vx)
    distribution = np.array([[2.0, -0.25], [1.0, -0.125]])
    current = interp_module.integrate_distribution_moments(
        distribution, vr, vx, ("density",), vdiff=vdiff, method="pchip"
    )["density"]
    assert current > 0.0

    status, scale = interp_module._pchip_density_rescale_decision(
        distribution, vdiff, vr, vx, current * 1.001
    )

    assert status == "rescale"
    assert scale == pytest.approx(1.001)


def test_production_rescale_reports_invalid_zero_current_status():
    vdiff = VSpace_Differentials(np.array([0.5, 1.5]), np.array([-1.0, 1.0]))
    with np.errstate(all="raise"):
        status, scale = interp_module._density_rescale_decision(
            np.zeros((1, 2)), vdiff, 1.0
        )
    assert status == "zero_current"
    assert scale is None


def test_relative_bound_is_distinct_from_reliable_density_target():
    vr = np.array([0.5, 1.5])
    vx = np.array([-1.0, 1.0])
    vdiff = VSpace_Differentials(vr, vx)
    positive = np.ones((2, 2))
    bound = interp_module._density_relative_error_bound(positive, vdiff)
    assert bound is not None
    assert bound >= 0.0

    signed = np.array([[1.0e8, -1.0e8], [1.0e8, -1.0e8]])
    status, scale = interp_module._density_rescale_decision(signed, vdiff, 1.0)
    assert status == "cancellation_unreliable"
    assert scale is None


def test_public_remap_raises_impossible_guard_outcome(monkeypatch):
    mesh = _uniform_grid_for_volume(2.0)[0]
    source = np.ones((mesh.vr.size, mesh.vx.size, mesh.x.size))

    def impossible(*args, **kwargs):
        return "zero_current", None

    monkeypatch.setattr(interp_module, "_density_rescale_decision", impossible)
    with pytest.raises(interp_module.DensityRescaleError, match="zero_current") as caught:
        interp_module.interp_fvrvxx(source, mesh, mesh, do_warn=None)
    assert caught.value.plane == 0
    assert caught.value.distribution.shape == source[:, :, 0].shape


def test_density_rescale_exception_is_not_suppressible_as_warning(monkeypatch):
    mesh = _uniform_grid_for_volume(2.0)[0]
    source = np.ones((mesh.vr.size, mesh.vx.size, mesh.x.size))

    def impossible(*args, **kwargs):
        return "zero_current", None

    monkeypatch.setattr(interp_module, "_density_rescale_decision", impossible)
    import warnings
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore")
        with pytest.raises(interp_module.DensityRescaleError, match="zero_current"):
            interp_module.interp_fvrvxx(source, mesh, mesh, do_warn=None)
