"""NUM-009 density guard, moment, truncation, and feasibility study.

The study uses NUM-008's retained physical-face geometry and NUM-020's saved
feasibility counts. Its new synthetic remap is deliberately small; it does not
run coupled KN1DPy simulations or change production behavior.

Run from the repository root with ``python -m scripts.num009_density_moment_study``.
"""

import csv
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from KN1DPy.common.constants import H_MASS, Q
from KN1DPy.interp_fvrvxx import interp_fvrvxx
from scripts.num008_geometry import SMALL, SOURCE, VTH_A


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "Results" / "num009_density_moment_study"
FEASIBILITY_EVIDENCE = (
    ROOT / "Results" / "num020_grid_feasibility" / "comparison" / "remap_counts.csv"
)
NUM008_PATH_EVIDENCE = ROOT / "Results" / "num008_overlap" / "compensation_paths.json"
NUM008_COMPENSATION_EVIDENCE = (
    ROOT / "Results" / "num008_overlap" / "compensation_paths.json"
)


def _faces(centres, radial=False):
    centres = np.asarray(centres, dtype=float)
    if centres.ndim != 1 or centres.size < 2 or np.any(np.diff(centres) <= 0):
        raise ValueError("velocity centers must be a strictly increasing 1-D array")
    midpoints = 0.5 * (centres[:-1] + centres[1:])
    if radial:
        return np.concatenate(([0.0], midpoints, [centres[-1] + 0.5 * (centres[-1] - centres[-2])]))
    return np.concatenate((
        [centres[0] - 0.5 * (centres[1] - centres[0])],
        midpoints,
        [centres[-1] + 0.5 * (centres[-1] - centres[-2])],
    ))


def independent_grid_volumes(vr, vx):
    """Build cylindrical cell volumes directly from center-derived faces."""
    radial_faces = _faces(vr, radial=True)
    axial_faces = _faces(vx)
    radial_volume = np.pi * (radial_faces[1:] ** 2 - radial_faces[:-1] ** 2)
    return radial_volume[:, None] * np.diff(axial_faces)[None, :]


def guard_decision(distribution, cell_volumes):
    """Mirror only the documented scalar guard, using a global positive minimum."""
    values = np.asarray(distribution, dtype=float)
    volumes = np.asarray(cell_volumes, dtype=float)
    if values.ndim == 2:
        totals = np.asarray([np.sum(values * volumes)])
    elif values.ndim == 3:
        totals = np.sum(values * volumes[:, :, None], axis=(0, 1))
    else:
        raise ValueError("distribution must have velocity axes and optionally x")
    positive = values[values > 0]
    minimum = float(np.min(positive)) if positive.size else None
    return [
        {
            "plane": plane,
            "total": float(total),
            "minimum_positive": minimum,
            "positive_cells_global": int(positive.size),
            "zero_cells_global": int(np.count_nonzero(values == 0)),
            "negative_cells_global": int(np.count_nonzero(values < 0)),
            "guard_evaluated": bool(positive.size),
            "rescale": bool(positive.size and total > minimum),
        }
        for plane, total in enumerate(totals)
    ]


def safe_density_rescale_decision(distribution, cell_volumes, target_density):
    """Recommend a uniform density rescale without changing the requested target.

    The numerical reliability test uses floating-point accumulation error only:
    a signed density is unreliable when its magnitude is at the same scale as
    the sum of absolute weighted-cell contributions.  It does not impose a
    physical distribution-distortion budget.
    """
    values = np.asarray(distribution, dtype=float)
    volumes = np.asarray(cell_volumes, dtype=float)
    target = float(target_density)

    if values.ndim == 2:
        weighted_terms = values * volumes
    elif values.ndim == 3:
        if values.shape[:2] != volumes.shape:
            raise ValueError("distribution and velocity-volume axes disagree")
        weighted_terms = values * volumes[:, :, None]
    else:
        raise ValueError("distribution must have velocity axes and optionally x")

    if not np.all(np.isfinite(values)) or not np.isfinite(target):
        if values.ndim == 2:
            count = 1
        else:
            count = values.shape[2]
        return [{
            "plane": plane,
            "status": "nonfinite",
            "rescale": False,
            "scale": None,
            "current_density": None,
            "target_density": target,
        } for plane in range(count)]
    if target < 0.0:
        if values.ndim == 2:
            count = 1
        else:
            count = values.shape[2]
        return [{
            "plane": plane,
            "status": "invalid_negative_target",
            "rescale": False,
            "scale": None,
            "current_density": None,
            "target_density": target,
        } for plane in range(count)]

    if values.ndim == 2:
        totals = np.asarray([np.sum(weighted_terms, dtype=np.float64)])
    else:
        totals = np.sum(weighted_terms, axis=(0, 1), dtype=np.float64)

    term_count = int(weighted_terms.size)
    eps = np.finfo(np.float64).eps
    operation_count = term_count + 4
    gamma = operation_count * eps / (1.0 - operation_count * eps)

    decisions = []
    for plane, current in enumerate(totals):
        current = float(current)
        if values.ndim == 2:
            plane_weighted = weighted_terms
        else:
            plane_weighted = weighted_terms[:, :, plane]
        absolute_sum = float(np.sum(np.abs(plane_weighted), dtype=np.float64))
        if not np.isfinite(current) or not np.isfinite(absolute_sum):
            decisions.append({
                "plane": plane,
                "status": "nonfinite",
                "rescale": False,
                "scale": None,
                "current_density": current,
                "target_density": target,
            })
            continue

        if target == 0.0:
            if absolute_sum > 0.0 and abs(current) <= gamma * absolute_sum:
                decisions.append({
                    "plane": plane,
                    "status": "cancellation_unreliable",
                    "rescale": False,
                    "scale": None,
                    "current_density": current,
                    "target_density": target,
                })
                continue
            if absolute_sum > 0.0 and abs(current) <= gamma * absolute_sum:
                decisions.append({
                    "plane": plane,
                    "status": "cancellation_unreliable",
                    "rescale": False,
                    "scale": None,
                    "current_density": current,
                    "target_density": target,
                })
                continue
            if absolute_sum > 0.0 and abs(current) <= gamma * absolute_sum:
                decisions.append({
                    "plane": plane,
                    "status": "cancellation_unreliable",
                    "rescale": False,
                    "scale": None,
                    "current_density": current,
                    "target_density": target,
                })
                continue
            if current == 0.0:
                decisions.append({
                    "plane": plane,
                    "status": "already_satisfied",
                    "rescale": False,
                    "scale": 0.0,
                    "current_density": current,
                    "target_density": target,
                })
                continue
            if not np.isfinite(absolute_sum) or abs(current) <= gamma * absolute_sum:
                decisions.append({
                    "plane": plane,
                    "status": "cancellation_unreliable",
                    "rescale": False,
                    "scale": None,
                    "current_density": current,
                    "target_density": target,
                })
                continue
            if current < 0.0:
                decisions.append({
                    "plane": plane,
                    "status": "invalid_negative_current",
                    "rescale": False,
                    "scale": None,
                    "current_density": current,
                    "target_density": target,
                })
                continue
            decisions.append({
                "plane": plane,
                "status": "rescale",
                "rescale": True,
                "scale": 0.0,
                "current_density": current,
                "target_density": target,
            })
            continue

        if absolute_sum > 0.0 and abs(current) <= gamma * absolute_sum:
            decisions.append({
                "plane": plane,
                "status": "cancellation_unreliable",
                "rescale": False,
                "scale": None,
                "current_density": current,
                "target_density": target,
            })
            continue
        if current == 0.0:
            decisions.append({
                "plane": plane,
                "status": "impossible_zero_current",
                "rescale": False,
                "scale": None,
                "current_density": current,
                "target_density": target,
            })
            continue
        if current < 0.0:
            decisions.append({
                "plane": plane,
                "status": "invalid_negative_current",
                "rescale": False,
                "scale": None,
                "current_density": current,
                "target_density": target,
            })
            continue
        if abs(current) <= gamma * absolute_sum:
            decisions.append({
                "plane": plane,
                "status": "cancellation_unreliable",
                "rescale": False,
                "scale": None,
                "current_density": current,
                "target_density": target,
            })
            continue

        tolerance = gamma * max(abs(target), abs(current), absolute_sum)
        if abs(target - current) <= tolerance:
            decisions.append({
                "plane": plane,
                "status": "already_satisfied",
                "rescale": False,
                "scale": 1.0,
                "current_density": current,
                "target_density": target,
            })
            continue

        scale = target / current
        if not np.isfinite(scale) or scale <= 0.0:
            decisions.append({
                "plane": plane,
                "status": "numerically_invalid_scale",
                "rescale": False,
                "scale": float(scale),
                "current_density": current,
                "target_density": target,
            })
            continue
        rescaled = values[:, :, plane] * scale if values.ndim == 3 else values * scale
        if not np.all(np.isfinite(rescaled)):
            decisions.append({
                "plane": plane,
                "status": "overflow",
                "rescale": False,
                "scale": float(scale),
                "current_density": current,
                "target_density": target,
            })
            continue
        if np.any((values != 0.0) & (rescaled == 0.0)):
            decisions.append({
                "plane": plane,
                "status": "underflow",
                "rescale": False,
                "scale": float(scale),
                "current_density": current,
                "target_density": target,
            })
            continue
        decisions.append({
            "plane": plane,
            "status": "rescale",
            "rescale": True,
            "scale": float(scale),
            "current_density": current,
            "target_density": target,
        })
    return decisions


def _uniform_centres(limit):
    vr = (np.arange(4, dtype=float) + 0.5) * limit / 4
    vx = (np.arange(8, dtype=float) - 8 / 2 + 0.5) * limit / 4
    return vr, vx


def _uniform_grid_for_volume(volume, tnorm=1.0):
    limit = (volume / (2 * np.pi)) ** (1 / 3)
    vr, vx = _uniform_centres(limit)
    mesh = SimpleNamespace(vr=vr, vx=vx, x=np.array([0.0, 0.5, 1.0]), Tnorm=tnorm)
    return mesh, independent_grid_volumes(vr, vx)


def guard_cases():
    rows = []

    def record(name, values, volumes, normalized_volume, amplitude=None):
        for result in guard_decision(values, volumes):
            rows.append({
                "case": name,
                "plane": result["plane"],
                "amplitude": amplitude,
                "normalized_volume": normalized_volume,
                "total": result["total"],
                "minimum_positive": result["minimum_positive"],
                "positive_cells_global": result["positive_cells_global"],
                "zero_cells_global": result["zero_cells_global"],
                "negative_cells_global": result["negative_cells_global"],
                "guard_evaluated": result["guard_evaluated"],
                "rescale": result["rescale"],
            })

    _, small_volumes = _uniform_grid_for_volume(2 * np.pi * 0.12**3)
    small_volume = float(np.sum(small_volumes))
    for amplitude in (1e-12, 1.0, 1e12):
        record(
            "small_constant",
            np.full(small_volumes.shape, amplitude),
            small_volumes,
            small_volume,
            amplitude,
        )

    large_mesh, large_volumes = _uniform_grid_for_volume(2.0)
    large_volume = float(np.sum(large_volumes))
    record("large_constant", np.ones(large_volumes.shape), large_volumes, large_volume, 1.0)

    record("strict_equality", np.ones((1, 1)), np.ones((1, 1)), 1.0, 1.0)
    record("all_zero", np.zeros(small_volumes.shape), small_volumes, small_volume, 0.0)
    record("all_negative", -np.ones(small_volumes.shape), small_volumes, small_volume, -1.0)

    zero_and_positive = np.ones(large_volumes.shape)
    zero_and_positive[0, :] = 0.0
    record("zeros_ignored", zero_and_positive, large_volumes, large_volume, 1.0)

    signed = -np.ones(large_volumes.shape)
    first_cell_volume = large_volumes[0, 0]
    signed[0, 0] = (0.5 + large_volume - first_cell_volume) / first_cell_volume
    record("signed_positive_net_below_minimum", signed, large_volumes, large_volume)

    spatially_nonuniform = np.ones(small_volumes.shape + (2,))
    spatially_nonuniform[:, :, 1] = 1e-6
    record(
        "nonuniform_planes_shared_minimum",
        spatially_nonuniform,
        small_volumes,
        small_volume,
    )
    return rows


def _bounds_intersection(a, b):
    return (
        max(a[0], b[0]),
        min(a[1], b[1]),
        max(a[2], b[2]),
        min(a[3], b[3]),
    )


def _cell_moment_integrals(bounds, center=None):
    r0, r1, x0, x1 = bounds
    if r1 <= r0 or x1 <= x0:
        return np.zeros(3)
    volume = np.pi * (r1 - r0) * (r1 + r0) * (x1 - x0)
    if center is None:
        mean_vx = 0.5 * (x0 + x1)
        mean_speed_squared = (
            0.5 * (r0**2 + r1**2)
            + (x0**2 + x0 * x1 + x1**2) / 3
        )
    else:
        vr, vx = center
        mean_vx = vx
        mean_speed_squared = vr**2 + vx**2
    return volume * np.array([1.0, mean_vx, mean_speed_squared])


def independent_moments(grid, physical_distribution, domain=None, discrete=False):
    """Integrate density, axial first moment, and energy from explicit faces."""
    result = np.zeros(3)
    for i, (r0, r1) in enumerate(zip(grid.rf[:-1], grid.rf[1:])):
        for j, (x0, x1) in enumerate(zip(grid.zf[:-1], grid.zf[1:])):
            bounds = (r0, r1, x0, x1)
            if domain is not None:
                bounds = _bounds_intersection(bounds, domain)
            center = (grid.r[i], grid.z[j]) if discrete else None
            result += (
                _cell_moment_integrals(bounds, center)
                * physical_distribution[i, j]
            )
    density, axial_first, speed_squared = result
    return {
        "density_m-3": float(density),
        "axial_first_m-2_s-1": float(axial_first),
        "momentum_kg_m-2_s-1": float(H_MASS * axial_first),
        "kinetic_energy_J_m-3": float(0.5 * H_MASS * speed_squared),
        "mean_axial_velocity_m_s": float(axial_first / density) if density else None,
        "mean_kinetic_energy_eV": (
            float(0.5 * H_MASS * speed_squared / density / Q) if density else None
        ),
    }


def _explicit_face_projection(source, destination, distribution):
    """Cell-average projection using only explicit source/destination faces."""
    projected = np.zeros((len(destination.rf) - 1, len(destination.zf) - 1))
    for i, (r0, r1) in enumerate(zip(destination.rf[:-1], destination.rf[1:])):
        for j, (x0, x1) in enumerate(zip(destination.zf[:-1], destination.zf[1:])):
            target = (r0, r1, x0, x1)
            target_volume = _cell_moment_integrals(target)[0]
            particle_content = 0.0
            for k, (ra0, ra1) in enumerate(zip(source.rf[:-1], source.rf[1:])):
                for ell, (xa0, xa1) in enumerate(zip(source.zf[:-1], source.zf[1:])):
                    overlap = _bounds_intersection(target, (ra0, ra1, xa0, xa1))
                    particle_content += (
                        _cell_moment_integrals(overlap)[0]
                        * distribution[k, ell]
                    )
            projected[i, j] = particle_content / target_volume
    return projected


def domain_moment_study():
    stored_source = np.arange(1.0, 9.0).reshape(2, 4)
    physical_source = stored_source / VTH_A**3
    common_domain = (
        max(SOURCE.rf[0], SMALL.rf[0]),
        min(SOURCE.rf[-1], SMALL.rf[-1]),
        max(SOURCE.zf[0], SMALL.zf[0]),
        min(SOURCE.zf[-1], SMALL.zf[-1]),
    )
    projected = _explicit_face_projection(SOURCE, SMALL, physical_source)
    source_full = independent_moments(SOURCE, physical_source)
    source_common = independent_moments(SOURCE, physical_source, domain=common_domain)
    destination_exact = independent_moments(SMALL, projected)
    destination_center = independent_moments(SMALL, projected, discrete=True)
    full_scale = source_full["density_m-3"] / destination_exact["density_m-3"]
    common_scale = source_common["density_m-3"] / destination_exact["density_m-3"]
    restored_full = independent_moments(SMALL, projected * full_scale)
    restored_common = independent_moments(SMALL, projected * common_scale)

    moment_rows = []
    for label, moments in (
        ("source_full_exact", source_full),
        ("source_common_exact", source_common),
        ("destination_projection_exact", destination_exact),
        ("destination_projection_center_weighted", destination_center),
        ("destination_scaled_to_full_source_density", restored_full),
        ("destination_scaled_to_common_density", restored_common),
    ):
        moment_rows.append({"case": "partial_physical_domain", "measure": label, **moments})

    domain_row = {
        "case": "partial_physical_domain",
        "full_source_density_m-3": source_full["density_m-3"],
        "common_domain_density_m-3": source_common["density_m-3"],
        "raw_projected_density_m-3": destination_exact["density_m-3"],
        "excluded_particle_fraction": (
            1.0 - source_common["density_m-3"] / source_full["density_m-3"]
        ),
        "raw_vs_common_density_relative_error": (
            destination_exact["density_m-3"] / source_common["density_m-3"] - 1.0
        ),
        "scale_to_common_domain": common_scale,
        "scale_to_full_source": full_scale,
        "density_after_common_scale_m-3": restored_common["density_m-3"],
        "density_after_full_scale_m-3": restored_full["density_m-3"],
        "axial_first_common_m-2_s-1": source_common["axial_first_m-2_s-1"],
        "axial_first_projected_m-2_s-1": destination_exact["axial_first_m-2_s-1"],
        "kinetic_energy_common_J_m-3": source_common["kinetic_energy_J_m-3"],
        "kinetic_energy_projected_J_m-3": destination_exact["kinetic_energy_J_m-3"],
        "kinetic_energy_center_weighted_J_m-3": destination_center["kinetic_energy_J_m-3"],
    }
    return moment_rows, domain_row


def normalization_scaling_study():
    rows = []
    source, source_volumes = _uniform_grid_for_volume(2.0, tnorm=1.0)
    source_distribution = np.ones((source.vr.size, source.vx.size, source.x.size))
    source_density = float(np.sum(source_volumes))
    for ratio in (0.5, 1.0, 2.0):
        destination = SimpleNamespace(
            vr=source.vr / ratio,
            vx=source.vx / ratio,
            x=source.x.copy(),
            Tnorm=ratio**2,
        )
        destination_volumes = independent_grid_volumes(destination.vr, destination.vx)
        output = interp_fvrvxx(
            source_distribution,
            source,
            destination,
            do_warn=None,
        )
        output_density = float(np.sum(destination_volumes * output[:, :, 0]))
        positive = output[output > 0]
        minimum_positive = float(np.min(positive)) if positive.size else None
        normalized_volume = float(np.sum(destination_volumes))
        rows.append({
            "thermal_speed_ratio": ratio,
            "Tnorm_ratio": ratio**2,
            "source_normalized_volume": source_density,
            "destination_normalized_volume": normalized_volume,
            "stored_amplitude_expected": ratio**3,
            "stored_amplitude_observed": float(np.mean(output)),
            "source_density_m-3": source_density,
            "destination_density_m-3": output_density,
            "relative_density_error": output_density / source_density - 1.0,
            "minimum_positive_distribution": minimum_positive,
            "guard_expected_for_constant": normalized_volume > 1.0,
            "distribution_peak_relative_error": float(
                np.max(np.abs(output - ratio**3)) / ratio**3
            ),
        })
    return rows


def retained_num020_feasibility():
    if not FEASIBILITY_EVIDENCE.exists():
        raise FileNotFoundError(FEASIBILITY_EVIDENCE)
    rows = []
    with FEASIBILITY_EVIDENCE.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            rows.append({
                "source": "retained NUM-020 comparison/remap_counts.csv",
                "run": row["run"],
                "stage": row["stage"],
                "unique_targets": int(row["unique_targets"]),
                "infeasible_targets": int(row["infeasible"]),
                "infeasible_fraction": (
                    int(row["infeasible"]) / int(row["unique_targets"])
                ),
                "negative_first_correction": int(row["negative_first_correction"]),
                "negative_last_correction": int(row["negative_last_correction"]),
                "max_pre_rescale_density_fraction_error": float(
                    row["max_pre_rescale_density_fraction_error"]
                ),
                "max_mean_velocity_residual_m_s": float(
                    row["max_mean_velocity_residual_m_s"]
                ),
                "max_mean_energy_residual_eV_reference_mass": float(
                    row["max_mean_energy_residual_eV_reference_mass"]
                ),
            })
    return rows


def retained_num008_path_evidence():
    """Extract the saved small-volume and partial-domain NUM-008 path records."""
    if not NUM008_PATH_EVIDENCE.exists():
        raise FileNotFoundError(NUM008_PATH_EVIDENCE)
    evidence = json.loads(NUM008_PATH_EVIDENCE.read_text(encoding="utf-8"))
    small_volume_rows = []
    for case in evidence["path"]["small_volume"]:
        source = case["source"]
        raw = case["stage_moments"]["raw"]
        final = case["stage_moments"]["final"]
        guard = case["guards"][0]
        small_volume_rows.append({
            "evidence": "retained NUM-008 small-volume identical-grid case",
            "overlap_factor_multiple_of_pi": case["scale_or_pi_multiple"],
            "normalized_volume": source["density"][0] / source["minimum"][0],
            "source_density": source["density"][0],
            "raw_density": raw["density"][0],
            "final_density": final["density"][0],
            "minimum_positive": guard["minimum_positive"],
            "guard_total": guard["tot"],
            "rescale": guard["rescale"],
            "final_energy_J_m-3": final["energy"][0],
            "negative_cells": final["negative_cells"][0],
            "limited_compensation_steps": case["limited_steps"],
        })

    partial_case = evidence["path"]["partial"][0]
    source = partial_case["source"]
    stages = partial_case["stage_moments"]
    stage_inputs = (
        ("source_full", source, 0),
        ("raw_projection", stages["raw"], 0),
        ("spatial_interpolation", stages["spatial"], 1),
        ("before_density_rescale", stages["before_boundary_and_rescale"], 1),
        ("final", stages["final"], 1),
    )
    partial_rows = []
    for label, values, index in stage_inputs:
        partial_rows.append({
            "evidence": "retained NUM-008 partial-domain path at first supported plane",
            "stage": label,
            "array_index": index,
            "density": values["density"][index],
            "density_relative_to_source": (
                values["density"][index] / source["density"][0] - 1.0
            ),
            "momentum": values["momentum"][index],
            "momentum_relative_to_source": (
                values["momentum"][index] / source["momentum"][0] - 1.0
            ),
            "kinetic_energy": values["energy"][index],
            "energy_relative_to_source": (
                values["energy"][index] / source["energy"][0] - 1.0
            ),
            "negative_cells": values["negative_cells"][index],
        })
    return small_volume_rows, partial_rows


def retained_num008_compensation_scaling():
    """Summarize saved homogeneity, limiter, and retry cases without rerunning them."""
    if not NUM008_COMPENSATION_EVIDENCE.exists():
        raise FileNotFoundError(NUM008_COMPENSATION_EVIDENCE)
    evidence = json.loads(
        NUM008_COMPENSATION_EVIDENCE.read_text(encoding="utf-8")
    )
    selected = (
        "noop",
        "genuine",
        "limiter",
        "cutoff_tie",
        "allow_negative",
        "lower_near",
        "upper_near",
        "infeasible",
        "long_retry",
    )
    rows = []
    for case_name in selected:
        for case in evidence["compensation"][case_name]:
            last = case.get("last_step", {})
            progress = case.get("progress_lower_bound", {})
            rows.append({
                "evidence": "retained NUM-008 compensation_paths.json",
                "case": case_name,
                "distribution_and_nb_scale": case.get("scale_or_pi_multiple"),
                "status": case.get("status"),
                "nonnegative_feasible": case.get("nonnegative_feasible"),
                "calls": case.get("calls", progress.get("calls")),
                "limited_steps": case.get(
                    "limited_steps", progress.get("limited_steps")
                ),
                "minimum_limiter": case.get("min_s", progress.get("min_s")),
                "branches": json.dumps(case.get("branch_counts", {}), sort_keys=True),
                "density_residual_over_nb": last.get("density_over_nb_minus_1"),
                "actual_mean_vx_residual": last.get(
                    "actual_mean_vx_over_vth_residual"
                ),
                "actual_mean_energy_residual": last.get(
                    "actual_mean_v2_over_vth2_residual"
                ),
                "negative_cells_after": last.get("negative_cells"),
                "negative_density_over_nb": last.get("negative_density_over_nb"),
                "warnings": len(case.get("warnings", [])),
                "lower_hull_gap": case.get("lower_gap"),
                "upper_hull_gap": case.get("upper_gap"),
            })
    return rows


def candidate_guard_comparison():
    rows = []
    _, small_volumes = _uniform_grid_for_volume(2*np.pi*0.12**3)
    small = float(np.sum(small_volumes))
    small_pi = safe_density_rescale_decision(np.ones((4, 8)), small_volumes, small)
    rows.append({
        "case": "small_volume_pi",
        "existing_rescale": False,
        "candidate_status": small_pi[0]["status"],
        "candidate_rescale": small_pi[0]["rescale"],
        "candidate_scale": small_pi[0]["scale"],
        "current_density": small_pi[0]["current_density"],
        "target_density": small_pi[0]["target_density"],
    })
    legacy = safe_density_rescale_decision(2*np.ones((4, 8)), small_volumes, small)
    rows.append({
        "case": "small_volume_legacy_2pi",
        "existing_rescale": False,
        "candidate_status": legacy[0]["status"],
        "candidate_rescale": legacy[0]["rescale"],
        "candidate_scale": legacy[0]["scale"],
        "current_density": legacy[0]["current_density"],
        "target_density": legacy[0]["target_density"],
    })
    equal_volumes = np.ones((1, 1))
    rows.append({
        "case": "strict_equality",
        "existing_rescale": False,
        "candidate_status": safe_density_rescale_decision(np.ones((1,1)), equal_volumes, 1.0)[0]["status"],
        "candidate_rescale": safe_density_rescale_decision(np.ones((1,1)), equal_volumes, 1.0)[0]["rescale"],
        "candidate_scale": 1.0,
        "current_density": 1.0,
        "target_density": 1.0,
    })
    for ratio in (0.5, 1.0, 2.0):
        volume = 2.0 / ratio**3
        stored = ratio**3
        result = safe_density_rescale_decision(
            np.full((1,1), stored), np.full((1,1), volume), 2.0
        )[0]
        rows.append({
            "case": f"normalization_s_{ratio}",
            "existing_rescale": volume > 1.0,
            "candidate_status": result["status"],
            "candidate_rescale": result["rescale"],
            "candidate_scale": result["scale"],
            "current_density": result["current_density"],
            "target_density": result["target_density"],
        })
    return rows


def _write_csv(path, rows):
    if not rows:
        raise ValueError(f"refusing to write an empty result: {path}")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    guards = guard_cases()
    moments, domain = domain_moment_study()
    normalization = normalization_scaling_study()
    feasibility = retained_num020_feasibility()
    retained_small_volume, retained_partial_domain = retained_num008_path_evidence()
    compensation = retained_num008_compensation_scaling()
    candidate_comparison = candidate_guard_comparison()

    _write_csv(OUTPUT / "guard_cases.csv", guards)
    _write_csv(OUTPUT / "moments.csv", moments)
    _write_csv(OUTPUT / "domain_truncation.csv", [domain])
    _write_csv(OUTPUT / "normalization_scaling.csv", normalization)
    _write_csv(OUTPUT / "moment_feasibility.csv", feasibility)
    _write_csv(OUTPUT / "retained_num008_small_volume.csv", retained_small_volume)
    _write_csv(OUTPUT / "retained_num008_partial_domain.csv", retained_partial_domain)
    _write_csv(OUTPUT / "retained_num008_compensation.csv", compensation)
    _write_csv(OUTPUT / "candidate_guard_comparison.csv", candidate_comparison)

    common = next(row for row in moments if row["measure"] == "source_common_exact")
    projected = next(row for row in moments if row["measure"] == "destination_projection_exact")
    center = next(
        row for row in moments
        if row["measure"] == "destination_projection_center_weighted"
    )
    summary = {
        "study": "NUM-009 density guard, moments, truncation, and feasibility",
        "basis": "Independent explicit-face integration plus retained NUM-008/NUM-020 evidence",
        "production_changed": False,
        "solver_or_integrated_simulation_rerun": False,
        "source_audit": {
            "python_guard": (
                "KN1DPy/interp_fvrvxx.py uses one global min(fb[fb > 0]); "
                "each spatial plane rescales only when its integrated total is strictly greater."
            ),
            "idl_guard": (
                "IDL/interp_fvrvxx.pro uses where(fb > 0), min_tot=min(fb(ii)), "
                "then the equivalent strict tot gt min_tot condition."
            ),
            "compensation_retry": (
                "interp_fvrvxx retries while compensate_distribution returns s < 1; "
                "s >= 1 is its stop condition, not a feasibility certificate."
            ),
            "normalization_effect": (
                "A positive uniform multiplier scales density, axial first moment, "
                "momentum density, and kinetic-energy density equally; mean velocity "
                "and mean energy remain unchanged."
            ),
        },
        "guard_equation": "constant f=c: tot=cV, min_positive=c; strict guard is V>1",
        "guard_cases": guards,
        "candidate_guard_comparison": candidate_comparison,
        "normalization_scaling": normalization,
        "domain_truncation": domain,
        "retained_num008_small_volume": retained_small_volume,
        "retained_num008_partial_domain": retained_partial_domain,
        "retained_num008_compensation": compensation,
        "higher_moment_projection": {
            "source_common_exact_axial_first": common["axial_first_m-2_s-1"],
            "destination_exact_axial_first": projected["axial_first_m-2_s-1"],
            "source_common_exact_energy": common["kinetic_energy_J_m-3"],
            "destination_exact_energy": projected["kinetic_energy_J_m-3"],
            "destination_center_weighted_energy": center["kinetic_energy_J_m-3"],
            "interpretation": (
                "Density is conservative on the exact common domain; axial and energy "
                "moments can differ from cell-partition changes and center quadrature."
            ),
        },
        "retained_num020_moment_feasibility": feasibility,
        "blockers": [],
    }
    (OUTPUT / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8"
    )
    print(
        f"Wrote {len(guards)} guard rows, {len(moments)} moment rows, "
        f"{len(feasibility)} retained feasibility rows to {OUTPUT}"
    )


if __name__ == "__main__":
    main()
