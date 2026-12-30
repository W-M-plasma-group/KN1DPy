import csv
import json
import os
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

def find_repository_root(start):
    for parent in (start, *start.parents):
        if (parent / "pyproject.toml").is_file():
            return parent
    raise RuntimeError("Could not locate repository root (pyproject.toml)")

ROOT = find_repository_root(Path(__file__).resolve())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from KN1DPy.distribution_integration import integrate_distribution_moments

RESULTS_ROOT = Path(os.environ.get("KN1DPY_CMOD_RESULTS_ROOT", str(ROOT / "Results")))
V2C = RESULTS_ROOT / "V2c_cmod_hybrid_grid_sensitivity_20261229"
V2E = RESULTS_ROOT / "V2e_cmod_hybrid_conservation_20261229"
LOG_LABELS = {
    "H": {
        "H_H_EL": "Maximum H_H_EL  particle conservation error:",
        "H2_H_EL": "Maximum H_H2_EL particle conservation error:",
        "H_P_EL": "Maximum H_P_EL  particle conservation error:",
        "H_P_CX": "Maximum H_P_CX  particle convervation error:",
    },
    "H2": {
        "H2_H2_EL": "Maximum H2_H2_EL particle conservation error:",
        "H2_H_EL": "Maximum H2_H_EL  particle conservation error:",
        "H2_P_EL": "Maximum H2_P_EL  particle conservation error:",
        "H2_P_CX": "Maximum H2_P_CX particle convervation error:",
    },
}


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=True) + "\n", encoding="utf-8")


def write_csv(path, rows):
    rows = list(rows)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def old_v2c_maxima(case):
    text = (V2C / case / "run.log").read_text(encoding="utf-8", errors="replace")
    result = {}
    for species, operators in LOG_LABELS.items():
        for operator, label in operators.items():
            values = re.findall(re.escape(label) + r"\s*([-+0-9.eE]+)", text)
            result[(species, operator)] = float(values[-1]) if values else None
    return result


def vdiff_from_payload(payload, species):
    vr = payload[f"{species}_vr"]
    vx = payload[f"{species}_vx"]
    vr_left = payload[f"{species}_vr_left_bound"]
    vr_right = payload[f"{species}_vr_right_bound"]
    vx_left = payload[f"{species}_vx_left_bound"]
    vx_right = payload[f"{species}_vx_right_bound"]
    return SimpleNamespace(
        vr_left_bound=vr_left, vr_right_bound=vr_right,
        vx_left_bound=vx_left, vx_right_bound=vx_right,
        dvr_vol=np.pi * (vr_right**2 - vr_left**2),
        dvx=vx_right - vx_left,
    )


def residual(gain, loss):
    scale = max(abs(gain), abs(loss))
    return 0.0 if scale == 0.0 else abs(gain - loss) / scale


def compare_npz(reference, current):
    report = {"reference": str(reference.relative_to(ROOT)), "current": str(current.relative_to(ROOT)),
              "arrays": {}, "all_arrays_equal": True, "maximum_absolute_difference": 0.0}
    with np.load(reference) as old, np.load(current) as new:
        report["reference_keys_missing_current"] = sorted(set(old.files) - set(new.files))
        report["current_keys_missing_reference"] = sorted(set(new.files) - set(old.files))
        for key in sorted(set(old.files) & set(new.files)):
            a = np.asarray(old[key])
            b = np.asarray(new[key])
            if a.shape != b.shape:
                report["arrays"][key] = {"same_shape": False, "reference_shape": list(a.shape), "current_shape": list(b.shape)}
                report["all_arrays_equal"] = False
                continue
            equal = bool(np.array_equal(a, b, equal_nan=True))
            difference = float(np.max(np.abs(a.astype(float) - b.astype(float)))) if a.size else 0.0
            relative = difference / float(np.max(np.abs(a))) if a.size and np.max(np.abs(a)) else difference
            report["arrays"][key] = {"same_shape": True, "bitwise_equal": equal,
                                     "maximum_absolute_difference": difference,
                                     "maximum_relative_to_reference_scale": relative}
            report["all_arrays_equal"] = report["all_arrays_equal"] and equal
            report["maximum_absolute_difference"] = max(report["maximum_absolute_difference"], difference)
    return report


case_summaries = {}
all_comparison_rows = []
physical_comparison = {}
for case in ("H2", "H3", "H4"):
    case_dir = V2E / case
    run_summary_path = case_dir / "run_summary.json"
    if run_summary_path.exists():
        run_summary = json.loads(run_summary_path.read_text(encoding="utf-8"))
        case_status = run_summary.get("status")
        case_summaries[case] = {
            "status": case_status,
            "runtime_seconds": run_summary.get("runtime_seconds"),
            "final_iteration": run_summary.get("final_iteration"),
            "maxwellian_cache_stats": run_summary.get("maxwellian_cache_stats"),
            "jacobian_counts": run_summary.get("jacobian_counts"),
            "coupled_iterations_completed": run_summary.get("coupled_iterations_completed"),
        }
    else:
        # H3 reached and saved the complete physical run, then the instrumented
        # summary writer failed while reading case metadata. Preserve that status.
        captured = all((case_dir / name).is_file() for name in (
            "final_collision_terms.npz", "iteration_distributions_and_grids.npz",
            "model_output/KN1D_mesh.npz", "model_output/KN1D_H.npz", "model_output/KN1D_H2.npz",
        ))
        case_status = "physical_run_completed_postprocess_failed" if captured else "missing_run_summary"
        iteration_path = case_dir / "iteration_diagnostics.csv"
        with iteration_path.open(newline="", encoding="utf-8") as stream:
            iteration_rows = list(csv.DictReader(stream))
        final_iteration = {
            key: (int(value) if key in {
                "iteration", "internal_seed_passes", "atomic_collision_generation_count",
                "molecular_collision_generation_count", "internal_maxwellian_compensation_calls",
                "internal_maxwellian_newton_iterations", "internal_maxwellian_density_only_count",
                "internal_maxwellian_shape_count", "internal_maxwellian_no_correction_count",
            } else float(value))
            for key, value in iteration_rows[-1].items()
        } if iteration_rows else None
        execution_text = (case_dir / "launcher_execution.txt").read_text(encoding="utf-8")
        wall_match = re.search(r"launcher_wall_seconds=([0-9.eE+-]+)", execution_text)
        case_summaries[case] = {
            "status": case_status,
            "run_summary": None,
            "runtime_seconds": float(wall_match.group(1)) if wall_match else None,
            "final_iteration": final_iteration,
            "coupled_iterations_completed": len(iteration_rows),
            "postprocess_failure_log": str((case_dir / "launcher.log").relative_to(ROOT)),
        }
    if case_status not in ("completed", "physical_run_completed_postprocess_failed"):
        continue

    old = old_v2c_maxima(case)
    terms_path = case_dir / "final_collision_terms.npz"
    rows = []
    maxima = []
    with np.load(terms_path) as terms:
        for species, labels in LOG_LABELS.items():
            vdiff = vdiff_from_payload(terms, species)
            vr = terms[f"{species}_vr"]
            vx = terms[f"{species}_vx"]
            x = terms[f"{species}_x"]
            for operator in labels:
                gain = terms[f"{species}_{operator}_gain"]
                loss = terms[f"{species}_{operator}_loss"]
                operator_rows = []
                for k, xvalue in enumerate(x):
                    selected_gain = integrate_distribution_moments(
                        gain[:, :, k], vr, vx, ("density",), vdiff=vdiff, method="pchip",
                    )["density"]
                    selected_loss = integrate_distribution_moments(
                        loss[:, :, k], vr, vx, ("density",), vdiff=vdiff, method="pchip",
                    )["density"]
                    center_gain = integrate_distribution_moments(
                        gain[:, :, k], vr, vx, ("density",), vdiff=vdiff, method="center",
                    )["density"]
                    center_loss = integrate_distribution_moments(
                        loss[:, :, k], vr, vx, ("density",), vdiff=vdiff, method="center",
                    )["density"]
                    net = integrate_distribution_moments(
                        gain[:, :, k] - loss[:, :, k], vr, vx, ("density",),
                        vdiff=vdiff, method="pchip",
                    )["density"]
                    row = {
                        "case": case, "solver": species, "operator": operator,
                        "x_index": int(k), "x_m": float(xvalue),
                        "gain_density_pchip": float(selected_gain),
                        "loss_density_pchip": float(selected_loss),
                        "gain_magnitude_pchip": float(abs(selected_gain)),
                        "loss_magnitude_pchip": float(abs(selected_loss)),
                        "corrected_pchip_residual": float(residual(selected_gain, selected_loss)),
                        "gain_density_center": float(center_gain),
                        "loss_density_center": float(center_loss),
                        "center_residual": float(residual(center_gain, center_loss)),
                        "separately_integrated_gain_minus_loss_pchip": float(selected_gain-selected_loss),
                        "integral_of_gain_minus_loss_distribution_pchip": float(net),
                    }
                    rows.append(row)
                    operator_rows.append(row)
                selected = max(operator_rows, key=lambda row: row["corrected_pchip_residual"])
                center_selected = max(operator_rows, key=lambda row: row["center_residual"])
                nonadditivity = []
                for row in operator_rows:
                    scale = max(abs(row["gain_density_pchip"]), abs(row["loss_density_pchip"]))
                    delta = abs(
                        row["separately_integrated_gain_minus_loss_pchip"]
                        - row["integral_of_gain_minus_loss_distribution_pchip"]
                    )
                    nonadditivity.append(delta / scale if scale else 0.0)
                nonadditivity_index = int(np.argmax(nonadditivity))
                zero_term_locations = [
                    row["x_index"] for row in operator_rows
                    if row["gain_magnitude_pchip"] == 0.0 and row["loss_magnitude_pchip"] == 0.0
                ]
                original_center = old[(species, operator)]
                maximum = {
                    "case": case, "solver": species, "operator": operator,
                    "v2c_original_center_max_residual": original_center,
                    "v2e_center_max_residual": center_selected["center_residual"],
                    "v2e_center_minus_v2c": (
                        center_selected["center_residual"] - original_center
                        if original_center is not None else None
                    ),
                    "v2e_corrected_pchip_max_residual": selected["corrected_pchip_residual"],
                    "maximum_x_index": selected["x_index"], "maximum_x_m": selected["x_m"],
                    "gain_density_at_maximum": selected["gain_density_pchip"],
                    "loss_density_at_maximum": selected["loss_density_pchip"],
                    "gain_magnitude_at_maximum": selected["gain_magnitude_pchip"],
                    "loss_magnitude_at_maximum": selected["loss_magnitude_pchip"],
                    "center_maximum_x_index": center_selected["x_index"],
                    "center_maximum_x_m": center_selected["x_m"],
                    "zero_gain_and_loss_spatial_indices": zero_term_locations,
                    "maximum_relative_nonadditivity": nonadditivity[nonadditivity_index],
                    "nonadditivity_x_index": operator_rows[nonadditivity_index]["x_index"],
                    "nonadditivity_x_m": operator_rows[nonadditivity_index]["x_m"],
                }
                maxima.append(maximum)
                all_comparison_rows.append(maximum)
    write_csv(case_dir / "particle_conservation_spatial.csv", rows)
    write_json(case_dir / "particle_conservation_maxima.json", maxima)
    write_csv(case_dir / "particle_conservation_comparison.csv", maxima)

    baseline_dir = V2C / case
    for filename in ("KN1D_mesh.npz", "KN1D_H.npz", "KN1D_H2.npz"):
        physical_comparison[f"{case}/{filename}"] = compare_npz(
            baseline_dir / "model_output" / filename, case_dir / "model_output" / filename,
        )

write_csv(V2E / "particle_conservation_comparison.csv", all_comparison_rows)
write_json(V2E / "physical_solution_comparison.json", physical_comparison)
summary_path = V2E / "study_summary.json"
summary = json.loads(summary_path.read_text(encoding="utf-8"))
summary["cases"] = case_summaries
summary["particle_conservation"] = {
    "comparison_table": "particle_conservation_comparison.csv",
    "spatially_resolved_data": "<case>/particle_conservation_spatial.csv",
    "final_accumulated_gain_loss_distributions": "<case>/final_collision_terms.npz",
    "definition": "Corrected residual uses separately integrated gain and loss with the selected PCHIP method; integral-of-difference values and scale-normalized nonadditivity are saved separately because hybrid reconstruction is nonlinear.",
    "center_comparison_note": "Original V2c maxima are read from its CENTER diagnostic logs. V2e also recomputes CENTER residuals from the same captured terms; differences are recorded with zero-gain/loss planes, where the former shape-only comparison could report an error although the actual collision terms vanish.",
}
summary["physical_solution_comparison"] = "physical_solution_comparison.json"
summary["all_physical_output_arrays_bitwise_equal"] = all(
    entry.get("all_arrays_equal", False) for entry in physical_comparison.values()
) if physical_comparison else False
write_json(summary_path, summary)
print(json.dumps({"cases": case_summaries,
                  "all_physical_output_arrays_bitwise_equal": summary["all_physical_output_arrays_bitwise_equal"],
                  "operator_comparison_rows": len(all_comparison_rows)}, indent=2))
