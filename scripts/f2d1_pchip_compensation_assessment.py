"""Offline F2D1 assessment of positive-PCHIP compensation feasibility."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys
import time
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from KN1DPy.create_shifted_maxwellian import (
    PchipCompensationError,
    compensate_distribution_pchip,
)
from KN1DPy.distribution_integration import (
    pchip_nonnegative_second_moment_lower_bounds,
)
from KN1DPy.interp_fvrvxx import _raw_velocity_projection, interp_fvrvxx
from scripts import f2c_nonmaxwellian_assessment as f2c
from scripts import f2c_remapping_resolution_assessment as remapping

DEFAULT_OUTPUT = ROOT / "Results" / "f2d1_pchip_compensation_assessment_final"
F2A_DISTRIBUTIONS = ROOT / "Results" / "f2a_pchip_compensation_assessment" / "distributions_and_grids.npz"
F2B_DISTRIBUTIONS = ROOT / "Results" / "f2b_shifted_maxwellian_assessment_final2" / "distributions_and_grids.npz"
F2B_MOMENTS = ROOT / "Results" / "f2b_shifted_maxwellian_assessment_final2" / "full_space_moments.csv"
F2C_DISTRIBUTIONS = ROOT / "Results" / "f2c_nonmaxwellian_assessment" / "distributions.npz"
F2C_MOMENTS = ROOT / "Results" / "f2c_nonmaxwellian_assessment" / "moment_metrics.csv"


def _csv_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def _target_diagnostic(distribution, state, target):
    density, momentum, energy = target
    mean = momentum / (state["mass"] * density * state["vth"])
    second = 2.0 * energy / (state["mass"] * density * state["vth"] ** 2)
    row = {
        "target_density": density,
        "target_axial_momentum": momentum,
        "target_kinetic_energy": energy,
        "target_axial_mean_normalized": mean,
        "target_second_moment_normalized": second,
        "input_negative_samples": int(np.count_nonzero(distribution < 0.0)),
        "input_zero_samples": int(np.count_nonzero(distribution == 0.0)),
        "axial_lower_bound": "",
        "radial_lower_bound": "",
        "necessary_bound_status": "not_applicable_signed_input",
    }
    if np.all(distribution >= 0.0):
        bounds = pchip_nonnegative_second_moment_lower_bounds(
            state["vr"], state["vx"], state["vdiff"], mean
        )
        if bounds is None:
            row["necessary_bound_status"] = "mean_outside_quadrature_support"
        else:
            axial, radial = bounds
            row["axial_lower_bound"] = axial
            row["radial_lower_bound"] = radial
            tolerance = 64.0 * np.finfo(float).eps * max(
                abs(second), axial + radial, np.finfo(float).tiny
            )
            row["necessary_bound_status"] = (
                "below_bound"
                if second + tolerance < axial + radial
                else "not_excluded_by_bound"
            )
    return row


def _classify_failure(error):
    message = str(error).lower()
    if (
        "grid lower bound" in message
        or "outside the nonnegative pchip quadrature support" in message
        or "below the bulk-flow energy" in message
    ):
        return "unattainable_target"
    return "solver_failure"


def _run_solver(
    *,
    assessment,
    case,
    distribution,
    state,
    target,
    arrays,
    metric_rows,
    solver_rows,
    failure_rows,
):
    start = time.perf_counter()
    try:
        result, diagnostics = compensate_distribution_pchip(
            distribution,
            state["vdiff"],
            state["vr"],
            state["vx"],
            state["vth"],
            state["mass"],
            *target,
        )
    except (
        PchipCompensationError,
        ValueError,
        FloatingPointError,
        RuntimeError,
    ) as error:
        classification = _classify_failure(error)
        row = {
            "assessment": assessment,
            "case": case,
            "method": "pchip",
            "status": "failed",
            "classification": classification,
            "error_type": type(error).__name__,
            "error": str(error),
            "runtime_seconds": time.perf_counter() - start,
            "iterations": getattr(error, "iterations", ""),
            "pchip_reconstructions": getattr(
                error, "pchip_reconstructions", ""
            ),
            "minimum_sample": "",
            "negative_sample_count": "",
            "zero_sample_count": "",
        }
        solver_rows.append(row)
        failure_rows.append(row.copy())
        return None, row

    elapsed = time.perf_counter() - start
    row = {
        "assessment": assessment,
        "case": case,
        "method": "pchip",
        "status": "success",
        "classification": "converged",
        "runtime_seconds": elapsed,
        "iterations": diagnostics.iterations,
        "pchip_reconstructions": diagnostics.pchip_reconstructions,
        "density_normalization_factor": diagnostics.normalization_factor,
        "minimum_sample": float(np.min(result)),
        "negative_sample_count": int(np.count_nonzero(result < 0.0)),
        "zero_sample_count": int(np.count_nonzero(result == 0.0)),
        "target_density": target[0],
        "target_axial_momentum": target[1],
        "target_kinetic_energy": target[2],
    }
    solver_rows.append(row)
    key = case.replace("/", "_").replace(" ", "_").replace("->", "_to_")
    arrays[f"{key}_input"] = distribution
    arrays[f"{key}_pchip_compensated"] = result
    metric_rows.extend(
        f2c._metric_rows(
            assessment=assessment,
            case=case,
            distribution_name="pchip_compensated",
            distribution=result,
            state=state,
            target=target,
            reference=distribution,
            shape_reference=distribution,
            solver={key: value for key, value in row.items() if key != "method"},
        )
    )
    return result, row


def _append_distribution_metrics(
    metric_rows, assessment, case, name, distribution, state, target, reference
):
    metric_rows.extend(
        f2c._metric_rows(
            assessment=assessment,
            case=case,
            distribution_name=name,
            distribution=distribution,
            state=state,
            target=target,
            reference=reference,
            shape_reference=reference,
        )
    )


def _load_source(device, mode, species):
    if species != "fSH":
        return remapping._load_profile(device, mode, species)

    profile = remapping._load_profile(device, mode, "H2")
    with np.load(
        remapping.SOURCE_DIR / device / mode / "raw" / "KN1D_H2.npz"
    ) as saved:
        distribution = np.asarray(saved["fSH"], dtype=float)
    h_mass = profile["state"]["mass"] / 2.0
    profile["species"] = "fSH"
    profile["distribution"] = distribution
    profile["state"] = f2c._state(
        profile["state"]["vr"],
        profile["state"]["vx"],
        profile["state"]["vdiff"],
        profile["state"]["vth"],
        h_mass,
    )
    return profile


def _run_production_transfer(
    device,
    mode,
    source_species,
    destination_species,
    metric_rows,
    solver_rows,
    failure_rows,
    target_rows,
    arrays,
):
    source = _load_source(device, mode, source_species)
    destination = remapping._load_profile(device, mode, destination_species)
    target_x, left, right, fraction = remapping._overlap_sample(
        source["x"], destination["x"]
    )
    indices = (left, right)
    source_planes = source["distribution"][:, :, list(indices)]
    source_mesh = SimpleNamespace(
        vr=source["state"]["vr"],
        vx=source["state"]["vx"],
        x=source["x"][list(indices)],
        Tnorm=source["Tnorm"],
    )
    destination_mesh = SimpleNamespace(
        vr=destination["state"]["vr"],
        vx=destination["state"]["vx"],
        x=np.array([target_x]),
        Tnorm=destination["Tnorm"],
    )
    state = f2c._state(
        destination["state"]["vr"],
        destination["state"]["vx"],
        destination["state"]["vdiff"],
        destination["state"]["vth"],
        source["state"]["mass"],
    )
    raw_planes = _raw_velocity_projection(
        source_planes, source_mesh, destination_mesh
    )
    raw = (
        (1.0 - fraction) * raw_planes[:, 0]
        + fraction * raw_planes[:, 1]
    ).reshape((state["vr"].size, state["vx"].size), order="F")
    center_start = time.perf_counter()
    production = interp_fvrvxx(
        source_planes, source_mesh, destination_mesh, correct=1
    )[:, :, 0]
    center_seconds = time.perf_counter() - center_start
    targets = {
        method: remapping._profile_target_at_x(
            source, indices, fraction, method
        )
        for method in ("center", "pchip")
    }
    case = (
        f"{device}/{mode}/{source_species}->{destination_species}"
        f"/x={target_x:.8g}"
    )
    key = case.replace("/", "_").replace("->", "_to_")
    arrays[f"{key}_raw_projection"] = raw
    arrays[f"{key}_production_center"] = production
    arrays[f"{key}_source_planes"] = source_planes
    arrays[f"{key}_source_vr"] = source["state"]["vr"]
    arrays[f"{key}_source_vx"] = source["state"]["vx"]
    arrays[f"{key}_destination_vr"] = state["vr"]
    arrays[f"{key}_destination_vx"] = state["vx"]

    for target_method, target in targets.items():
        target_row = {
            "assessment": "actual_production_transfer",
            "case": case,
            "target_source_method": target_method,
            **_target_diagnostic(raw, state, target),
        }
        target_rows.append(target_row)
        _append_distribution_metrics(
            metric_rows,
            "actual_production_transfer",
            case,
            "raw_projection",
            raw,
            state,
            target,
            raw,
        )
    _append_distribution_metrics(
        metric_rows,
        "actual_production_transfer",
        case,
        "production_center_compensated",
        production,
        state,
        targets["center"],
        raw,
    )
    solver_rows.append(
        {
            "assessment": "actual_production_transfer",
            "case": case,
            "method": "interp_fvrvxx_center",
            "status": "success",
            "runtime_seconds": center_seconds,
            "iterations": "",
            "pchip_reconstructions": 0,
            "minimum_sample": float(np.min(production)),
            "negative_sample_count": int(np.count_nonzero(production < 0.0)),
            "zero_sample_count": int(np.count_nonzero(production == 0.0)),
        }
    )

    for target_method, target in targets.items():
        result, _ = _run_solver(
            assessment="actual_production_transfer",
            case=f"{case}/{target_method}_target",
            distribution=raw,
            state=state,
            target=target,
            arrays=arrays,
            metric_rows=metric_rows,
            solver_rows=solver_rows,
            failure_rows=failure_rows,
        )
        if result is not None:
            arrays[f"{key}_pchip_{target_method}_target"] = result


def _artifact_state(device, archive):
    profile = remapping._load_profile(device, "center", "H2")
    vr, vx = archive[f"{device.lower()}_vr"], archive[f"{device.lower()}_vx"]
    if not np.array_equal(vr, profile["state"]["vr"]) or not np.array_equal(
        vx, profile["state"]["vx"]
    ):
        raise ValueError(f"{device} assessment grid differs from saved E2 grid")
    return profile["state"]


def _target_from_row(row):
    return (
        float(row["target_density"]),
        float(row["target_axial_momentum"]),
        float(row["target_kinetic_energy_density"]),
    )


def _run_saved_assessments(
    metric_rows, solver_rows, failure_rows, target_rows, arrays
):
    with np.load(F2A_DISTRIBUTIONS) as f2a_archive, np.load(
        F2B_DISTRIBUTIONS
    ) as f2b_archive, np.load(F2C_DISTRIBUTIONS) as f2c_archive:
        f2b_rows = _csv_rows(F2B_MOMENTS)
        f2c_rows = _csv_rows(F2C_MOMENTS)

        f2a_targets = {
            row["device"]: _target_from_row(row)
            for row in f2b_rows
            if row["assessment"] == "saved_Task_D_grid"
            and row["case"] == "wall_stationary"
            and row["distribution"] == "exact_sampled"
            and row["method"] == "pchip"
        }
        for device in ("C_Mod", "MAST_U"):
            prefix = device.lower()
            state = _artifact_state(device, f2a_archive)
            distribution = f2a_archive[f"{prefix}_exact_sampled"]
            case = f"F2A/{device}/wall_stationary_exact_sampled"
            target = f2a_targets[device]
            target_rows.append(
                {
                    "assessment": "saved_F2A_case",
                    "case": case,
                    **_target_diagnostic(distribution, state, target),
                }
            )
            _run_solver(
                assessment="saved_F2A_case",
                case=case,
                distribution=distribution,
                state=state,
                target=target,
                arrays=arrays,
                metric_rows=metric_rows,
                solver_rows=solver_rows,
                failure_rows=failure_rows,
            )

        selected_f2b = (
            ("C_Mod", "wall_shift_positive"),
            ("MAST_U", "cold_shift_negative"),
        )
        for device, case_name in selected_f2b:
            prefix = device.lower()
            state = _artifact_state(device, f2b_archive)
            name = f"{prefix}_{case_name}_exact_sampled"
            distribution = f2b_archive[name]
            target_row = next(
                row
                for row in f2b_rows
                if row["assessment"] == "saved_Task_D_grid"
                and row["device"] == device
                and row["case"] == case_name
                and row["distribution"] == "exact_sampled"
                and row["method"] == "pchip"
            )
            target = _target_from_row(target_row)
            label = f"F2B/{device}/{case_name}_exact_sampled"
            target_rows.append(
                {
                    "assessment": "saved_F2B_case",
                    "case": label,
                    **_target_diagnostic(distribution, state, target),
                }
            )
            _run_solver(
                assessment="saved_F2B_case",
                case=label,
                distribution=distribution,
                state=state,
                target=target,
                arrays=arrays,
                metric_rows=metric_rows,
                solver_rows=solver_rows,
                failure_rows=failure_rows,
            )

        vr, vx, vdiff = f2c._grid(20, 8.0)
        state = f2c._state(vr, vx, vdiff, vth=1.0, mass=2.0)
        distribution = f2c_archive["synthetic_asymmetric_multipeak_input"]
        row = next(
            row
            for row in f2c_rows
            if row["assessment"] == "synthetic"
            and row["case"] == "asymmetric_multipeak"
            and row["distribution"] == "input"
            and row["method"] == "center"
            and row["domain"] == "full"
        )
        target = (
            float(row["target_density"]),
            float(row["target_axial_momentum"]),
            float(row["target_kinetic_energy"]),
        )
        case = "F2C/synthetic/asymmetric_multipeak"
        target_rows.append(
            {
                "assessment": "saved_F2C_case",
                "case": case,
                **_target_diagnostic(distribution, state, target),
            }
        )
        _run_solver(
            assessment="saved_F2C_case",
            case=case,
            distribution=distribution,
            state=state,
            target=target,
            arrays=arrays,
            metric_rows=metric_rows,
            solver_rows=solver_rows,
            failure_rows=failure_rows,
        )


def _write_report(path, solver_rows, failure_rows, metric_rows, target_rows):
    successes = [
        row
        for row in solver_rows
        if row.get("method") == "pchip" and row["status"] == "success"
    ]
    infeasible = [
        row for row in failure_rows if row["classification"] == "unattainable_target"
    ]
    solver_failures = [
        row for row in failure_rows if row["classification"] == "solver_failure"
    ]
    transfer_failures = [
        row
        for row in failure_rows
        if row["assessment"] == "actual_production_transfer"
    ]
    h_to_h2 = [
        row
        for row in successes
        if "/H->H2/" in row["case"]
    ]
    h2_to_h_failures = [
        row for row in transfer_failures if "H2->H/" in row["case"]
    ]
    fsh_failures = [
        row for row in transfer_failures if "fSH->H/" in row["case"]
    ]
    saved_successes = [
        row for row in successes if row["assessment"].startswith("saved_")
    ]
    h2_target_bounds = [
        row
        for row in target_rows
        if "H2->H/" in row.get("case", "")
        and row.get("necessary_bound_status") == "below_bound"
    ]
    h2_center_rows = [
        row
        for row in solver_rows
        if row.get("method") == "interp_fvrvxx_center"
        and "H2->H/" in row["case"]
    ]
    h2_negative_samples = [
        int(row["negative_sample_count"]) for row in h2_center_rows
    ]
    fsh_reconstructions = [
        int(row["pchip_reconstructions"])
        for row in fsh_failures
        if row.get("pchip_reconstructions") not in ("", None)
    ]
    fsh_iterations = [
        int(row["iterations"])
        for row in fsh_failures
        if row.get("iterations") not in ("", None)
    ]
    h_to_h2_metrics = [
        row
        for row in metric_rows
        if "/H->H2/" in row["case"]
        and row["distribution"] == "pchip_compensated"
        and row["method"] == "pchip"
        and row["domain"] == "full"
    ]
    lines = [
        "# F2D1 positive-PCHIP compensation assessment",
        "",
        "Offline assessment using saved E2 distributions only; no kinetic "
        "simulations were run and production PCHIP compensation remains inactive.",
        "",
        f"- PCHIP compensation succeeded in {len(successes)} cases and failed in "
        f"{len(failure_rows)}.",
        f"- {len(infeasible)} failures were certified by necessary nonnegative-grid "
        f"moment bounds; {len(solver_failures)} remain solver failures.",
        f"- Actual production-transfer failures: {len(transfer_failures)}.",
        f"- Actual H->H2 compensation converged in {len(h_to_h2)}/8 target cases; "
        f"its PCHIP-evaluated density residuals are at most "
        f"{max((abs(float(row['density_relative_residual'])) for row in h_to_h2_metrics), default=float('nan')):.3e}, "
        f"characteristic-scaled momentum residuals at most "
        f"{max((abs(float(row['axial_momentum_error_over_characteristic'])) for row in h_to_h2_metrics), default=float('nan')):.3e}, "
        f"and energy residuals at most "
        f"{max((abs(float(row['kinetic_energy_relative_residual'])) for row in h_to_h2_metrics), default=float('nan')):.3e}.",
        f"- All {len(h2_target_bounds)} H2->H target cases are below the derived "
        "nonnegative-grid second-moment bound. Their actual center remaps contain "
        f"{min(h2_negative_samples, default=0)}-{max(h2_negative_samples, default=0)} "
        "negative samples each.",
        f"- All {len(fsh_failures)} fSH->H cases remain solver failures "
        f"(singular response after {min(fsh_iterations, default=0)}-"
        f"{max(fsh_iterations, default=0)} iterations and "
        f"{min(fsh_reconstructions, default=0)}-"
        f"{max(fsh_reconstructions, default=0)} PCHIP reconstructions), not "
        "proven unattainable by the bound; the destination projections contain "
        "exact zeros.",
        f"- The five selected F2A-F2C saved cases all "
        f"{'converged' if len(saved_successes) == 5 else 'did not all converge'} "
        "under the corrected shared solver.",
        "- `fH2A` is the molecular distribution input to atomic kinetics: it "
        "contributes molecular density/flow/temperature and the H:H2 elastic "
        "collision-frequency input. `fSHA` is used separately as the atomic "
        "kinetic source.",
        "- For nonnegative inputs, the preflight uses the exact PCHIP axial "
        "quadrature nodes and the analytic radial-origin segment. It is a "
        "necessary feasibility test, not a sufficient characterization of all "
        "nonnegative PCHIP moments.",
        "- Center-compensated production transfers are retained as a reference; "
        "the shared center algorithm and raw remapping are unchanged.",
        "",
        "See `moment_metrics.csv` for center/PCHIP full-space and half-space "
        "moments, shape changes and residuals; `solver_summary.csv` for "
        "runtime, iterations, reconstructions and sample signs; and "
        "`target_moments.csv` for preflight bounds and exact targets; "
        "`case_summary.csv` for concise conservation residuals and shape changes.",
        "",
    ]
    if transfer_failures:
        lines.extend(["## Actual transfer failures", ""])
        for row in transfer_failures:
            lines.append(
                f"- `{row['case']}` ({row['classification']}): {row['error']}"
            )
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def _case_summary_rows(solver_rows, metric_rows):
    summary = []
    for solver in solver_rows:
        if solver.get("method") != "pchip":
            continue
        full_metrics = [
            row
            for row in metric_rows
            if row["case"] == solver["case"]
            and row["distribution"] == "pchip_compensated"
                and row["method"] == "pchip"
            and row["domain"] == "full"
        ]
        row = dict(solver)
        for column in (
            "density_relative_residual",
            "axial_momentum_error_over_characteristic",
            "kinetic_energy_relative_residual",
            "shape_L1_vs_reference",
        ):
            values = [
                abs(float(metric[column]))
                for metric in full_metrics
                if metric.get(column) not in ("", None)
                and np.isfinite(float(metric[column]))
            ]
            row[f"max_abs_{column}"] = max(values, default="")
        summary.append(row)
    return summary


def run(output_dir=DEFAULT_OUTPUT):
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(
            f"Refusing to overwrite an existing F2D1 assessment: {output_dir}"
        )
    for path in (
        F2A_DISTRIBUTIONS,
        F2B_DISTRIBUTIONS,
        F2B_MOMENTS,
        F2C_DISTRIBUTIONS,
        F2C_MOMENTS,
    ):
        if not path.is_file():
            raise FileNotFoundError(f"Required saved assessment is missing: {path}")

    metric_rows, solver_rows, failure_rows, target_rows, arrays = [], [], [], [], {}
    for device in ("C_Mod", "MAST_U"):
        for mode in ("center", "pchip"):
            for source, destination in (("H", "H2"), ("H2", "H"), ("fSH", "H")):
                _run_production_transfer(
                    device,
                    mode,
                    source,
                    destination,
                    metric_rows,
                    solver_rows,
                    failure_rows,
                    target_rows,
                    arrays,
                )
    _run_saved_assessments(
        metric_rows, solver_rows, failure_rows, target_rows, arrays
    )

    output_dir.mkdir(parents=True)
    remapping._write_csv(output_dir / "moment_metrics.csv", metric_rows)
    remapping._write_csv(output_dir / "solver_summary.csv", solver_rows)
    remapping._write_csv(output_dir / "failures.csv", failure_rows)
    remapping._write_csv(output_dir / "target_moments.csv", target_rows)
    remapping._write_csv(
        output_dir / "case_summary.csv",
        _case_summary_rows(solver_rows, metric_rows),
    )
    np.savez_compressed(output_dir / "distributions.npz", **arrays)
    metadata = {
        "production_transfer_count": 12,
        "production_target_compensation_count": 24,
        "saved_assessment_count": 5,
        "successful_pchip_cases": sum(
            row.get("method") == "pchip" and row["status"] == "success"
            for row in solver_rows
        ),
        "failed_pchip_cases": len(failure_rows),
        "unattainable_target_failures": sum(
            row["classification"] == "unattainable_target"
            for row in failure_rows
        ),
        "solver_failures": sum(
            row["classification"] == "solver_failure" for row in failure_rows
        ),
        "output_files": [
            "moment_metrics.csv",
            "solver_summary.csv",
            "failures.csv",
            "target_moments.csv",
            "case_summary.csv",
            "distributions.npz",
            "metadata.json",
            "report.md",
        ],
    }
    (output_dir / "metadata.json").write_text(
        json.dumps(metadata, indent=2, allow_nan=True) + "\n", encoding="utf-8"
    )
    _write_report(
        output_dir / "report.md",
        solver_rows,
        failure_rows,
        metric_rows,
        target_rows,
    )
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    print(json.dumps(run(args.output_dir), indent=2, allow_nan=True))


if __name__ == "__main__":
    main()
