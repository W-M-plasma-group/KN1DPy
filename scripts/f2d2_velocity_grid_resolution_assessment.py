"""Offline F2D2 velocity-grid resolution study for saved production transfers."""

from __future__ import annotations

import argparse
import contextlib
import csv
import json
from pathlib import Path
import sys
import time
from types import SimpleNamespace
import warnings

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from KN1DPy.common import constants as CONST
from KN1DPy.create_shifted_maxwellian import (
    PchipCompensationError,
    compensate_distribution_pchip,
)
from KN1DPy.distribution_integration import (
    integrate_distribution_moments,
)
from KN1DPy.interp_fvrvxx import _raw_velocity_projection, interp_fvrvxx
from KN1DPy.kinetic_mesh import KineticMesh
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from scripts import f2c_nonmaxwellian_assessment as f2c
from scripts import f2c_remapping_resolution_assessment as remapping
from scripts import f2d1_pchip_compensation_assessment as f2d1

DEFAULT_OUTPUT = ROOT / "Results" / "f2d2_velocity_grid_resolution_assessment"
NV_SIZES = (10, 12, 16, 20, 24, 28, 32, 40, 48, 64, 80, 96, 128)


def _read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _write_csv(path, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _grid_from_constructor(nv, temperature_profile, energy_bins):
    mesh = KineticMesh.__new__(KineticMesh)
    return mesh.create_vr_vx_mesh(
        nv,
        np.asarray(temperature_profile, dtype=float),
        E0=np.asarray(energy_bins, dtype=float),
    )


def _grid_diagnostics(vr, vx, tnorm, mu):
    differential = VSpace_Differentials(vr, vx)
    positive = np.flatnonzero(vx > 0.0)
    negative = np.flatnonzero(vx < 0.0)
    if positive.size == 0 or negative.size == 0:
        raise ValueError("Atomic velocity grid must contain both axial signs")
    near_zero_axial_spacing = float(vx[positive[0]] - vx[negative[-1]])
    vth = float(np.sqrt(2.0 * CONST.Q * tnorm / (mu * CONST.H_MASS)))
    return differential, vth, {
        "nvr": int(vr.size),
        "nvx": int(vx.size),
        "Tnorm_eV": float(tnorm),
        "vth_m_s": vth,
        "first_radial_center_normalized": float(vr[0]),
        "near_zero_radial_speed_m_s": float(vr[0] * vth),
        "near_zero_axial_spacing_normalized": near_zero_axial_spacing,
        "near_zero_axial_spacing_m_s": near_zero_axial_spacing * vth,
        "radial_domain_left_normalized": float(differential.vr_left_bound[0]),
        "radial_domain_right_normalized": float(differential.vr_right_bound[-1]),
        "axial_domain_left_normalized": float(differential.vx_left_bound[0]),
        "axial_domain_right_normalized": float(differential.vx_right_bound[-1]),
    }


def _negative_particle_content(distribution, state):
    negative_component = np.maximum(-np.asarray(distribution, dtype=float), 0.0)
    return float(
        integrate_distribution_moments(
            negative_component,
            state["vr"],
            state["vx"],
            ("density",),
            vdiff=state["vdiff"],
            method="center",
        )["density"]
    )


def _add_metrics(
    metric_rows,
    *,
    assessment,
    case,
    distribution_name,
    distribution,
    state,
    target,
    target_source_method,
    reference,
):
    negative_content = _negative_particle_content(distribution, state)
    rows = f2c._metric_rows(
        assessment=assessment,
        case=case,
        distribution_name=distribution_name,
        distribution=distribution,
        state=state,
        target=target,
        reference=reference,
        shape_reference=reference,
    )
    for row in rows:
        row["target_source_method"] = target_source_method
        row["center_integrated_negative_particle_content"] = negative_content
        row["negative_particle_content_relative_to_target"] = (
            negative_content / target[0] if target[0] > 0.0 else 0.0
        )
    metric_rows.extend(rows)


def _record_compensation_failure(
    failure_rows, solver_rows, *, assessment, case, method, error, elapsed
):
    row = {
        "assessment": assessment,
        "case": case,
        "method": method,
        "status": "failed",
        "classification": f2d1._classify_failure(error),
        "error_type": type(error).__name__,
        "error": str(error),
        "iterations": getattr(error, "iterations", ""),
        "pchip_reconstructions": getattr(error, "pchip_reconstructions", ""),
        "runtime_seconds": elapsed,
    }
    solver_rows.append(row)
    failure_rows.append(row.copy())


def _run_center_compensation(
    raw,
    state,
    target,
    *,
    case,
    target_source_method,
    solver_rows,
    failure_rows,
    production_result=None,
):
    start = time.perf_counter()
    try:
        if production_result is None:
            result, iterations, limiter = remapping._center_compensate(
                raw, state, target
            )
            method = "center_compensator"
            elapsed = time.perf_counter() - start
        else:
            result, iterations, limiter, elapsed = production_result
            method = "interp_fvrvxx_center"
    except (ValueError, FloatingPointError, RuntimeError) as error:
        _record_compensation_failure(
            failure_rows,
            solver_rows,
            assessment="production_grid_transfer",
            case=case,
            method="center_compensator",
            error=error,
            elapsed=time.perf_counter() - start,
        )
        return None

    row = {
        "assessment": "production_grid_transfer",
        "case": case,
        "method": method,
        "target_source_method": target_source_method,
        "status": "success",
        "iterations": iterations,
        "pchip_reconstructions": 0,
        "positivity_limiter": limiter,
        "runtime_seconds": elapsed,
        "minimum_sample": float(np.min(result)),
        "negative_sample_count": int(np.count_nonzero(result < 0.0)),
        "zero_sample_count": int(np.count_nonzero(result == 0.0)),
        "center_integrated_negative_particle_content": _negative_particle_content(
            result, state
        ),
    }
    solver_rows.append(row)
    return result


def _run_pchip_compensation(
    raw,
    state,
    target,
    *,
    case,
    target_source_method,
    solver_rows,
    failure_rows,
):
    start = time.perf_counter()
    try:
        result, diagnostics = compensate_distribution_pchip(
            raw,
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
        _record_compensation_failure(
            failure_rows,
            solver_rows,
            assessment="production_grid_transfer",
            case=case,
            method="pchip",
            error=error,
            elapsed=time.perf_counter() - start,
        )
        return None

    elapsed = time.perf_counter() - start
    row = {
        "assessment": "production_grid_transfer",
        "case": case,
        "method": "pchip",
        "target_source_method": target_source_method,
        "status": "success",
        "iterations": diagnostics.iterations,
        "pchip_reconstructions": diagnostics.pchip_reconstructions,
        "density_normalization_factor": diagnostics.normalization_factor,
        "runtime_seconds": elapsed,
        "minimum_sample": float(np.min(result)),
        "negative_sample_count": int(np.count_nonzero(result < 0.0)),
        "zero_sample_count": int(np.count_nonzero(result == 0.0)),
        "center_integrated_negative_particle_content": _negative_particle_content(
            result, state
        ),
        "target_density": target[0],
        "target_axial_momentum": target[1],
        "target_kinetic_energy": target[2],
    }
    solver_rows.append(row)
    return result


def _load_device_inputs(device, mode):
    directory = remapping.SOURCE_DIR / device / mode
    destination = remapping._load_profile(device, mode, "H")
    source_h2 = remapping._load_profile(device, mode, "H2")
    source_fsh = f2d1._load_source(device, mode, "fSH")
    input_path = directory / "raw" / "KN1D_input.npz"
    with np.load(input_path) as saved:
        mu = float(saved["mu"])
    metadata = _read_json(directory / "metadata.json")
    h_config = metadata["config"]["kinetic_h"]
    energy_bins = np.asarray(h_config["extra_energy_bins_eV"], dtype=float)
    if energy_bins.size == 0:
        energy_bins = np.array([0.0])
    return destination, source_h2, source_fsh, mu, energy_bins


def _run_transfer(
    *,
    device,
    mode,
    source_name,
    source,
    destination,
    grid_vr,
    grid_vx,
    grid_tnorm,
    mu,
    nv,
    metric_rows,
    solver_rows,
    failure_rows,
    target_rows,
    arrays,
):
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
        vr=grid_vr,
        vx=grid_vx,
        x=np.array([target_x]),
        Tnorm=grid_tnorm,
    )
    source_mass = source["state"]["mass"]
    grid_diff, destination_vth, grid_row = _grid_diagnostics(
        grid_vr, grid_vx, grid_tnorm, mu
    )
    state = f2c._state(
        grid_vr,
        grid_vx,
        grid_diff,
        destination_vth,
        source_mass,
    )

    raw_planes = _raw_velocity_projection(
        source_planes, source_mesh, destination_mesh
    )
    raw = (
        (1.0 - fraction) * raw_planes[:, 0]
        + fraction * raw_planes[:, 1]
    ).reshape((grid_vr.size, grid_vx.size), order="F")
    center_start = time.perf_counter()
    try:
        production_center = interp_fvrvxx(
            source_planes,
            source_mesh,
            destination_mesh,
            correct=1,
        )[:, :, 0]
    except (ValueError, FloatingPointError, RuntimeError) as error:
        _record_compensation_failure(
            failure_rows,
            solver_rows,
            assessment="production_grid_transfer",
            case=f"{device}/{mode}/{source_name}/nv{nv}/production_center",
            method="interp_fvrvxx_center",
            error=error,
            elapsed=time.perf_counter() - center_start,
        )
        production_center = None
        center_elapsed = time.perf_counter() - center_start
    else:
        center_elapsed = time.perf_counter() - center_start

    targets = {
        method: remapping._profile_target_at_x(
            source, indices, fraction, method
        )
        for method in ("center", "pchip")
    }
    base_case = f"{device}/{mode}/{source_name}/nv{nv}"
    key = base_case.replace("/", "_").replace("->", "_to_")
    arrays[f"{key}_raw_projection"] = raw
    arrays[f"{key}_vr"] = grid_vr
    arrays[f"{key}_vx"] = grid_vx
    if production_center is not None:
        arrays[f"{key}_production_center"] = production_center

    for target_method, target in targets.items():
        target_row = {
            "case": f"{base_case}/{target_method}_target",
            "target_source_method": target_method,
            "target_density": target[0],
            "target_axial_momentum": target[1],
            "target_kinetic_energy": target[2],
            **f2d1._target_diagnostic(raw, state, target),
        }
        target_rows.append(target_row)

        case = f"{base_case}/{target_method}_target"
        _add_metrics(
            metric_rows,
            assessment="production_grid_transfer",
            case=case,
            distribution_name="raw_projection",
            distribution=raw,
            state=state,
            target=target,
            target_source_method=target_method,
            reference=raw,
        )
        if target_method == "center":
            center_result = (
                _run_center_compensation(
                    raw,
                    state,
                    target,
                    case=case,
                    target_source_method=target_method,
                    solver_rows=solver_rows,
                    failure_rows=failure_rows,
                    production_result=(
                        production_center,
                        1,
                        1.0,
                        center_elapsed,
                    )
                    if production_center is not None
                    else None,
                )
                if production_center is not None
                else None
            )
        else:
            center_result = _run_center_compensation(
                raw,
                state,
                target,
                case=case,
                target_source_method=target_method,
                solver_rows=solver_rows,
                failure_rows=failure_rows,
            )
        if center_result is not None:
            arrays[f"{key}_center_{target_method}_target"] = center_result
            _add_metrics(
                metric_rows,
                assessment="production_grid_transfer",
                case=case,
                distribution_name="center_compensated",
                distribution=center_result,
                state=state,
                target=target,
                target_source_method=target_method,
                reference=raw,
            )

        pchip_result = _run_pchip_compensation(
            raw,
            state,
            target,
            case=case,
            target_source_method=target_method,
            solver_rows=solver_rows,
            failure_rows=failure_rows,
        )
        if pchip_result is not None:
            arrays[f"{key}_pchip_{target_method}_target"] = pchip_result
            _add_metrics(
                metric_rows,
                assessment="production_grid_transfer",
                case=case,
                distribution_name="pchip_compensated",
                distribution=pchip_result,
                state=state,
                target=target,
                target_source_method=target_method,
                reference=raw,
            )


def _resolution_rows(solver_rows, device, source_name):
    cases = [
        row
        for row in solver_rows
        if row.get("assessment") == "production_grid_transfer"
        and row["case"].startswith(f"{device}/")
        and f"/{source_name}/" in row["case"]
        and row["method"] in ("center_compensator", "interp_fvrvxx_center", "pchip")
    ]
    nv_values = sorted(
        {
            int(part[2:])
            for row in cases
            for part in row["case"].split("/")
            if part.startswith("nv")
        }
    )
    output = []
    for method in ("center", "pchip"):
        matching = [
            row
            for row in cases
            if (
                row["method"] == "pchip"
                if method == "pchip"
                else row["method"] in ("center_compensator", "interp_fvrvxx_center")
            )
        ]
        minimum = None
        for nv in nv_values:
            resolution_cases = [
                row for row in matching if f"/nv{nv}/" in row["case"]
            ]
            expected = 4
            if len(resolution_cases) != expected:
                continue
            if all(
                row["status"] == "success"
                and int(row["negative_sample_count"]) == 0
                for row in resolution_cases
            ):
                minimum = nv
                break
        output.append(
            {
                "device": device,
                "transfer": source_name,
                "method": method,
                "lowest_tested_nonnegative_resolution_nvr": (
                    minimum if minimum is not None else ""
                ),
                "maximum_tested_nvr": max(nv_values, default=""),
                "successful_cases_at_maximum": sum(
                    row["status"] == "success"
                    and int(row["negative_sample_count"]) == 0
                    and f"/nv{max(nv_values)}/" in row["case"]
                    for row in matching
                )
                if nv_values
                else 0,
                "expected_cases_per_resolution": expected,
            }
        )
    return output


def _write_report(
    path, grid_rows, solver_rows, failure_rows, target_rows, warning_rows
):
    resolution_summary = [
        row
        for device in ("C_Mod", "MAST_U")
        for transfer in ("H2", "fSH")
        for row in _resolution_rows(solver_rows, device, transfer)
    ]
    infeasible = [
        row
        for row in target_rows
        if row.get("necessary_bound_status") == "below_bound"
    ]
    pchip_success = [
        row for row in solver_rows
        if row["method"] == "pchip" and row["status"] == "success"
    ]
    negative_center = [
        row
        for row in solver_rows
        if row["method"] in ("center_compensator", "interp_fvrvxx_center")
        and row["status"] == "success"
        and int(row["negative_sample_count"]) > 0
    ]
    lines = [
        "# F2D2 atomic velocity-grid resolution assessment",
        "",
        "Offline remapping and compensation only; no kinetic simulations were run. "
        "All grids use the existing `KineticMesh.create_vr_vx_mesh` constructor "
        "with saved atomic temperature profiles and frozen configured energy bins. "
        "The nvr=10 grid reproduces each saved E2 atomic grid exactly.",
        "",
        f"- Tested {len(grid_rows)} device/resolution grids and "
        f"{len(pchip_success)} successful PCHIP compensation cases; "
        f"{len(failure_rows)} compensation failures were retained.",
        f"- {len(infeasible)} target/resolution rows fell below the necessary "
        "nonnegative-PCHIP grid bound.",
        f"- Center compensation produced negative samples in "
        f"{len(negative_center)} successful cases; their integrated negative "
        "sample content is tabulated in `moment_metrics.csv` and "
        "`solver_summary.csv`.",
        f"- {len(warning_rows)} grouped warning records covering "
        f"{sum(int(row['occurrences']) for row in warning_rows)} occurrences "
        "were captured in `warnings.csv`.",
        "",
        "## Lowest tested nonnegative resolution",
        "",
        "| Device | Transfer | Method | Lowest nvr with all four source/target cases nonnegative |",
        "|---|---|---|---:|",
    ]
    for row in resolution_summary:
        lowest = row["lowest_tested_nonnegative_resolution_nvr"]
        lines.append(
            f"| {row['device']} | {row['transfer']} | {row['method']} | "
            f"{lowest if lowest != '' else 'not reached'} |"
        )
    lines.extend(
        [
            "",
            "A PCHIP resolution is counted only if all four combinations "
            "(center/PCHIP source solution × center/PCHIP source-moment target) "
            "converge with zero negative samples. CENTER uses the unchanged "
            "production `interp_fvrvxx(correct=1)` result for the center target "
            "and the existing center compensation helper for the PCHIP target.",
            "",
            "See `grid_summary.csv` for dimensions, physical near-zero spacing, "
            "and fixed grid inputs; `target_moments.csv` for targets and "
            "resolution-dependent feasibility bounds; `moment_metrics.csv` for "
            "before/after moment errors, half-space moments and shape changes; "
            "`solver_summary.csv` for convergence, runtime, signs and negative "
            "particle content; `failures.csv` for explicit failures; "
            "`warnings.csv` for numerical warnings; and `distributions.npz` "
            "for retained arrays.",
            "",
        ]
    )
    if failure_rows:
        lines.extend(["## Remaining failures", ""])
        for row in failure_rows:
            lines.append(
                f"- `{row['case']}` ({row['method']}, "
                f"{row.get('classification', 'solver_failure')}): {row['error']}"
            )
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def run(output_dir=DEFAULT_OUTPUT, nv_sizes=NV_SIZES):
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(
            f"Refusing to overwrite an existing F2D2 assessment: {output_dir}"
        )
    if not nv_sizes or tuple(sorted(set(nv_sizes))) != tuple(nv_sizes):
        raise ValueError("Resolution sizes must be a nonempty ascending sequence")
    if any(nv < 1 for nv in nv_sizes):
        raise ValueError("Resolution sizes must be positive")

    metric_rows = []
    solver_rows = []
    failure_rows = []
    warning_rows = []
    target_rows = []
    grid_rows = []
    arrays = {}
    for device in ("C_Mod", "MAST_U"):
        for mode in ("center", "pchip"):
            destination, source_h2, source_fsh, mu, energy_bins = (
                _load_device_inputs(device, mode)
            )
            temperature_profile = destination["grid"]["Ti"]
            for nv in nv_sizes:
                vx, vr, tnorm = _grid_from_constructor(
                    nv, temperature_profile, energy_bins
                )
                _, _, grid_row = _grid_diagnostics(vr, vx, tnorm, mu)
                baseline_match = (
                    np.array_equal(vr, destination["state"]["vr"])
                    and np.array_equal(vx, destination["state"]["vx"])
                    and tnorm == destination["Tnorm"]
                )
                if nv == 10 and not baseline_match:
                    raise RuntimeError(
                        f"{device}/{mode} nvr=10 constructor grid does not "
                        "reproduce the saved atomic grid"
                    )
                grid_rows.append(
                    {
                        "device": device,
                        "source_solution_mode": mode,
                        "requested_nvr": nv,
                        **grid_row,
                        "baseline_grid_exact_match": baseline_match,
                        "energy_bins_eV": ";".join(
                            f"{value:.12g}" for value in energy_bins
                        ),
                    }
                )
                arrays[f"grid_{device}_{mode}_nv{nv}_vr"] = vr
                arrays[f"grid_{device}_{mode}_nv{nv}_vx"] = vx

                for source_name, source in (
                    ("H2", source_h2),
                    ("fSH", source_fsh),
                ):
                    case = f"{device}/{mode}/{source_name}/nv{nv}"
                    with warnings.catch_warnings(record=True) as captured:
                        warnings.simplefilter("always")
                        _run_transfer(
                            device=device,
                            mode=mode,
                            source_name=source_name,
                            source=source,
                            destination=destination,
                            grid_vr=vr,
                            grid_vx=vx,
                            grid_tnorm=tnorm,
                            mu=mu,
                            nv=nv,
                            metric_rows=metric_rows,
                            solver_rows=solver_rows,
                            failure_rows=failure_rows,
                            target_rows=target_rows,
                            arrays=arrays,
                        )
                    f2c._record_warnings(
                        captured,
                        warning_rows,
                        "production_grid_transfer",
                        case,
                        "grid_resolution_assessment",
                    )

    resolution_summary = [
        row
        for device in ("C_Mod", "MAST_U")
        for transfer in ("H2", "fSH")
        for row in _resolution_rows(solver_rows, device, transfer)
    ]
    output_dir.mkdir(parents=True)
    _write_csv(output_dir / "grid_summary.csv", grid_rows)
    _write_csv(output_dir / "target_moments.csv", target_rows)
    _write_csv(output_dir / "moment_metrics.csv", metric_rows)
    _write_csv(output_dir / "solver_summary.csv", solver_rows)
    _write_csv(output_dir / "resolution_summary.csv", resolution_summary)
    _write_csv(output_dir / "failures.csv", failure_rows)
    _write_csv(output_dir / "warnings.csv", warning_rows)
    np.savez_compressed(output_dir / "distributions.npz", **arrays)
    metadata = {
        "nvr_values": list(nv_sizes),
        "grid_count": len(grid_rows),
        "transfer_target_count": len(target_rows),
        "pchip_successes": sum(
            row["method"] == "pchip" and row["status"] == "success"
            for row in solver_rows
        ),
        "compensation_failure_count": len(failure_rows),
        "warning_record_count": len(warning_rows),
        "warning_occurrence_count": sum(
            int(row["occurrences"]) for row in warning_rows
        ),
        "output_files": [
            "grid_summary.csv",
            "target_moments.csv",
            "moment_metrics.csv",
            "solver_summary.csv",
            "resolution_summary.csv",
            "failures.csv",
            "warnings.csv",
            "distributions.npz",
            "metadata.json",
            "report.md",
        ],
    }
    (output_dir / "metadata.json").write_text(
        json.dumps(metadata, indent=2, allow_nan=True) + "\n",
        encoding="utf-8",
    )
    _write_report(
        output_dir / "report.md",
        grid_rows,
        solver_rows,
        failure_rows,
        target_rows,
        warning_rows,
    )
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--nv-sizes",
        type=int,
        nargs="+",
        default=list(NV_SIZES),
        help="ascending KineticMesh nvr values (default: %(default)s)",
    )
    args = parser.parse_args()
    print(json.dumps(run(args.output_dir, tuple(args.nv_sizes)), indent=2))


if __name__ == "__main__":
    main()
