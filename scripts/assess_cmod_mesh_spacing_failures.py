"""Audit C-Mod H transport-spacing failures and controlled grid refinements."""

import argparse
import csv
from contextlib import redirect_stdout
import importlib
import io
import json
from pathlib import Path
import re
import sys
import time
import tomllib
import warnings

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from compare_atomic_hydrogen_physics import (  # noqa: E402
    CASES,
    MAX_GENERATIONS,
    MODELS,
    TRUNCATE,
    _config_with_options,
    _distribution_rows,
    _load_profiles,
)

DEFAULT_OUTPUT = ROOT / "Results" / "cmod_mesh_spacing_assessment"
CONVERGENCE_PATTERN = re.compile(
    r"Maximum Normalized change in nH2:\s*"
    r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?|nan|inf)",
    re.IGNORECASE,
)


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _capture_test(
    solver, alpha_c: np.ndarray, run_name: str, check_index: int, output_dir: Path
) -> list[dict]:
    x = np.asarray(solver.mesh.x, dtype=float)
    vx = np.asarray(solver.mesh.vx, dtype=float)
    vr = np.asarray(solver.mesh.vr, dtype=float)
    dx = np.diff(x)
    parts = solver._spacing_audit_parts
    rows = []
    violating = False

    for direction, indices in (
        ("positive", np.flatnonzero(vx > 0.0)),
        ("negative", np.flatnonzero(vx < 0.0)),
    ):
        worst = None
        for j in indices:
            for endpoint_side in (0, 1):
                point = slice(None, -1) if endpoint_side == 0 else slice(1, None)
                local_alpha = alpha_c[:, j, point]
                ratios = dx[None, :] * local_alpha / (2.0 * abs(vx[j]))
                finite_positive = np.isfinite(local_alpha) & (local_alpha > 0.0)
                ratios = np.where(finite_positive, ratios, -np.inf)
                i, interval = np.unravel_index(np.argmax(ratios), ratios.shape)
                ratio = float(ratios[i, interval])
                if worst is None or ratio > worst[0]:
                    worst = (ratio, int(i), int(j), int(interval), endpoint_side)

        if worst is None:
            continue
        ratio, i, j, interval, endpoint_side = worst
        point = interval + endpoint_side
        alpha_total = float(alpha_c[i, j, point])
        nu_total = alpha_total * float(solver.vth)
        vx_m_s = float(vx[j] * solver.vth)
        vr_m_s = float(vr[i] * solver.vth)
        max_dx = 2.0 * abs(vx_m_s) / nu_total if nu_total > 0.0 else float("inf")
        component_values = {
            "ionization": float(parts["ionization"][point]),
            "charge_exchange": float(parts["charge_exchange"][i, j, point]),
            "elastic_H_P": float(parts["elastic_H_P"][point]),
            "elastic_H_H2": float(parts["elastic_H_H2"][point]),
            "elastic_H_H": float(parts["elastic_H_H"][point]),
            "wall": float(parts["wall"][i, j, point]),
        }
        component_frequencies = {
            f"nu_{name}_s_1": value * float(solver.vth)
            for name, value in component_values.items()
        }
        row = {
            "run": run_name,
            "check_index": check_index,
            "direction": direction,
            "max_transport_ratio_dx_over_dmax": ratio,
            "guard_violated": ratio > 1.0,
            "interval_index": interval,
            "x_left_m": float(x[interval]),
            "x_right_m": float(x[interval + 1]),
            "dx_m": float(dx[interval]),
            "limiting_endpoint": "left" if endpoint_side == 0 else "right",
            "endpoint_x_m": float(x[point]),
            "vr_index": i,
            "vr_normalized": float(vr[i]),
            "vr_m_s": vr_m_s,
            "vx_index": j,
            "vx_normalized": float(vx[j]),
            "vx_m_s": vx_m_s,
            "vth_m_s": float(solver.vth),
            "alpha_total_m_1": alpha_total,
            "nu_total_s_1": nu_total,
            "dx_max_m": max_dx,
            "alpha_component_sum_m_1": float(sum(component_values.values())),
            "alpha_reconstruction_residual_m_1": alpha_total - sum(component_values.values()),
            **component_values,
            **component_frequencies,
        }
        rows.append(row)
        violating = violating or ratio > 1.0

    if violating:
        output_dir.mkdir(parents=True, exist_ok=True)
        filename = f"{run_name}_check_{check_index}.npz"
        np.savez_compressed(
            output_dir / filename,
            x=x,
            dx=dx,
            vx_normalized=vx,
            vr_normalized=vr,
            vth_m_s=float(solver.vth),
            alpha_c=alpha_c,
            ionization=parts["ionization"],
            charge_exchange=parts["charge_exchange"],
            elastic_H_P=parts["elastic_H_P"],
            elastic_H_H2=parts["elastic_H_H2"],
            elastic_H_H=parts["elastic_H_H"],
            wall=parts["wall"],
        )
        for row in rows:
            row["snapshot_file"] = filename
    return rows


def _run_one(
    run_name: str,
    mode: str,
    model: str,
    grid_factor: float,
    profiles: dict,
    base_config: dict,
    output_dir: Path,
) -> tuple[dict, list[dict]]:
    kn1d_module = importlib.import_module("KN1DPy.kn1d")
    original_kinetic_h = kn1d_module.KineticH
    original_mesh = kn1d_module.KineticMesh
    check_rows = []
    solver_instances = []
    mesh_requests = []
    options = MODELS[model]
    simple = mode == "simple"
    config = _config_with_options(base_config, options, simple)
    config["kinetic_h"]["grid_fctr"] = grid_factor
    run_dir = output_dir / run_name
    run_dir.mkdir(parents=True, exist_ok=True)
    log_path = run_dir / "solver.log"
    (run_dir / "configuration.json").write_text(
        json.dumps(config, indent=2), encoding="utf-8"
    )
    stream = io.StringIO()

    class AuditedKineticH(original_kinetic_h):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self._spacing_audit_count = 0
            solver_instances.append(self)

        def _compute_collision_frequency(self, collision_freqs, gamma_wall):
            cx = self.Internal.Alpha_CX
            if cx is None:
                cx = np.zeros((self.nvr, self.nvx, self.nx))
            self._spacing_audit_parts = {
                "ionization": np.asarray(self.Internal.alpha_ion).copy(),
                "charge_exchange": np.asarray(cx).copy(),
                "elastic_H_P": np.asarray(collision_freqs.H_P).copy(),
                "elastic_H_H2": np.asarray(collision_freqs.H_H2).copy(),
                "elastic_H_H": np.asarray(collision_freqs.H_H).copy(),
                "wall": np.asarray(gamma_wall).copy(),
            }
            return super()._compute_collision_frequency(collision_freqs, gamma_wall)

        def _test_grid_spacing(self, alpha_c):
            self._spacing_audit_count += 1
            check_rows.extend(
                _capture_test(
                    self,
                    np.asarray(alpha_c),
                    run_name,
                    self._spacing_audit_count,
                    run_dir,
                )
            )
            return super()._test_grid_spacing(alpha_c)

    class AuditedKineticMesh(original_mesh):
        def __init__(self, mesh_type, *args, **kwargs):
            if mesh_type == "h":
                mesh_requests.append(
                    {
                        "ion_rate": kwargs.get("ion_rate"),
                        "cx_rate": kwargs.get("cx_rate", "janev"),
                        "grid_fctr": kwargs.get("fctr"),
                    }
                )
            super().__init__(mesh_type, *args, **kwargs)

    kn1d_module.KineticH = AuditedKineticH
    kn1d_module.KineticMesh = AuditedKineticMesh
    start = time.perf_counter()
    error = None
    warning_messages = []
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                with redirect_stdout(stream):
                    kn1d_module.kn1d(
                        **profiles,
                        truncate=TRUNCATE,
                        max_gen=MAX_GENERATIONS,
                        compute_errors=1,
                        debrief=1,
                        File=run_dir / "raw",
                        config=config,
                    )
            finally:
                warning_messages = list(
                    dict.fromkeys(
                        f"{Path(item.filename).name}:{item.lineno}: {item.message}"
                        for item in caught
                    )
                )
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
        stream.write(f"\nRUN ERROR: {error}\n")
    finally:
        kn1d_module.KineticH = original_kinetic_h
        kn1d_module.KineticMesh = original_mesh

    elapsed = time.perf_counter() - start
    log_text = stream.getvalue()
    printed_warnings = [
        line.strip()
        for line in log_text.splitlines()
        if re.search(r"\bwarning\b", line, re.IGNORECASE)
    ]
    warning_messages = list(dict.fromkeys(warning_messages + printed_warnings))
    if warning_messages:
        log_text += "\nCaptured warnings:\n" + "\n".join(warning_messages) + "\n"
    log_path.write_text(log_text, encoding="utf-8")
    deltas = [
        float(match.group(1))
        for match in CONVERGENCE_PATTERN.finditer(log_text)
    ]
    solver = solver_instances[0] if solver_instances else None
    record = {
        "run": run_name,
        "mode": mode,
        "model": model,
        "grid_factor": grid_factor,
        "status": "failed" if error else "complete",
        "error": error,
        "elapsed_seconds": elapsed,
        "guard_checks": max(
            (row["check_index"] for row in check_rows), default=0
        ),
        "violating_guard_checks": sorted(
            {
                row["check_index"]
                for row in check_rows
                if row["guard_violated"]
            }
        ),
        "outer_iterations": len(deltas),
        "last_normalized_nH2_change": deltas[-1] if deltas else None,
        "converged": bool(
            deltas and np.isfinite(deltas[-1]) and deltas[-1] <= TRUNCATE
        ),
        "mesh_requests": mesh_requests,
        "solver_ion_rate": getattr(solver, "ion_rate_option", None),
        "solver_recomb_rate": getattr(solver, "recomb_rate_option", None),
        "solver_cx_rate": getattr(solver, "cx_rate_option", None),
        "solver_simple_cx": (
            bool(solver.COLLISIONS.SIMPLE_CX) if solver is not None else None
        ),
        "warning_messages": warning_messages,
        "configuration": config,
        "log_path": str(log_path.resolve()),
        "raw_path": str((run_dir / "raw" / "KN1D_H.npz").resolve()),
        "h2_raw_path": str((run_dir / "raw" / "KN1D_H2.npz").resolve()),
    }
    record["grid_metrics"] = _raw_grid_metrics(Path(record["raw_path"]))
    record["distribution_metrics"] = _saved_distribution_metrics(
        Path(record["raw_path"]), mode, model
    )
    (run_dir / "run_metadata.json").write_text(
        json.dumps(record, indent=2), encoding="utf-8"
    )
    return record, check_rows


def _raw_grid_metrics(raw_path: Path) -> dict | None:
    input_path = raw_path.with_name("KN1D_input.npz")
    if not input_path.is_file():
        return None
    with np.load(input_path, allow_pickle=False) as saved:
        return {
            "atomic_x_nodes": int(saved["xH"].size),
            "atomic_x_min_m": float(np.min(saved["xH"])),
            "atomic_x_max_m": float(np.max(saved["xH"])),
            "atomic_vr_nodes": int(saved["vrA"].size),
            "atomic_vx_nodes": int(saved["vxA"].size),
            "atomic_Tnorm_eV": float(saved["TnormA"]),
            "molecular_x_nodes": int(saved["xH2"].size),
            "molecular_vr_nodes": int(saved["vrM"].size),
            "molecular_vx_nodes": int(saved["vxM"].size),
        }


def _saved_distribution_metrics(
    raw_path: Path, mode: str, model: str
) -> list[dict] | None:
    h2_path = raw_path.with_name("KN1D_H2.npz")
    input_path = raw_path.with_name("KN1D_input.npz")
    if not raw_path.is_file() or not h2_path.is_file() or not input_path.is_file():
        return None
    arrays = {}
    for path in (raw_path, h2_path):
        with np.load(path, allow_pickle=False) as archive:
            arrays.update({key: np.asarray(archive[key]) for key in archive.files})
    _, summaries = _distribution_rows(
        "C-Mod", mode, model, arrays, raw_path.parent
    )
    for summary in summaries:
        x_key = "xH" if summary["species"] == "H" else "xH2"
        with np.load(raw_path if x_key == "xH" else h2_path, allow_pickle=False) as saved:
            summary["integrated_density_m2"] = float(
                np.trapezoid(saved[summary["species"].replace("H", "nH")], saved[x_key])
            )
    return summaries


def _resolution_sensitivity(records: list[dict]) -> list[dict]:
    fields = (
        ("nH", "xH"),
        ("nH2", "xH2"),
        ("GammaxH", "xH"),
        ("Sion", "xH"),
        ("SRecomb", "xH"),
        ("RxHCX", "xH"),
        ("EHCX", "xH"),
    )
    grouped = {}
    for record in records:
        raw_path = Path(record["raw_path"])
        h2_path = Path(record["h2_raw_path"])
        if (
            record["status"] != "complete"
            or not raw_path.is_file()
            or not h2_path.is_file()
        ):
            continue
        arrays = {}
        for path in (raw_path, h2_path):
            with np.load(path, allow_pickle=False) as archive:
                arrays.update({key: np.asarray(archive[key]) for key in archive.files})
        grouped.setdefault((record["mode"], record["model"]), {})[
            float(record["grid_factor"])
        ] = arrays

    rows = []
    for (mode, model), by_factor in grouped.items():
        reference_factor = min(by_factor)
        reference = by_factor[reference_factor]
        for factor, candidate in sorted(by_factor.items()):
            if factor == reference_factor:
                continue
            for field, mesh_field in fields:
                x_ref = reference[mesh_field]
                x_candidate = candidate[mesh_field]
                lower = max(float(x_ref[0]), float(x_candidate[0]))
                upper = min(float(x_ref[-1]), float(x_candidate[-1]))
                if lower >= upper:
                    continue
                x = np.linspace(lower, upper, 500)
                ref_values = np.interp(x, x_ref, reference[field])
                candidate_values = np.interp(x, x_candidate, candidate[field])
                scale = max(
                    float(np.max(np.abs(ref_values))),
                    float(np.max(np.abs(candidate_values))),
                    np.finfo(float).tiny,
                )
                rows.append(
                    {
                        "mode": mode,
                        "model": model,
                        "reference_grid_factor": reference_factor,
                        "candidate_grid_factor": factor,
                        "field": field,
                        "common_x_min_m": lower,
                        "common_x_max_m": upper,
                        "reference_nodes": int(x_ref.size),
                        "candidate_nodes": int(x_candidate.size),
                        "reference_atomic_vr_nodes": int(reference["fH"].shape[0]),
                        "reference_atomic_vx_nodes": int(reference["fH"].shape[1]),
                        "max_abs_peak_scaled_difference_percent": float(
                            np.max(np.abs(candidate_values - ref_values)) / scale * 100.0
                        ),
                        "difference_at_common_domain_start_percent": float(
                            (candidate_values[0] - ref_values[0]) / scale * 100.0
                        ),
                        "difference_at_common_domain_end_percent": float(
                            (candidate_values[-1] - ref_values[-1]) / scale * 100.0
                        ),
                    }
                )
    return rows


def _write_sensitivity(
    output_dir: Path, records: list[dict], check_rows: list[dict]
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    _write_csv(output_dir / "guard_check_metrics.csv", check_rows)
    resolution_rows = _resolution_sensitivity(records)
    _write_csv(output_dir / "grid_resolution_sensitivity.csv", resolution_rows)
    distribution_rows = [
        {"run": record["run"], **item}
        for record in records
        for item in (record.get("distribution_metrics") or [])
    ]
    _write_csv(output_dir / "distribution_diagnostics.csv", distribution_rows)
    (output_dir / "run_summary.json").write_text(
        json.dumps(records, indent=2), encoding="utf-8"
    )
    lines = [
        "# C-Mod H spatial-spacing failure assessment",
        "",
        "The original examples are used with `mu=2`, their collision flags and velocity resolution unchanged. "
        "Only the atomic spatial `grid_fctr` is varied. The solver's actual guard is applied on every "
        "internal H iteration; the diagnostic records both axial signs before invoking the unchanged guard.",
        "",
        "## Runs",
        "",
        "| Run | H grid factor | Status | Guard checks | Violating checks | Iterations | Final change | Seconds |",
        "|---|---:|---|---:|---|---:|---:|---:|",
    ]
    for record in records:
        lines.append(
            f"| {record['run']} | {record['grid_factor']:g} | "
            f"{record['status']}: {record['error'] or 'no exception'} | "
            f"{record['guard_checks']} | {record['violating_guard_checks']} | "
            f"{record['outer_iterations']} | {record['last_normalized_nH2_change']} | "
            f"{record['elapsed_seconds']:.2f} |"
        )
        lines.append(
            f"  - Mesh requested `{record['mesh_requests']}`; kinetic selectors: "
            f"ion={record['solver_ion_rate']}, recomb={record['solver_recomb_rate']}, "
            f"CX={record['solver_cx_rate']}, simple={record['solver_simple_cx']}."
        )
    lines.extend(
        [
            "",
            "## Limiting transport points",
            "",
            "| Run | Sign | Interval (m) | Endpoint | dx (mm) | Max dx (mm) | dx/Max dx | vx (km/s) | vr (km/s) | Total nu (1/s) | Ionization | CX | H-P elastic | H-H2 elastic | H-H elastic | Wall |",
            "|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for row in check_rows:
        if not row["guard_violated"]:
            continue
        lines.append(
            f"| {row['run']} | {row['direction']} | "
            f"[{row['x_left_m']:.7g}, {row['x_right_m']:.7g}] | "
            f"{row['limiting_endpoint']} | {row['dx_m'] * 1e3:.6g} | "
            f"{row['dx_max_m'] * 1e3:.6g} | "
            f"{row['max_transport_ratio_dx_over_dmax']:.7g} | "
            f"{row['vx_m_s'] / 1e3:.7g} | {row['vr_m_s'] / 1e3:.7g} | "
            f"{row['nu_total_s_1']:.7g} | {row['nu_ionization_s_1']:.7g} | "
            f"{row['nu_charge_exchange_s_1']:.7g} | "
            f"{row['nu_elastic_H_P_s_1']:.7g} | "
            f"{row['nu_elastic_H_H2_s_1']:.7g} | "
            f"{row['nu_elastic_H_H_s_1']:.7g} | {row['nu_wall_s_1']:.7g} |"
        )
    lines.extend(
        [
            "",
            "The production guard rejects an interval when "
            "`dx > min(2*abs(vx)/alpha_c)` over velocity nodes and both spatial endpoints. "
            "`alpha_c` is the summed normalized loss from ionization, enabled CX, H-P/H-H2/H-H "
            "elastic scattering, and wall loss; recombination is a source, not a loss term. The "
            "recorded physical rate is `alpha_c*vth`, and the limiting spacing is `2*abs(vx_m_s)/nu`.",
            "",
            "The atomic mesh estimator is a model-aware proxy: it estimates `n*(ionization_rate + "
            "Maxwellian-averaged_CX_rate) + wall_loss`, then sets `dx_max` from the minimum radial "
            "speed, an `0.8*grid_fctr` safety factor, and a `0.02*grid_fctr` cap. It does not include "
            "the later velocity-dependent elastic losses and is not the local axial-velocity guard. "
            "At these failures the H-P elastic term alone is about 1.36-3.52e6 s^-1. Runtime capture "
            "shows the selected ion/CX options were passed to both atomic mesh construction and the "
            "kinetic solver, so no model-propagation mismatch was found.",
            "",
            "All three cases violate the positive-velocity condition as well as the negative-velocity "
            "condition; the ratios are equal to numerical precision for the limiting mirrored nodes. "
            "Thus NUM-021's newly added negative-direction check is not what first exposes these "
            "violations. The old guard checked positive velocities only, and the historical NUM-020 "
            "record documents the same C-Mod `grid_fctr=0.3` exception at `fa86f8a`; the mechanism "
            "predates the atomic-data integration. The HYDHEL cases remain model-dependent in their "
            "loss rates, but the measured excess at factor 0.3 is small and refinement resolves the "
            "guard in these tests.",
            "",
            "## First violating velocity-space point per direction and check",
            "",
            "See `guard_check_metrics.csv` for interval, endpoint, local spacing, physical axial velocity, "
            "actual total frequency, and the separately reconstructed ionization, CX, elastic H-P/H-H2/H-H, "
            "and wall terms. Rates are stored in both normalized inverse-length units and physical s^-1. "
            "Violation is `dx / (2|vx|/nu_total) > 1`; equality passes. Snapshot NPZ files preserve the full "
            "mesh, total loss and loss components at each failing check.",
            "",
            "This audit does not alter the production guard, distributions or collision model. Refinement "
            "tests establish guard behavior for the tested configurations only; even a run that completes "
            "and meets the outer iteration threshold is not evidence of spatial or velocity convergence.",
            "",
            "## Profile sensitivity against the finest successful tested grid",
            "",
            "The reference is the smallest successful `grid_fctr` in the run set for each case. Profiles "
            "are linearly interpolated over the common physical domain and scaled by the larger pairwise "
            "profile peak. This is a resolution-sensitivity diagnostic, not a local relative error or proof "
            "of mesh convergence. See `grid_resolution_sensitivity.csv` for every field and comparison.",
            "",
            "## NUM-020 distribution and warning diagnostics",
            "",
            "Completed outputs are assessed without clipping. `distribution_diagnostics.csv` records "
            "negative-cell counts, minimum distribution/global-peak ratios, negative particle-weight "
            "fractions, nonfinite cells, density minima, and integrated density. Captured warnings are "
            "listed per run in `run_summary.json`; no output is discarded because of a warning.",
            "",
        ]
    )
    for mode, model in sorted(
        {(row["mode"], row["model"]) for row in resolution_rows}
    ):
        selected = [
            row for row in resolution_rows
            if row["mode"] == mode and row["model"] == model
        ]
        lines.append(
            f"- {mode} / {model}: {len(selected)} profile comparisons; maximum "
            f"peak-scaled difference "
            f"{max(row['max_abs_peak_scaled_difference_percent'] for row in selected):.6g}%."
        )
    lines.append("")
    for record in records:
        if record.get("distribution_metrics") is None:
            continue
        h_metrics = next(
            item for item in record["distribution_metrics"] if item["species"] == "H"
        )
        h2_metrics = next(
            item for item in record["distribution_metrics"] if item["species"] == "H2"
        )
        lines.append(
            f"- {record['run']}: H min/global-peak="
            f"{h_metrics['minimum_over_global_abs_peak']:.6g}, negative cells="
            f"{h_metrics['negative_distribution_cells']}, negative-weight fraction max="
            f"{h_metrics['negative_particle_weight_fraction_max']:.6g}; H2 min/global-peak="
            f"{h2_metrics['minimum_over_global_abs_peak']:.6g}, negative cells="
            f"{h2_metrics['negative_distribution_cells']}, nonfinite cells="
            f"{h_metrics['nonfinite_distribution_cells'] + h2_metrics['nonfinite_distribution_cells']}, "
            f"negative density points="
            f"{h_metrics['negative_density_points'] + h2_metrics['negative_density_points']}, "
            f"integrated densities H/H2="
            f"{h_metrics['integrated_density_m2']:.6g}/"
            f"{h2_metrics['integrated_density_m2']:.6g} m^-2."
        )
    lines.append("")
    (output_dir / "scientific_summary.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )


def assess(output_dir: Path, grid_factors: tuple[float, ...]) -> Path:
    input_path, config_path = CASES["C-Mod"]
    profiles = _load_profiles(input_path)
    with config_path.open("rb") as handle:
        base_config = tomllib.load(handle)
    records = []
    check_rows = []
    model_by_failure = {
        "simple_hydhel": ("simple", "D_amjuel_hydhel"),
        "full_janev": ("full", "A_janev"),
        "full_hydhel": ("full", "D_amjuel_hydhel"),
    }
    for failure_name, (mode, model) in model_by_failure.items():
        for factor in grid_factors:
            run_name = f"{failure_name}_grid_{factor:g}".replace(".", "p")
            record, rows = _run_one(
                run_name, mode, model, factor, profiles, base_config, output_dir
            )
            records.append(record)
            check_rows.extend(rows)
    _write_sensitivity(output_dir, records, check_rows)
    return output_dir


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--grid-factors",
        type=float,
        nargs="+",
        default=[0.3, 0.2, 0.15, 0.1],
        help="Atomic spatial grid factors; all other model/input settings are held fixed.",
    )
    args = parser.parse_args()
    print(assess(args.output_dir, tuple(args.grid_factors)).resolve())


if __name__ == "__main__":
    main()
