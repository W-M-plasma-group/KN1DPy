"""Verify production CENTER/PCHIP Maxwellian construction against analytics."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys
import time
import warnings

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from KN1DPy.common import constants as CONST
from KN1DPy.create_shifted_maxwellian import (
    PchipCompensationError,
    create_shifted_maxwellian,
)
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from scripts import f2b_shifted_maxwellian_assessment as f2b
from scripts import f2d2_velocity_grid_resolution_assessment as f2d2

SOURCE_DIR = ROOT / "Results" / "taskD_wall_maxwellian_assessment"
DEFAULT_OUTPUT = ROOT / "Results" / "f3_pchip_maxwellian_activation_assessment"
DEVICES = {"C_Mod": "c_mod", "MAST_U": "mast_u"}
CONSTRUCTOR_NVR = (10, 16, 24, 32, 48, 64, 80, 96, 128)
METHODS = ("center", "pchip")
DOMAINS = ("full", "positive", "negative")


def _write_csv(path, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _load_device_data(archive_name):
    with np.load(SOURCE_DIR / "arrays" / f"{archive_name}.npz") as saved:
        data = {key: np.array(saved[key]) for key in saved.files}
    vr = np.asarray(data["vr"], dtype=float)
    vx = np.asarray(data["vx"], dtype=float)
    vdiff = VSpace_Differentials(vr, vx)
    extent = float(vdiff.vx_right_bound[-1])
    return data, extent


def _case_temperature_and_drift(case, alpha, drift_over_vth, tnorm, vth):
    temperature = 2.0 * tnorm / alpha
    drift = drift_over_vth * vth
    return case, float(temperature), float(drift)


def _physical_target(state, temperature, drift, alpha):
    mass = state["mass"]
    vth = state["vth"]
    return {
        "density": 1.0,
        "axial_momentum": mass * drift,
        "kinetic_energy": (
            0.5 * mass * drift**2 + 1.5 * CONST.Q * temperature
        ),
        "normalized_second_moment": drift**2 / vth**2 + 3.0 / (2.0 * alpha),
    }


def _moment_row(
    distribution,
    *,
    state,
    reference,
    target,
    method,
    domain,
    assessment,
    device,
    case,
    grid_name,
    nvr,
    distribution_name,
):
    moments = f2b._integrate(distribution, state, method, domain)
    analytical = reference[domain]
    physical = f2b._physical_metrics(moments, state)
    reference_physical = f2b._physical_metrics(analytical, state)
    row = {
        "assessment": assessment,
        "device": device,
        "grid": grid_name,
        "nvr": nvr,
        "nvx": 2 * nvr,
        "case": case,
        "distribution": distribution_name,
        "integration_method": method,
        "domain": domain,
        "density": physical["density"],
        "density_relative_to_finite_analytic": f2b._relative(
            physical["density"], reference_physical["density"]
        ),
        "signed_particle_flux": physical["particle_flux"],
        "particle_flux_relative_to_finite_analytic": f2b._relative(
            physical["particle_flux"], reference_physical["particle_flux"]
        ),
        "parallel_temperature_eV": physical["parallel_temperature_eV"],
        "parallel_temperature_relative_to_finite_analytic": f2b._relative(
            physical["parallel_temperature_eV"],
            reference_physical["parallel_temperature_eV"],
        ),
        "perpendicular_temperature_eV": physical[
            "perpendicular_temperature_eV"
        ],
        "perpendicular_temperature_relative_to_finite_analytic": f2b._relative(
            physical["perpendicular_temperature_eV"],
            reference_physical["perpendicular_temperature_eV"],
        ),
        "total_kinetic_energy_flux": physical["total_kinetic_energy_flux"],
        "energy_flux_relative_to_finite_analytic": f2b._relative(
            physical["total_kinetic_energy_flux"],
            reference_physical["total_kinetic_energy_flux"],
        ),
        "minimum_sample": float(np.min(distribution)),
        "negative_sample_count": int(np.count_nonzero(distribution < 0.0)),
        "zero_sample_count": int(np.count_nonzero(distribution == 0.0)),
    }
    if domain == "full":
        actual_momentum = (
            state["mass"] * state["vth"] * moments["axial_flux"]
        )
        actual_energy = (
            0.5
            * state["mass"]
            * state["vth"] ** 2
            * (moments["radial_second"] + moments["axial_second"])
        )
        momentum_scale = (
            state["mass"]
            * state["vth"]
            * math.sqrt(max(target["normalized_second_moment"], 1e-300))
        )
        row.update(
            {
                "target_density": target["density"],
                "target_density_relative_residual": (
                    moments["density"] / target["density"] - 1.0
                ),
                "target_axial_momentum": target["axial_momentum"],
                "target_axial_momentum_error_over_characteristic": (
                    actual_momentum - target["axial_momentum"]
                )
                / momentum_scale,
                "target_total_kinetic_energy": target["kinetic_energy"],
                "target_total_kinetic_energy_relative_residual": (
                    actual_energy / target["kinetic_energy"] - 1.0
                ),
            }
        )
    return row


def _evaluate(
    distribution,
    *,
    state,
    reference,
    target,
    assessment,
    device,
    case,
    grid_name,
    nvr,
    distribution_name,
):
    full_rows = []
    half_rows = []
    for method in METHODS:
        for domain in DOMAINS:
            row = _moment_row(
                distribution,
                state=state,
                reference=reference,
                target=target,
                method=method,
                domain=domain,
                assessment=assessment,
                device=device,
                case=case,
                grid_name=grid_name,
                nvr=nvr,
                distribution_name=distribution_name,
            )
            (full_rows if domain == "full" else half_rows).append(row)
    return full_rows, half_rows


def _run_grid_case(
    *,
    device,
    grid_name,
    nvr,
    vr,
    vx,
    metadata,
    cases,
    metric_rows,
    halfspace_rows,
    shape_rows,
    solver_rows,
    failure_rows,
    warning_rows,
    arrays,
    grid_rows,
    grid_tnorm,
    mu,
):
    vdiff = VSpace_Differentials(vr, vx)
    grid_metadata = dict(metadata)
    grid_metadata["TnormM_eV"] = float(grid_tnorm)
    grid_metadata["vth_m_s"] = math.sqrt(
        2.0
        * CONST.Q
        * float(grid_tnorm)
        / (float(mu) * CONST.H_MASS)
    )
    metadata = grid_metadata
    state = f2b._make_state(vr, vx, vdiff, grid_metadata)
    grid_key = f"{device}_{grid_name}_n{nvr}".replace("-", "_")
    arrays[f"{grid_key}_vr"] = vr
    arrays[f"{grid_key}_vx"] = vx
    positive = np.flatnonzero(vx > 0.0)
    negative = np.flatnonzero(vx < 0.0)
    near_zero_spacing = float(vx[positive[0]] - vx[negative[-1]])
    grid_rows.append(
        {
            "device": device,
            "grid": grid_name,
            "grid_Tnorm_eV": float(grid_tnorm),
            "nvr": int(vr.size),
            "nvx": int(vx.size),
            "Tnorm_eV": float(grid_tnorm),
            "vth_m_s": state["vth"],
            "near_zero_radial_center_normalized": float(vr[0]),
            "near_zero_radial_center_m_s": float(vr[0] * state["vth"]),
            "near_zero_axial_spacing_normalized": near_zero_spacing,
            "near_zero_axial_spacing_m_s": near_zero_spacing * state["vth"],
            "radial_outer_face_normalized": float(vdiff.vr_right_bound[-1]),
            "axial_left_face_normalized": float(vdiff.vx_left_bound[0]),
            "axial_right_face_normalized": float(vdiff.vx_right_bound[-1]),
        }
    )

    for case_name, alpha, drift_over_vth in cases:
        case, temperature, drift = _case_temperature_and_drift(
            case_name,
            alpha,
            drift_over_vth,
            float(metadata["TnormM_eV"]),
            state["vth"],
        )
        exact = f2b._maxwellian(state, 1.0, alpha, drift_over_vth)
        reference = f2b._analytic_references(
            state, 1.0, alpha, drift_over_vth
        )
        target = _physical_target(state, temperature, drift, alpha)
        arrays[f"{grid_key}_{case}_exact_sampled"] = exact

        distributions = {"exact_sampled": exact}
        center_start = time.perf_counter()
        center = create_shifted_maxwellian(
            vr,
            vx,
            np.array([temperature]),
            np.array([drift]),
            int(float(metadata["mu"])),
            2,
            float(metadata["TnormM_eV"]),
            distribution_integration="center",
        )[:, :, 0]
        center_seconds = time.perf_counter() - center_start
        distributions["center_compensated"] = center
        arrays[f"{grid_key}_{case}_center_compensated"] = center

        pchip_start = time.perf_counter()
        try:
            with warnings.catch_warnings(record=True) as captured:
                warnings.simplefilter("always")
                try:
                    pchip = create_shifted_maxwellian(
                        vr,
                        vx,
                        np.array([temperature]),
                        np.array([drift]),
                        int(float(metadata["mu"])),
                        2,
                        float(metadata["TnormM_eV"]),
                        distribution_integration="pchip",
                    )[:, :, 0]
                finally:
                    f2b._record_warnings(
                        captured,
                        warning_rows,
                        assessment="production_maxwellian_construction",
                        device=device,
                        case_name=case,
                        nvr=int(vr.size),
                        operation="PCHIP production constructor",
                    )
        except (
            PchipCompensationError,
            ValueError,
            FloatingPointError,
            RuntimeError,
        ) as error:
            elapsed = time.perf_counter() - pchip_start
            failure_rows.append(
                {
                    "device": device,
                    "grid": grid_name,
                    "nvr": int(vr.size),
                    "case": case,
                    "error_type": type(error).__name__,
                    "error": str(error),
                }
            )
            solver_rows.append(
                {
                    "device": device,
                    "grid": grid_name,
                    "nvr": int(vr.size),
                    "case": case,
                    "method": "pchip",
                    "status": "failed",
                    "runtime_seconds": elapsed,
                    "error_type": type(error).__name__,
                    "error": str(error),
                }
            )
        else:
            pchip_seconds = time.perf_counter() - pchip_start
            distributions["pchip_compensated"] = pchip
            arrays[f"{grid_key}_{case}_pchip_compensated"] = pchip
            solver_rows.append(
                {
                    "device": device,
                    "grid": grid_name,
                    "nvr": int(vr.size),
                    "case": case,
                    "method": "pchip",
                    "status": "success",
                    "runtime_seconds": pchip_seconds,
                    "minimum_sample": float(np.min(pchip)),
                    "negative_sample_count": int(
                        np.count_nonzero(pchip < 0.0)
                    ),
                    "zero_sample_count": int(np.count_nonzero(pchip == 0.0)),
                }
            )

        solver_rows.append(
            {
                "device": device,
                "grid": grid_name,
                "nvr": int(vr.size),
                "case": case,
                "method": "center",
                "status": "success",
                "runtime_seconds": center_seconds,
                "minimum_sample": float(np.min(center)),
                "negative_sample_count": int(np.count_nonzero(center < 0.0)),
                "zero_sample_count": int(np.count_nonzero(center == 0.0)),
            }
        )
        exact_density_center = f2b._integrate(
            exact, state, "center", "full"
        )["density"]
        for distribution_name, distribution in distributions.items():
            center_density = f2b._integrate(
                distribution, state, "center", "full"
            )["density"]
            shape_rows.append(
                {
                    "device": device,
                    "grid": grid_name,
                    "nvr": int(vr.size),
                    "case": case,
                    "distribution": distribution_name,
                    "amplitude_independent_volume_weighted_L1_vs_exact": (
                        f2b._shape_change(
                            distribution,
                            exact,
                            center_density,
                            exact_density_center,
                            vdiff.volume,
                        )
                    ),
                    "minimum_sample": float(np.min(distribution)),
                    "maximum_sample": float(np.max(distribution)),
                    "negative_sample_count": int(
                        np.count_nonzero(distribution < 0.0)
                    ),
                    "nonnegative": bool(np.all(distribution >= 0.0)),
                }
            )
            with warnings.catch_warnings(record=True) as captured:
                warnings.simplefilter("always")
                full, halves = _evaluate(
                    distribution,
                    state=state,
                    reference=reference,
                    target=target,
                    assessment="production_maxwellian_construction",
                    device=device,
                    case=case,
                    grid_name=grid_name,
                    nvr=int(vr.size),
                    distribution_name=distribution_name,
                )
            f2b._record_warnings(
                captured,
                warning_rows,
                assessment="production_maxwellian_construction",
                device=device,
                case_name=case,
                nvr=int(vr.size),
                operation=f"{distribution_name} moment evaluation",
            )
            metric_rows.extend(full)
            halfspace_rows.extend(halves)


def _write_report(path, grid_rows, metric_rows, solver_rows, failures, warnings_rows):
    pchip_rows = [
        row for row in solver_rows
        if row["method"] == "pchip"
        and row["status"] == "success"
        and int(row["negative_sample_count"]) == 0
        and any(
            metric["device"] == row["device"]
            and metric["grid"] == row["grid"]
            and metric["case"] == row["case"]
            and metric["nvr"] == row["nvr"]
            and metric["distribution"] == "pchip_compensated"
            and metric["integration_method"] == "pchip"
            and metric["domain"] == "full"
            and abs(float(metric["target_density_relative_residual"])) <= 1e-8
            and abs(
                float(
                    metric[
                        "target_axial_momentum_error_over_characteristic"
                    ]
                )
            ) <= 1e-8
            and abs(
                float(
                    metric[
                        "target_total_kinetic_energy_relative_residual"
                    ]
                )
            ) <= 1e-8
            for metric in metric_rows
        )
    ]
    max_residuals = {}
    for field in (
        "target_density_relative_residual",
        "target_axial_momentum_error_over_characteristic",
        "target_total_kinetic_energy_relative_residual",
    ):
        values = [
            abs(float(row[field]))
            for row in metric_rows
            if row["distribution"] == "pchip_compensated"
            and row["integration_method"] == "pchip"
            and row["domain"] == "full"
            and row.get(field) not in ("", "nan")
        ]
        max_residuals[field] = max(values, default=math.nan)

    lines = [
        "# F3 PCHIP Maxwellian-construction activation assessment",
        "",
        "This offline assessment calls the production `create_shifted_maxwellian` "
        "with CENTER and PCHIP selected explicitly. It compares exact sampled, "
        "production CENTER, and production PCHIP distributions with independent "
        "finite-domain Gaussian moments and the infinite-domain physical targets. "
        "No kinetic simulation was run.",
        "",
        f"- Tested {len(grid_rows)} device/grid combinations and "
        f"{len(pchip_rows)} successful PCHIP constructions; "
        f"{len(failures)} PCHIP failures were retained.",
        f"- Maximum PCHIP-integrated full-space residuals: density "
        f"`{max_residuals['target_density_relative_residual']:.3e}`, "
        f"characteristic-scaled momentum "
        f"`{max_residuals['target_axial_momentum_error_over_characteristic']:.3e}`, "
        f"total kinetic energy "
        f"`{max_residuals['target_total_kinetic_energy_relative_residual']:.3e}`.",
        f"- Captured {len(warnings_rows)} grouped warning records covering "
        f"{sum(int(row['occurrences']) for row in warnings_rows)} occurrences.",
        "",
        "The rows retain both integrations for full-space and positive/negative "
        "half-space density, particle flux, directional temperatures and total "
        "kinetic-energy flux. `shape_comparison.csv` uses a volume-weighted "
        "amplitude-independent L1 difference from the exact sampled Maxwellian.",
        "",
        "## Lowest tested fully successful PCHIP grid",
        "",
        "| Device | Case | Lowest tested grid with successful PCHIP construction |",
        "|---|---|---:|",
    ]
    for device in DEVICES:
        cases = sorted({row["case"] for row in solver_rows if row["device"] == device})
        for case in cases:
            successful = [
                row
                for row in pchip_rows
                if row["device"] == device
                and row["case"] == case
                and row["grid"] != "saved_production_grid"
            ]
            minimum = min(
                (int(row["nvr"]) for row in successful),
                default=None,
            )
            lines.append(
                f"| {device} | {case} | "
                f"{minimum if minimum is not None else 'not reached'} |"
            )
    lines.extend(
        [
            "",
            "See `grid_summary.csv`, `full_space_moments.csv`, "
            "`halfspace_moments.csv`, `shape_comparison.csv`, "
            "`solver_timings.csv`, `failures.csv`, `warnings.csv`, and "
            "`distributions.npz` for the retained numerical results.",
            "",
        ]
    )
    if failures:
        lines.extend(["## PCHIP failures", ""])
        lines.extend(
            f"- `{row['device']}/{row['grid']}/nvr={row['nvr']}/{row['case']}`: "
            f"{row['error_type']}: {row['error']}"
            for row in failures
        )
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def run(output_dir=DEFAULT_OUTPUT):
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(
            f"Refusing to overwrite an existing F3 assessment: {output_dir}"
        )

    metadata_by_device = f2b._read_metadata()
    full_rows = []
    halfspace_rows = []
    shape_rows = []
    solver_rows = []
    failure_rows = []
    warning_rows = []
    grid_rows = []
    arrays = {}

    for device, archive_name in DEVICES.items():
        metadata = metadata_by_device[device]
        data, _ = _load_device_data(archive_name)
        saved_vr = np.asarray(data["vr"], dtype=float)
        saved_vx = np.asarray(data["vx"], dtype=float)
        destination, _, _, mu, energy_bins = f2d2._load_device_inputs(
            device, "center"
        )
        temperature_profile = destination["grid"]["Ti"]
        wall_temperature = (
            2.0
            * float(metadata["TnormM_eV"])
            / float(metadata["maxwellian_exponent_parameter_a"])
        )
        grids = [
            (
                "saved_production_grid",
                saved_vr,
                saved_vx,
                float(metadata["TnormM_eV"]),
                float(metadata["mu"]),
            ),
        ]
        for nvr in CONSTRUCTOR_NVR:
            vx, vr, grid_tnorm = f2d2._grid_from_constructor(
                nvr, temperature_profile, energy_bins
            )
            grids.append(
                (
                    f"constructor_n{nvr}",
                    vr,
                    vx,
                    float(grid_tnorm),
                    float(mu),
                )
            )
        for grid_name, vr, vx, grid_tnorm, grid_mu in grids:
            alpha_wall = 2.0 * grid_tnorm / wall_temperature
            cases = f2b._case_definitions(alpha_wall)
            _run_grid_case(
                device=device,
                grid_name=grid_name,
                nvr=int(vr.size),
                vr=vr,
                vx=vx,
                metadata=metadata,
                cases=cases,
                metric_rows=full_rows,
                halfspace_rows=halfspace_rows,
                shape_rows=shape_rows,
                solver_rows=solver_rows,
                failure_rows=failure_rows,
                warning_rows=warning_rows,
                arrays=arrays,
                grid_rows=grid_rows,
                grid_tnorm=grid_tnorm,
                mu=grid_mu,
            )

    output_dir.mkdir(parents=True)
    _write_csv(output_dir / "grid_summary.csv", grid_rows)
    _write_csv(output_dir / "full_space_moments.csv", full_rows)
    _write_csv(output_dir / "halfspace_moments.csv", halfspace_rows)
    _write_csv(output_dir / "shape_comparison.csv", shape_rows)
    _write_csv(output_dir / "solver_timings.csv", solver_rows)
    _write_csv(output_dir / "failures.csv", failure_rows)
    _write_csv(output_dir / "warnings.csv", warning_rows)
    np.savez_compressed(output_dir / "distributions.npz", **arrays)
    metadata = {
        "constructor_nvr_values": list(CONSTRUCTOR_NVR),
        "saved_production_grid_included": True,
        "grid_count": len(grid_rows),
        "case_count": len(
            {
                (row["device"], row["grid"], row["case"])
                for row in solver_rows
            }
        ),
        "pchip_success_count": len([
            row for row in solver_rows
            if row["method"] == "pchip" and row["status"] == "success"
        ]),
        "pchip_failure_count": len(failure_rows),
        "warning_record_count": len(warning_rows),
        "warning_occurrence_count": sum(
            int(row["occurrences"]) for row in warning_rows
        ),
        "output_files": [
            "grid_summary.csv",
            "full_space_moments.csv",
            "halfspace_moments.csv",
            "shape_comparison.csv",
            "solver_timings.csv",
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
        full_rows,
        solver_rows,
        failure_rows,
        warning_rows,
    )
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    print(json.dumps(run(args.output_dir), indent=2))


if __name__ == "__main__":
    main()
