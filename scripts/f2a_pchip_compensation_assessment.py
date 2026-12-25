"""Offline F2A assessment using saved Task D wall-Maxwellian distributions."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from KN1DPy.common import constants as CONST
from KN1DPy.create_shifted_maxwellian import compensate_distribution_pchip
from KN1DPy.distribution_integration import (
    integrate_distribution_moments,
    total_kinetic_energy_flux,
)
from KN1DPy.make_dvr_dvx import VSpace_Differentials

SOURCE_DIR = ROOT / "Results" / "taskD_wall_maxwellian_assessment"
DEFAULT_OUTPUT = ROOT / "Results" / "f2a_pchip_compensation_assessment"
DEVICES = {"c_mod": "C_Mod", "mast_u": "MAST_U"}
MOMENTS = (
    "density",
    "axial_flux",
    "radial_second",
    "axial_second",
    "axial_second_centered",
    "total_random_energy",
    "axial_energy_flux",
)


def _read_reference_tables():
    with (SOURCE_DIR / "moment_comparison.csv").open(
        newline="", encoding="utf-8"
    ) as stream:
        moments = list(csv.DictReader(stream))
    with (SOURCE_DIR / "device_metadata.csv").open(
        newline="", encoding="utf-8"
    ) as stream:
        metadata = list(csv.DictReader(stream))
    return moments, {row["device"]: row for row in metadata}


def _finite_reference(rows, device, method, domain, quantity):
    matches = [
        row
        for row in rows
        if row["device"] == device
        and row["distribution"] == "exact_sampled"
        and row["method"] == method
        and row["domain"] == domain
        and row["quantity"] == quantity
    ]
    if len(matches) != 1:
        raise ValueError(
            f"Expected one Task D reference for {device}/{method}/{domain}/{quantity}"
        )
    return float(matches[0]["finite_analytic_reference"])


def _raw_moments(distribution, state, method, *, incoming):
    kwargs = {}
    if incoming:
        if method == "center":
            kwargs["axial_indices"] = state["positive_indices"]
        else:
            kwargs["axial_limits"] = (0.0, state["right_face"])
    return integrate_distribution_moments(
        distribution,
        state["vr"],
        state["vx"],
        MOMENTS,
        vdiff=state["vdiff"],
        method=method,
        reference_velocity=None,
        **kwargs,
    )


def _physical_metrics(raw, state):
    density = raw["density"]
    vth = state["vth"]
    mass = state["mass"]
    mean_vx = vth * raw["axial_flux"] / density
    parallel_temperature = (
        mass
        * vth**2
        * raw["axial_second_centered"]
        / (CONST.Q * density)
    )
    perpendicular_temperature = (
        mass * vth**2 * raw["radial_second"] / (2.0 * CONST.Q * density)
    )
    scalar_pressure = (
        mass * vth**2 * raw["total_random_energy"] / (3.0 * CONST.Q)
    )
    stress_xx = (
        mass * vth**2 * raw["axial_second_centered"] / CONST.Q
        - scalar_pressure
    )
    conductive_flux = 0.5 * mass * vth**3 * raw["axial_energy_flux"]
    energy_flux = total_kinetic_energy_flux(
        density,
        mass,
        mean_vx,
        scalar_pressure,
        stress_xx,
        conductive_flux,
        q=CONST.Q,
    )
    return {
        "density": density,
        "particle_flux": vth * raw["axial_flux"],
        "parallel_temperature_eV": parallel_temperature,
        "perpendicular_temperature_eV": perpendicular_temperature,
        "total_kinetic_energy_flux": float(energy_flux),
    }


def _relative_error(value, reference):
    if reference == 0.0:
        return math.nan
    return (value - reference) / reference


def _write_csv(path, rows):
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run(output_dir=DEFAULT_OUTPUT):
    if not SOURCE_DIR.is_dir():
        raise FileNotFoundError(
            f"Saved Task D assessment is unavailable: {SOURCE_DIR}"
        )
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(
            f"Refusing to overwrite an existing F2A output directory: {output_dir}"
        )

    reference_rows, metadata_by_device = _read_reference_tables()
    full_rows = []
    incoming_rows = []
    shape_rows = []
    timing_rows = []
    saved_arrays = {}
    report_devices = {}

    for archive_name, device in DEVICES.items():
        archive_path = SOURCE_DIR / "arrays" / f"{archive_name}.npz"
        with np.load(archive_path) as saved:
            data = {key: np.array(saved[key]) for key in saved.files}
        metadata = metadata_by_device[device]
        vr = np.asarray(data["vr"], dtype=float)
        vx = np.asarray(data["vx"], dtype=float)
        vdiff = VSpace_Differentials(vr, vx)
        state = {
            "vr": vr,
            "vx": vx,
            "vdiff": vdiff,
            "vth": float(data["vth"]),
            "mass": float(metadata["molecule_mass_kg"]),
            "right_face": float(vdiff.vx_right_bound[-1]),
            "positive_indices": np.flatnonzero(vx > 0.0),
        }

        target_density = _finite_reference(
            reference_rows, device, "pchip", "full", "density"
        )
        target_axial_flux = _finite_reference(
            reference_rows, device, "pchip", "full", "axial_particle_flux"
        )
        target_radial_second = _finite_reference(
            reference_rows, device, "pchip", "full", "radial_second_moment"
        )
        target_axial_second = _finite_reference(
            reference_rows, device, "pchip", "full", "axial_second_moment"
        )
        target_momentum = state["mass"] * target_axial_flux
        target_kinetic_energy = (
            0.5 * state["mass"] * (target_radial_second + target_axial_second)
        )
        incoming_reference = {
            quantity: _finite_reference(
                reference_rows,
                device,
                "pchip",
                "incoming_physical_halfspace",
                quantity,
            )
            for quantity in (
                "density",
                "axial_particle_flux",
                "parallel_temperature_eV",
                "perpendicular_temperature_eV",
                "total_kinetic_energy_flux",
            )
        }
        source_distributions = {
            "exact_sampled": np.asarray(
                data["exact_sampled_full_parent"], dtype=float
            ),
            "center_compensated": np.asarray(
                data["compensated_pressure_amplitude_parent"], dtype=float
            ),
        }
        start = time.perf_counter()
        pchip_compensated, diagnostics = compensate_distribution_pchip(
            source_distributions["exact_sampled"],
            vdiff,
            vr,
            vx,
            state["vth"],
            state["mass"],
            target_density,
            target_momentum,
            target_kinetic_energy,
            use_center_seed=True,
        )
        compensation_seconds = time.perf_counter() - start
        source_distributions["pchip_compensated"] = pchip_compensated
        report_devices[device] = {
            "target_density_m3": target_density,
            "target_axial_momentum_kg_m2_s": target_momentum,
            "target_kinetic_energy_density_J_m3": target_kinetic_energy,
            "pchip_compensation_seconds": compensation_seconds,
            "pchip_iterations": diagnostics.iterations,
            "pchip_reconstructions": diagnostics.pchip_reconstructions,
            "pchip_density_scale": diagnostics.normalization_factor,
            "normalized_velocity_residual": (
                diagnostics.normalized_velocity_residual
            ),
            "normalized_energy_residual": diagnostics.normalized_energy_residual,
        }

        exact = source_distributions["exact_sampled"]
        volume = vdiff.volume
        shape_denominator = float(np.sum(np.abs(exact) * volume))
        if shape_denominator <= 0.0:
            raise ValueError(f"{device}: exact sampled distribution is empty")
        for distribution_name, distribution in source_distributions.items():
            saved_arrays[f"{archive_name}_{distribution_name}"] = distribution
            shape_l1 = float(
                np.sum(np.abs(distribution - exact) * volume) / shape_denominator
            )
            shape_rows.append(
                {
                    "device": device,
                    "distribution": distribution_name,
                    "center_volume_weighted_L1_change_vs_exact": shape_l1,
                    "max_sample": float(np.max(distribution)),
                    "min_sample": float(np.min(distribution)),
                }
            )

        for distribution_name, distribution in source_distributions.items():
            for method in ("center", "pchip"):
                start = time.perf_counter()
                raw = _raw_moments(distribution, state, method, incoming=False)
                full_seconds = time.perf_counter() - start
                density = raw["density"]
                momentum = state["mass"] * state["vth"] * raw["axial_flux"]
                kinetic_energy = (
                    0.5
                    * state["mass"]
                    * state["vth"] ** 2
                    * (raw["radial_second"] + raw["axial_second"])
                )
                momentum_scale = math.sqrt(
                    max(2.0 * state["mass"] * target_density * target_kinetic_energy,
                        np.finfo(float).tiny)
                )
                full_rows.append(
                    {
                        "device": device,
                        "distribution": distribution_name,
                        "method": method,
                        "density_m3": density,
                        "density_relative_error": _relative_error(
                            density, target_density
                        ),
                        "axial_momentum_kg_m2_s": momentum,
                        "momentum_error_over_characteristic": (
                            (momentum - target_momentum) / momentum_scale
                        ),
                        "kinetic_energy_density_J_m3": kinetic_energy,
                        "kinetic_energy_relative_error": _relative_error(
                            kinetic_energy, target_kinetic_energy
                        ),
                        "integration_seconds": full_seconds,
                        "pchip_iterations": (
                            diagnostics.iterations
                            if distribution_name == "pchip_compensated"
                            else ""
                        ),
                        "pchip_reconstructions": (
                            diagnostics.pchip_reconstructions
                            if distribution_name == "pchip_compensated"
                            else ""
                        ),
                    }
                )
                start = time.perf_counter()
                half_raw = _raw_moments(
                    distribution, state, method, incoming=True
                )
                half_seconds = time.perf_counter() - start
                half = _physical_metrics(half_raw, state)
                incoming_rows.append(
                    {
                        "device": device,
                        "distribution": distribution_name,
                        "method": method,
                        "density_m3": half["density"],
                        "density_relative_error": _relative_error(
                            half["density"], incoming_reference["density"]
                        ),
                        "particle_flux_m2_s": half["particle_flux"],
                        "particle_flux_relative_error": _relative_error(
                            half["particle_flux"],
                            incoming_reference["axial_particle_flux"],
                        ),
                        "parallel_temperature_eV": half[
                            "parallel_temperature_eV"
                        ],
                        "parallel_temperature_relative_error": _relative_error(
                            half["parallel_temperature_eV"],
                            incoming_reference["parallel_temperature_eV"],
                        ),
                        "perpendicular_temperature_eV": half[
                            "perpendicular_temperature_eV"
                        ],
                        "perpendicular_temperature_relative_error": _relative_error(
                            half["perpendicular_temperature_eV"],
                            incoming_reference["perpendicular_temperature_eV"],
                        ),
                        "total_kinetic_energy_flux_W_m2": half[
                            "total_kinetic_energy_flux"
                        ],
                        "energy_flux_relative_error": _relative_error(
                            half["total_kinetic_energy_flux"],
                            incoming_reference["total_kinetic_energy_flux"],
                        ),
                        "integration_seconds": half_seconds,
                    }
                )
                timing_rows.append(
                    {
                        "device": device,
                        "distribution": distribution_name,
                        "method": method,
                        "full_moment_seconds": full_seconds,
                        "incoming_moment_seconds": half_seconds,
                    }
                )

        saved_arrays[f"{archive_name}_vr"] = vr
        saved_arrays[f"{archive_name}_vx"] = vx

    output_dir.mkdir(parents=True)
    np.savez_compressed(output_dir / "distributions_and_grids.npz", **saved_arrays)
    _write_csv(output_dir / "full_space_target_moments.csv", full_rows)
    _write_csv(output_dir / "incoming_halfspace_moments.csv", incoming_rows)
    _write_csv(output_dir / "distribution_shape_changes.csv", shape_rows)
    _write_csv(output_dir / "integration_timings.csv", timing_rows)
    (output_dir / "metadata.json").write_text(
        json.dumps(
            {
                "source": "Saved Task D Maxwellian arrays and analytical references",
                "source_directory": str(SOURCE_DIR),
                "devices": report_devices,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    _write_report(output_dir / "report.md", full_rows, incoming_rows, shape_rows,
                  report_devices)
    return output_dir


def _write_report(path, full_rows, incoming_rows, shape_rows, devices):
    lines = [
        "# F2A PCHIP compensation assessment",
        "",
        "Inputs are the saved Task D C-Mod and MAST-U wall Maxwellians. No kinetic "
        "simulation was run. Full-space targets and incoming-half analytical "
        "references are the finite-domain Task D references. PCHIP moments use "
        "the production integration backend; center incoming moments use positive "
        "velocity cells.",
        "",
        "## Solver results",
        "",
        "| Device | Iterations | PCHIP reconstructions | Runtime (s) | Shape density scale |",
        "|---|---:|---:|---:|---:|",
    ]
    for device, result in devices.items():
        lines.append(
            f"| {device} | {result['pchip_iterations']} | "
            f"{result['pchip_reconstructions']} | "
            f"{result['pchip_compensation_seconds']:.6g} | "
            f"{result['pchip_density_scale']:.9g} |"
        )
    lines.extend(
        [
            "",
            "## Full-space targeted moment relative errors",
            "",
            "| Device | Distribution | Method | Density | Axial momentum / characteristic | Kinetic energy |",
            "|---|---|---|---:|---:|---:|",
        ]
    )
    for row in full_rows:
        lines.append(
            f"| {row['device']} | {row['distribution']} | {row['method']} | "
            f"{row['density_relative_error']:.3e} | "
            f"{row['momentum_error_over_characteristic']:.3e} | "
            f"{row['kinetic_energy_relative_error']:.3e} |"
        )
    lines.extend(
        [
            "",
            "## Incoming-half analytical comparison",
            "",
            "| Device | Distribution | Method | Density rel. error | Flux rel. error | Tparallel rel. error | Tperp rel. error | Energy-flux rel. error |",
            "|---|---|---|---:|---:|---:|---:|---:|",
        ]
    )
    for row in incoming_rows:
        lines.append(
            f"| {row['device']} | {row['distribution']} | {row['method']} | "
            f"{row['density_relative_error']:.3e} | "
            f"{row['particle_flux_relative_error']:.3e} | "
            f"{row['parallel_temperature_relative_error']:.3e} | "
            f"{row['perpendicular_temperature_relative_error']:.3e} | "
            f"{row['energy_flux_relative_error']:.3e} |"
        )
    lines.extend(
        [
            "",
            "## Shape and positivity",
            "",
            "| Device | Distribution | Volume-weighted L1 change vs exact | Minimum sample |",
            "|---|---|---:|---:|",
        ]
    )
    for row in shape_rows:
        lines.append(
            f"| {row['device']} | {row['distribution']} | "
            f"{row['center_volume_weighted_L1_change_vs_exact']:.6g} | "
            f"{row['min_sample']:.6e} |"
        )
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT,
        help="new output directory (must not already exist)",
    )
    args = parser.parse_args()
    print(run(args.output_dir))


if __name__ == "__main__":
    main()
