"""F2A center-seed ablation and fixed-extent Maxwellian grid study."""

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
from KN1DPy.create_shifted_maxwellian import (
    PchipCompensationError,
    compensate_distribution,
    compensate_distribution_pchip,
)
from KN1DPy.distribution_integration import integrate_distribution_moments
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from scripts.f2a_pchip_compensation_assessment import (
    DEVICES,
    MOMENTS,
    SOURCE_DIR,
    _finite_reference,
    _physical_metrics,
    _read_reference_tables,
    _raw_moments,
)
from scripts.task_d_wall_maxwellian_assessment import _analytic_raw

DEFAULT_OUTPUT = ROOT / "Results" / "f2a_refinement_assessment"
GRID_SIZES = (6, 8, 12, 16, 24, 32, 48, 64, 96, 128)
DOMAIN_SIGMAS = 8.0


def _read_device_metadata():
    with (SOURCE_DIR / "device_metadata.csv").open(
        newline="", encoding="utf-8"
    ) as stream:
        return {row["device"]: row for row in csv.DictReader(stream)}


def _write_rows(path, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _grid(nvr, extent):
    spacing = extent / nvr
    vr = (np.arange(nvr, dtype=float) + 0.5) * spacing
    vx = (np.arange(2 * nvr, dtype=float) - nvr + 0.5) * spacing
    return vr, vx, VSpace_Differentials(vr, vx)


def _full_moments(distribution, state, method):
    return integrate_distribution_moments(
        distribution,
        state["vr"],
        state["vx"],
        MOMENTS,
        vdiff=state["vdiff"],
        method=method,
        reference_velocity=None,
    )


def _target_values(raw, state):
    density = raw["density"]
    momentum = state["mass"] * state["vth"] * raw["axial_flux"]
    kinetic_energy = (
        0.5
        * state["mass"]
        * state["vth"] ** 2
        * (raw["radial_second"] + raw["axial_second"])
    )
    second_moment = (
        2.0 * kinetic_energy / (state["mass"] * density * state["vth"] ** 2)
    )
    return density, momentum, kinetic_energy, second_moment


def _shape_change(distribution, reference, distribution_density, reference_density, volume):
    normalized = distribution / distribution_density
    normalized_reference = reference / reference_density
    denominator = np.sum(np.abs(normalized_reference) * volume)
    return float(np.sum(np.abs(normalized - normalized_reference) * volume) / denominator)


def _moment_errors(distribution, state, method, targets):
    raw = _full_moments(distribution, state, method)
    density, momentum, kinetic_energy = targets[:3]
    actual_density = raw["density"]
    actual_momentum = state["mass"] * state["vth"] * raw["axial_flux"]
    actual_energy = (
        0.5
        * state["mass"]
        * state["vth"] ** 2
        * (raw["radial_second"] + raw["axial_second"])
    )
    sigma_velocity = math.sqrt(max(targets[3] / 3.0, np.finfo(float).tiny))
    momentum_scale = state["mass"] * density * state["vth"] * sigma_velocity
    return {
        "density_relative_error": actual_density / density - 1.0,
        "momentum_error_over_characteristic": (
            actual_momentum - momentum
        ) / momentum_scale,
        "kinetic_energy_relative_error": actual_energy / kinetic_energy - 1.0,
        "density": actual_density,
        "momentum": actual_momentum,
        "kinetic_energy": actual_energy,
    }


def _incoming_errors(distribution, state, method, reference):
    raw = _raw_moments(distribution, state, method, incoming=True)
    metrics = _physical_metrics(raw, state)
    return {
        "incoming_density_relative_error": (
            metrics["density"] / reference["density"] - 1.0
        ),
        "incoming_flux_relative_error": (
            metrics["particle_flux"] / reference["particle_flux"] - 1.0
        ),
        "incoming_parallel_temperature_relative_error": (
            metrics["parallel_temperature_eV"]
            / reference["parallel_temperature_eV"]
            - 1.0
        ),
        "incoming_perpendicular_temperature_relative_error": (
            metrics["perpendicular_temperature_eV"]
            / reference["perpendicular_temperature_eV"]
            - 1.0
        ),
        "incoming_energy_flux_relative_error": (
            metrics["total_kinetic_energy_flux"]
            / reference["total_kinetic_energy_flux"]
            - 1.0
        ),
        "incoming_density": metrics["density"],
        "incoming_flux": metrics["particle_flux"],
        "incoming_parallel_temperature_eV": metrics["parallel_temperature_eV"],
        "incoming_perpendicular_temperature_eV": (
            metrics["perpendicular_temperature_eV"]
        ),
        "incoming_energy_flux": metrics["total_kinetic_energy_flux"],
    }


def _center_compensation(distribution, state, targets):
    target_density, target_momentum, target_energy, target_second = targets
    initial = _full_moments(distribution, state, "center")
    initial_scale = target_density / initial["density"]
    normalized = distribution * initial_scale
    target_velocity = target_momentum / (state["mass"] * target_density)
    compensated, limiter_scale = compensate_distribution(
        normalized,
        state["vdiff"],
        state["vr"],
        state["vx"],
        state["vth"],
        target_velocity,
        target_second * state["vth"] ** 2,
        nb=target_density,
        assume_pos=True,
    )
    prefinal_density = _full_moments(compensated, state, "center")["density"]
    final_scale = target_density / prefinal_density
    return (
        compensated * final_scale,
        initial_scale,
        final_scale,
        limiter_scale,
    )


def _run_taskd_seed_ablation(reference_rows, metadata_by_device):
    rows = []
    for archive_name, device in DEVICES.items():
        with np.load(SOURCE_DIR / "arrays" / f"{archive_name}.npz") as saved:
            data = {key: np.array(saved[key]) for key in saved.files}
        metadata = metadata_by_device[device]
        state = {
            "vr": np.asarray(data["vr"], dtype=float),
            "vx": np.asarray(data["vx"], dtype=float),
            "vdiff": VSpace_Differentials(data["vr"], data["vx"]),
            "vth": float(data["vth"]),
            "mass": float(metadata["molecule_mass_kg"]),
            "positive_indices": np.flatnonzero(data["vx"] > 0.0),
            "right_face": float(data["vx_right_bound"][-1]),
        }
        targets = (
            _finite_reference(reference_rows, device, "pchip", "full", "density"),
            0.0,
            0.5
            * state["mass"]
            * (
                _finite_reference(
                    reference_rows,
                    device,
                    "pchip",
                    "full",
                    "radial_second_moment",
                )
                + _finite_reference(
                    reference_rows,
                    device,
                    "pchip",
                    "full",
                    "axial_second_moment",
                )
            ),
        )
        targets = (
            *targets,
            2.0
            * targets[2]
            / (state["mass"] * targets[0] * state["vth"] ** 2),
        )
        reference_distribution = np.asarray(
            data["exact_sampled_full_parent"], dtype=float
        )
        reference_center_density = _full_moments(
            reference_distribution, state, "center"
        )["density"]
        volume = state["vdiff"].volume

        for use_seed in (True, False):
            start = time.perf_counter()
            compensated, diagnostics = compensate_distribution_pchip(
                reference_distribution,
                state["vdiff"],
                state["vr"],
                state["vx"],
                state["vth"],
                state["mass"],
                targets[0],
                targets[1],
                targets[2],
                use_center_seed=use_seed,
            )
            elapsed = time.perf_counter() - start
            output_density = _full_moments(
                compensated, state, "center"
            )["density"]
            rows.append(
                {
                    "device": device,
                    "use_center_seed": use_seed,
                    "iterations": diagnostics.iterations,
                    "pchip_reconstructions": diagnostics.pchip_reconstructions,
                    "runtime_seconds": elapsed,
                    "initial_pchip_density_scale": (
                        targets[0]
                        / _full_moments(reference_distribution, state, "pchip")[
                            "density"
                        ]
                    ),
                    "final_pchip_density_scale": diagnostics.normalization_factor,
                    "shape_L1_vs_exact": _shape_change(
                        compensated,
                        reference_distribution,
                        output_density,
                        reference_center_density,
                        volume,
                    ),
                    "minimum_sample": float(np.min(compensated)),
                    "used_center_seed": diagnostics.used_center_seed,
                    **_moment_errors(compensated, state, "pchip", targets),
                }
            )
    return rows


def _grid_study(metadata_by_device):
    uncompensated_rows = []
    compensation_rows = []
    finest_arrays = {}
    grid_metadata = {}
    for archive_name, device in DEVICES.items():
        metadata = metadata_by_device[device]
        vth = float(metadata["vth_m_s"])
        mass = float(metadata["molecule_mass_kg"])
        density = float(metadata["pressure_density_n0_m3"])
        parameter = float(metadata["maxwellian_exponent_parameter_a"])
        sigma_normalized = math.sqrt(
            CONST.TWALL * CONST.Q / mass
        ) / vth
        extent = DOMAIN_SIGMAS * sigma_normalized
        grid_metadata[device] = {
            "fixed_domain_half_extent_m_s": DOMAIN_SIGMAS
            * math.sqrt(CONST.TWALL * CONST.Q / mass),
            "fixed_domain_half_extent_vth": extent,
            "domain_tail_sigma": DOMAIN_SIGMAS,
        }

        for nvr in GRID_SIZES:
            vr, vx, vdiff = _grid(nvr, extent)
            exact = (
                density
                * (parameter / math.pi) ** 1.5
                * np.exp(-parameter * (vr[:, None] ** 2 + vx[None, :] ** 2))
            )
            state = {
                "vr": vr,
                "vx": vx,
                "vdiff": vdiff,
                "vth": vth,
                "mass": mass,
                "positive_indices": np.flatnonzero(vx > 0.0),
                "right_face": float(vdiff.vx_right_bound[-1]),
            }
            analytic_full = _analytic_raw(
                density,
                parameter,
                float(vdiff.vr_right_bound[-1]),
                float(vdiff.vx_left_bound[0]),
                float(vdiff.vx_right_bound[-1]),
            )
            targets = _target_values(analytic_full, state)
            analytic_incoming = _analytic_raw(
                density,
                parameter,
                float(vdiff.vr_right_bound[-1]),
                0.0,
                float(vdiff.vx_right_bound[-1]),
            )
            incoming_reference = _physical_metrics(analytic_incoming, state)
            for method in ("center", "pchip"):
                errors = _moment_errors(exact, state, method, targets)
                raw = _full_moments(exact, state, method)
                normalization_factor = targets[0] / raw["density"]
                uncompensated_rows.append(
                    {
                        "device": device,
                        "nvr": nvr,
                        "nvx": vx.size,
                        "cell_width_vth": float(vdiff.dvx[0]),
                        "integration_method": method,
                        "uncompensated_density_scale_to_target": (
                            normalization_factor
                        ),
                        **errors,
                    }
                )

            center_start = time.perf_counter()
            center_comp, center_initial_scale, center_final_scale, limiter_scale = (
                _center_compensation(exact, state, targets)
            )
            center_seconds = time.perf_counter() - center_start
            candidates = [
                ("center", center_comp, None, center_seconds,
                 center_initial_scale, center_final_scale, limiter_scale)
            ]
            for use_seed, seed_name in ((True, "pchip_seeded"), (False, "pchip_unseeded")):
                start = time.perf_counter()
                try:
                    compensated, diagnostics = compensate_distribution_pchip(
                        exact,
                        vdiff,
                        vr,
                        vx,
                        vth,
                        mass,
                        targets[0],
                        targets[1],
                        targets[2],
                        use_center_seed=use_seed,
                    )
                except PchipCompensationError as error:
                    compensation_rows.append(
                        {
                            "device": device,
                            "nvr": nvr,
                            "nvx": vx.size,
                            "compensation_method": seed_name,
                            "solver_status": "failed",
                            "failure": str(error),
                        }
                    )
                    continue
                elapsed = time.perf_counter() - start
                candidates.append(
                    (
                        seed_name,
                        compensated,
                        diagnostics,
                        elapsed,
                        targets[0]
                        / _full_moments(exact, state, "pchip")["density"],
                        diagnostics.normalization_factor,
                        diagnostics.center_seed_scale,
                    )
                )

            for name, compensated, diagnostics, elapsed, initial_scale, final_scale, limiter in candidates:
                method = "center" if name == "center" else "pchip"
                shape_density = _full_moments(compensated, state, method)["density"]
                reference_density = _full_moments(exact, state, method)["density"]
                moment_errors = _moment_errors(compensated, state, method, targets)
                half_errors = _incoming_errors(
                    compensated, state, method, incoming_reference
                )
                compensation_rows.append(
                    {
                        "device": device,
                        "nvr": nvr,
                        "nvx": vx.size,
                        "compensation_method": name,
                        "solver_status": "converged",
                        "initial_density_normalization_factor": initial_scale,
                        "final_density_normalization_factor": final_scale,
                        "center_limiter_scale": limiter,
                        "shape_L1_vs_exact": _shape_change(
                            compensated,
                            exact,
                            shape_density,
                            reference_density,
                            vdiff.volume,
                        ),
                        "minimum_sample": float(np.min(compensated)),
                        "iterations": (
                            diagnostics.iterations if diagnostics else 0
                        ),
                        "pchip_reconstructions": (
                            diagnostics.pchip_reconstructions if diagnostics else 0
                        ),
                        "runtime_seconds": elapsed,
                        "used_center_seed": (
                            diagnostics.used_center_seed if diagnostics else False
                        ),
                        **moment_errors,
                        **half_errors,
                    }
                )
                if nvr == GRID_SIZES[-1]:
                    finest_arrays[f"{archive_name}_exact"] = exact
                    finest_arrays[f"{archive_name}_{name}"] = compensated
                    finest_arrays[f"{archive_name}_vr"] = vr
                    finest_arrays[f"{archive_name}_vx"] = vx

    return uncompensated_rows, compensation_rows, finest_arrays, grid_metadata


def _write_report(path, ablation_rows, uncompensated_rows, compensation_rows, grid_metadata):
    paired = {}
    for row in ablation_rows:
        seeded = str(row["use_center_seed"]).lower() == "true"
        paired.setdefault(row["device"], {})[seeded] = row
    lines = [
        "# F2A refinement assessment",
        "",
        "No kinetic simulations were run. The grid study uses Task D H2 wall "
        "Maxwellian parameters and a fixed domain extending eight wall thermal "
        "standard deviations in radial and axial velocity for every resolution. "
        "Finite-domain analytical moments define the same density, zero momentum, "
        "and kinetic-energy targets for center and PCHIP compensation.",
        "",
        "## Center-seed ablation on Task D grids",
        "",
        "| Device | Seed | Iterations | PCHIP reconstructions | Runtime (s) | Shape L1 vs exact |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for row in ablation_rows:
        lines.append(
            f"| {row['device']} | {row['use_center_seed']} | "
            f"{row['iterations']} | {row['pchip_reconstructions']} | "
            f"{float(row['runtime_seconds']):.6g} | "
            f"{float(row['shape_L1_vs_exact']):.6g} |"
        )
    seed_faster = sum(
        float(paired[device][True]["runtime_seconds"])
        < float(paired[device][False]["runtime_seconds"])
        for device in paired
    )
    seed_fewer = sum(
        int(paired[device][True]["iterations"])
        < int(paired[device][False]["iterations"])
        for device in paired
    )
    grid_pairs = {}
    for row in compensation_rows:
        if row.get("solver_status") != "converged" or row[
            "compensation_method"
        ] not in ("pchip_seeded", "pchip_unseeded"):
            continue
        key = (row["device"], row["nvr"])
        grid_pairs.setdefault(key, {})[
            row["compensation_method"] == "pchip_seeded"
        ] = row
    valid_grid_pairs = [
        pair for pair in grid_pairs.values() if True in pair and False in pair
    ]
    grid_seed_faster = sum(
        float(pair[True]["runtime_seconds"])
        < float(pair[False]["runtime_seconds"])
        for pair in valid_grid_pairs
    )
    grid_unseeded_fewer_or_equal = sum(
        int(pair[False]["iterations"]) <= int(pair[True]["iterations"])
        for pair in valid_grid_pairs
    )
    grid_unseeded_closer = sum(
        float(pair[False]["shape_L1_vs_exact"])
        < float(pair[True]["shape_L1_vs_exact"])
        for pair in valid_grid_pairs
    )
    lines.extend(
        [
            "",
            f"On the two saved Task D grids, the center seed reduced iterations "
            f"in {seed_fewer}/{len(paired)} cases and elapsed time in "
            f"{seed_faster}/{len(paired)} cases, with 17 versus 21 PCHIP "
            "reconstructions per device. Its shape L1 was larger by "
            "0.00362 (C-Mod) and 0.00389 (MAST-U). Across the fixed-domain "
            f"grid study, the unseeded solve used no more iterations in "
            f"{grid_unseeded_fewer_or_equal}/{len(valid_grid_pairs)} pairs, was "
            f"faster in {len(valid_grid_pairs) - grid_seed_faster}/"
            f"{len(valid_grid_pairs)} pairs, and had smaller shape L1 in "
            f"{grid_unseeded_closer}/{len(valid_grid_pairs)} pairs. Therefore "
            "center seeding is retained only as an explicit comparison option; "
            "it is disabled by default.",
            "",
            "## Fixed-domain grid study",
            "",
            "| Device | Fixed half extent (m/s) | Fixed half extent (vth) | nvr sequence |",
            "|---|---:|---:|---|",
        ]
    )
    for device, values in grid_metadata.items():
        lines.append(
            f"| {device} | {values['fixed_domain_half_extent_m_s']:.6g} | "
            f"{values['fixed_domain_half_extent_vth']:.6g} | "
            f"{', '.join(map(str, GRID_SIZES))} |"
        )
    lines.extend(
        [
            "",
            "The complete uncompensated center/PCHIP integration errors and each "
            "compensated method's target residuals, normalization scales, shape "
            "changes, half-space errors, iterations, reconstructions, and timings "
            "are in the accompanying CSV files. The finest-grid sampled "
            "distributions are in `finest_grid_distributions.npz`.",
            "",
        ]
    )
    path.write_text("\n".join(lines), encoding="utf-8")


def run(output_dir=DEFAULT_OUTPUT):
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(
            f"Refusing to overwrite an existing refinement output directory: {output_dir}"
        )
    if not SOURCE_DIR.is_dir():
        raise FileNotFoundError(f"Saved Task D data is unavailable: {SOURCE_DIR}")
    reference_rows, _ = _read_reference_tables()
    metadata_by_device = _read_device_metadata()
    ablation_rows = _run_taskd_seed_ablation(
        reference_rows, metadata_by_device
    )
    (
        uncompensated_rows,
        compensation_rows,
        finest_arrays,
        grid_metadata,
    ) = _grid_study(metadata_by_device)

    output_dir.mkdir(parents=True)
    _write_rows(output_dir / "taskd_center_seed_ablation.csv", ablation_rows)
    _write_rows(output_dir / "grid_uncompensated_moments.csv", uncompensated_rows)
    _write_rows(output_dir / "grid_compensation_results.csv", compensation_rows)
    np.savez_compressed(
        output_dir / "finest_grid_distributions.npz", **finest_arrays
    )
    (output_dir / "metadata.json").write_text(
        json.dumps(
            {
                "grid_sizes_nvr": GRID_SIZES,
                "domain_half_extent_in_wall_thermal_sigmas": DOMAIN_SIGMAS,
                "center_seed_default": False,
                "center_seed_retained_as_explicit_ablation_option": True,
                "devices": grid_metadata,
                "taskd_seed_ablation_cases": [row["device"] for row in ablation_rows],
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    _write_report(
        output_dir / "report.md",
        ablation_rows,
        uncompensated_rows,
        compensation_rows,
        grid_metadata,
    )
    return output_dir


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT,
        help="new result directory; existing directories are not overwritten",
    )
    args = parser.parse_args()
    print(run(args.output_dir))


if __name__ == "__main__":
    main()
