"""Offline F2C remapping assessment on refined nonuniform and production grids."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys
import time
import warnings
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from KN1DPy.common import constants as CONST
from KN1DPy.create_shifted_maxwellian import (
    PchipCompensationError,
    compensate_distribution_pchip,
)
from KN1DPy.distribution_integration import integrate_distribution_moments
from KN1DPy.interp_fvrvxx import _raw_velocity_projection, interp_fvrvxx
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from scripts.f2c_nonmaxwellian_assessment import (
    DEFAULT_OUTPUT as UNIFORM_OUTPUT,
    METHODS,
    SOURCE_DIR,
    _center_compensate,
    _metric_rows,
    _moments,
    _record_warnings,
    _species_case,
    _state,
    _targets,
    _write_csv,
)

DEFAULT_OUTPUT = ROOT / "Results" / "f2c_remapping_resolution_assessment"


def _refine_nonuniform_grid(vr, vx):
    source = VSpace_Differentials(vr, vx)
    radial_base = np.unique(
        np.concatenate(
            (
                np.asarray(vr, dtype=float),
                np.array([0.5 * vr[0]], dtype=float),
                0.5 * (vr[:-1] + vr[1:]),
            )
        )
    )
    radial_right = (2.0 * source.vr_right_bound[-1] + radial_base[-1]) / 3.0
    refined_vr = np.concatenate((radial_base, [radial_right]))

    axial_base = np.unique(
        np.concatenate((np.asarray(vx, dtype=float), 0.5 * (vx[:-1] + vx[1:])))
    )
    axial_left = (2.0 * source.vx_left_bound[0] + axial_base[0]) / 3.0
    axial_right = (2.0 * source.vx_right_bound[-1] + axial_base[-1]) / 3.0
    refined_vx = np.concatenate(([axial_left], axial_base, [axial_right]))
    refined = VSpace_Differentials(refined_vr, refined_vx)

    source_domain = (
        source.vr_left_bound[0],
        source.vr_right_bound[-1],
        source.vx_left_bound[0],
        source.vx_right_bound[-1],
    )
    refined_domain = (
        refined.vr_left_bound[0],
        refined.vr_right_bound[-1],
        refined.vx_left_bound[0],
        refined.vx_right_bound[-1],
    )
    if not np.allclose(source_domain, refined_domain, rtol=0.0, atol=1e-12):
        raise RuntimeError("Refined velocity grid changed the physical domain")
    if not np.all(np.isin(vr, refined_vr)) or not np.all(np.isin(vx, refined_vx)):
        raise RuntimeError("Refined grid did not retain every original velocity node")
    return refined_vr, refined_vx, refined


def _grid_resolution_row(case, source_state, destination_vr, destination_vx, dest_diff):
    src_vx = source_state["vx"]
    src_diff = source_state["vdiff"]
    source_crossing = float(
        src_vx[np.flatnonzero(src_vx > 0.0)[0]]
        - src_vx[np.flatnonzero(src_vx < 0.0)[-1]]
    )
    zero_idx = np.flatnonzero(destination_vx == 0.0)
    if zero_idx.size:
        index = int(zero_idx[0])
        refined_crossing = float(
            max(
                destination_vx[index] - destination_vx[index - 1],
                destination_vx[index + 1] - destination_vx[index],
            )
        )
    else:
        positive = np.flatnonzero(destination_vx > 0.0)[0]
        refined_crossing = float(
            destination_vx[positive] - destination_vx[positive - 1]
        )
    return {
        "case": case,
        "source_nvr": source_state["vr"].size,
        "destination_nvr": destination_vr.size,
        "source_nvx": src_vx.size,
        "destination_nvx": destination_vx.size,
        "source_first_radial_center": float(source_state["vr"][0]),
        "destination_first_radial_center": float(destination_vr[0]),
        "radial_near_zero_spacing_ratio": float(
            destination_vr[0] / source_state["vr"][0]
        ),
        "source_axial_zero_crossing_width": source_crossing,
        "destination_axial_zero_crossing_width": refined_crossing,
        "axial_near_zero_spacing_ratio": refined_crossing / source_crossing,
        "source_vr_domain_left": float(src_diff.vr_left_bound[0]),
        "source_vr_domain_right": float(src_diff.vr_right_bound[-1]),
        "destination_vr_domain_left": float(dest_diff.vr_left_bound[0]),
        "destination_vr_domain_right": float(dest_diff.vr_right_bound[-1]),
        "source_vx_domain_left": float(src_diff.vx_left_bound[0]),
        "source_vx_domain_right": float(src_diff.vx_right_bound[-1]),
        "destination_vx_domain_left": float(dest_diff.vx_left_bound[0]),
        "destination_vx_domain_right": float(dest_diff.vx_right_bound[-1]),
    }


def _target_pair(distribution, state):
    return {
        method: _targets(_moments(distribution, state, method), state)
        for method in METHODS
    }


def _record_metrics(
    rows,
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
    before = len(rows)
    rows.extend(
        _metric_rows(
            assessment=assessment,
            case=case,
            distribution_name=distribution_name,
            distribution=distribution,
            state=state,
            target=target,
            reference=reference,
            shape_reference=reference,
        )
    )
    for row in rows[before:]:
        row["target_source_method"] = target_source_method


def _run_pchip_compensation(
    distribution,
    state,
    target,
    *,
    assessment,
    case,
    target_source_method,
    solver_rows,
    failures,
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
        failure = {
            "assessment": assessment,
            "case": case,
            "method": "pchip",
            "target_source_method": target_source_method,
            "classification": "solver_failure",
            "error_type": type(error).__name__,
            "error": str(error),
        }
        failures.append(failure)
        solver_rows.append(
            {
                **failure,
                "status": "failed",
                "runtime_seconds": time.perf_counter() - start,
            }
        )
        return None

    row = {
        "assessment": assessment,
        "case": case,
        "method": "pchip",
        "target_source_method": target_source_method,
        "status": "success",
        "iterations": diagnostics.iterations,
        "pchip_reconstructions": diagnostics.pchip_reconstructions,
        "density_normalization_factor": diagnostics.normalization_factor,
        "runtime_seconds": time.perf_counter() - start,
        "minimum_sample": float(np.min(result)),
        "negative_sample_count": int(np.count_nonzero(result < 0.0)),
        "zero_sample_count": int(np.count_nonzero(result == 0.0)),
        "target_density": target[0],
        "target_axial_momentum": target[1],
        "target_kinetic_energy": target[2],
    }
    solver_rows.append(row)
    return result


def _run_refined_same_species():
    metric_rows, solver_rows, failures, grid_rows, target_rows, arrays = (
        [],
        [],
        [],
        [],
        [],
        {},
    )
    cases = (
        ("C_Mod", "center", "H"),
        ("C_Mod", "center", "H2"),
        ("C_Mod", "pchip", "H"),
        ("C_Mod", "pchip", "H2"),
        ("MAST_U", "center", "H"),
        ("MAST_U", "center", "H2"),
        ("MAST_U", "pchip", "H"),
        ("MAST_U", "pchip", "H2"),
    )
    for device, mode, species in cases:
        source, source_state, x_value, x_index, Tnorm = _species_case(
            device, mode, species
        )
        case = f"{device}/{mode}/{species}/x={x_value:.8g}"
        refined_vr, refined_vx, refined_diff = _refine_nonuniform_grid(
            source_state["vr"], source_state["vx"]
        )
        destination_state = _state(
            refined_vr,
            refined_vx,
            refined_diff,
            source_state["vth"],
            source_state["mass"],
        )
        mesh_a = SimpleNamespace(
            vr=source_state["vr"],
            vx=source_state["vx"],
            x=np.array([0.0]),
            Tnorm=Tnorm,
        )
        mesh_b = SimpleNamespace(
            vr=refined_vr,
            vx=refined_vx,
            x=np.array([0.0]),
            Tnorm=Tnorm,
        )
        raw_flat = _raw_velocity_projection(
            source[:, :, np.newaxis], mesh_a, mesh_b
        )
        raw = raw_flat.reshape(
            (refined_vr.size, refined_vx.size), order="F"
        )
        targets = _target_pair(source, source_state)
        grid_rows.append(
            _grid_resolution_row(
                case, source_state, refined_vr, refined_vx, refined_diff
            )
        )
        key = f"refined_{device}_{mode}_{species}_x{x_index}"
        arrays[f"{key}_source"] = source
        arrays[f"{key}_raw_projection"] = raw
        arrays[f"{key}_source_vr"] = source_state["vr"]
        arrays[f"{key}_source_vx"] = source_state["vx"]
        arrays[f"{key}_destination_vr"] = refined_vr
        arrays[f"{key}_destination_vx"] = refined_vx
        for target_method, target in targets.items():
            target_rows.append(
                {
                    "assessment": "refined_same_species",
                    "case": case,
                    "target_source_method": target_method,
                    "target_density": target[0],
                    "target_axial_momentum": target[1],
                    "target_kinetic_energy": target[2],
                }
            )
            _record_metrics(
                metric_rows,
                assessment="refined_same_species",
                case=case,
                distribution_name="raw_projection",
                distribution=raw,
                state=destination_state,
                target=target,
                target_source_method=target_method,
                reference=raw,
            )

        center_start = time.perf_counter()
        try:
            center_result, center_iterations, limiter = _center_compensate(
                raw, destination_state, targets["center"]
            )
        except (ValueError, FloatingPointError, RuntimeError) as error:
            failures.append(
                {
                    "assessment": "refined_same_species",
                    "case": case,
                    "method": "center",
                    "target_source_method": "center",
                    "classification": "solver_failure",
                    "error_type": type(error).__name__,
                    "error": str(error),
                }
            )
        else:
            center_elapsed = time.perf_counter() - center_start
            arrays[f"{key}_center_compensated"] = center_result
            solver_rows.append(
                {
                    "assessment": "refined_same_species",
                    "case": case,
                    "method": "center",
                    "target_source_method": "center",
                    "status": "success",
                    "iterations": center_iterations,
                    "pchip_reconstructions": 0,
                    "positivity_limiter": limiter,
                    "runtime_seconds": center_elapsed,
                    "minimum_sample": float(np.min(center_result)),
                    "negative_sample_count": int(
                        np.count_nonzero(center_result < 0.0)
                    ),
                    "zero_sample_count": int(
                        np.count_nonzero(center_result == 0.0)
                    ),
                }
            )
            _record_metrics(
                metric_rows,
                assessment="refined_same_species",
                case=case,
                distribution_name="center_compensated_center_target",
                distribution=center_result,
                state=destination_state,
                target=targets["center"],
                target_source_method="center",
                reference=raw,
            )

        for target_method, target in targets.items():
            pchip_result = _run_pchip_compensation(
                raw,
                destination_state,
                target,
                assessment="refined_same_species",
                case=case,
                target_source_method=target_method,
                solver_rows=solver_rows,
                failures=failures,
            )
            if pchip_result is None:
                continue
            arrays[f"{key}_pchip_compensated_{target_method}_target"] = (
                pchip_result
            )
            _record_metrics(
                metric_rows,
                assessment="refined_same_species",
                case=case,
                distribution_name=f"pchip_compensated_{target_method}_target",
                distribution=pchip_result,
                state=destination_state,
                target=target,
                target_source_method=target_method,
                reference=raw,
            )
    return metric_rows, solver_rows, failures, grid_rows, target_rows, arrays


def _load_profile(device, mode, species):
    directory = SOURCE_DIR / device / mode
    with np.load(directory / f"{species}_grid.npz") as saved:
        grid = {key: np.array(saved[key]) for key in saved.files}
    with np.load(directory / "raw" / f"KN1D_{species}.npz") as saved:
        distribution = np.asarray(saved[f"f{species}"], dtype=float)
        x = np.asarray(saved[f"x{species}"], dtype=float)
    with np.load(directory / "raw" / "KN1D_input.npz") as saved:
        mu = float(saved["mu"])
    vr, vx = np.asarray(grid["vr"], dtype=float), np.asarray(grid["vx"], dtype=float)
    mass = mu * CONST.H_MASS * (2.0 if species == "H2" else 1.0)
    state = _state(
        vr,
        vx,
        VSpace_Differentials(vr, vx),
        float(grid["vth"]),
        mass,
    )
    return {
        "device": device,
        "mode": mode,
        "species": species,
        "grid": grid,
        "distribution": distribution,
        "x": x,
        "Tnorm": float(grid["Tnorm"]),
        "state": state,
    }


def _overlap_sample(source_x, destination_x):
    lower = max(float(source_x[0]), float(destination_x[0]))
    upper = min(float(source_x[-1]), float(destination_x[-1]))
    if not lower < upper:
        raise ValueError("Production meshes have no nonzero spatial overlap")
    target_x = 0.5 * (lower + upper)
    right = int(np.searchsorted(source_x, target_x, side="right"))
    if right <= 0 or right >= source_x.size:
        raise ValueError("Could not bracket the representative production x")
    fraction = (target_x - source_x[right - 1]) / (
        source_x[right] - source_x[right - 1]
    )
    return target_x, right - 1, right, float(fraction)


def _profile_target_at_x(profile, indices, fraction, method):
    state = profile["state"]
    density_values = []
    mean_values = []
    second_values = []
    for index in indices:
        raw = _moments(
            profile["distribution"][:, :, index], state, method
        )
        density = float(raw["density"])
        if not np.isfinite(density) or density <= 0.0:
            raise ValueError(
                f"{profile['device']}/{profile['mode']}/{profile['species']} "
                f"has nonpositive {method} density at source index {index}"
            )
        density_values.append(density)
        mean_values.append(
            float(state["vth"] * raw["axial_flux"] / density)
        )
        second_values.append(
            float(
                state["vth"] ** 2
                * (raw["radial_second"] + raw["axial_second"])
                / density
            )
        )
    target_density = (
        (1.0 - fraction) * density_values[0] + fraction * density_values[1]
    )
    target_mean = (
        (1.0 - fraction) * mean_values[0] + fraction * mean_values[1]
    )
    target_second = (
        (1.0 - fraction) * second_values[0] + fraction * second_values[1]
    )
    return (
        target_density,
        state["mass"] * target_density * target_mean,
        0.5 * state["mass"] * target_density * target_second,
    )


def _run_actual_production_transfers():
    metric_rows, solver_rows, failures, target_rows, arrays = [], [], [], [], {}
    cases = []
    for device in ("C_Mod", "MAST_U"):
        for mode in ("center", "pchip"):
            cases.extend(
                (
                    (device, mode, "H", "H2"),
                    (device, mode, "H2", "H"),
                )
            )
    for device, mode, source_species, destination_species in cases:
        source = _load_profile(device, mode, source_species)
        destination = _load_profile(device, mode, destination_species)
        source_x_indices = _overlap_sample(
            source["x"], destination["x"]
        )
        target_x, left, right, fraction = source_x_indices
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
        destination_state = _state(
            destination["state"]["vr"],
            destination["state"]["vx"],
            destination["state"]["vdiff"],
            destination["state"]["vth"],
            source["state"]["mass"],
        )
        raw_projection_flat = _raw_velocity_projection(
            source_planes, source_mesh, destination_mesh
        )
        raw_projection = (
            (1.0 - fraction) * raw_projection_flat[:, 0]
            + fraction * raw_projection_flat[:, 1]
        ).reshape(
            (destination_mesh.vr.size, destination_mesh.vx.size),
            order="F",
        )
        production_start = time.perf_counter()
        production = interp_fvrvxx(
            source_planes,
            source_mesh,
            destination_mesh,
            correct=1,
        )[:, :, 0]
        production_seconds = time.perf_counter() - production_start
        targets = {
            method: _profile_target_at_x(
                source, indices, fraction, method
            )
            for method in METHODS
        }
        case = (
            f"{device}/{mode}/{source_species}->{destination_species}"
            f"/x={target_x:.8g}"
        )
        key = (
            f"actual_{device}_{mode}_{source_species}_to_{destination_species}"
        )
        arrays[f"{key}_source_planes"] = source_planes
        arrays[f"{key}_raw_projection"] = raw_projection
        arrays[f"{key}_production_center"] = production
        arrays[f"{key}_source_vr"] = source["state"]["vr"]
        arrays[f"{key}_source_vx"] = source["state"]["vx"]
        arrays[f"{key}_destination_vr"] = destination_state["vr"]
        arrays[f"{key}_destination_vx"] = destination_state["vx"]
        solver_rows.append(
            {
                "assessment": "actual_production",
                "case": case,
                "method": "interp_fvrvxx_center",
                "target_source_method": "center",
                "status": "success",
                "runtime_seconds": production_seconds,
                "source_x_left": float(source["x"][left]),
                "source_x_right": float(source["x"][right]),
                "destination_x": target_x,
                "source_nvr": source["state"]["vr"].size,
                "source_nvx": source["state"]["vx"].size,
                "destination_nvr": destination_state["vr"].size,
                "destination_nvx": destination_state["vx"].size,
            }
        )
        for target_method, target in targets.items():
            target_rows.append(
                {
                    "assessment": "actual_production",
                    "case": case,
                    "target_source_method": target_method,
                    "target_density": target[0],
                    "target_axial_momentum": target[1],
                    "target_kinetic_energy": target[2],
                }
            )
            _record_metrics(
                metric_rows,
                assessment="actual_production",
                case=case,
                distribution_name="raw_projection",
                distribution=raw_projection,
                state=destination_state,
                target=target,
                target_source_method=target_method,
                reference=raw_projection,
            )
        _record_metrics(
            metric_rows,
            assessment="actual_production",
            case=case,
            distribution_name="production_center_compensated",
            distribution=production,
            state=destination_state,
            target=targets["center"],
            target_source_method="center",
            reference=raw_projection,
        )
        for target_method, target in targets.items():
            result = _run_pchip_compensation(
                raw_projection,
                destination_state,
                target,
                assessment="actual_production",
                case=case,
                target_source_method=target_method,
                solver_rows=solver_rows,
                failures=failures,
            )
            if result is None:
                continue
            arrays[f"{key}_pchip_{target_method}_target"] = result
            _record_metrics(
                metric_rows,
                assessment="actual_production",
                case=case,
                distribution_name=f"pchip_compensated_{target_method}_target",
                distribution=result,
                state=destination_state,
                target=target,
                target_source_method=target_method,
                reference=raw_projection,
            )
    return metric_rows, solver_rows, failures, target_rows, arrays


def _uniform_stress_rows():
    if not UNIFORM_OUTPUT.is_dir():
        raise FileNotFoundError(
            f"Previously retained uniform-grid F2C results are missing: "
            f"{UNIFORM_OUTPUT}"
        )
    path = UNIFORM_OUTPUT / "moment_metrics.csv"
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    return [
        {
            "case": row["case"],
            "evaluation_method": row["method"],
            "distribution": row["distribution"],
            "density_relative_residual": row.get("density_relative_residual"),
            "axial_momentum_error_over_characteristic": row.get(
                "axial_momentum_error_over_characteristic"
            ),
            "kinetic_energy_relative_residual": row.get(
                "kinetic_energy_relative_residual"
            ),
            "note": "Original uniform 2x-node destination stress case; retained unchanged.",
        }
        for row in rows
        if row["assessment"] == "saved_E2_remap"
        and row["distribution"] == "raw_projection"
        and row["domain"] == "full"
    ]


def _write_report(path, metric_rows, solver_rows, failures, warning_rows):
    successful_pchip = [
        row
        for row in solver_rows
        if row.get("method") == "pchip" and row.get("status") == "success"
    ]
    successful_refined_pchip = [
        row
        for row in successful_pchip
        if row.get("assessment") == "refined_same_species"
    ]
    refined_h2_pchip = [
        row
        for row in solver_rows
        if row.get("assessment") == "refined_same_species"
        and row.get("method") == "pchip"
        and row.get("status") == "success"
        and "/H2/" in row.get("case", "")
    ]
    refined_h2_failures = [
        row
        for row in failures
        if row.get("assessment") == "refined_same_species"
        and row.get("method") == "pchip"
        and "/H2/" in row.get("case", "")
    ]
    raw_h2 = [
        row
        for row in metric_rows
        if row.get("assessment") == "refined_same_species"
        and row.get("distribution") == "raw_projection"
        and row.get("target_source_method") == "center"
        and row.get("method") == "center"
        and row.get("domain") == "full"
        and "/H2/" in row.get("case", "")
    ]
    raw_h2_energy = [
        abs(float(row["kinetic_energy_relative_residual"]))
        for row in raw_h2
        if row.get("kinetic_energy_relative_residual")
        and math.isfinite(float(row["kinetic_energy_relative_residual"]))
    ]
    actual_h2_to_h = [
        row
        for row in metric_rows
        if row.get("assessment") == "actual_production"
        and row.get("distribution") == "raw_projection"
        and row.get("method") == "center"
        and row.get("domain") == "full"
        and row.get("target_source_method") == "center"
        and "H2->H/" in row.get("case", "")
    ]
    actual_h2_to_h_failures = [
        row
        for row in failures
        if row.get("assessment") == "actual_production"
        and "H2->H/" in row.get("case", "")
        and row.get("method") == "pchip"
    ]
    actual_h2_energy_by_device = {}
    for device in ("C_Mod", "MAST_U"):
        device_residuals = [
            abs(float(row["kinetic_energy_relative_residual"]))
            for row in actual_h2_to_h
            if row["case"].startswith(device + "/")
        ]
        if device_residuals:
            actual_h2_energy_by_device[device] = max(device_residuals)
    lines = [
        "# F2C remapping-resolution assessment",
        "",
        "Offline assessment only; no kinetic simulations were run, and "
        "production PCHIP compensation remains inactive.",
        "",
        "## Results",
        "",
        "- Same-species refined destinations retain every original velocity "
        "node and the exact physical domain faces. Their axial grids add the "
        "zero node and halve the source zero-crossing interval; the first "
        "radial center is also halved.",
        f"- Refined H2 raw-projection center-integration energy residuals have "
        f"maximum absolute magnitude {max(raw_h2_energy, default=math.nan):.3%} "
        "against common center-source targets.",
        f"- Refined same-species H2 PCHIP solves succeeded in "
        f"{len(refined_h2_pchip)} cases and failed in "
        f"{len(refined_h2_failures)}. See `failures.csv` for details.",
        f"- Actual cross-species H2-to-H PCHIP compensation still failed in "
        f"{len(actual_h2_to_h_failures)} target cases with a singular response; "
        "these are solver failures, not demonstrated unattainable targets. "
        f"Raw center-integration energy residuals against center-source targets "
        f"reach {actual_h2_energy_by_device.get('C_Mod', math.nan):.1%} "
        f"(C-Mod) and {actual_h2_energy_by_device.get('MAST_U', math.nan):.1%} "
        "(MAST-U).",
        f"- Across successful PCHIP compensation cases there are "
        f"{len(successful_pchip)} solver rows; see `solver_summary.csv` for "
        "target-method-specific iterations, reconstructions, and runtimes.",
        f"- Refined same-species PCHIP solves used "
        f"{min((int(row['iterations']) for row in successful_refined_pchip), default=0)}-"
        f"{max((int(row['iterations']) for row in successful_refined_pchip), default=0)} "
        "iterations and "
        f"{min((int(row['pchip_reconstructions']) for row in successful_refined_pchip), default=0)}-"
        f"{max((int(row['pchip_reconstructions']) for row in successful_refined_pchip), default=0)} "
        "reconstructions, taking "
        f"{min((float(row['runtime_seconds']) for row in successful_refined_pchip), default=math.nan):.3f}-"
        f"{max((float(row['runtime_seconds']) for row in successful_refined_pchip), default=math.nan):.3f} s.",
        "- Representative actual H-to-H2 and H2-to-H transfers use "
        "`interp_fvrvxx(correct=1)` on E2 source/destination meshes and "
        "source-profile x brackets. Raw overlaps and both source integration "
        "target sets are retained separately.",
        "",
        "The original uniform-grid stress assessment remains unchanged under "
        "`Results/f2c_nonmaxwellian_assessment/`; its raw-projection rows are "
        "also copied into `uniform_grid_stress_summary.csv`.",
        "",
        "## Interpretation",
        "",
        "Each raw and compensated destination is evaluated by both center "
        "and PCHIP integration. `target_source_method` distinguishes targets "
        "integrated on the source by center or PCHIP, separating target "
        "definition differences from projection and compensation residuals. "
        "Half-space fluxes, directional temperatures, and amplitude-independent "
        "shape changes remain unconstrained and are included in "
        "`moment_metrics.csv`.",
        "",
        f"Captured {len(warning_rows)} grouped warning records. "
        f"Recorded {len(failures)} compensation failures. No failure is "
        "silently converted into a successful result.",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def run(output_dir=DEFAULT_OUTPUT):
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(
            f"Refusing to overwrite an existing resolution-assessment directory: "
            f"{output_dir}"
        )
    if not SOURCE_DIR.is_dir():
        raise FileNotFoundError(f"Saved E2 benchmark data unavailable: {SOURCE_DIR}")

    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        refined = _run_refined_same_species()
        actual = _run_actual_production_transfers()
    warning_rows = []
    _record_warnings(
        captured, warning_rows, "resolution_assessment", "all_cases", "combined"
    )
    metric_rows = refined[0] + actual[0]
    solver_rows = refined[1] + actual[1]
    failures = refined[2] + actual[2]
    grid_rows = refined[3]
    target_rows = refined[4] + actual[3]
    arrays = {**refined[5], **actual[4]}
    uniform_rows = _uniform_stress_rows()

    output_dir.mkdir(parents=True)
    _write_csv(output_dir / "moment_metrics.csv", metric_rows)
    _write_csv(output_dir / "solver_summary.csv", solver_rows)
    _write_csv(output_dir / "failures.csv", failures)
    if warning_rows:
        _write_csv(output_dir / "warnings.csv", warning_rows)
    else:
        (output_dir / "warnings.csv").write_text(
            "assessment,case,method,category,message,filename,line,occurrences\n",
            encoding="utf-8",
        )
    _write_csv(output_dir / "grid_resolution.csv", grid_rows)
    _write_csv(output_dir / "source_target_comparison.csv", target_rows)
    _write_csv(output_dir / "uniform_grid_stress_summary.csv", uniform_rows)
    np.savez_compressed(output_dir / "distributions.npz", **arrays)
    metadata = {
        "source_directory": str(SOURCE_DIR),
        "retained_uniform_assessment": str(UNIFORM_OUTPUT),
        "refined_same_species_cases": len(grid_rows),
        "actual_production_transfer_count": 8,
        "metric_rows": len(metric_rows),
        "solver_rows": len(solver_rows),
        "failure_rows": failures,
        "warning_rows": warning_rows,
        "uniform_stress_rows": len(uniform_rows),
        "output_files": [
            "moment_metrics.csv",
            "solver_summary.csv",
            "failures.csv",
            "warnings.csv",
            "grid_resolution.csv",
            "source_target_comparison.csv",
            "uniform_grid_stress_summary.csv",
            "distributions.npz",
            "metadata.json",
            "report.md",
        ],
    }
    (output_dir / "metadata.json").write_text(
        json.dumps(metadata, indent=2, allow_nan=True) + "\n", encoding="utf-8"
    )
    _write_report(
        output_dir / "report.md", metric_rows, solver_rows, failures, warning_rows
    )
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    print(json.dumps(run(args.output_dir), indent=2, allow_nan=True))


if __name__ == "__main__":
    main()
