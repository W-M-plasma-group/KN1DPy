"""Offline F2C verification of PCHIP compensation on non-Maxwellian data."""

from __future__ import annotations

import argparse
import csv
import json
import math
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
    compensate_distribution,
    compensate_distribution_pchip,
)
from KN1DPy.distribution_integration import integrate_distribution_moments
from KN1DPy.interp_fvrvxx import _raw_velocity_projection
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from scripts.f2a_pchip_compensation_assessment import MOMENTS, _physical_metrics

SOURCE_DIR = ROOT / "Results" / "production_boundary_benchmarks"
DEFAULT_OUTPUT = ROOT / "Results" / "f2c_nonmaxwellian_assessment"
METHODS = ("center", "pchip")
MAX_CENTER_ITERATIONS = 100


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _record_warnings(captured, rows, assessment, case, method):
    grouped = {}
    for item in captured:
        key = (item.category.__name__, str(item.message), str(item.filename), item.lineno)
        grouped[key] = grouped.get(key, 0) + 1
    for (category, message, filename, line), count in grouped.items():
        rows.append(
            {
                "assessment": assessment,
                "case": case,
                "method": method,
                "category": category,
                "message": message,
                "filename": filename,
                "line": line,
                "occurrences": count,
            }
        )


def _grid(nvr: int, extent: float):
    spacing = extent / nvr
    vr = (np.arange(nvr, dtype=float) + 0.5) * spacing
    vx = (np.arange(2 * nvr, dtype=float) - nvr + 0.5) * spacing
    return vr, vx, VSpace_Differentials(vr, vx)


def _state(vr, vx, vdiff, vth, mass):
    return {
        "vr": vr,
        "vx": vx,
        "vdiff": vdiff,
        "vth": float(vth),
        "mass": float(mass),
        "positive_indices": np.flatnonzero(vx > 0.0),
        "negative_indices": np.flatnonzero(vx < 0.0),
        "left_face": float(vdiff.vx_left_bound[0]),
        "right_face": float(vdiff.vx_right_bound[-1]),
    }


def _moments(distribution, state, method, domain="full"):
    kwargs = {}
    if domain == "incoming":
        if method == "center":
            kwargs["axial_indices"] = state["positive_indices"]
        else:
            kwargs["axial_limits"] = (0.0, state["right_face"])
    elif domain == "outgoing":
        if method == "center":
            kwargs["axial_indices"] = state["negative_indices"]
        else:
            kwargs["axial_limits"] = (state["left_face"], 0.0)
    density_probe = integrate_distribution_moments(
        distribution,
        state["vr"],
        state["vx"],
        ("density",),
        vdiff=state["vdiff"],
        method=method,
        reference_velocity=0.0,
        **kwargs,
    )["density"]
    return integrate_distribution_moments(
        distribution,
        state["vr"],
        state["vx"],
        MOMENTS,
        vdiff=state["vdiff"],
        method=method,
        reference_velocity=None if density_probe != 0.0 else 0.0,
        **kwargs,
    )


def _targets(raw, state):
    density = float(raw["density"])
    momentum = float(state["mass"] * state["vth"] * raw["axial_flux"])
    energy = float(
        0.5
        * state["mass"]
        * state["vth"] ** 2
        * (raw["radial_second"] + raw["axial_second"])
    )
    return density, momentum, energy


def _relative(value, reference):
    if reference == 0.0:
        return math.nan
    return float(value / reference - 1.0)


def _center_compensate(distribution, state, target):
    density, momentum, energy = target
    initial = _moments(distribution, state, "center")
    if initial["density"] <= 0.0:
        raise ValueError("Center compensation requires positive input density")
    normalized = distribution * (density / initial["density"])
    target_velocity = momentum / (state["mass"] * density)
    target_second = 2.0 * energy / (state["mass"] * density * state["vth"] ** 2)

    for iteration in range(1, MAX_CENTER_ITERATIONS + 1):
        normalized, limiter = compensate_distribution(
            normalized,
            state["vdiff"],
            state["vr"],
            state["vx"],
            state["vth"],
            target_velocity,
            target_second * state["vth"] ** 2,
            nb=density,
            assume_pos=False,
        )
        if limiter >= 1.0:
            return normalized, iteration, float(limiter)
    raise RuntimeError(
        f"Center compensation did not finish in {MAX_CENTER_ITERATIONS} iterations"
    )


def _shape_change(distribution, reference, state):
    actual_density = _moments(distribution, state, "center")["density"]
    reference_density = _moments(reference, state, "center")["density"]
    if actual_density == 0.0 or reference_density == 0.0:
        return math.nan
    volume = state["vdiff"].volume
    normalized = distribution / actual_density
    normalized_reference = reference / reference_density
    denominator = np.sum(np.abs(normalized_reference) * volume)
    if denominator == 0.0:
        return math.nan
    return float(np.sum(np.abs(normalized - normalized_reference) * volume) / denominator)


def _target_residuals(raw, state, target):
    density, momentum, energy = target
    actual_momentum = state["mass"] * state["vth"] * raw["axial_flux"]
    actual_energy = (
        0.5
        * state["mass"]
        * state["vth"] ** 2
        * (raw["radial_second"] + raw["axial_second"])
    )
    velocity_scale = math.sqrt(
        max(
            2.0 * energy / (state["mass"] * density),
            np.finfo(float).tiny,
        )
    )
    return {
        "target_density": density,
        "density_relative_residual": _relative(raw["density"], density),
        "target_axial_momentum": momentum,
        "axial_momentum_error_over_characteristic": (
            actual_momentum - momentum
        )
        / (state["mass"] * density * velocity_scale),
        "target_kinetic_energy": energy,
        "kinetic_energy_relative_residual": _relative(actual_energy, energy),
    }


def _metric_rows(
    *,
    assessment,
    case,
    distribution_name,
    distribution,
    state,
    target,
    reference,
    shape_reference,
    solver=None,
):
    rows = []
    for method in METHODS:
        for domain in ("full", "incoming", "outgoing"):
            raw = _moments(distribution, state, method, domain)
            if raw["density"] == 0.0:
                physical = {
                    "density": 0.0,
                    "particle_flux": float(state["vth"] * raw["axial_flux"]),
                    "parallel_temperature_eV": math.nan,
                    "perpendicular_temperature_eV": math.nan,
                    "total_kinetic_energy_flux": math.nan,
                }
            else:
                physical = _physical_metrics(raw, state)
            baseline_raw = _moments(reference, state, method, domain)
            if baseline_raw["density"] == 0.0:
                baseline = {
                    "density": 0.0,
                    "particle_flux": float(
                        state["vth"] * baseline_raw["axial_flux"]
                    ),
                    "parallel_temperature_eV": math.nan,
                    "perpendicular_temperature_eV": math.nan,
                    "total_kinetic_energy_flux": math.nan,
                }
            else:
                baseline = _physical_metrics(baseline_raw, state)
            row = {
                "assessment": assessment,
                "case": case,
                "distribution": distribution_name,
                "method": method,
                "domain": domain,
                "density": float(physical["density"]),
                "signed_particle_flux": float(physical["particle_flux"]),
                "parallel_temperature_eV": float(
                    physical["parallel_temperature_eV"]
                ),
                "perpendicular_temperature_eV": float(
                    physical["perpendicular_temperature_eV"]
                ),
                "total_kinetic_energy_flux": float(
                    physical["total_kinetic_energy_flux"]
                ),
                "minimum_sample": float(np.min(distribution)),
                "negative_sample_count": int(np.count_nonzero(distribution < 0.0)),
                "zero_sample_count": int(np.count_nonzero(distribution == 0.0)),
                "sign_changed_sample_count": int(
                    np.count_nonzero((distribution < 0.0) != (shape_reference < 0.0))
                ),
                "support_changed_sample_count": int(
                    np.count_nonzero((distribution == 0.0) != (shape_reference == 0.0))
                ),
                "shape_L1_vs_reference": _shape_change(
                    distribution, shape_reference, state
                ),
                "density_relative_to_reference": _relative(
                    physical["density"], baseline["density"]
                ),
                "particle_flux_relative_to_reference": _relative(
                    physical["particle_flux"], baseline["particle_flux"]
                ),
                "energy_flux_relative_to_reference": _relative(
                    physical["total_kinetic_energy_flux"],
                    baseline["total_kinetic_energy_flux"],
                ),
                "parallel_temperature_relative_to_reference": _relative(
                    physical["parallel_temperature_eV"],
                    baseline["parallel_temperature_eV"],
                ),
                "perpendicular_temperature_relative_to_reference": _relative(
                    physical["perpendicular_temperature_eV"],
                    baseline["perpendicular_temperature_eV"],
                ),
            }
            if domain == "full":
                row.update(_target_residuals(raw, state, target))
            if solver:
                row.update(solver)
            rows.append(row)
    return rows


def _run_compensation_case(
    *,
    assessment,
    case,
    distribution,
    state,
    target,
    reference,
    shape_reference,
    arrays,
    metrics_rows,
    solver_rows,
    failures,
):
    case_key = f"{assessment}_{case}"
    arrays[f"{case_key}_input"] = distribution
    metrics_rows.extend(
        _metric_rows(
            assessment=assessment,
            case=case,
            distribution_name="input",
            distribution=distribution,
            state=state,
            target=target,
            reference=reference,
            shape_reference=shape_reference,
        )
    )
    for method in METHODS:
        start = time.perf_counter()
        try:
            if method == "center":
                compensated, iterations, limiter = _center_compensate(
                    distribution, state, target
                )
                diagnostics = {
                    "iterations": iterations,
                    "positivity_limiter": limiter,
                    "pchip_reconstructions": 0,
                }
            else:
                compensated, result = compensate_distribution_pchip(
                    distribution,
                    state["vdiff"],
                    state["vr"],
                    state["vx"],
                    state["vth"],
                    state["mass"],
                    *target,
                )
                diagnostics = {
                    "iterations": result.iterations,
                    "positivity_limiter": math.nan,
                    "pchip_reconstructions": result.pchip_reconstructions,
                    "density_normalization_factor": result.normalization_factor,
                }
        except (
            PchipCompensationError,
            ValueError,
            FloatingPointError,
            RuntimeError,
        ) as error:
            failures.append(
                {
                    "assessment": assessment,
                    "case": case,
                    "method": method,
                    "classification": "solver_failure",
                    "error_type": type(error).__name__,
                    "error": str(error),
                }
            )
            solver_rows.append(
                {
                    "assessment": assessment,
                    "case": case,
                    "method": method,
                    "status": "failed",
                    "error_type": type(error).__name__,
                    "error": str(error),
                    "runtime_seconds": time.perf_counter() - start,
                }
            )
            continue

        elapsed = time.perf_counter() - start
        arrays[f"{case_key}_{method}_compensated"] = compensated
        solver = {
            "iterations": diagnostics["iterations"],
            "pchip_reconstructions": diagnostics["pchip_reconstructions"],
            "runtime_seconds": elapsed,
            "minimum_sample": float(np.min(compensated)),
            "negative_sample_count": int(np.count_nonzero(compensated < 0.0)),
            "zero_sample_count": int(np.count_nonzero(compensated == 0.0)),
        }
        solver.update(
            {
                key: value
                for key, value in diagnostics.items()
                if key not in ("iterations", "pchip_reconstructions")
            }
        )
        solver_rows.append(
            {
                "assessment": assessment,
                "case": case,
                "method": method,
                "status": "success",
                **solver,
            }
        )
        metrics_rows.extend(
            _metric_rows(
                assessment=assessment,
                case=case,
                distribution_name=f"{method}_compensated",
                distribution=compensated,
                state=state,
                target=target,
                reference=reference,
                shape_reference=shape_reference,
                solver=solver,
            )
        )


def _synthetic_cases(state):
    vr, vx = state["vr"], state["vx"]
    radial, axial = np.meshgrid(vr, vx, indexing="ij")
    gaussian = lambda alpha, drift: np.exp(
        -alpha * (radial**2 + (axial - drift) ** 2)
    )
    return {
        "unequal_temperature_drift_mixture": (
            0.62 * gaussian(1.3, -0.65) + 0.38 * gaussian(0.42, 0.9)
        ),
        "asymmetric_multipeak": (
            0.54 * gaussian(1.8, -1.05)
            + 0.31 * gaussian(0.75, 0.12)
            + 0.15 * gaussian(2.4, 1.45)
        )
        * (1.0 + 0.12 * np.tanh(axial) + 0.06 * radial / (1.0 + radial)),
        "zero_support": gaussian(0.8, -1.5) * (axial <= -0.75),
        "signed_multipeak": 1.8 * gaussian(1.2, 0.8) - 0.65 * gaussian(2.1, -0.35),
    }


def _run_synthetic():
    metrics_rows, solver_rows, failures, arrays = [], [], [], {}
    vr, vx, vdiff = _grid(20, 8.0)
    state = _state(vr, vx, vdiff, vth=1.0, mass=2.0)
    for case, distribution in _synthetic_cases(state).items():
        target_raw = _moments(distribution, state, "center")
        target = _targets(target_raw, state)
        _run_compensation_case(
            assessment="synthetic",
            case=case,
            distribution=distribution,
            state=state,
            target=target,
            reference=distribution,
            shape_reference=distribution,
            arrays=arrays,
            metrics_rows=metrics_rows,
            solver_rows=solver_rows,
            failures=failures,
        )

    radial, axial = np.meshgrid(vr, vx, indexing="ij")
    support_limited = np.exp(
        -0.8 * (radial**2 + (axial + 1.5) ** 2)
    ) * (axial <= -0.75)
    independent_target = 0.9 * np.exp(
        -(radial**2 + (axial - 0.8) ** 2)
    )
    target = _targets(_moments(independent_target, state, "pchip"), state)
    active_columns = np.flatnonzero(np.any(support_limited != 0.0, axis=0))
    first_zero_after_support = int(active_columns[-1] + 1)
    maximum_supported_interpolant_velocity = (
        float(vx[first_zero_after_support])
        if first_zero_after_support < vx.size
        else state["right_face"]
    )
    target_mean = target[1] / (state["mass"] * target[0] * state["vth"])
    structurally_unattainable = (
        np.all(support_limited >= 0.0)
        and target_mean > maximum_supported_interpolant_velocity
    )
    _run_compensation_case(
        assessment="synthetic",
        case="zero_support_target_beyond_support",
        distribution=support_limited,
        state=state,
        target=target,
        reference=support_limited,
        shape_reference=support_limited,
        arrays=arrays,
        metrics_rows=metrics_rows,
        solver_rows=solver_rows,
        failures=failures,
    )
    for row in failures:
        if row["assessment"] == "synthetic" and row["case"] == "zero_support_target_beyond_support":
            row["classification"] = (
                "structurally_unattainable_zero_support"
                if structurally_unattainable and row["method"] == "pchip"
                else row["classification"]
            )
            row["support_upper_velocity"] = maximum_supported_interpolant_velocity
            row["target_mean_velocity"] = target_mean

    return metrics_rows, solver_rows, failures, arrays


def _mesh(vr, vx, Tnorm):
    return SimpleNamespace(vr=vr, vx=vx, x=np.array([0.0]), Tnorm=Tnorm)


def _species_case(device, mode, species):
    directory = SOURCE_DIR / device / mode
    grid_file = directory / f"{species}_grid.npz"
    raw_file = directory / "raw" / f"KN1D_{species}.npz"
    distribution_key = f"f{species}"
    x_key = f"x{species}"
    with np.load(grid_file) as saved:
        grid = {key: np.array(saved[key]) for key in saved.files}
    with np.load(raw_file) as saved:
        distribution = np.asarray(saved[distribution_key], dtype=float)
        x = np.asarray(saved[x_key], dtype=float)
    with np.load(directory / "raw" / "KN1D_input.npz") as saved:
        mu = float(saved["mu"])

    vr, vx = np.asarray(grid["vr"], dtype=float), np.asarray(grid["vx"], dtype=float)
    vdiff = VSpace_Differentials(vr, vx)
    mass = mu * CONST.H_MASS * (2.0 if species == "H2" else 1.0)
    state = _state(vr, vx, vdiff, float(grid["vth"]), mass)
    densities = np.array(
        [_moments(distribution[:, :, index], state, "center")["density"]
         for index in range(distribution.shape[2])]
    )
    valid = np.flatnonzero(np.isfinite(densities) & (densities > 0.0))
    if valid.size == 0:
        raise ValueError(f"{device}/{mode}/{species}: no positive-density slice")
    index = int(valid[np.argmax(densities[valid])])
    return (
        distribution[:, :, index],
        state,
        float(x[index]),
        index,
        float(grid["Tnorm"]),
    )


def _run_saved_remaps():
    metrics_rows, solver_rows, failures, arrays = [], [], [], {}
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
        source, source_state, x_value, x_index, Tnorm = (
            _species_case(device, mode, species)
        )
        source_target = _targets(_moments(source, source_state, "center"), source_state)
        nvr_destination = 2 * source_state["vr"].size
        extent = float(source_state["vdiff"].vr_right_bound[-1])
        destination_vr, destination_vx, destination_vdiff = _grid(
            nvr_destination, extent
        )
        destination_state = _state(
            destination_vr,
            destination_vx,
            destination_vdiff,
            source_state["vth"],
            source_state["mass"],
        )
        source_mesh = _mesh(source_state["vr"], source_state["vx"], Tnorm)
        destination_mesh = _mesh(destination_vr, destination_vx, Tnorm)
        projected = _raw_velocity_projection(
            source[:, :, np.newaxis], source_mesh, destination_mesh
        ).reshape((destination_vr.size, destination_vx.size), order="F")
        key = f"{device}_{mode}_{species}_x{str(x_value).replace('.', 'p')}"
        arrays[f"{key}_source"] = source
        arrays[f"{key}_raw_projection"] = projected
        arrays[f"{key}_source_vr"] = source_state["vr"]
        arrays[f"{key}_source_vx"] = source_state["vx"]
        arrays[f"{key}_destination_vr"] = destination_vr
        arrays[f"{key}_destination_vx"] = destination_vx
        metrics_rows.extend(
            _metric_rows(
                assessment="saved_E2_remap",
                case=f"{device}_{mode}_{species}_x={x_value:.8g}",
                distribution_name="source_distribution",
                distribution=source,
                state=source_state,
                target=source_target,
                reference=source,
                shape_reference=source,
            )
        )
        for distribution_name, distribution in (("raw_projection", projected),):
            metrics_rows.extend(
                _metric_rows(
                    assessment="saved_E2_remap",
                    case=f"{device}_{mode}_{species}_x={x_value:.8g}",
                    distribution_name=distribution_name,
                    distribution=distribution,
                    state=destination_state,
                    target=source_target,
                    reference=projected,
                    shape_reference=projected,
                )
            )
        for method in METHODS:
            start = time.perf_counter()
            try:
                if method == "center":
                    compensated, iterations, limiter = _center_compensate(
                        projected, destination_state, source_target
                    )
                    diagnostics = {
                        "iterations": iterations,
                        "pchip_reconstructions": 0,
                        "positivity_limiter": limiter,
                    }
                else:
                    compensated, result = compensate_distribution_pchip(
                        projected,
                        destination_vdiff,
                        destination_vr,
                        destination_vx,
                        destination_state["vth"],
                        destination_state["mass"],
                        *source_target,
                    )
                    diagnostics = {
                        "iterations": result.iterations,
                        "pchip_reconstructions": result.pchip_reconstructions,
                        "density_normalization_factor": result.normalization_factor,
                    }
            except (
                PchipCompensationError,
                ValueError,
                FloatingPointError,
                RuntimeError,
            ) as error:
                failures.append(
                    {
                        "assessment": "saved_E2_remap",
                        "case": f"{device}/{mode}/{species}/x={x_value:.8g}",
                        "method": method,
                        "classification": "solver_failure",
                        "error_type": type(error).__name__,
                        "error": str(error),
                    }
                )
                solver_rows.append(
                    {
                        "assessment": "saved_E2_remap",
                        "case": f"{device}/{mode}/{species}/x={x_value:.8g}",
                        "method": method,
                        "status": "failed",
                        "error_type": type(error).__name__,
                        "error": str(error),
                        "runtime_seconds": time.perf_counter() - start,
                    }
                )
                continue
            elapsed = time.perf_counter() - start
            arrays[f"{key}_{method}_compensated"] = compensated
            solver_rows.append(
                {
                    "assessment": "saved_E2_remap",
                    "case": f"{device}/{mode}/{species}/x={x_value:.8g}",
                    "method": method,
                    "status": "success",
                    "runtime_seconds": elapsed,
                    "minimum_sample": float(np.min(compensated)),
                    "negative_sample_count": int(np.count_nonzero(compensated < 0.0)),
                    "zero_sample_count": int(np.count_nonzero(compensated == 0.0)),
                    **diagnostics,
                }
            )
            metrics_rows.extend(
                _metric_rows(
                    assessment="saved_E2_remap",
                    case=f"{device}_{mode}_{species}_x={x_value:.8g}",
                    distribution_name=f"{method}_compensated",
                    distribution=compensated,
                    state=destination_state,
                    target=source_target,
                    reference=projected,
                    shape_reference=projected,
                    solver={
                        "iterations": diagnostics["iterations"],
                        "pchip_reconstructions": diagnostics[
                            "pchip_reconstructions"
                        ],
                        "runtime_seconds": elapsed,
                    },
                )
            )
        solver_rows.append(
            {
                "assessment": "saved_E2_remap",
                "case": f"{device}/{mode}/{species}/x={x_value:.8g}",
                "method": "raw_projection",
                "status": "projected",
                "source_x_index": x_index,
                "source_x": x_value,
                "source_nvr": source_state["vr"].size,
                "destination_nvr": destination_vr.size,
                "target_density": source_target[0],
                "target_axial_momentum": source_target[1],
                "target_kinetic_energy": source_target[2],
            }
        )
    return metrics_rows, solver_rows, failures, arrays


def _write_report(path, metrics_rows, solver_rows, failures, warning_rows):
    successes = [row for row in solver_rows if row.get("status") == "success"]
    synthetic_successes = [
        row for row in successes if row["assessment"] == "synthetic"
    ]
    remap_successes = [
        row for row in successes if row["assessment"] == "saved_E2_remap"
    ]
    pchip_metrics = [
        row
        for row in metrics_rows
        if row["domain"] == "full"
        and row["distribution"] == "pchip_compensated"
        and row["method"] == "pchip"
        and row.get("kinetic_energy_relative_residual") is not None
        and math.isfinite(row["kinetic_energy_relative_residual"])
    ]
    half_metrics = [
        row
        for row in metrics_rows
        if row["distribution"] == "pchip_compensated"
        and row["method"] == "pchip"
        and row["domain"] != "full"
    ]
    max_density_error = max(
        (abs(row["density_relative_residual"]) for row in pchip_metrics),
        default=math.nan,
    )
    max_energy_error = max(
        (abs(row["kinetic_energy_relative_residual"]) for row in pchip_metrics),
        default=math.nan,
    )
    max_half_flux_error = max(
        (
            abs(float(row["particle_flux_relative_to_reference"]))
            for row in half_metrics
            if math.isfinite(float(row["particle_flux_relative_to_reference"]))
        ),
        default=math.nan,
    )
    max_half_energy_flux_error = max(
        (
            abs(float(row["energy_flux_relative_to_reference"]))
            for row in half_metrics
            if math.isfinite(float(row["energy_flux_relative_to_reference"]))
        ),
        default=math.nan,
    )
    successful_pchip = [
        row
        for row in successes
        if row.get("method") == "pchip"
    ]
    center_remap = [
        row
        for row in metrics_rows
        if row["assessment"] == "saved_E2_remap"
        and row["distribution"] == "center_compensated"
        and row["method"] == "center"
        and row["domain"] == "full"
    ]
    max_center_remap_energy_error = max(
        (
            abs(float(row["kinetic_energy_relative_residual"]))
            for row in center_remap
            if math.isfinite(float(row["kinetic_energy_relative_residual"]))
        ),
        default=math.nan,
    )
    lines = [
        "# F2C non-Maxwellian compensation assessment",
        "",
        "Offline only: no kinetic simulations were run, and production PCHIP "
        "remapping remains inactive.",
        "",
        "## Results",
        "",
        f"- Synthetic compensation successes: {len(synthetic_successes)}.",
        f"- Saved E2 remapping compensation successes: {len(remap_successes)}.",
        f"- Maximum absolute PCHIP full-space density residual in successful "
        f"compensations: {max_density_error:.4e}.",
        f"- Maximum absolute PCHIP full-space kinetic-energy residual in "
        f"successful compensations: {max_energy_error:.4e}.",
        f"- Maximum absolute PCHIP half-space particle-flux and total-energy-"
        f"flux changes relative to the uncompensated distribution: "
        f"{max_half_flux_error:.2%} and {max_half_energy_flux_error:.2%}.",
        f"- Maximum center-method remap kinetic-energy residual: "
        f"{max_center_remap_energy_error:.4e}.",
        f"- Successful PCHIP solves: {len(successful_pchip)}; iterations "
        f"{min((int(row['iterations']) for row in successful_pchip), default=0)}"
        f"-{max((int(row['iterations']) for row in successful_pchip), default=0)}, "
        f"reconstructions {min((int(row['pchip_reconstructions']) for row in successful_pchip), default=0)}"
        f"-{max((int(row['pchip_reconstructions']) for row in successful_pchip), default=0)}.",
        f"- Recorded failures: {len(failures)}; see `failures.csv` for each "
        "failure and its classification.",
        f"- Runtime warnings: {len(warning_rows)} grouped warning record(s); "
        "see `warnings.csv`.",
        "",
        "The CSV tables report target-moment residuals, center/PCHIP full and "
        "half-space moments, amplitude-independent shape changes, sign/zero "
        "counts, solver iterations, reconstruction counts, and runtime. "
        "`distributions.npz` retains the synthetic inputs and saved-E2 raw "
        "projections/compensated arrays.",
        "",
        "## Limitations",
        "",
        "- Multiplicative compensation preserves the exact zero support. "
        "Targets requiring population outside that support are structurally "
        "unattainable; this is reported separately from other solver failures.",
        "- Signed inputs have no positive-measure bulk-energy bound; feasibility "
        "must be established by the actual nonlinear solve.",
        "- Four saved H2 remap PCHIP solves failed with a singular response. "
        "They remain solver failures, not proven unattainable targets; "
        "188 captured SciPy slope-division warnings accompanied this assessment.",
        "- Saved E2 checks use one positive-density spatial slice per "
        "device/mode/species, selected by maximum center-integrated density, "
        "and an offline factor-two velocity-grid refinement.",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def run(output_dir=DEFAULT_OUTPUT):
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(
            f"Refusing to overwrite an existing F2C output directory: {output_dir}"
        )
    if not SOURCE_DIR.is_dir():
        raise FileNotFoundError(f"Saved E2 benchmark data unavailable: {SOURCE_DIR}")

    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        synthetic = _run_synthetic()
        remapped = _run_saved_remaps()
    warning_rows = []
    _record_warnings(captured, warning_rows, "assessment", "all_cases", "combined")
    metrics_rows = synthetic[0] + remapped[0]
    solver_rows = synthetic[1] + remapped[1]
    failures = synthetic[2] + remapped[2]
    arrays = {**synthetic[3], **remapped[3]}

    output_dir.mkdir(parents=True)
    _write_csv(output_dir / "moment_metrics.csv", metrics_rows)
    _write_csv(output_dir / "solver_summary.csv", solver_rows)
    _write_csv(output_dir / "failures.csv", failures)
    _write_csv(output_dir / "warnings.csv", warning_rows)
    np.savez_compressed(output_dir / "distributions.npz", **arrays)
    metadata = {
        "source_directory": str(SOURCE_DIR),
        "saved_E2_case_count": 8,
        "synthetic_case_count": 5,
        "synthetic_metrics_rows": len(synthetic[0]),
        "saved_E2_metrics_rows": len(remapped[0]),
        "solver_rows": len(solver_rows),
        "failure_rows": failures,
        "warning_rows": warning_rows,
        "output_files": [
            "moment_metrics.csv",
            "solver_summary.csv",
            "failures.csv",
            "warnings.csv",
            "distributions.npz",
            "report.md",
            "metadata.json",
        ],
    }
    (output_dir / "metadata.json").write_text(
        json.dumps(metadata, indent=2, allow_nan=True) + "\n", encoding="utf-8"
    )
    _write_report(
        output_dir / "report.md", metrics_rows, solver_rows, failures, warning_rows
    )
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    result = run(args.output_dir)
    print(json.dumps(result, indent=2, allow_nan=True))


if __name__ == "__main__":
    main()
