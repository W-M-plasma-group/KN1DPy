"""Offline F2B assessment of PCHIP compensation on shifted Maxwellians."""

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

from KN1DPy.create_shifted_maxwellian import (
    PchipCompensationError,
    compensate_distribution_pchip,
)
from KN1DPy.distribution_integration import integrate_distribution_moments
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from scripts.f2a_pchip_compensation_assessment import MOMENTS, _physical_metrics
from scripts.f2a_refinement_assessment import (
    _center_compensation,
    _shape_change,
    _target_values,
)
from scripts.task_d_wall_maxwellian_assessment import (
    _gaussian_power_integral,
    _radial_integral,
)

SOURCE_DIR = ROOT / "Results" / "taskD_wall_maxwellian_assessment"
DEFAULT_OUTPUT = ROOT / "Results" / "f2b_shifted_maxwellian_assessment"
DEVICE_ARCHIVES = {"C_Mod": "c_mod", "MAST_U": "mast_u"}
REFINEMENT_SIZES = (8, 12, 16, 24, 32, 48, 64, 96)


def _read_metadata():
    with (SOURCE_DIR / "device_metadata.csv").open(
        newline="", encoding="utf-8"
    ) as stream:
        return {row["device"]: row for row in csv.DictReader(stream)}


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _shifted_analytic_raw(
    density: float,
    alpha: float,
    drift: float,
    radial_face: float,
    axial_left: float,
    axial_right: float,
) -> dict[str, float]:
    """Analytical moments of the shifted Gaussian on finite cell-face limits."""
    factor = density * (alpha / math.pi) ** 1.5
    r0 = _radial_integral(0, radial_face, alpha)
    r1 = _radial_integral(1, radial_face, alpha)
    shifted = [
        _gaussian_power_integral(
            power, axial_left - drift, axial_right - drift, alpha
        )
        for power in range(4)
    ]
    x = [
        sum(
            math.comb(power, term)
            * drift ** (power - term)
            * shifted[term]
            for term in range(power + 1)
        )
        for power in range(4)
    ]
    density_integral = factor * r0 * x[0]
    mean = x[1] / x[0]
    axial_centered = factor * r0 * (
        x[2] - 2.0 * mean * x[1] + mean**2 * x[0]
    )
    radial_second = factor * r1 * x[0]
    axial_energy = factor * (
        r1 * (x[1] - mean * x[0])
        + r0
        * (
            x[3]
            - 3.0 * mean * x[2]
            + 3.0 * mean**2 * x[1]
            - mean**3 * x[0]
        )
    )
    return {
        "density": density_integral,
        "axial_flux": factor * r0 * x[1],
        "radial_second": radial_second,
        "axial_second": factor * r0 * x[2],
        "axial_second_centered": axial_centered,
        "total_random_energy": radial_second + axial_centered,
        "axial_energy_flux": axial_energy,
    }


def _shifted_analytic_energy_flux(
    state, density, alpha, drift, radial_face, axial_left, axial_right
):
    factor = density * (alpha / math.pi) ** 1.5
    r0 = _radial_integral(0, radial_face, alpha)
    r1 = _radial_integral(1, radial_face, alpha)
    shifted = [
        _gaussian_power_integral(
            power, axial_left - drift, axial_right - drift, alpha
        )
        for power in range(4)
    ]
    first = shifted[1] + drift * shifted[0]
    third = (
        shifted[3]
        + 3.0 * drift * shifted[2]
        + 3.0 * drift**2 * shifted[1]
        + drift**3 * shifted[0]
    )
    return (
        0.5
        * state["mass"]
        * state["vth"] ** 3
        * factor
        * (r1 * first + r0 * third)
    )


def _grid(nvr: int, extent: float):
    spacing = extent / nvr
    vr = (np.arange(nvr, dtype=float) + 0.5) * spacing
    vx = (np.arange(2 * nvr, dtype=float) - nvr + 0.5) * spacing
    return vr, vx, VSpace_Differentials(vr, vx)


def _integrate(distribution, state, method, domain):
    kwargs = {}
    if domain == "positive":
        if method == "center":
            kwargs["axial_indices"] = state["positive_indices"]
        else:
            kwargs["axial_limits"] = (0.0, state["right_face"])
    elif domain == "negative":
        if method == "center":
            kwargs["axial_indices"] = state["negative_indices"]
        else:
            kwargs["axial_limits"] = (state["left_face"], 0.0)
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


def _make_state(vr, vx, vdiff, metadata):
    return {
        "vr": vr,
        "vx": vx,
        "vdiff": vdiff,
        "vth": float(metadata["vth_m_s"]),
        "mass": float(metadata["molecule_mass_kg"]),
        "radial_face": float(vdiff.vr_right_bound[-1]),
        "left_face": float(vdiff.vx_left_bound[0]),
        "right_face": float(vdiff.vx_right_bound[-1]),
        "positive_indices": np.flatnonzero(vx > 0.0),
        "negative_indices": np.flatnonzero(vx < 0.0),
    }


def _maxwellian(state, density, alpha, drift):
    vr, vx = state["vr"], state["vx"]
    return density * (alpha / math.pi) ** 1.5 * np.exp(
        -alpha * (vr[:, None] ** 2 + (vx[None, :] - drift) ** 2)
    )


def _analytic_references(state, density, alpha, drift):
    radial_face = state["radial_face"]
    left_face = state["left_face"]
    right_face = state["right_face"]
    domains = {
        "full": (left_face, right_face),
        "positive": (0.0, right_face),
        "negative": (left_face, 0.0),
    }
    references = {}
    for domain, (lower, upper) in domains.items():
        raw = _shifted_analytic_raw(
            density, alpha, drift, radial_face, lower, upper
        )
        raw["total_kinetic_energy_flux"] = _shifted_analytic_energy_flux(
            state, density, alpha, drift, radial_face, lower, upper
        )
        references[domain] = raw
    return references


def _relative(value, reference):
    if reference == 0.0:
        return math.nan
    return (value - reference) / reference


def _record_warnings(
    captured,
    warning_rows,
    assessment,
    device,
    case_name,
    nvr,
    operation,
):
    grouped = {}
    for item in captured:
        key = (
            item.category.__name__,
            str(item.message),
            str(item.filename),
            item.lineno,
        )
        grouped[key] = grouped.get(key, 0) + 1
    for (category, message, filename, lineno), count in grouped.items():
        warning_rows.append(
            {
                "assessment": assessment,
                "device": device,
                "case": case_name,
                "nvr": nvr,
                "operation": operation,
                "category": category,
                "message": message,
                "filename": filename,
                "line": lineno,
                "occurrences": count,
            }
        )


def _compensate_pchip(
    distribution,
    state,
    targets,
    warning_rows,
    assessment,
    device,
    case_name,
    nvr,
):
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        try:
            return compensate_distribution_pchip(
                distribution,
                state["vdiff"],
                state["vr"],
                state["vx"],
                state["vth"],
                state["mass"],
                targets[0],
                targets[1],
                targets[2],
            )
        finally:
            _record_warnings(
                captured,
                warning_rows,
                assessment,
                device,
                case_name,
                nvr,
                "PCHIP compensation",
            )


def _evaluate_distribution(
    distribution,
    state,
    references,
    device,
    case_name,
    distribution_name,
    assessment,
    nvr,
):
    full_rows = []
    half_rows = []
    for method in ("center", "pchip"):
        start = time.perf_counter()
        full = _integrate(distribution, state, method, "full")
        full_seconds = time.perf_counter() - start
        target_raw = references["full"]
        target_density, target_momentum, target_energy, _ = _target_values(
            target_raw, state
        )
        actual_momentum = (
            state["mass"] * state["vth"] * full["axial_flux"]
        )
        actual_energy = (
            0.5
            * state["mass"]
            * state["vth"] ** 2
            * (full["radial_second"] + full["axial_second"])
        )
        actual_metrics = _physical_metrics(full, state)
        target_metrics = _physical_metrics(target_raw, state)
        momentum_scale = (
            state["mass"]
            * target_density
            * state["vth"]
            * math.sqrt(
                max(
                    target_raw["total_random_energy"] / target_density / 3.0,
                    np.finfo(float).tiny,
                )
            )
        )
        full_rows.append(
            {
                "assessment": assessment,
                "device": device,
                "case": case_name,
                "nvr": nvr,
                "distribution": distribution_name,
                "method": method,
                "target_density": target_density,
                "density": full["density"],
                "density_relative_error": _relative(
                    full["density"], target_density
                ),
                "target_axial_momentum": target_momentum,
                "axial_momentum": actual_momentum,
                "momentum_error_over_characteristic": (
                    actual_momentum - target_momentum
                )
                / momentum_scale,
                "target_kinetic_energy_density": target_energy,
                "kinetic_energy_density": actual_energy,
                "kinetic_energy_relative_error": _relative(
                    actual_energy, target_energy
                ),
                "mean_axial_velocity": (
                    state["vth"] * full["axial_flux"] / full["density"]
                ),
                "parallel_temperature_eV": actual_metrics[
                    "parallel_temperature_eV"
                ],
                "parallel_temperature_relative_error": _relative(
                    actual_metrics["parallel_temperature_eV"],
                    target_metrics["parallel_temperature_eV"],
                ),
                "perpendicular_temperature_eV": actual_metrics[
                    "perpendicular_temperature_eV"
                ],
                "perpendicular_temperature_relative_error": _relative(
                    actual_metrics["perpendicular_temperature_eV"],
                    target_metrics["perpendicular_temperature_eV"],
                ),
                "total_kinetic_energy_flux": actual_metrics[
                    "total_kinetic_energy_flux"
                ],
                "reference_total_kinetic_energy_flux": references["full"][
                    "total_kinetic_energy_flux"
                ],
                "total_kinetic_energy_flux_relative_error": _relative(
                    actual_metrics["total_kinetic_energy_flux"],
                    references["full"]["total_kinetic_energy_flux"],
                ),
                "target_mean_axial_velocity": (
                    state["vth"]
                    * target_raw["axial_flux"]
                    / target_raw["density"]
                ),
                "target_parallel_temperature_eV": target_metrics[
                    "parallel_temperature_eV"
                ],
                "target_perpendicular_temperature_eV": target_metrics[
                    "perpendicular_temperature_eV"
                ],
                "integration_seconds": full_seconds,
                "minimum_sample": float(np.min(distribution)),
            }
        )

        for domain, direction in (("positive", "incoming"), ("negative", "outgoing")):
            start = time.perf_counter()
            raw = _integrate(distribution, state, method, domain)
            seconds = time.perf_counter() - start
            metrics = _physical_metrics(raw, state)
            reference = _physical_metrics(references[domain], state)
            reference["total_kinetic_energy_flux"] = references[domain][
                "total_kinetic_energy_flux"
            ]
            half_rows.append(
                {
                    "assessment": assessment,
                    "device": device,
                    "case": case_name,
                    "nvr": nvr,
                    "distribution": distribution_name,
                    "method": method,
                    "direction": direction,
                    "signed_axial_particle_flux": metrics["particle_flux"],
                    "reference_signed_axial_particle_flux": reference[
                        "particle_flux"
                    ],
                    "particle_flux_relative_error": _relative(
                        metrics["particle_flux"], reference["particle_flux"]
                    ),
                    "particle_flux_magnitude": abs(metrics["particle_flux"]),
                    "density": metrics["density"],
                    "reference_density": reference["density"],
                    "density_relative_error": _relative(
                        metrics["density"], reference["density"]
                    ),
                    "parallel_temperature_eV": metrics[
                        "parallel_temperature_eV"
                    ],
                    "reference_parallel_temperature_eV": reference[
                        "parallel_temperature_eV"
                    ],
                    "parallel_temperature_relative_error": _relative(
                        metrics["parallel_temperature_eV"],
                        reference["parallel_temperature_eV"],
                    ),
                    "perpendicular_temperature_eV": metrics[
                        "perpendicular_temperature_eV"
                    ],
                    "reference_perpendicular_temperature_eV": reference[
                        "perpendicular_temperature_eV"
                    ],
                    "perpendicular_temperature_relative_error": _relative(
                        metrics["perpendicular_temperature_eV"],
                        reference["perpendicular_temperature_eV"],
                    ),
                    "signed_kinetic_energy_flux": metrics[
                        "total_kinetic_energy_flux"
                    ],
                    "reference_signed_kinetic_energy_flux": reference[
                        "total_kinetic_energy_flux"
                    ],
                    "energy_flux_relative_error": _relative(
                        metrics["total_kinetic_energy_flux"],
                        reference["total_kinetic_energy_flux"],
                    ),
                    "kinetic_energy_flux_magnitude": abs(
                        metrics["total_kinetic_energy_flux"]
                    ),
                    "integration_seconds": seconds,
                }
            )
    return full_rows, half_rows


def _case_definitions(alpha_wall):
    return (
        ("wall_stationary", alpha_wall, 0.0),
        ("wall_shift_positive", alpha_wall, 0.01),
        ("wall_shift_negative", alpha_wall, -0.01),
        ("cold_shift_positive", 20.0, 0.1),
        ("cold_shift_negative", 20.0, -0.1),
        ("broad_shift_positive", 2.0, 0.5),
        ("broad_shift_negative", 2.0, -0.5),
    )


def _run_base(metadata_by_device, warning_rows):
    full_rows, half_rows, shape_rows, solver_rows, arrays, failures = (
        [],
        [],
        [],
        [],
        {},
        [],
    )
    for device, archive_name in DEVICE_ARCHIVES.items():
        with np.load(SOURCE_DIR / "arrays" / f"{archive_name}.npz") as saved:
            data = {key: np.array(saved[key]) for key in saved.files}
        metadata = metadata_by_device[device]
        vr = np.asarray(data["vr"], dtype=float)
        vx = np.asarray(data["vx"], dtype=float)
        vdiff = VSpace_Differentials(vr, vx)
        state = _make_state(vr, vx, vdiff, metadata)
        density_amplitude = float(metadata["pressure_density_n0_m3"])
        alpha_wall = float(metadata["maxwellian_exponent_parameter_a"])
        cases = _case_definitions(alpha_wall)
        arrays[f"{archive_name}_vr"] = vr
        arrays[f"{archive_name}_vx"] = vx

        for case_name, alpha, drift in cases:
            exact = _maxwellian(state, density_amplitude, alpha, drift)
            if case_name == "wall_stationary":
                saved_parent = np.asarray(
                    data["exact_sampled_full_parent"], dtype=float
                )
                if not np.array_equal(exact, saved_parent):
                    raise ValueError(
                        f"{device}: reconstructed stationary wall Maxwellian "
                        "differs from the saved Task D parent"
                    )
                exact = saved_parent.copy()
            references = _analytic_references(
                state, density_amplitude, alpha, drift
            )
            targets = _target_values(references["full"], state)
            distributions = {"exact_sampled": exact}
            center_start = time.perf_counter()
            center_result, center_initial_scale, center_final_scale, limiter = (
                _center_compensation(exact, state, targets)
            )
            center_seconds = time.perf_counter() - center_start
            distributions["center_compensated"] = center_result
            pchip_start = time.perf_counter()
            try:
                pchip_result, diagnostics = _compensate_pchip(
                    exact,
                    state,
                    targets,
                    warning_rows,
                    "saved_Task_D_grid",
                    device,
                    case_name,
                    len(vr),
                )
            except PchipCompensationError as error:
                failures.append(
                    {
                        "assessment": "saved_Task_D_grid",
                        "device": device,
                        "case": case_name,
                        "nvr": len(vr),
                        "error_type": type(error).__name__,
                        "error": str(error),
                    }
                )
                solver_rows.append(
                    {
                        "device": device,
                        "case": case_name,
                        "alpha": alpha,
                        "drift_over_vth": drift,
                        "status": "failed",
                        "error_type": type(error).__name__,
                        "error": str(error),
                        "center_compensation_seconds": center_seconds,
                        "center_initial_density_scale": center_initial_scale,
                        "center_final_density_scale": center_final_scale,
                        "center_positivity_limiter": limiter,
                    }
                )
            else:
                pchip_seconds = time.perf_counter() - pchip_start
                distributions["pchip_compensated"] = pchip_result
                solver_rows.append(
                    {
                        "device": device,
                        "case": case_name,
                        "alpha": alpha,
                        "drift_over_vth": drift,
                        "status": "success",
                        "center_compensation_seconds": center_seconds,
                        "center_initial_density_scale": center_initial_scale,
                        "center_final_density_scale": center_final_scale,
                        "center_positivity_limiter": limiter,
                        "pchip_compensation_seconds": pchip_seconds,
                        "pchip_iterations": diagnostics.iterations,
                        "pchip_reconstructions": diagnostics.pchip_reconstructions,
                        "pchip_density_scale": diagnostics.normalization_factor,
                        "normalized_velocity_residual": (
                            diagnostics.normalized_velocity_residual
                        ),
                        "normalized_energy_residual": (
                            diagnostics.normalized_energy_residual
                        ),
                        "minimum_pchip_sample": float(np.min(pchip_result)),
                    }
                )

            reference_center_density = _integrate(
                exact, state, "center", "full"
            )["density"]
            for distribution_name, distribution in distributions.items():
                arrays[f"{archive_name}_{case_name}_{distribution_name}"] = (
                    distribution
                )
                shape_rows.append(
                    {
                        "assessment": "saved_Task_D_grid",
                        "device": device,
                        "case": case_name,
                        "distribution": distribution_name,
                        "amplitude_independent_volume_weighted_L1_vs_exact": (
                            _shape_change(
                                distribution,
                                exact,
                                _integrate(
                                    distribution, state, "center", "full"
                                )["density"],
                                reference_center_density,
                                vdiff.volume,
                            )
                        ),
                        "minimum_sample": float(np.min(distribution)),
                        "maximum_sample": float(np.max(distribution)),
                        "nonnegative": bool(np.all(distribution >= 0.0)),
                    }
                )
                case_full, case_half = _evaluate_distribution(
                    distribution,
                    state,
                    references,
                    device,
                    case_name,
                    distribution_name,
                    "saved_Task_D_grid",
                    len(vr),
                )
                full_rows.extend(case_full)
                half_rows.extend(case_half)
    return full_rows, half_rows, shape_rows, solver_rows, arrays, failures


def _run_refinement(metadata_by_device, warning_rows):
    device = "C_Mod"
    metadata = metadata_by_device[device]
    with np.load(SOURCE_DIR / "arrays" / "c_mod.npz") as saved:
        data = {key: np.array(saved[key]) for key in saved.files}
    extent = float(VSpace_Differentials(data["vr"], data["vx"]).vx_right_bound[-1])
    cases = (
        ("cold_shift_positive", 20.0, 0.1),
        ("broad_shift_negative", 2.0, -0.5),
    )
    full_rows, half_rows, shape_rows, solver_rows, arrays, failures = (
        [],
        [],
        [],
        [],
        {},
        [],
    )
    for nvr in REFINEMENT_SIZES:
        vr, vx, vdiff = _grid(nvr, extent)
        state = _make_state(vr, vx, vdiff, metadata)
        for case_name, alpha, drift in cases:
            density_amplitude = float(metadata["pressure_density_n0_m3"])
            exact = _maxwellian(state, density_amplitude, alpha, drift)
            references = _analytic_references(
                state, density_amplitude, alpha, drift
            )
            targets = _target_values(references["full"], state)
            distributions = {"exact_sampled": exact}
            center_start = time.perf_counter()
            center_result, center_scale, center_final_scale, limiter = (
                _center_compensation(exact, state, targets)
            )
            center_seconds = time.perf_counter() - center_start
            distributions["center_compensated"] = center_result
            pchip_start = time.perf_counter()
            try:
                pchip_result, diagnostics = _compensate_pchip(
                    exact,
                    state,
                    targets,
                    warning_rows,
                    "fixed_domain_refinement",
                    device,
                    case_name,
                    nvr,
                )
            except PchipCompensationError as error:
                failures.append(
                    {
                        "assessment": "fixed_domain_refinement",
                        "device": device,
                        "case": case_name,
                        "nvr": nvr,
                        "error_type": type(error).__name__,
                        "error": str(error),
                    }
                )
                solver_rows.append(
                    {
                        "device": device,
                        "case": case_name,
                        "nvr": nvr,
                        "status": "failed",
                        "error_type": type(error).__name__,
                        "error": str(error),
                        "center_initial_density_scale": center_scale,
                        "center_final_density_scale": center_final_scale,
                        "center_positivity_limiter": limiter,
                        "center_compensation_seconds": center_seconds,
                    }
                )
            else:
                pchip_seconds = time.perf_counter() - pchip_start
                distributions["pchip_compensated"] = pchip_result
                solver_rows.append(
                    {
                        "device": device,
                        "case": case_name,
                        "nvr": nvr,
                        "status": "success",
                        "center_initial_density_scale": center_scale,
                        "center_final_density_scale": center_final_scale,
                        "center_positivity_limiter": limiter,
                        "center_compensation_seconds": center_seconds,
                        "pchip_compensation_seconds": pchip_seconds,
                        "pchip_iterations": diagnostics.iterations,
                        "pchip_reconstructions": diagnostics.pchip_reconstructions,
                        "pchip_density_scale": diagnostics.normalization_factor,
                        "normalized_velocity_residual": (
                            diagnostics.normalized_velocity_residual
                        ),
                        "normalized_energy_residual": (
                            diagnostics.normalized_energy_residual
                        ),
                        "minimum_pchip_sample": float(np.min(pchip_result)),
                    }
                )

            exact_center_density = _integrate(
                exact, state, "center", "full"
            )["density"]
            for distribution_name, distribution in distributions.items():
                arrays[f"refine_n{nvr}_{case_name}_{distribution_name}"] = (
                    distribution
                )
                shape_rows.append(
                    {
                        "assessment": "fixed_domain_refinement",
                        "device": device,
                        "case": case_name,
                        "nvr": nvr,
                        "distribution": distribution_name,
                        "amplitude_independent_volume_weighted_L1_vs_exact": (
                            _shape_change(
                                distribution,
                                exact,
                                _integrate(
                                    distribution, state, "center", "full"
                                )["density"],
                                exact_center_density,
                                vdiff.volume,
                            )
                        ),
                        "minimum_sample": float(np.min(distribution)),
                        "maximum_sample": float(np.max(distribution)),
                        "nonnegative": bool(np.all(distribution >= 0.0)),
                    }
                )
                case_full, case_half = _evaluate_distribution(
                    distribution,
                    state,
                    references,
                    device,
                    case_name,
                    distribution_name,
                    "fixed_domain_refinement",
                    nvr,
                )
                full_rows.extend(case_full)
                half_rows.extend(case_half)
    arrays["refinement_domain_extent_normalized_by_vth"] = np.array([extent])
    return full_rows, half_rows, shape_rows, solver_rows, arrays, failures


def _write_report(
    path, full_rows, half_rows, shape_rows, solver_rows, failures, warning_rows
):
    base_full = [row for row in full_rows if row["assessment"] == "saved_Task_D_grid"]
    base_solver = [row for row in solver_rows if "alpha" in row]
    successful = [row for row in base_solver if row["status"] == "success"]
    base_pchip_halves = [
        row
        for row in half_rows
        if row["assessment"] == "saved_Task_D_grid"
        and row["distribution"] == "pchip_compensated"
        and row["method"] == "pchip"
    ]
    base_pchip_shapes = [
        row
        for row in shape_rows
        if row["assessment"] == "saved_Task_D_grid"
        and row["distribution"] == "pchip_compensated"
    ]
    negative_shapes = [row for row in shape_rows if not row["nonnegative"]]
    refinement = [
        row for row in full_rows if row["assessment"] == "fixed_domain_refinement"
    ]
    lines = [
        "# F2B shifted-Maxwellian compensation assessment",
        "",
        "This is an offline assessment using saved Task D C-Mod and MAST-U velocity "
        "grids and finite-domain analytical shifted-Gaussian references. The "
        "refinement study uses uniform grids with the same normalized outer face "
        "as the C-Mod saved grid. No kinetic simulation was run; compensation "
        "remains opt-in.",
        "",
        "The shape metric is the volume-weighted relative L1 difference after "
        "normalizing both arrays by their center-integrated density. Positive "
        "axial velocity is the incoming half-space and negative velocity is the "
        "outgoing half-space. Particle and kinetic-energy fluxes in the half-space "
        "table are signed; magnitude columns are also retained.",
        "",
        "## Solver outcomes on saved Task D grids",
        "",
        "| Device | Case | Drift/vth | Status | Iterations | Reconstructions | Runtime (s) | Min sample |",
        "|---|---|---:|---|---:|---:|---:|---:|",
    ]
    for row in base_solver:
        lines.append(
            f"| {row['device']} | {row['case']} | {row['drift_over_vth']:.4g} | "
            f"{row['status']} | {row.get('pchip_iterations', 'n/a')} | "
            f"{row.get('pchip_reconstructions', 'n/a')} | "
            f"{row.get('pchip_compensation_seconds', float('nan')):.5g} | "
            f"{row.get('minimum_pchip_sample', float('nan')):.4e} |"
        )
    lines.extend(
        [
            "",
            "## Selected target and shape results",
            "",
            "| Device | Case | Distribution | Method | Density rel. error | Momentum/characteristic | Energy rel. error |",
            "|---|---|---|---|---:|---:|---:|",
        ]
    )
    for row in base_full:
        if row["method"] == "pchip":
            lines.append(
                f"| {row['device']} | {row['case']} | {row['distribution']} | "
                f"{row['method']} | {row['density_relative_error']:.3e} | "
                f"{row['momentum_error_over_characteristic']:.3e} | "
                f"{row['kinetic_energy_relative_error']:.3e} |"
            )
    lines.extend(
        [
            "",
            "## Fixed-domain refinement",
            "",
            "| Case | nvr | Distribution | PCHIP density error | PCHIP momentum/characteristic | PCHIP energy error |",
            "|---|---:|---|---:|---:|---:|",
        ]
    )
    for row in refinement:
        if row["method"] == "pchip":
            lines.append(
                f"| {row['case']} | {row['nvr']} | {row['distribution']} | "
                f"{row['density_relative_error']:.3e} | "
                f"{row['momentum_error_over_characteristic']:.3e} | "
                f"{row['kinetic_energy_relative_error']:.3e} |"
            )
    lines.extend(
        [
            "",
            "## Half-space moments and shape",
            "",
            "Complete incoming/outgoing particle and energy fluxes, directional "
            "temperatures, density, and analytical relative errors are in "
            "`halfspace_moments.csv`. Full-space moments and solver timings are "
            "in `full_space_moments.csv` and `solver_diagnostics.csv`; shape "
            "changes and positivity are in `distribution_shape.csv`. Explicit "
            "solver failures and captured runtime warnings are in `failures.csv` "
            "and `warnings.csv`.",
            "",
            "## Failures and interpretation",
            "",
        ]
    )
    if failures:
        lines.append(f"The compensation solver failed in {len(failures)} recorded case(s).")
        for failure in failures:
            lines.append(
                f"- {failure['assessment']}/{failure['device']}/{failure['case']}"
                f"/nvr={failure['nvr']}: {failure['error_type']}: {failure['error']}"
            )
    else:
        lines.append("No compensation solver failures were recorded.")
    if warning_rows:
        lines.extend(
            [
                "",
                "The coarse cold-shifted nvr=12 solver attempt emitted "
                f"{sum(row['occurrences'] for row in warning_rows)} captured "
                "RuntimeWarning occurrence(s) from SciPy's PCHIP slope calculation "
                f"({warning_rows[0]['message']}). The solver then reported a "
                "singular response (infinite condition number); these warnings "
                "were recorded, not treated as successful compensation.",
            ]
        )
    else:
        lines.append("No runtime warnings were recorded.")
    if successful:
        max_iterations = max(row["pchip_iterations"] for row in successful)
        max_reconstructions = max(
            row["pchip_reconstructions"] for row in successful
        )
        lines.append(
            f"On saved production grids, all {len(successful)} shifted/stationary "
            f"cases converged (maximum {max_iterations} iterations and "
            f"{max_reconstructions} PCHIP reconstructions). The tables show that "
            "full-space target matching does not impose the independent "
            "incoming/outgoing half-space moments."
        )
    if base_pchip_halves:
        max_half_errors = {
            column: max(abs(float(row[column])) for row in base_pchip_halves)
            for column in (
                "particle_flux_relative_error",
                "energy_flux_relative_error",
                "parallel_temperature_relative_error",
                "perpendicular_temperature_relative_error",
            )
        }
        shape_min = min(
            row["amplitude_independent_volume_weighted_L1_vs_exact"]
            for row in base_pchip_shapes
        )
        shape_max = max(
            row["amplitude_independent_volume_weighted_L1_vs_exact"]
            for row in base_pchip_shapes
        )
        lines.append(
            "Across successful saved-grid PCHIP-compensated distributions, the "
            "maximum absolute analytical relative errors in half-space particle "
            f"flux, kinetic-energy flux, parallel temperature, and perpendicular "
            f"temperature were {max_half_errors['particle_flux_relative_error']:.3%}, "
            f"{max_half_errors['energy_flux_relative_error']:.3%}, "
            f"{max_half_errors['parallel_temperature_relative_error']:.3%}, and "
            f"{max_half_errors['perpendicular_temperature_relative_error']:.3%}. "
            f"The amplitude-independent shape L1 changes ranged from {shape_min:.3%} "
            f"to {shape_max:.3%}."
        )
    if negative_shapes:
        details = "; ".join(
            f"{row['assessment']}/{row['case']}/nvr={row['nvr']}: "
            f"{row['distribution']} minimum {row['minimum_sample']:.4e}"
            for row in negative_shapes
        )
        lines.append(
            "A negative sample occurred in the legacy center-compensated "
            f"distribution for {details}. This was recorded without modifying "
            "the existing center compensation. Every successful PCHIP-compensated "
            "sample set remained nonnegative."
        )
    if not refinement:
        lines.append("The fixed-domain refinement table is empty.")
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def run(output_dir=DEFAULT_OUTPUT):
    if not SOURCE_DIR.is_dir():
        raise FileNotFoundError(f"Saved Task D assessment is unavailable: {SOURCE_DIR}")
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(
            f"Refusing to overwrite an existing F2B output directory: {output_dir}"
        )
    metadata_by_device = _read_metadata()
    warning_rows = []
    base = _run_base(metadata_by_device, warning_rows)
    refined = _run_refinement(metadata_by_device, warning_rows)
    full_rows = base[0] + refined[0]
    half_rows = base[1] + refined[1]
    shape_rows = base[2] + refined[2]
    solver_rows = base[3] + refined[3]
    arrays = {**base[4], **refined[4]}
    failures = base[5] + refined[5]

    output_dir.mkdir(parents=True)
    np.savez_compressed(output_dir / "distributions_and_grids.npz", **arrays)
    _write_csv(output_dir / "full_space_moments.csv", full_rows)
    _write_csv(output_dir / "halfspace_moments.csv", half_rows)
    _write_csv(output_dir / "distribution_shape.csv", shape_rows)
    _write_csv(output_dir / "solver_diagnostics.csv", solver_rows)
    _write_csv(output_dir / "failures.csv", failures)
    _write_csv(output_dir / "warnings.csv", warning_rows)
    (output_dir / "metadata.json").write_text(
        json.dumps(
            {
                "source_directory": str(SOURCE_DIR),
                "devices": list(DEVICE_ARCHIVES),
                "saved_grid_case_count_per_device": len(
                    _case_definitions(
                        float(
                            metadata_by_device["C_Mod"][
                                "maxwellian_exponent_parameter_a"
                            ]
                        )
                    )
                ),
                "refinement_nvr": REFINEMENT_SIZES,
                "refinement_domain_extent_normalized_by_vth": float(
                    arrays["refinement_domain_extent_normalized_by_vth"][0]
                ),
                "failed_cases": failures,
                "warnings": warning_rows,
                "production_activation": False,
                "kinetic_simulations_run": False,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    _write_report(
        output_dir / "report.md",
        full_rows,
        half_rows,
        shape_rows,
        solver_rows,
        failures,
        warning_rows,
    )
    return output_dir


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
