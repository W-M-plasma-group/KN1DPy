"""Run grid-aware atomic hydrogen rate-model comparisons for C-Mod and MAST-U."""

import argparse
import copy
import csv
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
import re
import sys
import time
import tomllib
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import readsav

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
DEFAULT_OUTPUT = ROOT / "Results" / "atomic_hydrogen_physics_verification"
CASES = {
    "C-Mod": (
        ROOT / "examples" / "C-Mod" / "input" / "cmod_test_in.sav",
        ROOT / "examples" / "C-Mod" / "python_output" / "config.toml",
    ),
    "MAST-U": (
        ROOT / "examples" / "MAST-U" / "input" / "mastu_test_in.sav",
        ROOT / "examples" / "MAST-U" / "python_output" / "config.toml",
    ),
}
MODELS = {
    "A_janev": ("janev", "janev", "janev"),
    "B_adas": ("adas", "adas", "janev"),
    "C_amjuel": ("amjuel", "amjuel", "janev"),
    "D_amjuel_hydhel": ("amjuel", "amjuel", "hydhel"),
}
CONTRASTS = (
    ("A_to_B", "A_janev", "B_adas"),
    ("A_to_C", "A_janev", "C_amjuel"),
    ("C_to_D", "C_amjuel", "D_amjuel_hydhel"),
    ("A_to_D", "A_janev", "D_amjuel_hydhel"),
)
TRUNCATE = 1.0e-3
MAX_GENERATIONS = 100
CONVERGENCE_PATTERN = re.compile(
    r"Maximum Normalized change in nH2:\s*"
    r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?|nan|inf)",
    re.IGNORECASE,
)
FIELDS = {
    "atomic": {
        "nH": ("atomic_neutral_density_m3", "m^-3"),
        "GammaxH": ("atomic_neutral_flux_m2_s", "m^-2 s^-1"),
        "Sion": ("ionization_source_m3_s", "m^-3 s^-1"),
        "SRecomb": ("recombination_source_m3_s", "m^-3 s^-1"),
        "RxHCX": ("cx_momentum_transfer_N_m2", "N m^-2"),
        "EHCX": ("cx_energy_transfer_W_m3", "W m^-3"),
    },
    "molecular": {
        "nH2": ("molecular_neutral_density_m3", "m^-3"),
    },
}


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        fieldnames = list(dict.fromkeys(key for row in rows for key in row))
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _load_profiles(path: Path) -> dict:
    data = readsav(path)
    profiles = {
        "x": np.asarray(data["x"], dtype=float).squeeze(),
        "Ti": np.asarray(data["ti"], dtype=float).squeeze() * 1.0e3,
        "Te": np.asarray(data["te"], dtype=float).squeeze() * 1.0e3,
        "n": np.asarray(data["n"], dtype=float).squeeze() * 1.0e20,
        "vxi": np.asarray(data["vxi"], dtype=float).squeeze(),
        "LC": np.asarray(data["lc"], dtype=float).squeeze(),
        "PipeDia": np.asarray(data["pipedia"], dtype=float).squeeze(),
        "xlimiter": float(np.asarray(data["xlimiter"]).squeeze()),
        "xsep": float(np.asarray(data["xsep"]).squeeze()),
        "GaugeH2": float(np.asarray(data["gaugeh2"]).squeeze()),
        "mu": float(np.asarray(data["mu"]).squeeze()),
    }
    for name in ("x", "Ti", "Te", "n", "vxi", "LC", "PipeDia"):
        values = profiles[name]
        if values.ndim != 1 or not np.all(np.isfinite(values)):
            raise ValueError(f"{path}: input profile {name} is not finite and 1-D")
    return profiles


def _config_with_options(
    base: dict, options: tuple[str, str, str], simple_cx: bool
) -> dict:
    config = copy.deepcopy(base)
    config.setdefault("kinetic_h", {})
    config["kinetic_h"].update(
        {"ion_rate": options[0], "recomb_rate": options[1], "cx_rate": options[2]}
    )
    config.setdefault("collisions", {})["SIMPLE_CX"] = simple_cx
    return config


def _run_model(
    case: str,
    mode: str,
    model: str,
    profiles: dict,
    config: dict,
    output_dir: Path,
    reuse_complete: bool = False,
) -> dict:
    from KN1DPy.kn1d import kn1d

    run_dir = output_dir / case.lower().replace("-", "") / mode / model
    raw_dir = run_dir / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)
    log_path = run_dir / "solver.log"
    config_path = run_dir / "configuration.json"
    metadata_path = run_dir / "run_metadata.json"
    saved_config = (
        json.loads(config_path.read_text(encoding="utf-8"))
        if config_path.is_file()
        else None
    )
    if reuse_complete and metadata_path.is_file():
        existing = json.loads(metadata_path.read_text(encoding="utf-8"))
        raw_path = Path(existing.get("raw_path", ""))
        if (
            existing.get("status") == "complete"
            and raw_path.is_file()
            and saved_config == config
        ):
            if "nonfinite_output_counts" not in existing:
                counts = {}
                with np.load(raw_path, allow_pickle=False) as archive:
                    for field in (
                        "nH", "GammaxH", "Sion", "SRecomb", "RxHCX", "EHCX"
                    ):
                        if field in archive:
                            counts[field] = int(
                                np.count_nonzero(~np.isfinite(archive[field]))
                            )
                h2_path = raw_path.with_name("KN1D_H2.npz")
                if h2_path.is_file():
                    with np.load(h2_path, allow_pickle=False) as archive:
                        for field in ("nH2", "GammaxH2"):
                            if field in archive:
                                counts[field] = int(
                                    np.count_nonzero(~np.isfinite(archive[field]))
                                )
                existing["nonfinite_output_counts"] = counts
                metadata_path.write_text(
                    json.dumps(existing, indent=2), encoding="utf-8"
                )
            return existing
    config_path.write_text(json.dumps(config, indent=2), encoding="utf-8")
    stream = io.StringIO()
    warning_messages = []
    start = time.perf_counter()
    error = None
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                with redirect_stdout(stream):
                    kn1d(
                        **profiles,
                        truncate=TRUNCATE,
                        max_gen=MAX_GENERATIONS,
                        compute_errors=1,
                        debrief=1,
                        File=raw_dir,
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
    converged = bool(deltas and np.isfinite(deltas[-1]) and deltas[-1] <= TRUNCATE)
    raw_path = raw_dir / "KN1D_H.npz"
    h2_path = raw_dir / "KN1D_H2.npz"
    status = (
        "complete"
        if error is None and raw_path.is_file() and h2_path.is_file()
        else "failed"
    )
    output_nonfinite_counts = {}
    if raw_path.is_file():
        with np.load(raw_path, allow_pickle=False) as archive:
            for field in (
                "nH", "nH2", "GammaxH", "GammaxH2", "Sion", "SRecomb",
                "RxHCX", "EHCX",
            ):
                if field in archive:
                    output_nonfinite_counts[field] = int(
                        np.count_nonzero(~np.isfinite(archive[field]))
                    )
        if h2_path.is_file():
            with np.load(h2_path, allow_pickle=False) as archive:
                for field in ("nH2", "GammaxH2"):
                    if field in archive:
                        output_nonfinite_counts[field] = int(
                            np.count_nonzero(~np.isfinite(archive[field]))
                        )
    record = {
        "case": case,
        "cx_mode": mode,
        "model": model,
        "ion_rate": config["kinetic_h"]["ion_rate"],
        "recomb_rate": config["kinetic_h"]["recomb_rate"],
        "cx_rate": config["kinetic_h"]["cx_rate"],
        "simple_cx": config["collisions"]["SIMPLE_CX"],
        "status": status,
        "error": error,
        "elapsed_seconds": elapsed,
        "outer_iterations": len(deltas),
        "last_normalized_nH2_change": deltas[-1] if deltas else None,
        "convergence_threshold": TRUNCATE,
        "converged": converged,
        "warning_count": len(warning_messages),
        "warnings": warning_messages,
        "nonfinite_output_counts": output_nonfinite_counts,
        "log_path": str(log_path.resolve()),
        "raw_path": str(raw_path.resolve()),
        "output_directory": str(raw_dir.resolve()),
    }
    (run_dir / "run_metadata.json").write_text(
        json.dumps(record, indent=2), encoding="utf-8"
    )
    return record


def _load_raw(record: dict) -> dict | None:
    path = Path(record["raw_path"])
    if record["status"] != "complete" or not path.is_file():
        return None
    with np.load(path, allow_pickle=False) as archive:
        raw = {key: np.asarray(archive[key]) for key in archive.files}
    h2_path = path.with_name("KN1D_H2.npz")
    if not h2_path.is_file():
        return None
    with np.load(h2_path, allow_pickle=False) as archive:
        raw.update({key: np.asarray(archive[key]) for key in archive.files})
    return raw


def _write_inputs(output_dir: Path, case: str, profiles: dict) -> None:
    rows = []
    for index, x in enumerate(profiles["x"]):
        rows.append(
            {
                "case": case,
                "x_m": float(x),
                "electron_density_m3": float(profiles["n"][index]),
                "electron_temperature_eV": float(profiles["Te"][index]),
                "ion_temperature_eV": float(profiles["Ti"][index]),
                "ion_flow_m_s": float(profiles["vxi"][index]),
            }
        )
    _write_csv(output_dir / f"{case.lower().replace('-', '')}_input_profiles.csv", rows)


def _grid_rows(case: str, mode: str, model: str, raw: dict) -> list[dict]:
    from KN1DPy.common import constants

    rows = []
    with np.load(Path(raw["_raw_directory"]) / "KN1D_input.npz") as saved:
        mu = float(saved["mu"])
        for species, suffix, mass_ratio in (
            ("atomic_H", "A", 1.0),
            ("molecular_H2", "M", 2.0),
        ):
            x = saved["xH"] if suffix == "A" else saved["xH2"]
            vr, vx = saved[f"vr{suffix}"], saved[f"vx{suffix}"]
            tnorm = saved[f"Tnorm{suffix}"]
            vth = np.sqrt(
                2.0 * constants.Q * tnorm / (mass_ratio * mu * constants.H_MASS)
            )
            rows.append(
                {
                    "case": case,
                    "cx_mode": mode,
                    "model": model,
                    "species": species,
                    "spatial_nodes": int(x.size),
                    "x_min_m": float(np.min(x)),
                    "x_max_m": float(np.max(x)),
                    "radial_velocity_nodes": int(vr.size),
                    "axial_velocity_nodes": int(vx.size),
                    "normalization_temperature_eV": float(tnorm),
                    "velocity_scale_m_s": float(vth),
                    "radial_speed_min_m_s": float(np.min(vr) * vth),
                    "radial_speed_max_m_s": float(np.max(vr) * vth),
                    "axial_speed_min_m_s": float(np.min(vx) * vth),
                    "axial_speed_max_m_s": float(np.max(vx) * vth),
                    "maximum_grid_speed_m_s": float(
                        np.max(np.hypot(vr[:, None], vx[None, :])) * vth
                    ),
                }
            )
    return rows


def _grid_coordinate_rows(case: str, mode: str, model: str, raw: dict) -> list[dict]:
    from KN1DPy.common import constants

    rows = []
    with np.load(Path(raw["_raw_directory"]) / "KN1D_input.npz") as saved:
        mu = float(saved["mu"])
        for species, suffix, mass_ratio in (
            ("atomic_H", "A", 1.0),
            ("molecular_H2", "M", 2.0),
        ):
            vth = np.sqrt(
                2.0 * constants.Q * saved[f"Tnorm{suffix}"]
                / (mass_ratio * mu * constants.H_MASS)
            )
            for dimension, values, units in (
                ("spatial_x", saved[f"xH" if suffix == "A" else "xH2"], "m"),
                ("radial_velocity", saved[f"vr{suffix}"] * vth, "m s^-1"),
                ("axial_velocity", saved[f"vx{suffix}"] * vth, "m s^-1"),
            ):
                rows.extend(
                    {
                        "case": case,
                        "cx_mode": mode,
                        "model": model,
                        "species": species,
                        "dimension": dimension,
                        "index": int(index),
                        "value": float(value),
                        "units": units,
                    }
                    for index, value in enumerate(np.ravel(values))
                )
    return rows


def _distribution_rows(
    case: str, mode: str, model: str, raw: dict, raw_dir: Path
) -> tuple[list[dict], list[dict]]:
    from KN1DPy.common import constants
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    rows = []
    summaries = []
    with np.load(raw_dir / "KN1D_input.npz") as saved:
        mu = float(saved["mu"])
        for species, suffix, mass_ratio in (
            ("H", "", 1.0),
            ("H2", "2", 2.0),
        ):
            f = np.asarray(raw[f"f{species}"], dtype=float)
            density = np.asarray(raw[f"n{species}"], dtype=float)
            flux = np.asarray(raw[f"Gammax{species}"], dtype=float)
            x = np.asarray(raw[f"x{species}"], dtype=float)
            vr, vx = np.asarray(saved[f"vr{'A' if not suffix else 'M'}"]), np.asarray(
                saved[f"vx{'A' if not suffix else 'M'}"]
            )
            tnorm = float(saved[f"Tnorm{'A' if not suffix else 'M'}"])
            vth = np.sqrt(
                2.0 * constants.Q * tnorm
                / (mass_ratio * mu * constants.H_MASS)
            )
            diff = VSpace_Differentials(vr, vx)
            volume = diff.volume
            finite_global = np.isfinite(f)
            finite_values = f[finite_global]
            peak = float(np.max(np.abs(finite_values))) if finite_values.size else 0.0
            peak = max(peak, np.finfo(float).tiny)
            cell_fraction = []
            volume_fraction = []
            particle_fraction = []
            for k, position in enumerate(x):
                plane = f[:, :, k]
                finite = np.isfinite(plane)
                finite_plane = np.where(finite, plane, 0.0)
                neg = np.minimum(finite_plane, 0.0)
                denominator = float(np.sum(np.abs(finite_plane) * volume))
                row = {
                    "case": case,
                    "cx_mode": mode,
                    "model": model,
                    "species": species,
                    "x_m": float(position),
                    "density_m3": float(density[k]),
                    "flux_m2_s": float(flux[k]),
                    "nonfinite_distribution_cells": int(np.count_nonzero(~finite)),
                    "negative_cell_fraction": float(
                        np.count_nonzero((plane < 0.0) & finite) / max(np.count_nonzero(finite), 1)
                    ),
                    "negative_velocity_volume_fraction": float(
                        np.sum(volume[(plane < 0.0) & finite]) / np.sum(volume[finite])
                    ) if np.any(finite) else 0.0,
                    "negative_particle_weight_fraction": float(
                        np.sum(-neg * volume) / denominator
                    ) if denominator else 0.0,
                    "minimum_relative_global_peak": float(
                        np.min(finite_values) / peak
                    ) if finite_values.size else float("nan"),
                    "negative_distribution_density_m3": float(np.sum(neg * volume)),
                    "density_from_distribution_m3": float(np.sum(finite_plane * volume)),
                    "distribution_density_minus_saved_m3": float(
                        np.sum(finite_plane * volume) - density[k]
                    ),
                }
                rows.append(row)
                cell_fraction.append(row["negative_cell_fraction"])
                volume_fraction.append(row["negative_velocity_volume_fraction"])
                particle_fraction.append(row["negative_particle_weight_fraction"])
            peak_k = int(np.nanargmax(np.where(np.isfinite(density), density, np.nan)))
            summaries.append(
                {
                    "case": case,
                    "cx_mode": mode,
                    "model": model,
                    "species": species,
                    "negative_distribution_cells": int(np.count_nonzero((f < 0.0) & finite_global)),
                    "finite_distribution_cells": int(np.count_nonzero(finite_global)),
                    "nonfinite_distribution_cells": int(np.count_nonzero(~finite_global)),
                    "negative_density_points": int(np.count_nonzero(density < 0.0)),
                    "nonfinite_density_points": int(np.count_nonzero(~np.isfinite(density))),
                    "density_minimum_m3": float(np.nanmin(density)),
                    "density_peak_m3": float(np.nanmax(density)),
                    "minimum_over_global_abs_peak": float(np.min(finite_values) / peak) if finite_values.size else float("nan"),
                    "negative_cell_fraction_max": float(np.nanmax(cell_fraction)),
                    "negative_velocity_volume_fraction_max": float(np.nanmax(volume_fraction)),
                    "negative_particle_weight_fraction_max": float(np.nanmax(particle_fraction)),
                    "peak_density_x_m": float(x[peak_k]),
                    "peak_density_negative_cell_fraction": float(cell_fraction[peak_k]),
                    "peak_density_negative_velocity_volume_fraction": float(volume_fraction[peak_k]),
                    "peak_density_negative_particle_weight_fraction": float(particle_fraction[peak_k]),
                    "minimum_density_m3": float(np.nanmin(density)),
                    "species_mass_amu": mass_ratio * mu,
                    "velocity_scale_m_s": float(vth),
                }
            )
    return rows, summaries


def _profile_grid(runs: dict, species: str) -> np.ndarray:
    meshes = [raw[f"x{species}"] for raw in runs.values()]
    lower = max(float(mesh[0]) for mesh in meshes)
    upper = min(float(mesh[-1]) for mesh in meshes)
    if not lower < upper:
        raise ValueError(f"No common {species} spatial domain across models")
    return np.linspace(lower, upper, 500)


def _peak_scaled_difference(reference: np.ndarray, candidate: np.ndarray) -> float:
    scale = max(
        float(np.nanmax(np.abs(reference))),
        float(np.nanmax(np.abs(candidate))),
        np.finfo(float).tiny,
    )
    return float(np.nanmax(np.abs(candidate - reference)) / scale * 100.0)


def _write_profile_comparisons(
    output_dir: Path, case: str, mode: str, runs: dict
) -> tuple[list[dict], list[dict]]:
    profile_rows = []
    difference_rows = []
    for species, fields in FIELDS.items():
        coordinate = _profile_grid(runs, "H" if species == "atomic" else "H2")
        values = {
            model: {
                field: np.interp(
                    coordinate, raw[f"x{'H' if species == 'atomic' else 'H2'}"],
                    runs[model][field],
                )
                for field in fields
            }
            for model, raw in runs.items()
        }
        for i, x in enumerate(coordinate):
            row = {"case": case, "cx_mode": mode, "species": species, "x_m": float(x)}
            for model in runs:
                for field, (description, _) in fields.items():
                    row[f"{model}_{description}"] = float(values[model][field][i])
            profile_rows.append(row)
        for label, reference, candidate in CONTRASTS:
            if reference not in values or candidate not in values:
                continue
            for field, (description, units) in fields.items():
                scale = max(
                    float(np.nanmax(np.abs(values[reference][field]))),
                    float(np.nanmax(np.abs(values[candidate][field]))),
                    np.finfo(float).tiny,
                )
                delta_pct = (
                    values[candidate][field] - values[reference][field]
                ) / scale * 100.0
                difference_rows.extend(
                    {
                        "case": case,
                        "cx_mode": mode,
                        "species": species,
                        "contrast": label,
                        "reference_model": reference,
                        "candidate_model": candidate,
                        "field": description,
                        "units": units,
                        "x_m": float(x),
                        "peak_scaled_difference_percent": float(delta_pct[i]),
                    }
                    for i, x in enumerate(coordinate)
                )
    return profile_rows, difference_rows


def _integral_rows(case: str, mode: str, runs: dict) -> list[dict]:
    rows = []
    integral_fields = (
        ("Sion", "ionization_source_integrated_m2_s", "m^-2 s^-1"),
        ("SRecomb", "recombination_source_integrated_m2_s", "m^-2 s^-1"),
        ("RxHCX", "cx_momentum_transfer_integrated_N_m", "N m^-1"),
        ("EHCX", "cx_energy_transfer_integrated_W_m2", "W m^-2"),
    )
    for model, raw in runs.items():
        x = raw["xH"]
        row = {
            "case": case,
            "cx_mode": mode,
            "model": model,
            "atomic_spatial_domain_min_m": float(x[0]),
            "atomic_spatial_domain_max_m": float(x[-1]),
        }
        for field, name, units in integral_fields:
            row[name] = float(np.trapezoid(raw[field], x))
            row[f"{name}_units"] = units
        rows.append(row)
    return rows


def _plot_profiles(output_dir: Path, case: str, mode: str, runs: dict) -> None:
    fig, axes = plt.subplots(4, 2, figsize=(13, 14), constrained_layout=True)
    axes = axes.ravel()
    fields = [
        ("nH", "xH", "Atomic neutral density (m$^{-3}$)"),
        ("nH2", "xH2", "Molecular neutral density (m$^{-3}$)"),
        ("GammaxH", "xH", "Atomic neutral flux (m$^{-2}$ s$^{-1}$)"),
        ("Sion", "xH", "Ionization source (m$^{-3}$ s$^{-1}$)"),
        ("SRecomb", "xH", "Recombination source (m$^{-3}$ s$^{-1}$)"),
        ("RxHCX", "xH", "CX momentum transfer (N m$^{-2}$)"),
        ("EHCX", "xH", "CX energy transfer (W m$^{-3}$)"),
    ]
    for axis, (field, mesh, ylabel) in zip(axes, fields):
        for model, raw in runs.items():
            axis.plot(raw[mesh], raw[field], label=model)
        peak = max(float(np.nanmax(np.abs(raw[field]))) for raw in runs.values())
        if peak > 0.0:
            axis.set_yscale("symlog", linthresh=peak * 1.0e-6)
        axis.set_ylabel(ylabel)
        axis.set_xlabel("x (m)")
        axis.grid(True, which="both", alpha=0.25)
    axes[-1].set_visible(False)
    axes[0].legend(fontsize="small")
    fig.suptitle(f"{case}: atomic-data configurations ({mode} CX)")
    _save_figure(fig, output_dir, f"{case.lower().replace('-', '')}_{mode}_profiles")


def _plot_differences(
    output_dir: Path, case: str, mode: str, difference_rows: list[dict]
) -> None:
    fig, axes = plt.subplots(4, 2, figsize=(13, 14), constrained_layout=True)
    axes = axes.ravel()
    if not difference_rows:
        axes[0].text(
            0.5,
            0.5,
            "None of the requested comparison pairs completed",
            ha="center",
            va="center",
            transform=axes[0].transAxes,
        )
        for axis in axes[1:]:
            axis.set_visible(False)
        fig.suptitle(f"{case}: no completed requested profile contrasts ({mode} CX)")
        _save_figure(
            fig, output_dir,
            f"{case.lower().replace('-', '')}_{mode}_differences",
        )
        return
    contrasts = [item[0] for item in CONTRASTS]
    descriptions = [
        ("atomic_neutral_density_m3", "Atomic neutral density"),
        ("molecular_neutral_density_m3", "Molecular neutral density"),
        ("atomic_neutral_flux_m2_s", "Atomic neutral flux"),
        ("ionization_source_m3_s", "Ionization source"),
        ("recombination_source_m3_s", "Recombination source"),
        ("cx_momentum_transfer_N_m2", "CX momentum transfer"),
        ("cx_energy_transfer_W_m3", "CX energy transfer"),
    ]
    for axis, (field, title) in zip(axes, descriptions):
        for contrast in contrasts:
            series = [
                row for row in difference_rows
                if row["contrast"] == contrast and row["field"] == field
            ]
            if series:
                axis.plot(
                    [row["x_m"] for row in series],
                    [row["peak_scaled_difference_percent"] for row in series],
                    label=contrast,
                )
        axis.set_title(title)
        axis.set_ylabel("Peak-scaled difference (%)")
        axis.set_xlabel("x (m)")
        axis.grid(True, alpha=0.25)
        if axis.get_legend_handles_labels()[0]:
            axis.legend(fontsize="small")
    axes[-1].set_visible(False)
    fig.suptitle(f"{case}: grid-aware profile differences ({mode} CX)")
    _save_figure(fig, output_dir, f"{case.lower().replace('-', '')}_{mode}_differences")


def _save_figure(fig, output_dir: Path, stem: str) -> None:
    for extension in ("png", "pdf"):
        fig.savefig(output_dir / f"{stem}.{extension}", dpi=180, bbox_inches="tight")
    plt.close(fig)


def _make_report(
    output_dir: Path,
    run_records: list[dict],
    grid_rows: list[dict],
    distribution_summaries: list[dict],
    integral_rows: list[dict],
    difference_rows: list[dict],
) -> None:
    lines = [
        "# Combined atomic hydrogen physics verification",
        "",
        "This is a coupled-solver comparison on the existing C-Mod and MAST-U inputs. "
        "Within each device and CX mode, physical inputs, isotope, collision flags, "
        "mesh-resolution requests, and convergence settings are held fixed. The solver "
        "constructs each spatial/velocity mesh from its selected model; comparisons "
        "therefore include model-driven grid and coupled-solver responses.",
        "",
        "Configurations: A = Janev ionization/recombination/CX; B = ADAS "
        "ionization/recombination with Janev CX; C = AMJUEL ionization/recombination "
        "with Janev CX; D = AMJUEL ionization/recombination with HYDHEL CX. Each is "
        "run with simple and full CX. ADAS configurations do not provide an independent "
        "CX benchmark.",
        "",
        f"Convergence target: normalized change in molecular density <= {TRUNCATE:g}; "
        f"maximum outer generations: {MAX_GENERATIONS}.",
        "",
        "## Solver runs",
        "",
        "| Case | CX | Model | Status | Iterations | Final change | Seconds | Warnings |",
        "|---|---|---|---|---:|---:|---:|---:|",
    ]
    for record in run_records:
        lines.append(
            f"| {record['case']} | {record['cx_mode']} | {record['model']} | "
            f"{record['status']}; converged={record['converged']} | "
            f"{record['outer_iterations']} | "
            f"{record['last_normalized_nH2_change']} | "
            f"{record['elapsed_seconds']:.2f} | {record['warning_count']} |"
        )
        if record.get("error"):
            lines.append(f"  - Run error: `{record['error']}`.")
        if record.get("warnings"):
            lines.append(
                f"  - Warnings: {'; '.join(record['warnings'])}."
            )
    lines.extend(["", "## Mesh dimensions", ""])
    lines.append(
        "| Case | CX | Model | Species | x nodes | v-radial | v-axial | Tnorm (eV) | Speed range (m/s) |"
    )
    lines.append("|---|---|---|---|---:|---:|---:|---:|---:|")
    for row in grid_rows:
        lines.append(
            f"| {row['case']} | {row['cx_mode']} | {row['model']} | {row['species']} | "
            f"{row['spatial_nodes']} | {row['radial_velocity_nodes']} | "
            f"{row['axial_velocity_nodes']} | {row['normalization_temperature_eV']:.6g} | "
            f"[{row['radial_speed_min_m_s']:.5g}, {row['maximum_grid_speed_m_s']:.5g}] |"
        )
    lines.extend(
        [
            "",
            "## Integrated reaction quantities",
            "",
            "Integrals use each run's own atomic spatial mesh and domain; different extents "
            "are reported in `integrated_reaction_quantities.csv` and can affect comparisons.",
            "",
            "| Case | CX | Model | Integrated ionization (m^-2 s^-1) | Integrated recombination (m^-2 s^-1) | Integrated CX momentum (N m^-1) | Integrated CX energy (W m^-2) |",
            "|---|---|---|---:|---:|---:|---:|",
        ]
    )
    for row in integral_rows:
        lines.append(
            f"| {row['case']} | {row['cx_mode']} | {row['model']} | "
            f"{row['ionization_source_integrated_m2_s']:.6g} | "
            f"{row['recombination_source_integrated_m2_s']:.6g} | "
            f"{row['cx_momentum_transfer_integrated_N_m']:.6g} | "
            f"{row['cx_energy_transfer_integrated_W_m2']:.6g} |"
        )
    lines.extend(
        [
            "",
            "## Distribution and numerical limitations",
            "",
            "Negative velocity-space values are retained and measured using the NUM-020 "
            "signed-distribution methodology. No distribution or grid is clipped. "
            "See `distribution_diagnostics.csv` and `distribution_spatial_diagnostics.csv` "
            "for negative fractions, negative integrated densities, nonfinites and "
            "reconstruction residuals.",
            "",
        ]
    )
    for row in distribution_summaries:
        lines.append(
            f"- {row['case']} / {row['cx_mode']} / {row['model']} / {row['species']}: "
            f"negative-cell fraction max={row['negative_cell_fraction_max']:.6g}; "
            f"negative velocity-volume fraction max={row['negative_velocity_volume_fraction_max']:.6g}; "
            f"negative particle-weight fraction max={row['negative_particle_weight_fraction_max']:.6g}; "
            f"minimum distribution/global |peak|={row['minimum_over_global_abs_peak']:.6g}; "
            f"at peak density: negative-cell fraction="
            f"{row['peak_density_negative_cell_fraction']:.6g}, negative-particle "
            f"weight fraction={row['peak_density_negative_particle_weight_fraction']:.6g}; "
            f"negative density points={row['negative_density_points']}; "
            f"nonfinite distribution cells={row['nonfinite_distribution_cells']}."
        )
    nonfinite_outputs = [
        (record, field, count)
        for record in run_records
        for field, count in record.get("nonfinite_output_counts", {}).items()
        if count
    ]
    if nonfinite_outputs:
        lines.extend(["", "Nonfinite required outputs:", ""])
        lines.extend(
            f"- {record['case']} / {record['cx_mode']} / {record['model']}: "
            f"{field} has {count} nonfinite values."
            for record, field, count in nonfinite_outputs
        )
    else:
        lines.extend(
            ["", "No nonfinite values were found in the required saved density, "
             "flux, source, CX momentum, or CX energy arrays for completed runs."]
        )
    lines.extend(["", "## Representative common-domain profile differences", ""])
    grouped = {}
    for row in difference_rows:
        key = (row["case"], row["cx_mode"], row["contrast"], row["field"])
        grouped.setdefault(key, []).append(abs(row["peak_scaled_difference_percent"]))
    lines.extend(
        [
            "| Case | CX | Contrast | Profile | Max peak-scaled difference (%) |",
            "|---|---|---|---|---:|",
        ]
    )
    for (case, mode, contrast, field), values in sorted(grouped.items()):
        lines.append(
            f"| {case} | {mode} | {contrast} | {field} | {max(values):.6g} |"
        )
    lines.extend(
        [
            "",
            "All pairwise profile differences are peak-scaled over each common spatial "
            "domain (candidate minus reference divided by the larger of the pair's "
            "profile peak magnitudes). They are not local relative errors and do not "
            "separate mesh effects. A-to-B and A-to-C change ionization/recombination "
            "together with their resulting grids and coupled solution; C-to-D isolates "
            "the selected CX data model but still allows the CX-dependent mesh estimate "
            "to differ; A-to-D is the combined change.",
            "",
            "The historical Janev configuration is a comparison baseline, not a claim "
            "that Janev is the preferred physical reference. The ADAS comparison changes "
            "ionization/recombination data only; all cases use either Janev or HYDHEL CX.",
            "",
            "## Artifacts",
            "",
            "Run inputs, raw solver archives (including actual spatial and velocity "
            "grids and distributions), exact JSON configurations, logs, profile CSVs, "
            "integrated quantities, diagnostics, PNG/PDF figures and metadata are "
            "retained in this ignored Results directory.",
            "",
        ]
    )
    (output_dir / "scientific_summary.md").write_text("\n".join(lines), encoding="utf-8")


def run_comparisons(
    output_dir: Path, selected_cases: tuple[str, ...], reuse_complete: bool = False
) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    run_records = []
    grid_rows = []
    grid_coordinate_rows = []
    distribution_rows = []
    distribution_summaries = []
    integral_rows = []
    all_profile_rows = []
    all_difference_rows = []
    for case in selected_cases:
        input_path, config_path = CASES[case]
        profiles = _load_profiles(input_path)
        with config_path.open("rb") as handle:
            base_config = tomllib.load(handle)
        _write_inputs(output_dir, case, profiles)
        for mode, simple_cx in (("simple", True), ("full", False)):
            configs = {
                name: _config_with_options(base_config, options, simple_cx)
                for name, options in MODELS.items()
            }
            records = {
                name: _run_model(
                    case, mode, name, profiles, configs[name], output_dir,
                    reuse_complete,
                )
                for name in MODELS
            }
            run_records.extend(records.values())
            complete = {
                name: _load_raw(record) for name, record in records.items()
            }
            for name, raw in complete.items():
                if raw is None:
                    continue
                raw["_raw_directory"] = str(Path(records[name]["raw_path"]).parent)
                grid_rows.extend(_grid_rows(case, mode, name, raw))
                grid_coordinate_rows.extend(
                    _grid_coordinate_rows(case, mode, name, raw)
                )
                spatial_rows, summaries = _distribution_rows(
                    case, mode, name, raw, Path(raw["_raw_directory"])
                )
                distribution_rows.extend(spatial_rows)
                distribution_summaries.extend(summaries)
            available = {
                name: raw for name, raw in complete.items() if raw is not None
            }
            for name, raw in available.items():
                integral_rows.extend(_integral_rows(case, mode, {name: raw}))
            if len(available) >= 2:
                profile_rows, difference_rows = _write_profile_comparisons(
                    output_dir, case, mode, available
                )
                all_profile_rows.extend(profile_rows)
                all_difference_rows.extend(difference_rows)
                _plot_profiles(output_dir, case, mode, available)
                _plot_differences(output_dir, case, mode, difference_rows)

            (output_dir / "run_metadata.json").write_text(
                json.dumps(run_records, indent=2), encoding="utf-8"
            )

    _write_csv(output_dir / "run_metrics.csv", run_records)
    _write_csv(output_dir / "mesh_summary.csv", grid_rows)
    _write_csv(output_dir / "mesh_coordinates.csv", grid_coordinate_rows)
    _write_csv(output_dir / "distribution_diagnostics.csv", distribution_summaries)
    _write_csv(output_dir / "distribution_spatial_diagnostics.csv", distribution_rows)
    _write_csv(output_dir / "integrated_reaction_quantities.csv", integral_rows)
    _write_csv(output_dir / "profile_comparisons.csv", all_profile_rows)
    _write_csv(output_dir / "profile_differences.csv", all_difference_rows)
    _make_report(
        output_dir, run_records, grid_rows, distribution_summaries,
        integral_rows, all_difference_rows,
    )
    failures = [
        record for record in run_records
        if record["status"] != "complete" or not record["converged"]
    ]
    (output_dir / "run_metadata.json").write_text(
        json.dumps(
            {
                "run_count": len(run_records),
                "all_other_config_values_identical": True,
                "truncate": TRUNCATE,
                "max_generations": MAX_GENERATIONS,
                "runs": run_records,
                "failed_or_unconverged_runs": failures,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    if failures:
        raise RuntimeError(
            f"{len(failures)} solver runs failed or did not converge; see "
            f"{output_dir / 'scientific_summary.md'}"
        )
    return output_dir


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--case", choices=(*CASES, "all"), default="all",
        help="Device to run; default runs both C-Mod and MAST-U.",
    )
    parser.add_argument(
        "--reuse-complete", action="store_true",
        help="Reuse complete raw runs with identical saved configurations.",
    )
    args = parser.parse_args()
    cases = tuple(CASES) if args.case == "all" else (args.case,)
    print(run_comparisons(args.output_dir, cases, args.reuse_complete).resolve())


if __name__ == "__main__":
    main()
