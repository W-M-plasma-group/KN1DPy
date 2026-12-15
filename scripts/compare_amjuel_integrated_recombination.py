"""Compare Janev and AMJUEL recombination in existing KN1DPy plasma cases."""

import argparse
import copy
import csv
from contextlib import redirect_stdout
import importlib
import io
import json
from pathlib import Path
import re
import tomllib
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import readsav

from KN1DPy.rates.amjuel.h4_rec_h1s_data import (
    DENSITY_MAX_M3,
    DENSITY_MIN_M3,
    MODEL as AMJUEL_MODEL,
    REACTION_IDENTIFIER,
    SOURCE_AUTHOR,
    SOURCE_PDF_PAGE,
    SOURCE_PRINTED_PAGE,
    SOURCE_REFERENCE,
    SOURCE_VERSION,
    TEMPERATURE_MAX_EV,
    TEMPERATURE_MIN_EV,
)
from KN1DPy.rates.amjuel.sigmav_rec_h1s import sigmav_rec_h1s_amjuel
from KN1DPy.rates.janev.sigmav_rec_h1s import sigmav_rec_h1s


ROOT_DIR = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = ROOT_DIR / "Results" / "amjuel_integrated_recombination"
CASES = {
    "MAST-U": (
        ROOT_DIR / "examples" / "MAST-U" / "input" / "mastu_test_in.sav",
        ROOT_DIR / "examples" / "MAST-U" / "python_output" / "config.toml",
    ),
    "C-Mod": (
        ROOT_DIR / "examples" / "C-Mod" / "input" / "cmod_test_in.sav",
        ROOT_DIR / "examples" / "C-Mod" / "python_output" / "config.toml",
    ),
    "DIII-D": (
        ROOT_DIR / "examples" / "DIII-D" / "input" / "diiid_test_in.sav",
        ROOT_DIR / "examples" / "DIII-D" / "python_output" / "config.toml",
    ),
}
MODELS = (("Janev", "janev"), ("AMJUEL H.4 2.1.8", "amjuel"))
IONIZATION_OPTION = "amjuel"
TRUNCATE = 1.0e-3
MAX_GENERATIONS = 100
CONVERGENCE_PATTERN = re.compile(
    r"Maximum Normalized change in nH2:\s*"
    r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?|nan|inf)",
    re.IGNORECASE,
)
KN1D_MODULE = importlib.import_module("KN1DPy.kn1d")


def _resolve_path(path: Path) -> Path:
    return path if path.is_absolute() else ROOT_DIR / path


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
    profile_names = ("x", "Ti", "Te", "n", "vxi", "LC", "PipeDia")
    for name in profile_names:
        values = profiles[name]
        if values.ndim != 1 or not np.all(np.isfinite(values)):
            raise ValueError(f"Input profile {name} must be a finite 1-D array")
    if np.any(profiles["Te"] <= 0.0) or np.any(profiles["n"] < 0.0):
        raise ValueError("Electron temperatures must be positive and densities nonnegative")
    if np.any(
        (profiles["Te"] < TEMPERATURE_MIN_EV)
        | (profiles["Te"] > TEMPERATURE_MAX_EV)
    ):
        raise ValueError(
            "The AMJUEL recombination comparison requires input temperatures "
            f"within {TEMPERATURE_MIN_EV:g}–{TEMPERATURE_MAX_EV:g} eV"
        )
    return profiles


def _rate_configs(base_config: dict) -> dict[str, dict]:
    configs = {}
    for label, option in MODELS:
        config = copy.deepcopy(base_config)
        config.setdefault("kinetic_h", {})
        config["kinetic_h"]["ion_rate"] = IONIZATION_OPTION
        config["kinetic_h"]["recomb_rate"] = option
        configs[label] = config
    janev_base = copy.deepcopy(configs["Janev"])
    amjuel_base = copy.deepcopy(configs["AMJUEL H.4 2.1.8"])
    janev_base["kinetic_h"].pop("recomb_rate")
    amjuel_base["kinetic_h"].pop("recomb_rate")
    if janev_base != amjuel_base:
        raise ValueError("The two simulation configurations differ beyond recomb_rate")
    return configs


def _relative_error(actual: np.ndarray, expected: np.ndarray) -> float:
    scale = max(float(np.max(np.abs(expected))), np.finfo(float).tiny)
    return float(np.max(np.abs(actual - expected)) / scale)


def _validate_results(label: str, result, raw: dict) -> None:
    for field in (
        "xH",
        "nH",
        "GammaxH",
        "NetHSource",
        "Sion",
        "xH2",
        "nH2",
        "GammaxH2",
    ):
        if not np.all(np.isfinite(np.asarray(getattr(result, field)))):
            raise ValueError(f"{label} produced nonfinite values in {field}")
    for field in ("SRecomb", "Sion", "NetHSource", "xH"):
        if not np.all(np.isfinite(raw[field])):
            raise ValueError(f"{label} raw atomic output contains nonfinite {field}")
    if np.any(np.diff(result.xH) <= 0.0) or np.any(np.diff(result.xH2) <= 0.0):
        raise ValueError(f"{label} produced a non-increasing spatial mesh")
    for field in ("nH", "nH2"):
        values = np.asarray(getattr(result, field))
        tolerance = 1.0e-12 * max(float(np.max(np.abs(values))), 1.0)
        if np.min(values) < -tolerance:
            raise ValueError(f"{label} produced negative {field} beyond roundoff")
    if np.any(raw["Sion"] < 0.0) or np.any(raw["SRecomb"] < 0.0):
        raise ValueError(f"{label} produced a negative reaction source")


def _run_model(
    label: str,
    option: str,
    profiles: dict,
    config: dict,
    output_dir: Path,
) -> tuple[object, dict, dict]:
    raw_dir = output_dir / "raw" / option
    raw_dir.mkdir(parents=True, exist_ok=True)
    log_path = output_dir / f"simulation_{option}.log"
    log_stream = io.StringIO()
    captured_solvers = []
    original_kinetic_class = KN1D_MODULE.KineticH

    class AuditedKineticH(original_kinetic_class):
        def _init_sigv(self):
            super()._init_sigv()
            captured_solvers.append(self)

    warning_messages = []
    KN1D_MODULE.KineticH = AuditedKineticH
    try:
        with warnings.catch_warnings(record=True) as caught_warnings:
            warnings.simplefilter("always")
            try:
                with redirect_stdout(log_stream):
                    result = KN1D_MODULE.kn1d(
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
                        for item in caught_warnings
                    )
                )
    finally:
        KN1D_MODULE.KineticH = original_kinetic_class
        log_text = log_stream.getvalue()
        printed_warnings = [
            line.strip() for line in log_text.splitlines() if "WARNING" in line
        ]
        warning_messages = list(dict.fromkeys(warning_messages + printed_warnings))
        if warning_messages:
            log_text += "\nCaptured runtime warnings:\n"
            log_text += "\n".join(warning_messages) + "\n"
        log_path.write_text(log_text, encoding="utf-8")

    if len(captured_solvers) != 1:
        raise RuntimeError(
            f"Expected one captured KineticH instance for {label}, "
            f"found {len(captured_solvers)}"
        )
    solver = captured_solvers[0]
    if solver.ion_rate_option != IONIZATION_OPTION:
        raise RuntimeError(f"{label} did not use the fixed AMJUEL ionization option")
    if solver.recomb_rate_option != option:
        raise RuntimeError(
            f"{label} selected recombination {solver.recomb_rate_option!r}, "
            f"expected {option!r}"
        )

    deltas = [
        float(match.group(1))
        for match in CONVERGENCE_PATTERN.finditer(log_text)
    ]
    if not deltas or not np.all(np.isfinite(deltas)):
        raise RuntimeError(f"{label} has no finite coupled convergence diagnostics")
    converged = deltas[-1] <= TRUNCATE
    if not converged:
        raise RuntimeError(
            f"{label} did not converge: final normalized nH2 change "
            f"{deltas[-1]:.6g} > {TRUNCATE:g}"
        )

    raw_path = raw_dir / "KN1D_H.npz"
    with np.load(raw_path, allow_pickle=False) as archive:
        raw = {name: np.asarray(archive[name]) for name in archive.files}
    _validate_results(label, result, raw)

    ne = np.asarray(solver.mesh.ne, dtype=float)
    te = np.asarray(solver.mesh.Te, dtype=float)
    coefficient = np.asarray(solver.Internal.sigv[:, 2], dtype=float)
    normalized_rate = np.asarray(solver.Internal.Rec, dtype=float)
    if option == "janev":
        expected_coefficient = np.asarray(sigmav_rec_h1s(te), dtype=float)
    else:
        expected_coefficient = np.asarray(
            sigmav_rec_h1s_amjuel(ne, te), dtype=float
        )
    expected_normalized_rate = ne * coefficient / solver.vth
    np.testing.assert_allclose(
        coefficient, expected_coefficient, rtol=2.0e-14, atol=0.0
    )
    np.testing.assert_allclose(
        normalized_rate, expected_normalized_rate, rtol=2.0e-14, atol=0.0
    )
    expected_recombination_source = (
        solver.vth * solver.Internal.ni * solver.Internal.Rec
    )
    np.testing.assert_allclose(
        raw["SRecomb"], expected_recombination_source, rtol=2.0e-12, atol=0.0
    )
    diagnostics = {
        "model": label,
        "ion_rate": solver.ion_rate_option,
        "recomb_rate": solver.recomb_rate_option,
        "outer_iterations": len(deltas),
        "last_normalized_nH2_change": deltas[-1],
        "convergence_threshold": TRUNCATE,
        "converged": converged,
        "finite_outputs": True,
        "coefficient_relative_error": _relative_error(
            coefficient, expected_coefficient
        ),
        "normalized_rate_relative_error": _relative_error(
            normalized_rate, expected_normalized_rate
        ),
        "recombination_source_relative_error": _relative_error(
            raw["SRecomb"], expected_recombination_source
        ),
        "low_density_limited_points": int(np.count_nonzero(ne < DENSITY_MIN_M3)),
        "high_density_limited_points": int(np.count_nonzero(ne > DENSITY_MAX_M3)),
        "solver_density_min_m3": float(np.min(ne)),
        "solver_density_max_m3": float(np.max(ne)),
        "solver_temperature_min_ev": float(np.min(te)),
        "solver_temperature_max_ev": float(np.max(te)),
        "warnings": warning_messages,
        "log_file": str(log_path.resolve()),
        "raw_output_directory": str(raw_dir.resolve()),
    }
    solver_profiles = {
        "x": np.asarray(solver.mesh.x, dtype=float).copy(),
        "ne": ne.copy(),
        "te": te.copy(),
        "ni": np.asarray(solver.Internal.ni, dtype=float).copy(),
        "krec": coefficient.copy(),
        "rec_normalized": normalized_rate.copy(),
        "vth": np.asarray(solver.vth, dtype=float).copy(),
    }
    return result, raw, {"diagnostics": diagnostics, "solver_profiles": solver_profiles}


def _common_grid(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    lower = max(float(first[0]), float(second[0]))
    upper = min(float(first[-1]), float(second[-1]))
    if not lower < upper:
        raise ValueError("Model outputs have no overlapping spatial domain")
    return np.linspace(lower, upper, 500)


def _interp(x_source: np.ndarray, values: np.ndarray, x_target: np.ndarray) -> np.ndarray:
    return np.interp(x_target, x_source, values)


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _save_figure(fig, output_dir: Path, stem: str) -> None:
    fig.tight_layout()
    fig.savefig(output_dir / f"{stem}.png", dpi=180, bbox_inches="tight")
    fig.savefig(output_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def _max_scaled_difference(reference: np.ndarray, candidate: np.ndarray) -> float:
    scale = max(
        float(np.max(np.abs(reference))),
        float(np.max(np.abs(candidate))),
    )
    return 0.0 if scale == 0.0 else float(np.max(np.abs(candidate - reference)) / scale * 100.0)


def _write_input_csv(output_dir: Path, profiles: dict) -> None:
    _write_csv(
        output_dir / "input_profiles.csv",
        ["x_m", "electron_density_m3", "electron_temperature_eV", "ion_temperature_eV"],
        [
            {
                "x_m": float(x),
                "electron_density_m3": float(ne),
                "electron_temperature_eV": float(te),
                "ion_temperature_eV": float(ti),
            }
            for x, ne, te, ti in zip(
                profiles["x"], profiles["n"], profiles["Te"], profiles["Ti"]
            )
        ],
    )


def _write_comparison_csvs(
    output_dir: Path, results: dict, raw_outputs: dict, solver_profiles: dict
) -> tuple[dict, dict, dict]:
    atomic_x = _common_grid(
        results["Janev"].xH, results["AMJUEL H.4 2.1.8"].xH
    )
    atomic_values = {}
    atomic_rows = []
    for label, _ in MODELS:
        result = results[label]
        raw = raw_outputs[label]
        values = {
            "nH": _interp(result.xH, result.nH, atomic_x),
            "Sion": _interp(result.xH, raw["Sion"], atomic_x),
            "SRecomb": _interp(result.xH, raw["SRecomb"], atomic_x),
            "net_ion_recomb": _interp(
                result.xH, raw["SRecomb"] - raw["Sion"], atomic_x
            ),
            "NetHSource": _interp(result.xH, raw["NetHSource"], atomic_x),
            "GammaxH": _interp(result.xH, result.GammaxH, atomic_x),
        }
        atomic_values[label] = values
        atomic_rows.extend(
            {
                "model": label,
                "x_m": float(x),
                "atomic_neutral_density_m3": float(values["nH"][i]),
                "ionization_source_m3_s": float(values["Sion"][i]),
                "recombination_source_m3_s": float(values["SRecomb"][i]),
                "net_recombination_minus_ionization_source_m3_s": float(
                    values["net_ion_recomb"][i]
                ),
                "solver_net_atomic_source_m3_s": float(values["NetHSource"][i]),
                "atomic_neutral_flux_m2_s": float(values["GammaxH"][i]),
            }
            for i, x in enumerate(atomic_x)
        )
    _write_csv(
        output_dir / "atomic_comparison.csv",
        [
            "model",
            "x_m",
            "atomic_neutral_density_m3",
            "ionization_source_m3_s",
            "recombination_source_m3_s",
            "net_recombination_minus_ionization_source_m3_s",
            "solver_net_atomic_source_m3_s",
            "atomic_neutral_flux_m2_s",
        ],
        atomic_rows,
    )

    molecular_x = _common_grid(
        results["Janev"].xH2, results["AMJUEL H.4 2.1.8"].xH2
    )
    molecular_values = {}
    molecular_rows = []
    for label, _ in MODELS:
        result = results[label]
        values = {
            "nH2": _interp(result.xH2, result.nH2, molecular_x),
            "GammaxH2": _interp(result.xH2, result.GammaxH2, molecular_x),
        }
        molecular_values[label] = values
        molecular_rows.extend(
            {
                "model": label,
                "x_m": float(x),
                "molecular_neutral_density_m3": float(values["nH2"][i]),
                "molecular_neutral_flux_m2_s": float(values["GammaxH2"][i]),
            }
            for i, x in enumerate(molecular_x)
        )
    _write_csv(
        output_dir / "molecular_comparison.csv",
        [
            "model",
            "x_m",
            "molecular_neutral_density_m3",
            "molecular_neutral_flux_m2_s",
        ],
        molecular_rows,
    )

    mesh_rows = []
    for label, _ in MODELS:
        for species, coordinates in (
            ("atomic_H", results[label].xH),
            ("molecular_H2", results[label].xH2),
        ):
            mesh_rows.extend(
                {
                    "model": label,
                    "species": species,
                    "cell_center_m": float(0.5 * (left + right)),
                    "cell_width_m": float(right - left),
                }
                for left, right in zip(coordinates[:-1], coordinates[1:])
            )
    _write_csv(
        output_dir / "mesh_spacing.csv",
        ["model", "species", "cell_center_m", "cell_width_m"],
        mesh_rows,
    )

    coefficient_rows = []
    for label, _ in MODELS:
        values = solver_profiles[label]
        coefficient_rows.extend(
            {
                "model": label,
                "x_m": float(x),
                "electron_density_m3": float(ne),
                "electron_temperature_eV": float(te),
                "ion_density_m3": float(ni),
                "recombination_coefficient_m3_s": float(krec),
                "normalized_recombination_rate_s_inv": float(rec),
            }
            for x, ne, te, ni, krec, rec in zip(
                values["x"],
                values["ne"],
                values["te"],
                values["ni"],
                values["krec"],
                values["rec_normalized"],
            )
        )
    _write_csv(
        output_dir / "recombination_coefficients.csv",
        [
            "model",
            "x_m",
            "electron_density_m3",
            "electron_temperature_eV",
            "ion_density_m3",
            "recombination_coefficient_m3_s",
            "normalized_recombination_rate_s_inv",
        ],
        coefficient_rows,
    )
    return atomic_x, molecular_x, {
        "atomic": atomic_values,
        "molecular": molecular_values,
    }


def _plot_inputs(output_dir: Path, profiles: dict) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(8.5, 7.0), sharex=True)
    axes[0].semilogy(profiles["x"], profiles["n"], color="black")
    axes[0].set_ylabel(r"Electron density $n_e$ (m$^{-3}$)")
    axes[1].semilogy(profiles["x"], profiles["Te"], color="black")
    axes[1].set_ylabel(r"Electron temperature $T_e$ (eV)")
    axes[1].set_xlabel("Coordinate x (m)")
    for axis in axes:
        axis.grid(True, which="both", alpha=0.25)
        axis.axvline(profiles["xlimiter"], color="tab:blue", linestyle="--", label="limiter")
        axis.axvline(profiles["xsep"], color="tab:orange", linestyle=":", label="separatrix")
    axes[0].legend()
    fig.suptitle("Input plasma profiles shared by both recombination runs")
    _save_figure(fig, output_dir, "input_profiles")


def _plot_neutrals(output_dir: Path, atomic_x, molecular_x, values: dict) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(8.5, 7.0))
    for label, _ in MODELS:
        axes[0].semilogy(atomic_x, values["atomic"][label]["nH"], label=label)
        axes[1].semilogy(
            molecular_x, values["molecular"][label]["nH2"], label=label
        )
    axes[0].set_ylabel(r"Atomic neutral density $n_H$ (m$^{-3}$)")
    axes[1].set_ylabel(r"Molecular neutral density $n_{H_2}$ (m$^{-3}$)")
    axes[1].set_xlabel("Coordinate x (m)")
    for axis in axes:
        axis.grid(True, which="both", alpha=0.25)
        axis.legend()
    fig.suptitle("Neutral densities")
    _save_figure(fig, output_dir, "neutral_densities")


def _plot_sources(output_dir: Path, atomic_x, values: dict) -> None:
    fig, axes = plt.subplots(3, 1, figsize=(9.0, 10.0), sharex=True)
    for label, _ in MODELS:
        atomic = values["atomic"][label]
        axes[0].semilogy(atomic_x, atomic["Sion"], label=f"{label}: ionization")
        axes[0].semilogy(
            atomic_x, atomic["SRecomb"], linestyle="--", label=f"{label}: recombination"
        )
        axes[1].plot(atomic_x, atomic["net_ion_recomb"], label=label)
        axes[2].plot(atomic_x, atomic["NetHSource"], label=label)
    axes[0].set_ylabel(r"Reaction source (m$^{-3}$ s$^{-1}$)")
    axes[1].set_ylabel(r"$S_{recomb}-S_{ion}$ (m$^{-3}$ s$^{-1}$)")
    axes[2].set_ylabel(r"Solver net H source (m$^{-3}$ s$^{-1}$)")
    axes[2].set_xlabel("Coordinate x (m)")
    for axis, field in (
        (axes[1], "net_ion_recomb"),
        (axes[2], "NetHSource"),
    ):
        scale = max(
            max(float(np.max(np.abs(values["atomic"][label][field]))) for label, _ in MODELS),
            np.finfo(float).tiny,
        )
        linthresh = max(scale * 1.0e-4, np.finfo(float).tiny)
        axis.set_yscale("symlog", linthresh=linthresh)
        minimum_exponent = int(np.ceil(np.log10(linthresh)))
        maximum_exponent = int(np.ceil(np.log10(scale)))
        positive_ticks = [
            10.0**exponent
            for exponent in range(minimum_exponent, maximum_exponent + 1)
        ]
        ticks = [-tick for tick in reversed(positive_ticks)] + [0.0] + positive_ticks
        axis.set_yticks(ticks)
        axis.tick_params(axis="y", labelsize=8)
    for axis in axes:
        axis.grid(True, which="both", alpha=0.25)
        axis.legend()
    fig.suptitle("Ionization, recombination, and net atomic source")
    _save_figure(fig, output_dir, "atomic_source_comparison")


def _plot_fluxes(output_dir: Path, atomic_x, molecular_x, values: dict) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(8.5, 7.0))
    for label, _ in MODELS:
        axes[0].plot(atomic_x, values["atomic"][label]["GammaxH"], label=label)
        axes[1].plot(
            molecular_x, values["molecular"][label]["GammaxH2"], label=label
        )
    axes[0].set_ylabel(r"Atomic neutral flux (m$^{-2}$ s$^{-1}$)")
    axes[1].set_ylabel(r"Molecular neutral flux (m$^{-2}$ s$^{-1}$)")
    axes[1].set_xlabel("Coordinate x (m)")
    for axis in axes:
        axis.grid(True, alpha=0.25)
        axis.legend()
    fig.suptitle("Neutral fluxes")
    _save_figure(fig, output_dir, "neutral_fluxes")


def _plot_meshes(output_dir: Path, results: dict) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(8.5, 7.0))
    for label, _ in MODELS:
        for axis, coordinates, name in (
            (axes[0], results[label].xH, "Atomic H"),
            (axes[1], results[label].xH2, "Molecular H2"),
        ):
            centers = 0.5 * (coordinates[:-1] + coordinates[1:])
            axis.semilogy(centers, np.diff(coordinates), label=label)
            axis.set_ylabel(f"{name} cell width (m)")
            axis.grid(True, which="both", alpha=0.25)
            axis.legend()
    axes[1].set_xlabel("Coordinate x (m)")
    fig.suptitle("Spatial mesh distribution")
    _save_figure(fig, output_dir, "mesh_distribution")


def _write_case_summary(
    lines: list[str],
    case_name: str,
    input_path: Path,
    config_path: Path,
    profiles: dict,
    results: dict,
    diagnostics: dict,
    values: dict,
) -> None:
    lines.extend(
        [
            f"## {case_name}",
            "",
            f"- Existing input: `{input_path}`; existing configuration: `{config_path}`.",
            f"- Input profiles: {profiles['x'].size} points; electron density "
            f"{profiles['n'].min():.6g}–{profiles['n'].max():.6g} m^-3; electron "
            f"temperature {profiles['Te'].min():.6g}–{profiles['Te'].max():.6g} eV.",
            "- Both runs use AMJUEL H.4 2.1.5 ionization, the same source profiles, "
            "and the same collision configuration. Only `kinetic_h.recomb_rate` differs.",
            "- Config invariant verified: both configurations are identical after "
            "removing `kinetic_h.recomb_rate`.",
        ]
    )
    for label, _ in MODELS:
        run = diagnostics[label]
        lines.append(
            f"- {label}: runtime selection verified as ionization `{run['ion_rate']}` / "
            f"recombination `{run['recomb_rate']}`; {run['outer_iterations']} coupled "
            f"iterations; final normalized H2-density change "
            f"{run['last_normalized_nH2_change']:.6g} (threshold {TRUNCATE:g}); "
            f"converged={run['converged']}; outputs finite."
        )
        lines.append(
            f"  - Dispatch checks: relative coefficient error "
            f"{run['coefficient_relative_error']:.3g}; normalized-rate error "
            f"{run['normalized_rate_relative_error']:.3g}; recombination-source "
            f"identity error {run['recombination_source_relative_error']:.3g}."
        )
        lines.append(
            f"  - Solver mesh rate inputs span n_e={run['solver_density_min_m3']:.6g}–"
            f"{run['solver_density_max_m3']:.6g} m^-3 and T_e="
            f"{run['solver_temperature_min_ev']:.6g}–"
            f"{run['solver_temperature_max_ev']:.6g} eV. AMJUEL density boundary "
            f"points: {run['low_density_limited_points']} below and "
            f"{run['high_density_limited_points']} above the fit interval."
        )
        if run["warnings"]:
            lines.append(
                "  - Captured interpolation/runtime warnings: "
                + "; ".join(run["warnings"])
            )
        else:
            lines.append("  - Captured interpolation/runtime warnings: none.")

    for mesh_name, field in (("atomic H", "xH"), ("molecular H2", "xH2")):
        first = np.asarray(getattr(results["Janev"], field))
        second = np.asarray(getattr(results["AMJUEL H.4 2.1.8"], field))
        if not np.allclose(first, second, rtol=0.0, atol=1.0e-13):
            raise ValueError(f"{case_name} {mesh_name} meshes changed with recombination")
        lines.append(
            f"- {mesh_name} mesh: {first.size} nodes over "
            f"{first[0]:.6g}–{first[-1]:.6g} m; identical between the two runs."
        )

    comparisons = (
        ("atomic", "nH", "Atomic neutral density"),
        ("molecular", "nH2", "Molecular neutral density"),
        ("atomic", "Sion", "Atomic ionization source"),
        ("atomic", "SRecomb", "Atomic recombination source"),
        ("atomic", "net_ion_recomb", "Net recombination-minus-ionization source"),
        ("atomic", "NetHSource", "Solver net atomic source"),
        ("atomic", "GammaxH", "Atomic neutral flux"),
        ("molecular", "GammaxH2", "Molecular neutral flux"),
    )
    for section, field, description in comparisons:
        percent = _max_scaled_difference(
            values[section]["Janev"][field],
            values[section]["AMJUEL H.4 2.1.8"][field],
        )
        lines.append(f"- {description}: peak-scaled maximum difference {percent:.5g}%.")
    lines.append(
        "- `SRecomb - Sion` is the net of the two atomic electron-impact reaction "
        "sources; the solver `NetHSource` additionally includes other neutral sources "
        "and sinks. Recombination changes the coupled neutral solution, so profile "
        "differences are model-response comparisons, not independent accuracy estimates."
    )
    lines.append("")


def generate_comparison(
    cases: tuple[str, ...] = ("MAST-U", "C-Mod"),
    output_root: Path = DEFAULT_OUTPUT,
) -> Path:
    output_root = _resolve_path(output_root)
    output_root.mkdir(parents=True, exist_ok=True)
    lines = [
        "# Integrated Janev-AMJUEL recombination comparison",
        "",
        f"- AMJUEL source: {SOURCE_AUTHOR}, {SOURCE_VERSION}, section H.4 reaction "
        f"{REACTION_IDENTIFIER}, PDF p. {SOURCE_PDF_PAGE} / printed p. "
        f"{SOURCE_PRINTED_PAGE}; {AMJUEL_MODEL}.",
        f"- Source reference: {SOURCE_REFERENCE}. The source fit spans "
        f"{TEMPERATURE_MIN_EV:g}–{TEMPERATURE_MAX_EV:g} eV and "
        f"{DENSITY_MIN_M3:.0e}–{DENSITY_MAX_M3:.0e} m^-3. The evaluator applies "
        "the source-defined corona boundary below the density range and the upper "
        "fit boundary above it; out-of-range temperatures are rejected.",
        "- Ionization is fixed to AMJUEL H.4 2.1.5 in both runs. The recombination "
        "model is the only changed setting. No collision operator or mesh-generation "
        "algorithm was changed.",
        "",
    ]
    case_metadata = {}
    for case_name in cases:
        input_path, config_path = CASES[case_name]
        output_dir = output_root / case_name.replace("-", "").lower()
        output_dir.mkdir(parents=True, exist_ok=True)
        profiles = _load_profiles(input_path)
        with config_path.open("rb") as config_file:
            base_config = tomllib.load(config_file)
        configs = _rate_configs(base_config)
        results, raw_outputs, diagnostics, solver_profiles = {}, {}, {}, {}
        for label, option in MODELS:
            results[label], raw_outputs[label], audit = _run_model(
                label, option, profiles, configs[label], output_dir
            )
            diagnostics[label] = audit["diagnostics"]
            solver_profiles[label] = audit["solver_profiles"]

        for field in ("x", "ne", "te"):
            first = solver_profiles["Janev"][field]
            second = solver_profiles["AMJUEL H.4 2.1.8"][field]
            if not np.array_equal(first, second):
                raise ValueError(
                    f"{case_name} solver {field} inputs differ between models"
                )

        _write_input_csv(output_dir, profiles)
        atomic_x, molecular_x, values = _write_comparison_csvs(
            output_dir, results, raw_outputs, solver_profiles
        )
        _plot_inputs(output_dir, profiles)
        _plot_neutrals(output_dir, atomic_x, molecular_x, values)
        _plot_sources(output_dir, atomic_x, values)
        _plot_fluxes(output_dir, atomic_x, molecular_x, values)
        _plot_meshes(output_dir, results)
        _write_case_summary(
            lines,
            case_name,
            input_path,
            config_path,
            profiles,
            results,
            diagnostics,
            values,
        )
        case_metadata[case_name] = {
            "input": str(input_path.resolve()),
            "base_config": str(config_path.resolve()),
            "output_directory": str(output_dir.resolve()),
            "diagnostics": diagnostics,
        }

    lines.extend(
        [
            "## Interpretation and limitations",
            "",
            "The simulations compare one existing MAST-U case and one existing colder "
            "C-Mod case; C-Mod was selected from the repository inputs because its "
            "electron-temperature range is lower than MAST-U's. This is not a parameter "
            "scan. Differences reflect the selected recombination model and the resulting "
            "coupled neutral response; they do not establish which database is more accurate.",
            "The AMJUEL coefficient is the effective radiative-plus-three-body fit from "
            "the cited source, while the Janev comparison uses the existing Janev rate "
            "function. Johnson–Hinnov was not evaluated, and NUM-019 was not investigated.",
            "The spatial mesh is generated by the existing algorithm. Because ionization "
            "and all mesh inputs are fixed, the atomic and molecular meshes are verified "
            "identical between each model pair.",
            "",
            f"Outputs are retained under `{output_root.resolve()}`. Each case directory "
            "contains PNG/PDF figures, CSV profiles and mesh data, run logs, and raw "
            "KN1DPy NPZ output.",
            "",
        ]
    )
    (output_root / "scientific_summary.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    (output_root / "run_metadata.json").write_text(
        json.dumps(
            {
                "ionization_option": IONIZATION_OPTION,
                "recombination_options": {
                    label: option for label, option in MODELS
                },
                "truncate": TRUNCATE,
                "max_generations": MAX_GENERATIONS,
                "cases": case_metadata,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    return output_root


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cases",
        nargs="+",
        choices=tuple(CASES),
        default=["MAST-U", "C-Mod"],
        help="Existing example cases to compare (default: MAST-U C-Mod)",
    )
    parser.add_argument("--output-root", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    output_root = generate_comparison(tuple(args.cases), args.output_root)
    print(f"Scientific comparison outputs written to {output_root}")


if __name__ == "__main__":
    main()
