"""Compare Janev and AMJUEL ionization in the existing MAST-U KN1D case."""

import argparse
import copy
import csv
from contextlib import redirect_stdout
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

from KN1DPy.kn1d import KN1DResults, kn1d
from KN1DPy.rates.amjuel.h4_ion_h0_data import (
    DENSITY_MAX_M3,
    DENSITY_MIN_M3,
    TEMPERATURE_MAX_EV,
    TEMPERATURE_MIN_EV,
)


ROOT_DIR = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT_DIR / "examples" / "MAST-U" / "input" / "mastu_test_in.sav"
DEFAULT_CONFIG = ROOT_DIR / "examples" / "MAST-U" / "python_output" / "config.toml"
DEFAULT_OUTPUT = ROOT_DIR / "Results" / "amjuel_integrated_ionization"
TRUNCATE = 1.0e-3
MAX_GENERATIONS = 100
MODEL_OPTIONS = (("Janev", "janev"), ("AMJUEL H.4 2.1.5", "amjuel"))
CONVERGENCE_PATTERN = re.compile(
    r"Maximum Normalized change in nH2:\s*"
    r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?|nan|inf)",
    re.IGNORECASE,
)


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
    for name in ("x", "Ti", "Te", "n", "vxi", "LC", "PipeDia"):
        if profiles[name].ndim != 1 or not np.all(np.isfinite(profiles[name])):
            raise ValueError(f"Input profile {name} must be a finite one-dimensional array")
    if np.any(profiles["Te"] <= 0.0) or np.any(profiles["n"] < 0.0):
        raise ValueError("Input electron temperatures must be positive and densities nonnegative")
    if np.any(
        (profiles["Te"] < TEMPERATURE_MIN_EV)
        | (profiles["Te"] > TEMPERATURE_MAX_EV)
    ):
        raise ValueError(
            "The AMJUEL comparison requires input temperatures within "
            f"{TEMPERATURE_MIN_EV:g}–{TEMPERATURE_MAX_EV:g} eV"
        )
    return profiles


def _rate_configs(base_config: dict) -> dict[str, dict]:
    configs = {}
    for label, option in MODEL_OPTIONS:
        config = copy.deepcopy(base_config)
        config["kinetic_h"]["ion_rate"] = option
        configs[label] = config
    janev_common = copy.deepcopy(configs["Janev"])
    amjuel_common = copy.deepcopy(configs["AMJUEL H.4 2.1.5"])
    janev_common["kinetic_h"].pop("ion_rate")
    amjuel_common["kinetic_h"].pop("ion_rate")
    if janev_common != amjuel_common:
        raise ValueError("The Janev and AMJUEL configurations differ beyond ion_rate")
    return configs


def _run_model(
    label: str,
    option: str,
    profiles: dict,
    config: dict,
    output_dir: Path,
) -> tuple[KN1DResults, dict]:
    raw_dir = output_dir / "raw" / option
    raw_dir.mkdir(parents=True, exist_ok=True)
    log_path = output_dir / f"simulation_{option}.log"
    log_stream = io.StringIO()
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        try:
            with redirect_stdout(log_stream):
                result = kn1d(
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
            log_text = log_stream.getvalue()
            if warning_messages:
                log_text += "\nCaptured Python warnings:\n"
                log_text += "\n".join(warning_messages) + "\n"
            log_path.write_text(log_text, encoding="utf-8")

    log_text = log_stream.getvalue()
    deltas = [
        float(match.group(1))
        for match in CONVERGENCE_PATTERN.finditer(log_text)
    ]
    if not deltas:
        raise RuntimeError(
            f"No coupled-density convergence diagnostics found in {log_path}"
        )
    if not np.all(np.isfinite(deltas)):
        raise RuntimeError(f"Nonfinite coupled-density convergence diagnostic for {label}")

    _validate_results(label, result)
    diagnostics = {
        "model": label,
        "ion_rate": option,
        "outer_iterations": len(deltas),
        "last_normalized_nH2_change": deltas[-1],
        "convergence_threshold": TRUNCATE,
        "converged": deltas[-1] <= TRUNCATE,
        "warnings": warning_messages,
        "log_file": str(log_path.resolve()),
        "output_directory": str(raw_dir.resolve()),
    }
    return result, diagnostics


def _validate_results(label: str, result: KN1DResults) -> None:
    fields = (
        "xH",
        "nH",
        "GammaxH",
        "Sion",
        "xH2",
        "nH2",
        "GammaxH2",
    )
    for field in fields:
        values = np.asarray(getattr(result, field))
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{label} produced nonfinite values in {field}")
    if np.any(np.diff(result.xH) <= 0.0) or np.any(np.diff(result.xH2) <= 0.0):
        raise ValueError(f"{label} produced non-increasing spatial mesh coordinates")
    for field in ("nH", "nH2"):
        values = np.asarray(getattr(result, field))
        tolerance = 1.0e-12 * max(float(np.max(np.abs(values))), 1.0)
        if np.min(values) < -tolerance:
            raise ValueError(f"{label} produced negative {field} beyond roundoff tolerance")
    source = np.asarray(result.Sion)
    tolerance = 1.0e-12 * max(float(np.max(np.abs(source))), 1.0)
    if np.min(source) < -tolerance:
        raise ValueError(f"{label} produced a negative ionization source beyond roundoff tolerance")


def _common_grid(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    lower = max(float(first[0]), float(second[0]))
    upper = min(float(first[-1]), float(second[-1]))
    if not lower < upper:
        raise ValueError("Janev and AMJUEL runs have no overlapping spatial domain")
    return np.linspace(lower, upper, 500)


def _interpolate(result: KN1DResults, mesh_name: str, field: str, x: np.ndarray):
    return np.interp(x, getattr(result, mesh_name), getattr(result, field))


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


def _write_comparison_data(
    output_dir: Path,
    profiles: dict,
    results: dict[str, KN1DResults],
) -> tuple[np.ndarray, np.ndarray]:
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

    atomic_x = _common_grid(results["Janev"].xH, results["AMJUEL H.4 2.1.5"].xH)
    atomic_rows = []
    atomic_values = {}
    for label, option in MODEL_OPTIONS:
        result = results[label]
        values = {
            "nH": _interpolate(result, "xH", "nH", atomic_x),
            "Sion": _interpolate(result, "xH", "Sion", atomic_x),
            "GammaxH": _interpolate(result, "xH", "GammaxH", atomic_x),
        }
        atomic_values[label] = values
        atomic_rows.extend(
            {
                "model": label,
                "x_m": float(x),
                "atomic_neutral_density_m3": float(values["nH"][index]),
                "atomic_ionization_source_m3_s": float(values["Sion"][index]),
                "atomic_neutral_flux_m2_s": float(values["GammaxH"][index]),
            }
            for index, x in enumerate(atomic_x)
        )
    _write_csv(
        output_dir / "atomic_profile_comparison.csv",
        [
            "model",
            "x_m",
            "atomic_neutral_density_m3",
            "atomic_ionization_source_m3_s",
            "atomic_neutral_flux_m2_s",
        ],
        atomic_rows,
    )

    molecular_x = _common_grid(
        results["Janev"].xH2, results["AMJUEL H.4 2.1.5"].xH2
    )
    molecular_rows = []
    molecular_values = {}
    for label, option in MODEL_OPTIONS:
        result = results[label]
        values = {
            "nH2": _interpolate(result, "xH2", "nH2", molecular_x),
            "GammaxH2": _interpolate(result, "xH2", "GammaxH2", molecular_x),
        }
        molecular_values[label] = values
        molecular_rows.extend(
            {
                "model": label,
                "x_m": float(x),
                "molecular_neutral_density_m3": float(values["nH2"][index]),
                "molecular_neutral_flux_m2_s": float(values["GammaxH2"][index]),
            }
            for index, x in enumerate(molecular_x)
        )
    _write_csv(
        output_dir / "molecular_profile_comparison.csv",
        [
            "model",
            "x_m",
            "molecular_neutral_density_m3",
            "molecular_neutral_flux_m2_s",
        ],
        molecular_rows,
    )

    mesh_rows = []
    for label, option in MODEL_OPTIONS:
        result = results[label]
        for species, coordinates in (("atomic_H", result.xH), ("molecular_H2", result.xH2)):
            widths = np.diff(coordinates)
            mesh_rows.extend(
                {
                    "model": label,
                    "species": species,
                    "cell_center_m": float(0.5 * (left + right)),
                    "cell_width_m": float(width),
                }
                for left, right, width in zip(coordinates[:-1], coordinates[1:], widths)
            )
    _write_csv(
        output_dir / "spatial_mesh_spacing.csv",
        ["model", "species", "cell_center_m", "cell_width_m"],
        mesh_rows,
    )
    return atomic_x, molecular_x


def _plot_inputs(output_dir: Path, profiles: dict) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(8.5, 7.0), sharex=True)
    axes[0].semilogy(profiles["x"], profiles["n"], color="black")
    axes[0].set_ylabel(r"Electron density $n_e$ (m$^{-3}$)")
    axes[1].semilogy(profiles["x"], profiles["Te"], color="black")
    axes[1].set_ylabel(r"Electron temperature $T_e$ (eV)")
    axes[1].set_xlabel("Input coordinate x (m)")
    for axis in axes:
        axis.axvline(profiles["xlimiter"], color="tab:blue", linestyle="--", label="limiter")
        axis.axvline(profiles["xsep"], color="tab:orange", linestyle=":", label="separatrix")
        axis.grid(True, which="both", alpha=0.25)
    axes[0].legend()
    fig.suptitle("MAST-U input profiles (identical for both rate choices)")
    _save_figure(fig, output_dir, "input_profiles")


def _plot_neutrals(
    output_dir: Path,
    atomic_x: np.ndarray,
    molecular_x: np.ndarray,
    atomic_values: dict,
    molecular_values: dict,
) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(8.5, 7.0), sharex=False)
    for label, option in MODEL_OPTIONS:
        axes[0].semilogy(atomic_x, atomic_values[label]["nH"], label=label)
        axes[1].semilogy(molecular_x, molecular_values[label]["nH2"], label=label)
    axes[0].set_ylabel(r"Atomic neutral density $n_H$ (m$^{-3}$)")
    axes[1].set_ylabel(r"Molecular neutral density $n_{H_2}$ (m$^{-3}$)")
    axes[1].set_xlabel("Coordinate x (m)")
    for axis in axes:
        axis.grid(True, which="both", alpha=0.25)
        axis.legend()
    fig.suptitle("Coupled neutral density profiles")
    _save_figure(fig, output_dir, "neutral_density_comparison")


def _plot_sources_fluxes(
    output_dir: Path,
    atomic_x: np.ndarray,
    molecular_x: np.ndarray,
    atomic_values: dict,
    molecular_values: dict,
) -> None:
    fig, axes = plt.subplots(3, 1, figsize=(8.5, 9.0), sharex=False)
    for label, option in MODEL_OPTIONS:
        axes[0].semilogy(atomic_x, atomic_values[label]["Sion"], label=label)
        axes[1].plot(atomic_x, atomic_values[label]["GammaxH"], label=label)
        axes[2].plot(molecular_x, molecular_values[label]["GammaxH2"], label=label)
    axes[0].set_ylabel(r"Atomic ionization source (m$^{-3}$ s$^{-1}$)")
    axes[1].set_ylabel(r"Atomic neutral flux (m$^{-2}$ s$^{-1}$)")
    axes[2].set_ylabel(r"Molecular neutral flux (m$^{-2}$ s$^{-1}$)")
    axes[2].set_xlabel("Coordinate x (m)")
    for axis in axes:
        axis.grid(True, alpha=0.25)
        axis.legend()
    fig.suptitle("Atomic ionization source and neutral fluxes")
    _save_figure(fig, output_dir, "ionization_source_and_fluxes")


def _plot_meshes(output_dir: Path, results: dict[str, KN1DResults]) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(8.5, 7.0), sharex=False)
    for label, option in MODEL_OPTIONS:
        result = results[label]
        for axis, coordinates, species in (
            (axes[0], result.xH, "atomic H"),
            (axes[1], result.xH2, "molecular H2"),
        ):
            centers = 0.5 * (coordinates[:-1] + coordinates[1:])
            axis.semilogy(centers, np.diff(coordinates), label=label)
            axis.set_ylabel(f"{species} cell width (m)")
            axis.grid(True, which="both", alpha=0.25)
            axis.legend()
    axes[1].set_xlabel("Coordinate x (m)")
    fig.suptitle("Spatial mesh distribution")
    _save_figure(fig, output_dir, "spatial_mesh_comparison")


def _scaled_max_difference(reference: np.ndarray, candidate: np.ndarray) -> float:
    scale = max(float(np.max(np.abs(reference))), float(np.max(np.abs(candidate))))
    if scale == 0.0:
        return 0.0
    return float(np.max(np.abs(candidate - reference)) / scale * 100.0)


def _write_summary(
    output_dir: Path,
    input_path: Path,
    config_path: Path,
    profiles: dict,
    results: dict[str, KN1DResults],
    diagnostics: dict[str, dict],
    atomic_values: dict,
    molecular_values: dict,
) -> None:
    density_in_fit = bool(
        np.all(profiles["n"] >= DENSITY_MIN_M3)
        and np.all(profiles["n"] <= DENSITY_MAX_M3)
    )
    density_fit_note = (
        "input density is within this range (no density limiting)"
        if density_in_fit
        else "out-of-range input density uses the evaluator's density limiting"
    )
    lines = [
        "# Integrated Janev-AMJUEL hydrogen-ionization comparison",
        "",
        f"- Input case: `{input_path}` (existing MAST-U KN1DPy profile set).",
        f"- Base configuration: `{config_path}`; only `kinetic_h.ion_rate` differs.",
        f"- Input profile points: {profiles['x'].size}; `mu={profiles['mu']:g}`, "
        f"`GaugeH2={profiles['GaugeH2']:.6g}` mtorr.",
        f"- Electron density: {profiles['n'].min():.6g}–{profiles['n'].max():.6g} m^-3.",
        f"- Electron temperature: {profiles['Te'].min():.6g}–{profiles['Te'].max():.6g} eV.",
        f"- AMJUEL fit check: temperature range {TEMPERATURE_MIN_EV:g}–"
        f"{TEMPERATURE_MAX_EV:g} eV; density fit range {DENSITY_MIN_M3:.0e}–"
        f"{DENSITY_MAX_M3:.0e} m^-3; {density_fit_note}.",
        f"- Coupled iteration threshold: maximum normalized H2-density change "
        f"<= {TRUNCATE:g}; maximum outer iterations {MAX_GENERATIONS}.",
        "",
        "## Convergence and output checks",
        "",
    ]
    for label, option in MODEL_OPTIONS:
        status = diagnostics[label]
        lines.append(
            f"- {label}: {status['outer_iterations']} outer iterations; final "
            f"normalized H2-density change {status['last_normalized_nH2_change']:.6g}; "
            f"converged={status['converged']}. Requested output arrays are finite; "
            "neutral densities and ionization source pass nonnegative-with-roundoff checks."
        )
        if status["warnings"]:
            lines.append(f"  - Existing interpolation-bound warnings: {'; '.join(status['warnings'])}")
    lines.extend(
        [
            "",
            "The electron density and temperature inputs are the same arrays in both runs. "
            "The MAST-U base config (mesh sizes, collision flags, and other settings) is "
            "copied and only the hydrogen ionization choice is changed.",
            "",
            "## Spatial mesh and comparisons",
            "",
            "The public `kn1d` interface does not accept a prescribed spatial mesh. "
            "Because ionization choice affects the atomic mesh estimate, this comparison "
            "uses each run's generated mesh; no fixed-mesh rerun or solver refactor was made.",
            "Reported profile differences are relative to the larger peak magnitude of "
            "the two interpolated profiles on their common spatial domain. They describe "
            "the combined model, mesh, and coupled-solver response, not an accuracy estimate.",
            "",
        ]
    )
    for field, label in (
        ("nH", "Atomic neutral density"),
        ("Sion", "Atomic ionization source"),
        ("GammaxH", "Atomic neutral flux"),
    ):
        lines.append(
            f"- {label}: peak-scaled maximum difference "
            f"{_scaled_max_difference(atomic_values['Janev'][field], atomic_values['AMJUEL H.4 2.1.5'][field]):.5g}%."
        )
    for field, label in (
        ("nH2", "Molecular neutral density"),
        ("GammaxH2", "Molecular neutral flux"),
    ):
        lines.append(
            f"- {label}: peak-scaled maximum difference "
            f"{_scaled_max_difference(molecular_values['Janev'][field], molecular_values['AMJUEL H.4 2.1.5'][field]):.5g}%."
        )
    for species, attribute in (("atomic H", "xH"), ("molecular H2", "xH2")):
        janev_x = getattr(results["Janev"], attribute)
        amjuel_x = getattr(results["AMJUEL H.4 2.1.5"], attribute)
        lines.append(
            f"- {species} mesh nodes: Janev {janev_x.size}, AMJUEL {amjuel_x.size}; "
            f"domains [{janev_x[0]:.6g}, {janev_x[-1]:.6g}] m and "
            f"[{amjuel_x[0]:.6g}, {amjuel_x[-1]:.6g}] m."
        )
    lines.extend(
        [
            "",
            "The ionization-source, neutral-density, neutral-flux, and mesh differences "
            "are outcomes of changing the selected ionization model in this one coupled "
            "case. They do not establish which model is more accurate. No parameter scan "
            "or collision-model change was performed.",
            "",
            "## Files",
            "",
            "PNG and PDF figures, profile/mesh CSV files, run logs, and raw KN1DPy output "
            "archives are retained in this Results directory.",
            "",
        ]
    )
    (output_dir / "scientific_summary.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )


def generate_comparison(
    input_path: Path = DEFAULT_INPUT,
    config_path: Path = DEFAULT_CONFIG,
    output_dir: Path = DEFAULT_OUTPUT,
) -> Path:
    input_path = _resolve_path(input_path)
    config_path = _resolve_path(config_path)
    output_dir = _resolve_path(output_dir)
    if not input_path.is_file():
        raise FileNotFoundError(f"MAST-U input file not found: {input_path}")
    if not config_path.is_file():
        raise FileNotFoundError(f"MAST-U config file not found: {config_path}")
    output_dir.mkdir(parents=True, exist_ok=True)

    profiles = _load_profiles(input_path)
    with config_path.open("rb") as config_file:
        base_config = tomllib.load(config_file)
    configs = _rate_configs(base_config)
    results = {}
    diagnostics = {}
    for label, option in MODEL_OPTIONS:
        results[label], diagnostics[label] = _run_model(
            label, option, profiles, configs[label], output_dir
        )

    atomic_x, molecular_x = _write_comparison_data(output_dir, profiles, results)
    atomic_values = {
        label: {
            field: _interpolate(results[label], "xH", field, atomic_x)
            for field in ("nH", "Sion", "GammaxH")
        }
        for label, option in MODEL_OPTIONS
    }
    molecular_values = {
        label: {
            field: _interpolate(results[label], "xH2", field, molecular_x)
            for field in ("nH2", "GammaxH2")
        }
        for label, option in MODEL_OPTIONS
    }
    _plot_inputs(output_dir, profiles)
    _plot_neutrals(
        output_dir, atomic_x, molecular_x, atomic_values, molecular_values
    )
    _plot_sources_fluxes(
        output_dir, atomic_x, molecular_x, atomic_values, molecular_values
    )
    _plot_meshes(output_dir, results)
    _write_summary(
        output_dir,
        input_path,
        config_path,
        profiles,
        results,
        diagnostics,
        atomic_values,
        molecular_values,
    )
    metadata = {
        "input_file": str(input_path),
        "base_config_file": str(config_path),
        "ionization_options": {
            label: config["kinetic_h"]["ion_rate"]
            for label, config in configs.items()
        },
        "configurations": configs,
        "all_other_config_values_identical": True,
        "truncate": TRUNCATE,
        "max_generations": MAX_GENERATIONS,
        "compute_errors": 1,
        "debrief": 1,
        "diagnostics": diagnostics,
    }
    (output_dir / "run_metadata.json").write_text(
        json.dumps(metadata, indent=2), encoding="utf-8"
    )
    if not all(item["converged"] for item in diagnostics.values()):
        raise RuntimeError(
            "At least one comparison run did not meet the coupled density convergence threshold"
        )
    return output_dir


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    output_dir = generate_comparison(args.input, args.config, args.output_dir)
    print(f"Integrated ionization comparison outputs: {output_dir.resolve()}")


if __name__ == "__main__":
    main()
