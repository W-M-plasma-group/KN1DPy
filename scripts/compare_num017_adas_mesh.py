"""Compare the MAST-U ADAS case before and after mesh-rate consistency."""

import argparse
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

from KN1DPy.kn1d import KN1DResults, kn1d
from KN1DPy.rates.adas.adas_ionisation import scd_adas
from KN1DPy.rates.janev.sigmav_ion_h0 import sigmav_ion_h0


ROOT_DIR = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT_DIR / "examples" / "MAST-U" / "input" / "mastu_test_in.sav"
DEFAULT_CONFIG = ROOT_DIR / "examples" / "MAST-U" / "python_output" / "config.toml"
DEFAULT_OUTPUT = ROOT_DIR / "Results" / "num017_adas_mesh_comparison"
TRUNCATE = 1.0e-3
MAX_GENERATIONS = 100
CONVERGENCE_PATTERN = re.compile(
    r"Maximum Normalized change in nH2:\s*"
    r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?|nan|inf)",
    re.IGNORECASE,
)

kn1d_module = importlib.import_module("KN1DPy.kn1d")
kinetic_mesh_module = importlib.import_module("KN1DPy.kinetic_mesh")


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
            raise ValueError(f"Input profile {name} must be a finite 1-D array")
    if np.any(profiles["Te"] <= 0.0) or np.any(profiles["n"] < 0.0):
        raise ValueError("Electron temperatures must be positive and densities nonnegative")
    return profiles


def _validate_results(label: str, result: KN1DResults) -> None:
    for field in ("xH", "nH", "GammaxH", "Sion", "xH2", "nH2", "GammaxH2"):
        if not np.all(np.isfinite(np.asarray(getattr(result, field)))):
            raise ValueError(f"{label} produced nonfinite values in {field}")
    if np.any(np.diff(result.xH) <= 0.0) or np.any(np.diff(result.xH2) <= 0.0):
        raise ValueError(f"{label} produced non-increasing spatial coordinates")
    for field in ("nH", "nH2", "Sion"):
        values = np.asarray(getattr(result, field))
        tolerance = 1.0e-12 * max(float(np.max(np.abs(values))), 1.0)
        if np.min(values) < -tolerance:
            raise ValueError(f"{label} produced negative {field} beyond roundoff tolerance")


def _run_stage(
    stage: str,
    profiles: dict,
    config: dict,
    output_dir: Path,
) -> dict:
    stage_dir = output_dir / stage
    raw_dir = stage_dir / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)
    log_path = stage_dir / "simulation.log"
    log_stream = io.StringIO()
    mesh_call_count = 0
    old_mesh_factory = kn1d_module.KineticMesh
    old_scd = getattr(kinetic_mesh_module, "scd_adas", None)

    if stage == "baseline":
        def legacy_mesh_factory(*args, **kwargs):
            mesh_type = args[0] if args else kwargs.get("mesh_type")
            if mesh_type == "h":
                kwargs["ion_rate"] = "janev"
            return old_mesh_factory(*args, **kwargs)

        kn1d_module.KineticMesh = legacy_mesh_factory
    elif stage == "corrected":
        if old_scd is None:
            raise RuntimeError("The corrected mesh dispatch requires kinetic_mesh.scd_adas")

        def monitored_scd(ne, te):
            nonlocal mesh_call_count
            mesh_call_count += 1
            return old_scd(ne, te)

        kinetic_mesh_module.scd_adas = monitored_scd
    else:
        raise ValueError(f"Unknown comparison stage: {stage}")

    try:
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
    finally:
        kn1d_module.KineticMesh = old_mesh_factory
        if old_scd is not None:
            kinetic_mesh_module.scd_adas = old_scd

    _validate_results(stage, result)
    deltas = [
        float(match.group(1))
        for match in CONVERGENCE_PATTERN.finditer(log_stream.getvalue())
    ]
    if not deltas or not np.all(np.isfinite(deltas)):
        raise RuntimeError(f"Invalid coupled-density diagnostics in {log_path}")
    if stage == "corrected" and mesh_call_count != 2:
        raise RuntimeError(
            f"Expected ADAS SCD at both mesh estimates, observed {mesh_call_count} calls"
        )

    metadata = {
        "stage": stage,
        "ion_rate": "adas",
        "solver_ionization": "ADAS SCD",
        "mesh_ionization": (
            "Janev at initial and refined estimates"
            if stage == "baseline"
            else "ADAS SCD at initial and refined estimates"
        ),
        "mesh_adas_calls": mesh_call_count,
        "outer_iterations": len(deltas),
        "last_normalized_nH2_change": deltas[-1],
        "convergence_threshold": TRUNCATE,
        "converged": deltas[-1] <= TRUNCATE,
        "warnings": warning_messages,
        "config": config,
    }
    (stage_dir / "run_metadata.json").write_text(
        json.dumps(metadata, indent=2), encoding="utf-8"
    )
    if not metadata["converged"]:
        raise RuntimeError(f"{stage} run did not converge to the configured threshold")
    return metadata


def _load_outputs(output_dir: Path, stage: str) -> dict:
    raw_dir = output_dir / stage / "raw"
    with np.load(raw_dir / "KN1D_H.npz") as atomic, np.load(
        raw_dir / "KN1D_H2.npz"
    ) as molecular:
        values = {
            "xH": atomic["xH"].copy(),
            "nH": atomic["nH"].copy(),
            "Sion": atomic["Sion"].copy(),
            "GammaxH": atomic["GammaxH"].copy(),
            "xH2": molecular["xH2"].copy(),
            "nH2": molecular["nH2"].copy(),
            "GammaxH2": molecular["GammaxH2"].copy(),
        }
    return values


def _common_grid(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    lower = max(float(first[0]), float(second[0]))
    upper = min(float(first[-1]), float(second[-1]))
    if not lower < upper:
        raise ValueError("Baseline and corrected runs have no common spatial domain")
    return np.linspace(lower, upper, 500)


def _interp(values: dict, mesh: str, field: str, x: np.ndarray) -> np.ndarray:
    return np.interp(x, values[mesh], values[field])


def _write_csv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _save_figure(fig, output_dir: Path, stem: str) -> None:
    fig.tight_layout()
    fig.savefig(output_dir / f"{stem}.png", dpi=180, bbox_inches="tight")
    fig.savefig(output_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def _scaled_difference(first: np.ndarray, second: np.ndarray) -> float:
    scale = max(float(np.max(np.abs(first))), float(np.max(np.abs(second))))
    return 0.0 if scale == 0.0 else float(np.max(np.abs(second - first)) / scale * 100.0)


def generate_report(
    input_path: Path = DEFAULT_INPUT,
    output_dir: Path = DEFAULT_OUTPUT,
) -> Path:
    output_dir = _resolve_path(output_dir)
    profiles = _load_profiles(_resolve_path(input_path))
    runs = {stage: _load_outputs(output_dir, stage) for stage in ("baseline", "corrected")}
    metadata = {
        stage: json.loads((output_dir / stage / "run_metadata.json").read_text())
        for stage in ("baseline", "corrected")
    }
    atomic_x = _common_grid(runs["baseline"]["xH"], runs["corrected"]["xH"])
    molecular_x = _common_grid(runs["baseline"]["xH2"], runs["corrected"]["xH2"])
    atomic = {
        stage: {
            field: _interp(runs[stage], "xH", field, atomic_x)
            for field in ("nH", "Sion", "GammaxH")
        }
        for stage in ("baseline", "corrected")
    }
    molecular = {
        stage: {
            field: _interp(runs[stage], "xH2", field, molecular_x)
            for field in ("nH2", "GammaxH2")
        }
        for stage in ("baseline", "corrected")
    }

    rate_rows = []
    adas_rate = scd_adas(profiles["n"], profiles["Te"])
    janev_rate = sigmav_ion_h0(profiles["Te"])
    for index, x in enumerate(profiles["x"]):
        rate_rows.append(
            {
                "x_m": float(x),
                "electron_density_m3": float(profiles["n"][index]),
                "electron_temperature_eV": float(profiles["Te"][index]),
                "janev_mesh_coefficient_m3_s": float(janev_rate[index]),
                "adas_scd_coefficient_m3_s": float(adas_rate[index]),
            }
        )
    _write_csv(
        output_dir / "input_rate_coefficients.csv",
        [
            "x_m",
            "electron_density_m3",
            "electron_temperature_eV",
            "janev_mesh_coefficient_m3_s",
            "adas_scd_coefficient_m3_s",
        ],
        rate_rows,
    )

    atomic_rows = []
    for stage in ("baseline", "corrected"):
        atomic_rows.extend(
            {
                "stage": stage,
                "x_m": float(x),
                "nH_m3": float(atomic[stage]["nH"][index]),
                "Sion_m3_s": float(atomic[stage]["Sion"][index]),
                "GammaxH_m2_s": float(atomic[stage]["GammaxH"][index]),
            }
            for index, x in enumerate(atomic_x)
        )
    _write_csv(
        output_dir / "atomic_output_comparison.csv",
        ["stage", "x_m", "nH_m3", "Sion_m3_s", "GammaxH_m2_s"],
        atomic_rows,
    )

    molecular_rows = []
    for stage in ("baseline", "corrected"):
        molecular_rows.extend(
            {
                "stage": stage,
                "x_m": float(x),
                "nH2_m3": float(molecular[stage]["nH2"][index]),
                "GammaxH2_m2_s": float(molecular[stage]["GammaxH2"][index]),
            }
            for index, x in enumerate(molecular_x)
        )
    _write_csv(
        output_dir / "molecular_output_comparison.csv",
        ["stage", "x_m", "nH2_m3", "GammaxH2_m2_s"],
        molecular_rows,
    )

    mesh_rows = []
    for stage in ("baseline", "corrected"):
        for species, coordinates in (
            ("atomic_H", runs[stage]["xH"]),
            ("molecular_H2", runs[stage]["xH2"]),
        ):
            mesh_rows.extend(
                {
                    "stage": stage,
                    "species": species,
                    "cell_center_m": float(0.5 * (left + right)),
                    "cell_width_m": float(right - left),
                }
                for left, right in zip(coordinates[:-1], coordinates[1:])
            )
    _write_csv(
        output_dir / "mesh_spacing_comparison.csv",
        ["stage", "species", "cell_center_m", "cell_width_m"],
        mesh_rows,
    )

    fig, axis = plt.subplots(figsize=(8.5, 5.5))
    axis.semilogy(profiles["x"], janev_rate, label="Janev (baseline mesh estimates)")
    axis.semilogy(profiles["x"], adas_rate, label="ADAS SCD (solver and corrected mesh)")
    axis.set(
        xlabel="Input coordinate x (m)",
        ylabel=r"Ionization rate coefficient (m$^3$ s$^{-1}$)",
        title="ADAS SCD and Janev mesh coefficients on MAST-U input profiles",
    )
    axis.grid(True, which="both", alpha=0.25)
    axis.legend()
    _save_figure(fig, output_dir, "input_ionization_coefficients")

    fig, axes = plt.subplots(2, 1, figsize=(8.5, 7.0))
    for stage, label in (("baseline", "Before: Janev mesh estimates"), ("corrected", "After: ADAS mesh estimates")):
        axes[0].semilogy(atomic_x, atomic[stage]["nH"], label=label)
        axes[1].semilogy(molecular_x, molecular[stage]["nH2"], label=label)
    axes[0].set_ylabel(r"Atomic neutral density $n_H$ (m$^{-3}$)")
    axes[1].set_ylabel(r"Molecular neutral density $n_{H_2}$ (m$^{-3}$)")
    axes[1].set_xlabel("Coordinate x (m)")
    for axis in axes:
        axis.grid(True, which="both", alpha=0.25)
        axis.legend()
    fig.suptitle("Coupled neutral densities with ADAS SCD in the kinetic solver")
    _save_figure(fig, output_dir, "neutral_density_before_after")

    fig, axes = plt.subplots(3, 1, figsize=(8.5, 9.0))
    for stage, label in (("baseline", "Before: Janev mesh estimates"), ("corrected", "After: ADAS mesh estimates")):
        axes[0].semilogy(atomic_x, atomic[stage]["Sion"], label=label)
        axes[1].plot(atomic_x, atomic[stage]["GammaxH"], label=label)
        axes[2].plot(molecular_x, molecular[stage]["GammaxH2"], label=label)
    axes[0].set_ylabel(r"Atomic ionization source (m$^{-3}$ s$^{-1}$)")
    axes[1].set_ylabel(r"Atomic neutral flux (m$^{-2}$ s$^{-1}$)")
    axes[2].set_ylabel(r"Molecular neutral flux (m$^{-2}$ s$^{-1}$)")
    axes[2].set_xlabel("Coordinate x (m)")
    for axis in axes:
        axis.grid(True, alpha=0.25)
        axis.legend()
    fig.suptitle("Coupled ionization source and neutral fluxes")
    _save_figure(fig, output_dir, "source_and_flux_before_after")

    fig, axes = plt.subplots(2, 1, figsize=(8.5, 7.0))
    for stage, label in (("baseline", "Before: Janev mesh estimates"), ("corrected", "After: ADAS mesh estimates")):
        for axis, species, key in (
            (axes[0], "atomic H", "xH"),
            (axes[1], "molecular H2", "xH2"),
        ):
            coordinates = runs[stage][key]
            centers = 0.5 * (coordinates[:-1] + coordinates[1:])
            axis.semilogy(centers, np.diff(coordinates), label=label)
            axis.set_ylabel(f"{species} cell width (m)")
            axis.grid(True, which="both", alpha=0.25)
            axis.legend()
    axes[1].set_xlabel("Coordinate x (m)")
    fig.suptitle("Spatial mesh before and after ADAS dispatch correction")
    _save_figure(fig, output_dir, "mesh_spacing_before_after")

    stats = {
        "nH": _scaled_difference(atomic["baseline"]["nH"], atomic["corrected"]["nH"]),
        "Sion": _scaled_difference(atomic["baseline"]["Sion"], atomic["corrected"]["Sion"]),
        "GammaxH": _scaled_difference(
            atomic["baseline"]["GammaxH"], atomic["corrected"]["GammaxH"]
        ),
        "nH2": _scaled_difference(
            molecular["baseline"]["nH2"], molecular["corrected"]["nH2"]
        ),
        "GammaxH2": _scaled_difference(
            molecular["baseline"]["GammaxH2"], molecular["corrected"]["GammaxH2"]
        ),
    }
    lines = [
        "# NUM-017 ADAS mesh-consistency comparison",
        "",
        f"- Input: `{input_path}`; {profiles['x'].size} MAST-U profile points.",
        f"- Electron density: {profiles['n'].min():.6g}–{profiles['n'].max():.6g} m^-3.",
        f"- Electron temperature: {profiles['Te'].min():.6g}–{profiles['Te'].max():.6g} eV.",
        "- Both runs use `ion_rate=adas`, the same input profiles and MAST-U collision configuration. "
        "The kinetic solver uses ADAS SCD in both runs.",
        "- Baseline mesh path uses Janev for both atomic mesh ionization estimates; corrected path "
        "uses ADAS SCD in both estimates.",
        "",
        "## Convergence",
        "",
    ]
    for stage in ("baseline", "corrected"):
        item = metadata[stage]
        lines.append(
            f"- {stage}: {item['outer_iterations']} coupled iterations; final normalized "
            f"H2-density change {item['last_normalized_nH2_change']:.6g}; "
            f"converged={item['converged']}."
        )
        if item["warnings"]:
            lines.append(f"  - Existing interpolation-bound warnings: {'; '.join(item['warnings'])}")
    lines.extend(["", "## Impact", ""])
    for field, label in (
        ("nH", "Atomic neutral density"),
        ("Sion", "Atomic ionization source"),
        ("GammaxH", "Atomic neutral flux"),
        ("nH2", "Molecular neutral density"),
        ("GammaxH2", "Molecular neutral flux"),
    ):
        lines.append(
            f"- {label}: peak-scaled maximum difference on the common spatial domain "
            f"{stats[field]:.5g}%."
        )
    for stage in ("baseline", "corrected"):
        for species, key in (("atomic H", "xH"), ("molecular H2", "xH2")):
            coordinates = runs[stage][key]
            lines.append(
                f"- {stage} {species} mesh: {coordinates.size} nodes over "
                f"[{coordinates[0]:.6g}, {coordinates[-1]:.6g}] m."
            )
    lines.extend(
        [
            "",
            "The ADAS SCD coefficient in the kinetic operator is unchanged. Therefore the output "
            "differences measure the effect of using a consistent coefficient in spatial mesh "
            "generation and the resulting discretization/coupling response; they are not a change "
            "to the kinetic ionization model or an independent accuracy estimate.",
            "",
            "## Files",
            "",
            "This directory contains four PNG/PDF figure pairs, CSV data, stage logs, metadata, "
            "and raw KN1DPy archives.",
            "",
        ]
    )
    (output_dir / "scientific_summary.md").write_text("\n".join(lines), encoding="utf-8")
    (output_dir / "comparison_metadata.json").write_text(
        json.dumps({"stages": metadata, "peak_scaled_differences_percent": stats}, indent=2),
        encoding="utf-8",
    )
    return output_dir


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("baseline", "corrected", "report"), required=True)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    input_path = _resolve_path(args.input)
    config_path = _resolve_path(args.config)
    output_dir = _resolve_path(args.output_dir)
    if args.stage == "report":
        report_path = generate_report(input_path, output_dir)
        print(f"NUM-017 comparison outputs: {report_path.resolve()}")
        return

    profiles = _load_profiles(input_path)
    with config_path.open("rb") as config_file:
        config = tomllib.load(config_file)
    config["kinetic_h"]["ion_rate"] = "adas"
    metadata = _run_stage(args.stage, profiles, config, output_dir)
    print(
        f"{args.stage} ADAS run: converged={metadata['converged']}, "
        f"iterations={metadata['outer_iterations']}; results={output_dir.resolve()}"
    )


if __name__ == "__main__":
    main()
