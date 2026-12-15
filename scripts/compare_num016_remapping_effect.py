"""Compare existing MAST-U and C-Mod outputs before and after the remap fix."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT_DIR = Path(__file__).resolve().parents[1]
DEFAULT_BASE = ROOT_DIR / "Results" / "num016_remapping_correction"
DEFAULT_OUTPUT = DEFAULT_BASE / "comparison"
CASES = ("MAST-U", "C-Mod")
MODELS = (("Janev", "janev"), ("AMJUEL H.4 2.1.8", "amjuel"))
SPECIES = (
    {
        "name": "atomic_H",
        "file": "KN1D_H.npz",
        "coordinate": "xH",
        "fields": {
            "nH": ("Atomic H density", "m^-3"),
            "GammaxH": ("Atomic H flux", "m^-2 s^-1"),
            "Sion": ("Atomic ionization source", "m^-3 s^-1"),
            "SRecomb": ("Atomic recombination source", "m^-3 s^-1"),
            "NetHSource": ("Net atomic H source", "m^-3 s^-1"),
        },
    },
    {
        "name": "molecular_H2",
        "file": "KN1D_H2.npz",
        "coordinate": "xH2",
        "fields": {
            "nH2": ("Molecular H2 density", "m^-3"),
            "GammaxH2": ("Molecular H2 flux", "m^-2 s^-1"),
        },
    },
)
MODEL_COLORS = {"janev": "tab:blue", "amjuel": "tab:orange"}
STAGE_STYLES = {"before": "-", "after": "--"}


def _read_metadata(root: Path) -> dict:
    path = root / "run_metadata.json"
    if not path.is_file():
        raise FileNotFoundError(f"Missing comparison metadata: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def _read_input_profiles(root: Path, case_name: str) -> list[list[str]]:
    path = root / case_name.replace("-", "").lower() / "input_profiles.csv"
    with path.open(newline="", encoding="utf-8") as csv_file:
        return list(csv.reader(csv_file))


def _read_solver_inputs(root: Path, case_name: str, model: str) -> np.ndarray:
    path = root / case_name.replace("-", "").lower() / "recombination_coefficients.csv"
    with path.open(newline="", encoding="utf-8") as csv_file:
        rows = [row for row in csv.DictReader(csv_file) if row["model"] == model]
    return np.asarray(
        [
            [
                float(row["x_m"]),
                float(row["electron_density_m3"]),
                float(row["electron_temperature_eV"]),
            ]
            for row in rows
        ],
        dtype=float,
    )


def _read_raw(root: Path, case_name: str, option: str, filename: str) -> dict:
    path = (
        root
        / case_name.replace("-", "").lower()
        / "raw"
        / option
        / filename
    )
    if not path.is_file():
        raise FileNotFoundError(f"Missing solver output: {path}")
    with np.load(path, allow_pickle=False) as archive:
        return {name: np.asarray(archive[name], dtype=float) for name in archive.files}


def _common_grid(before_x: np.ndarray, after_x: np.ndarray) -> np.ndarray:
    lower = max(float(before_x[0]), float(after_x[0]))
    upper = min(float(before_x[-1]), float(after_x[-1]))
    if not lower < upper:
        raise ValueError("Before/after meshes have no common spatial domain")
    return np.linspace(lower, upper, 500)


def _peak_scaled_change(before: np.ndarray, after: np.ndarray) -> float:
    scale = max(float(np.max(np.abs(before))), float(np.max(np.abs(after))))
    if scale == 0.0:
        return 0.0
    return float(np.max(np.abs(after - before)) / scale * 100.0)


def _compare_case(
    before_root: Path,
    after_root: Path,
    case_name: str,
    before_metadata: dict,
    after_metadata: dict,
) -> tuple[dict, list[dict], list[dict], list[str]]:
    if _read_input_profiles(before_root, case_name) != _read_input_profiles(
        after_root, case_name
    ):
        raise ValueError(f"{case_name} input profiles changed between runs")
    before_case = before_metadata["cases"][case_name]
    after_case = after_metadata["cases"][case_name]
    if (
        before_case["input"] != after_case["input"]
        or before_case["base_config"] != after_case["base_config"]
    ):
        raise ValueError(f"{case_name} simulation input files changed between runs")

    case_data = {}
    profile_rows = []
    metric_rows = []
    summary_lines = [f"## {case_name}", ""]
    for label, option in MODELS:
        before_solver_inputs = _read_solver_inputs(before_root, case_name, label)
        after_solver_inputs = _read_solver_inputs(after_root, case_name, label)
        if not np.array_equal(before_solver_inputs, after_solver_inputs):
            raise ValueError(f"{case_name} {label} solver ne/Te inputs changed")
        before_diagnostics = before_metadata["cases"][case_name]["diagnostics"][
            label
        ]
        after_diagnostics = after_metadata["cases"][case_name]["diagnostics"][
            label
        ]
        if (
            before_diagnostics["ion_rate"] != after_diagnostics["ion_rate"]
            or before_diagnostics["recomb_rate"]
            != after_diagnostics["recomb_rate"]
        ):
            raise ValueError(f"{case_name} {label} reaction model changed")
        if (
            before_diagnostics["ion_rate"] != "amjuel"
            or before_diagnostics["recomb_rate"] != option
        ):
            raise ValueError(
                f"{case_name} {label} did not retain the expected reaction models"
            )
        if not (
            before_diagnostics["converged"]
            and after_diagnostics["converged"]
            and before_diagnostics["finite_outputs"]
            and after_diagnostics["finite_outputs"]
        ):
            raise ValueError(f"{case_name} {label} has an invalid comparison run")

        model_data = {}
        for species in SPECIES:
            before_raw = _read_raw(
                before_root, case_name, option, species["file"]
            )
            after_raw = _read_raw(after_root, case_name, option, species["file"])
            before_x = before_raw[species["coordinate"]]
            after_x = after_raw[species["coordinate"]]
            grid = _common_grid(before_x, after_x)
            species_data = {"x": grid, "before_x": before_x, "after_x": after_x}
            for field, (description, units) in species["fields"].items():
                before_values = before_raw[field]
                after_values = after_raw[field]
                if not (
                    np.all(np.isfinite(before_values))
                    and np.all(np.isfinite(after_values))
                ):
                    raise ValueError(
                        f"{case_name} {label} has nonfinite {field} values"
                    )
                before_interp = np.interp(grid, before_x, before_values)
                after_interp = np.interp(grid, after_x, after_values)
                species_data[field] = {
                    "description": description,
                    "units": units,
                    "before": before_interp,
                    "after": after_interp,
                    "change_percent": (
                        (after_interp - before_interp)
                        / max(
                            float(np.max(np.abs(before_interp))),
                            float(np.max(np.abs(after_interp))),
                            np.finfo(float).tiny,
                        )
                        * 100.0
                    ),
                }
                metric = _peak_scaled_change(before_interp, after_interp)
                metric_rows.append(
                    {
                        "case": case_name,
                        "model": label,
                        "species": species["name"],
                        "field": field,
                        "max_abs_change": float(
                            np.max(np.abs(after_interp - before_interp))
                        ),
                        "peak_scaled_change_percent": metric,
                    }
                )
                profile_rows.extend(
                    {
                        "case": case_name,
                        "model": label,
                        "species": species["name"],
                        "field": field,
                        "units": units,
                        "x_m": float(x),
                        "before": float(before_interp[index]),
                        "after": float(after_interp[index]),
                        "change": float(after_interp[index] - before_interp[index]),
                        "peak_scaled_change_percent": float(
                            species_data[field]["change_percent"][index]
                        ),
                    }
                    for index, x in enumerate(grid)
                )
            model_data[species["name"]] = species_data
            summary_lines.append(
                f"- {label} {species['name']} mesh: {before_x.size} nodes before, "
                f"{after_x.size} after; extent "
                f"{before_x[0]:.7g}–{before_x[-1]:.7g} m before and "
                f"{after_x[0]:.7g}–{after_x[-1]:.7g} m after."
            )
            for field in species["fields"]:
                metric = next(
                    row["peak_scaled_change_percent"]
                    for row in reversed(metric_rows)
                    if row["field"] == field
                    and row["model"] == label
                    and row["species"] == species["name"]
                )
                summary_lines.append(
                    f"  - {field}: peak-scaled maximum change {metric:.6g}%."
                )

        summary_lines.append(
            f"- {label} convergence: {before_diagnostics['outer_iterations']} "
            f"iterations before ({before_diagnostics['last_normalized_nH2_change']:.6g}) "
            f"and {after_diagnostics['outer_iterations']} after "
            f"({after_diagnostics['last_normalized_nH2_change']:.6g}); both converged."
        )
        shared_warnings = sorted(
            set(before_diagnostics["warnings"]) | set(after_diagnostics["warnings"])
        )
        summary_lines.append(
            f"- Warnings recorded: {'; '.join(shared_warnings) if shared_warnings else 'none'}."
        )
        case_data[label] = model_data
    summary_lines.append("")
    return case_data, profile_rows, metric_rows, summary_lines


def _write_csv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _save_figure(figure, output_root: Path, stem: str) -> None:
    figure.tight_layout()
    figure.savefig(output_root / f"{stem}.png", dpi=180, bbox_inches="tight")
    figure.savefig(output_root / f"{stem}.pdf", bbox_inches="tight")
    plt.close(figure)


def _plot_profiles(output_root: Path, case_name: str, case_data: dict) -> None:
    panels = (
        ("atomic_H", "nH", "Atomic H density", "log"),
        ("molecular_H2", "nH2", "Molecular H2 density", "log"),
        ("atomic_H", "Sion", "Ionization / recombination / net source", "symlog"),
        ("atomic_H", "GammaxH", "Atomic H flux", "linear"),
        ("molecular_H2", "GammaxH2", "Molecular H2 flux", "linear"),
    )
    figure, axes = plt.subplots(3, 2, figsize=(12.0, 12.0), sharex=False)
    for axis, (species_name, field, title, scale) in zip(axes.flat, panels):
        for label, option in MODELS:
            values = case_data[label][species_name]
            fields = (
                ("Sion", "SRecomb", "NetHSource")
                if field == "Sion"
                else (field,)
            )
            for plotted_field in fields:
                data = values[plotted_field]
                suffix = f" ({plotted_field})" if len(fields) > 1 else ""
                axis.set_ylabel(data["units"])
                for stage in ("before", "after"):
                    axis.plot(
                        values["x"],
                        data[stage],
                        color=MODEL_COLORS[option],
                        linestyle=STAGE_STYLES[stage],
                        label=f"{label}, {stage}{suffix}",
                    )
        if scale == "log":
            axis.set_yscale("log")
        elif scale == "symlog":
            source_scale = max(
                float(np.max(np.abs(case_data[label][species_name][field][stage])))
                for label, _ in MODELS
                for stage in ("before", "after")
            )
            axis.set_yscale(
                "symlog", linthresh=max(source_scale * 1.0e-4, np.finfo(float).tiny)
            )
        axis.set_title(title)
        axis.set_xlabel("Coordinate x (m)")
        axis.grid(True, which="both", alpha=0.25)
        axis.legend(fontsize=7)
    axes.flat[-1].axis("off")
    figure.suptitle(f"{case_name}: physical profiles before/after remapping correction")
    _save_figure(figure, output_root, f"{case_name.replace('-', '').lower()}_profiles")


def _plot_relative_changes(
    output_root: Path, case_name: str, case_data: dict
) -> None:
    panels = (
        ("atomic_H", "nH", "Atomic H density"),
        ("molecular_H2", "nH2", "Molecular H2 density"),
        ("atomic_H", "Sion", "Atomic ionization source"),
        ("atomic_H", "SRecomb", "Atomic recombination source"),
        ("atomic_H", "NetHSource", "Net atomic H source"),
        ("atomic_H", "GammaxH", "Atomic H flux"),
        ("molecular_H2", "GammaxH2", "Molecular H2 flux"),
    )
    figure, axes = plt.subplots(4, 2, figsize=(12.0, 14.0), sharex=False)
    for axis, (species_name, field, title) in zip(axes.flat, panels):
        for label, option in MODELS:
            data = case_data[label][species_name]
            axis.plot(
                data["x"],
                data[field]["change_percent"],
                color=MODEL_COLORS[option],
                label=label,
            )
        axis.axhline(0.0, color="black", linewidth=0.8)
        axis.set_title(title)
        axis.set_xlabel("Coordinate x (m)")
        axis.set_ylabel("Change (% of peak scale)")
        axis.grid(True, alpha=0.25)
        axis.legend(fontsize=8)
    axes.flat[-1].axis("off")
    figure.suptitle(f"{case_name}: relative physical-output changes")
    _save_figure(
        figure, output_root, f"{case_name.replace('-', '').lower()}_relative_changes"
    )


def _plot_meshes(output_root: Path, case_name: str, case_data: dict) -> None:
    figure, axes = plt.subplots(2, 1, figsize=(9.0, 8.0), sharex=True)
    for axis, (species_name, title) in zip(
        axes, (("atomic_H", "Atomic H"), ("molecular_H2", "Molecular H2"))
    ):
        for label, option in MODELS:
            values = case_data[label][species_name]
            for stage in ("before", "after"):
                coordinates = values[f"{stage}_x"]
                centers = 0.5 * (coordinates[:-1] + coordinates[1:])
                axis.semilogy(
                    centers,
                    np.diff(coordinates),
                    color=MODEL_COLORS[option],
                    linestyle=STAGE_STYLES[stage],
                    label=f"{label}, {stage}",
                )
        axis.set_ylabel(f"{title} cell width (m)")
        axis.grid(True, which="both", alpha=0.25)
        axis.legend(fontsize=8)
    axes[-1].set_xlabel("Coordinate x (m)")
    figure.suptitle(f"{case_name}: spatial mesh before/after remapping correction")
    _save_figure(figure, output_root, f"{case_name.replace('-', '').lower()}_meshes")


def generate_comparison(
    before_root: Path, after_root: Path, output_root: Path
) -> Path:
    before_root = before_root.resolve()
    after_root = after_root.resolve()
    output_root = output_root.resolve()
    before_metadata = _read_metadata(before_root)
    after_metadata = _read_metadata(after_root)
    output_root.mkdir(parents=True, exist_ok=True)

    all_profile_rows = []
    all_metric_rows = []
    mesh_rows = []
    summary = [
        "# NUM-016 MAST-U/C-Mod remapping correction comparison",
        "",
        f"- Before-run data: `{before_root}`.",
        f"- After-run data: `{after_root}`.",
        "- Input profiles and reaction-model selections were verified identical. "
        "Only the shared distribution-compensation implementation differs.",
        "- Profiles are compared by linear interpolation on each model/species' "
        "overlapping spatial domain. Percent changes are scaled by the largest "
        "absolute before/after value for that field.",
        "- Interpolation-support warnings are recorded as produced by KN1DPy; "
        "this comparison does not suppress or correct them.",
        "",
    ]
    for case_name in CASES:
        case_data, profile_rows, metric_rows, case_summary = _compare_case(
            before_root,
            after_root,
            case_name,
            before_metadata,
            after_metadata,
        )
        _plot_profiles(output_root, case_name, case_data)
        _plot_relative_changes(output_root, case_name, case_data)
        _plot_meshes(output_root, case_name, case_data)
        all_profile_rows.extend(profile_rows)
        all_metric_rows.extend(metric_rows)
        summary.extend(case_summary)
        for label, option in MODELS:
            for species in SPECIES:
                coordinates_by_stage = {
                    "before": case_data[label][species["name"]]["before_x"],
                    "after": case_data[label][species["name"]]["after_x"],
                }
                for stage, coordinates in coordinates_by_stage.items():
                    mesh_rows.extend(
                        {
                            "case": case_name,
                            "model": label,
                            "species": species["name"],
                            "stage": stage,
                            "cell_index": index,
                            "left_m": float(coordinates[index]),
                            "right_m": float(coordinates[index + 1]),
                            "center_m": float(
                                0.5 * (coordinates[index] + coordinates[index + 1])
                            ),
                            "width_m": float(
                                coordinates[index + 1] - coordinates[index]
                            ),
                        }
                        for index in range(coordinates.size - 1)
                    )

    _write_csv(
        output_root / "profile_changes.csv",
        [
            "case",
            "model",
            "species",
            "field",
            "units",
            "x_m",
            "before",
            "after",
            "change",
            "peak_scaled_change_percent",
        ],
        all_profile_rows,
    )
    _write_csv(
        output_root / "change_metrics.csv",
        [
            "case",
            "model",
            "species",
            "field",
            "max_abs_change",
            "peak_scaled_change_percent",
        ],
        all_metric_rows,
    )
    _write_csv(
        output_root / "mesh_comparison.csv",
        [
            "case",
            "model",
            "species",
            "stage",
            "cell_index",
            "left_m",
            "right_m",
            "center_m",
            "width_m",
        ],
        mesh_rows,
    )
    (output_root / "scientific_summary.md").write_text(
        "\n".join(summary), encoding="utf-8"
    )
    return output_root


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before-root", type=Path, default=DEFAULT_BASE / "before")
    parser.add_argument("--after-root", type=Path, default=DEFAULT_BASE / "after")
    parser.add_argument("--output-root", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    output_root = generate_comparison(
        args.before_root, args.after_root, args.output_root
    )
    print(f"NUM-016 comparison outputs written to {output_root}")


if __name__ == "__main__":
    main()
