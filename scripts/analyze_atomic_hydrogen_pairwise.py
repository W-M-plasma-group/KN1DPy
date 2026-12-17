"""Compare saved atomic-physics runs without launching KN1DPy simulations."""

import csv
import json
from pathlib import Path
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from compare_atomic_hydrogen_physics import DEFAULT_OUTPUT, _write_csv  # noqa: E402

DEFAULT_DESTINATION = ROOT / "Results" / "atomic_hydrogen_pairwise_comparisons"
PROFILE_FIELDS = {
    "atomic_neutral_density_m3": ("nH", "xH", "m^-3"),
    "molecular_neutral_density_m3": ("nH2", "xH2", "m^-3"),
    "atomic_neutral_flux_m2_s": ("GammaxH", "xH", "m^-2 s^-1"),
    "ionization_source_m3_s": ("Sion", "xH", "m^-3 s^-1"),
    "recombination_source_m3_s": ("SRecomb", "xH", "m^-3 s^-1"),
    "cx_momentum_transfer_N_m2": ("RxHCX", "xH", "N m^-2"),
    "cx_energy_transfer_W_m3": ("EHCX", "xH", "W m^-3"),
}
SIGNED_FIELDS = {
    "atomic_neutral_flux_m2_s",
    "cx_momentum_transfer_N_m2",
    "cx_energy_transfer_W_m3",
}


def _read_saved_run(run: dict) -> dict:
    raw_path = Path(run["raw_path"])
    h2_path = raw_path.with_name("KN1D_H2.npz")
    if not raw_path.is_file() or not h2_path.is_file():
        raise FileNotFoundError(f"Missing completed run archive: {raw_path}")
    arrays = {}
    for path in (raw_path, h2_path):
        with np.load(path, allow_pickle=False) as archive:
            arrays.update({key: np.asarray(archive[key]) for key in archive.files})
    input_path = raw_path.with_name("KN1D_input.npz")
    with np.load(input_path, allow_pickle=False) as saved:
        arrays["_grid"] = {
            "atomic_x_nodes": int(saved["xH"].size),
            "atomic_vr_nodes": int(saved["vrA"].size),
            "atomic_vx_nodes": int(saved["vxA"].size),
            "atomic_Tnorm_eV": float(saved["TnormA"]),
            "molecular_x_nodes": int(saved["xH2"].size),
            "molecular_vr_nodes": int(saved["vrM"].size),
            "molecular_vx_nodes": int(saved["vxM"].size),
            "atomic_x_min_m": float(np.min(saved["xH"])),
            "atomic_x_max_m": float(np.max(saved["xH"])),
            "molecular_x_min_m": float(np.min(saved["xH2"])),
            "molecular_x_max_m": float(np.max(saved["xH2"])),
        }
    return arrays


def _pairs(source_dir: Path) -> tuple[list[dict], list[tuple]]:
    metadata = json.loads(
        (source_dir / "run_metadata.json").read_text(encoding="utf-8")
    )
    records = metadata["runs"]
    completed = {}
    for record in records:
        if record.get("status") != "complete" or not record.get("converged"):
            continue
        key = (record["case"], record["cx_mode"], record["model"])
        completed[key] = (record, _read_saved_run(record))

    pairs = []
    for case in ("C-Mod", "MAST-U"):
        for mode in ("simple", "full"):
            reference = completed.get((case, mode, "B_adas"))
            candidate = completed.get((case, mode, "C_amjuel"))
            if reference and candidate:
                pairs.append(
                    (
                        f"B_to_C_{mode}",
                        case,
                        mode,
                        "B_adas",
                        mode,
                        "C_amjuel",
                        reference,
                        candidate,
                    )
                )
        common_models = sorted(
            model
            for model in {key[2] for key in completed if key[0] == case}
            if (case, "simple", model) in completed
            and (case, "full", model) in completed
        )
        for model in common_models:
            pairs.append(
                (
                    f"simple_to_full_{model}",
                    case,
                    "simple",
                    model,
                    "full",
                    model,
                    completed[(case, "simple", model)],
                    completed[(case, "full", model)],
                )
            )
    return records, pairs


def _slug(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", value.lower()).strip("_")


def _analyze_pair(
    pair: tuple, output_dir: Path
) -> tuple[list[dict], list[dict], dict]:
    (
        contrast,
        case,
        reference_mode,
        reference_model,
        candidate_mode,
        candidate_model,
        reference_pair,
        candidate_pair,
    ) = pair
    reference_run, reference = reference_pair
    candidate_run, candidate = candidate_pair
    profile_rows = []
    summary_rows = []
    plot_data = {}

    for field, (array_key, mesh_key, units) in PROFILE_FIELDS.items():
        ref_x = reference[mesh_key]
        candidate_x = candidate[mesh_key]
        lower = max(float(ref_x[0]), float(candidate_x[0]))
        upper = min(float(ref_x[-1]), float(candidate_x[-1]))
        if lower >= upper:
            raise ValueError(f"{case} {contrast} has no common {mesh_key} domain")
        x = np.linspace(lower, upper, 500)
        ref_values = np.interp(x, ref_x, reference[array_key])
        candidate_values = np.interp(x, candidate_x, candidate[array_key])
        scale = max(
            float(np.max(np.abs(ref_values))),
            float(np.max(np.abs(candidate_values))),
            np.finfo(float).tiny,
        )
        delta_pct = (candidate_values - ref_values) / scale * 100.0
        plot_data[field] = (x, ref_values, candidate_values, delta_pct, scale)
        profile_rows.extend(
            {
                "case": case,
                "contrast": contrast,
                "reference_mode": reference_mode,
                "reference_model": reference_model,
                "candidate_mode": candidate_mode,
                "candidate_model": candidate_model,
                "field": field,
                "units": units,
                "x_m": float(x[index]),
                "reference_value": float(ref_values[index]),
                "candidate_value": float(candidate_values[index]),
                "candidate_minus_reference": float(
                    candidate_values[index] - ref_values[index]
                ),
                "peak_scaled_difference_percent": float(delta_pct[index]),
                "common_domain_min_m": lower,
                "common_domain_max_m": upper,
                "common_grid_points": int(x.size),
            }
            for index in range(x.size)
        )
        summary_rows.append(
            {
                "case": case,
                "contrast": contrast,
                "reference_mode": reference_mode,
                "reference_model": reference_model,
                "candidate_mode": candidate_mode,
                "candidate_model": candidate_model,
                "field": field,
                "units": units,
                "common_domain_min_m": lower,
                "common_domain_max_m": upper,
                "reference_nodes": int(ref_x.size),
                "candidate_nodes": int(candidate_x.size),
                "reference_atomic_vr_nodes": int(reference["fH"].shape[0]),
                "reference_atomic_vx_nodes": int(reference["fH"].shape[1]),
                "candidate_atomic_vr_nodes": int(candidate["fH"].shape[0]),
                "candidate_atomic_vx_nodes": int(candidate["fH"].shape[1]),
                "reference_integral": float(np.trapezoid(ref_values, x)),
                "candidate_integral": float(np.trapezoid(candidate_values, x)),
                "integrated_candidate_minus_reference": float(
                    np.trapezoid(candidate_values - ref_values, x)
                ),
                "integral_peak_scaled_difference_percent": float(
                    np.trapezoid(candidate_values - ref_values, x)
                    / max(
                        abs(float(np.trapezoid(ref_values, x))),
                        abs(float(np.trapezoid(candidate_values, x))),
                        np.finfo(float).tiny,
                    )
                    * 100.0
                ),
                "max_abs_peak_scaled_difference_percent": float(
                    np.max(np.abs(delta_pct))
                ),
                "min_signed_peak_scaled_difference_percent": float(
                    np.min(delta_pct)
                ),
                "max_signed_peak_scaled_difference_percent": float(
                    np.max(delta_pct)
                ),
            }
        )

    _plot_pair(output_dir, pair, plot_data)
    return profile_rows, summary_rows, {
        "case": case,
        "contrast": contrast,
        "reference_mode": reference_mode,
        "reference_model": reference_model,
        "candidate_mode": candidate_mode,
        "candidate_model": candidate_model,
        "reference_run_status": reference_run["status"],
        "candidate_run_status": candidate_run["status"],
        "reference_grid": reference["_grid"],
        "candidate_grid": candidate["_grid"],
    }


def _plot_pair(output_dir: Path, pair: tuple, plot_data: dict) -> None:
    contrast, case, ref_mode, ref_model, candidate_mode, candidate_model = pair[:6]
    fig, axes = plt.subplots(4, 2, figsize=(14, 15), constrained_layout=True)
    axes = axes.ravel()
    fields = list(PROFILE_FIELDS)
    for axis, field in zip(axes, fields):
        x, ref_values, candidate_values, delta_pct, scale = plot_data[field]
        label_ref = f"{ref_mode}/{ref_model}"
        label_candidate = f"{candidate_mode}/{candidate_model}"
        axis.plot(x, ref_values, label=label_ref)
        axis.plot(x, candidate_values, label=label_candidate)
        if field not in SIGNED_FIELDS and scale > 0.0:
            axis.set_yscale("symlog", linthresh=scale * 1.0e-6)
        axis.set_title(field.replace("_", " "))
        axis.set_ylabel(PROFILE_FIELDS[field][2])
        axis.set_xlabel("x (m)")
        axis.grid(True, which="both", alpha=0.25)
        axis.legend(fontsize="small")
    axes[-1].set_visible(False)
    fig.suptitle(f"{case}: {contrast} profiles; signed transfers on linear axes")
    stem = f"{_slug(case)}_{_slug(contrast)}"
    fig.savefig(output_dir / f"{stem}_profiles.png", dpi=180, bbox_inches="tight")
    fig.savefig(output_dir / f"{stem}_profiles.pdf", bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(4, 2, figsize=(14, 15), constrained_layout=True)
    axes = axes.ravel()
    for axis, field in zip(axes, fields):
        x, _, _, delta_pct, _ = plot_data[field]
        axis.plot(x, delta_pct)
        axis.axhline(0.0, color="black", linewidth=0.8)
        axis.set_title(field.replace("_", " "))
        axis.set_ylabel("Peak-scaled difference (%)")
        axis.set_xlabel("x (m)")
        axis.grid(True, alpha=0.25)
    axes[-1].set_visible(False)
    fig.suptitle(f"{case}: {contrast}; candidate minus reference")
    fig.savefig(output_dir / f"{stem}_differences.png", dpi=180, bbox_inches="tight")
    fig.savefig(output_dir / f"{stem}_differences.pdf", bbox_inches="tight")
    plt.close(fig)


def analyze(source_dir: Path, output_dir: Path) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    run_records, pairs = _pairs(source_dir)
    profile_rows = []
    summary_rows = []
    pair_records = []
    for pair in pairs:
        profiles, summaries, metadata = _analyze_pair(pair, output_dir)
        profile_rows.extend(profiles)
        summary_rows.extend(summaries)
        pair_records.append(metadata)
    _write_csv(output_dir / "direct_pairwise_profiles.csv", profile_rows)
    _write_csv(output_dir / "direct_pairwise_summary.csv", summary_rows)
    (output_dir / "pair_grid_metadata.json").write_text(
        json.dumps(pair_records, indent=2), encoding="utf-8"
    )

    lines = [
        "# Direct atomic hydrogen comparisons from saved runs",
        "",
        "This analysis reads the completed raw archives from the combined atomic verification. "
        "It launches no solver runs and does not change inputs, grids, or collision settings. "
        "Profiles are linearly interpolated to 500 points on each pair's common physical domain. "
        "The signed profile difference is `(candidate-reference) / max(pair peak magnitudes) * 100`; "
        "it is peak-scaled, not a local relative error. Pair-specific spatial and velocity grid sizes "
        "and domains are recorded in `pair_grid_metadata.json` and the summary CSV.",
        "",
        "Linear axes are retained for signed atomic flux and CX momentum/energy transfer in the profile "
        "figures; other fields use symlog axes where useful. Difference figures use a linear signed scale.",
        "",
        "## Completed direct comparisons",
        "",
        "| Case | Contrast | Reference mode/model | Candidate mode/model | Profile | Max absolute peak-scaled difference (%) | Integrated difference (%) |",
        "|---|---|---|---|---|---|---:|---:|",
    ]
    for row in summary_rows:
        lines.append(
            f"| {row['case']} | {row['contrast']} | "
            f"{row['reference_mode']}/{row['reference_model']} | "
            f"{row['candidate_mode']}/{row['candidate_model']} | {row['field']} | "
            f"{row['max_abs_peak_scaled_difference_percent']:.6g} | "
            f"{row['integral_peak_scaled_difference_percent']:.6g} |"
        )
    missing = []
    for case in ("C-Mod", "MAST-U"):
        present = {
            (record["cx_mode"], record["model"])
            for record in run_records
            if record["case"] == case and record.get("status") == "complete"
            and record.get("converged")
        }
        for mode in ("simple", "full"):
            if ("B_adas" not in {model for candidate_mode, model in present if candidate_mode == mode}
                    or "C_amjuel" not in {model for candidate_mode, model in present if candidate_mode == mode}):
                missing.append(f"{case} {mode} B-to-C")
        for model in ("A_janev", "B_adas", "C_amjuel", "D_amjuel_hydhel"):
            simple_present = ("simple", model) in present
            full_present = ("full", model) in present
            if simple_present != full_present:
                absent_mode = "full" if simple_present else "simple"
                missing.append(f"{case} {model} {absent_mode} run")
            elif not simple_present:
                missing.append(f"{case} {model} simple and full runs")
    lines.extend(["", "## Missing direct pairs", ""])
    lines.extend(f"- {item}: at least one solver run did not complete and converge; no extrapolation." for item in missing)
    if not missing:
        lines.append("- None of the requested direct pairs.")
    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "B-to-C is the ADAS-versus-AMJUEL ionization/recombination comparison; both retain Janev CX. "
            "Simple-to-full pairs compare two distinct CX operators and are not expected to agree. "
            "No ADAS CX benchmark is implied. These coupled profiles also reflect their actual "
            "model-dependent meshes; do not ascribe all differences solely to the reaction data.",
            "",
            "All source archives, original model configurations, solver logs and grid coordinate arrays "
            "remain in the original ignored verification Results directory. This script stores only "
            "derived CSVs, figures and pair-grid metadata in its destination.",
            "",
        ]
    )
    (output_dir / "scientific_summary.md").write_text("\n".join(lines), encoding="utf-8")
    return output_dir


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_DESTINATION)
    args = parser.parse_args()
    print(analyze(args.source_dir, args.output_dir).resolve())


if __name__ == "__main__":
    main()
