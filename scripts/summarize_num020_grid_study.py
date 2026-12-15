"""Compare saved NUM-020 grid experiments without extrapolating profiles."""

import argparse
import csv
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from scripts.summarize_num020_positivity import measure


FIELDS = {
    "H": ("nH", "TH", "GammaxH", "Sion", "SRecomb", "NetHSource", "RxHCX", "EHCX"),
    "H2": ("nH2", "TH2", "GammaxH2", "SH", "SP", "RxH2CX", "EH2CX"),
}
LABELS = {
    "nH": "H density (m$^{-3}$)", "TH": "H temperature (eV)",
    "GammaxH": "H flux (m$^{-2}$ s$^{-1}$)", "Sion": "H ionization (m$^{-3}$ s$^{-1}$)",
    "SRecomb": "H recombination (m$^{-3}$ s$^{-1}$)", "NetHSource": "H net source (m$^{-3}$ s$^{-1}$)",
    "RxHCX": "H CX momentum transfer", "EHCX": "H CX energy transfer (W m$^{-3}$)",
    "nH2": "H$_2$ density (m$^{-3}$)", "TH2": "H$_2$ temperature (eV)",
    "GammaxH2": "H$_2$ flux (m$^{-2}$ s$^{-1}$)", "SH": "H source (m$^{-3}$ s$^{-1}$)",
    "SP": "H$^+$ source (m$^{-3}$ s$^{-1}$)", "RxH2CX": "H$_2$ CX momentum transfer",
    "EH2CX": "H$_2$ CX energy transfer (W m$^{-3}$)",
}


def write_rows(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def unique_remaps(path):
    first, last = {}, {}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            key = row["remap"], row["sequence"], row["k"]
            first.setdefault(key, row)
            last[key] = row
    return [(first[key], last[key]) for key in first]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--variants", nargs="+", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--without-feasibility", action="store_true",
                        help="Compare completed runs without remap-audit files")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    runs = [args.baseline, *args.variants]
    metrics, grids, feasibility, differences, profile_rows = [], [], [], [], []
    data = {}
    for run in runs:
        metadata = json.loads((run / "metadata.json").read_text(encoding="utf-8"))
        if metadata["status"] != "complete":
            raise ValueError(f"{run}: simulation did not complete")
        for species in ("H", "H2"):
            m, _, _ = measure(run, species)
            metrics.append(m)
            with np.load(run / f"{species}_grid.npz") as grid:
                x, vr, vx, vth, tnorm = (
                    grid["x"].copy(), grid["vr"].copy(), grid["vx"].copy(),
                    float(grid["vth"]), float(grid["Tnorm"]),
                )
            diff = VSpace_Differentials(vr, vx)
            grids.append({
                "run": run.name, "species": species, "nx": len(x), "nvr": len(vr),
                "nvx": len(vx), "tnorm_eV": tnorm, "vth_m_s": vth,
                "x_min_m": x[0], "x_max_m": x[-1], "dx_min_m": np.min(np.diff(x)),
                "dx_max_m": np.max(np.diff(x)), "vr_min_m_s": vr[0] * vth,
                "vr_max_m_s": vr[-1] * vth, "vr_outer_boundary_m_s": diff.vr_right_bound[-1] * vth,
                "vx_min_m_s": vx[0] * vth, "vx_max_m_s": vx[-1] * vth,
                "vx_spacing_min_m_s": np.min(np.diff(vx)) * vth,
                "vx_spacing_max_m_s": np.max(np.diff(vx)) * vth,
                "elapsed_seconds": metadata["elapsed_seconds"], "iterations": metadata["iterations"],
                "final_delta": metadata["final_delta"],
            })
            with np.load(run / "raw" / f"KN1D_{species}.npz") as raw:
                data[(run.name, species)] = {key: raw[key].copy() for key in (f"x{species}", *FIELDS[species])}
        if args.without_feasibility:
            continue
        remaps = unique_remaps(run / "remap_feasibility.csv")
        for stage in ("fH2A", "fSHA", "fHM"):
            subset = [(first, last) for first, last in remaps if first["remap"] == stage]
            species = "H2" if stage == "fHM" else "H"
            with np.load(run / f"{species}_grid.npz") as grid:
                dest_tnorm, dest_vth = float(grid["Tnorm"]), float(grid["vth"])
            def residual(row, name):
                density = float(row["density_ratio_after"])
                target_key = "vx" if name == "velocity" else name
                target = float(row[f"normalized_target_{target_key}"])
                correction = float(row[f"{name}_residual_after"])
                if density == 0:
                    raise ValueError(f"{run}: zero density after compensation")
                return (target + correction) / density - target
            feasibility.append({
                "run": run.name, "stage": stage, "unique_targets": len(subset),
                "infeasible": sum(first["feasible"] == "False" for first, _ in subset),
                "negative_first_correction": sum(int(first["negative_count_after"]) > 0 for first, _ in subset),
                "negative_last_correction": sum(int(last["negative_count_after"]) > 0 for _, last in subset),
                "max_pre_rescale_density_fraction_error": max(
                    (abs(float(last["density_ratio_after"]) - 1) for _, last in subset), default=0),
                "max_mean_velocity_residual_m_s": max(
                    (abs(residual(last, "velocity")) * dest_vth for _, last in subset), default=0),
                "max_mean_energy_residual_eV_reference_mass": max(
                    (abs(residual(last, "energy")) * dest_tnorm for _, last in subset), default=0),
                "max_independent_energy_difference": max(
                    (abs(float(first["target_energy_difference"])) for first, _ in subset), default=0),
                "max_independent_vx_difference": max(
                    (abs(float(first["target_vx_difference"])) for first, _ in subset), default=0),
            })

    for species in ("H", "H2"):
        base = data[(args.baseline.name, species)]
        for variant in args.variants:
            target = data[(variant.name, species)]
            xb, xv = base[f"x{species}"], target[f"x{species}"]
            common = xb[(xb >= xv[0]) & (xb <= xv[-1])]
            if common.size == 0:
                raise ValueError(f"No common spatial support for {species}: {variant}")
            for name in FIELDS[species]:
                b = np.interp(common, xb, base[name])
                v = np.interp(common, xv, target[name])
                d = np.abs(v - b)
                peak = float(np.max(np.abs(b)))
                worst = int(np.argmax(d))
                differences.append({
                    "run": variant.name, "species": species, "field": name,
                    "overlap_min_m": common[0], "overlap_max_m": common[-1],
                    "maximum_absolute_difference": d[worst],
                    "baseline_peak": peak,
                    "maximum_difference_over_baseline_peak": d[worst] / peak if peak else "",
                    "x_of_maximum_m": common[worst],
                })
                for x, before, after in zip(common, b, v):
                    profile_rows.append({
                        "run": variant.name, "species": species, "field": name,
                        "x_m": x, "baseline": before, "variant": after,
                    })
        fig, axes = plt.subplots(2, 4, figsize=(15, 7), constrained_layout=True)
        for ax, name in zip(axes.flat, FIELDS[species]):
            for run in runs:
                values = data[(run.name, species)]
                ax.plot(values[f"x{species}"], values[name], label=run.name)
            ax.set(xlabel="x (m)", ylabel=LABELS[name])
            ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 3))
        for ax in axes.flat[len(FIELDS[species]):]:
            ax.set_visible(False)
        axes.flat[0].legend(fontsize="x-small")
        for suffix in (".png", ".pdf"):
            fig.savefig((args.output / f"profiles_{species}").with_suffix(suffix), dpi=180)
        plt.close(fig)

    for name, rows in (("run_metrics.csv", metrics), ("grid_metrics.csv", grids),
                       ("profile_changes.csv", differences),
                       ("profile_comparison.csv", profile_rows)):
        write_rows(args.output / name, rows)
    if feasibility:
        write_rows(args.output / "remap_counts.csv", feasibility)
    else:
        print("Remap feasibility not audited in this comparison.")


if __name__ == "__main__":
    main()
