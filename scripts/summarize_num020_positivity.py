"""Summarize saved NUM-020 runs and their signed velocity moments."""

import argparse
import csv
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from KN1DPy.common import constants
from KN1DPy.make_dvr_dvx import VSpace_Differentials


def write_rows(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def measure(run, species):
    meta = json.loads((run / "metadata.json").read_text(encoding="utf-8"))
    if meta["status"] != "complete":
        raise ValueError(f"{run}: run did not complete")
    suffix = "H" if species == "H" else "H2"
    with np.load(run / "raw" / f"KN1D_{suffix}.npz") as data:
        f = data[f"f{suffix}"].copy()
        n = data[f"n{suffix}"].copy()
        flux = data[f"Gammax{suffix}"].copy()
        pressure_ev = data[f"p{suffix}"].copy()
    with np.load(run / f"{suffix}_grid.npz") as grid:
        x, vr, vx = grid["x"].copy(), grid["vr"].copy(), grid["vx"].copy()
        vth = float(grid["vth"])
    with np.load(run / "raw" / "KN1D_input.npz") as inputs:
        mu = float(inputs["mu"])
    if not np.all(np.isfinite(f)) or not np.all(np.isfinite(n)):
        raise ValueError(f"{run}: nonfinite distribution or density")
    vdiff = VSpace_Differentials(vr, vx)
    mass = (1 if species == "H" else 2) * mu * constants.H_MASS
    terms = {
        "density_m3": np.ones((vr.size, vx.size)),
        "particle_flux_m2_s": vth * np.broadcast_to(vx, (vr.size, vx.size)),
        "axial_momentum_kg_m2_s": mass * vth * np.broadcast_to(vx, (vr.size, vx.size)),
        "axial_momentum_flux_Pa": mass * vth**2 * np.broadcast_to(vx**2, (vr.size, vx.size)),
        "kinetic_energy_J_m3": 0.5 * mass * vth**2 * vdiff.vmag_squared,
    }
    negative = np.minimum(f, 0)
    rows = []
    volume_sum = float(np.sum(vdiff.volume))
    for k in range(x.size):
        slice_f = f[:, :, k]
        neg_mask = slice_f < 0
        row = {
            "run": run.name, "species": species, "x_m": float(x[k]),
            "density_m3": float(n[k]), "density_relative_peak": float(n[k] / np.max(n)),
            "negative_cell_fraction": float(np.mean(neg_mask)),
            "negative_velocity_volume_fraction": float(np.sum(vdiff.volume[neg_mask]) / volume_sum),
            "negative_particle_weight_fraction": float(
                np.sum(-negative[:, :, k] * vdiff.volume) /
                np.sum(np.abs(slice_f) * vdiff.volume)) if np.any(slice_f) else 0.0,
            "minimum_relative_global_peak": float(np.min(slice_f) / np.max(np.abs(f))),
        }
        for name, factor in terms.items():
            row[f"negative_{name}"] = float(np.sum(negative[:, :, k] * vdiff.volume * factor))
            row[f"total_{name}"] = float(np.sum(slice_f * vdiff.volume * factor))
        rows.append(row)
    np.testing.assert_allclose([r["total_density_m3"] for r in rows], n, rtol=2e-13, atol=1e-10)
    np.testing.assert_allclose(
        [r["total_particle_flux_m2_s"] for r in rows], flux,
        rtol=2e-13, atol=2e-15 * np.max(np.abs(flux)),
    )
    expected_energy = 1.5 * constants.Q * pressure_ev + 0.5 * mass * flux**2 / n
    np.testing.assert_allclose(
        [r["total_kinetic_energy_J_m3"] for r in rows], expected_energy,
        rtol=2e-13, atol=2e-15 * np.max(np.abs(expected_energy)),
    )
    i, j, k = np.unravel_index(np.argmin(f), f.shape)
    peak_density_k = int(np.argmax(n))
    summary = {
        "run": run.name, "checkpoint": meta["checkpoint"], "ion_rate": meta["config"]["kinetic_h"]["ion_rate"],
        "species": species, "nx": int(x.size), "nvr": int(vr.size), "nvx": int(vx.size),
        "minimum_over_peak": float(np.min(f) / np.max(np.abs(f))),
        "negative_cell_fraction": float(np.mean(f < 0)),
        "negative_density_count": int(np.count_nonzero(n < 0)),
        "density_minimum_m3": float(np.min(n)), "density_peak_m3": float(np.max(n)),
        "minimum_x_m": float(x[k]), "minimum_x_density_relative_peak": float(n[k] / np.max(n)),
        "minimum_vr_m_s": float(vr[i] * vth), "minimum_vx_m_s": float(vx[j] * vth),
        "peak_density_x_m": float(x[peak_density_k]),
        "peak_density_negative_cell_fraction": rows[peak_density_k]["negative_cell_fraction"],
        "peak_density_negative_velocity_volume_fraction": rows[peak_density_k]["negative_velocity_volume_fraction"],
        "peak_density_negative_particle_weight_fraction": rows[peak_density_k]["negative_particle_weight_fraction"],
        "seconds": meta["elapsed_seconds"], "iterations": meta["iterations"],
    }
    return summary, rows, (x, vr, vx, vth, f, n)


def plot(output, run, state, rows):
    x, vr, vx, vth, f, n = state
    k = int(np.unravel_index(np.argmin(f), f.shape)[2])
    peak = np.max(np.abs(f))
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3), constrained_layout=True)
    for ax in axes[:2]:
        image = ax.pcolormesh(
            vx * vth / 1000, vr * vth / 1000, f[:, :, k] / peak,
            shading="nearest", cmap="coolwarm", norm=SymLogNorm(linthresh=1e-4, vmin=-0.1, vmax=1),
        )
        ir, iv = np.where(f[:, :, k] < 0)
        ax.scatter(vx[iv] * vth / 1000, vr[ir] * vth / 1000,
                   facecolors="none", edgecolors="black", marker="s", s=18, label="Negative cells")
        ax.set(xlabel="Axial velocity (km/s)", ylabel="Radial speed (km/s)")
    axes[0].set_title(f"Full domain, x={x[k]:.5g} m")
    axes[1].set(xlim=(-150, 150), ylim=(0, 160), title="Low-speed detail")
    axes[1].legend(fontsize="small")
    fig.colorbar(image, ax=axes[:2], label="Distribution / global peak")
    axes[2].plot(x, [r["negative_cell_fraction"] for r in rows], label="Cell fraction")
    axes[2].plot(x, [r["negative_velocity_volume_fraction"] for r in rows], label="Velocity-volume fraction")
    axes[2].plot(x, [r["negative_particle_weight_fraction"] for r in rows], label="Negative particle weight")
    axes[2].plot(x, n / np.max(n), "--", label="Density / peak")
    axes[2].set(xlabel="x (m)", ylabel="Fraction", title="Atomic negativity and density")
    axes[2].legend(fontsize="small")
    for ext in ("png", "pdf"):
        fig.savefig(output / f"{run.name}_distribution.{ext}", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", nargs="+", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    summaries, profiles = [], []
    for run in args.runs:
        for species in ("H", "H2"):
            summary, rows, state = measure(run, species)
            summaries.append(summary)
            profiles.extend(rows)
            if args.plot and run.resolve() == args.plot.resolve() and species == "H":
                plot(args.output, run, state, rows)
    write_rows(args.output / "run_metrics.csv", summaries)
    write_rows(args.output / "spatial_signed_moments.csv", profiles)


if __name__ == "__main__":
    main()
