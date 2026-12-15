"""Reproduce NUM-020 captured-slice shape and moment-boundary diagnostics."""

import argparse
import csv
from pathlib import Path
import sys
import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.num020_compensation_prototype import evaluate
from scripts.num020_feasibility_audit import moment_bounds
from scripts.num020_projection_study import project_positive


def write_rows(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def capture_study(directory):
    rows = []
    for path in sorted(directory.glob("feasibility_*.npz")):
        with np.load(path) as sample:
            vr, vx, volume = sample["vr"], sample["vx"], sample["volume"]
            nb, vth = float(sample["nb"]), float(sample["vth"])
            p0 = (sample["before"] * volume / nb).ravel()
            p1 = (sample["after"] * volume / nb).ravel()
            u = float(sample["target_vx"]) / vth
            energy_target = float(sample["target_energy"]) / vth**2
        velocity = np.broadcast_to(vx, volume.shape).ravel()
        energy = (vr[:, None] ** 2 + vx**2).ravel()
        started = time.perf_counter()
        status, positive, _ = project_positive(p0, vr, vx, u, energy_target)
        elapsed = time.perf_counter() - started
        candidates = [("production", "captured", p1, 0.0),
                      ("l2", status, positive, elapsed)]
        if positive is not None:
            old_rows, old_case = evaluate(path)
            lp_row = next(row for row in old_rows if row["algorithm"] == "l1_redistribution")
            lp = old_case[-1]
            residual = np.array([lp.sum() - 1, lp @ velocity - u, lp @ energy - energy_target])
            scales = np.array([max(1.0, np.sum(np.abs(lp))),
                               max(1.0, abs(u), np.sum(np.abs(lp * velocity))),
                               max(1.0, abs(energy_target), np.sum(np.abs(lp * energy)))])
            lp_status = ("optimal" if np.all(np.abs(residual) <= 512 * np.finfo(float).eps * scales)
                         and np.all(lp >= 0) else "nonconverged")
            candidates.append(("l1", lp_status, lp if lp_status == "optimal" else None,
                               lp_row["seconds"]))
        for method, result, p, elapsed in candidates:
            row = {"capture": path.name, "method": method, "status": result,
                   "seconds": elapsed, "minimum": "", "negative_weight": "",
                   "density_residual": "", "velocity_residual": "", "energy_residual": "",
                   "l1_distortion": "", "l2_distortion": "",
                   "vx3": "", "vx3_delta": "", "vx4": "", "vx4_delta": "",
                   "speed4": "", "speed4_delta": ""}
            if p is not None:
                row.update(minimum=float(p.min()), negative_weight=float(-p[p < 0].sum()),
                           density_residual=float(p.sum() - 1),
                           velocity_residual=float(p @ velocity - u),
                           energy_residual=float(p @ energy - energy_target),
                           l1_distortion=float(np.sum(np.abs(p - p0))),
                           l2_distortion=float(np.linalg.norm(p - p0)))
                for name, powers in (("vx3", velocity**3), ("vx4", velocity**4),
                                     ("speed4", energy**2)):
                    row[name] = float(p @ powers)
                    row[name + "_delta"] = float((p - p0) @ powers)
            rows.append(row)
    if not rows:
        raise ValueError(f"No captures in {directory}")
    return rows


def boundary_study(path):
    with np.load(path) as sample:
        vr, vx = sample["vr"], sample["vx"]
        p0 = (sample["before"] * sample["volume"] / float(sample["nb"])).ravel()
        u = float(sample["target_vx"]) / float(sample["vth"])
    low, high = moment_bounds(vr, vx, u)
    rows = []
    for relative in (1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14, 0.0,
                     -1e-14, -1e-12, -1e-10):
        target = low + relative * (high - low)
        started = time.perf_counter()
        status, p, condition = project_positive(p0, vr, vx, u, target)
        rows.append({"relative_gap": relative, "target_energy": target,
                     "lower_energy": low, "upper_energy": high, "status": status,
                     "condition_scaled_active_jacobian": condition,
                     "seconds": time.perf_counter() - started,
                     "support": int(np.count_nonzero(p)) if p is not None else ""})
    return rows


def plot_boundary(path, rows):
    accepted = [r for r in rows if r["relative_gap"] > 0 and r["status"].startswith("optimal")]
    fig, ax = plt.subplots(figsize=(6, 4), constrained_layout=True)
    if accepted:
        ax.loglog([r["relative_gap"] for r in accepted],
                  [r["condition_scaled_active_jacobian"] for r in accepted], "o-")
    ax.set(xlabel="(target energy - minimum energy) / energy range",
           ylabel="Active scaled Jacobian condition", title="Projection near the lower moment hull")
    ax.grid(True, which="both", alpha=0.3)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def summarize_small(path, output):
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError(f"No small-negative slices in {path}")
    quantities = ("minimum_over_peak", "negative_cell_fraction",
                  "negative_fraction_abs_particle_weight", "negative_momentum",
                  "negative_fraction_abs_energy_weight")
    summary = []
    for species in sorted({row["species_class"] for row in rows}):
        subset = [row for row in rows if row["species_class"] == species]
        for quantity in quantities:
            values = np.abs(np.array([float(row[quantity]) for row in subset]))
            summary.append({"species_class": species, "quantity": quantity, "count": len(values),
                            "median_abs": np.median(values), "p99_abs": np.quantile(values, 0.99),
                            "max_abs": np.max(values)})
    write_rows(output / "small_negative_summary.csv", summary)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    spatial = []
    for species in sorted({row["species_class"] for row in rows}):
        subset = [row for row in rows if row["species_class"] == species]
        values = np.abs(np.array([float(row["minimum_over_peak"]) for row in subset]))
        positive = values[values > 0]
        if not positive.size:
            raise ValueError(f"No representable negative-to-peak ratios for {species}")
        axes[0].hist(positive, bins=np.geomspace(positive.min(), positive.max() * 1.01, 30),
                     histtype="step", label=species or "unknown")
        by_index = {}
        for row in subset:
            index = int(row["spatial_index"])
            by_index[index] = max(by_index.get(index, 0.0), abs(float(row["minimum_over_peak"])))
        if species.endswith("H2"):
            grid_name = "H2_grid.npz"
        elif species.endswith("H"):
            grid_name = "H_grid.npz"
        else:
            raise ValueError(f"Unknown audited species {species!r}")
        with np.load(path.parent / grid_name) as grid:
            x = grid["x"]
        indices = sorted(by_index)
        spatial.extend({"species_class": species, "spatial_index": i, "x_m": x[i],
                        "maximum_abs_minimum_over_peak": by_index[i]} for i in indices)
        axes[1].plot(x[indices], [by_index[i] for i in indices],
                     marker=".", label=species or "unknown")
    axes[0].set(xscale="log", xlabel="Absolute minimum / slice peak", ylabel="Captured slices")
    axes[1].set(yscale="log", xlabel="x (m)", ylabel="Maximum absolute minimum / peak")
    for ax in axes:
        ax.legend()
        ax.grid(True, alpha=0.25)
    fig.savefig(output / "small_negatives.png", dpi=180)
    plt.close(fig)
    write_rows(output / "small_negative_spatial_profile.csv", spatial)
    with np.load(path.parent / "worst_small_negative.npz") as sample:
        before, after = sample["before"], sample["after"]
        vr, vx = sample["vr"], sample["vx"]
    peak = max(float(np.max(np.abs(before))), float(np.max(np.abs(after))))
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    for ax, title, values in zip(axes, ("Before compensation", "After compensation"), (before, after)):
        image = ax.pcolormesh(vx, vr, np.log10(np.maximum(np.abs(values) / peak, 1e-40)),
                              shading="nearest", vmin=-40, vmax=0, cmap="viridis")
        radial, axial = np.where(values < 0)
        ax.scatter(vx[axial], vr[radial], marker="x", c="red", label="negative cells")
        ax.set(xlabel="Normalized axial velocity", ylabel="Normalized radial velocity", title=title)
        if radial.size:
            ax.legend()
    fig.colorbar(image, ax=axes, label="log10(|distribution| / common peak)")
    fig.savefig(output / "worst_small_distribution.png", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--small-negative-csv", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    captures = capture_study(args.capture_dir)
    write_rows(args.output / "shape_and_moments.csv", captures)
    reference = args.capture_dir / "feasibility_fH2A_feasible.npz"
    if not reference.exists():
        reference = next(iter(sorted(args.capture_dir.glob("feasibility_*.npz"))))
    boundary = boundary_study(reference)
    write_rows(args.output / "boundary.csv", boundary)
    plot_boundary(args.output / "boundary.png", boundary)
    if args.small_negative_csv:
        summarize_small(args.small_negative_csv, args.output)


if __name__ == "__main__":
    main()
