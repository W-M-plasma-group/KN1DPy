"""Separate energy-node insertion, grading and normalization effects offline."""

import argparse
import csv
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from KN1DPy.kinetic_mesh import KineticMesh
from scripts.num020_feasibility_audit import feasible, inserted_grid


def graded_grid(nv, temperatures, energy, tnorm):
    augmented = np.append(temperatures, energy)
    low, high = float(np.min(augmented)), float(np.max(augmented))
    if high - low <= 0.1 * high:
        nodes = np.arange(nv + 1) * 3.5 / nv
    else:
        g = 2 * nv * np.sqrt(low / high) / (1 - np.sqrt(low / high))
        b = 3.5 / (nv * (nv + g))
        nodes = g * b * np.arange(nv + 1) + b * np.arange(nv + 1) ** 2
    vr = nodes[1:]
    vx = np.concatenate((-vr[::-1], vr))
    return inserted_grid(vr, vx, tnorm, energy)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with np.load(args.baseline / "H_grid.npz") as grid:
        temperatures, base_vr, base_vx, norm = (
            grid["Ti"].copy(), grid["vr"].copy(), grid["vx"].copy(), float(grid["Tnorm"])
        )
    targets = {}
    with (args.baseline / "remap_feasibility.csv").open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["remap"] in ("fH2A", "fSHA"):
                targets.setdefault((row["remap"], row["sequence"], row["k"]), row)
    mesh = KineticMesh.__new__(KineticMesh)
    vx12, vr12, t12 = mesh.create_vr_vx_mesh(12, temperatures, E0=np.array([0.0]))
    variants = [("baseline", base_vr, base_vx, norm), ("nv12_static", vr12, vx12, float(t12))]
    for energy in (1.0, 0.1, 0.03, 0.01):
        insert_vr, insert_vx = inserted_grid(base_vr, base_vx, norm, energy)
        grade_vr, grade_vx = graded_grid(10, temperatures, energy, norm)
        production_vx, production_vr, production_norm = mesh.create_vr_vx_mesh(
            10, temperatures, E0=np.array([energy]))
        variants.extend((
            (f"insert_only_{energy:g}", insert_vr, insert_vx, norm),
            (f"grading_insert_fixed_norm_{energy:g}", grade_vr, grade_vx, norm),
            (f"production_static_{energy:g}", production_vr, production_vx, float(production_norm)),
        ))

    rows = []
    for label, vr, vx, tnorm in variants:
        row = {
            "variant": label, "tnorm_eV": tnorm, "radial_nodes": len(vr),
            "axial_nodes": len(vx), "minimum_node_energy_eV": tnorm * vr[0] ** 2,
            "minimum_total_energy_eV": tnorm * (vr[0] ** 2 + np.min(np.abs(vx)) ** 2),
            "maximum_node_energy_eV": tnorm * vr[-1] ** 2,
        }
        for stage in ("fH2A", "fSHA"):
            subset = [r for (kind, _, _), r in targets.items() if kind == stage]
            row[f"{stage}_targets"] = len(subset)
            row[f"{stage}_infeasible"] = sum(
                not feasible(vr, vx, float(r["target_vx"]) / np.sqrt(tnorm),
                             float(r["target_energy"]) / tnorm)
                for r in subset
            )
        rows.append(row)
    with (args.output / "grid_isolation.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
    for label in ("baseline", "insert_only_0.03", "grading_insert_fixed_norm_0.03",
                  "production_static_0.03", "nv12_static"):
        _, vr, _, tnorm = next(v for v in variants if v[0] == label)
        axes[0].plot(np.arange(1, len(vr) + 1), tnorm * vr**2, marker=".", label=label)
    axes[0].set(yscale="log", xlabel="Radial node index", ylabel="Reference-mass energy (eV)",
                title="Static velocity grids")
    axes[0].legend(fontsize="x-small")
    labels = [r["variant"] for r in rows if r["variant"] in (
        "baseline", "insert_only_1", "insert_only_0.1", "insert_only_0.03", "nv12_static")]
    chosen = [next(r for r in rows if r["variant"] == label) for label in labels]
    positions = np.arange(len(chosen))
    for offset, stage in ((-0.18, "fH2A"), (0.18, "fSHA")):
        axes[1].bar(positions + offset, [r[f"{stage}_infeasible"] for r in chosen], width=0.36, label=stage)
    axes[1].set_xticks(positions, labels, rotation=25, ha="right")
    axes[1].set(ylabel="Infeasible captured targets", title="Insertion-only feasibility")
    axes[1].legend()
    for suffix in (".png", ".pdf"):
        fig.savefig((args.output / "grid_isolation").with_suffix(suffix), dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
