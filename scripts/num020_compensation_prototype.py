"""Offline positive moment redistribution for captured NUM-020 slices.

This diagnostic never patches or calls the kinetic solver. It compares the
captured production result, a positivity-limited line search, and an L1 linear
program with exact discrete density, axial velocity and energy constraints.
"""

import argparse
import csv
from pathlib import Path
import sys
import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import eye, hstack, vstack

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.num020_feasibility_audit import feasible


def describe(p, velocity, energy, u, e):
    return {
        "minimum_weight": float(np.min(p)),
        "negative_cells": int(np.count_nonzero(p < -1e-12)),
        "density_residual": float(np.sum(p) - 1),
        "velocity_residual": float(p @ velocity - u),
        "energy_residual": float(p @ energy - e),
        "negative_weight": float(np.sum(np.abs(p[p < 0]))),
    }


def evaluate(path):
    with np.load(path) as sample:
        vr, vx = sample["vr"].copy(), sample["vx"].copy()
        volume = sample["volume"].copy()
        vth, nb = float(sample["vth"]), float(sample["nb"])
        p0 = (sample["before"] * volume / nb).ravel()
        p1 = (sample["after"] * volume / nb).ravel()
        u = float(sample["target_vx"]) / vth
        energy_target = float(sample["target_energy"]) / vth**2
    velocity = np.broadcast_to(vx, (vr.size, vx.size)).ravel()
    energy = (vr[:, None] ** 2 + vx**2).ravel()
    is_feasible = feasible(vr, vx, u, energy_target)
    rows = []

    def add(algorithm, status, p=None, elapsed=0.0, **extra):
        row = {
            "capture": path.name, "algorithm": algorithm, "status": status,
            "target_feasible": is_feasible, "cells": p0.size, "seconds": elapsed,
            "line_scale": "", "l1_distance_from_input": "",
            "minimum_weight": "", "negative_cells": "", "negative_weight": "",
            "density_residual": "", "velocity_residual": "", "energy_residual": "",
        }
        if p is not None:
            row.update(describe(p, velocity, energy, u, energy_target))
            row["l1_distance_from_input"] = float(np.sum(np.abs(p - p0)))
        row.update(extra)
        rows.append(row)

    add("production", "captured", p1)
    if np.min(p0) < 0:
        add("positive_line_search", "input_already_negative")
    else:
        delta = p1 - p0
        decreasing = delta < 0
        scale = min(1.0, float(np.min(-p0[decreasing] / delta[decreasing]))) if np.any(decreasing) else 1.0
        p_line = p0 + scale * delta
        add("positive_line_search", "evaluated", p_line, line_scale=scale)

    count = p0.size
    identity = eye(count, format="csr")
    a_ub = vstack((hstack((identity, -identity)), hstack((-identity, -identity))), format="csr")
    b_ub = np.concatenate((p0, -p0))
    a_eq = np.zeros((3, 2 * count))
    a_eq[0, :count] = 1
    a_eq[1, :count] = velocity
    a_eq[2, :count] = energy
    started = time.perf_counter()
    solution = linprog(
        np.concatenate((np.zeros(count), np.ones(count))), A_ub=a_ub, b_ub=b_ub,
        A_eq=a_eq, b_eq=np.array([1.0, u, energy_target]), bounds=(0, None), method="highs",
    )
    elapsed = time.perf_counter() - started
    if solution.success:
        if not is_feasible:
            raise RuntimeError(f"LP/analytic feasibility disagreement for {path}")
        candidate = solution.x[:count]
        metrics = describe(candidate, velocity, energy, u, energy_target)
        if min(candidate) < -1e-10 or max(abs(metrics[k]) for k in (
            "density_residual", "velocity_residual", "energy_residual"
        )) > 1e-8:
            raise RuntimeError(f"Invalid LP solution for {path}: {metrics}")
        add("l1_redistribution", "optimal", candidate, elapsed)
    elif solution.status == 2:
        if is_feasible:
            raise RuntimeError(f"LP rejected analytically feasible target: {path}: {solution.message}")
        candidate = None
        add("l1_redistribution", "infeasible", elapsed=elapsed)
    else:
        raise RuntimeError(f"LP failed for {path}: {solution.message}")
    return rows, (vr, vx, volume, p0, p1, candidate)


def plot(path, case):
    vr, vx, volume, p0, p1, solution = case
    if solution is None:
        return
    values = [(p0 / volume.ravel()).reshape(volume.shape),
              (p1 / volume.ravel()).reshape(volume.shape),
              (solution / volume.ravel()).reshape(volume.shape)]
    peak = max(float(np.max(np.abs(v))) for v in values)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), constrained_layout=True)
    for ax, title, value in zip(axes, ("Input", "Production compensation", "L1 positive prototype"), values):
        image = ax.pcolormesh(
            vx, vr, value / peak, shading="nearest", cmap="coolwarm",
            norm=SymLogNorm(linthresh=1e-5, vmin=-1, vmax=1),
        )
        ax.set(xlabel="Normalized axial velocity", ylabel="Normalized radial velocity", title=title)
        ax.set_xlim(-0.12, 0.12)
        ax.set_ylim(0, 0.12)
    fig.colorbar(image, ax=axes, label="Distribution / common peak")
    for suffix in (".png", ".pdf"):
        fig.savefig(path.with_suffix(suffix), dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    captures = sorted(args.capture_dir.glob("feasibility_*.npz"))
    if not captures:
        raise ValueError(f"No feasibility captures in {args.capture_dir}")
    args.output.mkdir(parents=True, exist_ok=True)
    rows = []
    for capture in captures:
        case_rows, case = evaluate(capture)
        rows.extend(case_rows)
        if "shifted_kinetic_h2" in capture.name and "feasible" in capture.name:
            plot(args.output / "shifted_maxwellian_prototype", case)
    with (args.output / "compensation_prototype.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
