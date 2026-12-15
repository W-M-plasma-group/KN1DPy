"""Check captured compensation targets against the positive-grid moment hull."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


def assess(path):
    with np.load(path) as sample:
        vr, vx = sample["vr"], sample["vx"]
        volume, after = sample["volume"], sample["after"]
        vth, nb = float(sample["vth"]), float(sample["nb"])
        target_vx = float(sample["target_vx"]) / vth
        target_energy = float(sample["target_energy"]) / vth**2
        velocity = np.broadcast_to(vx, (vr.size, vx.size)).ravel()
        energy = (vr[:, None] ** 2 + vx**2).ravel()
        constraints = np.vstack((np.ones(velocity.size), velocity))
        rhs = np.array([1.0, target_vx])
        low = linprog(energy, A_eq=constraints, b_eq=rhs, bounds=(0, None), method="highs")
        high = linprog(-energy, A_eq=constraints, b_eq=rhs, bounds=(0, None), method="highs")
        if not low.success or not high.success:
            raise RuntimeError(f"{path}: velocity feasibility failed: {low.message}; {high.message}")
        weights = (after * volume / nb).ravel()
        return {
            "capture": path.stem,
            "normalized_target_vx": target_vx,
            "normalized_target_energy": target_energy,
            "minimum_feasible_energy": float(low.fun),
            "maximum_feasible_energy": float(-high.fun),
            "energy_deficit": float(max(low.fun - target_energy, 0)),
            "moment_feasible": bool(low.fun - 1e-10 <= target_energy <= -high.fun + 1e-10),
            "energy_unit": float(vth**2),
            "achieved_density_over_nb": float(np.sum(weights)),
            "achieved_normalized_vx": float(weights @ velocity),
            "achieved_normalized_energy": float(weights @ energy),
            "negative_cell_count": int(np.count_nonzero(after < 0)),
            "minimum_over_peak": float(np.min(after) / np.max(np.abs(after))),
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    captures = sorted(args.capture_dir.glob("first_compensation_*.npz"))
    if not captures:
        raise ValueError(f"No compensation captures in {args.capture_dir}")
    rows = [assess(path) for path in captures]
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
