"""Summarize retained final positive-velocity spacing checks from NUM-015 runs."""

import argparse
import csv
from pathlib import Path

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = []
    for run in sorted(path for path in args.runs.iterdir() if path.is_dir()):
        for species in ("atomic_H", "molecular_H2"):
            with np.load(run / f"{species}_state.npz") as grid, np.load(run / f"{species}_errors.npz") as errors:
                ratio = np.diff(grid["x"]) / errors["Max_dx"]
                rows.append({"run": run.name, "species": species,
                             "last_positive_direction_max_dx_over_limit": float(np.max(ratio))})
    if not rows:
        raise ValueError(f"No runs found in {args.runs}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
