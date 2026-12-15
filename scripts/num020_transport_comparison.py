"""Compare scalar constant-loss transport discretizations, without solver changes."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def slab(steps, optical_depth=5.0, incoming=1.0, equilibrium=0.1):
    """Return analytic and discrete terminal solutions for a constant-coefficient slab."""
    if steps < 1 or optical_depth < 0:
        raise ValueError("Positive step count and nonnegative optical depth required")
    eta = optical_depth / steps
    factors = {
        "trapezoid": (1 - eta / 2) / (1 + eta / 2),
        "backward_euler": 1 / (1 + eta),
        "exponential": np.exp(-eta),
    }
    exact = equilibrium + (incoming - equilibrium) * np.exp(-optical_depth)
    return [{
        "steps": steps, "cell_optical_depth": eta, "method": method,
        "attenuation": factor, "terminal": equilibrium + (incoming - equilibrium) * factor**steps,
        "exact_terminal": exact,
        "absolute_error": abs(equilibrium + (incoming - equilibrium) * factor**steps - exact),
    } for method, factor in factors.items()]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rows = [row for n in (1, 2, 4, 8, 16, 32, 64, 128) for row in slab(n)]
    with (args.output / "constant_slab.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    eta = np.linspace(0, 6, 301)
    axes[0].plot(eta, (1 - eta / 2) / (1 + eta / 2), label="Trapezoid")
    axes[0].plot(eta, 1 / (1 + eta), label="Backward Euler")
    axes[0].plot(eta, np.exp(-eta), label="Exponential")
    axes[0].axhline(0, color="black", linewidth=0.7)
    axes[0].axvline(2, color="black", linestyle="--", linewidth=0.7)
    axes[0].set(xlabel="Cell optical depth", ylabel="Attenuation factor")
    axes[0].legend()
    for method in ("trapezoid", "backward_euler"):
        selected = [r for r in rows if r["method"] == method]
        axes[1].loglog([r["steps"] for r in selected], [r["absolute_error"] for r in selected],
                       marker="o", label=method)
    axes[1].set(xlabel="Number of slab cells", ylabel="Absolute terminal error",
                title="Constant loss and source")
    axes[1].legend()
    for suffix in (".png", ".pdf"):
        fig.savefig((args.output / "spatial_methods").with_suffix(suffix), dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
