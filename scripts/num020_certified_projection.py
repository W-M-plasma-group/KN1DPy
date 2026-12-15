"""Experimental exact active-face certificate for NUM-020 projections.

The discrete binary64 grid, moments and input weights are treated as exact
numbers. This does not certify uncertainty in the physical input moments.
"""

import argparse
import csv
from fractions import Fraction
from pathlib import Path
import sys
import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.num020_projection_study import project_positive


def exact(value):
    return Fraction.from_float(float(value))


def solve_exact(matrix, rhs):
    size = len(rhs)
    a = [[exact(value) if not isinstance(value, Fraction) else value for value in row]
         + [exact(b) if not isinstance(b, Fraction) else b]
         for row, b in zip(matrix, rhs)]
    for i in range(size):
        pivot = next((k for k in range(i, size) if a[k][i]), None)
        if pivot is None:
            return None
        a[i], a[pivot] = a[pivot], a[i]
        scale = a[i][i]
        a[i] = [item / scale for item in a[i]]
        for k in range(size):
            if k != i:
                scale = a[k][i]
                a[k] = [item - scale * ref for item, ref in zip(a[k], a[i])]
    return [row[-1] for row in a]


def exact_hull(vr, vx, u):
    """Bounds for the actual rounded energy-node values, using rational arithmetic."""
    vr, vx = np.asarray(vr), np.asarray(vx)
    if (vr.ndim != 1 or vx.ndim != 1 or vr.size < 1 or vx.size < 2
            or not np.all(np.isfinite(vr)) or not np.all(np.isfinite(vx))
            or np.any(vr < 0) or np.any(np.diff(vr) <= 0)
            or np.any(np.diff(vx) <= 0) or not np.isfinite(u)):
        raise ValueError("Expected finite ordered nonnegative radial and ordered axial nodes")
    if u < vx[0] or u > vx[-1]:
        return None
    q = vr[:, None]**2 + vx**2
    x = [exact(value) for value in vx]
    qlo = [exact(value) for value in q[0]]
    slopes = [(qlo[j + 1] - qlo[j]) / (x[j + 1] - x[j])
              for j in range(len(x) - 1)]
    if any(b < a for a, b in zip(slopes, slopes[1:])):
        raise ValueError("Rounded axial energy nodes are not convex")
    qhi = [exact(value) for value in q[-1]]
    for j in range(1, len(x) - 1):
        if qhi[j] * (x[-1] - x[0]) > (
                (x[-1] - x[j]) * qhi[0] + (x[j] - x[0]) * qhi[-1]):
            raise ValueError("Rounded upper energy nodes exceed the endpoint chord")
    u = exact(u)
    j = min(max(int(np.searchsorted(vx, float(u))), 1), len(x) - 1)

    def interpolate(left, right, energies):
        return ((x[right] - u) * energies[left] + (u - x[left]) * energies[right]) / (
            x[right] - x[left])

    lower = interpolate(j - 1, j, qlo)
    upper = interpolate(0, len(x) - 1, qhi)
    return lower, upper


def residual_metrics(p, velocity, energy, u, e):
    """Compare residuals with the existing NUM-016 accumulation error scale."""
    p = np.asarray(p)
    n = len(p) + 4
    eps = np.finfo(float).eps
    gamma = n * eps / (1 - n * eps)
    features = (np.ones_like(p), velocity, energy)
    targets = (1.0, u, e)
    residuals, tolerances = [], []
    for feature, target in zip(features, targets):
        terms = p * feature
        residuals.append(float(np.sum(terms) - target))
        tolerances.append(float(gamma * max(abs(target), np.sum(np.abs(terms)))))
    return np.array(residuals), np.array(tolerances)


def certified_face_projection(p0, vr, vx, u, e):
    """Certify an L2 active-set projection using exact primal and KKT conditions.

    An interior probe proposes an active face; an exact certificate, not the
    probe, decides whether it is optimal for the requested target. A failed
    certificate returns no candidate and does not imply infeasibility.
    """
    p0, vr, vx = np.asarray(p0), np.asarray(vr), np.asarray(vx)
    if not np.all(np.isfinite(p0)) or not np.isfinite(e):
        raise ValueError("Nonfinite distribution or energy target")
    velocity = np.broadcast_to(vx, (vr.size, vx.size)).ravel()
    energy = (vr[:, None]**2 + vx**2).ravel()
    if p0.shape != velocity.shape:
        raise ValueError("Distribution and velocity-grid shapes disagree")
    hull = exact_hull(vr, vx, u)
    if hull is None:
        return "axial_outside_hull", None
    lower, upper = hull
    target = exact(e)
    if target < lower or target > upper:
        return "energy_outside_hull", None
    span = upper - lower
    if span <= 0:
        return "degenerate_hull", None
    if target == lower or target == upper:
        if target == lower:
            j = min(max(int(np.searchsorted(vx, u)), 1), len(vx) - 1)
            left, right = j - 1, j
            qrow = energy[:vx.size]
        else:
            left, right = 0, len(vx) - 1
            qrow = energy[-vx.size:]
        xl, xr = exact(vx[left]), exact(vx[right])
        ql, qr = exact(qrow[left]), exact(qrow[right])
        face = []
        for index in range(p0.size):
            x, q = exact(velocity[index]), exact(energy[index])
            if (xr - x) * ql + (x - xl) * qr == q * (xr - xl):
                face.append(index)
        if len(face) == 2 and velocity[face[0]] != velocity[face[1]]:
            x0, x1 = exact(velocity[face[0]]), exact(velocity[face[1]])
            w1 = (exact(u) - x0) / (x1 - x0)
            if 0 <= w1 <= 1:
                result = np.zeros_like(p0, dtype=float)
                result[face] = [float(1 - w1), float(w1)]
                residual, tolerance = residual_metrics(result, velocity, energy, u, e)
                if np.all(np.abs(residual) <= tolerance):
                    return "certified_optimal", result
    near_lower = target - lower <= upper - target
    outcome = "unsupported_active_set"
    for denominator in (100000000, 1000000, 10000):
        probe_fraction = Fraction(1, denominator)
        probe = lower + probe_fraction * span if near_lower else upper - probe_fraction * span
        status, trial, _ = project_positive(p0, vr, vx, u, float(probe))
        if trial is None:
            outcome = "probe_" + status
            continue
        support = np.flatnonzero(trial > 0)
        if support.size < 3:
            outcome = "unsupported_active_set"
            continue
        columns = [(Fraction(1), exact(velocity[index]), exact(energy[index]))
                   for index in support]
        initial = [exact(p0[index]) for index in support]
        gram = [[sum(col[i] * col[j] for col in columns) for j in range(3)]
                for i in range(3)]
        targets = (Fraction(1), exact(u), exact(e))
        rhs = [targets[i] - sum(col[i] * value for col, value in zip(columns, initial))
               for i in range(3)]
        dual = solve_exact(gram, rhs)
        if dual is None:
            outcome = "unsupported_active_set"
            continue
        weights = [value + sum(dual[i] * col[i] for i in range(3))
                   for col, value in zip(columns, initial)]
        if any(weight < 0 for weight in weights):
            outcome = "uncertified_primal"
            continue
        selected = set(support)
        if any(exact(p0[index]) + dual[0] + dual[1] * exact(velocity[index])
               + dual[2] * exact(energy[index]) > 0
               for index in range(p0.size) if index not in selected):
            outcome = "uncertified_dual"
            continue
        result = np.zeros_like(p0, dtype=float)
        result[support] = [float(weight) for weight in weights]
        residual, tolerance = residual_metrics(result, velocity, energy, u, e)
        if np.any(np.abs(residual) > tolerance):
            outcome = "rounded_result_nonconverged"
            continue
        return "certified_optimal", result
    return outcome, None


def run_study(capture, output):
    with np.load(capture) as sample:
        vr, vx = sample["vr"], sample["vx"]
        p0 = (sample["before"] * sample["volume"] / float(sample["nb"])).ravel()
        u = float(sample["target_vx"]) / float(sample["vth"])
        captured_e = float(sample["target_energy"]) / float(sample["vth"])**2
    velocity = np.broadcast_to(vx, (vr.size, vx.size)).ravel()
    energy = (vr[:, None]**2 + vx**2).ravel()
    lower, upper = exact_hull(vr, vx, u)
    rows = []
    gaps = (1e-6, 1e-8, 1e-10, 1e-12, 1e-14, 0.0, -1e-14)
    points = [("captured", float((exact(captured_e) - lower) / (upper - lower)), captured_e)]
    for boundary in ("lower", "upper"):
        for gap in gaps:
            target = (lower + exact(gap) * (upper - lower) if boundary == "lower"
                      else upper - exact(gap) * (upper - lower))
            points.append((boundary, gap, float(target)))
    for boundary, gap, e in points:
        for name, method in (("prior_dual", project_positive),
                             ("certified_face", certified_face_projection)):
            started = time.perf_counter()
            result = method(p0, vr, vx, u, e)
            status, p = result[:2]
            row = {"boundary": boundary, "relative_gap": gap, "method": name, "status": status,
                   "seconds": time.perf_counter() - started, "density_residual": "",
                   "velocity_residual": "", "energy_residual": "", "density_tolerance": "",
                   "velocity_tolerance": "", "energy_tolerance": "", "l2_distortion": "",
                   "vx3": "", "vx4": "", "speed4": ""}
            if p is not None:
                residual, tolerance = residual_metrics(p, velocity, energy, u, e)
                for key, value in zip(("density_residual", "velocity_residual", "energy_residual"),
                                      residual):
                    row[key] = value
                for key, value in zip(("density_tolerance", "velocity_tolerance", "energy_tolerance"),
                                      tolerance):
                    row[key] = value
                row.update(l2_distortion=np.linalg.norm(p - p0),
                           vx3=p @ velocity**3, vx4=p @ velocity**4, speed4=p @ energy**2)
            rows.append(row)
    output.mkdir(parents=True, exist_ok=True)
    with (output / "certified_boundary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    for ax, boundary in zip(axes, ("lower", "upper")):
        for method in ("prior_dual", "certified_face"):
            subset = [r for r in rows if r["boundary"] == boundary and r["method"] == method
                      and r["relative_gap"] > 0 and r["energy_residual"] != ""]
            if subset:
                ax.loglog([r["relative_gap"] for r in subset],
                          [max(abs(r["energy_residual"]) / r["energy_tolerance"], 1e-18)
                           for r in subset], "o-", label=method)
        ax.axhline(1.0, color="black", linestyle="--", linewidth=1)
        ax.set(xlabel="Energy gap / hull span", ylabel="Energy residual / accumulation bound",
               title=boundary + " hull")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend()
    fig.savefig(output / "boundary_residuals.png", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    captures = parser.add_mutually_exclusive_group(required=True)
    captures.add_argument("--capture", type=Path)
    captures.add_argument("--capture-dir", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.capture:
        run_study(args.capture, args.output)
    else:
        paths = sorted(args.capture_dir.glob("feasibility_*.npz"))
        if not paths:
            raise ValueError(f"No captures in {args.capture_dir}")
        for path in paths:
            run_study(path, args.output / path.stem)


if __name__ == "__main__":
    main()
