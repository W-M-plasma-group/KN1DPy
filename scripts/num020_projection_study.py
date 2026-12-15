"""Compare offline Euclidean projection with captured compensation and L1 LP."""

import argparse
import csv
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import least_squares, minimize

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.num020_compensation_prototype import evaluate
from scripts.num020_feasibility_audit import moment_bounds


def project_positive(p0, vr, vx, u, e):
    """Project onto the nonnegative moment polytope via its three-variable dual."""
    if not np.all(np.isfinite(p0)):
        raise ValueError("Nonfinite input distribution")
    bounds = moment_bounds(vr, vx, u)
    if bounds is None or not np.isfinite(e):
        return "infeasible", None, float("nan")
    low, high = bounds
    if e < low or e > high:
        nearest = low if e < low else high
        tolerance = 64 * np.finfo(float).eps * max(abs(e), abs(nearest), np.finfo(float).tiny)
        if abs(e - nearest) <= tolerance:
            return "boundary_indeterminate", None, float("nan")
        return "infeasible", None, float("nan")
    velocity = np.broadcast_to(vx, (vr.size, vx.size)).ravel()
    energy = (vr[:, None]**2 + vx**2).ravel()
    if p0.shape != velocity.shape:
        raise ValueError("Distribution and velocity-grid shapes disagree")
    weights = np.abs(p0)
    if weights.sum() == 0:
        raise ValueError("Cannot project an empty distribution")
    def scale(values, target):
        spread = np.sqrt(np.dot(weights, (values - target)**2) / weights.sum())
        return max(spread, 1e-6 * np.ptp(values), np.finfo(float).tiny)
    sx = scale(velocity, u)
    se = scale(energy, e)
    a = np.vstack((np.ones(p0.size), (velocity - u) / sx, (energy - e) / se))
    b = np.array([1.0, 0.0, 0.0])

    def values(lagrange):
        return p0 + a.T @ lagrange

    def residual(lagrange):
        return a @ np.maximum(values(lagrange), 0.0) - b

    def jacobian(lagrange):
        active = values(lagrange) > 0
        return a[:, active] @ a[:, active].T

    def polish(start):
        return least_squares(residual, start, jac=jacobian, ftol=1e-13,
                             xtol=1e-13, gtol=1e-13, max_nfev=1000)

    def check(fit):
        p = np.maximum(values(fit.x), 0.0)
        err = np.array([p.sum() - 1, p @ velocity - u, p @ energy - e])
        bounds = 512 * np.finfo(float).eps * np.array([
            max(1.0, np.sum(np.abs(p))),
            max(1.0, abs(u), np.sum(np.abs(p * velocity))),
            max(1.0, abs(e), np.sum(np.abs(p * energy))),
        ])
        return p, err, bounds

    fit = polish(np.zeros(3))
    p, err, error_bounds = check(fit)
    status = "optimal"
    if not fit.success or np.any(np.abs(err) > error_bounds):
        def objective(lagrange):
            candidate = np.maximum(values(lagrange), 0.0)
            return 0.5 * (candidate @ candidate) - b @ lagrange, residual(lagrange)

        initial = minimize(objective, np.zeros(3), jac=True, method="BFGS",
                           options={"gtol": 1e-13, "maxiter": 5000})
        fit = polish(initial.x)
        p, err, error_bounds = check(fit)
        status = "optimal_bfgs_polish"
    condition = float(np.linalg.cond(jacobian(fit.x)))
    if not fit.success or np.any(np.abs(err) > error_bounds):
        return "nonconverged", None, condition
    return status, p, condition


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    captures = sorted(args.capture_dir.glob("feasibility_*.npz"))
    if not captures:
        raise ValueError(f"No captures in {args.capture_dir}")
    args.output.mkdir(parents=True, exist_ok=True)
    rows = []
    for path in captures:
        base_rows, case = evaluate(path)
        vr, vx, volume, p0, p1, lp = case
        with np.load(path) as sample:
            u = float(sample["target_vx"]) / float(sample["vth"])
            e = float(sample["target_energy"]) / float(sample["vth"])**2
        velocity = np.broadcast_to(vx, volume.shape).ravel()
        energy = (vr[:, None]**2 + vx**2).ravel()
        start = time.perf_counter()
        status, candidate, condition = project_positive(p0, vr, vx, u, e)
        elapsed = time.perf_counter() - start
        candidates = [("production", p1, 0.0), ("l1", lp, base_rows[-1]["seconds"]),
                      ("l2_dual", candidate, elapsed)]
        for name, p, seconds in candidates:
            row = {"capture": path.name, "method": name,
                   "status": status if name == "l2_dual" else ("evaluated" if p is not None else "infeasible"),
                   "seconds": seconds, "condition_scaled_active_jacobian": condition if name == "l2_dual" else ""}
            if p is not None:
                row.update(minimum=float(np.min(p)), negative_cells=int(np.count_nonzero(p < -1e-12)),
                           density_residual=float(p.sum() - 1), velocity_residual=float(p @ velocity - u),
                           energy_residual=float(p @ energy - e),
                           l1_distortion=float(np.sum(np.abs(p - p0))),
                           l2_distortion=float(np.linalg.norm(p - p0)),
                           support=int(np.count_nonzero(p > 1e-12)))
            rows.append(row)
    fields = ["capture", "method", "status", "seconds", "condition_scaled_active_jacobian",
              "minimum", "negative_cells", "density_residual", "velocity_residual", "energy_residual",
              "l1_distortion", "l2_distortion", "support"]
    with (args.output / "projection_comparison.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
