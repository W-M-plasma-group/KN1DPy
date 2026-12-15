"""Process-local audit of every coupled remap and shifted-Maxwellian target."""

import csv
import inspect
import json
import linecache
from pathlib import Path

import numpy as np

from KN1DPy.make_dvr_dvx import VSpace_Differentials


CANDIDATE_BINS_EV = (1.0, 0.1, 0.03, 0.01, 0.001)
FEASIBILITY_TOL = 1e-10


def moment_bounds(vr, vx, u):
    """Exact energy bounds for a normalized nonnegative discrete population."""
    if not np.isfinite(u) or u < vx[0] or u > vx[-1]:
        return None
    j = min(max(int(np.searchsorted(vx, u)), 1), len(vx) - 1)
    frac = (u - vx[j - 1]) / (vx[j] - vx[j - 1])
    lower = vr[0] ** 2 + (1 - frac) * vx[j - 1] ** 2 + frac * vx[j] ** 2
    frac_max = (u - vx[0]) / (vx[-1] - vx[0])
    upper = vr[-1] ** 2 + (1 - frac_max) * vx[0] ** 2 + frac_max * vx[-1] ** 2
    return float(lower), float(upper)


def feasible(vr, vx, u, e):
    bounds = moment_bounds(vr, vx, u)
    return bool(bounds is not None and np.isfinite(e)
                and bounds[0] - FEASIBILITY_TOL <= e <= bounds[1] + FEASIBILITY_TOL)


def inserted_grid(vr, vx, tnorm, energy):
    node = np.sqrt(energy / tnorm)
    if np.any(np.isclose(vr, node, rtol=4 * np.finfo(float).eps, atol=0)):
        return vr.copy(), vx.copy()
    return np.unique(np.append(vr, node)), np.unique(np.append(vx, [-node, node]))


def moments(distribution, volume, vr, vx, vth, nb):
    p = distribution * volume / nb
    return (
        float(np.sum(p)),
        float(np.sum(p * vx[None, :])),
        float(np.sum(p * (vr[:, None] ** 2 + vx[None, :] ** 2))),
    )


class FeasibilityAudit:
    def __init__(self, output):
        self.output = Path(output)
        self.context = None
        self.remap_sequence = 0
        self.remap_rows = []
        self.shifted = {}
        self.captures = set()

    def capture(self, category, before, after, args, nb):
        if category in self.captures:
            return
        self.captures.add(category)
        np.savez_compressed(
            self.output / f"feasibility_{category}.npz",
            before=before, after=after, volume=args[1].volume, vr=args[2], vx=args[3],
            vth=args[4], target_vx=args[5], target_energy=args[6], nb=nb,
        )

    def install(self, kn1d, interp, shifted):
        original_remap = kn1d.interp_fvrvxx
        original_interp_comp = interp.compensate_distribution
        original_shift_comp = shifted.compensate_distribution

        def remap(fa, mesh_a, mesh_b, *args, **kwargs):
            frame = inspect.currentframe().f_back
            stage = linecache.getline(frame.f_code.co_filename, frame.f_lineno).split("=", 1)[0].strip()
            self.remap_sequence += 1
            vdiff = VSpace_Differentials(mesh_a.vr, mesh_a.vx)
            weight = fa * vdiff.volume[:, :, None]
            density = np.sum(weight, axis=(0, 1))
            u = np.zeros_like(density)
            e = np.zeros_like(density)
            positive_density = density > 0
            u[positive_density] = (
                np.sqrt(mesh_a.Tnorm)
                * np.sum(weight * mesh_a.vx[None, :, None], axis=(0, 1))[positive_density]
                / density[positive_density]
            )
            e[positive_density] = (
                mesh_a.Tnorm
                * np.sum(weight * vdiff.vmag_squared[:, :, None], axis=(0, 1))[positive_density]
                / density[positive_density]
            )
            expected_u = np.interp(mesh_b.x, mesh_a.x, u)
            expected_e = np.interp(mesh_b.x, mesh_a.x, e)
            previous = self.context
            self.context = (stage, self.remap_sequence, mesh_a, mesh_b, expected_u, expected_e)
            source_key = f"{stage}_source"
            if stage in ("fSHA", "fH2A") and source_key not in self.captures:
                self.captures.add(source_key)
                np.savez_compressed(
                    self.output / f"first_{source_key}.npz",
                    f=fa, x=mesh_a.x, vr=mesh_a.vr, vx=mesh_a.vx, Tnorm=mesh_a.Tnorm,
                    x_destination=mesh_b.x, vr_destination=mesh_b.vr,
                    vx_destination=mesh_b.vx, Tnorm_destination=mesh_b.Tnorm,
                    density=density, target_vx_source=u, target_energy_source=e,
                )
            try:
                return original_remap(fa, mesh_a, mesh_b, *args, **kwargs)
            finally:
                self.context = previous

        def interp_comp(*args, **kwargs):
            stage, seq, mesh_a, mesh_b, expected_u, expected_e = self.context
            k = int(inspect.currentframe().f_back.f_locals["k"])
            before = args[0].copy()
            nb = float(kwargs.get("nb", 1))
            result = original_interp_comp(*args, **kwargs)
            after = result[0]
            u = float(args[5] / args[4])
            e = float(args[6] / args[4] ** 2)
            bounds = moment_bounds(args[2], args[3], u)
            is_feasible = feasible(args[2], args[3], u, e)
            density, out_u, out_e = moments(after, args[1].volume, args[2], args[3], args[4], nb)
            row = {
                "remap": stage, "sequence": seq, "k": k, "x_m": float(mesh_b.x[k]),
                "density_before": nb, "interpolant_has_negative": bool(np.any(before < 0)),
                "target_vx": float(args[5]), "target_energy": float(args[6]),
                "independent_vx": float(expected_u[k]), "independent_energy": float(expected_e[k]),
                "target_vx_difference": float(args[5] - expected_u[k]),
                "target_energy_difference": float(args[6] - expected_e[k]),
                "normalized_target_vx": u, "normalized_target_energy": e,
                "energy_lower": bounds[0] if bounds else None,
                "energy_upper": bounds[1] if bounds else None,
                "feasible": is_feasible, "density_ratio_after": density,
                "velocity_residual_after": out_u - u, "energy_residual_after": out_e - e,
                "negative_count_after": int(np.count_nonzero(after < 0)),
                "minimum_after": float(np.min(after)),
                "peak_after": float(np.max(np.abs(after))), "scale": float(result[1]),
            }
            if stage in ("fH2A", "fSHA"):
                for energy in CANDIDATE_BINS_EV:
                    cvr, cvx = inserted_grid(args[2], args[3], mesh_b.Tnorm, energy)
                    row[f"feasible_insert_{energy:g}eV"] = feasible(cvr, cvx, u, e)
            else:
                for energy in CANDIDATE_BINS_EV:
                    row[f"feasible_insert_{energy:g}eV"] = ""
            self.remap_rows.append(row)
            if np.any(after < 0):
                category = f"{stage}_{'feasible' if is_feasible else 'infeasible'}"
                self.capture(category, before, after, args, nb)
            return result

        def shifted_comp(*args, **kwargs):
            frame = inspect.currentframe().f_back
            parent = frame.f_back
            group = f"{Path(parent.f_code.co_filename).name}:{parent.f_code.co_name}"
            before = args[0].copy()
            result = original_shift_comp(*args, **kwargs)
            after = result[0]
            u = float(args[5] / args[4])
            e = float(args[6] / args[4] ** 2)
            good = feasible(args[2], args[3], u, e)
            peak = float(np.max(np.abs(after)))
            negative = float(np.min(after)) < -1e-8 * peak if peak else False
            density, out_u, out_e = moments(after, args[1].volume, args[2], args[3], args[4], 1)
            info = self.shifted.setdefault(group, {
                "caller": group, "calls": 0, "feasible": 0, "infeasible": 0,
                "substantial_negative": 0, "feasible_negative": 0, "infeasible_negative": 0,
                "maximum_density_residual": 0.0, "maximum_velocity_residual": 0.0,
                "maximum_energy_residual": 0.0,
            })
            info["calls"] += 1
            info["feasible" if good else "infeasible"] += 1
            if negative:
                info["substantial_negative"] += 1
                info["feasible_negative" if good else "infeasible_negative"] += 1
                safe = group.replace(":", "_").replace(".", "_")
                self.capture(f"shifted_{safe}_{'feasible' if good else 'infeasible'}",
                             before, after, args, 1)
            info["maximum_density_residual"] = max(info["maximum_density_residual"], abs(density - 1))
            info["maximum_velocity_residual"] = max(info["maximum_velocity_residual"], abs(out_u - u))
            info["maximum_energy_residual"] = max(info["maximum_energy_residual"], abs(out_e - e))
            return result

        kn1d.interp_fvrvxx = remap
        interp.compensate_distribution = interp_comp
        shifted.compensate_distribution = shifted_comp

    def save(self):
        if self.remap_rows:
            with (self.output / "remap_feasibility.csv").open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=self.remap_rows[0].keys())
                writer.writeheader()
                writer.writerows(self.remap_rows)
        (self.output / "shifted_feasibility.json").write_text(
            json.dumps(list(self.shifted.values()), indent=2), encoding="utf-8")
