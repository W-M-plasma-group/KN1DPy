"""Process-local shifted-Maxwellian projection experiment, never a production patch."""

import csv
import hashlib
import inspect
import json
from pathlib import Path
import time

import numpy as np

from scripts.num020_projection_study import project_positive


class ShiftedProjectionExperiment:
    def __init__(self, path):
        self.path = path
        self.stats = {"calls": 0, "roundoff_negative_unmodified": 0, "projected": 0,
                      "bfgs_polished": 0, "projection_seconds": 0.0,
                      "production_seconds": 0.0, "maximum_moment_residual": 0.0,
                      "negative_noop": 0, "failure": None,
                      "projection_source_sha256": hashlib.sha256(
                          Path(inspect.getfile(project_positive)).read_bytes()).hexdigest()}
        self.small_negatives = []
        self.worst_small = None

    def install(self, module):
        original = module.compensate_distribution

        def experiment(f, vdiff, vr, vx, vth, target_vx, target_energy, nb=1, assume_pos=True):
            start = time.perf_counter()
            output, s = original(f, vdiff, vr, vx, vth, target_vx, target_energy,
                                 nb=nb, assume_pos=assume_pos)
            self.stats["production_seconds"] += time.perf_counter() - start
            self.stats["calls"] += 1
            minimum = float(np.min(output))
            peak = float(np.max(np.abs(output)))
            if minimum >= 0:
                return output, s
            if np.array_equal(output, f):
                self.stats["negative_noop"] += 1
                return output, s
            if minimum >= -1e-12 * peak:
                self.stats["roundoff_negative_unmodified"] += 1
                p = output * vdiff.volume / nb
                neg = np.minimum(p, 0)
                vel = np.broadcast_to(vx, f.shape)
                energy = vr[:, None]**2 + vx**2
                creator = inspect.currentframe().f_back
                caller = creator.f_back
                obj = caller.f_locals.get("self")
                row = {
                    "caller": caller.f_code.co_name,
                    "species_class": type(obj).__name__ if obj is not None else "",
                    "spatial_index": int(creator.f_locals["k"]),
                    "minimum_over_peak": minimum / peak,
                    "negative_cells": int(np.count_nonzero(output < 0)),
                    "negative_cell_fraction": float(np.count_nonzero(output < 0) / output.size),
                    "negative_particle_weight": float(-np.sum(neg)),
                    "negative_fraction_abs_particle_weight": float(-np.sum(neg) / np.sum(np.abs(p))),
                    "negative_momentum": float(np.sum(neg * vel)),
                    "negative_energy": float(-np.sum(neg * energy)),
                    "negative_fraction_abs_energy_weight": float(
                        -np.sum(neg * energy) / np.sum(np.abs(p * energy))),
                }
                self.small_negatives.append(row)
                if self.worst_small is None or row["negative_particle_weight"] > self.worst_small[0]:
                    self.worst_small = (row["negative_particle_weight"], {
                        "before": f.copy(), "after": output.copy(), "vr": vr.copy(), "vx": vx.copy(),
                        "volume": vdiff.volume.copy(), "vth": vth, "nb": nb,
                        "target_vx": target_vx, "target_energy": target_energy,
                    })
                return output, s
            p0 = (f * vdiff.volume / nb).ravel()
            u, e = target_vx / vth, target_energy / vth**2
            started = time.perf_counter()
            status, p, _ = project_positive(p0, vr, vx, u, e)
            self.stats["projection_seconds"] += time.perf_counter() - started
            if p is None:
                self.stats["failure"] = status
                raise RuntimeError(f"Shifted projection target {status}; no result substituted")
            vel = np.broadcast_to(vx, f.shape).ravel()
            energy = (vr[:, None]**2 + vx**2).ravel()
            residual = max(abs(p.sum() - 1), abs(p @ vel - u), abs(p @ energy - e))
            self.stats["maximum_moment_residual"] = max(self.stats["maximum_moment_residual"], float(residual))
            self.stats["projected"] += 1
            self.stats["bfgs_polished"] += int(status == "optimal_bfgs_polish")
            return (nb * p.reshape(f.shape) / vdiff.volume), s

        module.compensate_distribution = experiment

    def save(self):
        self.path.write_text(json.dumps(self.stats, indent=2), encoding="utf-8")
        if self.small_negatives:
            with self.path.with_name("small_negative_slices.csv").open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=self.small_negatives[0].keys())
                writer.writeheader()
                writer.writerows(self.small_negatives)
        if self.worst_small is not None:
            np.savez_compressed(self.path.with_name("worst_small_negative.npz"), **self.worst_small[1])


class RemapProjectionExperiment:
    """Apply the same selective prototype to remapping, in this process only."""

    def __init__(self, path, project_small=False):
        self.path = path
        self.project_small = project_small
        self.stats = {"calls": 0, "projected": 0, "negative_noop": 0,
                      "small_negative_unmodified": 0, "small_negative_projected": 0,
                      "project_small": project_small, "projection_seconds": 0.0,
                      "maximum_moment_residual": 0.0, "failure": None,
                      "projection_source_sha256": hashlib.sha256(
                          Path(inspect.getfile(project_positive)).read_bytes()).hexdigest()}

    def install(self, module):
        original = module.compensate_distribution

        def experiment(f, vdiff, vr, vx, vth, target_vx, target_energy, nb=1, assume_pos=True):
            output, s = original(f, vdiff, vr, vx, vth, target_vx, target_energy,
                                 nb=nb, assume_pos=assume_pos)
            self.stats["calls"] += 1
            minimum = float(np.min(output))
            peak = float(np.max(np.abs(output)))
            if minimum >= 0:
                return output, s
            if np.array_equal(output, f):
                self.stats["negative_noop"] += 1
                return output, s
            small = minimum >= -1e-12 * peak
            if small and not self.project_small:
                self.stats["small_negative_unmodified"] += 1
                return output, s
            p0 = (f * vdiff.volume / nb).ravel()
            u, e = target_vx / vth, target_energy / vth**2
            started = time.perf_counter()
            status, p, _ = project_positive(p0, vr, vx, u, e)
            self.stats["projection_seconds"] += time.perf_counter() - started
            if p is None:
                self.stats["failure"] = status
                raise RuntimeError(f"Remap projection target {status}; no result substituted")
            vel = np.broadcast_to(vx, f.shape).ravel()
            energy = (vr[:, None]**2 + vx**2).ravel()
            residual = max(abs(p.sum() - 1), abs(p @ vel - u), abs(p @ energy - e))
            self.stats["maximum_moment_residual"] = max(self.stats["maximum_moment_residual"], float(residual))
            self.stats["projected"] += 1
            self.stats["small_negative_projected"] += int(small)
            return nb * p.reshape(f.shape) / vdiff.volume, 1.0

        module.compensate_distribution = experiment

    def save(self):
        self.path.write_text(json.dumps(self.stats, indent=2), encoding="utf-8")
