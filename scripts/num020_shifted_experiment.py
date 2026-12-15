"""Process-local shifted-Maxwellian projection experiment, never a production patch."""

import json
import time

import numpy as np

from scripts.num020_projection_study import project_positive


class ShiftedProjectionExperiment:
    def __init__(self, path):
        self.path = path
        self.stats = {"calls": 0, "roundoff_negative_unmodified": 0, "projected": 0,
                      "bfgs_polished": 0, "projection_seconds": 0.0,
                      "maximum_moment_residual": 0.0, "failure": None}

    def install(self, module):
        original = module.compensate_distribution

        def experiment(f, vdiff, vr, vx, vth, target_vx, target_energy, nb=1, assume_pos=True):
            output, s = original(f, vdiff, vr, vx, vth, target_vx, target_energy,
                                 nb=nb, assume_pos=assume_pos)
            self.stats["calls"] += 1
            minimum = float(np.min(output))
            peak = float(np.max(np.abs(output)))
            if minimum >= 0 or np.array_equal(output, f):
                return output, s
            if minimum >= -1e-12 * peak:
                self.stats["roundoff_negative_unmodified"] += 1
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
