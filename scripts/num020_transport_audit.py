"""Audit both velocity directions of the existing transport positivity condition."""

import csv

import numpy as np


def transport_metrics(x, vx, alpha):
    """Return full-condition and upwind attenuation statistics on one grid."""
    dx = np.diff(x)[None, None, :]
    speed = np.abs(vx)[None, :, None]
    if np.any(speed == 0) or not np.all(np.isfinite(alpha)) or np.any(alpha < 0):
        raise ValueError("Transport audit requires nonzero velocities and finite nonnegative loss")
    left = dx * alpha[:, :, :-1] / (2 * speed)
    right = dx * alpha[:, :, 1:] / (2 * speed)
    positive = vx > 0
    negative = vx < 0
    upper = np.maximum(left, right)
    attenuation = np.where(positive[None, :, None],
                           (1 - left) / (1 + right),
                           (1 - right) / (1 + left))
    return {
        "max_ratio_positive": float(np.max(upper[:, positive, :])),
        "max_ratio_negative": float(np.max(upper[:, negative, :])),
        "violations_positive": int(np.count_nonzero(upper[:, positive, :] > 1)),
        "violations_negative": int(np.count_nonzero(upper[:, negative, :] > 1)),
        "negative_attenuation_positive": int(np.count_nonzero(attenuation[:, positive, :] < 0)),
        "negative_attenuation_negative": int(np.count_nonzero(attenuation[:, negative, :] < 0)),
        "minimum_attenuation": float(np.min(attenuation)),
        "max_alpha_normalized": float(np.max(alpha)),
    }


class TransportAudit:
    def __init__(self, path):
        self.path = path
        self.rows = []

    def observe(self, species, solver, alpha):
        self.rows.append({"species": species, "call": len(self.rows) + 1,
                          **transport_metrics(solver.mesh.x, solver.mesh.vx, alpha)})

    def save(self):
        if self.rows:
            with self.path.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=self.rows[0].keys())
                writer.writeheader()
                writer.writerows(self.rows)
