"""Energy-content diagnostics for fixed atomic velocity grids."""

from __future__ import annotations

import numpy as np


def distribution_energy_weights(distribution, vr, vx, vdiff, tnorm):
    """Return atomic-reference energy and positive distribution weights.

    Both KN1DPy velocity grids use the atomic isotope reference mass, so
    ``E0 = Tnorm * (vr**2 + vx**2)`` in normalized velocity coordinates.
    """
    distribution = np.asarray(distribution, dtype=float)
    vr = np.asarray(vr, dtype=float)
    vx = np.asarray(vx, dtype=float)
    if distribution.shape != (vr.size, vx.size):
        raise ValueError("Distribution shape must match velocity axes")
    tnorm = float(tnorm)
    if not np.isfinite(tnorm) or tnorm <= 0.0:
        raise ValueError("Tnorm must be finite and positive")
    energy = tnorm * (vr[:, None] ** 2 + vx[None, :] ** 2)
    volume = vdiff.dvr_vol[:, None] * vdiff.dvx[None, :]
    finite_distribution = np.where(np.isfinite(distribution), distribution, 0.0)
    weights = np.maximum(finite_distribution, 0.0) * volume
    return energy, weights


def _weighted_quantile(values, weights, quantile):
    values = np.asarray(values, dtype=float).ravel()
    weights = np.asarray(weights, dtype=float).ravel()
    order = np.argsort(values)
    cumulative = np.cumsum(weights[order])
    if cumulative.size == 0 or cumulative[-1] <= 0.0:
        return float("nan")
    index = np.searchsorted(cumulative, quantile * cumulative[-1], side="left")
    return float(values[order[min(index, order.size - 1)]])


def select_targeted_energy_nodes(energy, weights):
    """Choose q10, logarithmic peak, q75, and q90 energy nodes."""
    energy = np.asarray(energy, dtype=float)
    weights = np.asarray(weights, dtype=float)
    if energy.shape != weights.shape:
        raise ValueError("Energy and weight arrays must have identical shapes")
    positive_energy = energy[energy > 0.0]
    total = float(np.sum(weights))
    if positive_energy.size == 0 or total <= 0.0:
        raise ValueError("Distribution has no positive velocity-space content")
    edges = np.geomspace(
        max(float(np.min(positive_energy)) * 0.5, 1e-9),
        float(np.max(energy)),
        128,
    )
    histogram, _ = np.histogram(energy, bins=edges, weights=weights)
    peak = float(np.sqrt(edges[np.argmax(histogram)] * edges[np.argmax(histogram) + 1]))
    q10 = _weighted_quantile(energy, weights, 0.10)
    q75 = _weighted_quantile(energy, weights, 0.75)
    q90 = _weighted_quantile(energy, weights, 0.90)
    nodes = np.unique(np.array([q10, peak, q75, q90], dtype=float))
    return nodes, {
        "energy_peak_log_bin_eV": peak,
        "energy_q10_eV": q10,
        "energy_q75_eV": q75,
        "energy_q90_eV": q90,
        "energy_width_q90_minus_q10_eV": q90 - q10,
    }


def assess_distribution_energy_resolution(
    distribution, vr, vx, vdiff, tnorm, selected_nodes
):
    """Measure molecular energy-content landmarks against fixed E0 nodes."""
    energy, weights = distribution_energy_weights(
        distribution, vr, vx, vdiff, tnorm
    )
    try:
        nodes, landmarks = select_targeted_energy_nodes(energy, weights)
    except ValueError:
        landmarks = {
            "energy_peak_log_bin_eV": float("nan"),
            "energy_q10_eV": float("nan"),
            "energy_q75_eV": float("nan"),
            "energy_q90_eV": float("nan"),
            "energy_width_q90_minus_q10_eV": float("nan"),
        }
        nodes = np.asarray(selected_nodes, dtype=float)
        return {
            **landmarks,
            "positive_energy_weight": float(np.sum(weights)),
            "selected_node_count": int(nodes.size),
            "selected_nodes_in_q10_q90": 0,
            "nearest_log_distance_to_peak": float("nan"),
            "nearest_log_distance_to_quantiles": float("nan"),
        }

    selected_nodes = np.asarray(selected_nodes, dtype=float)
    selected_nodes = selected_nodes[np.isfinite(selected_nodes) & (selected_nodes > 0.0)]
    if selected_nodes.size:
        nearest_peak = float(np.min(np.abs(np.log(selected_nodes / landmarks["energy_peak_log_bin_eV"]))))
        quantiles = np.array([
            landmarks["energy_q10_eV"],
            landmarks["energy_q75_eV"],
            landmarks["energy_q90_eV"],
        ])
        nearest_quantiles = float(np.max(np.min(
            np.abs(np.log(selected_nodes[None, :] / quantiles[:, None])), axis=1
        )))
        in_range = int(np.count_nonzero(
            (selected_nodes >= landmarks["energy_q10_eV"])
            & (selected_nodes <= landmarks["energy_q90_eV"])
        ))
    else:
        nearest_peak = float("nan")
        nearest_quantiles = float("nan")
        in_range = 0
    return {
        **landmarks,
        "positive_energy_weight": float(np.sum(weights)),
        "selected_node_count": int(selected_nodes.size),
        "selected_nodes_in_q10_q90": in_range,
        "nearest_log_distance_to_peak": nearest_peak,
        "nearest_log_distance_to_quantiles": nearest_quantiles,
    }
