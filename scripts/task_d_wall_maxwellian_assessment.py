"""Offline Task D assessment of the molecular wall Maxwellian and normalization."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm
from scipy.special import erf

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from KN1DPy.common import constants as CONST
from KN1DPy.create_shifted_maxwellian import create_shifted_maxwellian
from KN1DPy.distribution_integration import (
    integrate_distribution_moments,
    normalize_incoming_boundary,
    total_kinetic_energy_flux,
)
from KN1DPy.distribution_integration import PCHIPDistribution
from KN1DPy.make_dvr_dvx import VSpace_Differentials


FROZEN_ROOT = ROOT / "Results" / "step3c2_boundary_activation_final"
DEFAULT_OUTPUT = ROOT / "Results" / "taskD_wall_maxwellian_assessment"
MOMENTS = (
    "density",
    "axial_flux",
    "radial_second",
    "axial_second",
    "axial_second_centered",
    "total_random_energy",
    "axial_energy_flux",
)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _jsonable(value):
    if isinstance(value, dict):
        return {key: _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, (np.ndarray,)):
        return value.tolist()
    if isinstance(value, Path):
        return str(value)
    return value


def _load_device(device: str) -> dict:
    device_dir = FROZEN_ROOT / device
    center_dir = device_dir / "center"
    pchip_dir = device_dir / "pchip"
    center_input_path = center_dir / "raw" / "KN1D_input.npz"
    pchip_input_path = pchip_dir / "raw" / "KN1D_input.npz"
    center_grid_path = center_dir / "H2_grid.npz"
    pchip_grid_path = pchip_dir / "H2_grid.npz"
    with np.load(center_input_path) as saved:
        input_data = {key: np.array(saved[key]) for key in saved.files}
    with np.load(pchip_input_path) as saved:
        pchip_input_data = {key: np.array(saved[key]) for key in saved.files}
    with np.load(center_grid_path) as saved:
        grid_data = {key: np.array(saved[key]) for key in saved.files}
    with np.load(pchip_grid_path) as saved:
        pchip_grid_data = {key: np.array(saved[key]) for key in saved.files}

    for key in ("vrM", "vxM", "TnormM", "GaugeH2", "mu"):
        if not np.array_equal(input_data[key], pchip_input_data[key]):
            raise ValueError(f"{device}: center/PCHIP saved input differs for {key}")
    for key in ("vr", "vx"):
        if not np.array_equal(grid_data[key], pchip_grid_data[key]):
            raise ValueError(f"{device}: center/PCHIP saved grid differs for {key}")

    vr = np.asarray(input_data["vrM"], dtype=float)
    vx = np.asarray(input_data["vxM"], dtype=float)
    if not np.array_equal(vr, grid_data["vr"]) or not np.array_equal(vx, grid_data["vx"]):
        raise ValueError(f"{device}: saved input and H2 grid nodes differ")
    mu = int(np.asarray(input_data["mu"]).reshape(-1)[0])
    tnorm = float(np.asarray(input_data["TnormM"]).reshape(-1)[0])
    gauge = float(np.asarray(input_data["GaugeH2"]).reshape(-1)[0])
    vdiff = VSpace_Differentials(vr, vx)
    vth = math.sqrt(2.0 * CONST.Q * tnorm / (mu * CONST.H_MASS))
    molecule_mass = 2.0 * mu * CONST.H_MASS
    density = 3.537e19 * gauge
    mean_speed = math.sqrt(
        8.0 * CONST.TWALL * CONST.Q / (math.pi * molecule_mass)
    )
    target_flux = 0.25 * density * mean_speed
    positive = np.flatnonzero(vx > 0.0)
    incoming_left = float(vdiff.vx_left_bound[positive[0]])
    center_matches_halfspace = math.isclose(
        incoming_left, 0.0, rel_tol=0.0, abs_tol=32.0 * np.finfo(float).eps
    )
    if not center_matches_halfspace:
        raise ValueError(
            f"{device}: positive-cell center domain does not begin at zero "
            f"(face={incoming_left:.17g}); stop rather than equate it with a half-space"
        )

    metadata_paths = (
        center_dir / "metadata.json",
        pchip_dir / "metadata.json",
    )
    metadata = [json.loads(path.read_text(encoding="utf-8")) for path in metadata_paths]
    source_paths = {
        "create_shifted_maxwellian.py": ROOT / "KN1DPy" / "create_shifted_maxwellian.py",
        "distribution_integration.py": ROOT / "KN1DPy" / "distribution_integration.py",
        "make_dvr_dvx.py": ROOT / "KN1DPy" / "make_dvr_dvx.py",
        "constants.py": ROOT / "KN1DPy" / "common" / "constants.py",
    }
    source_hashes = {name: _sha256(path) for name, path in source_paths.items()}
    input_hashes = {
        "center": _sha256(center_input_path),
        "pchip": _sha256(pchip_input_path),
    }
    metadata_input_hashes = {
        "center": metadata[0].get("input_sha256"),
        "pchip": metadata[1].get("input_sha256"),
    }
    saved_maxwellian_hash = metadata[0].get("source_sha256", {}).get(
        "create_shifted_maxwellian.py"
    )
    if source_hashes["create_shifted_maxwellian.py"] != saved_maxwellian_hash:
        raise ValueError(
            f"{device}: current production Maxwellian source does not match frozen metadata"
        )
    return {
        "device": device,
        "vr": vr,
        "vx": vx,
        "vdiff": vdiff,
        "mu": mu,
        "tnorm": tnorm,
        "gauge": gauge,
        "vth": vth,
        "mass": molecule_mass,
        "density": density,
        "target_flux": target_flux,
        "mean_speed": mean_speed,
        "incoming_left": incoming_left,
        "incoming_right": float(vdiff.vx_right_bound[-1]),
        "radial_right": float(vdiff.vr_right_bound[-1]),
        "positive": vx > 0.0,
        "metadata": metadata,
        "source_hashes": source_hashes,
        "saved_source_hashes": metadata[0].get("source_sha256", {}),
        "input_path": center_input_path,
        "grid_path": center_grid_path,
        "input_sha256": _sha256(center_input_path),
        "input_hashes": input_hashes,
        "metadata_input_hashes": metadata_input_hashes,
        "grid_sha256": _sha256(center_grid_path),
        "source_checkpoint": metadata[0].get("checkpoint"),
    }


def _exp_boundary(value: float, parameter: float) -> float:
    if math.isinf(value):
        return 0.0
    return math.exp(-parameter * value * value)


def _gaussian_power_integral(power: int, lower: float, upper: float, parameter: float) -> float:
    if power == 0:
        return (
            math.sqrt(math.pi) / (2.0 * math.sqrt(parameter))
            * (erf(math.sqrt(parameter) * upper) - erf(math.sqrt(parameter) * lower))
        )
    if power == 1:
        return (
            _exp_boundary(lower, parameter) - _exp_boundary(upper, parameter)
        ) / (2.0 * parameter)
    lower_term = 0.0 if math.isinf(lower) else lower ** (power - 1) * _exp_boundary(lower, parameter)
    upper_term = 0.0 if math.isinf(upper) else upper ** (power - 1) * _exp_boundary(upper, parameter)
    return (
        (lower_term - upper_term) / (2.0 * parameter)
        + (power - 1) / (2.0 * parameter)
        * _gaussian_power_integral(power - 2, lower, upper, parameter)
    )


def _radial_integral(second_power: int, outer_face: float, parameter: float) -> float:
    if math.isinf(outer_face):
        return math.pi / parameter ** (second_power + 1)
    upper = outer_face * outer_face
    tail = math.exp(-parameter * upper)
    if second_power == 0:
        integral = (1.0 - tail) / parameter
    elif second_power == 1:
        integral = (1.0 - (1.0 + parameter * upper) * tail) / parameter**2
    else:
        raise ValueError("Only density and radial-second integrals are needed")
    return math.pi * integral


def _analytic_raw(
    density: float,
    parameter: float,
    radial_face: float,
    axial_left: float,
    axial_right: float,
) -> dict[str, float]:
    """Analytic Maxwellian moments in normalized velocity coordinates."""
    factor = density * (parameter / math.pi) ** 1.5
    r0 = _radial_integral(0, radial_face, parameter)
    r1 = _radial_integral(1, radial_face, parameter)
    x = {
        power: _gaussian_power_integral(power, axial_left, axial_right, parameter)
        for power in range(4)
    }
    n = factor * r0 * x[0]
    first = factor * r0 * x[1]
    mean = first / n
    axial_centered = factor * r0 * (x[2] - 2.0 * mean * x[1] + mean**2 * x[0])
    radial_second = factor * r1 * x[0]
    axial_energy = factor * (
        r1 * (x[1] - mean * x[0])
        + r0 * (
            x[3]
            - 3.0 * mean * x[2]
            + 3.0 * mean**2 * x[1]
            - mean**3 * x[0]
        )
    )
    return {
        "density": n,
        "axial_flux": first,
        "radial_second": radial_second,
        "axial_second": factor * r0 * x[2],
        "axial_second_centered": axial_centered,
        "total_random_energy": radial_second + axial_centered,
        "axial_energy_flux": axial_energy,
    }


def _analytic_direct_energy_flux(
    density: float,
    parameter: float,
    radial_face: float,
    axial_left: float,
    axial_right: float,
    state: dict,
) -> float:
    factor = density * (parameter / math.pi) ** 1.5
    r0 = _radial_integral(0, radial_face, parameter)
    r1 = _radial_integral(1, radial_face, parameter)
    x1 = _gaussian_power_integral(1, axial_left, axial_right, parameter)
    x3 = _gaussian_power_integral(3, axial_left, axial_right, parameter)
    return (
        0.5
        * state["mass"]
        * state["vth"]**3
        * factor
        * (r1 * x1 + r0 * x3)
    )


def _numerical_raw(
    distribution: np.ndarray,
    state: dict,
    method: str,
    incoming_domain: str | None,
) -> dict[str, float]:
    kwargs = {}
    if incoming_domain == "center":
        kwargs["axial_indices"] = state["positive"]
    elif incoming_domain == "physical":
        kwargs["axial_limits"] = (0.0, state["incoming_right"])
    result = integrate_distribution_moments(
        distribution,
        state["vr"],
        state["vx"],
        MOMENTS,
        vdiff=state["vdiff"],
        method=method,
        reference_velocity=None,
        **kwargs,
    )
    return {name: float(result[name]) for name in MOMENTS}


def _segment_gauss(breaks: np.ndarray, order: int) -> tuple[np.ndarray, np.ndarray]:
    reference_nodes, reference_weights = np.polynomial.legendre.leggauss(order)
    points = []
    weights = []
    for lower, upper in zip(breaks[:-1], breaks[1:]):
        if upper <= lower:
            continue
        points.append(
            (lower + upper) / 2.0
            + (upper - lower) / 2.0 * reference_nodes
        )
        weights.append((upper - lower) / 2.0 * reference_weights)
    return np.concatenate(points), np.concatenate(weights)


def _independent_pchip_raw(
    distribution: np.ndarray, state: dict, order: int = 12
) -> dict[str, float]:
    """Integrate the production PCHIP reconstruction with a separate high-order rule."""
    vr, vx, vdiff = state["vr"], state["vx"], state["vdiff"]
    x_breaks = np.concatenate((
        [0.0],
        vx[(vx > 0.0) & (vx < state["incoming_right"])],
        [state["incoming_right"]],
    ))
    r_breaks = np.concatenate(([0.0], vr, [state["radial_right"]]))
    x_points, x_weights = _segment_gauss(x_breaks, order)
    r_points, r_weights = _segment_gauss(r_breaks, order)

    reconstruction = PCHIPDistribution(distribution, vr, vx, vdiff)
    reconstruction.x_points = x_points
    reconstruction.x_weights = x_weights
    reconstruction._setup_radial()

    values = np.empty((r_points.size, x_points.size), dtype=float)
    origin_a, origin_c = reconstruction.origin_coeff
    outer_a, outer_b, outer_c = reconstruction.outer_coeff
    origin = r_points < vr[0]
    interior = (r_points >= vr[0]) & (r_points <= vr[-1])
    outer = r_points > vr[-1]
    if np.any(origin):
        values[origin, :] = (
            origin_a[None, :] + r_points[origin, None] ** 2 * origin_c[None, :]
        )
    if np.any(interior):
        values[interior, :] = reconstruction.radial_spline(r_points[interior])
    if np.any(outer):
        values[outer, :] = (
            outer_a[None, :]
            + r_points[outer, None] * outer_b[None, :]
            + r_points[outer, None] ** 2 * outer_c[None, :]
        )

    measure = (
        2.0
        * math.pi
        * r_points[:, None]
        * r_weights[:, None]
        * x_weights[None, :]
    )
    density = float(np.sum(measure * values))
    axial_flux = float(np.sum(measure * values * x_points[None, :]))
    radial_second = float(
        np.sum(measure * values * r_points[:, None] ** 2)
    )
    axial_second = float(
        np.sum(measure * values * x_points[None, :] ** 2)
    )
    mean = axial_flux / density
    centered_x = x_points - mean
    axial_second_centered = float(
        np.sum(measure * values * centered_x[None, :] ** 2)
    )
    total_random_energy = radial_second + axial_second_centered
    axial_energy_flux = float(
        np.sum(
            measure
            * values
            * (
                r_points[:, None] ** 2
                + centered_x[None, :] ** 2
            )
            * centered_x[None, :]
        )
    )
    return {
        "density": density,
        "axial_flux": axial_flux,
        "radial_second": radial_second,
        "axial_second": axial_second,
        "axial_second_centered": axial_second_centered,
        "total_random_energy": total_random_energy,
        "axial_energy_flux": axial_energy_flux,
    }


def _physical_metrics(raw: dict[str, float], state: dict) -> dict[str, float]:
    density = raw["density"]
    vth = state["vth"]
    mass = state["mass"]
    mean_vx = vth * raw["axial_flux"] / density
    t_parallel = (
        mass * vth**2 * raw["axial_second_centered"] / (CONST.Q * density)
    )
    t_perpendicular = (
        mass * vth**2 * raw["radial_second"] / (2.0 * CONST.Q * density)
    )
    t_scalar = (t_parallel + 2.0 * t_perpendicular) / 3.0
    pressure_ev_density = (
        mass * vth**2 * raw["total_random_energy"] / (3.0 * CONST.Q)
    )
    pi_xx_ev_density = (
        mass * vth**2 * raw["axial_second_centered"] / CONST.Q
        - pressure_ev_density
    )
    conductive_heat_flux = 0.5 * mass * vth**3 * raw["axial_energy_flux"]
    energy_flux = float(
        total_kinetic_energy_flux(
            density,
            mass,
            mean_vx,
            pressure_ev_density,
            pi_xx_ev_density,
            conductive_heat_flux,
            q=CONST.Q,
        )
    )
    return {
        "density": density,
        "axial_particle_flux": vth * raw["axial_flux"],
        "mean_axial_velocity": mean_vx,
        "radial_second_moment": vth**2 * raw["radial_second"],
        "axial_second_moment": vth**2 * raw["axial_second"],
        "centered_axial_second_moment": vth**2 * raw["axial_second_centered"],
        "parallel_temperature_eV": t_parallel,
        "perpendicular_temperature_eV": t_perpendicular,
        "scalar_temperature_eV": t_scalar,
        "total_kinetic_energy_flux": energy_flux,
    }


CHARACTERISTIC_SUFFIX = {
    "density": "density",
    "axial_particle_flux": "flux",
    "mean_axial_velocity": "speed",
    "radial_second_moment": "second",
    "axial_second_moment": "second",
    "centered_axial_second_moment": "second",
    "parallel_temperature_eV": "temperature",
    "perpendicular_temperature_eV": "temperature",
    "scalar_temperature_eV": "temperature",
    "total_kinetic_energy_flux": "energy_flux",
}


def _characteristic(metric: str, state: dict) -> float:
    scales = {
        "density": state["density"],
        "flux": state["density"] * state["vth"],
        "speed": state["vth"],
        "second": state["density"] * state["vth"]**2,
        "temperature": CONST.TWALL,
        "energy_flux": state["density"] * CONST.Q * CONST.TWALL * state["vth"],
    }
    return scales[CHARACTERISTIC_SUFFIX[metric]]


def _error_fields(value: float, reference: float, metric: str, state: dict) -> dict:
    difference = value - reference
    scale = _characteristic(metric, state)
    relative = (
        100.0 * difference / reference
        if abs(reference) > 1e-14 * scale
        else None
    )
    return {
        "difference": difference,
        "relative_error_pct": relative,
        "signed_characteristic_error_pct": 100.0 * difference / scale,
        "absolute_characteristic_error_pct": 100.0 * abs(difference) / scale,
    }


def _plot_distribution(state: dict, exact: np.ndarray, compensated: np.ndarray, output: Path) -> None:
    vr, vx, n0 = state["vr"], state["vx"], state["density"]
    exact_unit, comp_unit = exact / n0, compensated / n0
    positive_values = np.concatenate((exact_unit[exact_unit > 0], comp_unit[comp_unit > 0]))
    vmin = max(float(np.min(positive_values)), float(np.max(positive_values)) * 1e-9)
    vmax = float(np.max(positive_values))
    delta = comp_unit - exact_unit
    limit = max(float(np.max(np.abs(delta))), 1e-12)
    near_x = int(np.argmin(np.abs(vx)))
    near_r = int(np.argmin(vr))

    fig, axes = plt.subplots(2, 3, figsize=(15, 8), constrained_layout=True)
    for ax, values, title in (
        (axes[0, 0], exact_unit, "Exact sampled Maxwellian"),
        (axes[0, 1], comp_unit, "Production compensated Maxwellian"),
    ):
        mesh = ax.pcolormesh(
            vx,
            vr,
            np.ma.masked_less_equal(values, 0.0),
            shading="auto",
            norm=LogNorm(vmin=vmin, vmax=vmax),
        )
        ax.set_title(title)
        ax.set_xlabel(r"$v_x/v_{th}$")
        ax.set_ylabel(r"$v_r/v_{th}$")
        fig.colorbar(mesh, ax=ax, label=r"$f/n_0$")
    mesh = axes[0, 2].pcolormesh(
        vx, vr, delta, shading="auto", cmap="coolwarm", vmin=-limit, vmax=limit
    )
    axes[0, 2].set_title("Compensated minus exact, divided by $n_0$")
    axes[0, 2].set_xlabel(r"$v_x/v_{th}$")
    axes[0, 2].set_ylabel(r"$v_r/v_{th}$")
    fig.colorbar(mesh, ax=axes[0, 2], label=r"$\Delta f/n_0$")

    axes[1, 0].plot(vx, exact_unit[near_r, :], label="exact")
    axes[1, 0].plot(vx, comp_unit[near_r, :], "--", label="compensated")
    axes[1, 0].set_title(f"Axial cut at lowest radial node (index {near_r})")
    axes[1, 0].set_xlabel(r"$v_x/v_{th}$")
    axes[1, 0].set_ylabel(r"$f/n_0$")
    axes[1, 0].legend()
    axes[1, 1].plot(vr, exact_unit[:, near_x], label="exact")
    axes[1, 1].plot(vr, comp_unit[:, near_x], "--", label="compensated")
    axes[1, 1].set_title(f"Radial cut at nearest-zero axial node {vx[near_x]:.4g}")
    axes[1, 1].set_xlabel(r"$v_r/v_{th}$")
    axes[1, 1].set_ylabel(r"$f/n_0$")
    axes[1, 1].legend()
    axes[1, 2].axis("off")
    axes[1, 2].text(
        0.02,
        0.95,
        "Cuts retain the full parent distribution.\n"
        f"Lowest radial node: {vr[near_r]:.6g}\n"
        f"Nearest-zero axial node: {vx[near_x]:.6g}\n"
        f"Max |comp-exact|/n0: {np.max(np.abs(delta)):.6g}\n"
        f"Weighted L1 change: {np.sum(np.abs(delta) * state['vdiff'].volume) / np.sum(np.abs(exact_unit) * state['vdiff'].volume):.6g}",
        va="top",
    )
    fig.suptitle(f"{state['device']}: full smooth wall-Maxwellian parent")
    fig.savefig(output, dpi=180)
    plt.close(fig)


def _make_plots(
    output: Path,
    states: list[dict],
    exact_by_device: dict[str, np.ndarray],
    compensated_by_device: dict[str, np.ndarray],
    moment_rows: list[dict],
    compensation_rows: list[dict],
    normalization_rows: list[dict],
    cross_rows: list[dict],
) -> list[str]:
    figures = []
    for state in states:
        device = state["device"]
        filename = f"maxwellian_comparison_{device.lower().replace('-', '_')}.png"
        _plot_distribution(
            state,
            exact_by_device[device],
            compensated_by_device[device],
            output / filename,
        )
        figures.append(filename)

    metrics = [
        "density",
        "axial_particle_flux",
        "radial_second_moment",
        "centered_axial_second_moment",
        "parallel_temperature_eV",
        "perpendicular_temperature_eV",
        "scalar_temperature_eV",
        "total_kinetic_energy_flux",
    ]
    labels = ["n", "Gamma", "radial 2nd", "axial centered 2nd", "T||", "Tperp", "Tscalar", "energy flux"]
    for state in states:
        device = state["device"]
        fig, axes = plt.subplots(1, 2, figsize=(15, 5), constrained_layout=True)
        for ax, domain in zip(axes, ("full", "incoming")):
            subset = [
                row for row in moment_rows
                if row["device"] == device
                and row["distribution"] == "exact_sampled"
                and row["domain"].startswith(domain)
            ]
            methods = ["center", "pchip"]
            positions = np.arange(len(metrics))
            width = 0.36
            for idx, method in enumerate(methods):
                by_metric = {row["quantity"]: row for row in subset if row["method"] == method}
                values = [
                    by_metric[metric]["signed_characteristic_error_pct"]
                    for metric in metrics
                ]
                ax.bar(positions + (idx - 0.5) * width, values, width, label=method)
            ax.axhline(0.0, color="black", linewidth=0.7)
            ax.set_xticks(positions, labels, rotation=35, ha="right")
            ax.set_ylabel("Signed error / characteristic scale (%)")
            ax.set_title(f"{domain.capitalize()} moments vs finite analytic reference")
            ax.legend()
        fig.suptitle(f"{device}: D1 exact-sample integration check")
        filename = f"finite_reference_errors_{device.lower().replace('-', '_')}.png"
        fig.savefig(output / filename, dpi=180)
        plt.close(fig)
        figures.append(filename)

        fig, axes = plt.subplots(1, 2, figsize=(14, 5), constrained_layout=True)
        for ax, domain in zip(axes, ("full", "incoming")):
            subset = [row for row in compensation_rows if row["device"] == device and row["domain"].startswith(domain)]
            positions = np.arange(len(metrics))
            width = 0.36
            for idx, method in enumerate(("center", "pchip")):
                by_metric = {row["quantity"]: row for row in subset if row["method"] == method}
                values = [by_metric[metric]["signed_characteristic_change_pct"] for metric in metrics]
                ax.bar(positions + (idx - 0.5) * width, values, width, label=method)
            ax.axhline(0.0, color="black", linewidth=0.7)
            ax.set_xticks(positions, labels, rotation=35, ha="right")
            ax.set_ylabel("Compensation change / characteristic scale (%)")
            ax.set_title(f"{domain.capitalize()} moments")
            ax.legend()
        fig.suptitle(f"{device}: D2 compensated minus D1 exact-sampled moments")
        filename = f"compensation_moment_changes_{device.lower().replace('-', '_')}.png"
        fig.savefig(output / filename, dpi=180)
        plt.close(fig)
        figures.append(filename)

    fig, axes = plt.subplots(len(states), 2, figsize=(13, 5 * len(states)), squeeze=False, constrained_layout=True)
    for row_index, state in enumerate(states):
        device = state["device"]
        own = [row for row in normalization_rows if row["device"] == device]
        ax = axes[row_index, 0]
        ax.bar(
            [row["method"] for row in own],
            [row["normalization_scale"] / state["density"] for row in own],
        )
        ax.set_ylabel("Applied scale / pressure-derived n0")
        ax.set_title(f"{device}: production boundary scale")
        ax = axes[row_index, 1]
        selected = [row for row in cross_rows if row["device"] == device]
        x = np.arange(len(selected))
        width = 0.35
        ax.bar(
            x - width / 2,
            [100.0 * (row["center_evaluated_flux"] / state["target_flux"] - 1.0) for row in selected],
            width,
            label="center evaluation",
        )
        ax.bar(
            x + width / 2,
            [100.0 * (row["pchip_evaluated_flux"] / state["target_flux"] - 1.0) for row in selected],
            width,
            label="PCHIP smooth-parent evaluation",
        )
        ax.set_xticks(x, [row["normalization_method"] for row in selected])
        ax.set_ylabel("Flux deviation from target (%)")
        ax.set_title(f"{device}: cross-method normalized flux")
        ax.legend()
    filename = "boundary_normalization_and_crossflux.png"
    fig.savefig(output / filename, dpi=180)
    plt.close(fig)
    figures.append(filename)
    return figures


def run(output_dir: Path) -> dict:
    output_dir.mkdir(parents=True, exist_ok=True)
    arrays_dir = output_dir / "arrays"
    arrays_dir.mkdir(exist_ok=True)
    states = [_load_device("C_Mod"), _load_device("MAST_U")]
    exact_by_device = {}
    compensated_by_device = {}
    moment_rows = []
    truncation_rows = []
    compensation_rows = []
    normalization_rows = []
    cross_rows = []
    pchip_validation_rows = []
    metadata_rows = []
    grid_rows = []
    report_lines = [
        "# Task D: Offline molecular wall-Maxwellian assessment",
        "",
        "This analysis uses only frozen Task C inputs/grids and production Maxwellian,",
        "integration, and boundary-normalization functions. It does not call either",
        "coupled solver and does not alter frozen references.",
        "",
        "The exact D1 reference is an unmodified analytic Maxwellian sampled on the",
        "saved normalized-velocity nodes. D2 is the current production",
        "`create_shifted_maxwellian` result, scaled by the same pressure-derived full",
        "density for shape/moment comparisons. D3 calls the accepted normalization",
        "function on the unit-center-density parent used by production initialization.",
        "",
        "## Production parameters",
        "",
    ]

    for state in states:
        device = state["device"]
        vr, vx, vdiff = state["vr"], state["vx"], state["vdiff"]
        n0 = state["density"]
        tnorm = state["tnorm"]
        mu = state["mu"]
        vth = state["vth"]
        mass = state["mass"]
        a = mass * vth**2 / (2.0 * CONST.Q * CONST.TWALL)
        exact = n0 * (a / math.pi) ** 1.5 * np.exp(
            -a * (vr[:, None] ** 2 + vx[None, :] ** 2)
        )
        production_parent_unit = create_shifted_maxwellian(
            vr,
            vx,
            np.array([CONST.TWALL]),
            np.array([0.0]),
            mu,
            2,
            tnorm,
        )[:, :, 0]
        compensated = n0 * production_parent_unit
        exact_by_device[device] = exact
        compensated_by_device[device] = compensated

        center_parent_density = _numerical_raw(
            production_parent_unit, state, "center", None
        )["density"]
        if not math.isclose(center_parent_density, 1.0, rel_tol=2e-12, abs_tol=2e-12):
            raise AssertionError(
                f"{device}: production Maxwellian parent is not center-normalized: "
                f"{center_parent_density:.17g}"
            )

        analytic_full_inf = _analytic_raw(n0, a, math.inf, -math.inf, math.inf)
        analytic_incoming_inf = _analytic_raw(n0, a, math.inf, 0.0, math.inf)
        expected_flux = n0 * math.sqrt(
            CONST.Q * CONST.TWALL / (2.0 * math.pi * mass)
        )
        if not math.isclose(expected_flux, state["target_flux"], rel_tol=2e-15):
            raise AssertionError(f"{device}: pressure boundary flux differs from analytic Maxwellian")
        analytic_half = _physical_metrics(analytic_incoming_inf, state)
        direct_half_energy = _analytic_direct_energy_flux(
            n0, a, math.inf, 0.0, math.inf, state
        )
        if not math.isclose(
            analytic_half["total_kinetic_energy_flux"],
            direct_half_energy,
            rel_tol=2e-13,
        ) or not math.isclose(
            direct_half_energy,
            2.0 * CONST.Q * CONST.TWALL * expected_flux,
            rel_tol=2e-13,
        ):
            raise AssertionError(f"{device}: analytic half-Maxwellian energy flux identity failed")

        domains = {
            "full": (
                float(vdiff.vx_left_bound[0]),
                float(vdiff.vx_right_bound[-1]),
                state["radial_right"],
            ),
            "incoming_center_cells": (
                state["incoming_left"],
                state["incoming_right"],
                state["radial_right"],
            ),
            "incoming_physical_halfspace": (
                0.0,
                state["incoming_right"],
                state["radial_right"],
            ),
        }
        distributions = {
            "exact_sampled": exact,
            "compensated": compensated,
        }
        domain_methods = {
            "full": ("center", "pchip"),
            "incoming_center_cells": ("center",),
            "incoming_physical_halfspace": ("pchip",),
        }
        raw_results = {}
        for distribution_name, distribution in distributions.items():
            for domain, (axial_left, axial_right, radial_face) in domains.items():
                for method in domain_methods[domain]:
                    incoming_arg = None
                    if domain == "incoming_center_cells":
                        incoming_arg = "center"
                    elif domain == "incoming_physical_halfspace":
                        incoming_arg = "physical"
                    raw = _numerical_raw(distribution, state, method, incoming_arg)
                    observed = _physical_metrics(raw, state)
                    key = (distribution_name, method, domain)
                    raw_results[key] = (raw, observed)

                    selected_left = axial_left
                    selected_right = axial_right
                    finite_raw = _analytic_raw(n0, a, radial_face, selected_left, selected_right)
                    finite_observed = _physical_metrics(finite_raw, state)
                    direct_finite_energy = _analytic_direct_energy_flux(
                        n0, a, radial_face, selected_left, selected_right, state
                    )
                    energy_scale = _characteristic(
                        "total_kinetic_energy_flux", state
                    )
                    if not math.isclose(
                        finite_observed["total_kinetic_energy_flux"],
                        direct_finite_energy,
                        rel_tol=2e-12,
                        abs_tol=2e-12 * energy_scale,
                    ):
                        raise AssertionError(
                            f"{device}: finite-domain energy-flux decomposition differs "
                            "from direct analytic integral"
                        )
                    if domain == "full":
                        infinite_raw = analytic_full_inf
                    elif domain == "incoming_physical_halfspace":
                        infinite_raw = analytic_incoming_inf
                    else:
                        infinite_raw = _analytic_raw(
                            n0, a, math.inf, selected_left, math.inf
                        )
                    infinite_observed = _physical_metrics(infinite_raw, state)
                    for quantity, value in observed.items():
                        finite_value = finite_observed[quantity]
                        infinite_value = infinite_observed[quantity]
                        error = _error_fields(value, finite_value, quantity, state)
                        truncation_error = _error_fields(
                            finite_value, infinite_value, quantity, state
                        )
                        moment_rows.append({
                            "device": device,
                            "distribution": distribution_name,
                            "method": method,
                            "domain": domain,
                            "quantity": quantity,
                            "numerical_value": value,
                            "finite_analytic_reference": finite_value,
                            "infinite_analytic_reference": infinite_value,
                            "difference_from_finite": error["difference"],
                            "relative_error_pct": error["relative_error_pct"],
                            "signed_characteristic_error_pct": error["signed_characteristic_error_pct"],
                            "absolute_characteristic_error_pct": error["absolute_characteristic_error_pct"],
                            "finite_minus_infinite": finite_value - infinite_value,
                            "finite_vs_infinite_relative_pct": truncation_error["relative_error_pct"],
                            "finite_vs_infinite_signed_characteristic_pct": truncation_error["signed_characteristic_error_pct"],
                        })
                    if distribution_name == "exact_sampled" and (
                        domain != "full" or method == "center"
                    ):
                        for quantity, finite_value in finite_observed.items():
                            infinite_value = infinite_observed[quantity]
                            err = _error_fields(finite_value, infinite_value, quantity, state)
                            truncation_rows.append({
                                "device": device,
                                "domain": domain,
                                "quantity": quantity,
                                "finite_analytic_value": finite_value,
                                "infinite_analytic_value": infinite_value,
                                "finite_minus_infinite": finite_value - infinite_value,
                                "relative_truncation_pct": err["relative_error_pct"],
                                "signed_characteristic_truncation_pct": err["signed_characteristic_error_pct"],
                            })

        for method, domain in (
            ("center", "full"),
            ("pchip", "full"),
            ("center", "incoming_center_cells"),
            ("pchip", "incoming_physical_halfspace"),
        ):
            exact_observed = raw_results[("exact_sampled", method, domain)][1]
            comp_observed = raw_results[("compensated", method, domain)][1]
            for quantity in exact_observed:
                change = comp_observed[quantity] - exact_observed[quantity]
                compensation_rows.append({
                    "device": device,
                    "method": method,
                    "domain": domain,
                    "quantity": quantity,
                    "exact_sampled_value": exact_observed[quantity],
                    "compensated_value": comp_observed[quantity],
                    "compensated_minus_exact": change,
                    "relative_change_pct": (
                        100.0 * change / exact_observed[quantity]
                        if abs(exact_observed[quantity]) > 1e-14 * _characteristic(quantity, state)
                        else None
                    ),
                    "signed_characteristic_change_pct": (
                        100.0 * change / _characteristic(quantity, state)
                    ),
                })

        positive_parent = np.zeros_like(production_parent_unit)
        positive_parent[:, state["positive"]] = production_parent_unit[:, state["positive"]]
        incoming_fluxes = {}
        incoming_densities = {}
        for method in ("center", "pchip"):
            if method == "center":
                raw_in = _numerical_raw(positive_parent, state, method, "center")
            else:
                raw_in = _numerical_raw(production_parent_unit, state, method, "physical")
            incoming_fluxes[method] = vth * raw_in["axial_flux"]
            incoming_densities[method] = raw_in["density"]
        pchip_order12_original = _independent_pchip_raw(
            production_parent_unit, state
        )
        order12_original_flux = vth * pchip_order12_original["axial_flux"]
        if not math.isclose(
            order12_original_flux,
            incoming_fluxes["pchip"],
            rel_tol=1e-8,
            abs_tol=1e-12,
        ):
            raise AssertionError(
                f"{device}: independent order-12 PCHIP flux differs from production"
            )
        normalized = {}
        for method in ("center", "pchip"):
            result = normalize_incoming_boundary(
                positive_parent,
                vr,
                vx,
                vdiff,
                state["target_flux"],
                method=method,
                full_distribution=production_parent_unit if method == "pchip" else None,
                vth=vth,
            )
            samples, scale, normalized_density, normalized_flux = result
            scaled_parent = production_parent_unit * scale
            if np.any(samples[:, ~state["positive"]] != 0.0):
                raise AssertionError(f"{device}: {method} boundary retained outgoing samples")
            if not np.allclose(
                samples[:, state["positive"]],
                scaled_parent[:, state["positive"]],
                rtol=2e-14,
                atol=0.0,
            ):
                raise AssertionError(
                    f"{device}: {method} incoming samples differ from scaled smooth parent"
                )
            normalized[method] = {
                "samples": samples,
                "scale": scale,
                "density": normalized_density,
                "flux": normalized_flux,
                "scaled_parent": scaled_parent,
            }
            if method == "center":
                own_flux = vth * _numerical_raw(samples, state, "center", "center")["axial_flux"]
            else:
                own_flux = vth * _numerical_raw(
                    scaled_parent, state, "pchip", "physical"
                )["axial_flux"]
            if not math.isclose(
                own_flux, state["target_flux"], rel_tol=3e-13, abs_tol=1e-12
            ):
                raise AssertionError(
                    f"{device}: {method} normalized own-convention flux {own_flux} "
                    f"does not reproduce target {state['target_flux']}"
                )
            own_distribution = samples if method == "center" else scaled_parent
            own_domain = "center" if method == "center" else "physical"
            own_raw = _numerical_raw(own_distribution, state, method, own_domain)
            own_metrics = _physical_metrics(own_raw, state)
            normalization_rows.append({
                "device": device,
                "method": method,
                "prescribed_flux": state["target_flux"],
                "original_incoming_density_unit_parent": incoming_densities[method],
                "original_incoming_flux_unit_parent_m_s_per_unit_density": incoming_fluxes[method],
                "normalization_scale": scale,
                "normalized_incoming_density": normalized_density,
                "normalized_incoming_flux": normalized_flux,
                "independently_evaluated_own_flux": own_flux,
                "normalized_mean_axial_velocity": own_metrics["mean_axial_velocity"],
                "normalized_parallel_temperature_eV": own_metrics["parallel_temperature_eV"],
                "normalized_perpendicular_temperature_eV": own_metrics["perpendicular_temperature_eV"],
                "normalized_scalar_temperature_eV": own_metrics["scalar_temperature_eV"],
                "normalized_total_kinetic_energy_flux": own_metrics["total_kinetic_energy_flux"],
            })

        scale_ratio = normalized["pchip"]["scale"] / normalized["center"]["scale"]
        expected_scale_ratio = incoming_fluxes["center"] / incoming_fluxes["pchip"]
        if not math.isclose(scale_ratio, expected_scale_ratio, rel_tol=3e-13):
            raise AssertionError(f"{device}: center/PCHIP normalization ratio identity failed")
        pchip_order12_normalized = _independent_pchip_raw(
            normalized["pchip"]["scaled_parent"], state
        )
        order12_normalized_flux = vth * pchip_order12_normalized["axial_flux"]
        if not math.isclose(
            order12_normalized_flux,
            state["target_flux"],
            rel_tol=1e-8,
            abs_tol=1e-12,
        ):
            raise AssertionError(
                f"{device}: independent order-12 normalized PCHIP flux misses target"
            )
        pchip_validation_rows.append({
            "device": device,
            "original_pchip_density_production_order4": incoming_densities["pchip"],
            "original_pchip_density_independent_order12": pchip_order12_original["density"],
            "original_pchip_flux_production_order4": incoming_fluxes["pchip"],
            "original_pchip_flux_independent_order12": order12_original_flux,
            "original_flux_order12_relative_difference": (
                order12_original_flux / incoming_fluxes["pchip"] - 1.0
            ),
            "pchip_normalization_scale": normalized["pchip"]["scale"],
            "normalized_pchip_flux_production_order4": normalized["pchip"]["flux"],
            "normalized_pchip_flux_independent_order12": order12_normalized_flux,
            "normalized_flux_order12_relative_difference_from_target": (
                order12_normalized_flux / state["target_flux"] - 1.0
            ),
            "normalized_pchip_density_independent_order12": pchip_order12_normalized["density"],
            "prescribed_flux": state["target_flux"],
        })
        for method in ("center", "pchip"):
            result = normalized[method]
            center_eval = vth * _numerical_raw(
                result["samples"], state, "center", "center"
            )["axial_flux"]
            pchip_eval = vth * _numerical_raw(
                result["scaled_parent"], state, "pchip", "physical"
            )["axial_flux"]
            cross_rows.append({
                "device": device,
                "normalization_method": method,
                "center_evaluated_flux": center_eval,
                "pchip_evaluated_flux": pchip_eval,
                "prescribed_flux": state["target_flux"],
                "center_flux_deviation_pct": 100.0 * (center_eval / state["target_flux"] - 1.0),
                "pchip_flux_deviation_pct": 100.0 * (pchip_eval / state["target_flux"] - 1.0),
                "scale_pchip_over_center": scale_ratio,
                "unscaled_flux_center_over_pchip": expected_scale_ratio,
            })

        delta = production_parent_unit - exact / n0
        weighted_l1 = float(
            np.sum(np.abs(delta) * vdiff.volume)
            / np.sum(np.abs(exact / n0) * vdiff.volume)
        )
        near_x = int(np.argmin(np.abs(vx)))
        near_r = int(np.argmin(vr))
        diagnostics = {
            "device": device,
            "max_abs_compensation_change_over_n0": float(np.max(np.abs(delta))),
            "cell_volume_weighted_l1_change": weighted_l1,
            "nearest_zero_axial_node": float(vx[near_x]),
            "lowest_radial_node": float(vr[near_r]),
            "relative_change_at_lowest_r_nearest_zero_x": float(
                delta[near_r, near_x] / max(abs((exact / n0)[near_r, near_x]), 1e-300)
            ),
            "max_abs_change_over_n0_at_lowest_r": float(np.max(np.abs(delta[near_r, :]))),
            "max_abs_change_over_n0_at_outer_r": float(np.max(np.abs(delta[-1, :]))),
            "max_abs_change_over_n0_at_outer_x_faces": float(
                max(np.max(np.abs(delta[:, 0])), np.max(np.abs(delta[:, -1])))
            ),
            "relative_asymmetry_compensated": float(
                np.max(np.abs(production_parent_unit - production_parent_unit[:, ::-1]))
                / np.max(np.abs(production_parent_unit))
            ),
        }
        _write_csv(output_dir / f"compensation_diagnostics_{device.lower().replace('-', '_')}.csv", [diagnostics])

        metadata_row = {
            "device": device,
            "frozen_checkpoint": state["source_checkpoint"],
            "center_metadata_file": str(FROZEN_ROOT / device / "center" / "metadata.json"),
            "pchip_metadata_file": str(FROZEN_ROOT / device / "pchip" / "metadata.json"),
            "input_file": str(state["input_path"]),
            "input_sha256": state["input_sha256"],
            "metadata_input_sha256": state["metadata_input_hashes"]["center"],
            "input_hash_matches_metadata": (
                state["input_sha256"] == state["metadata_input_hashes"]["center"]
            ),
            "pchip_input_sha256": state["input_hashes"]["pchip"],
            "pchip_metadata_input_sha256": state["metadata_input_hashes"]["pchip"],
            "pchip_input_hash_matches_metadata": (
                state["input_hashes"]["pchip"]
                == state["metadata_input_hashes"]["pchip"]
            ),
            "center_pchip_input_archives_byte_identical": (
                state["input_hashes"]["center"] == state["input_hashes"]["pchip"]
            ),
            "grid_file": str(state["grid_path"]),
            "grid_sha256": state["grid_sha256"],
            "production_create_shifted_maxwellian_sha256": state["source_hashes"]["create_shifted_maxwellian.py"],
            "frozen_create_shifted_maxwellian_sha256": state["saved_source_hashes"]["create_shifted_maxwellian.py"],
            "production_distribution_integration_sha256": state["source_hashes"]["distribution_integration.py"],
            "production_make_dvr_dvx_sha256": state["source_hashes"]["make_dvr_dvx.py"],
            "production_constants_sha256": state["source_hashes"]["constants.py"],
            "GaugeH2_mTorr": state["gauge"],
            "mu": mu,
            "molecule_mass_kg": mass,
            "TnormM_eV": tnorm,
            "Twall_K": 293.0,
            "Twall_eV": CONST.TWALL,
            "vth_m_s": vth,
            "pressure_density_n0_m3": n0,
            "prescribed_incoming_flux_m2_s": state["target_flux"],
            "radial_nodes": len(vr),
            "axial_nodes": len(vx),
            "radial_outer_face_vth": state["radial_right"],
            "axial_left_face_vth": float(vdiff.vx_left_bound[0]),
            "axial_right_face_vth": state["incoming_right"],
            "first_positive_axial_node_vth": float(vx[np.flatnonzero(state["positive"])[0]]),
            "first_positive_cell_left_face_vth": state["incoming_left"],
            "positive_cells_equal_physical_halfspace": True,
            "maxwellian_exponent_parameter_a": a,
            "analytic_infinite_incoming_flux_m2_s": expected_flux,
            "center_parent_density_before_pressure_scaling": center_parent_density,
        }
        metadata_rows.append(metadata_row)
        for i in range(len(vr)):
            grid_rows.append({
                "device": device,
                "velocity_component": "radial",
                "index": i,
                "normalized_center": vr[i],
                "normalized_left_face": vdiff.vr_left_bound[i],
                "normalized_right_face": vdiff.vr_right_bound[i],
                "physical_center_m_s": vr[i] * vth,
                "physical_left_face_m_s": vdiff.vr_left_bound[i] * vth,
                "physical_right_face_m_s": vdiff.vr_right_bound[i] * vth,
            })
        for i in range(len(vx)):
            grid_rows.append({
                "device": device,
                "velocity_component": "axial",
                "index": i,
                "normalized_center": vx[i],
                "normalized_left_face": vdiff.vx_left_bound[i],
                "normalized_right_face": vdiff.vx_right_bound[i],
                "physical_center_m_s": vx[i] * vth,
                "physical_left_face_m_s": vdiff.vx_left_bound[i] * vth,
                "physical_right_face_m_s": vdiff.vx_right_bound[i] * vth,
            })
        np.savez_compressed(
            arrays_dir / f"{device.lower().replace('-', '_')}.npz",
            vr=vr,
            vx=vx,
            vr_left_bound=vdiff.vr_left_bound,
            vr_right_bound=vdiff.vr_right_bound,
            vx_left_bound=vdiff.vx_left_bound,
            vx_right_bound=vdiff.vx_right_bound,
            exact_sampled_full_parent=exact,
            compensated_unit_parent=production_parent_unit,
            compensated_pressure_amplitude_parent=compensated,
            center_normalized_incoming_samples=normalized["center"]["samples"],
            pchip_normalized_incoming_samples=normalized["pchip"]["samples"],
            center_scaled_smooth_parent=normalized["center"]["scaled_parent"],
            pchip_scaled_smooth_parent=normalized["pchip"]["scaled_parent"],
            pchip_order12_normalized_incoming_flux=np.array(order12_normalized_flux),
            positive_velocity_mask=state["positive"],
            vth=np.array(vth),
            pressure_density_n0=np.array(n0),
            prescribed_flux=np.array(state["target_flux"]),
            normalization_scale_center=np.array(normalized["center"]["scale"]),
            normalization_scale_pchip=np.array(normalized["pchip"]["scale"]),
        )

        report_lines.extend([
            f"### {device.replace('_', '-')}",
            "",
            f"- Saved pressure gauge: {state['gauge']:.9g} mTorr; pressure-derived density: {n0:.9g} m^-3.",
            f"- H2 mass: {mass:.9g} kg; wall temperature: 293 K ({CONST.TWALL:.9g} eV); `TnormM={tnorm:.9g}` eV.",
            f"- `vth={vth:.9g}` m/s; target incoming flux: {state['target_flux']:.9g} m^-2 s^-1.",
            f"- Grid: {len(vr)} radial by {len(vx)} axial nodes; physical incoming half-space starts at zero and the positive-cell left face is {state['incoming_left']:.3g} `vth`.",
            f"- Analytic infinite-half-space flux is {expected_flux:.9g} m^-2 s^-1; pressure formula relative difference is {(state['target_flux']/expected_flux-1.0):.3g}.",
            f"- Analytic full-domain reference: density {n0:.9g} m^-3, zero mean/net flux, all directional temperatures {CONST.TWALL:.9g} eV, and zero net kinetic-energy flux.",
            f"- Analytic incoming-half reference: density {n0 / 2.0:.9g} m^-3, flux {analytic_half['axial_particle_flux']:.9g} m^-2 s^-1, mean {analytic_half['mean_axial_velocity']:.9g} m/s, Tparallel/Tperp/Tscalar {analytic_half['parallel_temperature_eV']:.9g}/{analytic_half['perpendicular_temperature_eV']:.9g}/{analytic_half['scalar_temperature_eV']:.9g} eV, energy flux {analytic_half['total_kinetic_energy_flux']:.9g} W/m^2.",
            f"- D2 full-parent center normalization before pressure scaling: {center_parent_density:.12g}.",
            f"- Compensation weighted L1 shape change: {weighted_l1:.6g}; maximum absolute change divided by n0: {diagnostics['max_abs_compensation_change_over_n0']:.6g}.",
            f"- D1 exact-sample incoming flux: center {raw_results[('exact_sampled', 'center', 'incoming_center_cells')][1]['axial_particle_flux']:.9g} ({100.0 * (raw_results[('exact_sampled', 'center', 'incoming_center_cells')][1]['axial_particle_flux'] / expected_flux - 1.0):+.3f}%), PCHIP {raw_results[('exact_sampled', 'pchip', 'incoming_physical_halfspace')][1]['axial_particle_flux']:.9g} ({100.0 * (raw_results[('exact_sampled', 'pchip', 'incoming_physical_halfspace')][1]['axial_particle_flux'] / expected_flux - 1.0):+.3f}%) against the finite analytic half-space reference.",
            f"- D3 scale ratio PCHIP/center: {scale_ratio:.9g}; normalized incoming-density ratio: {normalized['pchip']['density'] / normalized['center']['density']:.9g}. The order-12 independent normalized PCHIP flux is {order12_normalized_flux:.9g} m^-2 s^-1.",
            f"- D3 normalized incoming temperatures (parallel/perpendicular/scalar eV): center {normalization_rows[-2]['normalized_parallel_temperature_eV']:.8g}/{normalization_rows[-2]['normalized_perpendicular_temperature_eV']:.8g}/{normalization_rows[-2]['normalized_scalar_temperature_eV']:.8g}; PCHIP {normalization_rows[-1]['normalized_parallel_temperature_eV']:.8g}/{normalization_rows[-1]['normalized_perpendicular_temperature_eV']:.8g}/{normalization_rows[-1]['normalized_scalar_temperature_eV']:.8g}.",
            f"- Frozen `create_shifted_maxwellian.py` hash matches current production source: {state['source_hashes']['create_shifted_maxwellian.py'] == state['saved_source_hashes']['create_shifted_maxwellian.py']}.",
            f"- Packaged input archive SHA-256 matches `metadata.json`: center {state['input_hashes']['center'] == state['metadata_input_hashes']['center']}, PCHIP {state['input_hashes']['pchip'] == state['metadata_input_hashes']['pchip']}; the packaged center/PCHIP archives are byte-identical: {state['input_hashes']['center'] == state['input_hashes']['pchip']}.",
            "",
        ])

    _write_csv(output_dir / "device_metadata.csv", metadata_rows)
    _write_csv(output_dir / "grid_nodes_and_faces.csv", grid_rows)
    _write_csv(output_dir / "moment_comparison.csv", moment_rows)
    _write_csv(output_dir / "finite_domain_truncation.csv", truncation_rows)
    _write_csv(output_dir / "compensation_moment_changes.csv", compensation_rows)
    _write_csv(output_dir / "boundary_normalization.csv", normalization_rows)
    _write_csv(output_dir / "boundary_cross_method_flux.csv", cross_rows)
    _write_csv(output_dir / "pchip_quadrature_validation.csv", pchip_validation_rows)

    figures = _make_plots(
        output_dir,
        states,
        exact_by_device,
        compensated_by_device,
        moment_rows,
        compensation_rows,
        normalization_rows,
        cross_rows,
    )
    report_lines.extend([
        "## Numerical outputs",
        "",
        "- `moment_comparison.csv`: D1/D2 full and incoming density, flux, mean velocity, second moments, directional/scalar temperatures, and total kinetic energy flux. It includes finite analytic references, infinite analytic references, and scale-aware errors.",
        "- `finite_domain_truncation.csv`: exact Maxwellian finite-domain versus infinite-domain analytical effects.",
        "- `compensation_moment_changes.csv`: D2-minus-D1 changes on identical grids and with identical integration methods.",
        "- `boundary_normalization.csv`: original unit-parent incoming density/flux, production scale, normalized density/flux, mean velocity, directional/scalar temperatures, and total energy flux.",
        "- `boundary_cross_method_flux.csv`: center and PCHIP evaluation of each normalized boundary and the scale-ratio identity.",
        "- `pchip_quadrature_validation.csv`: production four-point PCHIP normalization cross-checked with independent order-12 integration of the same smooth parent reconstruction.",
        "- `compensation_diagnostics_*.csv`: shape changes at low-velocity and outer-grid locations.",
        "- `grid_nodes_and_faces.csv`, `device_metadata.csv`, and `arrays/*.npz`: saved grid/metadata and machine-readable full and normalized arrays.",
        "",
        "Center incoming quadrature uses positive-velocity cells. PCHIP incoming quadrature uses explicit physical limits from zero to the positive outer face. The saved velocity grids have a zero left face for the first positive cell, so these incoming domains coincide here.",
        "",
        "The pressure-derived target is the prescribed physical flux. The center transport flux and the PCHIP smooth-parent flux are evaluated independently; the cross-method table deliberately does not require them to match.",
        "The original incoming flux values in `boundary_normalization.csv` are physical velocity fluxes per unit-center-density input parent (m/s); the applied scale converts that unit parent to the SI prescribed flux and physical density.",
        "",
        "## Figures",
        "",
    ])
    report_lines.extend(f"- `{name}`" for name in figures)
    report_lines.extend([
        "",
        "No Task E coupled kinetic runs were performed. These results assess boundary inputs and numerical integration only; they do not establish whether the previously observed molecular-density change is reproduced in kinetic output.",
        "",
    ])
    (output_dir / "report.md").write_text("\n".join(report_lines), encoding="utf-8")
    (output_dir / "analysis_metadata.json").write_text(
        json.dumps(
            _jsonable({
                "analysis": "offline Task D molecular wall-Maxwellian assessment",
                "frozen_input_root": FROZEN_ROOT,
                "output_root": output_dir,
                "solver_invoked": False,
                "production_boundary_equations": {
                    "pressure_density": "DensM = 3.537e19 * GaugeH2",
                    "target_flux": "GammaxH2BC = 0.25 * DensM * sqrt(8*TWALL*Q/(pi*2*mu*H_MASS))",
                    "wall_distribution": "create_shifted_maxwellian(vrM, vxM, [TWALL], [0], mu, 2, [TnormM])",
                },
                "devices": metadata_rows,
                "figures": figures,
            }),
            indent=2,
        ),
        encoding="utf-8",
    )
    return {
        "output_dir": output_dir,
        "states": states,
        "moment_rows": moment_rows,
        "normalization_rows": normalization_rows,
        "cross_rows": cross_rows,
        "figures": figures,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
        help="new output directory (must not point into the frozen input tree)",
    )
    args = parser.parse_args()
    output_dir = args.output.resolve()
    if FROZEN_ROOT.resolve() in output_dir.parents or output_dir == FROZEN_ROOT.resolve():
        raise SystemExit("Output must not be written into the frozen input tree")
    result = run(output_dir)
    print(f"Assessment complete: {result['output_dir']}")
    print(f"Machine-readable moment rows: {len(result['moment_rows'])}")
    print(f"Boundary normalization rows: {len(result['normalization_rows'])}")
    print(f"Figures: {len(result['figures'])}")
    for row in result["normalization_rows"]:
        print(
            f"{row['device']} {row['method']}: scale={row['normalization_scale']:.9g}, "
            f"incoming density={row['normalized_incoming_density']:.9g}, "
            f"incoming flux={row['normalized_incoming_flux']:.9g}, "
            f"target={row['prescribed_flux']:.9g}"
        )
    for row in result["cross_rows"]:
        print(
            f"{row['device']} normalized by {row['normalization_method']}: "
            f"center flux={row['center_evaluated_flux']:.9g}, "
            f"PCHIP flux={row['pchip_evaluated_flux']:.9g}, "
            f"scale ratio={row['scale_pchip_over_center']:.9g}"
        )


if __name__ == "__main__":
    main()
