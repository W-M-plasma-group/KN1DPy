"""Reproduce HYDHEL H.2/H.3, Janev, and H.1-integrated CX comparisons.

Run from the repository root with:
    .venv\\Scripts\\python.exe -m scripts.plot_hydhel_h2_h3_cx

The source does not state H.2/H.3 fit bounds. The plotted temperatures and
beam energies are comparison points, not claims about physical validity.
H.1 integration assumes the equivalent 1-amu laboratory beam-energy
convention; its beam energy is relative to local ion flow, not birth energy.
The H.3 entry does not explicitly specify its energy reference.
Outputs are written under ignored Results/hydhel_h2_h3_cx/.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad

from KN1DPy.rates.hydhel import (
    sigmav_cx_h0_hydhel_h2,
    sigmav_cx_h0_hydhel_h3,
    sigma_v_cx_h0_hydhel,
)
from KN1DPy.rates.hydhel.h1_cx_h0_data import ELAB_MAX_EV, ELAB_MIN_EV
from KN1DPy.rates.janev.sigmav_cx_h0 import sigmav_cx_h0 as sigmav_cx_h0_janev


OUTPUT_DIR = Path("Results/hydhel_h2_h3_cx")
BEAM_ENERGIES_EV = np.array([0.1, 1.0, 4.48, 10.0, 100.0, 1000.0])
AMU_KG = 1.66053906660e-27
EV_TO_J = 1.602176634e-19
H3_REPORTED_MAX_RELATIVE_ERROR_PERCENT = 1.1026
MAXWELLIAN_TAIL_SIGMAS = 12.0
MAX_PRIMARY_DRIFT_RATIO = 10.0
QUADRATURE_PANEL_WIDTH = 2.0


def _temperature_grid() -> np.ndarray:
    return np.unique(
        np.concatenate(
            (
                np.geomspace(0.1, 4000.0, 120),
                np.array([1.0, 10.0, 100.0, 1000.0, 2000.0, 4000.0]),
            )
        )
    )


def _write_rows(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _relative_speed_pdf_dimensionless(x: float, drift_ratio: float) -> float:
    return _relative_speed_pdf_shifted(x - drift_ratio, drift_ratio)


def _relative_speed_pdf_shifted(
    shifted_speed: float, drift_ratio: float
) -> float:
    """Relative-speed density in z=x-y, centered on the drift peak."""
    x = drift_ratio + shifted_speed
    if x < 0.0:
        return 0.0
    if drift_ratio == 0.0:
        return 4.0 / math.sqrt(math.pi) * x**2 * math.exp(-x**2)
    return (
        x
        / (math.sqrt(math.pi) * drift_ratio)
        * math.exp(-shifted_speed**2)
        * (-math.expm1(-4.0 * x * drift_ratio))
    )


def _integrate_shifted_speed(
    integrand,
    drift_ratio: float,
    critical_points: tuple[float, ...] = (),
    tail_sigmas: float = MAXWELLIAN_TAIL_SIGMAS,
    epsrel: float = 3.0e-9,
) -> tuple[float, float]:
    lower = -min(drift_ratio, tail_sigmas)
    upper = tail_sigmas
    points = [lower, upper]
    points.extend(
        point
        for point in (0.0, 1.0)
        if lower < point < upper
    )
    points.extend(
        point for point in critical_points if lower < point < upper
    )
    point = lower + QUADRATURE_PANEL_WIDTH
    while point < upper:
        points.append(point)
        point += QUADRATURE_PANEL_WIDTH

    value = 0.0
    error = 0.0
    ordered_points = sorted(set(points))
    for left, right in zip(ordered_points[:-1], ordered_points[1:]):
        part, part_error = quad(
            integrand,
            left,
            right,
            epsabs=0.0,
            epsrel=epsrel,
            limit=100,
        )
        value += part
        error += part_error
    return value, error


def _h1_maxwellian_average(
    temperature_ev: float,
    beam_energy_ev: float,
    *,
    tail_sigmas: float = MAXWELLIAN_TAIL_SIGMAS,
    epsrel: float = 3.0e-9,
) -> tuple[float, float]:
    """Integrate sigma(g)*g over a normalized proton Maxwellian."""
    if not math.isfinite(temperature_ev) or temperature_ev <= 0.0:
        raise ValueError("temperature_ev must be finite and positive")
    if not math.isfinite(beam_energy_ev) or beam_energy_ev < 0.0:
        raise ValueError("beam_energy_ev must be finite and nonnegative")
    if not math.isfinite(tail_sigmas) or tail_sigmas <= 0.0:
        raise ValueError("tail_sigmas must be finite and positive")
    if not math.isfinite(epsrel) or epsrel <= 0.0:
        raise ValueError("epsrel must be finite and positive")

    thermal_speed = math.sqrt(
        2.0 * EV_TO_J * temperature_ev / AMU_KG
    )
    drift_ratio = math.sqrt(beam_energy_ev / temperature_ev)
    if not math.isfinite(thermal_speed) or not math.isfinite(drift_ratio):
        raise ValueError("temperature and beam energy are not representable")

    def integrand(shifted_speed: float) -> float:
        dimensionless_speed = drift_ratio + shifted_speed
        return sigma_v_cx_h0_hydhel(
            thermal_speed * dimensionless_speed
        ) * _relative_speed_pdf_shifted(
            shifted_speed, drift_ratio
        )

    # Keep the quadrature centered on the displaced Maxwellian peak and split
    # at both H.1 polynomial boundaries.
    critical_points = (
        math.sqrt(ELAB_MIN_EV / temperature_ev) - drift_ratio,
        math.sqrt(ELAB_MAX_EV / temperature_ev) - drift_ratio,
    )
    return _integrate_shifted_speed(
        integrand,
        drift_ratio,
        critical_points,
        tail_sigmas,
        epsrel,
    )


def _write_quadrature_robustness() -> None:
    cases = (
        (0.1, 100.0),
        (0.1, 1000.0),
        (1.0, 1000.0),
        (1.0e-4, 1000.0),
        (100.0, 0.0),
        (100.0, 1.0e-8),
    )
    rows = []
    for temperature, energy in cases:
        ratio = math.sqrt(energy / temperature)
        rate, error = _h1_maxwellian_average(temperature, energy)
        normalization, normalization_error = _integrate_shifted_speed(
            lambda z: _relative_speed_pdf_shifted(z, ratio), ratio
        )
        cold_limit = ""
        cold_limit_difference = ""
        cold_limit_applicable = energy > 0.0 and ratio >= 10.0
        if cold_limit_applicable:
            beam_speed = math.sqrt(2.0 * EV_TO_J * energy / AMU_KG)
            cold_limit = sigma_v_cx_h0_hydhel(beam_speed)
            cold_limit_difference = 100.0 * (rate / cold_limit - 1.0)
        rows.append(
            {
                "proton_temperature_eV": temperature,
                "beam_energy_relative_to_local_ion_flow_eV": energy,
                "drift_ratio_sqrt_Eb_over_Tp": ratio,
                "relative_speed_pdf_normalization": normalization,
                "normalization_error_estimate": normalization_error,
                "h1_maxwellian_integrated_rate_m3_s": rate,
                "rate_error_estimate_m3_s": error,
                "cold_ion_limit_applicable": cold_limit_applicable,
                "cold_ion_finite_beam_limit_m3_s": cold_limit,
                "relative_difference_from_cold_limit_percent": cold_limit_difference,
            }
        )
    _write_rows(
        OUTPUT_DIR / "h1_quadrature_robustness.csv",
        [
            "proton_temperature_eV",
            "beam_energy_relative_to_local_ion_flow_eV",
            "drift_ratio_sqrt_Eb_over_Tp",
            "relative_speed_pdf_normalization",
            "normalization_error_estimate",
            "h1_maxwellian_integrated_rate_m3_s",
            "rate_error_estimate_m3_s",
            "cold_ion_limit_applicable",
            "cold_ion_finite_beam_limit_m3_s",
            "relative_difference_from_cold_limit_percent",
        ],
        rows,
    )


def _evaluate_fit_comparison(
    temperatures: np.ndarray,
) -> tuple[dict[float, np.ndarray], dict[float, np.ndarray]]:
    hydhel_rates = {}
    janev_rates = {}
    rows = []
    for energy in BEAM_ENERGIES_EV:
        energy_array = np.full_like(temperatures, energy)
        hydhel = sigmav_cx_h0_hydhel_h3(temperatures, energy_array)
        janev = sigmav_cx_h0_janev(temperatures, energy_array)
        difference = 100.0 * (hydhel - janev) / janev
        hydhel_rates[float(energy)] = hydhel
        janev_rates[float(energy)] = janev
        rows.extend(
            {
                "proton_temperature_eV": temperature,
                "neutral_beam_energy_eV": energy,
                "hydhel_h3_rate_m3_s": hydhel_rate,
                "janev_rate_m3_s": janev_rate,
                "hydhel_minus_janev_percent": relative_difference,
                "comparison_temperature_range_eV": "0.1-4000",
                "janev_clipping_range_eV": "0.1-20100",
                "hydhel_validity_range": "not specified in source",
            }
            for temperature, hydhel_rate, janev_rate, relative_difference in zip(
                temperatures, hydhel, janev, difference
            )
        )
    _write_rows(
        OUTPUT_DIR / "h3_janev_rate_comparison.csv",
        [
            "proton_temperature_eV",
            "neutral_beam_energy_eV",
            "hydhel_h3_rate_m3_s",
            "janev_rate_m3_s",
            "hydhel_minus_janev_percent",
            "comparison_temperature_range_eV",
            "janev_clipping_range_eV",
            "hydhel_validity_range",
        ],
        rows,
    )
    return hydhel_rates, janev_rates


def _plot_h2_h3_stationary_comparison(
    temperatures: np.ndarray,
) -> None:
    h2 = sigmav_cx_h0_hydhel_h2(temperatures)
    h3 = sigmav_cx_h0_hydhel_h3(
        temperatures, np.full_like(temperatures, 0.1)
    )
    difference = 100.0 * (h3 - h2) / h2
    _write_rows(
        OUTPUT_DIR / "h2_h3_at_0p1eV.csv",
        [
            "proton_temperature_eV",
            "h2_stationary_target_rate_m3_s",
            "h3_at_beam_energy_0p1eV_rate_m3_s",
            "h3_minus_h2_percent",
            "source_fit_validity_range",
        ],
        [
            {
                "proton_temperature_eV": temperature,
                "h2_stationary_target_rate_m3_s": h2_rate,
                "h3_at_beam_energy_0p1eV_rate_m3_s": h3_rate,
                "h3_minus_h2_percent": relative_difference,
                "source_fit_validity_range": "not specified",
            }
            for temperature, h2_rate, h3_rate, relative_difference in zip(
                temperatures, h2, h3, difference
            )
        ],
    )

    fig, ax = plt.subplots(figsize=(8.8, 5.6))
    ax.loglog(
        temperatures,
        h2,
        color="#125b9a",
        linewidth=2,
        label="HYDHEL H.2: stationary H(1s) target",
    )
    ax.loglog(
        temperatures,
        h3,
        color="#b33b24",
        linestyle="--",
        linewidth=2,
        label="HYDHEL H.3: neutral beam energy 0.1 eV",
    )
    ax.set(
        xlabel="Proton temperature $T_p$ (eV)",
        ylabel=r"$\langle\sigma v\rangle$ (m$^3$ s$^{-1}$)",
        title="HYDHEL H.2 and H.3 rate fits at the H.3 low beam energy",
    )
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "h2_h3_at_0p1eV.png", dpi=180)
    plt.close(fig)
    print(
        "H.2 versus H.3 at Eb=0.1 eV: "
        f"max_abs_difference={np.max(np.abs(difference)):.6f}%"
    )


def _plot_h3_janev_comparison(
    temperatures: np.ndarray,
    hydhel_rates: dict[float, np.ndarray],
    janev_rates: dict[float, np.ndarray],
) -> None:
    fig, ax = plt.subplots(figsize=(9.0, 6.0))
    diff_fig, diff_ax = plt.subplots(figsize=(9.0, 5.6))
    colors = plt.get_cmap("viridis")(np.linspace(0.08, 0.92, len(BEAM_ENERGIES_EV)))
    rows = []
    for energy, color in zip(BEAM_ENERGIES_EV, colors):
        key = float(energy)
        hydhel = hydhel_rates[key]
        janev = janev_rates[key]
        difference = 100.0 * (hydhel - janev) / janev
        ax.loglog(
            temperatures,
            hydhel,
            color=color,
            label=f"H.3, $E_b$={energy:g} eV",
        )
        ax.loglog(
            temperatures,
            janev,
            color=color,
            linestyle=":",
            label=f"Janev, $E_b$={energy:g} eV",
        )
        diff_ax.semilogx(
            temperatures,
            difference,
            color=color,
            label=f"$E_b$={energy:g} eV",
        )
        rows.extend(
            {
                "proton_temperature_eV": temperature,
                "neutral_beam_energy_eV": energy,
                "hydhel_minus_janev_percent": delta,
            }
            for temperature, delta in zip(temperatures, difference)
        )
        print(
            f"H.3/Janev at Eb={energy:g} eV: "
            f"min={np.min(difference):+.4f}%, "
            f"max={np.max(difference):+.4f}%, "
            f"median_abs={np.median(np.abs(difference)):.4f}%"
        )
    _write_rows(
        OUTPUT_DIR / "h3_janev_relative_difference.csv",
        [
            "proton_temperature_eV",
            "neutral_beam_energy_eV",
            "hydhel_minus_janev_percent",
        ],
        rows,
    )

    ax.axvspan(1.0, 2000.0, color="grey", alpha=0.08, label="primary T range")
    ax.axvline(4000.0, color="black", linewidth=0.8, linestyle="--")
    ax.set(
        xlabel="Proton temperature $T_p$ (eV)",
        ylabel=r"$\langle\sigma v\rangle$ (m$^3$ s$^{-1}$)",
        title="HYDHEL H.3 and Janev rate evaluators",
    )
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "h3_janev_rates.png", dpi=180)
    plt.close(fig)

    diff_ax.axhline(0.0, color="black", linewidth=0.8)
    diff_ax.axvspan(1.0, 2000.0, color="grey", alpha=0.08)
    diff_ax.axvline(4000.0, color="black", linewidth=0.8, linestyle="--")
    diff_ax.set(
        xlabel="Proton temperature $T_p$ (eV)",
        ylabel="100 × (HYDHEL H.3 − Janev) / Janev (%)",
        title="H.3 versus Janev relative difference",
    )
    diff_ax.grid(True, which="both", alpha=0.25)
    diff_ax.legend(fontsize=8, ncol=2)
    diff_fig.tight_layout()
    diff_fig.savefig(OUTPUT_DIR / "h3_janev_relative_difference.png", dpi=180)
    plt.close(diff_fig)


def _plot_h1_integration(
    temperatures: np.ndarray,
) -> None:
    integrated = {}
    rows = []
    max_relative_quadrature_error = 0.0
    for energy in BEAM_ENERGIES_EV:
        rates = np.empty_like(temperatures)
        errors = np.empty_like(temperatures)
        for index, temperature in enumerate(temperatures):
            rates[index], errors[index] = _h1_maxwellian_average(
                float(temperature), float(energy)
            )
        integrated[float(energy)] = rates
        max_relative_quadrature_error = max(
            max_relative_quadrature_error,
            float(np.max(errors / rates)),
        )
        h3 = sigmav_cx_h0_hydhel_h3(
            temperatures, np.full_like(temperatures, energy)
        )
        janev = sigmav_cx_h0_janev(
            temperatures, np.full_like(temperatures, energy)
        )
        h2 = (
            sigmav_cx_h0_hydhel_h2(temperatures)
            if energy == 0.1
            else np.full_like(temperatures, np.nan)
        )
        drift_ratios = np.sqrt(energy / temperatures)
        for temperature, ratio, h1_rate, error, h3_rate, janev_rate, h2_rate in zip(
            temperatures, drift_ratios, rates, errors, h3, janev, h2
        ):
            rows.append(
                {
                    "proton_temperature_eV": temperature,
                    "neutral_beam_energy_eV": energy,
                    "drift_ratio_sqrt_Eb_over_Tp": ratio,
                    "primary_comparison_y_le_10": ratio <= MAX_PRIMARY_DRIFT_RATIO,
                    "h1_maxwellian_integrated_rate_m3_s": h1_rate,
                    "quadrature_absolute_error_estimate_m3_s": error,
                    "h3_rate_m3_s": h3_rate,
                    "h1_minus_h3_percent": 100.0 * (h1_rate / h3_rate - 1.0),
                    "janev_rate_m3_s": janev_rate,
                    "h1_minus_janev_percent": (
                        100.0 * (h1_rate / janev_rate - 1.0)
                    ),
                    "h2_stationary_target_rate_m3_s": h2_rate,
                    "h1_minus_h2_percent": (
                        100.0 * (h1_rate / h2_rate - 1.0)
                        if np.isfinite(h2_rate)
                        else ""
                    ),
                    "velocity_energy_assumption": (
                        "E_b=0.5*(1 amu)*v_beam^2/e relative to local "
                        "ion flow; not neutral birth energy"
                    ),
                }
            )

    _write_rows(
        OUTPUT_DIR / "h1_maxwellian_h2_h3_comparison.csv",
        [
            "proton_temperature_eV",
            "neutral_beam_energy_eV",
            "drift_ratio_sqrt_Eb_over_Tp",
            "primary_comparison_y_le_10",
            "h1_maxwellian_integrated_rate_m3_s",
            "quadrature_absolute_error_estimate_m3_s",
            "h3_rate_m3_s",
            "h1_minus_h3_percent",
            "janev_rate_m3_s",
            "h1_minus_janev_percent",
            "h2_stationary_target_rate_m3_s",
            "h1_minus_h2_percent",
            "velocity_energy_assumption",
        ],
        rows,
    )

    fig, (rate_ax, h3_diff_ax, janev_diff_ax) = plt.subplots(
        3,
        1,
        figsize=(9.2, 11.6),
        sharex=True,
        gridspec_kw={"height_ratios": [2.2, 1.0, 1.0]},
    )
    colors = plt.get_cmap("viridis")(np.linspace(0.08, 0.92, len(BEAM_ENERGIES_EV)))
    max_h3_difference_1_2000 = 0.0
    max_h3_difference_1_4000 = 0.0
    max_janev_difference_1_2000 = 0.0
    max_janev_difference_1_4000 = 0.0
    for energy, color in zip(BEAM_ENERGIES_EV, colors):
        key = float(energy)
        h1_rate = integrated[key]
        h3_rate = sigmav_cx_h0_hydhel_h3(
            temperatures, np.full_like(temperatures, energy)
        )
        janev_rate = sigmav_cx_h0_janev(
            temperatures, np.full_like(temperatures, energy)
        )
        h3_difference = 100.0 * (h1_rate / h3_rate - 1.0)
        janev_difference = 100.0 * (h1_rate / janev_rate - 1.0)
        primary_mask = (
            np.sqrt(energy / temperatures) <= MAX_PRIMARY_DRIFT_RATIO
        )
        rate_ax.loglog(
            temperatures[primary_mask],
            h1_rate[primary_mask],
            color=color,
            label=f"H.1 average, $E_b$={energy:g} eV",
        )
        rate_ax.loglog(
            temperatures[primary_mask],
            h3_rate[primary_mask],
            color=color,
            linestyle="--",
            label=f"H.3, $E_b$={energy:g} eV",
        )
        h3_diff_ax.semilogx(
            temperatures[primary_mask],
            h3_difference[primary_mask],
            color=color,
            label=f"$E_b$={energy:g} eV",
        )
        janev_diff_ax.semilogx(
            temperatures[primary_mask],
            janev_difference[primary_mask],
            color=color,
            label=f"$E_b$={energy:g} eV",
        )

        primary_1_2000 = primary_mask & (temperatures >= 1.0) & (
            temperatures <= 2000.0
        )
        primary_1_4000 = primary_mask & (temperatures >= 1.0) & (
            temperatures <= 4000.0
        )
        max_h3_difference_1_2000 = max(
            max_h3_difference_1_2000,
            float(np.max(np.abs(h3_difference[primary_1_2000]))),
        )
        max_h3_difference_1_4000 = max(
            max_h3_difference_1_4000,
            float(np.max(np.abs(h3_difference[primary_1_4000]))),
        )
        max_janev_difference_1_2000 = max(
            max_janev_difference_1_2000,
            float(np.max(np.abs(janev_difference[primary_1_2000]))),
        )
        max_janev_difference_1_4000 = max(
            max_janev_difference_1_4000,
            float(np.max(np.abs(janev_difference[primary_1_4000]))),
        )
        print(
            f"H.1 average at Eb={energy:g} eV (y<=10): "
            f"max |H.1-H.3|, 1-2000eV="
            f"{np.max(np.abs(h3_difference[primary_1_2000])):.4f}%, "
            f"max |H.1-Janev|="
            f"{np.max(np.abs(janev_difference[primary_1_2000])):.4f}%"
        )

    h2 = sigmav_cx_h0_hydhel_h2(temperatures)
    rate_ax.loglog(
        temperatures,
        h2,
        color="black",
        linestyle="-.",
        linewidth=1.6,
        label="H.2 stationary-target fit",
    )
    rate_ax.set_ylabel(r"$\langle\sigma v\rangle$ (m$^3$ s$^{-1}$)")
    rate_ax.set_title(
        r"H.1/H.3 shown for $y=\sqrt{E_b/T_p}\leq10$; "
        r"H.2 stationary-target fit shown throughout"
    )
    rate_ax.grid(True, which="both", alpha=0.25)
    rate_ax.legend(fontsize=7, ncol=2)

    h3_diff_ax.axhline(0.0, color="black", linewidth=0.8)
    h3_diff_ax.axhline(
        H3_REPORTED_MAX_RELATIVE_ERROR_PERCENT,
        color="grey",
        linestyle=":",
        linewidth=1.0,
        label="H.3 reported max fit error (domain unstated)",
    )
    h3_diff_ax.axhline(
        -H3_REPORTED_MAX_RELATIVE_ERROR_PERCENT,
        color="grey",
        linestyle=":",
        linewidth=1.0,
    )
    h3_diff_ax.axvspan(1.0, 2000.0, color="grey", alpha=0.08)
    h3_diff_ax.set(
        ylabel="100 × (H.1 − H.3) / H.3 (%)",
        title="H.1 cross-section average versus H.3",
    )
    h3_diff_ax.grid(True, which="both", alpha=0.25)
    h3_diff_ax.legend(fontsize=7, ncol=3)

    janev_diff_ax.axhline(0.0, color="black", linewidth=0.8)
    janev_diff_ax.axvspan(1.0, 2000.0, color="grey", alpha=0.08)
    janev_diff_ax.axvline(4000.0, color="black", linewidth=0.8, linestyle="--")
    janev_diff_ax.set(
        xlabel="Proton temperature $T_p$ (eV)",
        ylabel="100 × (H.1 − Janev) / Janev (%)",
        title="H.1 cross-section average versus historical Janev evaluator",
    )
    janev_diff_ax.grid(True, which="both", alpha=0.25)
    janev_diff_ax.legend(fontsize=7, ncol=3)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "h1_maxwellian_h2_h3_comparison.png", dpi=180)
    plt.close(fig)

    print(
        "Max relative quadrature error estimate: "
        f"{max_relative_quadrature_error:.3e}"
    )
    print(
        "Maximum absolute H.1 comparison difference across beams where y<=10: "
        f"H.3 1-2000 eV={max_h3_difference_1_2000:.4f}%, "
        f"H.3 1-4000 eV={max_h3_difference_1_4000:.4f}%, "
        f"Janev 1-2000 eV={max_janev_difference_1_2000:.4f}%, "
        f"Janev 1-4000 eV={max_janev_difference_1_4000:.4f}%"
    )


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    temperatures = _temperature_grid()
    _plot_h2_h3_stationary_comparison(temperatures)
    hydhel_rates, janev_rates = _evaluate_fit_comparison(temperatures)
    _plot_h3_janev_comparison(temperatures, hydhel_rates, janev_rates)
    _plot_h1_integration(temperatures)
    _write_quadrature_robustness()
    print(f"Figures and CSV data written to {OUTPUT_DIR.resolve()}")


if __name__ == "__main__":
    main()
