"""Reproduce H.1/Hydhel-Janev charge-exchange figures and CSV diagnostics.

Run from the repository root with:
    .venv\\Scripts\\python.exe -m scripts.plot_hydhel_h1_cx
Outputs are written under ignored Results/hydhel_h1_cx/.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from KN1DPy.rates.hydhel import (
    sigma_cx_h0_hydhel,
    sigma_v_cx_h0_hydhel,
)
from KN1DPy.rates.hydhel.h1_cx_h0_data import (
    ELAB_MAX_EV,
    ELAB_MIN_EV,
    HIGH_ENERGY_COEFFICIENTS,
    LOW_ENERGY_COEFFICIENTS,
    MAIN_COEFFICIENTS,
)
from KN1DPy.common import constants as LEGACY_CONSTANTS
from KN1DPy.rates.janev.sigma_cx_h0 import sigma_cx_h0


OUTPUT_DIR = Path("Results/hydhel_h1_cx")
JANEV_MAX_EV = 2.01e4
AMU_KG = 1.66053906660e-27
EV_TO_J = 1.602176634e-19
CM2_TO_M2 = 1.0e-4


def _direct_branch_sigma(energy_ev: float, coefficients: np.ndarray) -> float:
    log_energy = np.log(energy_ev)
    log_sigma = sum(
        coefficient * log_energy**power
        for power, coefficient in enumerate(coefficients)
    )
    return float(np.exp(log_sigma) * CM2_TO_M2)


def _write_rows(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _save_cross_section_data() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    energy = np.unique(
        np.concatenate(
            (
                np.geomspace(1.0e-12, 5.0e6, 1800),
                np.array([ELAB_MIN_EV, JANEV_MAX_EV, ELAB_MAX_EV]),
            )
        )
    )
    hydhel = sigma_cx_h0_hydhel(energy)
    janev_valid = (energy >= ELAB_MIN_EV) & (energy <= JANEV_MAX_EV)
    janev = np.full_like(energy, np.nan)
    janev[janev_valid] = sigma_cx_h0(energy[janev_valid])
    relative_difference_percent = np.full_like(energy, np.nan)
    relative_difference_percent[janev_valid] = (
        100.0
        * (hydhel[janev_valid] - janev[janev_valid])
        / janev[janev_valid]
    )
    rows = [
        {
            "energy_lab_eV": value,
            "hydhel_sigma_m2": hydhel_value,
            "janev_sigma_m2_valid_only": janev_value,
            "hydhel_minus_janev_percent_valid_only": difference,
            "janev_in_documented_fit_interval": bool(valid),
            "energy_scale": "equivalent laboratory energy for 1 amu",
        }
        for value, hydhel_value, janev_value, difference, valid in zip(
            energy,
            hydhel,
            janev,
            relative_difference_percent,
            janev_valid,
        )
    ]
    _write_rows(
        OUTPUT_DIR / "cross_sections.csv",
        [
            "energy_lab_eV",
            "hydhel_sigma_m2",
            "janev_sigma_m2_valid_only",
            "hydhel_minus_janev_percent_valid_only",
            "janev_in_documented_fit_interval",
            "energy_scale",
        ],
        rows,
    )
    return energy, hydhel, janev


def _plot_full_comparison(
    energy: np.ndarray, hydhel: np.ndarray, janev: np.ndarray
) -> None:
    fig, ax = plt.subplots(figsize=(9.0, 5.8))
    low = energy < ELAB_MIN_EV
    main = (energy >= ELAB_MIN_EV) & (energy <= ELAB_MAX_EV)
    high = energy > ELAB_MAX_EV
    ax.loglog(
        energy[low],
        hydhel[low],
        color="#b33b24",
        label="HYDHEL H.1 low-energy branch",
    )
    ax.loglog(
        energy[main],
        hydhel[main],
        color="#125b9a",
        label="HYDHEL H.1 main fit (0.1 eV–500 keV)",
    )
    ax.loglog(
        energy[high],
        hydhel[high],
        color="#b33b24",
        linestyle="--",
        label="HYDHEL H.1 high-energy branch",
    )
    janev_valid = np.isfinite(janev)
    ax.loglog(
        energy[janev_valid],
        janev[janev_valid],
        color="#30814a",
        linestyle=":",
        linewidth=2,
        label="Janev polynomial (0.1 eV–20.1 keV)",
    )
    for boundary, label in (
        (ELAB_MIN_EV, "0.1 eV"),
        (JANEV_MAX_EV, "Janev upper fit bound"),
        (ELAB_MAX_EV, "500 keV"),
    ):
        ax.axvline(boundary, color="0.35", linestyle="--", linewidth=0.8)
        ax.annotate(
            label,
            (boundary, 0.03),
            xycoords=("data", "axes fraction"),
            rotation=90,
            va="bottom",
            ha="right",
            fontsize=8,
        )
    ax.set(
        xlabel="Equivalent laboratory collision energy for 1 amu (eV)",
        ylabel=r"Charge-exchange cross section (m$^2$)",
        title="Ground-state H resonant charge exchange: HYDHEL H.1 and Janev",
    )
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8, loc="best")
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "cross_section_hydhel_janev.png", dpi=180)
    plt.close(fig)


def _plot_relative_difference() -> None:
    energy = np.geomspace(ELAB_MIN_EV, JANEV_MAX_EV, 900)
    hydhel = sigma_cx_h0_hydhel(energy)
    janev = sigma_cx_h0(energy)
    difference = 100.0 * (hydhel - janev) / janev
    _write_rows(
        OUTPUT_DIR / "relative_difference.csv",
        [
            "energy_lab_eV",
            "hydhel_sigma_m2",
            "janev_sigma_m2",
            "hydhel_minus_janev_percent",
        ],
        [
            {
                "energy_lab_eV": e,
                "hydhel_sigma_m2": h,
                "janev_sigma_m2": j,
                "hydhel_minus_janev_percent": d,
            }
            for e, h, j, d in zip(energy, hydhel, janev, difference)
        ],
    )
    fig, ax = plt.subplots(figsize=(8.5, 5.0))
    ax.semilogx(energy, difference, color="#563d8c")
    ax.axhline(0.0, color="black", linewidth=0.8)
    ax.set(
        xlabel="Equivalent laboratory collision energy for 1 amu (eV)",
        ylabel="100 × (HYDHEL − Janev) / Janev (%)",
        title="HYDHEL H.1 versus Janev within Janev's stated fit interval",
    )
    ax.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "relative_difference_hydhel_janev.png", dpi=180)
    plt.close(fig)
    print(
        "Common-range relative difference (%): "
        f"min={np.min(difference):.5f}, max={np.max(difference):.5f}, "
        f"max_abs={np.max(np.abs(difference)):.5f}"
    )


def _plot_low_energy() -> None:
    energy = np.geomspace(1.0e-12, 1.0, 900)
    hydhel = sigma_cx_h0_hydhel(energy)
    speed = np.sqrt(2.0 * energy * EV_TO_J / AMU_KG)
    kernel = sigma_v_cx_h0_hydhel(speed)
    janev_floor = np.full_like(energy, sigma_cx_h0(0.1))
    _write_rows(
        OUTPUT_DIR / "low_energy_and_kernel.csv",
        [
            "energy_lab_eV",
            "relative_speed_m_s",
            "hydhel_sigma_m2",
            "hydhel_sigma_times_speed_m3_s",
            "janev_clipped_value_m2",
            "janev_valid_at_energy",
        ],
        [
            {
                "energy_lab_eV": e,
                "relative_speed_m_s": g,
                "hydhel_sigma_m2": sigma,
                "hydhel_sigma_times_speed_m3_s": rate,
                "janev_clipped_value_m2": janev,
                "janev_valid_at_energy": bool(e >= ELAB_MIN_EV),
            }
            for e, g, sigma, rate, janev in zip(
                energy, speed, hydhel, kernel, janev_floor
            )
        ],
    )

    fig, axes = plt.subplots(2, 1, figsize=(8.5, 8.0), sharex=True)
    axes[0].loglog(
        energy,
        hydhel,
        color="#125b9a",
        label="HYDHEL H.1: low branch below 0.1 eV",
    )
    axes[0].loglog(
        energy,
        janev_floor,
        color="#30814a",
        linestyle=":",
        label="Janev routine's 0.1 eV clipping value (below 0.1 eV is out of fit range)",
    )
    axes[0].axvline(ELAB_MIN_EV, color="0.35", linestyle="--", linewidth=0.9)
    axes[0].set_ylabel(r"$\sigma$ (m$^2$)")
    axes[0].legend(fontsize=8, loc="best")
    axes[0].grid(True, which="both", alpha=0.25)
    axes[1].loglog(energy, kernel, color="#b33b24")
    axes[1].axvline(ELAB_MIN_EV, color="0.35", linestyle="--", linewidth=0.9)
    axes[1].set(
        xlabel="Equivalent laboratory energy for 1 amu (eV)",
        ylabel=r"$\sigma(g)g$ (m$^3$ s$^{-1}$)",
    )
    axes[1].grid(True, which="both", alpha=0.25)
    fig.suptitle("HYDHEL low-energy asymptote and the 0.1 eV transition")
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "low_energy_and_kernel.png", dpi=180)
    plt.close(fig)


def _plot_high_energy_transition() -> None:
    energy = np.geomspace(1.0e5, 5.0e6, 900)
    sigma = sigma_cx_h0_hydhel(energy)
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    ax.loglog(energy, sigma, color="#125b9a")
    ax.axvline(ELAB_MAX_EV, color="#b33b24", linestyle="--", label="500 keV branch boundary")
    ax.set(
        xlabel="Equivalent laboratory collision energy for 1 amu (eV)",
        ylabel=r"HYDHEL H.1 cross section (m$^2$)",
        title="HYDHEL H.1 main-to-high-energy transition",
    )
    ax.grid(True, which="both", alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "high_energy_transition.png", dpi=180)
    plt.close(fig)


def _plot_evaluator_behavior() -> None:
    energy = np.unique(
        np.concatenate(
            (
                np.geomspace(1.0e-4, 1.0e6, 1600),
                np.array([ELAB_MIN_EV, JANEV_MAX_EV, ELAB_MAX_EV]),
            )
        )
    )
    hydhel = sigma_cx_h0_hydhel(energy)
    janev_actual = sigma_cx_h0(energy)
    log_unclipped = np.polynomial.polynomial.polyval(
        np.log(energy), MAIN_COEFFICIENTS
    )
    with np.errstate(over="ignore", under="ignore"):
        janev_unclipped_diagnostic = np.exp(log_unclipped) * CM2_TO_M2

    def janev_region(value: float) -> str:
        if value < ELAB_MIN_EV:
            return "Janev lower clipping; HYDHEL low branch"
        if value <= JANEV_MAX_EV:
            return "Both published fit intervals"
        if value <= ELAB_MAX_EV:
            return "Janev upper clipping; HYDHEL main fit"
        return "Janev upper clipping; HYDHEL high branch"

    _write_rows(
        OUTPUT_DIR / "evaluator_behavior_comparison.csv",
        [
            "energy_lab_eV",
            "hydhel_evaluator_sigma_m2",
            "janev_evaluator_sigma_m2_clipped",
            "shared_main_polynomial_unclipped_diagnostic_m2",
            "region",
        ],
        [
            {
                "energy_lab_eV": e,
                "hydhel_evaluator_sigma_m2": h,
                "janev_evaluator_sigma_m2_clipped": j,
                "shared_main_polynomial_unclipped_diagnostic_m2": p,
                "region": janev_region(float(e)),
            }
            for e, h, j, p in zip(
                energy, hydhel, janev_actual, janev_unclipped_diagnostic
            )
        ],
    )

    fig, ax = plt.subplots(figsize=(9.0, 5.8))
    ax.loglog(
        energy,
        hydhel,
        color="#125b9a",
        linewidth=2.2,
        label="HYDHEL H.1 evaluator (published low/main/high branches)",
    )
    ax.loglog(
        energy,
        janev_actual,
        color="#30814a",
        linestyle="--",
        label="Janev production evaluator (input clipped to 0.1–20.1 keV)",
    )
    diagnostic_plot_mask = (
        (energy >= 0.05)
        & (energy <= ELAB_MAX_EV)
        & (janev_unclipped_diagnostic > 0.0)
    )
    ax.loglog(
        energy[diagnostic_plot_mask],
        janev_unclipped_diagnostic[diagnostic_plot_mask],
        color="#777777",
        linestyle=":",
        label=(
            "Unclipped shared polynomial (diagnostic only; shown "
            "0.05 eV–500 keV)"
        ),
    )
    ax.axvspan(
        energy[0],
        ELAB_MIN_EV,
        color="#b33b24",
        alpha=0.08,
        label="Below Janev lower fit bound",
    )
    ax.axvspan(
        JANEV_MAX_EV,
        energy[-1],
        color="#d39a2f",
        alpha=0.08,
        label="Above Janev upper fit bound",
    )
    for boundary, label in (
        (ELAB_MIN_EV, "0.1 eV"),
        (JANEV_MAX_EV, "20.1 keV"),
        (ELAB_MAX_EV, "500 keV"),
    ):
        ax.axvline(boundary, color="0.35", linestyle="-.", linewidth=0.9)
        ax.annotate(
            label,
            (boundary, 0.02),
            xycoords=("data", "axes fraction"),
            rotation=90,
            va="bottom",
            ha="right",
            fontsize=8,
        )
    ax.set(
        xlabel="Input energy (equivalent laboratory energy for 1 amu, eV)",
        ylabel=r"Cross section (m$^2$)",
        title="Actual evaluator behavior: HYDHEL branches versus Janev clipping",
    )
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8, loc="best")
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "evaluator_behavior_comparison.png", dpi=180)
    plt.close(fig)


def _write_physical_velocity_comparison() -> None:
    reference_energy = np.array([0.1, 1.0, 100.0, 10_000.0])
    speed = np.sqrt(2.0 * reference_energy * EV_TO_J / AMU_KG)
    hydhel_energy = 0.5 * AMU_KG * speed**2 / EV_TO_J
    janev_legacy_energy = (
        0.5
        * LEGACY_CONSTANTS.H_MASS
        * speed**2
        / LEGACY_CONSTANTS.Q
    )
    hydhel_sigma = sigma_cx_h0_hydhel(hydhel_energy)
    janev_sigma = sigma_cx_h0(janev_legacy_energy)
    _write_rows(
        OUTPUT_DIR / "same_relative_speed_convention.csv",
        [
            "relative_speed_m_s",
            "hydhel_reference_energy_eV",
            "janev_legacy_energy_eV",
            "hydhel_sigma_at_reference_energy_m2",
            "janev_sigma_at_legacy_energy_m2",
            "janev_minus_hydhel_percent_at_same_speed",
        ],
        [
            {
                "relative_speed_m_s": g,
                "hydhel_reference_energy_eV": eh,
                "janev_legacy_energy_eV": ej,
                "hydhel_sigma_at_reference_energy_m2": sh,
                "janev_sigma_at_legacy_energy_m2": sj,
                "janev_minus_hydhel_percent_at_same_speed": 100.0
                * (sj - sh)
                / sh,
            }
            for g, eh, ej, sh, sj in zip(
                speed,
                hydhel_energy,
                janev_legacy_energy,
                hydhel_sigma,
                janev_sigma,
            )
        ],
    )


def _write_branch_boundaries() -> None:
    checks = [
        (
            0.1,
            "low",
            _direct_branch_sigma(0.1, LOW_ENERGY_COEFFICIENTS),
        ),
        (
            0.1,
            "main",
            _direct_branch_sigma(0.1, MAIN_COEFFICIENTS),
        ),
        (
            5.0e5,
            "main",
            _direct_branch_sigma(5.0e5, MAIN_COEFFICIENTS),
        ),
        (
            5.0e5,
            "high",
            _direct_branch_sigma(5.0e5, HIGH_ENERGY_COEFFICIENTS),
        ),
    ]
    rows = []
    for index in (0, 2):
        boundary, left_name, left_value = checks[index]
        _, right_name, right_value = checks[index + 1]
        rows.extend(
            [
                {
                    "boundary_eV": boundary,
                    "branch": left_name,
                    "sigma_m2": left_value,
                    "relative_jump_to_other_branch": right_value / left_value - 1.0,
                },
                {
                    "boundary_eV": boundary,
                    "branch": right_name,
                    "sigma_m2": right_value,
                    "relative_jump_to_other_branch": left_value / right_value - 1.0,
                },
            ]
        )
    _write_rows(
        OUTPUT_DIR / "branch_boundaries.csv",
        [
            "boundary_eV",
            "branch",
            "sigma_m2",
            "relative_jump_to_other_branch",
        ],
        rows,
    )


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    energy, hydhel, janev = _save_cross_section_data()
    _plot_full_comparison(energy, hydhel, janev)
    _plot_relative_difference()
    _plot_low_energy()
    _plot_high_energy_transition()
    _plot_evaluator_behavior()
    _write_physical_velocity_comparison()
    _write_branch_boundaries()
    representative = np.array(
        [1.0e-8, 1.0e-4, 0.1, 1.0, 13.6, 100.0, 1.0e3, 1.0e4, 2.01e4, 5.0e5, 1.0e6]
    )
    sigma = sigma_cx_h0_hydhel(representative)
    janev_valid = (
        (representative >= ELAB_MIN_EV) & (representative <= JANEV_MAX_EV)
    )
    janev = np.full_like(representative, np.nan)
    janev[janev_valid] = sigma_cx_h0(representative[janev_valid])
    _write_rows(
        OUTPUT_DIR / "representative_cross_sections.csv",
        [
            "energy_lab_eV",
            "hydhel_sigma_m2",
            "janev_sigma_m2_valid_only",
            "janev_in_documented_fit_interval",
        ],
        [
            {
                "energy_lab_eV": energy_ev,
                "hydhel_sigma_m2": sigma_m2,
                "janev_sigma_m2_valid_only": janev_m2,
                "janev_in_documented_fit_interval": bool(valid),
            }
            for energy_ev, sigma_m2, janev_m2, valid in zip(
                representative, sigma, janev, janev_valid
            )
        ],
    )
    print("Representative HYDHEL H.1 cross sections (eV, m^2):")
    for energy_ev, sigma_m2 in zip(representative, sigma):
        print(f"  {energy_ev:12.5g}  {sigma_m2:.10e}")
    print(f"Figures and CSVs saved to {OUTPUT_DIR.resolve()}")


if __name__ == "__main__":
    main()
