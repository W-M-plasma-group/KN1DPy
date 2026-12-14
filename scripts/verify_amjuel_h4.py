"""Generate plots, CSV data, and a summary for AMJUEL H.4 ionization checks."""

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from KN1DPy.rates.adas.adas_ionisation import ADAS_DIR, read_adf11, scd_adas
from KN1DPy.rates.amjuel.h4_ion_h0_data import (
    COEFFICIENTS,
    DENSITY_MAX_M3,
    DENSITY_MIN_M3,
    MODEL,
    REACTION_IDENTIFIER,
    SOURCE_AUTHOR,
    SOURCE_SECTION,
    SOURCE_VERSION,
    TEMPERATURE_MAX_EV,
    TEMPERATURE_MIN_EV,
)
from KN1DPy.rates.amjuel.sigmav_ion_h0 import sigmav_ion_h0_amjuel
from KN1DPy.rates.collrad.collrad_sigmav_ion_h0 import collrad_sigmav_ion_h0
from KN1DPy.rates.janev.sigmav_ion_h0 import sigmav_ion_h0 as sigmav_ion_h0_janev
from KN1DPy.rates.johnson_hinnov.johnson_hinnov import Johnson_Hinnov


ROOT_DIR = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = ROOT_DIR / "Results" / "amjuel_h4_verification"
PRIMARY_DENSITY_M3 = 1.0e19
TEMPERATURES_EV = np.geomspace(1.0, 4000.0, 401)
DENSITY_SWEEP_M3 = (1.0e12, 1.0e14, 1.0e16, 1.0e19, 1.0e22, 1.0e24)
ERROR_DENSITIES_M3 = (1.0e14, 1.0e16, 1.0e19, 1.0e22)
MODEL_LABELS = {
    "ADAS SCD": "adas_scd",
    "Johnson-Hinnov": "johnson_hinnov",
    "COLLRAD": "collrad",
    "Janev": "janev",
}


def _save_figure(fig, output_dir: Path, stem: str) -> None:
    fig.tight_layout()
    fig.savefig(output_dir / f"{stem}.png", dpi=200, bbox_inches="tight")
    fig.savefig(output_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _rates_at_density(
    electron_density_m3: float,
    temperatures_ev: np.ndarray,
    johnson_hinnov: Johnson_Hinnov,
) -> dict[str, np.ndarray]:
    density = np.full(temperatures_ev.shape, electron_density_m3, dtype=float)
    return {
        "AMJUEL H.4 2.1.5": sigmav_ion_h0_amjuel(density, temperatures_ev),
        "ADAS SCD": scd_adas(density, temperatures_ev),
        "Johnson-Hinnov": johnson_hinnov.jhs_coef(
            density, temperatures_ev, no_null=True
        ),
        "COLLRAD": collrad_sigmav_ion_h0(density, temperatures_ev),
        "Janev": sigmav_ion_h0_janev(temperatures_ev),
    }


def _direct_reference(ne_m3: float, te_ev: float) -> float:
    """Direct scalar double sum, independent of the production polynomial helper."""
    density = min(max(ne_m3, DENSITY_MIN_M3), DENSITY_MAX_M3)
    log_density = math.log(density / 1.0e14)
    log_temperature = math.log(te_ev)
    log_rate = math.fsum(
        float(COEFFICIENTS[t_power, n_power])
        * log_temperature**t_power
        * log_density**n_power
        for t_power in range(COEFFICIENTS.shape[0])
        for n_power in range(COEFFICIENTS.shape[1])
    )
    return math.exp(log_rate) * 1.0e-6


def _write_comparison_figure(
    output_dir: Path,
    temperatures_ev: np.ndarray,
    rates: dict[str, np.ndarray],
    johnson_hinnov_max_te_ev: float,
) -> list[dict]:
    fig, axis = plt.subplots(figsize=(8.5, 5.5))
    for label, values in rates.items():
        axis.loglog(temperatures_ev, values, label=label)
    axis.set(
        xlabel="Electron temperature $T_e$ (eV)",
        ylabel=r"Ionization rate coefficient (m$^3$ s$^{-1}$)",
        title=rf"Hydrogen ionization coefficients at $n_e={PRIMARY_DENSITY_M3:.0e}$ m$^{{-3}}$",
        xlim=(1.0, 4000.0),
    )
    axis.grid(True, which="both", alpha=0.25)
    axis.legend()
    axis.axvspan(johnson_hinnov_max_te_ev, 4000.0, color="0.9", zorder=-1)
    axis.text(
        0.99,
        0.02,
        "Shading: Johnson–Hinnov temperatures clipped above its "
        f"{johnson_hinnov_max_te_ev:.3g} eV knot limit",
        transform=axis.transAxes,
        ha="right",
        va="bottom",
        fontsize=8,
    )
    _save_figure(fig, output_dir, "ionization_rate_comparison")

    rows = []
    for index, temperature in enumerate(temperatures_ev):
        row = {
            "temperature_eV": temperature,
            "electron_density_m3": PRIMARY_DENSITY_M3,
        }
        row.update(
            {MODEL_LABELS.get(label, "amjuel"): values[index] for label, values in rates.items()}
        )
        rows.append(row)
    _write_csv(
        output_dir / "ionization_rate_comparison.csv",
        [
            "temperature_eV",
            "electron_density_m3",
            "amjuel",
            "adas_scd",
            "johnson_hinnov",
            "collrad",
            "janev",
        ],
        rows,
    )
    return rows


def _write_density_figure(
    output_dir: Path, temperatures_ev: np.ndarray
) -> list[dict]:
    fig, axis = plt.subplots(figsize=(8.5, 5.5))
    rows = []
    for requested_density in DENSITY_SWEEP_M3:
        fit_density = min(
            max(requested_density, DENSITY_MIN_M3), DENSITY_MAX_M3
        )
        values = sigmav_ion_h0_amjuel(requested_density, temperatures_ev)
        if requested_density < DENSITY_MIN_M3:
            limit_label = " (corona limit)"
        elif requested_density > DENSITY_MAX_M3:
            limit_label = " (LTE limit)"
        else:
            limit_label = ""
        axis.loglog(
            temperatures_ev,
            values,
            label=rf"$n_e={requested_density:.0e}$ m$^{{-3}}${limit_label}",
        )
        rows.extend(
            {
                "electron_density_requested_m3": requested_density,
                "electron_density_fit_m3": fit_density,
                "temperature_eV": temperature,
                "rate_coefficient_m3_s": value,
            }
            for temperature, value in zip(temperatures_ev, values)
        )

    axis.set(
        xlabel="Electron temperature $T_e$ (eV)",
        ylabel=r"AMJUEL ionization rate coefficient (m$^3$ s$^{-1}$)",
        title="AMJUEL H.4 2.1.5 density dependence",
        xlim=(1.0, 4000.0),
    )
    axis.grid(True, which="both", alpha=0.25)
    axis.legend(ncol=2, fontsize=8)
    _save_figure(fig, output_dir, "amjuel_density_sweep")
    _write_csv(
        output_dir / "amjuel_density_sweep.csv",
        [
            "electron_density_requested_m3",
            "electron_density_fit_m3",
            "temperature_eV",
            "rate_coefficient_m3_s",
        ],
        rows,
    )
    return rows


def _write_difference_figure(
    output_dir: Path,
    temperatures_ev: np.ndarray,
    rates: dict[str, np.ndarray],
    johnson_hinnov_max_te_ev: float,
) -> list[dict]:
    amjuel = rates["AMJUEL H.4 2.1.5"]
    fig, axis = plt.subplots(figsize=(8.5, 5.5))
    rows = []
    for label, values in rates.items():
        if label == "AMJUEL H.4 2.1.5":
            continue
        differences = (values / amjuel - 1.0) * 100.0
        axis.semilogx(temperatures_ev, differences, label=label)
        rows.extend(
            {
                "temperature_eV": temperature,
                "electron_density_m3": PRIMARY_DENSITY_M3,
                "model": label,
                "model_rate_m3_s": model_rate,
                "amjuel_rate_m3_s": amjuel_rate,
                "relative_difference_percent": difference,
            }
            for temperature, model_rate, amjuel_rate, difference in zip(
                temperatures_ev, values, amjuel, differences
            )
        )

    axis.axhline(0.0, color="black", linewidth=0.8)
    axis.axvspan(johnson_hinnov_max_te_ev, 4000.0, color="0.9", zorder=-1)
    axis.set_yscale("symlog", linthresh=1.0)
    axis.set(
        xlabel="Electron temperature $T_e$ (eV)",
        ylabel="(Model / AMJUEL − 1) × 100 (%)",
        title=rf"Model differences at $n_e={PRIMARY_DENSITY_M3:.0e}$ m$^{{-3}}$",
        xlim=(1.0, 4000.0),
    )
    axis.grid(True, which="both", alpha=0.25)
    axis.legend()
    axis.text(
        0.99,
        0.02,
        "Differences compare distinct model data; shaded region marks JH temperature clipping",
        transform=axis.transAxes,
        ha="right",
        va="bottom",
        fontsize=8,
    )
    _save_figure(fig, output_dir, "relative_model_differences")
    _write_csv(
        output_dir / "relative_model_differences.csv",
        [
            "temperature_eV",
            "electron_density_m3",
            "model",
            "model_rate_m3_s",
            "amjuel_rate_m3_s",
            "relative_difference_percent",
        ],
        rows,
    )
    return rows


def _write_numerical_error_figure(
    output_dir: Path, temperatures_ev: np.ndarray
) -> list[dict]:
    fig, axis = plt.subplots(figsize=(8.5, 5.5))
    rows = []
    for density in ERROR_DENSITIES_M3:
        production = sigmav_ion_h0_amjuel(density, temperatures_ev)
        reference = np.array(
            [_direct_reference(density, temperature) for temperature in temperatures_ev]
        )
        relative_error = np.abs(production - reference) / np.abs(reference)
        axis.loglog(
            temperatures_ev,
            np.maximum(relative_error * 100.0, 1.0e-15),
            label=rf"$n_e={density:.0e}$ m$^{{-3}}$",
        )
        rows.extend(
            {
                "electron_density_m3": density,
                "temperature_eV": temperature,
                "production_rate_m3_s": production_value,
                "direct_sum_reference_m3_s": reference_value,
                "relative_error_percent": error * 100.0,
            }
            for temperature, production_value, reference_value, error in zip(
                temperatures_ev, production, reference, relative_error
            )
        )

    axis.set(
        xlabel="Electron temperature $T_e$ (eV)",
        ylabel="Absolute relative numerical error (%)",
        title="Production AMJUEL evaluator vs direct 81-term double sum",
        xlim=(1.0, 4000.0),
    )
    axis.grid(True, which="both", alpha=0.25)
    axis.legend()
    axis.text(
        0.99,
        0.02,
        "Display floor 1e-15%; CSV retains unmodified relative errors",
        transform=axis.transAxes,
        ha="right",
        va="bottom",
        fontsize=8,
    )
    _save_figure(fig, output_dir, "amjuel_numerical_relative_error")
    _write_csv(
        output_dir / "amjuel_numerical_relative_error.csv",
        [
            "electron_density_m3",
            "temperature_eV",
            "production_rate_m3_s",
            "direct_sum_reference_m3_s",
            "relative_error_percent",
        ],
        rows,
    )
    return rows


def _validity_summary(johnson_hinnov: Johnson_Hinnov) -> str:
    adas = read_adf11(ADAS_DIR / "scd12_h.dat")
    return "\n".join(
        [
            f"- AMJUEL H.4: {TEMPERATURE_MIN_EV:g}–{TEMPERATURE_MAX_EV:g} eV; "
            f"density fit {DENSITY_MIN_M3:.0e}–{DENSITY_MAX_M3:.0e} m^-3, "
            "with corona/LTE boundary limiting behavior.",
            f"- ADAS SCD: {adas['Te'][0]:g}–{adas['Te'][-1]:g} eV; "
            f"{adas['ne'][0] * 1e6:.3g}–{adas['ne'][-1] * 1e6:.3g} m^-3; "
            "out-of-grid coordinates are clipped by the existing interpolator.",
            f"- Johnson–Hinnov: {np.exp(johnson_hinnov.tknot.min()):g}–"
            f"{np.exp(johnson_hinnov.tknot.max()):g} eV; density "
            f"{np.exp(johnson_hinnov.dknot.min()):.3g}–"
            f"{np.exp(johnson_hinnov.dknot.max()):.3g} m^-3; "
            "the comparison uses no_null=True, which clips out-of-range inputs.",
            "- COLLRAD table: approximately 0.0631–5.01e4 eV and "
            "1e16–1e23 m^-3; its table indices are clipped at both edges.",
            "- Janev fit: 0.1–2.01e4 eV; density independent; the existing "
            "implementation clips temperatures outside its fit range.",
        ]
    )


def _write_summary(
    output_dir: Path,
    johnson_hinnov: Johnson_Hinnov,
    relative_rows: list[dict],
    error_rows: list[dict],
) -> None:
    lines = [
        "# AMJUEL H.4 hydrogen-ionization scientific verification",
        "",
        f"Source: {SOURCE_AUTHOR}, AMJUEL {SOURCE_VERSION}, {SOURCE_SECTION} "
        f"reaction {REACTION_IDENTIFIER}; {MODEL}.",
        f"Comparison: electron temperature 1–4000 eV, primary density "
        f"{PRIMARY_DENSITY_M3:.0e} m^-3. Coefficients are in m^3 s^-1.",
        "",
        "## Validity and clipping",
        "",
        _validity_summary(johnson_hinnov),
        "",
        "## Observations",
        "",
        "The five curves compare distinct published or bundled reaction models. "
        "Their differences represent model/data choices, not errors in the "
        "AMJUEL implementation. Figure 3 reports signed percentage difference "
        "(model / AMJUEL − 1) × 100; it is not an accuracy estimate.",
    ]
    for model in MODEL_LABELS:
        values = np.array(
            [
                row["relative_difference_percent"]
                for row in relative_rows
                if row["model"] == model
            ]
        )
        lines.append(
            f"- {model}: signed difference spans {values.min():.4g}% to "
            f"{values.max():.4g}% over the plotted temperatures; maximum "
            f"absolute difference is {np.max(np.abs(values)):.4g}%."
        )

    relative_errors = np.array(
        [row["relative_error_percent"] for row in error_rows], dtype=float
    )
    max_error_row = max(error_rows, key=lambda row: row["relative_error_percent"])
    lines.extend(
        [
            "",
            "Figure 4 compares the production evaluator with an independent "
            "direct 81-term double sum over the stored source coefficients. "
            f"The maximum relative numerical difference is "
            f"{np.max(relative_errors):.4g}% at "
            f"T_e={max_error_row['temperature_eV']:.6g} eV and "
            f"n_e={max_error_row['electron_density_m3']:.0e} m^-3. This "
            "roundoff-level difference is distinct from the scientific "
            "differences in Figure 3.",
            "",
            "## Files",
            "",
            "Each figure is saved as both PNG and PDF, with a matching CSV. "
            "All outputs are in this directory.",
            "",
        ]
    )
    (output_dir / "scientific_summary.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )


def generate_verification(output_dir: Path = DEFAULT_OUTPUT_DIR) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    johnson_hinnov = Johnson_Hinnov()
    johnson_hinnov_max_te_ev = float(np.exp(johnson_hinnov.tknot.max()))
    rates = _rates_at_density(
        PRIMARY_DENSITY_M3, TEMPERATURES_EV, johnson_hinnov
    )
    _write_comparison_figure(
        output_dir, TEMPERATURES_EV, rates, johnson_hinnov_max_te_ev
    )
    _write_density_figure(output_dir, TEMPERATURES_EV)
    relative_rows = _write_difference_figure(
        output_dir, TEMPERATURES_EV, rates, johnson_hinnov_max_te_ev
    )
    error_rows = _write_numerical_error_figure(output_dir, TEMPERATURES_EV)
    _write_summary(output_dir, johnson_hinnov, relative_rows, error_rows)
    return output_dir


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help=f"directory for figures and tables (default: {DEFAULT_OUTPUT_DIR})",
    )
    args = parser.parse_args()
    output_dir = generate_verification(args.output_dir)
    print(f"AMJUEL H.4 verification outputs: {output_dir.resolve()}")


if __name__ == "__main__":
    main()
