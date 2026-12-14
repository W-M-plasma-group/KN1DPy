"""Verify and compare the AMJUEL H.4 hydrogen recombination evaluator."""

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from KN1DPy.rates.adas.adas_ionisation import ADAS_DIR, acd_adas, read_adf11
from KN1DPy.rates.amjuel.h4_rec_h1s_data import (
    COEFFICIENTS,
    DENSITY_MAX_M3,
    DENSITY_MIN_M3,
    MODEL,
    REACTION_IDENTIFIER,
    SOURCE_AUTHOR,
    SOURCE_MAX_RELATIVE_ERROR_PERCENT,
    SOURCE_MEAN_RELATIVE_ERROR_PERCENT,
    SOURCE_PDF_PAGE,
    SOURCE_PRINTED_PAGE,
    SOURCE_REFERENCE,
    SOURCE_SECTION,
    SOURCE_VERSION,
    TEMPERATURE_MAX_EV,
    TEMPERATURE_MIN_EV,
)
from KN1DPy.rates.amjuel.sigmav_rec_h1s import sigmav_rec_h1s_amjuel
from KN1DPy.rates.janev.sigmav_rec_h1s import sigmav_rec_h1s
from KN1DPy.rates.johnson_hinnov.johnson_hinnov import Johnson_Hinnov


ROOT_DIR = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = ROOT_DIR / "Results" / "amjuel_h4_recombination_verification"
PRIMARY_DENSITY_M3 = 1.0e19
TEMPERATURES_EV = np.geomspace(1.0, 4000.0, 401)
DENSITY_SWEEP_M3 = np.geomspace(1.0e12, 1.0e24, 121)
DENSITY_FIT_TEMPERATURES_EV = (10.0, 100.0, 800.0)
ERROR_DENSITIES_M3 = (1.0e14, 1.0e16, 1.0e19, 1.0e22)
MODEL_LABELS = {
    "ADAS ACD": "adas_acd",
    "Johnson–Hinnov": "johnson_hinnov",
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
        "AMJUEL H.4 2.1.8": sigmav_rec_h1s_amjuel(density, temperatures_ev),
        "ADAS ACD": acd_adas(density, temperatures_ev),
        "Johnson–Hinnov": johnson_hinnov.jhalpha_coef(
            density, temperatures_ev, no_null=True
        ),
        "Janev": sigmav_rec_h1s(temperatures_ev),
    }


def _direct_reference(ne_m3: float, te_ev: float) -> float:
    """Evaluate the coefficient matrix by an independent direct double sum."""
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
        ylabel=r"Effective recombination coefficient (m$^3$ s$^{-1}$)",
        title=rf"Hydrogen recombination at $n_e={PRIMARY_DENSITY_M3:.0e}$ m$^{{-3}}$",
        xlim=(1.0, 4000.0),
    )
    axis.grid(True, which="both", alpha=0.25)
    axis.legend()
    axis.axvspan(johnson_hinnov_max_te_ev, 4000.0, color="0.9", zorder=-1)
    axis.text(
        0.99,
        0.02,
        "Shading: Johnson–Hinnov values clipped above its "
        f"{johnson_hinnov_max_te_ev:.3g} eV knot limit",
        transform=axis.transAxes,
        ha="right",
        va="bottom",
        fontsize=8,
    )
    _save_figure(fig, output_dir, "recombination_rate_comparison")

    rows = []
    for index, temperature in enumerate(temperatures_ev):
        row = {
            "temperature_eV": temperature,
            "electron_density_m3": PRIMARY_DENSITY_M3,
        }
        row.update(
            {
                MODEL_LABELS.get(label, "amjuel"): values[index]
                for label, values in rates.items()
            }
        )
        rows.append(row)
    _write_csv(
        output_dir / "recombination_rate_comparison.csv",
        [
            "temperature_eV",
            "electron_density_m3",
            "amjuel",
            "adas_acd",
            "johnson_hinnov",
            "janev",
        ],
        rows,
    )
    return rows


def _model_density_rates(
    model: str,
    density: np.ndarray,
    temperature_ev: float,
    johnson_hinnov: Johnson_Hinnov,
) -> np.ndarray:
    temperature = np.full(density.shape, temperature_ev, dtype=float)
    if model == "AMJUEL H.4 2.1.8":
        return sigmav_rec_h1s_amjuel(density, temperature)
    if model == "ADAS ACD":
        return acd_adas(density, temperature)
    if model == "Johnson–Hinnov":
        return johnson_hinnov.jhalpha_coef(density, temperature, no_null=True)
    if model == "Janev":
        return np.full(density.shape, sigmav_rec_h1s(temperature_ev))
    raise ValueError(f"Unknown recombination model: {model}")


def _write_density_figure(
    output_dir: Path,
    johnson_hinnov: Johnson_Hinnov,
    adas_ne_min_m3: float,
    adas_ne_max_m3: float,
) -> list[dict]:
    density = DENSITY_SWEEP_M3
    models = (
        ("AMJUEL H.4 2.1.8", DENSITY_MIN_M3, DENSITY_MAX_M3),
        ("ADAS ACD", adas_ne_min_m3, adas_ne_max_m3),
        (
            "Johnson–Hinnov",
            float(np.exp(johnson_hinnov.dknot.min())),
            float(np.exp(johnson_hinnov.dknot.max())),
        ),
        ("Janev", None, None),
    )
    colors = ("tab:blue", "tab:orange", "tab:green")
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)
    rows = []
    for axis, (model, lower_limit, upper_limit) in zip(axes.flat, models):
        if lower_limit is not None:
            axis.axvspan(1.0e12, lower_limit, color="0.93", zorder=-1)
            axis.axvspan(upper_limit, 1.0e24, color="0.93", zorder=-1)
        for temperature_ev, color in zip(DENSITY_FIT_TEMPERATURES_EV, colors):
            rates = _model_density_rates(
                model, density, temperature_ev, johnson_hinnov
            )
            axis.loglog(
                density,
                rates,
                color=color,
                label=rf"$T_e={temperature_ev:g}$ eV",
            )
            rows.extend(
                {
                    "model": model,
                    "electron_density_requested_m3": requested_density,
                    "temperature_eV": temperature_ev,
                    "rate_coefficient_m3_s": rate,
                    "fit_density_min_m3": lower_limit,
                    "fit_density_max_m3": upper_limit,
                }
                for requested_density, rate in zip(density, rates)
            )
        axis.set_title(model)
        axis.grid(True, which="both", alpha=0.25)
        if lower_limit is not None:
            axis.text(
                0.02,
                0.03,
                "Shaded: density coordinate clipped",
                transform=axis.transAxes,
                fontsize=7,
            )
        axis.legend(fontsize=8)

    for axis in axes[:, 0]:
        axis.set_ylabel(r"Coefficient (m$^3$ s$^{-1}$)")
    for axis in axes[-1, :]:
        axis.set_xlabel(r"Electron density $n_e$ (m$^{-3}$)")
    fig.suptitle("Hydrogen recombination density dependence")
    _save_figure(fig, output_dir, "recombination_density_dependence")
    _write_csv(
        output_dir / "recombination_density_dependence.csv",
        [
            "model",
            "electron_density_requested_m3",
            "temperature_eV",
            "rate_coefficient_m3_s",
            "fit_density_min_m3",
            "fit_density_max_m3",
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
    amjuel = rates["AMJUEL H.4 2.1.8"]
    fig, axis = plt.subplots(figsize=(8.5, 5.5))
    rows = []
    for label, values in rates.items():
        if label == "AMJUEL H.4 2.1.8":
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
        "Differences compare model data; shading marks Johnson–Hinnov clipping",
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


def _write_numerical_error_figure(output_dir: Path) -> list[dict]:
    fig, axis = plt.subplots(figsize=(8.5, 5.5))
    rows = []
    for density in ERROR_DENSITIES_M3:
        production = sigmav_rec_h1s_amjuel(density, TEMPERATURES_EV)
        reference = np.array(
            [_direct_reference(density, temperature) for temperature in TEMPERATURES_EV]
        )
        relative_error = np.abs(production - reference) / np.abs(reference)
        axis.loglog(
            TEMPERATURES_EV,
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
                TEMPERATURES_EV, production, reference, relative_error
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


def _model_validity_summary(
    johnson_hinnov: Johnson_Hinnov,
    adas_temperature_min_ev: float,
    adas_temperature_max_ev: float,
    adas_density_min_m3: float,
    adas_density_max_m3: float,
) -> list[str]:
    jh_temperature_min_ev = float(np.exp(johnson_hinnov.tknot.min()))
    jh_temperature_max_ev = float(np.exp(johnson_hinnov.tknot.max()))
    jh_density_min_m3 = float(np.exp(johnson_hinnov.dknot.min()))
    jh_density_max_m3 = float(np.exp(johnson_hinnov.dknot.max()))
    return [
        f"- AMJUEL H.4 fit: {TEMPERATURE_MIN_EV:g}–{TEMPERATURE_MAX_EV:g} eV, "
        f"{DENSITY_MIN_M3:.0e}–{DENSITY_MAX_M3:.0e} m^-3. The source identifies "
        "the lower-density extension as the corona limit; this evaluator clips "
        "density to both fit endpoints. Temperatures outside the fit are rejected.",
        f"- ADAS ACD: {adas_temperature_min_ev:g}–{adas_temperature_max_ev:g} eV, "
        f"{adas_density_min_m3:.3g}–{adas_density_max_m3:.3g} m^-3; the "
        "existing ADAS interpolator clips coordinates outside its table.",
        f"- Johnson–Hinnov: {jh_temperature_min_ev:g}–{jh_temperature_max_ev:g} eV, "
        f"{jh_density_min_m3:.3g}–{jh_density_max_m3:.3g} m^-3; the comparison "
        "uses no_null=True, clipping coordinates outside the knot limits.",
        "- Janev: 0.1–2.01e4 eV; density independent; the existing function "
        "clips temperatures outside its documented fit range.",
    ]


def _write_summary(
    output_dir: Path,
    validity: list[str],
    relative_rows: list[dict],
    error_rows: list[dict],
) -> None:
    lines = [
        "# AMJUEL H.4 hydrogen-recombination scientific verification",
        "",
        f"Source: {SOURCE_AUTHOR}, AMJUEL {SOURCE_VERSION}, {SOURCE_SECTION} "
        f"reaction {REACTION_IDENTIFIER}, {MODEL}; {SOURCE_REFERENCE}.",
        f"Source pages: PDF {SOURCE_PDF_PAGE}, printed {SOURCE_PRINTED_PAGE}. "
        "The source defines radiative plus three-body recombination to H(1s), "
        "not the Lyman-opaque or separate radiative-only reaction variants.",
        f"Comparison: electron temperature 1–4000 eV and primary density "
        f"{PRIMARY_DENSITY_M3:.0e} m^-3. Returned coefficients are plotted in m^3/s.",
        f"Published fit error: maximum {SOURCE_MAX_RELATIVE_ERROR_PERCENT:g}% "
        f"and mean {SOURCE_MEAN_RELATIVE_ERROR_PERCENT:g}%.",
        "",
        "## Validity and clipping",
        "",
        *validity,
        "",
        "## Observations",
        "",
        "The comparison curves represent distinct database/model results. "
        "Their differences are not numerical errors in the AMJUEL evaluator.",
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
            f"- {model}: signed difference (model / AMJUEL − 1) spans "
            f"{values.min():.4g}% to {values.max():.4g}%; the maximum absolute "
            f"difference is {np.max(np.abs(values)):.4g}%."
        )

    relative_errors = np.array(
        [row["relative_error_percent"] for row in error_rows], dtype=float
    )
    max_error_row = max(error_rows, key=lambda row: row["relative_error_percent"])
    lines.extend(
        [
            "",
            "The numerical-error figure compares the production evaluator with "
            "an independent direct 81-term sum of the stored source coefficients. "
            f"The maximum relative numerical difference is "
            f"{np.max(relative_errors):.4g}% at "
            f"T_e={max_error_row['temperature_eV']:.6g} eV and "
            f"n_e={max_error_row['electron_density_m3']:.0e} m^-3.",
            "",
            "The Johnson–Hinnov comparison uses its existing coefficient method, "
            "which the kinetic solver combines with electron and ion densities. "
            "That method's docstring reports units of m^-6 s^-1, while the solver "
            "uses it as a rate coefficient in the density-product source. The "
            "comparison follows the solver's returned-value convention; the "
            "source-unit discrepancy remains unresolved.",
            "",
            "## Files",
            "",
            "Four PNG/PDF figure pairs and four CSV data files are saved in this "
            "directory. This script uses no AMJUEL PDF access.",
            "",
        ]
    )
    (output_dir / "scientific_summary.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )


def generate_verification(output_dir: Path = DEFAULT_OUTPUT_DIR) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    johnson_hinnov = Johnson_Hinnov()
    adas_data = read_adf11(ADAS_DIR / "acd12_h.dat")
    adas_temperature_min_ev = float(adas_data["Te"][0])
    adas_temperature_max_ev = float(adas_data["Te"][-1])
    adas_density_min_m3 = float(adas_data["ne"][0] * 1.0e6)
    adas_density_max_m3 = float(adas_data["ne"][-1] * 1.0e6)
    johnson_hinnov_max_te_ev = float(np.exp(johnson_hinnov.tknot.max()))
    rates = _rates_at_density(
        PRIMARY_DENSITY_M3, TEMPERATURES_EV, johnson_hinnov
    )
    _write_comparison_figure(
        output_dir, TEMPERATURES_EV, rates, johnson_hinnov_max_te_ev
    )
    _write_density_figure(
        output_dir,
        johnson_hinnov,
        adas_density_min_m3,
        adas_density_max_m3,
    )
    relative_rows = _write_difference_figure(
        output_dir, TEMPERATURES_EV, rates, johnson_hinnov_max_te_ev
    )
    error_rows = _write_numerical_error_figure(output_dir)
    validity = _model_validity_summary(
        johnson_hinnov,
        adas_temperature_min_ev,
        adas_temperature_max_ev,
        adas_density_min_m3,
        adas_density_max_m3,
    )
    _write_summary(
        output_dir, validity, relative_rows, error_rows
    )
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
    print(f"AMJUEL H.4 recombination outputs: {output_dir.resolve()}")


if __name__ == "__main__":
    main()
