"""Quantify the approved low-energy H.3 clipping convention.

Run from the repository root with:
    .venv\\Scripts\\python.exe -m scripts.assess_hydhel_simple_cx_clipping

The comparison uses physical ion and neutral energies for H/D, maps them to
the 1-amu HYDHEL reference arguments, and compares clipped H.3 with an H.1
Maxwellian average at the unclipped arguments. The beam energy is relative to
local ion flow, not neutral birth energy. This is an implementation assessment,
not a published HYDHEL validity range.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from KN1DPy.common import constants as CONST
from KN1DPy.rates.hydhel import sigmav_cx_h0_hydhel_h3
from scripts.plot_hydhel_h2_h3_cx import _h1_maxwellian_average


OUTPUT_DIR = Path("Results/hydhel_simple_cx_clipping")
AMU_KG = 1.66053906660e-27
TEMPERATURES_EV = (0.3, 0.5, 1.0, 5.0, 10.0)
PHYSICAL_BEAM_ENERGIES_EV = (0.0, 0.01, 0.1, 1.0)
CLIP_BOUNDS_EV = (0.1, 20100.0)


def build_rows() -> list[dict[str, float | int | str]]:
    rows = []
    for isotope, mu in (("H", 1), ("D", 2)):
        mass_ratio = AMU_KG / (mu * CONST.H_MASS)
        for physical_temperature in TEMPERATURES_EV:
            temperature_ref = physical_temperature * mass_ratio
            temperature_used = float(
                np.clip(temperature_ref, *CLIP_BOUNDS_EV)
            )
            for physical_beam_energy in PHYSICAL_BEAM_ENERGIES_EV:
                energy_ref = physical_beam_energy * mass_ratio
                energy_used = float(np.clip(energy_ref, *CLIP_BOUNDS_EV))
                h1_rate, h1_error = _h1_maxwellian_average(
                    temperature_ref,
                    energy_ref,
                )
                h3_rate = sigmav_cx_h0_hydhel_h3(
                    temperature_used,
                    energy_used,
                )
                rows.append(
                    {
                        "isotope": isotope,
                        "mu": mu,
                        "physical_ion_temperature_eV": physical_temperature,
                        "physical_beam_energy_relative_to_ion_flow_eV": physical_beam_energy,
                        "unclipped_hydhel_temperature_argument_eV": temperature_ref,
                        "unclipped_hydhel_beam_energy_argument_eV": energy_ref,
                        "used_hydhel_temperature_argument_eV": temperature_used,
                        "used_hydhel_beam_energy_argument_eV": energy_used,
                        "h1_maxwellian_rate_m3_s": h1_rate,
                        "h1_quadrature_error_estimate_m3_s": h1_error,
                        "clipped_h3_rate_m3_s": h3_rate,
                        "h3_relative_difference_from_h1_percent": 100.0
                        * (h3_rate / h1_rate - 1.0),
                    }
                )
    return rows


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = build_rows()
    path = OUTPUT_DIR / "clipping_assessment.csv"
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} comparison cases to {path}")
    print("Maximum absolute H.3/H.1 difference by isotope and physical Ti:")
    for isotope in ("H", "D"):
        for temperature in TEMPERATURES_EV:
            selected = [
                row
                for row in rows
                if row["isotope"] == isotope
                and row["physical_ion_temperature_eV"] == temperature
            ]
            maximum = max(
                abs(float(row["h3_relative_difference_from_h1_percent"]))
                for row in selected
            )
            zero_beam = next(
                row
                for row in selected
                if row["physical_beam_energy_relative_to_ion_flow_eV"] == 0.0
            )
            print(
                f"{isotope}, Ti={temperature:g} eV: "
                f"max |difference|={maximum:.6g}%; "
                f"zero-beam difference="
                f"{float(zero_beam['h3_relative_difference_from_h1_percent']):+.6g}%"
            )


if __name__ == "__main__":
    main()
