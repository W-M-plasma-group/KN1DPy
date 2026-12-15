"""Reconstruct C-Mod molecular product channels and their velocity moments."""

import argparse
import csv
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from KN1DPy.common import constants
from KN1DPy.kinetic_h2 import KineticH2
from KN1DPy.make_dvr_dvx import VSpace_Differentials


REACTIONS = (2, 3, 4, 5, 6, 7, 8, 10)
MULTIPLICITY = {2: 2, 3: 2, 4: 1, 5: 2, 6: 2, 7: 1, 8: 1, 10: 2}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with np.load(args.run / "H2_grid.npz") as grid:
        x, vr, vx, te, ne = (grid[k].copy() for k in ("x", "vr", "vx", "Te", "ne"))
        rates, tnorm, vth = grid["reaction_coefficients"].copy(), float(grid["Tnorm"]), float(grid["vth"])
    with np.load(args.run / "H_grid.npz") as grid:
        x_h, vr_h, vx_h, tnorm_h, vth_h = (
            grid["x"].copy(), grid["vr"].copy(), grid["vx"].copy(),
            float(grid["Tnorm"]), float(grid["vth"]))
    with np.load(args.run / "raw" / "KN1D_H2.npz") as raw:
        nh2, nhp, th2, thp = (raw[k].copy() for k in ("nH2", "nHP", "TH2", "THP"))
        saved_fsh = raw["fSH"].copy()
    with np.load(args.run / "raw" / "KN1D_input.npz") as raw:
        mu = float(raw["mu"])

    volume = VSpace_Differentials(vr, vx).volume
    mag2 = vr[:, None] ** 2 + vx[None, :] ** 2
    nfc, eave, emax, emin = KineticH2._generate_h_source_table(
        SimpleNamespace(nx=x.size, mesh=SimpleNamespace(Te=te)))
    reconstructed = np.zeros_like(saved_fsh)
    rows = []
    energy_by_reaction = {}
    source_by_reaction = {}
    for reaction in REACTIONS:
        index = nfc[reaction]
        total_energy = np.zeros(x.size)
        source_rate = (
            ne * (nh2 if reaction <= 6 else nhp)
            * rates[:, reaction] * MULTIPLICITY[reaction]
        )
        population_temp = th2 if reaction <= 6 else thp
        for k in range(x.size):
            tfc = 0.25 * (emax[k, index] - emin[k, index]) / tnorm
            vfc = np.sqrt(eave[k, index] / tnorm)
            argument = -(np.sqrt(mag2) - vfc + 1.5 * tfc / vfc) ** 2 / (
                tfc + 0.5 * population_temp[k] / tnorm
            )
            f = np.exp(np.maximum(argument, -80))
            f /= np.sum(f * volume)
            total_energy[k] = tnorm * np.sum(f * volume * mag2)
            reconstructed[:, :, k] += source_rate[k] * f
            rows.append({
                "reaction": reaction, "x_m": float(x[k]),
                "parent": "H2" if reaction <= 6 else "H2+",
                "fc_mean_eV": float(eave[k, index]),
                "mean_atomic_kinetic_energy_eV": float(total_energy[k]),
                "particle_source_m3_s": float(source_rate[k]),
            })
        energy_by_reaction[reaction] = total_energy
        source_by_reaction[reaction] = source_rate
    difference = float(np.max(np.abs(reconstructed - saved_fsh)))
    peak = float(np.max(np.abs(saved_fsh)))
    if difference > 5e-12 * peak:
        raise ValueError(f"Channel reconstruction differs from solver fSH: {difference / peak}")

    density = np.sum(saved_fsh * volume[:, :, None], axis=(0, 1))
    energy_direct = tnorm * np.sum(saved_fsh * volume[:, :, None] * mag2[:, :, None], axis=(0, 1)) / density
    combined_rate = sum(source_by_reaction.values())
    combined_energy = sum(source_by_reaction[r] * energy_by_reaction[r] for r in REACTIONS) / combined_rate
    np.testing.assert_allclose(energy_direct, combined_energy, rtol=2e-13, atol=1e-12)
    with np.load(args.run / "first_fSHA_source.npz") as captured:
        captured_f = captured["f"][:, :, 0]
        captured_vr, captured_vx = captured["vr"], captured["vx"]
        captured_tnorm = float(captured["Tnorm"])
        radial_edges = np.concatenate((
            [0.0], 0.5 * (captured_vr[:-1] + captured_vr[1:]),
            [captured_vr[-1] + 0.5 * (captured_vr[-1] - captured_vr[-2])],
        ))
        axial_edges = np.concatenate((
            [captured_vx[0] - 0.5 * (captured_vx[1] - captured_vx[0])],
            0.5 * (captured_vx[:-1] + captured_vx[1:]),
            [captured_vx[-1] + 0.5 * (captured_vx[-1] - captured_vx[-2])],
        ))
        independent_volume = (
            np.pi * np.diff(radial_edges**2)[:, None] * np.diff(axial_edges)[None, :]
        )
        weights = captured_f * independent_volume
        captured_rate = float(np.sum(weights))
        captured_mean_vx = float(vth * np.sum(weights * captured_vx[None, :]) / captured_rate)
        captured_energy = float(
            0.5 * mu * constants.H_MASS * vth**2 / constants.Q
            * np.sum(weights * (captured_vr[:, None] ** 2 + captured_vx[None, :] ** 2))
            / captured_rate
        )
        np.testing.assert_allclose(captured_energy, captured["target_energy_source"][0], rtol=2e-13)
        np.testing.assert_allclose(captured_tnorm, tnorm, rtol=0, atol=0)
    valid_x = x_h[(x_h >= x[0]) & (x_h <= x[-1])]
    minimum_energy = tnorm_h * (vr_h[0] ** 2 + np.min(np.abs(vx_h)) ** 2)
    for row in rows:
        k = int(np.searchsorted(x, row["x_m"]))
        row["fraction_of_mixture"] = float(source_by_reaction[row["reaction"]][k] / combined_rate[k])
    summary = {
        "mu": mu, "atomic_mass_kg": mu * constants.H_MASS,
        "molecular_mass_kg": 2 * mu * constants.H_MASS,
        "source_vth_m_s": vth, "source_Tnorm_eV": tnorm,
        "atomic_Tnorm_eV": tnorm_h,
        "first_captured_source_rate_m3_s": captured_rate,
        "first_captured_mean_vx_m_s": captured_mean_vx,
        "first_captured_atomic_energy_eV": captured_energy,
        "first_captured_source_momentum_N_m3": captured_rate * mu * constants.H_MASS * captured_mean_vx,
        "first_captured_source_energy_W_m3": captured_rate * constants.Q * captured_energy,
        "atomic_vth_m_s": vth_h,
        "first_final_source_mixture_energy_eV": float(energy_direct[0]),
        "target_grid_energy_floor_eV": float(minimum_energy),
        "channel_reconstruction_maximum_relative_to_peak": difference / peak,
        "channel_mixture_energy_max_abs_difference_eV": float(np.max(np.abs(energy_direct - combined_energy))),
        "channel_infeasible_target_counts_in_overlap": {
            str(r): int(np.count_nonzero(np.interp(valid_x, x, energy_by_reaction[r]) < minimum_energy))
            for r in REACTIONS
        },
        "overlap_atomic_nodes": int(valid_x.size),
    }
    molecular_capture = args.run / "first_fH2A_source.npz"
    if molecular_capture.exists():
        with np.load(molecular_capture) as captured:
            radial, axial = captured["vr"], captured["vx"]
            re = np.concatenate(([0.0], (radial[:-1] + radial[1:]) / 2,
                                 [radial[-1] + (radial[-1] - radial[-2]) / 2]))
            xe = np.concatenate(([axial[0] - (axial[1] - axial[0]) / 2],
                                 (axial[:-1] + axial[1:]) / 2,
                                 [axial[-1] + (axial[-1] - axial[-2]) / 2]))
            weighted = captured["f"][:, :, 0] * np.pi * np.diff(re**2)[:, None] * np.diff(xe)[None, :]
            molecular_density = float(np.sum(weighted))
            molecular_mean_vx = float(vth * np.sum(weighted * axial[None, :]) / molecular_density)
            reference_energy = float(
                0.5 * mu * constants.H_MASS * vth**2 / constants.Q
                * np.sum(weighted * (radial[:, None]**2 + axial[None, :]**2))
                / molecular_density
            )
            np.testing.assert_allclose(reference_energy, captured["target_energy_source"][0], rtol=2e-13)
            summary.update({
                "first_molecular_density_m3": molecular_density,
                "first_molecular_mean_vx_m_s": molecular_mean_vx,
                "first_molecular_energy_reference_mass_eV": reference_energy,
                "first_molecular_physical_energy_eV": 2 * reference_energy,
            })
    with (args.output / "source_channels.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    (args.output / "source_reconstruction.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
    for reaction in REACTIONS:
        axes[0].plot(x, energy_by_reaction[reaction], label=f"R{reaction}")
        axes[1].plot(x, source_by_reaction[reaction] / combined_rate, label=f"R{reaction}")
    axes[0].plot(x, energy_direct, color="black", linewidth=2, label="Mixture")
    axes[0].axhline(minimum_energy, color="black", linestyle="--", label="H-grid minimum")
    axes[0].set(xlabel="x (m)", ylabel="Mean atomic energy (eV)", title="Product-channel energies")
    axes[1].set(xlabel="x (m)", ylabel="Fraction of H source", yscale="log",
                title="Product-channel source fractions")
    axes[0].legend(fontsize="x-small", ncol=2)
    axes[1].legend(fontsize="x-small", ncol=2)
    for suffix in (".png", ".pdf"):
        fig.savefig((args.output / "source_channels").with_suffix(suffix), dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
