"""Summarize the diagnostic-enabled NUM-015 C-Mod resolution experiment."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import readsav

from KN1DPy.common import constants as CONST
from KN1DPy.make_dvr_dvx import VSpace_Differentials


NVS = (6, 12, 18, 24)
MODELS = ("legacy", "profile")
TARGETS = np.array([0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0])
FIELDS = {
    "atomic_H": {
        "nH": "m^-3", "TH": "eV", "GammaxH": "m^-2 s^-1",
        "qxH_total": "W m^-2", "Sion": "m^-3 s^-1",
        "SRecomb": "m^-3 s^-1", "NetHSource": "m^-3 s^-1",
        "RxHCX": "N m^-3", "EHCX": "W m^-3",
    },
    "molecular_H2": {
        "nH2": "m^-3", "TH2": "eV", "GammaxH2": "m^-2 s^-1",
        "qxH2_total": "W m^-2", "SH": "m^-3 s^-1", "SP": "m^-3 s^-1",
        "Sloss": "m^-3 s^-1", "RxH2CX": "N m^-3", "EH2CX": "W m^-3",
    },
}
LABELS = {
    "atomic_H": ("KN1D_H.npz", "xH", "fH"),
    "molecular_H2": ("KN1D_H2.npz", "xH2", "fH2"),
}
LOG_METRICS = {
    "wall_vbar_error": "KN1D => VbarM_error:",
    "wall_maxwell_temperature_eV": "KN1D => TWall Maxwellian:",
    "wall_half_maxwell_temperature_eV": "KN1D => TWall Half Maxwellian:",
    "global_hydrogen_flux": "Normalized Hydrogen Flux Error:",
    "global_h2_h_momentum": "Normalized H2 <-> H Momentum Transfer Error:",
    "atomic_cx_momentum": "Kinetic_H =>  Maximum normalized momentum transfer error in CX collision operator:",
    "molecular_cx_momentum": "Kinetic_H2 =>  Maximum normalized momentum transfer error in CX collision operator:",
    "atomic_hh_particle": "Maximum H_H_EL  particle conservation error:",
    "atomic_hh_momentum": "Maximum H_H_EL  x-momentum conservation error:",
    "atomic_hh_energy": "Maximum H_H_EL  total energy conservation error:",
    "molecular_h2h2_particle": "Maximum H2_H2_EL particle conservation error:",
    "molecular_h2h2_momentum": "Maximum H2_H2_EL x-momentum conservation error:",
    "molecular_h2h2_energy": "Maximum H2_H2_EL total energy conservation error:",
    "atomic_vx0_moment": "Maximum fH vx^0 moment error:",
    "atomic_vx2_moment": "Maximum fH vx^2 moment error:",
    "molecular_vx0_moment": "Maximum fH2 vx^ 0  moment error:",
    "molecular_vx2_moment": "Maximum fH2 vx^ 2  moment error:",
    "atomic_Q_total_error": "Maximum QH_total error =",
    "molecular_Q_total_error": "Maximum QH2_total error =",
}


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def load_npz(path):
    with np.load(path, allow_pickle=False) as archive:
        return {key: archive[key] for key in archive.files}


def metric(a, b):
    scale = max(float(np.max(np.abs(a))), float(np.max(np.abs(b))))
    return 100 * float(np.max(np.abs(a - b))) / scale if scale else 0.0


def save_fig(fig, out, stem):
    for extension in ("png", "pdf"):
        fig.savefig(out / f"{stem}.{extension}", dpi=180, bbox_inches="tight")
    plt.close(fig)


def main(root, fixed_directory, output_name):
    out = root / output_name
    out.mkdir(exist_ok=False)
    runs = {}
    grid_rows, node_rows, target_rows, diag_rows, tail_rows, negative_rows = [], [], [], [], [], []
    for spatial in ("adaptive", "fixed"):
        for nv in NVS:
            for model in MODELS:
                directory = (root if spatial == "adaptive" else fixed_directory) / f"{model}_h2nv{nv}"
                metadata = json.loads((directory / "metadata.json").read_text(encoding="utf-8"))
                if metadata["status"] != "complete":
                    raise ValueError(f"Incomplete run {directory}")
                input_file = Path(metadata["input_file"])
                if hashlib.sha256(input_file.read_bytes()).hexdigest() != metadata["input_sha256"]:
                    raise ValueError(f"Input source changed: {input_file}")
                mu = float(np.asarray(readsav(input_file)["mu"]).squeeze())
                log = (directory / "simulation.log").read_text(encoding="utf-8")
                diagnostics = {}
                for key, label in LOG_METRICS.items():
                    hits = [line for line in log.splitlines() if label in line]
                    if not hits:
                        raise ValueError(f"Missing diagnostic {label} in {directory}")
                    diagnostics[key] = float(hits[-1].split(label, 1)[1].strip())
                diag_rows.append(dict(spatial=spatial, convention=model, h2_nv=nv,
                                      elapsed_seconds=metadata["elapsed_seconds"],
                                      truncate=metadata["truncate"],
                                      iterations=metadata["iterations"],
                                      final_delta=metadata["final_delta"], **diagnostics))
                for species, (filename, coordinate, distribution) in LABELS.items():
                    data = load_npz(directory / "raw" / filename)
                    state = load_npz(directory / f"{species}_state.npz")
                    for field in (coordinate, distribution, *FIELDS[species]):
                        if not np.all(np.isfinite(data[field])):
                            raise ValueError(f"Nonfinite {field} in {directory}")
                    v = state["vr_m_s"]
                    spacing = np.diff(np.r_[0.0, v])
                    vs = VSpace_Differentials(state["vr_normalized"], state["vx_normalized"])
                    distribution_values = data[distribution]
                    f = np.abs(distribution_values)
                    weight = vs.volume[:, :, None] * f
                    speed_sq = vs.vmag_squared[:, :, None]
                    mask = ((state["vr_normalized"][:, None] >= 0.9 * state["vr_normalized"][-1])
                            | (np.abs(state["vx_normalized"])[None, :] >= 0.9 * state["vr_normalized"][-1]))
                    density_sum = np.sum(weight, axis=(0, 1))
                    energy_sum = np.sum(weight * speed_sq, axis=(0, 1))
                    tail_density = np.sum(weight * mask[:, :, None], axis=(0, 1)) / density_sum
                    tail_energy = np.sum(weight * speed_sq * mask[:, :, None], axis=(0, 1)) / energy_sum
                    if not np.all(np.isfinite(tail_density)) or not np.all(np.isfinite(tail_energy)):
                        raise ValueError(f"Nonfinite edge weights in {directory}")
                    negative_weight = np.sum(
                        np.maximum(-distribution_values, 0) * vs.volume[:, :, None],
                        axis=(0, 1),
                    ) / density_sum
                    negative_index = int(np.argmax(negative_weight))
                    density_field = "nH" if species == "atomic_H" else "nH2"
                    negative_rows.append(dict(
                        spatial=spatial, convention=model, h2_nv=nv, species=species,
                        minimum_over_maximum_absolute=float(distribution_values.min() / f.max()),
                        negative_cell_fraction=float(np.mean(distribution_values < 0)),
                        max_local_negative_weight_fraction=float(negative_weight.max()),
                        negative_velocity_cell_fraction_at_max=float(
                            np.mean(distribution_values[:, :, negative_index] < 0)),
                        x_at_max_m=float(data[coordinate][negative_index]),
                        density_at_max_over_peak=float(
                            data[density_field][negative_index] / np.max(data[density_field])),
                    ))
                    tail_rows.append(dict(spatial=spatial, convention=model, h2_nv=nv,
                                          species=species,
                                          max_edge_density_weight=float(tail_density.max()),
                                          max_edge_energy_weight=float(tail_energy.max())))
                    grid_rows.append(dict(
                        spatial=spatial, convention=model, h2_nv=nv, species=species,
                        spatial_nodes=len(state["x"]), x_max_m=float(state["x"][-1]),
                        tnorm_eV=float(state["Tnorm_eV"]), vth_m_s=float(state["vth_m_s"]),
                        vr_nodes=len(v), vx_nodes=len(state["vx_m_s"]),
                        min_node_m_s=float(v[0]), max_node_m_s=float(v[-1]),
                        radial_outer_cell_m_s=float(vs.vr_right_bound[-1] * state["vth_m_s"]),
                        min_spacing_m_s=float(spacing.min()), max_spacing_m_s=float(spacing.max()),
                    ))
                    for index, value in enumerate(v):
                        node_rows.append(dict(spatial=spatial, convention=model, h2_nv=nv,
                                              species=species, index=index,
                                              radial_speed_m_s=float(value),
                                              spacing_from_previous_m_s=float(spacing[index])))
                    if species == "molecular_H2":
                        # The mesh uses mu*m_H for E0 targets, not the H2 molecular mass.
                        node_energy = 0.5 * mu * CONST.H_MASS * v**2 / CONST.Q
                        for target in TARGETS:
                            index = int(np.argmin(np.abs(node_energy - target)))
                            target_rows.append(dict(
                                spatial=spatial, convention=model, h2_nv=nv,
                                target_eV=float(target), node_energy_eV=float(node_energy[index]),
                                relative_error=float(abs(node_energy[index] - target) / target),
                                radial_speed_m_s=float(v[index])))
                    runs[spatial, nv, model, species] = (state, data)

    profile_rows, difference_rows = [], []
    for spatial in ("adaptive", "fixed"):
        for species, (_, coordinate, _) in LABELS.items():
            groups = [runs[spatial, nv, model, species] for nv in NVS for model in MODELS]
            lower = max(float(data[coordinate][0]) for _, data in groups)
            upper = min(float(data[coordinate][-1]) for _, data in groups)
            grid = np.linspace(lower, upper, 201)
            interpolated = {}
            for nv in NVS:
                for model in MODELS:
                    _, data = runs[spatial, nv, model, species]
                    for field, units in FIELDS[species].items():
                        values = np.interp(grid, data[coordinate], data[field])
                        interpolated[nv, model, field] = values
                        for x, value in zip(grid, values):
                            profile_rows.append(dict(spatial=spatial, convention=model,
                                                     h2_nv=nv, species=species, field=field,
                                                     units=units, x_m=x, value=value))
            for field, units in FIELDS[species].items():
                for nv in NVS:
                    a, b = interpolated[nv, "legacy", field], interpolated[nv, "profile", field]
                    difference_rows.append(dict(
                        spatial=spatial, species=species, field=field, units=units,
                        comparison="legacy_vs_profile", h2_nv=nv,
                        max_abs_difference=float(np.max(np.abs(a - b))),
                        peak_scaled_percent=metric(a, b)))
                    for model in MODELS:
                        reference = interpolated[24, model, field]
                        current = interpolated[nv, model, field]
                        difference_rows.append(dict(
                            spatial=spatial, species=species, field=field, units=units,
                            comparison=f"{model}_vs_own_nv24", h2_nv=nv,
                            max_abs_difference=float(np.max(np.abs(reference - current))),
                            peak_scaled_percent=metric(reference, current)))

    for name, rows in (("grid_summary.csv", grid_rows), ("velocity_nodes.csv", node_rows),
                       ("energy_targets.csv", target_rows), ("diagnostics.csv", diag_rows),
                       ("edge_weights.csv", tail_rows), ("negative_values.csv", negative_rows),
                       ("profiles.csv", profile_rows),
                       ("profile_differences.csv", difference_rows)):
        write_csv(out / name, rows)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for model in MODELS:
        for nv in NVS:
            state, _ = runs["fixed", nv, model, "molecular_H2"]
            vr = state["vr_m_s"]
            axes[0].plot(np.arange(len(vr)), vr / 1e3, marker=".", label=f"{model}, nv={nv}")
            axes[1].plot(vr / 1e3, np.diff(np.r_[0, vr]) / 1e3, marker=".")
    axes[0].set(xlabel="Radial node index", ylabel="Radial speed (km/s)")
    axes[1].set(xlabel="Radial speed (km/s)", ylabel="Previous-node spacing (km/s)", yscale="log")
    axes[0].legend(fontsize=7, ncol=2)
    fig.suptitle("C-Mod fixed spatial mesh: physical H2 velocity grids")
    save_fig(fig, out, "velocity_grids")

    fig, axes = plt.subplots(2, 3, figsize=(12, 7))
    selected = [("molecular_H2", "nH2"), ("molecular_H2", "TH2"),
                ("molecular_H2", "GammaxH2"), ("atomic_H", "Sion"),
                ("molecular_H2", "RxH2CX"), ("molecular_H2", "EH2CX")]
    for ax, (species, field) in zip(axes.flat, selected):
        coord = LABELS[species][1]
        for model, linestyle in (("legacy", "-"), ("profile", "--")):
            for nv, color in ((6, "tab:blue"), (24, "tab:orange")):
                _, data = runs["fixed", nv, model, species]
                ax.plot(data[coord] * 100, data[field], linestyle, color=color,
                        label=f"{model}, nv={nv}")
        ax.set(xlabel="x (cm)", ylabel=f"{field} ({FIELDS[species][field]})")
    axes.flat[0].legend(fontsize=7)
    fig.suptitle("C-Mod fixed spatial mesh: selected physical outputs")
    fig.tight_layout()
    save_fig(fig, out, "physical_profiles")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for species, field in selected:
        for spatial, style in (("fixed", "-o"), ("adaptive", "--x")):
            rows = [r for r in difference_rows if r["spatial"] == spatial
                    and r["species"] == species and r["field"] == field
                    and r["comparison"] == "legacy_vs_profile"]
            axes[0 if spatial == "fixed" else 1].plot(
                NVS, [r["peak_scaled_percent"] for r in rows], style, label=field)
    titles = []
    for spatial, label in (("fixed", "Fixed spatial mesh"), ("adaptive", "Generated spatial mesh")):
        tolerances = {r["truncate"] for r in diag_rows if r["spatial"] == spatial}
        if len(tolerances) != 1:
            raise ValueError(f"Inconsistent truncation thresholds for {spatial}: {tolerances}")
        titles.append(f"{label} (truncate={tolerances.pop():g})")
    for ax, title in zip(axes, titles):
        ax.set(xlabel="H2 base grid resolution nv", ylabel="Legacy/profile difference (% of pair peak)",
               title=title)
        ax.legend(fontsize=7)
        ax.grid(alpha=0.25)
    fig.suptitle("Resolution and spatial-mesh sensitivity; finite domains differ")
    fig.tight_layout()
    save_fig(fig, out, "normalization_differences")

    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for model, style in (("legacy", "-o"), ("profile", "--s")):
        rows = [r for r in diag_rows if r["spatial"] == "fixed" and r["convention"] == model]
        axes[0].plot(NVS, [r["global_hydrogen_flux"] for r in rows], style, label=model)
        axes[1].plot(NVS, [r["global_h2_h_momentum"] for r in rows], style, label=model)
        axes[2].plot(NVS, [r["elapsed_seconds"] for r in rows], style, label=model)
    axes[0].set(xlabel="H2 base grid nv", ylabel="Normalized residual", yscale="log",
                title="Global hydrogen flux")
    axes[1].set(xlabel="H2 base grid nv", ylabel="Normalized mismatch", yscale="log",
                title="H2/H momentum exchange")
    axes[2].set(xlabel="H2 base grid nv", ylabel="Wall time (s)",
                title="Solver and output, one thread")
    for ax in axes:
        ax.grid(alpha=0.25)
        ax.legend()
    fig.suptitle("Fixed-spatial-mesh diagnostics")
    fig.tight_layout()
    save_fig(fig, out, "diagnostics_and_cost")

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for model, style in (("legacy", "-o"), ("profile", "--s")):
        rows = [r for r in diag_rows if r["spatial"] == "fixed" and r["convention"] == model]
        negative = [r for r in negative_rows if r["spatial"] == "fixed"
                    and r["convention"] == model and r["species"] == "atomic_H"]
        axes[0].plot(NVS, [100 * r["wall_vbar_error"] for r in rows], style, label=model)
        axes[1].plot(NVS, [100 * r["max_local_negative_weight_fraction"] for r in negative],
                     style, label=model)
    axes[0].set(xlabel="H2 base grid nv", ylabel="Existing VbarM error (%)",
                title="Wall half-Maxwellian")
    axes[1].set(xlabel="H2 base grid nv", ylabel="Maximum local negative weight (%)",
                title="Atomic distribution")
    for ax in axes:
        ax.grid(alpha=0.25)
        ax.legend()
    fig.tight_layout()
    save_fig(fig, out, "wall_and_positivity")
    print(f"CSV and figures written to {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--fixed-directory", type=Path, required=True)
    parser.add_argument("--output-name", default="analysis_tight")
    args = parser.parse_args()
    main(args.root.resolve(), args.fixed_directory.resolve(), args.output_name)
