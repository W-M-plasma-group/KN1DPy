from __future__ import annotations

import csv
import json
import tomllib
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
RUNS = OUT / "runs"
FIELDS = {
    "nH": ("xH", "Atomic density [m⁻³]", True),
    "nH2": ("xH2", "Molecular density [m⁻³]", True),
    "GammaxH": ("xH", "Atomic particle flux [m⁻² s⁻¹]", False),
    "GammaxH2": ("xH2", "Molecular particle flux [m⁻² s⁻¹]", False),
    "TH": ("xH", "Atomic temperature [eV]", False),
    "TH2": ("xH2", "Molecular temperature [eV]", False),
    "qxH_total": ("xH", "Atomic total kinetic-energy flux [W m⁻²]", False),
    "qxH2_total": ("xH2", "Molecular total kinetic-energy flux [W m⁻²]", False),
    "QH_total": ("xH", "Atomic total energy source [W m⁻³]", False),
    "NetHSource": ("xH", "Atomic net particle source [m⁻³ s⁻¹]", False),
    "Sion": ("xH", "Atomic ionization source [m⁻³ s⁻¹]", False),
    "SideWallH": ("xH", "Atomic wall loss [m⁻³ s⁻¹]", False),
    "nHP": ("xH2", "Molecular-ion density [m⁻³]", True),
    "THP": ("xH2", "Molecular-ion temperature [eV]", False),
    "SH": ("xH2", "Atomic source from molecular solver [m⁻³ s⁻¹]", False),
    "SP": ("xH2", "Proton source from molecular solver [m⁻³ s⁻¹]", False),
    "Lyman": ("xH", "Lyman emissivity [m⁻³ s⁻¹]", False),
    "Balmer": ("xH", "Balmer emissivity [m⁻³ s⁻¹]", False),
}
SAMPLE_MM = (0, 1, 2, 3, 5, 8, 10)
ATOMIC_SAMPLE_MM = (15, 20, 25, 30)


def load_runs():
    result = []
    for path in sorted(RUNS.glob("*/*/profiles.npz")):
        resolution = path.parents[1].name
        nominal_h, nominal_h2 = (int(value) for value in resolution.split("_"))
        method = "restricted_hybrid" if path.parent.name == "hybrid" else path.parent.name
        with np.load(path) as archive:
            profiles = {key: np.asarray(archive[key]) for key in archive.files}
        metadata = json.loads((path.parent / "metadata.json").read_text(encoding="utf-8"))
        grids = np.load(path.parent / "actual_velocity_spatial_grids.npz")
        result.append({
            "resolution": resolution,
            "nominal_h": nominal_h,
            "nominal_h2": nominal_h2,
            "method": method,
            "profiles": profiles,
            "metadata": metadata,
            "grids": {key: np.asarray(grids[key]) for key in grids.files
                                  if key.endswith(("_vr", "_vx", "_x", "_vth"))},
        })
    return result


def trapz(y, x):
    return float(np.trapezoid(y, x))


def profile_error_metrics(reference_x, reference, comparison_x, comparison):
    reference_x = np.asarray(reference_x, dtype=float)
    reference = np.asarray(reference, dtype=float)
    comparison_x = np.asarray(comparison_x, dtype=float)
    comparison = np.asarray(comparison, dtype=float)
    left = max(reference_x[0], comparison_x[0])
    right = min(reference_x[-1], comparison_x[-1])
    if not right > left:
        raise ValueError("Profiles have no positive-length common spatial domain")
    knots = np.unique(np.concatenate((
        [left, right],
        reference_x[(reference_x >= left) & (reference_x <= right)],
        comparison_x[(comparison_x >= left) & (comparison_x <= right)],
    )))
    ref = np.interp(knots, reference_x, reference)
    comp = np.interp(knots, comparison_x, comparison)
    difference = comp - ref
    dx = np.diff(knots)
    d0, d1 = difference[:-1], difference[1:]
    abs0, abs1 = np.abs(d0), np.abs(d1)
    same_sign_area = 0.5 * dx * (abs0 + abs1)
    crossing_area = (0.5 * dx * (d0*d0 + d1*d1)
                     / np.maximum(abs0 + abs1, np.finfo(float).tiny))
    abs_area = np.where(d0 * d1 < 0.0, crossing_area, same_sign_area).sum()
    square_area = np.sum(dx * (d0*d0 + d0*d1 + d1*d1) / 3.0)
    length = right - left
    e1 = float(abs_area / length)
    e2 = float(np.sqrt(max(0.0, square_area / length)))
    einf = float(np.max(np.abs(difference)))
    r0, r1 = ref[:-1], ref[1:]
    rabs0, rabs1 = np.abs(r0), np.abs(r1)
    ref_same_sign_area = 0.5 * dx * (rabs0 + rabs1)
    ref_crossing_area = (0.5 * dx * (r0*r0 + r1*r1)
                         / np.maximum(rabs0 + rabs1, np.finfo(float).tiny))
    ref_abs_area = float(np.sum(np.where(r0 * r1 < 0.0, ref_crossing_area, ref_same_sign_area)))
    ref_square_area = float(np.sum(dx * (r0**2 + r0*r1 + r1**2) / 3.0))
    ref_e1 = ref_abs_area / length
    ref_e2 = float(np.sqrt(max(0.0, ref_square_area / length)))
    ref_peak = float(np.max(np.abs(ref)))
    return {
        "common_domain_start_m": left, "common_domain_end_m": right,
        "common_union_knot_count": int(knots.size),
        "E1_mean_absolute_difference": e1,
        "E2_rms_difference": e2,
        "Einf_max_absolute_difference": einf,
        "reference_E1_mean_absolute": ref_e1,
        "reference_E2_rms": ref_e2,
        "relative_L1": e1 / ref_e1 if ref_e1 > 0.0 else float("nan"),
        "relative_RMS": e2 / ref_e2 if ref_e2 > 0.0 else float("nan"),
        "reference_peak_scale": ref_peak,
        "Einf_over_reference_peak": einf / ref_peak if ref_peak > 0.0 else float("nan"),
    }


def interpolate_no_extrapolation(x, y, target):
    target = np.asarray(target, dtype=float)
    valid = (target >= x[0]) & (target <= x[-1])
    values = np.full(target.shape, np.nan, dtype=float)
    values[valid] = np.interp(target[valid], x, y)
    return values


def make_summaries(runs):
    summary_path = OUT / "dimensional_summary.csv"
    sample_path = OUT / "common_position_samples.csv"
    rows, samples = [], []
    for run in runs:
        p, m, grids = run["profiles"], run["metadata"], run["grids"]
        xh, xh2 = p["xH"], p["xH2"]
        nh, nh2, sion = p["nH"], p["nH2"], p["Sion"]
        ia, im = int(np.argmax(nh)), int(np.argmax(nh2))
        ision = int(np.argmax(sion))
        flux = p["GammaxH"]
        cross = np.flatnonzero(flux[:-1] * flux[1:] <= 0.0)
        reversal = (float(xh[cross[0]] - flux[cross[0]] *
                                  (xh[cross[0] + 1] - xh[cross[0]]) /
                                  (flux[cross[0] + 1] - flux[cross[0]]))
                            if cross.size and flux[cross[0] + 1] != flux[cross[0]] else np.nan)
        atomic_vr, atomic_vx = grids["atomic_vr"], grids["atomic_vx"]
        molecular_vr, molecular_vx = grids["molecular_vr"], grids["molecular_vx"]
        row = {
            "resolution": run["resolution"], "method": run["method"],
            "nominal_h": run["nominal_h"], "nominal_h2": run["nominal_h2"],
            "atomic_nvr": len(atomic_vr), "atomic_nvx": len(atomic_vx),
            "atomic_Nv": len(atomic_vr) * len(atomic_vx),
            "atomic_nx": len(xh), "molecular_nvr": len(molecular_vr),
            "molecular_nvx": len(molecular_vx),
            "molecular_Nv": len(molecular_vr) * len(molecular_vx),
            "molecular_nx": len(xh2),
            "atomic_vr_min": float(atomic_vr.min()), "atomic_vr_max": float(atomic_vr.max()),
            "atomic_vx_min": float(atomic_vx.min()), "atomic_vx_max": float(atomic_vx.max()),
            "atomic_dvr_min": float(np.diff(atomic_vr).min()),
            "atomic_dvr_max": float(np.diff(atomic_vr).max()),
            "atomic_dvx_min": float(np.diff(atomic_vx).min()),
            "atomic_dvx_max": float(np.diff(atomic_vx).max()),
            "molecular_vr_min": float(molecular_vr.min()), "molecular_vr_max": float(molecular_vr.max()),
            "molecular_vx_min": float(molecular_vx.min()), "molecular_vx_max": float(molecular_vx.max()),
            "molecular_dvr_min": float(np.diff(molecular_vr).min()),
            "molecular_dvr_max": float(np.diff(molecular_vr).max()),
            "molecular_dvx_min": float(np.diff(molecular_vx).min()),
            "molecular_dvx_max": float(np.diff(molecular_vx).max()),
            "atomic_xmin_m": float(xh.min()), "atomic_xmax_m": float(xh.max()),
            "atomic_dx_min_m": float(np.diff(xh).min()), "atomic_dx_max_m": float(np.diff(xh).max()),
            "molecular_dx_min_m": float(np.diff(xh2).min()), "molecular_dx_max_m": float(np.diff(xh2).max()),
            "atomic_peak_density_m3": float(nh[ia]), "atomic_peak_position_mm": float(xh[ia] * 1000),
            "molecular_wall_density_m3": float(nh2[0]),
            "molecular_peak_density_m3": float(nh2[im]),
            "molecular_peak_position_mm": float(xh2[im] * 1000),
            "atomic_inventory_m2": trapz(nh, xh), "molecular_inventory_m2": trapz(nh2, xh2),
            "ionization_peak_m3s": float(sion[ision]), "ionization_peak_position_mm": float(xh[ision] * 1000),
            "ionization_integral_m2s": trapz(sion, xh),
            "atomic_peak_temperature_eV": float(np.nanmax(p["TH"])),
            "molecular_peak_temperature_eV": float(np.nanmax(p["TH2"])),
            "atomic_flux_reversal_position_mm": reversal * 1000 if np.isfinite(reversal) else np.nan,
            "runtime_s": m["total_seconds"],
            "peak_working_set_gib": m["memory"]["process_peak_working_set_gib"],
            "outer_iterations": m["coupled_iterations"],
            "convergence_status": m["coupled_convergence_status"],
            "production_source_sha256": m["production_source_sha256"],
            "density_residual": m["coupled_density_residual"], "wall_residual": m["coupled_wall_residual"],
            "atomic_generation_counts": json.dumps(m.get("atomic_generation_counts", [])),
            "molecular_generation_counts": json.dumps(m.get("molecular_generation_counts", [])),
            "atomic_kernel_builds": m.get("atomic_center_kernel_build_calls", 0),
            "molecular_kernel_builds": m.get("molecular_center_kernel_build_calls", 0),
            "atomic_kernel_memory_bytes": m.get("atomic_center_kernel_memory_bytes", 0),
            "molecular_kernel_memory_bytes": m.get("molecular_center_kernel_memory_bytes", 0),
            "atomic_kernel_build_seconds": m.get("atomic_center_kernel_build_seconds", 0.0),
            "molecular_kernel_build_seconds": m.get("molecular_center_kernel_build_seconds", 0.0),
            "warnings": json.dumps(m.get("warnings", [])),
        }
        rows.append(row)
        for quantity, xkey, positions in (
            ("nH", "xH", SAMPLE_MM + ATOMIC_SAMPLE_MM),
            ("nH2", "xH2", SAMPLE_MM),
            ("TH", "xH", SAMPLE_MM + ATOMIC_SAMPLE_MM),
            ("TH2", "xH2", SAMPLE_MM),
            ("GammaxH", "xH", SAMPLE_MM + ATOMIC_SAMPLE_MM),
            ("GammaxH2", "xH2", SAMPLE_MM),
            ("Sion", "xH", SAMPLE_MM + ATOMIC_SAMPLE_MM),
            ("nHP", "xH2", SAMPLE_MM),
        ):
            for pos in positions:
                value = interpolate_no_extrapolation(p[xkey] * 1000, p[quantity], [pos])[0]
                samples.append({"resolution": run["resolution"], "method": run["method"],
                                "quantity": quantity, "position_mm": pos, "value": value})
    for dest, data in ((summary_path, rows), (sample_path, samples)):
        with dest.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)
    return rows


def save_grid_archives(runs):
    source_config = tomllib.loads((OUT / "source_config.toml").read_text(encoding="utf-8"))
    for run in runs:
        run_dir = RUNS / run["resolution"] / run["method"]
        grid_path = run_dir / "velocity_spatial_grids.npz"
        np.savez_compressed(grid_path, **run["grids"])
        metadata = run["metadata"]
        effective = json.loads(json.dumps(source_config))
        effective.setdefault("numerical", {})["distribution_integration"] = metadata[
            "production_distribution_integration"
        ]
        effective.setdefault("kinetic_h", {})["mesh_size"] = run["nominal_h"]
        effective.setdefault("kinetic_h2", {})["mesh_size"] = run["nominal_h2"]
        effective.setdefault("collisions", {}).update({
            "SIMPLE_CX": False, "H_P_CX": True, "H2_P_CX": True,
        })
        effective["diagnostic_run"] = {
            "truncate": metadata["truncate"], "max_gen": metadata["max_gen"],
            "max_iter": metadata["max_iter"], "atomic_spacing_policy": "warn",
            "return_all_generations": True,
            "center_velocity_grid_matched_after_spatial_mesh_build": metadata[
                "center_velocity_grid_matched_after_spatial_mesh_build"
            ],
            "grid_alignment_energies_eV": metadata.get("grid_alignment_energies_eV"),
            "source_config": "../../../source_config.toml",
                        "input_profiles": "../../../cmod_test_in.sav",
            "velocity_spatial_grid_arrays": "velocity_spatial_grids.npz",
            "velocity_normalization_vth": {
                "atomic": float(run["grids"]["atomic_vth"]),
                "molecular": float(run["grids"]["molecular_vth"]),
            },
        }
        (run_dir / "effective_configuration.json").write_text(
            json.dumps(effective, indent=2), encoding="utf-8"
        )


def compare_profiles(runs):
    by_key = {(run["resolution"], run["method"]): run for run in runs}
    resolutions = sorted({run["resolution"] for run in runs}, key=lambda value: int(value.split("_")[0]))
    matched_rows, refinement_rows, finest_rows = [], [], []
    quantities = tuple(FIELDS)

    def comparison_row(base, reference, comparison):
        quantity = base["quantity"]
        return {**base, "quantity_units": FIELDS[quantity][1].rsplit("[", 1)[-1].rstrip("]"),
                **profile_error_metrics(
                    reference["x"], reference["y"], comparison["x"], comparison["y"]
                ), "interpolation": "linear_on_union_of_knots; exact_piecewise_linear_integrals"}

    for resolution in resolutions:
        center = by_key.get((resolution, "center"))
        hybrid = by_key.get((resolution, "restricted_hybrid"))
        if center is None or hybrid is None:
            continue
        for quantity in quantities:
            xkey = FIELDS[quantity][0]
            xc, xh = center["profiles"][xkey], hybrid["profiles"][xkey]
            matched_rows.append(comparison_row({
                "resolution": resolution, "quantity": quantity,
                "same_spatial_nodes": bool(np.array_equal(xc, xh)),
            }, {"x": xc, "y": center["profiles"][quantity]},
               {"x": xh, "y": hybrid["profiles"][quantity]}))

    for method in ("center", "restricted_hybrid"):
        completed = [by_key[(res, method)] for res in resolutions if (res, method) in by_key]
        finest = completed[-1]
        for current in completed:
            for quantity in quantities:
                xkey = FIELDS[quantity][0]
                finest_rows.append(comparison_row({
                    "method": method, "resolution": current["resolution"],
                    "reference_finest_resolution": finest["resolution"],
                    "quantity": quantity,
                }, {"x": finest["profiles"][xkey], "y": finest["profiles"][quantity]},
                   {"x": current["profiles"][xkey], "y": current["profiles"][quantity]}))
        for previous, current in zip(completed, completed[1:]):
            for quantity in quantities:
                xkey = FIELDS[quantity][0]
                refinement_rows.append(comparison_row({
                    "method": method, "from_resolution": previous["resolution"],
                    "to_resolution": current["resolution"], "quantity": quantity,
                }, {"x": previous["profiles"][xkey], "y": previous["profiles"][quantity]},
                   {"x": current["profiles"][xkey], "y": current["profiles"][quantity]}))
    outputs = (
        ("matched_center_hybrid.csv", matched_rows),
        ("refinement_convergence.csv", refinement_rows),
        ("finest_solution_comparison.csv", finest_rows),
    )
    for name, rows in outputs:
        if rows:
            with (OUT / name).open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)


def export_coupled_iteration_history(runs):
    rows = []
    for run in runs:
        history = run["metadata"].get("iteration_history", {}).get("molecular", [])
        for entry in history:
            peak_density = abs(float(entry.get("max_nH2", 0.0)))
            absolute_change = entry.get("density_change_max")
            relative_change = (
                float(absolute_change) / peak_density
                if absolute_change is not None and peak_density > 0.0 else None
            )
            rows.append({
                "resolution": run["resolution"], "method": run["method"],
                "compile_index": entry["compile_index"],
                "max_nH2_m-3": peak_density,
                "max_GammaxH2_m-2_s-1": entry.get("max_GammaxH2"),
                "absolute_density_change_m-3": absolute_change,
                "relative_density_change": relative_change,
            })
    if rows:
        with (OUT / "coupled_iteration_history.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    return rows


def verify_matched_grids(runs):
    rows = []
    for resolution in sorted({run["resolution"] for run in runs}, key=lambda value: int(value.split("_")[0])):
        pair = {run["method"]: run for run in runs if run["resolution"] == resolution}
        if "center" not in pair or "restricted_hybrid" not in pair:
            continue
        center, hybrid = pair["center"]["grids"], pair["restricted_hybrid"]["grids"]
        for key in sorted(set(center) | set(hybrid)):
            a, b = center.get(key), hybrid.get(key)
            same_shape = a is not None and b is not None and a.shape == b.shape
            equal = bool(same_shape and np.array_equal(a, b))
            rows.append({
                "resolution": resolution, "grid_array": key,
                "center_shape": None if a is None else json.dumps(a.shape),
                "hybrid_shape": None if b is None else json.dumps(b.shape),
                "bitwise_equal": equal,
                "max_absolute_difference": (
                    float(np.max(np.abs(a-b))) if same_shape and a.size else None
                ),
            })
    if rows:
        with (OUT / "matched_actual_grids.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    return rows


def plot_profiles(runs):
    by_key = {(r["resolution"], r["method"]): r for r in runs}
    resolutions = sorted({r["resolution"] for r in runs}, key=lambda value: int(value.split("_")[0]))
    for quantity, (xkey, ylabel, is_density) in FIELDS.items():
        for scale in (("linear", "log") if is_density else ("linear",)):
            fig, axes = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)
            panels = ((0, 0, "center", "CENTER sequence"),
                      (0, 1, "restricted_hybrid", "Restricted HYBRID sequence"),
                      (1, 0, "matched", "Matched-resolution comparison"),
                      (1, 1, "highest", "Highest completed matched pair"))
            for rr, cc, selection, title in panels:
                ax = axes[rr, cc]
                selected = []
                if selection in ("center", "restricted_hybrid"):
                    selected = [by_key[(res, selection)] for res in resolutions if (res, selection) in by_key]
                elif selection == "matched":
                    selected = [by_key[(res, method)] for res in resolutions
                                for method in ("center", "restricted_hybrid")
                                if (res, method) in by_key and
                                (res, "center") in by_key and (res, "restricted_hybrid") in by_key]
                else:
                    complete = [res for res in resolutions if (res, "center") in by_key and
                                (res, "restricted_hybrid") in by_key]
                    if complete:
                        selected = [by_key[(complete[-1], method)] for method in ("center", "restricted_hybrid")]
                for r in selected:
                    p = r["profiles"]
                    x = p[xkey] * 1000
                    y = p[quantity]
                    if "near10" in title:
                        mask = x <= 10
                        x, y = x[mask], y[mask]
                    ax.plot(x, y, marker=".", markersize=2.5, linewidth=1,
                            label=f'{r["resolution"]} {r["method"]}')
                ax.set_title(title)
                ax.set_xlabel("Position [mm]")
                ax.set_ylabel(ylabel)
                if scale == "log":
                    ax.set_yscale("log")
                ax.grid(True, alpha=0.25)
                if selected:
                    ax.legend(fontsize=7, ncol=2)
            fig.suptitle(f"{quantity} — dimensional profiles ({scale} scale)")
            fig.savefig(OUT / f"profile_{quantity}_{scale}.png", dpi=160)
            plt.close(fig)
            near, nearax = plt.subplots(figsize=(8, 5), constrained_layout=True)
            for r in runs:
                x = r["profiles"][xkey] * 1000
                mask = x <= 10
                nearax.plot(x[mask], r["profiles"][quantity][mask], marker=".", markersize=3,
                            linewidth=1, label=f'{r["resolution"]} {r["method"]}')
            nearax.set(xlim=(0, 10), xlabel="Position [mm]", ylabel=ylabel,
                       title=f"{quantity} near wall (actual nodes shown)")
            if scale == "log":
                nearax.set_yscale("log")
            nearax.grid(True, alpha=0.25)
            nearax.legend(fontsize=7, ncol=2)
            near.savefig(OUT / f"profile_{quantity}_{scale}_near10mm.png", dpi=160)
            plt.close(near)


def make_conservation_summaries():
    global_rows = list(csv.DictReader((OUT / "global_balance_summary.csv").open(encoding="utf-8")))
    global_specs = (
        ("particle", "particle_residual_{rep}_m-2_s-1", "particle_source_integral_{rep}_m-2_s-1", "particle_boundary_delta_{rep}_m-2_s-1"),
        ("momentum", "momentum_residual_{rep}_Pa", "momentum_source_integral_{rep}_Pa", "momentum_boundary_delta_{rep}_Pa"),
        ("energy", "energy_residual_{rep}_W_m-2", "energy_source_integral_{rep}_W_m-2", "energy_boundary_delta_{rep}_W_m-2"),
    )
    global_by_case_species = {
        (row["case"], row["method"], row["species"]): row for row in global_rows
    }
    normalized = []
    for row in global_rows:
        for representation in ("CENTER", "production_output", "reconstructed_output"):
            suffix = {"CENTER": "CENTER", "production_output": "production_output",
                      "reconstructed_output": "selected"}[representation]
            for quantity, residual_template, source_template, boundary_template in global_specs:
                residual = residual_template.format(rep=suffix)
                source = source_template.format(rep=suffix)
                boundary = boundary_template.format(rep=suffix)
                if not row.get(residual):
                    continue
                if row["species"] == "hydrogen_nuclei" and quantity == "particle":
                    h = global_by_case_species[(row["case"], row["method"], "H")]
                    h2 = global_by_case_species[(row["case"], row["method"], "H2")]
                    scale = max(
                        abs(float(h[boundary])) + 2.0*abs(float(h2[boundary])),
                        abs(float(h[source])) + 2.0*abs(float(h2[source])),
                        np.finfo(float).tiny,
                    )
                else:
                    scale = max(abs(float(row[source])), abs(float(row[boundary])), np.finfo(float).tiny)
                normalized.append({
                    "case": row["case"], "method": row["method"], "species": row["species"],
                    "representation": representation, "quantity": quantity,
                    "residual": float(row[residual]), "normalizing_scale": scale,
                    "normalized_absolute_residual": abs(float(row[residual]))/scale,
                })
    with (OUT / "normalized_global_conservation.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(normalized[0]))
        writer.writeheader(); writer.writerows(normalized)

    collision_rows = list(csv.DictReader((OUT / "collision_gain_loss_moments.csv").open(encoding="utf-8")))
    grouped = {}
    for row in collision_rows:
        key = (row["case"], row["method"], row["species"], row["operator"])
        item = grouped.setdefault(key, {"particle": [], "momentum": [], "energy": []})
        item["particle"].append(float(row["relative_particle_imbalance"]))
        for quantity, net, gain, loss in (
            ("momentum", "net_axial_momentum_N_m-3", "gain_axial_momentum_N_m-3", "loss_axial_momentum_N_m-3"),
            ("energy", "net_kinetic_energy_W_m-3", "gain_kinetic_energy_W_m-3", "loss_kinetic_energy_W_m-3"),
        ):
            scale = max(abs(float(row[gain])), abs(float(row[loss])), 1.0e-300)
            item[quantity].append(abs(float(row[net]))/scale)
    operator_rows = []
    for (case, method, species, operator), values in sorted(grouped.items()):
        entry = {"case": case, "method": method, "species": species, "operator": operator}
        for quantity, data in values.items():
            entry[quantity + "_mean_relative"] = float(np.mean(data))
            entry[quantity + "_max_relative"] = float(np.max(data))
        operator_rows.append(entry)
    with (OUT / "collision_conservation_summary.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(operator_rows[0]))
        writer.writeheader(); writer.writerows(operator_rows)

    fig, axes = plt.subplots(1, 3, figsize=(15, 5), constrained_layout=True)
    methods = ("center", "hybrid")
    species_labels = (("H", "atomic H"), ("H2", "molecular H₂"), ("hydrogen_nuclei", "H nuclei"))
    labels = (("particle", "Particle"), ("momentum", "Momentum"), ("energy", "Total kinetic energy"))
    for ax, (quantity, title) in zip(axes, labels):
        for method, marker in zip(methods, ("o", "s")):
            for species, species_label in species_labels:
                for representation, linestyle in (("CENTER", "-"), ("production_output", "--"), ("reconstructed_output", ":")):
                    selected = [r for r in normalized if r["quantity"] == quantity
                                and r["method"] == method and r["species"] == species
                                and r["representation"] == representation]
                    selected.sort(key=lambda r: int(r["case"].split("_")[0]))
                    ax.plot([int(r["case"].split("_")[0]) for r in selected],
                            [r["normalized_absolute_residual"] for r in selected],
                            marker=marker, linestyle=linestyle, linewidth=1,
                            label=f"{method} {species_label} " + {
                                "CENTER": "internal CENTER", "production_output": "production output",
                                "reconstructed_output": "additional reconstructed output",
                            }[representation])
        ax.set(xlabel="Nominal atomic mesh setting", ylabel="Normalized absolute residual", title=title)
        ax.set_yscale("log"); ax.grid(True, alpha=0.3); ax.legend(fontsize=7)
    fig.savefig(OUT / "global_conservation_diagnostics.png", dpi=160)
    plt.close(fig)
    return normalized, operator_rows


def plot_costs(rows):
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    for method, marker in (("center", "o"), ("restricted_hybrid", "s")):
        rr = sorted((r for r in rows if r["method"] == method), key=lambda r: r["nominal_h"])
        label = "CENTER" if method == "center" else "Restricted HYBRID"
        axes[0, 0].plot([r["atomic_Nv"] for r in rr], [r["runtime_s"] for r in rr], marker=marker, label=label)
        axes[0, 1].plot([r["nominal_h"] for r in rr], [r["runtime_s"] for r in rr], marker=marker, label=label)
        axes[1, 0].plot([r["nominal_h"] for r in rr], [r["atomic_inventory_m2"] for r in rr], marker=marker, label=label)
        axes[1, 1].plot([r["nominal_h"] for r in rr], [r["molecular_inventory_m2"] for r in rr], marker=marker, label=label)
    axes[0, 0].set(xlabel="Actual atomic velocity nodes Nv", ylabel="Runtime [s]", title="Runtime vs actual velocity nodes")
    axes[0, 1].set(xlabel="Nominal atomic mesh setting", ylabel="Runtime [s]", title="Runtime vs nominal resolution")
    axes[1, 0].set(xlabel="Nominal atomic mesh setting", ylabel="Atomic inventory [m⁻²]", title="Atomic inventory")
    axes[1, 1].set(xlabel="Nominal atomic mesh setting", ylabel="Molecular inventory [m⁻²]", title="Molecular inventory")
    for ax in axes.flat:
        ax.grid(True, alpha=0.25)
        ax.legend()
    fig.savefig(OUT / "grid_cost_inventory_summary.png", dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    quantities = (("atomic_peak_density_m3", "Atomic peak density [m⁻³]"),
                  ("molecular_wall_density_m3", "Molecular wall density [m⁻³]"),
                  ("atomic_inventory_m2", "Atomic inventory [m⁻²]"),
                  ("molecular_inventory_m2", "Molecular inventory [m⁻²]"))
    for ax, (field, label) in zip(axes.flat, quantities):
        for method, marker in (("center", "o"), ("restricted_hybrid", "s")):
            rr = [r for r in rows if r["method"] == method]
            ax.plot([r["runtime_s"] for r in rr], [r[field] for r in rr], marker=marker, label=method)
        ax.set(xlabel="Runtime [s]", ylabel=label, title=f"{label} vs runtime")
        ax.grid(True, alpha=0.25)
        ax.legend()
    fig.savefig(OUT / "principal_quantities_vs_runtime.png", dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(2, 1, figsize=(9, 9), constrained_layout=True)
    for method, marker in (("center", "o"), ("restricted_hybrid", "s")):
        rr = sorted((r for r in rows if r["method"] == method), key=lambda r: r["nominal_h"])
        axes[0].plot([r["nominal_h"] for r in rr], [r["atomic_peak_density_m3"] for r in rr], marker=marker, label=method)
        axes[1].plot([r["nominal_h"] for r in rr], [r["molecular_wall_density_m3"] for r in rr], marker=marker, label=method)
    axes[0].set(xlabel="Nominal atomic mesh setting", ylabel="Atomic peak density [m⁻³]")
    axes[1].set(xlabel="Nominal atomic mesh setting", ylabel="Molecular wall density [m⁻³]")
    for ax in axes:
        ax.grid(True, alpha=0.25)
        ax.legend()
    fig.savefig(OUT / "density_peaks_vs_resolution.png", dpi=160)
    plt.close(fig)


def main():
    runs = load_runs()
    if not runs:
        raise SystemExit("No completed run profiles found")
    manifest = json.loads((OUT / "source_manifest.json").read_text(encoding="utf-8"))
    mismatched = [run["resolution"] + "/" + run["method"] for run in runs
                  if run["metadata"].get("production_source_sha256") != manifest["production_source_sha256"]]
    if mismatched:
        raise ValueError("Run source fingerprints differ from frozen manifest: " + ", ".join(mismatched))
    rows = make_summaries(runs)
    compare_profiles(runs)
    history_rows = export_coupled_iteration_history(runs)
    matched_grids = verify_matched_grids(runs)
    normalized_conservation, operator_conservation = make_conservation_summaries()
    plot_profiles(runs)
    plot_costs(rows)
    print(json.dumps({
        "runs": len(runs),
        "source_sha256": manifest["production_source_sha256"],
        "matched_grid_arrays": len(matched_grids),
        "coupled_iteration_history_rows": len(history_rows),
        "normalized_conservation_rows": len(normalized_conservation),
        "collision_conservation_groups": len(operator_conservation),
        "all_pair_grids_bitwise_equal": all(row["bitwise_equal"] for row in matched_grids),
        "converged": sum(run["metadata"]["coupled_convergence_status"] == "density_converged" for run in runs),
    }, indent=2))


if __name__ == "__main__":
    main()
