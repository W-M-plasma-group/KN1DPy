from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import numpy as np
from scipy.io import readsav

from KN1DPy.common import constants as CONST
from KN1DPy.distribution_integration import (
    integrate_center_distribution, integrate_distribution_moments,
    integrate_half_space_flux, validate_distribution_integration_method,
)
from KN1DPy.make_dvr_dvx import VSpace_Differentials
STUDY = Path(__file__).resolve().parent
RERUNS = STUDY / "runs"
MU = int(readsav(str(ROOT / "examples" / "C-Mod" / "input" / "cmod_test_in.sav"))["mu"])


def _write_csv(path, rows):
    rows = list(rows)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _integral(a, radial_weights, axial_weights):
    return float(integrate_center_distribution(a, radial_weights, axial_weights))


def _moments(term, k, vr, vx, dvr, dvx):
    plane = term[:, :, k]
    density = _integral(plane, dvr, dvx)
    axial = _integral(plane, dvr, dvx * vx)
    energy = _integral(plane * (vr[:, None]**2 + vx[None, :]**2), dvr, dvx)
    return density, axial, energy


def _center_transport_fluxes(f, vr, vx, dvr, dvx, vth, mass):
    particle = np.empty(f.shape[2])
    momentum = np.empty(f.shape[2])
    energy = np.empty(f.shape[2])
    for k in range(f.shape[2]):
        plane = f[:, :, k]
        particle[k] = vth * _integral(plane, dvr, dvx * vx)
        momentum[k] = mass * vth**2 * _integral(plane, dvr, dvx * vx**2)
        energy[k] = 0.5 * mass * vth**3 * _integral(
            plane * (vr[:, None]**2 + vx[None, :]**2), dvr, dvx * vx
        )
    return particle, momentum, energy


def _operator_source_profiles(a, prefix, label, f, vr, vx, dvr, dvx, vth, mass, method, expected_net):
    method = validate_distribution_integration_method(method)
    vdiff = VSpace_Differentials(vr, vx)
    particle, momentum, energy = (np.empty(f.shape[2]) for _ in range(3))
    center_particle_source, center_momentum, center_energy = (
        np.empty(f.shape[2]) for _ in range(3)
    )
    if label == "H":
        base = _get(a, prefix + "internal_Sn")
        gain = _get(a, prefix + "cx_gain_sum")
        loss = _get(a, prefix + "total_loss")
        names = ("H_P", "H_H2", "H_H")
        collision_data = [
            (_get(a, prefix + "collision_frequencies_" + name),
             _get(a, prefix + "elastic_gain_sums_" + name)) for name in names
        ]
        wall_gain = None
        source_rate = None
    else:
        base = _get(a, prefix + "internal_fw_hat")
        gain = _get(a, prefix + "cx_gain_sum")
        loss = _get(a, prefix + "total_loss")
        names = ("H2_P", "H2_H", "H2_H2")
        collision_data = [
            (_get(a, prefix + "collision_frequencies_" + name),
             _get(a, prefix + "elastic_gain_sums_" + name)) for name in names
        ]
        wall_gain = _get(a, prefix + "wall_gain_sum")
        source_rate = _get(a, prefix + "source_rate")

    for k in range(f.shape[2]):
        if label == "H":
            rhs = base[:, :, k] + gain[:, :, k] - loss[:, :, k] * f[:, :, k]
        else:
            rhs = (base * source_rate[k] / vth + wall_gain[:, :, k]
                   + gain[:, :, k] - loss[:, :, k] * f[:, :, k])
        for frequency, gain_sum in collision_data:
            rhs = rhs + frequency[k] * gain_sum[:, :, k]
        rhs = vth * rhs
        center_particle = _integral(rhs, dvr, dvx)
        center_particle_source[k] = center_particle
        center_momentum[k] = mass * vth * _integral(rhs, dvr, dvx * vx)
        center_energy[k] = 0.5 * mass * vth**2 * _integral(
            rhs * (vr[:, None]**2 + vx[None, :]**2), dvr, dvx
        )
        if method == "center":
            particle[k] = center_particle
            momentum[k] = mass * vth * _integral(rhs, dvr, dvx * vx)
            energy[k] = 0.5 * mass * vth**2 * _integral(
                rhs * (vr[:, None]**2 + vx[None, :]**2), dvr, dvx
            )
        else:
            moments = integrate_distribution_moments(
                rhs, vr, vx,
                ("density", "axial_flux", "radial_second", "axial_second"),
                vdiff=vdiff, method=method,
            )
            particle[k] = moments["density"]
            momentum[k] = mass * vth * moments["axial_flux"]
            energy[k] = 0.5 * mass * vth**2 * (
                moments["radial_second"] + moments["axial_second"]
            )
    scale = max(float(np.max(np.abs(expected_net))), np.finfo(float).tiny)
    center_source_error = None
    center_source_error = float(np.max(np.abs(center_particle_source - expected_net)) / scale)
    if center_source_error > 1e-12:
        raise RuntimeError(f"Reconstructed {label} CENTER source differs from production by {center_source_error:.3e}")
    return particle, momentum, energy, center_particle_source, center_momentum, center_energy, center_source_error


def _operator_row(case, method, species, operator, x, k, gain, loss, vr, vx, dvr, dvx, vth, mass, prod_rx=None, prod_e=None):
    gn, gp, ge = _moments(gain, k, vr, vx, dvr, dvx)
    ln, lp, le = _moments(loss, k, vr, vx, dvr, dvx)
    particle_scale = max(abs(gn), abs(ln))
    return {
        "case": case,
        "method": method,
        "species": species,
        "operator": operator,
        "x_m": float(x[k]),
        "gain_particle_m-3_s-1": vth * gn,
        "loss_particle_m-3_s-1": vth * ln,
        "net_particle_m-3_s-1": vth * (gn - ln),
        "relative_particle_imbalance": 0.0 if particle_scale == 0.0 else abs(gn-ln)/particle_scale,
        "gain_axial_momentum_N_m-3": mass * vth**2 * gp,
        "loss_axial_momentum_N_m-3": mass * vth**2 * lp,
        "net_axial_momentum_N_m-3": mass * vth**2 * (gp-lp),
        "gain_kinetic_energy_W_m-3": 0.5 * mass * vth**3 * ge,
        "loss_kinetic_energy_W_m-3": 0.5 * mass * vth**3 * le,
        "net_kinetic_energy_W_m-3": 0.5 * mass * vth**3 * (ge-le),
        "production_centered_Rx_N_m-3": None if prod_rx is None else float(prod_rx[k]),
        "production_raw_E_W_m-3": None if prod_e is None else float(prod_e[k]),
    }


def _get(a, key):
    return np.asarray(a[key])


def _run_case(case_dir):
    case = case_dir.parent.name
    method = "center" if case_dir.name == "center" else "hybrid"
    metadata = json.loads((case_dir / "metadata.json").read_text(encoding="utf-8"))
    integration_method = validate_distribution_integration_method(
        metadata.get("production_distribution_integration", "center")
    )
    profile_rows, collision_rows, interval_rows, global_rows, boundary_rows = [], [], [], [], []
    remap_rows = []
    errors_rows = []
    with np.load(case_dir / "balance_states.npz") as a:
        atomic_vr_count = int(_get(a, "atomic_grid_vr").size)
        nuclei_components = {}
        for label, species, mass_factor in (("atomic", "H", 1), ("molecular", "H2", 2)):
            prefix = label + "_"
            x = _get(a, prefix + "grid_x")
            vr = _get(a, prefix + "grid_vr")
            vx = _get(a, prefix + "grid_vx")
            dvr = _get(a, prefix + "grid_dvr_vol")
            dvx = _get(a, prefix + "grid_dvx")
            vth = float(_get(a, prefix + "grid_vth"))
            mass = MU * mass_factor * CONST.H_MASS
            f = _get(a, prefix + ("result_fH" if label == "atomic" else "result_fH2"))
            if label == "atomic":
                n = _get(a, prefix + "result_nH")
                flux = _get(a, prefix + "result_GammaxH")
                temp = _get(a, prefix + "result_TH")
                pressure = _get(a, prefix + "result_pH")
                pi_xx = _get(a, prefix + "output_piH_xx")
                energy_flux = _get(a, prefix + "result_qxH_total")
                energy_source = _get(a, prefix + "result_QH_total")
                net_source = _get(a, prefix + "result_NetHSource")
                rx = _get(a, prefix + "result_RxH")
                source = _get(a, prefix + "output_SourceH")
                recomb = _get(a, prefix + "output_SRecomb")
                ion = _get(a, prefix + "result_Sion")
                wall_loss = _get(a, prefix + "result_SideWallH")
                net_reconstructed = source + recomb - ion - wall_loss
                local_source_residual = net_source - net_reconstructed
                source_rate = None
                loss_rate = None
            else:
                n = _get(a, prefix + "result_nH2")
                flux = _get(a, prefix + "result_GammaxH2")
                temp = _get(a, prefix + "result_TH2")
                pressure = _get(a, prefix + "result_pH2")
                pi_xx = _get(a, prefix + "output_piH2_xx")
                energy_flux = _get(a, prefix + "result_qxH2_total")
                energy_source = _get(a, prefix + "result_QH2_total")
                rx = _get(a, prefix + "result_RxH2")
                source_rate = _get(a, prefix + "source_rate")
                loss_rate = _get(a, prefix + "result_Sloss")
                net_source = source_rate - loss_rate
                net_reconstructed = net_source
                local_source_residual = loss_rate - vth * _get(a, prefix + "internal_Alpha_Loss") * n
                recomb = ion = wall_loss = None

            momentum_flux = mass * n * (_get(a, prefix + ("result_VxH" if label == "atomic" else "result_VxH2"))**2) + CONST.Q * (pressure + pi_xx)
            velocity = _get(a, prefix + ("result_VxH" if label == "atomic" else "result_VxH2"))
            center_flux, center_momentum_flux, center_energy_flux = _center_transport_fluxes(
                f, vr, vx, dvr, dvx, vth, mass
            )
            (selected_particle_source, selected_momentum_source, selected_energy_source,
             center_particle_source, center_momentum_source, center_energy_source,
             center_source_error) = _operator_source_profiles(
                a, prefix, species, f, vr, vx, dvr, dvx, vth, mass,
                integration_method, net_source,
            )
            for k, xx in enumerate(x):
                row = {
                    "case": case, "method": method, "species": species, "x_m": float(xx),
                    "density_m-3": float(n[k]), "particle_flux_m-2_s-1": float(flux[k]),
                    "mean_velocity_m_s-1": float(velocity[k]), "temperature_eV": float(temp[k]),
                    "pressure_eV_m-3": float(pressure[k]), "pi_xx_eV_m-3": float(pi_xx[k]),
                    "axial_momentum_flux_Pa": float(momentum_flux[k]),
                    "total_kinetic_energy_flux_W_m-2": float(energy_flux[k]),
                    "net_particle_source_m-3_s-1": float(net_source[k]),
                    "total_energy_source_W_m-3": float(energy_source[k]),
                    "centered_momentum_source_Rx_N_m-3": float(rx[k]),
                    "total_momentum_source_N_m-3": float(rx[k] + mass*velocity[k]*net_source[k]),
                    "local_source_identity_residual_m-3_s-1": float(local_source_residual[k]),
                    "source_identity_relative_error": float(abs(local_source_residual[k]) / max(abs(net_source[k]), abs(net_reconstructed[k]))) if max(abs(net_source[k]), abs(net_reconstructed[k])) else 0.0,
                    "vth_m_s-1": vth, "mass_kg": mass,
                }
                if label == "atomic":
                    row.update({
                        "H_source_m-3_s-1": float(source[k]),
                        "recombination_source_m-3_s-1": float(recomb[k]),
                        "ionization_loss_m-3_s-1": float(ion[k]),
                        "wall_loss_m-3_s-1": float(wall_loss[k]),
                    })
                else:
                    row.update({
                        "external_H2_source_m-3_s-1": float(source_rate[k]),
                        "H2_net_loss_m-3_s-1": float(loss_rate[k]),
                        "H_source_m-3_s-1": float(_get(a, prefix + "result_SH")[k]),
                        "proton_source_m-3_s-1": float(_get(a, prefix + "result_SP")[k]),
                        "molecular_ion_source_m-3_s-1": float(_get(a, prefix + "result_SHP")[k]),
                        "wall_loss_m-3_s-1": float(_get(a, prefix + "result_WallH2")[k]),
                        "ion_density_m-3": float(_get(a, prefix + "result_nHP")[k]),
                        "ion_temperature_eV": float(_get(a, prefix + "result_THP")[k]),
                    })
                profile_rows.append(row)

            # Physical boundary fluxes, signed by axial direction, at both spatial ends.
            vdiff = VSpace_Differentials(vr, vx)
            for endpoint, k in (("x_min", 0), ("x_max", len(x)-1)):
                if endpoint == "x_min":
                    positive = float(_get(a, prefix + ("solver_GammaxH_incoming" if label == "atomic" else "solver_GammaxH2_incoming")))
                    negative = float(_get(a, prefix + ("solver_GammaxH_outgoing" if label == "atomic" else "solver_GammaxH2_outgoing")))
                else:
                    positive = vth * integrate_half_space_flux(
                        f[:, :, k], vr, vx, positive=True, vdiff=vdiff,
                        method=integration_method, dvr_vol=dvr, dvx=dvx,
                    )
                    negative = vth * integrate_half_space_flux(
                        f[:, :, k], vr, vx, positive=False, vdiff=vdiff,
                        method=integration_method, dvr_vol=dvr, dvx=dvx,
                    )
                boundary_rows.append({
                    "case": case, "method": method, "species": species,
                    "boundary": endpoint, "x_m": float(x[k]),
                    "incoming_positive_m-2_s-1": float(positive),
                    "outgoing_signed_negative_m-2_s-1": float(negative),
                    "total_particle_flux_m-2_s-1": float(positive + negative),
                    "albedo_orientation": (
                        "outgoing positive-velocity flux divided by incoming negative-velocity flux magnitude"
                        if endpoint == "x_max" else
                        "returning negative-velocity flux divided by incoming positive-velocity flux"
                    ),
                    "albedo": (float(positive / abs(negative)) if negative != 0.0 else None)
                    if endpoint == "x_max" else (float(abs(negative) / positive) if positive != 0.0 else None),
                })

            dx = np.diff(x)
            center_particle_rate = np.diff(center_flux) / dx
            selected_particle_rate = np.diff(flux) / dx
            center_momentum_rate = np.diff(center_momentum_flux) / dx
            selected_momentum_rate = np.diff(momentum_flux) / dx
            center_energy_rate = np.diff(center_energy_flux) / dx
            selected_energy_rate = np.diff(energy_flux) / dx
            center_particle_average = 0.5 * (center_particle_source[1:] + center_particle_source[:-1])
            selected_particle_average = 0.5 * (selected_particle_source[1:] + selected_particle_source[:-1])
            center_momentum_average = 0.5 * (center_momentum_source[1:] + center_momentum_source[:-1])
            selected_momentum_average = 0.5 * (selected_momentum_source[1:] + selected_momentum_source[:-1])
            center_energy_average = 0.5 * (center_energy_source[1:] + center_energy_source[:-1])
            selected_energy_average = 0.5 * (selected_energy_source[1:] + selected_energy_source[:-1])
            center_particle_residual = center_particle_rate - center_particle_average
            selected_particle_residual = selected_particle_rate - selected_particle_average
            center_momentum_residual = center_momentum_rate - center_momentum_average
            selected_momentum_residual = selected_momentum_rate - selected_momentum_average
            center_energy_residual = center_energy_rate - center_energy_average
            selected_energy_residual = selected_energy_rate - selected_energy_average
            production_momentum_source = rx + mass * velocity * net_source
            production_particle_average = 0.5 * (net_source[1:] + net_source[:-1])
            production_momentum_average = 0.5 * (production_momentum_source[1:] + production_momentum_source[:-1])
            production_energy_average = 0.5 * (energy_source[1:] + energy_source[:-1])
            production_particle_rate = np.diff(flux) / dx
            production_momentum_rate = np.diff(momentum_flux) / dx
            production_energy_rate = np.diff(energy_flux) / dx
            production_particle_residual = production_particle_rate - production_particle_average
            production_momentum_residual = production_momentum_rate - production_momentum_average
            production_energy_residual = production_energy_rate - production_energy_average

            def rel_residual(residual, lhs, rhs):
                scale = max(abs(float(lhs)), abs(float(rhs)), np.finfo(float).tiny)
                return abs(float(residual)) / scale

            for j, interval_dx in enumerate(dx):
                interval_rows.append({
                    "case": case, "method": method, "integration_method": integration_method,
                    "species": species, "x_left_m": float(x[j]), "x_right_m": float(x[j+1]),
                    "particle_residual_CENTER_m-3_s-1": float(center_particle_residual[j]),
                    "particle_residual_CENTER_normalized": rel_residual(center_particle_residual[j], center_particle_rate[j], center_particle_average[j]),
                    "particle_residual_selected_m-3_s-1": float(selected_particle_residual[j]),
                    "particle_residual_selected_normalized": rel_residual(selected_particle_residual[j], selected_particle_rate[j], selected_particle_average[j]),
                    "momentum_residual_CENTER_N_m-3": float(center_momentum_residual[j]),
                    "momentum_residual_CENTER_normalized": rel_residual(center_momentum_residual[j], center_momentum_rate[j], center_momentum_average[j]),
                    "momentum_residual_selected_N_m-3": float(selected_momentum_residual[j]),
                    "momentum_residual_selected_normalized": rel_residual(selected_momentum_residual[j], selected_momentum_rate[j], selected_momentum_average[j]),
                    "energy_residual_CENTER_W_m-3": float(center_energy_residual[j]),
                    "energy_residual_CENTER_normalized": rel_residual(center_energy_residual[j], center_energy_rate[j], center_energy_average[j]),
                    "energy_residual_selected_W_m-3": float(selected_energy_residual[j]),
                    "energy_residual_selected_normalized": rel_residual(selected_energy_residual[j], selected_energy_rate[j], selected_energy_average[j]),
                    "particle_residual_production_output_m-3_s-1": float(production_particle_residual[j]),
                    "particle_residual_production_output_normalized": rel_residual(production_particle_residual[j], production_particle_rate[j], production_particle_average[j]),
                    "momentum_residual_production_output_N_m-3": float(production_momentum_residual[j]),
                    "momentum_residual_production_output_normalized": rel_residual(production_momentum_residual[j], production_momentum_rate[j], production_momentum_average[j]),
                    "energy_residual_production_output_W_m-3": float(production_energy_residual[j]),
                    "energy_residual_production_output_normalized": rel_residual(production_energy_residual[j], production_energy_rate[j], production_energy_average[j]),
                    "legacy_particle_factor2_formula_m-3_s-1": float(2.0*selected_particle_rate[j] - selected_particle_average[j]),
                    "legacy_momentum_factor2_formula_N_m-3": float(2.0*selected_momentum_rate[j] - selected_momentum_average[j]),
                    "legacy_energy_factor2_formula_W_m-3": float(2.0*selected_energy_rate[j] - selected_energy_average[j]),
                    "production_Q_total_error_unitless": float(_get(a, prefix + ("errors_error_QH_total_error" if label == "atomic" else "errors_error_QH2_total_error"))[j]),
                })

            center_particle_delta = float(center_flux[-1] - center_flux[0])
            selected_particle_delta = float(flux[-1] - flux[0])
            center_momentum_delta = float(center_momentum_flux[-1] - center_momentum_flux[0])
            selected_momentum_delta = float(momentum_flux[-1] - momentum_flux[0])
            center_energy_delta = float(center_energy_flux[-1] - center_energy_flux[0])
            selected_energy_delta = float(energy_flux[-1] - energy_flux[0])
            center_particle_integral = float(np.trapezoid(center_particle_source, x))
            selected_particle_integral = float(np.trapezoid(selected_particle_source, x))
            center_momentum_integral = float(np.trapezoid(center_momentum_source, x))
            selected_momentum_integral = float(np.trapezoid(selected_momentum_source, x))
            center_energy_integral = float(np.trapezoid(center_energy_source, x))
            selected_energy_integral = float(np.trapezoid(selected_energy_source, x))
            production_particle_delta = float(flux[-1] - flux[0])
            production_momentum_delta = float(momentum_flux[-1] - momentum_flux[0])
            production_energy_delta = float(energy_flux[-1] - energy_flux[0])
            production_particle_integral = float(np.trapezoid(net_source, x))
            production_momentum_integral = float(np.trapezoid(production_momentum_source, x))
            production_energy_integral = float(np.trapezoid(energy_source, x))
            global_rows.append({
                "case": case, "method": method, "integration_method": integration_method,
                "selected_balance_definition": "selected output flux + independently reconstructed selected-method source",
                "species": species, "new_campaign_runtime_s": float(metadata["total_seconds"]),
                "production_source_sha256": metadata["production_source_sha256"],
                "outer_iterations": int(metadata["coupled_iterations"]),
                "seed_iteration_calls": len(metadata[label + "_generation_counts"]),
                "generation_counts_by_seed": json.dumps(metadata[label + "_generation_counts"]),
                "warning_count": len(metadata.get("warnings", [])),
                "particle_boundary_delta_CENTER_m-2_s-1": center_particle_delta,
                "particle_source_integral_CENTER_m-2_s-1": center_particle_integral,
                "particle_residual_CENTER_m-2_s-1": center_particle_delta - center_particle_integral,
                "particle_residual_CENTER_normalized": rel_residual(center_particle_delta-center_particle_integral, center_particle_delta, center_particle_integral),
                "particle_boundary_delta_selected_m-2_s-1": selected_particle_delta,
                "particle_source_integral_selected_m-2_s-1": selected_particle_integral,
                "particle_residual_selected_m-2_s-1": selected_particle_delta - selected_particle_integral,
                "particle_residual_selected_normalized": rel_residual(selected_particle_delta-selected_particle_integral, selected_particle_delta, selected_particle_integral),
                "particle_boundary_delta_production_output_m-2_s-1": production_particle_delta,
                "particle_source_integral_production_output_m-2_s-1": production_particle_integral,
                "particle_residual_production_output_m-2_s-1": production_particle_delta-production_particle_integral,
                "particle_residual_production_output_normalized": rel_residual(production_particle_delta-production_particle_integral, production_particle_delta, production_particle_integral),
                "legacy_particle_factor2_formula_m-2_s-1": 2.0*selected_particle_delta - selected_particle_integral,
                "momentum_boundary_delta_CENTER_Pa": center_momentum_delta,
                "momentum_source_integral_CENTER_Pa": center_momentum_integral,
                "momentum_residual_CENTER_Pa": center_momentum_delta - center_momentum_integral,
                "momentum_residual_CENTER_normalized": rel_residual(center_momentum_delta-center_momentum_integral, center_momentum_delta, center_momentum_integral),
                "momentum_boundary_delta_selected_Pa": selected_momentum_delta,
                "momentum_source_integral_selected_Pa": selected_momentum_integral,
                "momentum_residual_selected_Pa": selected_momentum_delta - selected_momentum_integral,
                "momentum_residual_selected_normalized": rel_residual(selected_momentum_delta-selected_momentum_integral, selected_momentum_delta, selected_momentum_integral),
                "momentum_boundary_delta_production_output_Pa": production_momentum_delta,
                "momentum_source_integral_production_output_Pa": production_momentum_integral,
                "momentum_residual_production_output_Pa": production_momentum_delta-production_momentum_integral,
                "momentum_residual_production_output_normalized": rel_residual(production_momentum_delta-production_momentum_integral, production_momentum_delta, production_momentum_integral),
                "legacy_momentum_factor2_formula_Pa": 2.0*selected_momentum_delta - selected_momentum_integral,
                "energy_boundary_delta_CENTER_W_m-2": center_energy_delta,
                "energy_source_integral_CENTER_W_m-2": center_energy_integral,
                "energy_residual_CENTER_W_m-2": center_energy_delta - center_energy_integral,
                "energy_residual_CENTER_normalized": rel_residual(center_energy_delta-center_energy_integral, center_energy_delta, center_energy_integral),
                "energy_boundary_delta_selected_W_m-2": selected_energy_delta,
                "energy_source_integral_selected_W_m-2": selected_energy_integral,
                "energy_residual_selected_W_m-2": selected_energy_delta - selected_energy_integral,
                "energy_residual_selected_normalized": rel_residual(selected_energy_delta-selected_energy_integral, selected_energy_delta, selected_energy_integral),
                "energy_boundary_delta_production_output_W_m-2": production_energy_delta,
                "energy_source_integral_production_output_W_m-2": production_energy_integral,
                "energy_residual_production_output_W_m-2": production_energy_delta-production_energy_integral,
                "energy_residual_production_output_normalized": rel_residual(production_energy_delta-production_energy_integral, production_energy_delta, production_energy_integral),
                "legacy_energy_factor2_formula_W_m-2": 2.0*selected_energy_delta - selected_energy_integral,
                "center_source_reconstruction_relative_error": center_source_error,
            })
            nuclei_components[species] = {
                "center_delta": center_particle_delta,
                "selected_delta": selected_particle_delta,
                "center_source": center_particle_integral,
                "selected_source": selected_particle_integral,
                "production_delta": production_particle_delta,
                "production_source": production_particle_integral,
            }

            # Aggregate generation-summed collision operators and losses.
            if label == "atomic":
                collision_defs = [
                    ("H_P_CX", _get(a, prefix+"cx_gain_sum"), _get(a, prefix+"internal_Alpha_CX")*f, "RxHCX", "EHCX"),
                    ("H_P_EL", None, None, "RxP_H", "EP_H"),
                    ("H_H_EL", None, None, None, "Epara_PerpH_H"),
                    ("H2_H_EL", None, None, "RxH2_H", "EH2_H"),
                ]
                freq_names = {"H_P_EL":"H_P", "H_H_EL":"H_H", "H2_H_EL":"H_H2"}
                sum_names = {"H_P_EL":"H_P", "H_H_EL":"H_H", "H2_H_EL":"H_H2"}
            else:
                collision_defs = [
                    ("H2_P_CX", _get(a, prefix+"cx_gain_sum"), _get(a, prefix+"internal_Alpha_CX")*f, "RxH2CX", "EH2CX"),
                    ("H2_P_EL", None, None, "RxP_H2", "EP_H2"),
                    ("H2_H_EL", None, None, "RxH_H2", "EH_H2"),
                    ("H2_H2_EL", None, None, None, "Epara_PerpH2_H2"),
                ]
                freq_names = {"H2_P_EL":"H2_P", "H2_H_EL":"H2_H", "H2_H2_EL":"H2_H2"}
                sum_names = {"H2_P_EL":"H2_P", "H2_H_EL":"H2_H", "H2_H2_EL":"H2_H2"}
            for op, gain, loss, rx_field, e_field in collision_defs:
                if gain is None:
                    rate = _get(a, prefix+"collision_frequencies_"+freq_names[op])
                    msum = _get(a, prefix+"elastic_gain_sums_"+sum_names[op])
                    gain = msum * rate[None, None, :]
                    loss = f * rate[None, None, :]
                prod_rx = _get(a, prefix+"output_"+rx_field) if rx_field else None
                prod_e = _get(a, prefix+"output_"+e_field) if e_field else None
                for k in range(len(x)):
                    collision_rows.append(_operator_row(
                        case, method, species, op, x, k, gain, loss, vr, vx, dvr, dvx,
                        vth, mass, prod_rx, prod_e,
                    ))
            if label == "atomic":
                zero_gain = np.zeros_like(f)
                loss = _get(a, prefix+"wall_loss") * f
                for k in range(len(x)):
                    collision_rows.append(_operator_row(
                        case, method, species, "H_WALL", x, k, zero_gain, loss, vr, vx,
                        dvr, dvx, vth, mass, _get(a, prefix+"output_RxW_H"),
                        _get(a, prefix+"output_EW_H"),
                    ))
            if label == "molecular":
                gain = _get(a, prefix+"wall_gain_sum")
                loss = _get(a, prefix+"wall_loss") * f
                for k in range(len(x)):
                    collision_rows.append(_operator_row(
                        case, method, species, "H2_WALL", x, k, gain, loss, vr, vx,
                        dvr, dvx, vth, mass, _get(a, prefix+"output_RxW_H2"),
                        _get(a, prefix+"output_EW_H2"),
                    ))
                # Exact source-balance diagnostic in _compute_h_source, not retained by production.
                SH = _get(a, prefix+"result_SH")
                SP = _get(a, prefix+"result_SP")
                nHP = _get(a, prefix+"result_nHP")
                nu_loss = _get(a, prefix+"solver_NuLoss")
                sh2 = _get(a, prefix+"source_rate")
                source_scale = float(np.max(np.abs(np.array([SH, 2.0*sh2]))))
                dflux = selected_particle_rate
                source_error = np.zeros(len(dx))
                avg_source = 0.5 * (
                    SH[1:] + SP[1:] + 2*nu_loss[1:]*nHP[1:] - 2*sh2[1:]
                    + SH[:-1] + SP[:-1] + 2*nu_loss[:-1]*nHP[:-1] - 2*sh2[:-1]
                )
                raw_source_residual = 2.0*dflux + avg_source
                for j in range(len(dx)):
                    denominator = max(abs(2.0*dflux[j]), abs(avg_source[j]), source_scale)
                    interval_rows[-len(dx)+j]["molecular_source_residual_m-3_s-1"] = float(raw_source_residual[j])
                    interval_rows[-len(dx)+j]["molecular_source_error_as_coded"] = float(abs(raw_source_residual[j])/denominator if denominator else 0.0)

            # Export all saved production error arrays and their finite summaries.
            error_prefix = prefix + "errors_error_"
            for key in a.files:
                if key.startswith(error_prefix):
                    values = np.asarray(a[key], dtype=float)
                    finite = values[np.isfinite(values)]
                    errors_rows.append({
                        "case": case, "method": method, "species": species,
                        "error_array": key[len(error_prefix):], "shape": json.dumps(values.shape),
                        "count": int(values.size), "nonfinite_count": int(values.size-finite.size),
                        "min_finite": float(np.min(finite)) if finite.size else None,
                        "mean_finite": float(np.mean(finite)) if finite.size else None,
                        "max_abs_finite": float(np.max(np.abs(finite))) if finite.size else None,
                    })

        h, h2 = nuclei_components["H"], nuclei_components["H2"]
        nuclei_center_delta = h["center_delta"] + 2.0*h2["center_delta"]
        nuclei_center_source = h["center_source"] + 2.0*h2["center_source"]
        nuclei_selected_delta = h["selected_delta"] + 2.0*h2["selected_delta"]
        nuclei_selected_source = h["selected_source"] + 2.0*h2["selected_source"]
        nuclei_production_delta = h["production_delta"] + 2.0*h2["production_delta"]
        nuclei_production_source = h["production_source"] + 2.0*h2["production_source"]
        nuclei_production_scale = max(abs(h["production_delta"]) + 2*abs(h2["production_delta"]),
                                      abs(h["production_source"]) + 2*abs(h2["production_source"]),
                                      np.finfo(float).tiny)
        nuclei_center_scale = max(abs(h["center_delta"]) + 2*abs(h2["center_delta"]),
                                  abs(h["center_source"]) + 2*abs(h2["center_source"]),
                                  np.finfo(float).tiny)
        nuclei_selected_scale = max(abs(h["selected_delta"]) + 2*abs(h2["selected_delta"]),
                                    abs(h["selected_source"]) + 2*abs(h2["selected_source"]),
                                    np.finfo(float).tiny)
        global_rows.append({
            "case": case, "method": method, "integration_method": integration_method,
            "selected_balance_definition": "selected output flux + independently reconstructed selected-method source",
            "species": "hydrogen_nuclei",
            "particle_boundary_delta_CENTER_m-2_s-1": nuclei_center_delta,
            "particle_source_integral_CENTER_m-2_s-1": nuclei_center_source,
            "particle_residual_CENTER_m-2_s-1": nuclei_center_delta-nuclei_center_source,
            "particle_residual_CENTER_normalized": abs(nuclei_center_delta-nuclei_center_source)/nuclei_center_scale,
            "particle_boundary_delta_selected_m-2_s-1": nuclei_selected_delta,
            "particle_source_integral_selected_m-2_s-1": nuclei_selected_source,
            "particle_residual_selected_m-2_s-1": nuclei_selected_delta-nuclei_selected_source,
            "particle_residual_selected_normalized": abs(nuclei_selected_delta-nuclei_selected_source)/nuclei_selected_scale,
            "particle_boundary_delta_production_output_m-2_s-1": nuclei_production_delta,
            "particle_source_integral_production_output_m-2_s-1": nuclei_production_source,
            "particle_residual_production_output_m-2_s-1": nuclei_production_delta-nuclei_production_source,
            "particle_residual_production_output_normalized": abs(nuclei_production_delta-nuclei_production_source)/nuclei_production_scale,
            "legacy_particle_factor2_formula_m-2_s-1": 2*nuclei_selected_delta-nuclei_selected_source,
        })

        # Each remap call stores the exact input/output grid and three moments at each spatial node.
        remap_meta = json.loads((case_dir / "balance_states_metadata.json").read_text(encoding="utf-8"))["remaps"]
        for meta in remap_meta:
            i = meta["index"]
            with np.load(case_dir / "balance_states.npz") as a:
                sx = _get(a, f"remap_{i}_source_x")
                tx = _get(a, f"remap_{i}_target_x")
                sm = _get(a, f"remap_{i}_source_moments_density_flux_energy")
                tm = _get(a, f"remap_{i}_target_moments_density_flux_energy")
                st = float(_get(a, f"remap_{i}_source_Tnorm"))
                tt = float(_get(a, f"remap_{i}_target_Tnorm"))
                sv = _get(a, f"remap_{i}_source_vr")
                tv = _get(a, f"remap_{i}_target_vr")
                svx = _get(a, f"remap_{i}_source_vx")
                tvx = _get(a, f"remap_{i}_target_vx")
            source_type = meta.get("source_mesh_type")
            target_type = meta.get("target_mesh_type")
            if source_type is None:
                source_type = "h" if len(sv) == atomic_vr_count else "h2"
                target_type = "h" if len(tv) == atomic_vr_count else "h2"
            transferred_species = meta.get("source_mesh_type")
            energy_mass = (
                MU * CONST.H_MASS * (2 if transferred_species == "h2" else 1)
                if transferred_species in ("h", "h2") else None
            )
            atomic_isotope_mass = MU * CONST.H_MASS
            source_vth = float(meta.get("source_vth", np.sqrt(2.0*CONST.Q*st/atomic_isotope_mass)))
            target_vth = float(meta.get("target_vth", np.sqrt(2.0*CONST.Q*tt/atomic_isotope_mass)))
            comparable_nodes = sx.shape == tx.shape and np.array_equal(sx, tx)
            if comparable_nodes:
                delta_density = tm[:, 0] - sm[:, 0]
                delta_axial_flux = target_vth*tm[:, 1] - source_vth*sm[:, 1]
                if energy_mass is None:
                    delta_kinetic_energy = None
                else:
                    delta_kinetic_energy = 0.5*energy_mass*(target_vth**2*tm[:, 2]
                                                            - source_vth**2*sm[:, 2])
            else:
                delta_density = delta_axial_flux = delta_kinetic_energy = None
            for side, xx, moments, norm, mass, typ, vth in (
                ("input", sx, sm, st, energy_mass, source_type, source_vth),
                ("output", tx, tm, tt, energy_mass, target_type, target_vth),
            ):
                for k, xxk in enumerate(xx):
                    remap_rows.append({
                        "case": case, "method": method, "remap_index": i,
                        "side": side, "mesh_type": typ, "quadrature": meta.get("method"),
                        "remapping_method": meta.get("remapping_method"),
                        "correct": meta.get("correct"), "x_m": float(xxk),
                        "Tnorm_eV": norm, "vth_m_s-1": vth,
                        "density_m-3": float(moments[k, 0]),
                        "axial_flux_normalized": float(moments[k, 1]),
                        "axial_flux_m-2_s-1": float(vth*moments[k, 1]),
                        "raw_second_moment_normalized": float(moments[k, 2]),
                        "energy_moment_species": transferred_species,
                        "energy_moment_species_identity_available": energy_mass is not None,
                        "raw_kinetic_energy_J_m-3": None if mass is None else float(0.5*mass*vth**2*moments[k, 2]),
                        "source_target_x_bitwise_equal": comparable_nodes,
                        "pointwise_moment_deltas_defined": comparable_nodes,
                        "delta_density_m-3": None if delta_density is None else float(delta_density[k]),
                        "delta_axial_flux_m-2_s-1": None if delta_axial_flux is None else float(delta_axial_flux[k]),
                        "delta_kinetic_energy_J_m-3": None if delta_kinetic_energy is None else float(delta_kinetic_energy[k]),
                        "axial_momentum_density_delta_available": False,
                        "axial_momentum_flux_delta_available": False,
                        "total_kinetic_energy_flux_delta_available": False,
                        "unavailable_moment_reason": "saved remap tuple has density, first axial moment, and total second moment only; no axial second or third moment",
                    })

    return profile_rows, collision_rows, interval_rows, global_rows, boundary_rows, remap_rows, errors_rows


def main():
    all_profiles, all_collisions, all_intervals = [], [], []
    all_globals, all_boundaries, all_remaps, all_errors = [], [], [], []
    cases = sorted(p for p in RERUNS.glob("*/*") if (p / "balance_states.npz").exists())
    for case_dir in cases:
        print("Exporting", case_dir.relative_to(RERUNS), flush=True)
        outputs = _run_case(case_dir)
        all_profiles.extend(outputs[0]); all_collisions.extend(outputs[1])
        all_intervals.extend(outputs[2]); all_globals.extend(outputs[3])
        all_boundaries.extend(outputs[4]); all_remaps.extend(outputs[5])
        all_errors.extend(outputs[6])
    _write_csv(STUDY / "balance_profiles.csv", all_profiles)
    _write_csv(STUDY / "collision_gain_loss_moments.csv", all_collisions)
    _write_csv(STUDY / "transport_balance_residuals.csv", all_intervals)
    _write_csv(STUDY / "global_balance_summary.csv", all_globals)
    _write_csv(STUDY / "boundary_fluxes.csv", all_boundaries)
    _write_csv(STUDY / "remapping_moments.csv", all_remaps)
    _write_csv(STUDY / "production_error_summary.csv", all_errors)
    print(json.dumps({
        "runs": len(cases), "balance_profile_rows": len(all_profiles),
        "collision_rows": len(all_collisions), "transport_intervals": len(all_intervals),
        "remap_moment_rows": len(all_remaps), "production_error_arrays": len(all_errors),
    }, indent=2))


if __name__ == "__main__":
    main()
