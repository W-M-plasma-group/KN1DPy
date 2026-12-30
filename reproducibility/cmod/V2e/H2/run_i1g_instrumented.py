import contextlib
import csv
import importlib
import inspect
import json
import time
import traceback
import warnings
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

def find_repository_root(start):
    for parent in (start, *start.parents):
        if (parent / "pyproject.toml").is_file():
            return parent
    raise RuntimeError("Could not locate repository root (pyproject.toml)")

ROOT = find_repository_root(Path(__file__).resolve())
RUN_DIR = Path(__file__).resolve().parent
STUDY_DIR_NAME = "V2e_cmod_hybrid_conservation_20261229"
CASE_NAME = "H2"
RESULTS_ROOT = Path(__import__("os").environ.get("KN1DPY_CMOD_RESULTS_ROOT", str(ROOT / "Results")))
OUT = RESULTS_ROOT / STUDY_DIR_NAME / CASE_NAME
OUT.mkdir(parents=True, exist_ok=True)
sys_path = str(ROOT)
import sys
if sys_path not in sys.path:
    sys.path.insert(0, sys_path)

from KN1DPy.common import constants as CONST
from KN1DPy.distribution_integration import integrate_distribution_moments
from KN1DPy.make_dvr_dvx import VSpace_Differentials

kn1d_module = importlib.import_module("KN1DPy.kn1d")
kinetic_h_module = importlib.import_module("KN1DPy.kinetic_h")
kinetic_h2_module = importlib.import_module("KN1DPy.kinetic_h2")
maxwell_module = importlib.import_module("KN1DPy.create_shifted_maxwellian")
interp_module = importlib.import_module("KN1DPy.interp_fvrvxx")

state = {
    "iteration": 0,
    "transfer_index": 0,
    "active_transfer": None,
    "previous_nh": None,
    "previous_nh2": None,
    "iteration_rows": [],
    "generation_rows": [],
    "remap_rows": [],
    "remap_targets": [],
    "maxwellian_targets": [],
    "internal_compensation": [],
    "wall_rows": [],
    "conservation": [],
    "final_particle_conservation": {},
    "final_collision_terms": {},
    "negative_summary": [],
    "negative_spatial": [],
    "frames": [],
    "meshes": {},
    "last_distributions": {},
    "warnings": Counter(),
    "maxwellian_target_call_counts": defaultdict(int),
    "compensation_caches": {},
    "energy_nodes_eV": None,
    "last_remap_slice": None,
}


def primitive(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, dict):
        return {str(k): primitive(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [primitive(v) for v in value]
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    return repr(value)


def write_json(path, payload):
    Path(path).write_text(json.dumps(primitive(payload), indent=2, allow_nan=True))


def write_csv(path, rows):
    rows = list(rows)
    if not rows:
        Path(path).write_text("")
        return
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with Path(path).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(primitive(v)) if isinstance(v, (dict, list, tuple, np.ndarray)) else primitive(v)
                             for k, v in row.items()})


def array_arg(args, kwargs, position, name, default=None):
    if len(args) > position:
        return args[position]
    return kwargs.get(name, default)


def class_masks(mesh, native_vr, native_vx):
    rv_native = np.isin(mesh.vr, native_vr)
    vx_native = np.isin(mesh.vx, native_vx)
    return {
        "native": rv_native[:, None] & vx_native[None, :],
        "supplementary_radial": (~rv_native)[:, None] & vx_native[None, :],
        "supplementary_axial": rv_native[:, None] & (~vx_native)[None, :],
        "supplementary_radial_and_axial": (~rv_native)[:, None] & (~vx_native)[None, :],
    }


def negative_report(distribution, mesh, vdiff, vth, mass, species, iteration, native_vr, native_vx):
    f = np.asarray(distribution, dtype=float)
    masks = class_masks(mesh, native_vr, native_vx)
    vol = np.asarray(vdiff.volume)
    vx2 = mesh.vx[None, :] ** 2
    vr2 = mesh.vr[:, None] ** 2
    x = np.asarray(mesh.x)
    plane_rows = []
    category_totals = {name: {"negative_abs": [], "positive": [], "negative_momentum": [], "negative_energy": [], "negative_samples": 0}
                       for name in masks}
    all_pos, all_neg = [], []
    all_momentum, all_energy = [], []
    for k, xvalue in enumerate(x):
        plane = f[:, :, k]
        pos = np.maximum(plane, 0.0)
        neg = np.minimum(plane, 0.0)
        pos_total = float(np.sum(pos * vol))
        neg_abs_total = float(-np.sum(neg * vol))
        momentum_total = float(mass * vth * np.sum(neg * mesh.vx[None, :] * vol))
        energy_total = float(0.5 * mass * vth**2 * np.sum(neg * (vr2 + vx2) * vol))
        all_pos.append(pos_total)
        all_neg.append(neg_abs_total)
        all_momentum.append(momentum_total)
        all_energy.append(energy_total)
        row = {"iteration": iteration, "species": species, "x_index": k, "x_m": float(xvalue),
               "negative_samples": int(np.count_nonzero(plane < 0.0)),
               "negative_abs_density": neg_abs_total, "positive_density": pos_total,
               "negative_momentum_density": momentum_total, "negative_kinetic_energy_density_J_m3": energy_total}
        for name, mask in masks.items():
            p = float(np.sum(pos * vol * mask))
            n = float(-np.sum(neg * vol * mask))
            m = float(mass * vth * np.sum(neg * mesh.vx[None, :] * vol * mask))
            e = float(0.5 * mass * vth**2 * np.sum(neg * (vr2 + vx2) * vol * mask))
            count = int(np.count_nonzero((plane < 0.0) & mask))
            category_totals[name]["positive"].append(p)
            category_totals[name]["negative_abs"].append(n)
            category_totals[name]["negative_momentum"].append(m)
            category_totals[name]["negative_energy"].append(e)
            category_totals[name]["negative_samples"] += count
            row[name + "_negative_samples"] = count
            row[name + "_negative_abs_density"] = n
        plane_rows.append(row)

    for field in ("negative_abs_density", "positive_density", "negative_momentum_density", "negative_kinetic_energy_density_J_m3"):
        vals = np.asarray([r[field] for r in plane_rows])
        for row, value in zip(plane_rows, vals):
            row[field.replace("density", "content")] = float(value)

    pos_content = float(np.trapezoid(all_pos, x)) if x.size > 1 else float(all_pos[0])
    neg_content = float(np.trapezoid(all_neg, x)) if x.size > 1 else float(all_neg[0])
    momentum_content = float(np.trapezoid(all_momentum, x)) if x.size > 1 else float(all_momentum[0])
    energy_content = float(np.trapezoid(all_energy, x)) if x.size > 1 else float(all_energy[0])
    summary = {"iteration": iteration, "species": species, "negative_samples": int(np.count_nonzero(f < 0.0)),
               "positive_particle_content_center_m2": pos_content,
               "negative_particle_content_abs_center_m2": neg_content,
               "negative_to_positive_particle_content": neg_content / pos_content if pos_content else 0.0,
               "negative_momentum_contribution_center_kg_m_s": momentum_content,
               "negative_kinetic_energy_contribution_center_J_m2": energy_content,
               "minimum_sample": float(np.min(f)) if f.size else 0.0,
               "x_min_with_negative": float(min((r["x_m"] for r in plane_rows if r["negative_samples"]), default=np.nan)),
               "x_max_with_negative": float(max((r["x_m"] for r in plane_rows if r["negative_samples"]), default=np.nan))}
    for name, values in category_totals.items():
        p = float(np.trapezoid(values["positive"], x)) if x.size > 1 else float(values["positive"][0])
        n = float(np.trapezoid(values["negative_abs"], x)) if x.size > 1 else float(values["negative_abs"][0])
        m = float(np.trapezoid(values["negative_momentum"], x)) if x.size > 1 else float(values["negative_momentum"][0])
        e = float(np.trapezoid(values["negative_energy"], x)) if x.size > 1 else float(values["negative_energy"][0])
        state["negative_summary"].append({"iteration": iteration, "species": species, "velocity_node_class": name,
            "negative_samples": values["negative_samples"], "positive_particle_content_center_m2": p,
            "negative_particle_content_abs_center_m2": n,
            "negative_to_positive_particle_content": n / p if p else 0.0,
            "negative_momentum_contribution_center_kg_m_s": m,
            "negative_kinetic_energy_contribution_center_J_m2": e})
    state["negative_spatial"].extend(plane_rows)
    return summary


def save_frame(iteration, species, distribution, mesh):
    state["frames"].append((iteration, species, np.asarray(distribution).copy()))
    state["last_distributions"][species] = np.asarray(distribution).copy()
    state["meshes"][species] = {"vr": np.asarray(mesh.vr).copy(), "vx": np.asarray(mesh.vx).copy(),
                                  "x": np.asarray(mesh.x).copy(), "Tnorm": float(mesh.Tnorm)}


# Capture mesh objects both before and after the supplementary atomic nodes are inserted.
original_mesh_init = kn1d_module.KineticMesh.__init__
def mesh_init(self, *args, **kwargs):
    out = original_mesh_init(self, *args, **kwargs)
    state["meshes"][self.mesh_type + "_native"] = {"vr": self.vr.copy(), "vx": self.vx.copy(),
        "x": self.x.copy(), "Tnorm": float(self.Tnorm)}
    return out
kn1d_module.KineticMesh.__init__ = mesh_init
original_insert_nodes = kn1d_module.KineticMesh.insert_radial_velocity_nodes
def insert_nodes(self, *args, **kwargs):
    out = original_insert_nodes(self, *args, **kwargs)
    state["meshes"][self.mesh_type + "_augmented"] = {"vr": self.vr.copy(), "vx": self.vx.copy(),
        "x": self.x.copy(), "Tnorm": float(self.Tnorm)}
    return out
kn1d_module.KineticMesh.insert_radial_velocity_nodes = insert_nodes


def snapshot_errors(solver, species):
    errors = getattr(solver, "Errors", None)
    data = {}
    if errors is not None:
        for key, value in vars(errors).items():
            data[key] = primitive(value)
    state["conservation"].append({"iteration": state["iteration"], "species": species,
        "basis": "J9 selected distribution integration method for particle diagnostics; momentum, energy, and transport diagnostics unchanged",
        "errors": data})



def capture_final_collision_terms(solver, species, args):
    if species == "H":
        results, beta_cx, m_sums, _alpha_c, collision_freqs = args
        distribution = results.fH
        operator_terms = [
            ("H_H_EL", solver.COLLISIONS.H_H_EL,
             collision_freqs.H_H[None, None, :] * m_sums.H_H,
             collision_freqs.H_H[None, None, :] * distribution),
            ("H2_H_EL", solver.COLLISIONS.H2_H_EL,
             collision_freqs.H_H2[None, None, :] * m_sums.H_H2,
             collision_freqs.H_H2[None, None, :] * distribution),
            ("H_P_EL", solver.COLLISIONS.H_P_EL,
             collision_freqs.H_P[None, None, :] * m_sums.H_P,
             collision_freqs.H_P[None, None, :] * distribution),
            ("H_P_CX", solver.COLLISIONS.H_P_CX,
             beta_cx, solver.Internal.Alpha_CX * distribution),
        ]
    else:
        results, _sh2, beta_cx, _swall, m_sums, _alpha_c, collision_freqs = args
        distribution = results.fH2
        operator_terms = [
            ("H2_H2_EL", solver.COLLISIONS.H2_H2_EL,
             collision_freqs.H2_H2[None, None, :] * m_sums.H2_H2,
             collision_freqs.H2_H2[None, None, :] * distribution),
            ("H2_H_EL", solver.COLLISIONS.H2_H_EL,
             collision_freqs.H2_H[None, None, :] * m_sums.H2_H,
             collision_freqs.H2_H[None, None, :] * distribution),
            ("H2_P_EL", solver.COLLISIONS.H2_P_EL,
             collision_freqs.H2_P[None, None, :] * m_sums.H2_P,
             collision_freqs.H2_P[None, None, :] * distribution),
            ("H2_P_CX", solver.COLLISIONS.H2_P_CX,
             beta_cx, solver.Internal.Alpha_CX * distribution),
        ]

    rows = []
    maxima = []
    terms = {
        f"{species}_vr": np.asarray(solver.mesh.vr).copy(),
        f"{species}_vx": np.asarray(solver.mesh.vx).copy(),
        f"{species}_x": np.asarray(solver.mesh.x).copy(),
        f"{species}_vr_left_bound": np.asarray(solver.vdiff.vr_left_bound).copy(),
        f"{species}_vr_right_bound": np.asarray(solver.vdiff.vr_right_bound).copy(),
        f"{species}_vx_left_bound": np.asarray(solver.vdiff.vx_left_bound).copy(),
        f"{species}_vx_right_bound": np.asarray(solver.vdiff.vx_right_bound).copy(),
    }
    for operator, enabled, gain, loss in operator_terms:
        if not enabled:
            continue
        gain = np.asarray(gain, dtype=float).copy()
        loss = np.asarray(loss, dtype=float).copy()
        terms[f"{species}_{operator}_gain"] = gain
        terms[f"{species}_{operator}_loss"] = loss
        residuals = []
        for k, xvalue in enumerate(solver.mesh.x):
            gain_density = integrate_distribution_moments(
                gain[:, :, k], solver.mesh.vr, solver.mesh.vx, ("density",),
                vdiff=solver.vdiff, method=solver.distribution_integration,
            )["density"]
            loss_density = integrate_distribution_moments(
                loss[:, :, k], solver.mesh.vr, solver.mesh.vx, ("density",),
                vdiff=solver.vdiff, method=solver.distribution_integration,
            )["density"]
            residual_scale = max(abs(gain_density), abs(loss_density))
            residual = (
                0.0 if residual_scale == 0.0
                else abs(gain_density-loss_density) / residual_scale
            )
            center_gain_density = integrate_distribution_moments(
                gain[:, :, k], solver.mesh.vr, solver.mesh.vx, ("density",),
                vdiff=solver.vdiff, method="center",
            )["density"]
            center_loss_density = integrate_distribution_moments(
                loss[:, :, k], solver.mesh.vr, solver.mesh.vx, ("density",),
                vdiff=solver.vdiff, method="center",
            )["density"]
            center_scale = max(abs(center_gain_density), abs(center_loss_density))
            center_residual = (
                0.0 if center_scale == 0.0
                else abs(center_gain_density-center_loss_density) / center_scale
            )
            integrated_net = integrate_distribution_moments(
                gain[:, :, k] - loss[:, :, k], solver.mesh.vr, solver.mesh.vx,
                ("density",), vdiff=solver.vdiff,
                method=solver.distribution_integration,
            )["density"]
            residuals.append(float(residual))
            rows.append({
                "iteration": state["iteration"], "solver": species,
                "operator": operator, "x_index": int(k), "x_m": float(xvalue),
                "gain_density": float(gain_density), "loss_density": float(loss_density),
                "gain_magnitude": float(abs(gain_density)),
                "loss_magnitude": float(abs(loss_density)),
                "normalized_residual": float(residual),
                "center_gain_density": float(center_gain_density),
                "center_loss_density": float(center_loss_density),
                "center_normalized_residual": float(center_residual),
                "separately_integrated_gain_minus_loss": float(gain_density-loss_density),
                "integral_of_gain_minus_loss_distribution": float(integrated_net),
            })
        if residuals:
            operator_rows = rows[-len(residuals):]
            index = int(np.argmax(residuals))
            selected = operator_rows[index]
            center_index = int(np.argmax([row["center_normalized_residual"] for row in operator_rows]))
            center_selected = operator_rows[center_index]
            maxima.append({
                "iteration": state["iteration"], "solver": species,
                "operator": operator, "maximum_residual": residuals[index],
                "x_index": selected["x_index"], "x_m": selected["x_m"],
                "gain_density": selected["gain_density"],
                "loss_density": selected["loss_density"],
                "gain_magnitude": selected["gain_magnitude"],
                "loss_magnitude": selected["loss_magnitude"],
                "center_maximum_residual": center_selected["center_normalized_residual"],
                "center_maximum_x_index": center_selected["x_index"],
                "center_maximum_x_m": center_selected["x_m"],
            })
    state["final_particle_conservation"][species] = {"rows": rows, "maxima": maxima}
    state["final_collision_terms"][species] = terms


def wrap_method(cls, method_name, label):
    original = getattr(cls, method_name)
    def wrapper(self, *args, **kwargs):
        started = time.perf_counter()
        result = original(self, *args, **kwargs)
        elapsed = time.perf_counter() - started
        if method_name == "_run_generations":
            igen = int(result[-1])
            state["generation_rows"].append({"iteration": state["iteration"], "solver": label,
                "internal_generation_pass": sum(1 for r in state["generation_rows"] if r["iteration"] == state["iteration"] and r["solver"] == label) + 1,
                "final_generation_index": igen, "nonzero_generation_count": igen,
                "generation_zero_included": True, "runtime_seconds": elapsed})
        elif method_name == "_compute_final_errors":
            snapshot_errors(self, label)
            capture_final_collision_terms(self, label, args)
        return result
    setattr(cls, method_name, wrapper)


wrap_method(kinetic_h_module.KineticH, "_run_generations", "H")
wrap_method(kinetic_h2_module.KineticH2, "_run_generations", "H2")
wrap_method(kinetic_h_module.KineticH, "_compute_final_errors", "H")
wrap_method(kinetic_h2_module.KineticH2, "_compute_final_errors", "H2")

original_h2_run = kinetic_h2_module.KineticH2.run_procedure
def h2_run(self, *args, **kwargs):
    state["iteration"] += 1
    state["transfer_index"] = 0
    state["active_transfer"] = None
    started = time.perf_counter()
    result = original_h2_run(self, *args, **kwargs)
    elapsed = time.perf_counter() - started
    current = np.asarray(result.nH2, dtype=float)
    previous = state["previous_nh2"]
    if previous is None:
        previous = np.zeros_like(current)
    denom = float(np.max(current)) if current.size else 0.0
    residual = float(np.max(np.abs(current - previous)) / denom) if denom > 0.0 else 0.0
    state["previous_nh2"] = current.copy()
    vth = np.sqrt(2.0 * CONST.Q * self.mesh.Tnorm / (self.mu * CONST.H_MASS))
    mass = 2.0 * self.mu * CONST.H_MASS
    for species, distribution in (("H2", result.fH2), ("fSH", result.fSH)):
        if distribution is not None:
            save_frame(state["iteration"], species, distribution, self.mesh)
            summary = negative_report(distribution, self.mesh, self.vdiff, vth, mass, species,
                state["iteration"], state["meshes"]["h2_native"]["vr"], state["meshes"]["h2_native"]["vx"])
            state["negative_summary"].append(summary)
    row = next((r for r in state["iteration_rows"] if r["iteration"] == state["iteration"]), None)
    if row is None:
        row = {"iteration": state["iteration"]}
        state["iteration_rows"].append(row)
    row.update({"molecular_density_residual": residual, "molecular_solver_runtime_seconds": elapsed})
    return result
kinetic_h2_module.KineticH2.run_procedure = h2_run

original_h_run = kinetic_h_module.KineticH.run_procedure
def h_run(self, *args, **kwargs):
    started = time.perf_counter()
    result = original_h_run(self, *args, **kwargs)
    elapsed = time.perf_counter() - started
    current = np.asarray(result.nH, dtype=float)
    previous = state["previous_nh"]
    if previous is None:
        previous = np.zeros_like(current)
    denom = float(np.max(current)) if current.size else 0.0
    residual = float(np.max(np.abs(current - previous)) / denom) if denom > 0.0 else 0.0
    state["previous_nh"] = current.copy()
    vth = np.sqrt(2.0 * CONST.Q * self.mesh.Tnorm / (self.mu * CONST.H_MASS))
    mass = self.mu * CONST.H_MASS
    save_frame(state["iteration"], "H", result.fH, self.mesh)
    summary = negative_report(result.fH, self.mesh, self.vdiff, vth, mass, "H",
        state["iteration"], state["meshes"]["h_augmented"]["vr"], state["meshes"]["h_augmented"]["vx"])
    state["negative_summary"].append(summary)
    row = next(r for r in state["iteration_rows"] if r["iteration"] == state["iteration"])
    row.update({"atomic_density_residual": residual, "atomic_solver_runtime_seconds": elapsed})
    return result
kinetic_h_module.KineticH.run_procedure = h_run


# Save Maxwellian target temperatures and drift velocities at their source callsites.
def install_maxwellian_target_capture(module, solver_label):
    original = module.create_shifted_maxwellian
    def wrapped(*args, **kwargs):
        cache = kwargs.get("compensation_cache")
        if cache is not None:
            state["compensation_caches"][id(cache)] = cache
        caller = inspect.currentframe().f_back
        solver = caller.f_locals.get("self")
        mesh = getattr(solver, "mesh", None)
        temperature = np.asarray(array_arg(args, kwargs, 2, "Tmaxwell"), dtype=float).reshape(-1)
        drift = np.asarray(array_arg(args, kwargs, 3, "vx_shift"), dtype=float).reshape(-1)
        mu = array_arg(args, kwargs, 4, "mu")
        mol = array_arg(args, kwargs, 5, "mol")
        tnorm = array_arg(args, kwargs, 6, "Tnorm")
        if mesh is not None:
            x = np.asarray(mesh.x)
            if temperature.size == 1 and x.size > 1:
                temperature = np.full(x.size, temperature[0])
            if drift.size == 1 and x.size > 1:
                drift = np.full(x.size, drift[0])
            count_key = (state["iteration"], solver_label)
            state["maxwellian_target_call_counts"][count_key] += 1
            call_index = state["maxwellian_target_call_counts"][count_key]
            for k in range(min(x.size, temperature.size, drift.size)):
                state["maxwellian_targets"].append({"iteration": state["iteration"], "solver": solver_label,
                    "call_index": call_index, "caller": caller.f_code.co_name,
                    "caller_line": caller.f_lineno, "x_index": k, "x_m": float(x[k]),
                    "target_temperature_eV": float(temperature[k]), "target_mean_velocity_m_s": float(drift[k]),
                    "isotope_mu": int(mu) if mu is not None else None,
                    "molecular_mass_multiplier": int(mol) if mol is not None else None,
                    "Tnorm_eV": float(np.asarray(tnorm).reshape(-1)[0])})
        return original(*args, **kwargs)
    module.create_shifted_maxwellian = wrapped

install_maxwellian_target_capture(kinetic_h_module, "H")
install_maxwellian_target_capture(kinetic_h2_module, "H2")
original_wall_and_nodes = kn1d_module._wall_maxwellian_and_atomic_e0
def wall_and_nodes(*args, **kwargs):
    maxwellian, nodes = original_wall_and_nodes(*args, **kwargs)
    state["energy_nodes_eV"] = np.asarray(nodes, dtype=float).copy()
    return maxwellian, nodes
kn1d_module._wall_maxwellian_and_atomic_e0 = wall_and_nodes


# Capture every internal Maxwellian compensation call and its convergence data.
original_internal_compensation = maxwell_module.compensate_distribution_pchip
def internal_compensation(*args, **kwargs):
    started = time.perf_counter()
    try:
        distribution, diag = original_internal_compensation(*args, **kwargs)
    except BaseException as exc:
        state["internal_compensation"].append({"iteration": state["iteration"], "status": "failed",
            "runtime_seconds": time.perf_counter() - started, "exception": f"{type(exc).__name__}: {exc}"})
        raise
    status = "exponential_shape_compensation" if diag.iterations else (
        "density_only_normalization" if diag.normalization_factor != 1.0 else "no_correction")
    state["internal_compensation"].append({"iteration": state["iteration"], "status": status,
        "runtime_seconds": time.perf_counter() - started, "iterations": int(diag.iterations),
        "pchip_reconstructions": int(diag.pchip_reconstructions),
        "forward_jacobians": int(diag.forward_jacobians),
        "central_jacobians": int(diag.central_jacobians),
        "jacobian_residual_evaluations": int(diag.jacobian_residual_evaluations),
        "line_search_evaluations": int(diag.line_search_evaluations),
        "jacobian_fallbacks": int(diag.jacobian_fallbacks),
        "normalization_factor": float(diag.normalization_factor),
        "normalized_velocity_residual": float(diag.normalized_velocity_residual),
        "normalized_energy_residual": float(diag.normalized_energy_residual)})
    return distribution, diag
maxwell_module.compensate_distribution_pchip = internal_compensation


# Record pre-compensation PCHIP residuals without changing compensation behavior.
original_remap_compensation = interp_module.compensate_distribution_pchip
def remap_compensation(*args, **kwargs):
    f, vdiff, vr, vx, vth, mass, target_density, target_momentum, target_energy = args[:9]
    target_density = float(target_density)
    before = integrate_distribution_moments(f, vr, vx,
        ("density", "axial_flux", "total_random_energy"), vdiff=vdiff,
        method="pchip", reference_velocity=0.0)
    density = float(before["density"])
    mean_normalized = float(before["axial_flux"] / density) if density else 0.0
    energy_normalized = float(before["total_random_energy"] / density) if density else 0.0
    target_u = float(target_momentum / (mass * target_density * vth)) if target_density else 0.0
    target_e = float(2.0 * target_energy / (mass * target_density * vth**2)) if target_density else 0.0
    caller = inspect.currentframe().f_back
    plane = caller.f_locals.get("k")
    destination = caller.f_locals.get("mesh_b")
    x_m = float(destination.x[int(plane)]) if destination is not None and plane is not None else np.nan
    state["last_remap_slice"] = {"iteration": state["iteration"], "transfer": state["active_transfer"],
        "plane": int(plane) if plane is not None else -1, "x_m": x_m,
        "distribution": np.asarray(f, dtype=float).copy(), "vr": np.asarray(vr).copy(), "vx": np.asarray(vx).copy()}
    rec = {"iteration": state["iteration"], "transfer": state["active_transfer"],
        "plane": int(plane) if plane is not None else -1, "x_m": x_m,
        "target_density": target_density, "target_momentum": float(target_momentum),
        "target_kinetic_energy": float(target_energy), "pre_density": density,
        "pre_density_relative_residual": density / target_density - 1.0 if target_density else 0.0,
        "pre_normalized_mean_velocity": mean_normalized, "target_normalized_mean_velocity": target_u,
        "pre_normalized_second_moment": energy_normalized, "target_normalized_second_moment": target_e}
    try:
        distribution, diag = original_remap_compensation(*args, **kwargs)
    except BaseException as exc:
        rec.update({"status": "failed", "exception": f"{type(exc).__name__}: {exc}"})
        state["remap_targets"].append(rec)
        raise
    rec.update({"status": "exponential_shape_compensation" if diag.iterations else (
        "density_only_normalization" if diag.normalization_factor != 1.0 else "no_correction"),
        "iterations": int(diag.iterations), "pchip_reconstructions": int(diag.pchip_reconstructions),
        "forward_jacobians": int(diag.forward_jacobians),
        "central_jacobians": int(diag.central_jacobians),
        "jacobian_residual_evaluations": int(diag.jacobian_residual_evaluations),
        "line_search_evaluations": int(diag.line_search_evaluations),
        "jacobian_fallbacks": int(diag.jacobian_fallbacks),
        "normalization_factor": float(diag.normalization_factor),
        "post_normalized_velocity_residual": float(diag.normalized_velocity_residual),
        "post_normalized_energy_residual": float(diag.normalized_energy_residual)})
    state["remap_targets"].append(rec)
    return distribution, diag
interp_module.compensate_distribution_pchip = remap_compensation


original_coupled_remap = kn1d_module._coupled_velocity_remap
def coupled_remap(*args, **kwargs):
    state["transfer_index"] += 1
    transfer = {1: "fH_to_fHM", 2: "fH2_to_fH2A", 3: "fSH_to_fSHA"}.get(state["transfer_index"], f"transfer_{state['transfer_index']}")
    state["active_transfer"] = transfer
    started = time.perf_counter()
    distribution, diagnostics = original_coupled_remap(*args, **kwargs)
    elapsed = time.perf_counter() - started
    destination = args[2]
    state["remap_rows"].append({"iteration": state["iteration"], "transfer": transfer,
        "runtime_seconds": elapsed, "diagnostic_planes": len(diagnostics)})
    for row in diagnostics:
        value = dict(row)
        value.update({"iteration": state["iteration"], "transfer": transfer,
            "x_m": float(destination.x[int(row["plane"])]) if int(row["plane"]) < destination.x.size else np.nan})
        state["remap_rows"].append(value)
    state["active_transfer"] = None
    return distribution, diagnostics
kn1d_module._coupled_velocity_remap = coupled_remap


original_wall_balance = kn1d_module.coupled_wall_particle_balance
def wall_balance(*args, **kwargs):
    balance = original_wall_balance(*args, **kwargs)
    caller = inspect.currentframe().f_back
    kh2_result = caller.f_locals.get("kh2_results")
    expected = float(kh2_result.GammaxH2[0]) if kh2_result is not None else np.nan
    row = {"iteration": state["iteration"], **balance,
        "molecular_solver_net_flux": expected,
        "molecular_flux_closure_absolute_error": float(balance["molecular_net_flux"] - expected) if np.isfinite(expected) else np.nan}
    row["molecular_flux_closure_relative_error"] = (
        abs(row["molecular_flux_closure_absolute_error"]) / max(abs(expected), abs(balance["molecular_net_flux"]), np.finfo(float).tiny)
        if np.isfinite(expected) else np.nan)
    state["wall_rows"].append(row)
    return balance
kn1d_module.coupled_wall_particle_balance = wall_balance


# Record SciPy and solver warnings per coupled iteration without flooding the terminal.
def record_warning(message, category, filename, lineno, file=None, line=None):
    key = (state["iteration"], category.__name__, str(message), str(Path(filename).resolve()), int(lineno))
    state["warnings"][key] += 1


# Load the accepted I1F physical input and PCHIP configuration snapshot.
config = json.loads((RUN_DIR / "run_configuration.json").read_text(encoding="utf-8"))
for key in ("x", "Ti", "Te", "n", "vxi", "LC", "PipeDia"):
    config[key] = np.asarray(config[key], dtype=float)
config.update({
    "max_gen": 100,
    "max_iter": 50,
    "compute_errors": 1,
    "debrief": 0,
    "Hdebrief": 1,
    "H2debrief": 1,
    "distribution_integration": "pchip",
    "atomic_spacing_policy": "warn",
    "config_path": str(RUN_DIR / "config.toml"),
    "File": str(OUT / "model_output"),
})
start = time.perf_counter()
status = "completed"
exception = None
result = None
run_log = OUT / "run.log"
try:
    with run_log.open("w", encoding="utf-8") as log, contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
        with warnings.catch_warnings():
            warnings.simplefilter("always")
            warnings.showwarning = record_warning
            result = kn1d_module.kn1d(**config)
except BaseException as exc:
    status = "failed"
    exception = {"type": type(exc).__name__, "message": str(exc), "traceback": traceback.format_exc(),
                 "iteration": state["iteration"]}

runtime = time.perf_counter() - start

# Finish the per-coupled-iteration timing rows.
for row in state["iteration_rows"]:
    row["internal_seed_passes"] = sum(1 for r in state["generation_rows"] if r["iteration"] == row["iteration"] and r["solver"] == "H")
    row["atomic_collision_generation_count"] = sum(r["nonzero_generation_count"] for r in state["generation_rows"] if r["iteration"] == row["iteration"] and r["solver"] == "H")
    row["molecular_collision_generation_count"] = sum(r["nonzero_generation_count"] for r in state["generation_rows"] if r["iteration"] == row["iteration"] and r["solver"] == "H2")
    row["remapping_runtime_seconds"] = sum(r["runtime_seconds"] for r in state["remap_rows"] if r.get("iteration") == row["iteration"] and "diagnostic_planes" in r)
    comp = [r for r in state["internal_compensation"] if r["iteration"] == row["iteration"]]
    row["internal_maxwellian_compensation_calls"] = len(comp)
    row["internal_maxwellian_newton_iterations"] = sum(r.get("iterations", 0) for r in comp)
    row["internal_maxwellian_compensation_runtime_seconds"] = sum(r.get("runtime_seconds", 0.0) for r in comp)
    row["internal_maxwellian_density_only_count"] = sum(r["status"] == "density_only_normalization" for r in comp)
    row["internal_maxwellian_shape_count"] = sum(r["status"] == "exponential_shape_compensation" for r in comp)
    row["internal_maxwellian_no_correction_count"] = sum(r["status"] == "no_correction" for r in comp)

write_csv(OUT / "iteration_diagnostics.csv", state["iteration_rows"])
write_csv(OUT / "generation_passes.csv", state["generation_rows"])
write_csv(OUT / "remap_calls_and_planes.csv", state["remap_rows"])
write_csv(OUT / "remap_target_residuals.csv", state["remap_targets"])
write_csv(OUT / "internal_maxwellian_compensation.csv", state["internal_compensation"])
write_csv(OUT / "internal_maxwellian_targets.csv", state["maxwellian_targets"])
write_csv(OUT / "wall_particle_balance.csv", state["wall_rows"])
write_csv(OUT / "negative_distribution_summary.csv", state["negative_summary"])
write_csv(OUT / "negative_distribution_spatial.csv", state["negative_spatial"])
write_json(OUT / "operator_conservation_diagnostics.json", state["conservation"])
particle_rows = [row for record in state["final_particle_conservation"].values() for row in record["rows"]]
particle_maxima = [row for record in state["final_particle_conservation"].values() for row in record["maxima"]]
write_csv(OUT / "particle_conservation_spatial.csv", particle_rows)
write_json(OUT / "particle_conservation_maxima.json", particle_maxima)
collision_payload = {}
for captured in state["final_collision_terms"].values():
    collision_payload.update(captured)
if collision_payload:
    np.savez_compressed(OUT / "final_collision_terms.npz", **collision_payload)
warning_rows = [{"iteration": key[0], "category": key[1], "message": key[2], "file": key[3], "line": key[4], "count": count}
                for key, count in state["warnings"].items()]
write_csv(OUT / "warnings_by_iteration.csv", warning_rows)

# Archive every captured distribution for evolution/negative-sample review and failure recovery.
frame_payload = {}
for index, (iteration, species, distribution) in enumerate(state["frames"]):
    frame_payload[f"i{iteration:03d}_{species}_{index:04d}"] = distribution
for name, grid in state["meshes"].items():
    for key in ("vr", "vx", "x"):
        frame_payload[f"grid_{name}_{key}"] = grid[key]
    frame_payload[f"grid_{name}_Tnorm_eV"] = np.asarray(grid["Tnorm"])
if frame_payload:
    np.savez_compressed(OUT / "iteration_distributions_and_grids.npz", **frame_payload)
if exception:
    write_json(OUT / "failure.json", exception)
    write_json(OUT / "failure_targets_and_diagnostics.json", {
        "iteration": state["iteration"], "last_distributions": {k: {"shape": v.shape, "min": float(np.min(v)), "max": float(np.max(v))}
            for k, v in state["last_distributions"].items()}, "meshes": state["meshes"],
        "last_remap_slice_metadata": {k: v for k, v in (state["last_remap_slice"] or {}).items() if k not in ("distribution", "vr", "vx")},
        "remap_targets": state["remap_targets"][-200:], "negative_summary": state["negative_summary"][-100:]})
    if state["last_remap_slice"] is not None:
        np.savez_compressed(OUT / "failing_remap_slice.npz", **state["last_remap_slice"])

summary = {
    "status": status,
    "exception": exception,
    "runtime_seconds": runtime,
    "configuration": {"integration": "pchip", "max_gen": 100, "max_iter": 50,
        "compute_errors": 1, "atomic_spacing_policy": "warn", "truncate": 1e-3,
        "config_path": config["config_path"]},
    "coupled_iterations_completed": len(state["iteration_rows"]),
    "atomic_run_procedure_calls": sum(1 for r in state["iteration_rows"] if "atomic_solver_runtime_seconds" in r),
    "molecular_run_procedure_calls": sum(1 for r in state["iteration_rows"] if "molecular_solver_runtime_seconds" in r),
    "internal_seed_generation_passes": len(state["generation_rows"]),
    "warnings_total": int(sum(state["warnings"].values())),
    "warnings_by_type": [{"category": k[1], "message": k[2], "count": v} for k, v in state["warnings"].items()],
    "final_iteration": state["iteration_rows"][-1] if state["iteration_rows"] else None,
    "energy_nodes_eV": state["energy_nodes_eV"],
    "grid_summary": {name: {"radial_node_count": int(len(grid["vr"])), "axial_node_count": int(len(grid["vx"])),
        "spatial_node_count": int(len(grid["x"])), "Tnorm_eV": float(grid["Tnorm"]),
        "vr": grid["vr"], "vx": grid["vx"]} for name, grid in state["meshes"].items()},
    "wall_particle_balance_last": state["wall_rows"][-1] if state["wall_rows"] else None,
    "maxwellian_cache_stats": [cache.info() for cache in state["compensation_caches"].values()],
    "jacobian_counts": {
        name: sum(int(row.get(name, 0)) for row in state["internal_compensation"] + state["remap_targets"])
        for name in ("forward_jacobians", "central_jacobians", "jacobian_residual_evaluations",
                     "line_search_evaluations", "jacobian_fallbacks")
    },
    "outputs": {"iteration_diagnostics": "iteration_diagnostics.csv", "frames": "iteration_distributions_and_grids.npz",
        "particle_conservation_spatial": "particle_conservation_spatial.csv",
        "particle_conservation_maxima": "particle_conservation_maxima.json",
        "final_collision_terms": "final_collision_terms.npz"},
    "final_collision_terms_iteration": max((entry["rows"][0]["iteration"] for entry in state["final_particle_conservation"].values() if entry["rows"]), default=None),
}
write_json(OUT / "run_summary.json", summary)
print(json.dumps(primitive(summary), indent=2))


# On a successful run, compute both quadrature conventions for each final saved distribution.
def moment_report(distribution, vr, vx, x, vth, physical_mass, method):
    vdiff = VSpace_Differentials(vr, vx)
    out = {k: np.zeros(len(x)) for k in ("density", "flux", "mean_velocity", "pressure_eV_m3", "temperature_eV", "qx", "qx_total")}
    for k in range(len(x)):
        kwargs = {"vdiff": vdiff, "method": method}
        if method == "center":
            kwargs.update({"dvr_vol": vdiff.dvr_vol, "dvx": vdiff.dvx})
        m = integrate_distribution_moments(distribution[:, :, k], vr, vx,
            ("density", "axial_flux", "radial_second", "axial_second_centered", "total_random_energy", "axial_energy_flux"),
            reference_velocity=None, **kwargs)
        density = float(m["density"])
        flux = float(vth * m["axial_flux"])
        pressure = float(physical_mass * vth**2 / (3.0 * CONST.Q) * m["total_random_energy"])
        pi_xx = float(physical_mass * vth**2 / CONST.Q * m["axial_second_centered"] - pressure)
        qx = float(0.5 * physical_mass * vth**3 * m["axial_energy_flux"])
        qx_total = float(kn1d_module.total_kinetic_energy_flux(
            np.asarray([density]), physical_mass, np.asarray([flux / density if density else 0.0]),
            np.asarray([pressure]), np.asarray([pi_xx]), np.asarray([qx]), q=CONST.Q)[0])
        out["density"][k] = density
        out["flux"][k] = flux
        out["mean_velocity"][k] = flux / density if density else 0.0
        out["pressure_eV_m3"][k] = pressure
        out["temperature_eV"][k] = pressure / density if density else 0.0
        out["qx"][k] = qx
        out["qx_total"][k] = qx_total
    return out


if status == "completed":
    try:
        output_dir = OUT / "model_output"
        with np.load(output_dir / "KN1D_mesh.npz") as meshdata, \
             np.load(output_dir / "KN1D_H.npz") as hdata, \
             np.load(output_dir / "KN1D_H2.npz") as h2data, \
             np.load(ROOT / "reproducibility/cmod/reference/center/KN1D_mesh.npz") as cmeshdata, \
             np.load(ROOT / "reproducibility/cmod/reference/center/KN1D_H.npz") as chdata, \
             np.load(ROOT / "reproducibility/cmod/reference/center/KN1D_H2.npz") as ch2data:
            profiles = []
            comparisons = []
            plots = []
            plot_groups = [
                ("atomic density", "H", "nH", "nH_pchip"),
                ("molecular density", "H2", "nH2", "nH2_pchip"),
                ("atomic temperature", "H", "TH", "TH_pchip"),
                ("molecular temperature", "H2", "TH2", "TH2_pchip"),
                ("atomic flux", "H", "GammaxH", "GammaxH_pchip"),
                ("molecular flux", "H2", "GammaxH2", "GammaxH2_pchip"),
                ("atomic mean velocity", "H", "VxH", "VxH_pchip"),
                ("molecular mean velocity", "H2", "VxH2", "VxH2_pchip"),
                ("ionization source", "H", "Sion", "Sion"),
                ("molecular loss", "H2", "Sloss", "Sloss"),
                ("atomic production from molecules", "H", "RxH2_H", "RxH2_H"),
                ("atomic energy balance", "H", "QH_total", "QH_total"),
                ("molecular energy balance", "H2", "QH2_total", "QH2_total"),
            ]
            for species, data, cdata, xkey in (("H", hdata, chdata, "xH_s"), ("H2", h2data, ch2data, "xH2_s")):
                x = np.asarray(meshdata["xH_s" if species == "H" else "xH2_s"])
                vr = np.asarray(meshdata["vrA_s" if species == "H" else "vrM_s"])
                vx = np.asarray(meshdata["vxA_s" if species == "H" else "vxM_s"])
                tnorm = float(meshdata["TnormA_s" if species == "H" else "TnormM_s"])
                vth = np.sqrt(2.0 * CONST.Q * tnorm / (float(meshdata["mu_s"]) * CONST.H_MASS))
                mass = (float(meshdata["mu_s"]) * CONST.H_MASS) * (1.0 if species == "H" else 2.0)
                dist = np.asarray(data["fH" if species == "H" else "fH2"])
                method_reports = {
                    "PCHIP_solution_CENTER_integration": moment_report(dist, vr, vx, x, vth, mass, "center"),
                    "PCHIP_solution_PCHIP_integration": moment_report(dist, vr, vx, x, vth, mass, "pchip"),
                }
                cvr = np.asarray(cmeshdata["vrA_s" if species == "H" else "vrM_s"])
                cvx = np.asarray(cmeshdata["vxA_s" if species == "H" else "vxM_s"])
                cdist = np.asarray(cdata["fH" if species == "H" else "fH2"])
                ctnorm = float(cmeshdata["TnormA_s" if species == "H" else "TnormM_s"])
                cvth = np.sqrt(2.0 * CONST.Q * ctnorm / (float(cmeshdata["mu_s"]) * CONST.H_MASS))
                cmass = mass
                method_reports["CENTER_solution_CENTER_integration"] = moment_report(cdist, cvr, cvx, x, cvth, cmass, "center")
                method_reports["CENTER_solution_PCHIP_integration"] = moment_report(cdist, cvr, cvx, x, cvth, cmass, "pchip")
                for solution, values in method_reports.items():
                    integration = "PCHIP" if solution.endswith("PCHIP_integration") else "CENTER"
                    for k, xvalue in enumerate(x):
                        profiles.append({"species": species, "solution": solution, "moment_method": integration,
                            "x_m": float(xvalue), **{name: float(arr[k]) for name, arr in values.items()}})

            field_map = [
                ("H", "nH", "nH_pchip"), ("H", "GammaxH", "GammaxH_pchip"), ("H", "VxH", "VxH_pchip"),
                ("H", "TH", "TH_pchip"), ("H", "qxH", "qxH_pchip"), ("H", "qxH_total", "qxH_total_pchip"),
                ("H", "Sion", "Sion"), ("H", "NetHSource", "NetHSource"), ("H", "QH_total", "QH_total"),
                ("H", "RxHCX", "RxHCX"), ("H", "RxH2_H", "RxH2_H"), ("H", "RxP_H", "RxP_H"),
                ("H", "EHCX", "EHCX"), ("H", "EH2_H", "EH2_H"), ("H", "EP_H", "EP_H"),
                ("H2", "nH2", "nH2_pchip"), ("H2", "GammaxH2", "GammaxH2_pchip"), ("H2", "VxH2", "VxH2_pchip"),
                ("H2", "TH2", "TH2_pchip"), ("H2", "qxH2", "qxH2_pchip"), ("H2", "qxH2_total", "qxH2_total_pchip"),
                ("H2", "Sloss", "Sloss"), ("H2", "QH2_total", "QH2_total"), ("H2", "RxH2", "RxH2"),
                ("H2", "RxH_H2", "RxH_H2"), ("H2", "RxP_H2", "RxP_H2"), ("H2", "EH_H2", "EH_H2"),
                ("H2", "NuE", "NuE"), ("H2", "NuDis", "NuDis"), ("H2", "SH", "SH"), ("H2", "SP", "SP"),
            ]
            for species, center_data, pchip_data in (("H", chdata, hdata), ("H2", ch2data, h2data)):
                x = np.asarray(cmeshdata["xH_s" if species == "H" else "xH2_s"])
                for sp, field, pfield in field_map:
                    if sp != species or field not in center_data.files or pfield not in pchip_data.files:
                        continue
                    center_values = np.asarray(center_data[field])
                    pchip_values = np.asarray(pchip_data[pfield])
                    if center_values.ndim != 1 or pchip_values.shape != center_values.shape:
                        continue
                    for k, xvalue in enumerate(x):
                        base = float(center_values[k])
                        value = float(pchip_values[k])
                        comparisons.append({"species": species, "field": field, "x_m": float(xvalue),
                            "CENTER_converged": base, "PCHIP_final": value, "difference": value-base,
                            "relative_difference_to_CENTER": (value-base)/abs(base) if base != 0 else np.nan})
            write_csv(OUT / "cross_method_moments.csv", profiles)
            write_csv(OUT / "profile_comparison.csv", comparisons)

            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, axes = plt.subplots(4, 2, figsize=(14, 16), constrained_layout=True)
            panels = [
                (axes[0,0], "H density", "H", "nH", "nH_pchip", "xH_s"),
                (axes[0,1], "H2 density", "H2", "nH2", "nH2_pchip", "xH2_s"),
                (axes[1,0], "H temperature", "H", "TH", "TH_pchip", "xH_s"),
                (axes[1,1], "H2 temperature", "H2", "TH2", "TH2_pchip", "xH2_s"),
                (axes[2,0], "H particle flux", "H", "GammaxH", "GammaxH_pchip", "xH_s"),
                (axes[2,1], "H2 particle flux", "H2", "GammaxH2", "GammaxH2_pchip", "xH2_s"),
                (axes[3,0], "H ionization source", "H", "Sion", "Sion", "xH_s"),
                (axes[3,1], "H2 loss source", "H2", "Sloss", "Sloss", "xH2_s"),
            ]
            for ax, title, species, field, pfield, xkey in panels:
                x = np.asarray(cmeshdata[xkey])
                center_data = chdata if species == "H" else ch2data
                pchip_data = hdata if species == "H" else h2data
                if field in center_data.files and pfield in pchip_data.files:
                    ax.plot(x, center_data[field], label="CENTER converged", linewidth=1.4)
                    ax.plot(x, pchip_data[pfield], label="PCHIP final", linewidth=1.4)
                ax.set_title(title); ax.set_xlabel("x (m)"); ax.grid(True, alpha=0.3); ax.legend()
            fig.savefig(OUT / "cmod_center_vs_pchip_profiles.png", dpi=160)
            plt.close(fig)
    except BaseException as exc:
        write_json(OUT / "postprocess_failure.json", {"type": type(exc).__name__, "message": str(exc), "traceback": traceback.format_exc()})
