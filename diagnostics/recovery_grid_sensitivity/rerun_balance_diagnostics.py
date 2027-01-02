from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import run_comparison as runner
import KN1DPy.kn1d as kn1d_module
from KN1DPy.common import constants as CONST
from KN1DPy.distribution_integration import integrate_distribution_moments
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from KN1DPy.kinetic_h import KineticH
from KN1DPy.kinetic_h2 import KineticH2

BASE_OUTPUT = Path(__file__).resolve().parent / "balance_reruns"


def _array_fields(obj, prefix):
    values = {}
    for name, value in vars(obj).items():
        if isinstance(value, np.ndarray):
            values[f"{prefix}_{name}"] = np.asarray(value)
        elif isinstance(value, (float, int, np.floating, np.integer, bool)):
            values[f"{prefix}_{name}"] = np.asarray(value)
    return values


def _collision_fields(obj, prefix):
    values = {}
    for name, value in vars(obj).items():
        if isinstance(value, np.ndarray):
            values[f"{prefix}_{name}"] = np.asarray(value)
        elif isinstance(value, (float, int, np.floating, np.integer, bool)):
            values[f"{prefix}_{name}"] = np.asarray(value)
    return values


def _distribution_moments(f, mesh, method):
    d = VSpace_Differentials(mesh.vr, mesh.vx)
    names = ("density", "axial_flux", "total_random_energy")
    data = np.empty((mesh.x.size, len(names)), dtype=float)
    for k in range(mesh.x.size):
        got = integrate_distribution_moments(
            f[:, :, k], mesh.vr, mesh.vx, names,
            dvr_vol=d.dvr_vol, dvx=d.dvx, vdiff=d, method=method,
            reference_velocity=0.0,
        )
        data[k] = [got[name] for name in names]
    return data


def _instrument(output_dir):
    captured = {"species": {}, "remaps": []}
    run_mu = int(runner.readsav(str(runner.INPUT))["mu"])
    originals = []
    original_kn1d = runner.kn1d
    original_remap = kn1d_module.interp_fvrvxx

    def diagnostic_kn1d(*args, **kwargs):
        kwargs["compute_errors"] = 1
        return original_kn1d(*args, **kwargs)

    runner.kn1d = diagnostic_kn1d

    def wrap_compile(cls, label, arg_names):
        original = cls._compile_results

        def wrapped(self, *args, **kwargs):
            result = original(self, *args, **kwargs)
            state = {}
            for name, value in zip(arg_names, args):
                if isinstance(value, np.ndarray):
                    state[name] = value
                elif hasattr(value, "__dict__"):
                    state.update(_collision_fields(value, name))
            state.update(_array_fields(result, "result"))
            state.update(_array_fields(self.Output, "output"))
            for field in (
                "Sn", "Alpha_CX", "Alpha_Loss", "fw_hat", "vr2vx2",
                "alpha_ion", "Rec", "ni", "fi_hat", "fHp_hat",
            ):
                value = getattr(self.Internal, field, None)
                if isinstance(value, np.ndarray):
                    state["internal_" + field] = value
            for name in ("vr", "vx", "x", "dvr_vol", "dvx", "vth"):
                value = getattr(self, name, None)
                if value is None and name in ("vr", "vx", "x"):
                    value = getattr(self.mesh, name, None)
                if value is not None:
                    state["grid_" + name] = np.asarray(value)
            state["grid_Tnorm"] = np.asarray(self.mesh.Tnorm)
            state["grid_velocity_shape"] = np.asarray([self.nvr, self.nvx, self.nx])
            for field in ("NuLoss", "GammaxH_incoming", "GammaxH_outgoing", "GammaxH2_incoming", "GammaxH2_outgoing"):
                value = getattr(self, field, None)
                if value is not None:
                    state["solver_" + field] = np.asarray(value)
            captured["species"][label] = state
            return result

        cls._compile_results = wrapped
        originals.append((cls, "_compile_results", original))

    def wrap_errors(cls, label):
        original = cls._compute_final_errors

        def wrapped(self, *args, **kwargs):
            result = original(self, *args, **kwargs)
            captured["species"].setdefault(label, {})["errors"] = _array_fields(
                self.Errors, "error"
            )
            return result

        cls._compute_final_errors = wrapped
        originals.append((cls, "_compute_final_errors", original))

    wrap_compile(KineticH, "atomic", (
        "f", "n_seed", "source_distribution", "wall_loss", "total_loss",
        "cx_gain_sum", "collision_frequencies", "elastic_gain_sums",
    ))
    wrap_compile(KineticH2, "molecular", (
        "f", "source_rate", "wall_loss", "total_loss", "cx_gain_sum",
        "wall_gain_sum", "collision_frequencies", "elastic_gain_sums",
    ))
    wrap_errors(KineticH, "atomic")
    wrap_errors(KineticH2, "molecular")

    def wrapped_remap(fa, mesh_a, mesh_b, *args, **kwargs):
        fb = original_remap(fa, mesh_a, mesh_b, *args, **kwargs)
        output = fb[0] if isinstance(fb, tuple) else fb
        integration = kwargs.get("distribution_integration", "center")
        remapping = kwargs.get("remapping_method", "center")
        method = "pchip" if remapping == "pchip" else integration
        source_mu = int(getattr(mesh_a, "mu", run_mu))
        target_mu = int(getattr(mesh_b, "mu", run_mu))
        source_mass = source_mu * CONST.H_MASS * (2 if mesh_a.mesh_type == "h2" else 1)
        target_mass = target_mu * CONST.H_MASS * (2 if mesh_b.mesh_type == "h2" else 1)
        source_vth = np.sqrt(2 * CONST.Q * mesh_a.Tnorm / source_mass)
        target_vth = np.sqrt(2 * CONST.Q * mesh_b.Tnorm / target_mass)
        entry = {
            "index": len(captured["remaps"]),
            "method": method,
            "remapping_method": remapping,
            "correct": bool(kwargs.get("correct", 1)),
            "source_mesh_type": mesh_a.mesh_type,
            "target_mesh_type": mesh_b.mesh_type,
            "source_vth": np.asarray(source_vth),
            "target_vth": np.asarray(target_vth),
            "source_mass_kg": np.asarray(source_mass),
            "target_mass_kg": np.asarray(target_mass),
            "source_x": np.asarray(mesh_a.x),
            "target_x": np.asarray(mesh_b.x),
            "source_vr": np.asarray(mesh_a.vr),
            "source_vx": np.asarray(mesh_a.vx),
            "target_vr": np.asarray(mesh_b.vr),
            "target_vx": np.asarray(mesh_b.vx),
            "source_Tnorm": np.asarray(mesh_a.Tnorm),
            "target_Tnorm": np.asarray(mesh_b.Tnorm),
            "source_moments_density_flux_energy": _distribution_moments(fa, mesh_a, method),
            "target_moments_density_flux_energy": _distribution_moments(output, mesh_b, method),
        }
        captured["remaps"].append(entry)
        return fb

    kn1d_module.interp_fvrvxx = wrapped_remap
    originals.append((kn1d_module, "interp_fvrvxx", original_remap))
    return captured, originals, original_kn1d


def _restore(originals, original_kn1d):
    for owner, name, original in reversed(originals):
        setattr(owner, name, original)
    runner.kn1d = original_kn1d


def _write_capture(path, captured):
    arrays = {}
    remap_meta = []
    for label, state in captured["species"].items():
        for name, value in state.items():
            if isinstance(value, dict):
                arrays.update({f"{label}_{name}_{key}": val for key, val in value.items()})
            else:
                arrays[f"{label}_{name}"] = value
    for entry in captured["remaps"]:
        index = entry["index"]
        metadata = {key: value for key, value in entry.items() if not isinstance(value, np.ndarray)}
        remap_meta.append(metadata)
        for key, value in entry.items():
            if isinstance(value, np.ndarray):
                arrays[f"remap_{index}_{key}"] = value
    np.savez_compressed(path / "balance_states.npz", **arrays)
    (path / "balance_states_metadata.json").write_text(
        json.dumps({"remaps": remap_meta}, indent=2, sort_keys=True), encoding="utf-8"
    )


def run(method, mesh_h, mesh_h2):
    run_name = f"{mesh_h:02d}_{mesh_h2:02d}/" + ("center" if method == "center" else "restricted_hybrid")
    output_dir = BASE_OUTPUT / run_name
    output_dir.mkdir(parents=True, exist_ok=True)
    config = runner.get_config(str(runner.BASE_CONFIG))
    config["kinetic_h"]["mesh_size"] = int(mesh_h)
    config["kinetic_h2"]["mesh_size"] = int(mesh_h2)
    config.setdefault("numerical", {})["distribution_integration"] = method
    config.setdefault("collisions", {})["SIMPLE_CX"] = False
    config["collisions"]["H_P_CX"] = True
    config["collisions"]["H2_P_CX"] = True
    (output_dir / "effective_config.json").write_text(
        json.dumps(config, indent=2, sort_keys=True, default=str), encoding="utf-8"
    )
    old_output = runner.OUTPUT
    runner.OUTPUT = output_dir
    captured, originals, original_kn1d = _instrument(output_dir)
    try:
        results, stats = runner.run_one(method, mesh_h, mesh_h2)
    finally:
        _restore(originals, original_kn1d)
        runner.OUTPUT = old_output
    _write_capture(output_dir, captured)
    reference_method = "center" if method == "center" else "restricted_hybrid"
    reference_profiles = (
        Path(__file__).resolve().parent / "runs" / f"{mesh_h:02d}_{mesh_h2:02d}"
        / reference_method / "profiles.npz"
    )
    validation = {}
    with np.load(reference_profiles) as reference:
        for field in runner.PROFILE_FIELDS:
            old = np.asarray(reference[field])
            new = np.asarray(getattr(results, field))
            scale = float(np.max(np.abs(old))) if old.size else 0.0
            validation[field] = {
                "max_absolute_difference": float(np.max(np.abs(new-old))) if old.size else 0.0,
                "max_relative_to_profile_scale": (
                    float(np.max(np.abs(new-old))/scale) if scale else 0.0
                ),
            }
    stats["reference_profile_validation"] = validation
    stats_path = output_dir / "metadata.json"
    stats["seed_iteration_calls"] = {
        "atomic": len(stats.get("atomic_generation_counts", [])),
        "molecular": len(stats.get("molecular_generation_counts", [])),
    }
    stats["diagnostic_capture"] = "full final kinetic state and production error arrays; no physical model changes"
    json_stats = {key: value for key, value in stats.items() if not key.endswith("_state")}
    stats_path.write_text(json.dumps(json_stats, indent=2, sort_keys=True), encoding="utf-8")
    return stats


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--method", choices=("center", "pchip", "both"), default="both")
    parser.add_argument("--mesh-h", type=int, required=True)
    parser.add_argument("--mesh-h2", type=int, required=True)
    args = parser.parse_args()
    methods = ("center", "pchip") if args.method == "both" else (args.method,)
    for method in methods:
        print(f"Starting {args.mesh_h}/{args.mesh_h2} {method}", flush=True)
        stats = run(method, args.mesh_h, args.mesh_h2)
        print(json.dumps({
            "method": method,
            "total_seconds": stats["total_seconds"],
            "coupled_iterations": stats["coupled_iterations"],
            "convergence": stats["coupled_convergence_status"],
            "atomic_generation_counts": stats.get("atomic_generation_counts", []),
            "molecular_generation_counts": stats.get("molecular_generation_counts", []),
            "atomic_kernel_builds": stats.get("atomic_kernel_builds", 0),
            "molecular_kernel_builds": stats.get("molecular_kernel_builds", 0),
        }, indent=2), flush=True)


if __name__ == "__main__":
    main()
