from __future__ import annotations

import argparse
import contextlib
import copy
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
from scipy.io import readsav

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from KN1DPy.kn1d import kn1d
from KN1DPy.kinetic_h import KineticH
from KN1DPy.kinetic_h2 import KineticH2
from KN1DPy.distribution_integration import HybridCXKernel
from KN1DPy.utils import get_config

OUTPUT = Path(__file__).resolve().parent
INPUT = ROOT / "examples" / "C-Mod" / "input" / "cmod_test_in.sav"
BASE_CONFIG = ROOT / "examples" / "C-Mod" / "python_output" / "config.toml"
PROFILE_FIELDS = (
    "xH2", "nH2", "GammaxH2", "TH2", "qxH2_total", "nHP", "THP",
    "SH", "SP", "xH", "nH", "GammaxH", "TH", "qxH_total",
    "NetHSource", "Sion", "QH_total", "SideWallH", "Lyman", "Balmer",
)


def _wrap_method(cls, name, stats, key, after=None):
    original = getattr(cls, name)

    def wrapped(self, *args, _original=original, **kwargs):
        start = time.perf_counter()
        result = _original(self, *args, **kwargs)
        elapsed = time.perf_counter() - start
        stats.setdefault(key + "_seconds", 0.0)
        stats[key + "_seconds"] += elapsed
        stats.setdefault(key + "_calls", 0)
        stats[key + "_calls"] += 1
        if after is not None:
            after(self, args, result, elapsed)
        return result

    setattr(cls, name, wrapped)
    return original


def _patch_instrumentation(stats):
    originals = []
    seen_kernels = {"atomic": [], "molecular": []}
    for cls, label in ((KineticH, "atomic"), (KineticH2, "molecular")):
        def record_generations(self, args, result, elapsed, label=label):
            if isinstance(result, tuple) and len(result) >= 2:
                stats.setdefault(label + "_generation_indices", []).append(int(result[-2]))

        def record_kernel(self, args, result, elapsed, label=label):
            built = not any(result is previous for previous in seen_kernels[label])
            if built:
                seen_kernels[label].append(result)
            stats.setdefault(label + "_kernel_ensure_calls", 0)
            stats[label + "_kernel_ensure_calls"] += 1
            stats.setdefault(label + "_kernel_builds", 0)
            stats.setdefault(label + "_kernel_hits", 0)
            if built:
                stats[label + "_kernel_builds"] += 1
                stats[label + "_kernel_build_seconds"] = (
                    stats.get(label + "_kernel_build_seconds", 0.0) + elapsed
                )
            else:
                stats[label + "_kernel_hits"] += 1
            stats[label + "_kernel_memory_bytes"] = max(
                stats.get(label + "_kernel_memory_bytes", 0),
                int(result.memory_bytes),
            )

        def record_alpha(self, args, result, elapsed, label=label):
            if label == "atomic":
                target = getattr(self.Internal, "fi_hat", None)
                density = getattr(self.Internal, "ni", None)
            else:
                target = getattr(self.Internal, "fHp_hat", None)
                density = args[0] if args else None
            if target is not None:
                stats[label + "_last_alpha_state"] = {
                    "alpha": np.array(self.Internal.Alpha_CX, copy=True),
                    "target": np.array(target, copy=True),
                    "density": np.array(density, copy=True),
                    "solver": self,
                }

        def record_beta(self_obj, args, result, elapsed, label=label):
            neutral = args[0] if args else None
            if neutral is not None:
                stats[label + "_last_beta_state"] = {
                    "neutral": np.array(neutral, copy=True),
                    "beta": np.array(result, copy=True),
                    "solver": self_obj,
                }

        def record_solver(self_obj, args, result, elapsed, label=label):
            stats[label + "_spatial_locations"] = int(self_obj.nx)
            stats[label + "_velocity_shape"] = [int(self_obj.nvr), int(self_obj.nvx)]

        for method, key, callback in (
            ("_run_generations", label + "_generations", record_generations),
            ("_ensure_full_cx_hybrid_kernel", label + "_kernel_ensure", record_kernel),
            ("_compute_alpha_cx", label + "_alpha", record_alpha),
            ("_compute_beta_cx", label + "_beta", record_beta),
            ("run_procedure", label + "_run_procedure", record_solver),
        ):
            if hasattr(cls, method):
                originals.append((cls, method, _wrap_method(cls, method, stats, key, callback)))

        if hasattr(cls, "_init_sig_cx"):
            def record_center_kernel(self, args, result, elapsed, label=label):
                matrix = getattr(self.Internal, "SIG_CX", None)
                if matrix is not None:
                    stats[label + "_center_kernel_build_seconds"] = (
                        stats.get(label + "_center_kernel_build_seconds", 0.0) + elapsed
                    )
                    stats[label + "_center_kernel_memory_bytes"] = int(matrix.nbytes)
            originals.append((cls, "_init_sig_cx", _wrap_method(
                cls, "_init_sig_cx", stats, label + "_center_kernel_build",
                record_center_kernel,
            )))

    originals.append((HybridCXKernel, "contract", _wrap_method(
        HybridCXKernel, "contract", stats, "hybrid_kernel_contract",
    )))
    return originals


def _restore_instrumentation(originals):
    for cls, name, original in reversed(originals):
        setattr(cls, name, original)


def _pchip_targeted_atomic_energies(source, config):
    from KN1DPy.common import constants as CONST
    from KN1DPy.kn1d import _wall_maxwellian_and_atomic_e0
    from KN1DPy.kinetic_mesh import KineticMesh
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    mu = int(source["mu"])
    x = np.asarray(source["x"])
    ti = np.asarray(source["ti"]) * 1.0e3
    te = np.asarray(source["te"]) * 1.0e3
    density = np.asarray(source["n"]) * 1.0e20
    pipe = np.asarray(source["pipedia"])
    gauge = float(source["gaugeh2"])
    cfg = config["kinetic_h2"]
    energy_nodes = np.unique(np.concatenate((
        np.array([0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0]),
        np.asarray(cfg.get("extra_energy_bins_eV", []), dtype=float),
    )))
    grid_factor = float(cfg["grid_fctr"])
    if gauge > 15.0:
        grid_factor *= 15.0 / gauge
    molecular_mesh = KineticMesh(
        "h2", mu, x, ti, te, density, pipe, E0=energy_nodes,
        nv=int(cfg["mesh_size"]), fctr=grid_factor,
        h2_rate=cfg.get("h2_rate", "janev"),
    )
    _, targeted = _wall_maxwellian_and_atomic_e0(
        molecular_mesh.vr, molecular_mesh.vx, molecular_mesh.Tnorm,
        mu, CONST.TWALL, "pchip",
        VSpace_Differentials(molecular_mesh.vr, molecular_mesh.vx),
    )
    return targeted


def run_one(method: str, mesh_h: int | None = None, mesh_h2: int | None = None):
    source = readsav(str(INPUT))
    config = copy.deepcopy(get_config(str(BASE_CONFIG)))
    if mesh_h is not None:
        config["kinetic_h"]["mesh_size"] = int(mesh_h)
    if mesh_h2 is not None:
        config["kinetic_h2"]["mesh_size"] = int(mesh_h2)
    grid_alignment_energies = None
    if method == "center":
        grid_alignment_energies = _pchip_targeted_atomic_energies(source, config)
    config.setdefault("numerical", {})["distribution_integration"] = method
    config.setdefault("collisions", {})["SIMPLE_CX"] = False
    config["collisions"]["H_P_CX"] = True
    config["collisions"]["H2_P_CX"] = True
    stats = {
        "method": method,
        "full_cx": True,
        "simple_cx": False,
        "kinetic_h_mesh_size": int(config["kinetic_h"]["mesh_size"]),
        "kinetic_h2_mesh_size": int(config["kinetic_h2"]["mesh_size"]),
        "grid_alignment_energies_eV": (
            None if grid_alignment_energies is None
            else [float(value) for value in grid_alignment_energies]
        ),
        "center_velocity_grid_matched_after_spatial_mesh_build": method == "center",
        "atomic_spacing_policy": "warn",
        "truncate": 1.0e-3,
        "max_gen": 100,
        "max_iter": 50,
    }
    originals = _patch_instrumentation(stats)
    stdout_path = OUTPUT / (method + ".log")
    start = time.perf_counter()
    mesh_init_original = None
    if method == "center":
        from KN1DPy.kinetic_mesh import KineticMesh

        mesh_init_original = KineticMesh.__init__

        def matched_mesh_init(
            self, mesh_type, *args, _original=mesh_init_original,
            _targeted=grid_alignment_energies, **kwargs,
        ):
            _original(self, mesh_type, *args, **kwargs)
            if mesh_type == "h":
                self.insert_radial_velocity_nodes(
                    np.sqrt(_targeted / self.Tnorm)
                )

        KineticMesh.__init__ = matched_mesh_init
    try:
        with stdout_path.open("w", encoding="utf-8") as log_stream:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                with contextlib.redirect_stdout(log_stream), contextlib.redirect_stderr(log_stream):
                    results = kn1d(
                        x=source["x"],
                        xlimiter=float(source["xlimiter"]),
                        xsep=float(source["xsep"]),
                        GaugeH2=float(source["gaugeh2"]),
                        mu=int(source["mu"]),
                        Ti=np.asarray(source["ti"]) * 1.0e3,
                        Te=np.asarray(source["te"]) * 1.0e3,
                        n=np.asarray(source["n"]) * 1.0e20,
                        vxi=np.asarray(source["vxi"]),
                        LC=np.asarray(source["lc"]),
                        PipeDia=np.asarray(source["pipedia"]),
                        truncate=1.0e-3,
                        max_gen=100,
                        max_iter=50,
                        compute_errors=0,
                        debrief=0,
                        Hdebrief=0,
                        H2debrief=0,
                        File=None,
                        config=config,
                        return_all_generations=True,
                        atomic_spacing_policy="warn",
                    )
                stats["warnings"] = [
                    {"category": warning.category.__name__, "message": str(warning.message)}
                    for warning in caught
                ]
    finally:
        _restore_instrumentation(originals)
        if mesh_init_original is not None:
            KineticMesh.__init__ = mesh_init_original
    stats["total_seconds"] = time.perf_counter() - start
    stats["coupled_convergence_status"] = results.coupled_convergence_status
    stats["coupled_iterations"] = int(results.coupled_iterations)
    stats["coupled_density_residual"] = float(results.coupled_density_residual)
    stats["coupled_wall_residual"] = float(results.coupled_wall_residual)
    stats["profile_nonfinite"] = {
        field: int(np.count_nonzero(~np.isfinite(np.asarray(getattr(results, field)))))
        for field in PROFILE_FIELDS
    }
    stats["atomic_generation_counts"] = stats.pop("atomic_generation_indices", [])
    stats["molecular_generation_counts"] = stats.pop("molecular_generation_indices", [])

    arrays = {field: np.asarray(getattr(results, field)) for field in PROFILE_FIELDS}
    np.savez_compressed(OUTPUT / (method + "_profiles.npz"), **arrays)
    collision_states = {}
    for label in ("atomic", "molecular"):
        for state_name in ("last_alpha_state", "last_beta_state"):
            state = stats.get(label + "_" + state_name)
            if state is not None:
                for field, value in state.items():
                    if isinstance(value, np.ndarray):
                        collision_states[label + "_" + state_name + "_" + field] = value
                solver = state["solver"]
                collision_states[label + "_vr"] = np.asarray(solver.mesh.vr)
                collision_states[label + "_vx"] = np.asarray(solver.mesh.vx)
                collision_states[label + "_x"] = np.asarray(solver.mesh.x)
                collision_states[label + "_cos_theta"] = np.asarray(solver.cos_theta)
                collision_states[label + "_dtheta"] = np.asarray(solver.dtheta)
                collision_states[label + "_vth"] = np.asarray(solver.vth)
                collision_states[label + "_cx_rate_option"] = np.asarray(
                    getattr(solver, "cx_rate_option", "janev")
                )
    if collision_states:
        np.savez_compressed(
            OUTPUT / (method + "_collision_states.npz"), **collision_states
        )
    json_stats = {key: value for key, value in stats.items() if not key.endswith("_state")}
    (OUTPUT / (method + "_metadata.json")).write_text(
        json.dumps(json_stats, indent=2, sort_keys=True), encoding="utf-8"
    )
    return results, stats


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--method", choices=("center", "pchip", "both"), default="both")
    parser.add_argument("--mesh-h", type=int)
    parser.add_argument("--mesh-h2", type=int)
    args = parser.parse_args()
    methods = ("center", "pchip") if args.method == "both" else (args.method,)
    for method in methods:
        print("Starting", method, flush=True)
        results, stats = run_one(method, args.mesh_h, args.mesh_h2)
        print(json.dumps({
            "method": method,
            "seconds": stats["total_seconds"],
            "outer_iterations": stats["coupled_iterations"],
            "convergence": stats["coupled_convergence_status"],
            "density_residual": stats["coupled_density_residual"],
            "wall_residual": stats["coupled_wall_residual"],
            "atomic_generations": stats["atomic_generation_counts"],
            "molecular_generations": stats["molecular_generation_counts"],
            "atomic_kernel_builds": stats.get("atomic_kernel_builds", 0),
            "molecular_kernel_builds": stats.get("molecular_kernel_builds", 0),
        }, indent=2), flush=True)


if __name__ == "__main__":
    main()
