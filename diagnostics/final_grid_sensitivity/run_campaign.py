from __future__ import annotations

import argparse
import ctypes
import json
import sys
import threading
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
STUDY = Path(__file__).resolve().parent
RECOVERY = ROOT / "diagnostics" / "recovery_grid_sensitivity"
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(RECOVERY))

import rerun_balance_diagnostics as capture
import run_comparison as runner


class PROCESS_MEMORY_COUNTERS_EX(ctypes.Structure):
    _fields_ = [
        ("cb", ctypes.c_ulong), ("PageFaultCount", ctypes.c_ulong),
        ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
        ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t),
        ("PrivateUsage", ctypes.c_size_t),
    ]


class WorkingSetSampler:
    def __init__(self):
        self.api = ctypes.WinDLL("Psapi.dll")
        self.api.GetProcessMemoryInfo.argtypes = [
            ctypes.c_void_p, ctypes.POINTER(PROCESS_MEMORY_COUNTERS_EX), ctypes.c_ulong,
        ]
        self.api.GetProcessMemoryInfo.restype = ctypes.c_int
        self.kernel = ctypes.WinDLL("Kernel32.dll")
        self.kernel.GetCurrentProcess.restype = ctypes.c_void_p
        self.handle = self.kernel.GetCurrentProcess()
        self.stop = threading.Event()
        self.max_sampled = 0
        self.samples = 0
        self.thread = threading.Thread(target=self._sample_loop, daemon=True)

    def _read(self):
        counters = PROCESS_MEMORY_COUNTERS_EX()
        counters.cb = ctypes.sizeof(counters)
        if not self.api.GetProcessMemoryInfo(self.handle, ctypes.byref(counters), counters.cb):
            raise ctypes.WinError()
        return int(counters.WorkingSetSize), int(counters.PeakWorkingSetSize)

    def _sample_loop(self):
        while not self.stop.is_set():
            current, _ = self._read()
            self.max_sampled = max(self.max_sampled, current)
            self.samples += 1
            self.stop.wait(0.1)

    def start(self):
        current, peak = self._read()
        self.max_sampled = max(current, peak)
        self.thread.start()

    def finish(self):
        self.stop.set()
        self.thread.join()
        current, peak = self._read()
        return {
            "sample_interval_s": 0.1,
            "sample_count": self.samples,
            "max_sampled_working_set_bytes": max(self.max_sampled, current),
            "process_peak_working_set_bytes": peak,
            "process_peak_working_set_gib": peak / (1024**3),
            "max_sampled_working_set_gib": max(self.max_sampled, current) / (1024**3),
            "method": "GetProcessMemoryInfo(PeakWorkingSetSize), 100-ms working-set sampling",
        }


def _read_manifest():
    path = STUDY / "source_manifest.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))
    return path, manifest["manifest_sha256"], manifest["production_source_sha256"]


def _write_running_summary():
    resolutions = ((12, 6), (16, 8), (20, 10), (24, 12), (32, 16), (40, 20), (48, 24))
    rows = [
        "# Final grid-sensitivity campaign status", "",
        "New coupled C-Mod simulations using the frozen production source. No output from the historical recovery campaign is reused.",
        "Source manifest: [`source_manifest.json`](source_manifest.json).", "",
        "| H/H2 mesh | Method | Status | Convergence | Runtime (s) | Peak working set (GiB) | Iterations | Notes |",
        "|---:|---|---|---|---:|---:|---:|---|",
    ]
    completed = 0
    for h, h2 in resolutions:
        for method in ("center", "hybrid"):
            folder = STUDY / "runs" / f"{h:02d}_{h2:02d}" / method
            meta_path = folder / "metadata.json"
            if meta_path.exists():
                meta = json.loads(meta_path.read_text(encoding="utf-8"))
                status = "complete"
                conv = meta.get("coupled_convergence_status", "unknown")
                runtime = f"{meta.get('total_seconds', 0.0):.2f}"
                peak = f"{meta.get('memory', {}).get('process_peak_working_set_gib', float('nan')):.3f}"
                iterations = str(meta.get("coupled_iterations", "—"))
                note = f"nonfinite={sum(meta.get('profile_nonfinite', {}).values())}; warnings={len(meta.get('warnings', []))}"
                completed += 1
            elif (folder / "failure.json").exists():
                failure = json.loads((folder / "failure.json").read_text(encoding="utf-8"))
                status, conv, runtime, peak, iterations = "failed", "—", "—", "—", "—"
                note = failure.get("error", "run failed").replace("|", "/")[:100]
            else:
                status, conv, runtime, peak, iterations, note = "pending", "—", "—", "—", "—", "—"
            rows.append(f"| {h}/{h2} | {method} | {status} | {conv} | {runtime} | {peak} | {iterations} | {note} |")
    rows.extend(["", f"Completed: {completed}/14.", f"Outstanding: {14-completed} cases."])
    (STUDY / "RUNNING_SUMMARY.md").write_text("\n".join(rows) + "\n", encoding="utf-8")


def _effective_config(method, mesh_h, mesh_h2):
    config = runner.get_config(str(runner.BASE_CONFIG))
    config["kinetic_h"]["mesh_size"] = int(mesh_h)
    config["kinetic_h2"]["mesh_size"] = int(mesh_h2)
    config.setdefault("numerical", {})["distribution_integration"] = "center" if method == "center" else "pchip"
    config.setdefault("collisions", {})["SIMPLE_CX"] = False
    config["collisions"]["H_P_CX"] = True
    config["collisions"]["H2_P_CX"] = True
    return config


def run_case(method: str, mesh_h: int, mesh_h2: int):
    manifest_path, manifest_hash, production_source_hash = _read_manifest()
    output_dir = STUDY / "runs" / f"{mesh_h:02d}_{mesh_h2:02d}" / method
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "failure.json").unlink(missing_ok=True)
    config = _effective_config(method, mesh_h, mesh_h2)
    (output_dir / "effective_configuration.json").write_text(
        json.dumps(config, indent=2, sort_keys=True, default=str), encoding="utf-8",
    )
    runner.OUTPUT = output_dir
    sampler = WorkingSetSampler()
    captured, originals, original_kn1d = capture._instrument(output_dir)
    from KN1DPy.kinetic_h import KineticH
    from KN1DPy.kinetic_h2 import KineticH2

    history = {"atomic": [], "molecular": []}
    compile_wrappers = []
    for cls, label, density_name, flux_name in (
        (KineticH, "atomic", "nH", "GammaxH"),
        (KineticH2, "molecular", "nH2", "GammaxH2"),
    ):
        original_compile = cls._compile_results

        def record_iteration(self, *args, _original=original_compile, _label=label,
                             _density=density_name, _flux=flux_name, **kwargs):
            compiled = _original(self, *args, **kwargs)
            values = {"compile_index": len(history[_label]) + 1}
            for name in (_density, _flux):
                value = getattr(compiled, name, None)
                if value is not None:
                    array = np.asarray(value)
                    values["max_" + name] = float(np.nanmax(array)) if array.size else 0.0
                    values["sum_" + name] = float(np.nansum(array))
                    if name == _density and history[_label] and "density_values" in history[_label][-1]:
                        prev = history[_label][-1]["density_values"]
                        values["density_change_max"] = float(np.max(np.abs(array-prev)))
                    if name == _density:
                        values["density_values"] = np.array(array, copy=True)
            history[_label].append(values)
            return compiled

        cls._compile_results = record_iteration
        compile_wrappers.append((cls, original_compile))
    start = time.perf_counter()
    sampler.start()
    try:
        results, stats = runner.run_one("center" if method == "center" else "pchip", mesh_h, mesh_h2)
        elapsed = time.perf_counter() - start
        memory = sampler.finish()
    except BaseException as exc:
        memory = sampler.finish()
        (output_dir / "failure.json").write_text(
            json.dumps({"error": f"{type(exc).__name__}: {exc}", "elapsed_s": time.perf_counter()-start, "memory": memory}, indent=2),
            encoding="utf-8",
        )
        _write_running_summary()
        raise
    finally:
        for cls, original_compile in reversed(compile_wrappers):
            cls._compile_results = original_compile
        capture._restore(originals, original_kn1d)

    capture._write_capture(output_dir, captured)
    profile_name = "center_profiles.npz" if method == "center" else "pchip_profiles.npz"
    profile_path = output_dir / profile_name
    if profile_path.exists():
        profile_path.replace(output_dir / "profiles.npz")
    history_arrays = {}
    for label, entries in history.items():
        for index, entry in enumerate(entries):
            if "density_values" in entry:
                history_arrays[f"{label}_density_{index:03d}"] = entry["density_values"]
    if history_arrays:
        np.savez_compressed(output_dir / "iteration_history.npz", **history_arrays)
    stats["iteration_history"] = {
        label: [{key: value for key, value in entry.items() if key != "density_values"}
                for entry in entries] for label, entries in history.items()
    }
    stats["total_seconds"] = elapsed
    stats["memory"] = memory
    stats["method_label"] = method
    stats["production_distribution_integration"] = "center" if method == "center" else "pchip"
    stats["coupled_boundary_treatment"] = "selected-method external fluxes; CENTER internal wall recycling and collisions"
    stats["production_source_manifest"] = str(manifest_path.relative_to(ROOT)).replace("\\", "/")
    stats["production_source_manifest_sha256"] = manifest_hash
    stats["production_source_sha256"] = production_source_hash
    stats["measurement_script_sha256"] = __import__("hashlib").sha256(Path(__file__).read_bytes()).hexdigest()
    stats["physics_configuration"] = "C-Mod input with JH atomic ionization rate, full H-P/H2-P CX, original elastic flags, SIMPLE_CX=false"
    stats["diagnostic_capture"] = "final species compile state, production error arrays, remap states, external boundary fluxes; no old profiles used"

    grid_arrays = {}
    boundary = {}
    for label in ("atomic", "molecular"):
        state = captured["species"].get(label, {})
        for key, value in state.items():
            if key.startswith("grid_") and isinstance(value, np.ndarray):
                grid_arrays[label + "_" + key.removeprefix("grid_")] = value
        for name in ("GammaxH_incoming", "GammaxH_outgoing", "GammaxH2_incoming", "GammaxH2_outgoing"):
            value = state.get("solver_" + name)
            if value is not None:
                boundary[name] = np.asarray(value).tolist()
    if grid_arrays:
        np.savez_compressed(output_dir / "actual_velocity_spatial_grids.npz", **grid_arrays)
    stats["external_boundary_fluxes_m2_s"] = boundary
    stats["profile_nonfinite"] = {
        field: int(np.count_nonzero(~np.isfinite(np.asarray(getattr(results, field)))))
        for field in runner.PROFILE_FIELDS
    }
    stats["actual_grid_shapes"] = {
        label: [int(grid_arrays[label + "_vr"].size), int(grid_arrays[label + "_vx"].size), int(grid_arrays[label + "_x"].size)]
        for label in ("atomic", "molecular") if all(label + "_" + k in grid_arrays for k in ("vr", "vx", "x"))
    }
    stats["seed_iteration_calls"] = {
        "atomic": len(stats.get("atomic_generation_counts", [])),
        "molecular": len(stats.get("molecular_generation_counts", [])),
    }
    stats["completed_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    (output_dir / "metadata.json").write_text(
        json.dumps(stats, indent=2, sort_keys=True, default=str), encoding="utf-8",
    )
    _write_running_summary()
    return stats


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--method", choices=("center", "hybrid"), required=True)
    parser.add_argument("--mesh-h", type=int, required=True)
    parser.add_argument("--mesh-h2", type=int, required=True)
    args = parser.parse_args()
    print(json.dumps(run_case(args.method, args.mesh_h, args.mesh_h2), indent=2, default=str), flush=True)


if __name__ == "__main__":
    main()
