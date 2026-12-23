"""Step 1B-1E production-distribution benchmark runner.

Uses the existing NUM-020 process-local instrumentation and runs C-Mod/MAST-U
with identical solver inputs in standard and instrumented modes. It does not
modify production equations. Runs default to center integration; the runner
function also accepts an explicit integration method for boundary comparisons.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import ctypes
from ctypes import wintypes


ROOT = Path(__file__).resolve().parents[1]
INVESTIGATE = ROOT / "scripts" / "investigate_num020_positivity.py"
OUTPUT = ROOT / "Results" / "production_distribution_benchmarks"
PYTHON = ROOT / ".venv" / "Scripts" / "python.exe"

if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


CASES = ("C-Mod", "MAST-U")


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
    _fields_ = [
        ("cb", wintypes.DWORD),
        ("PageFaultCount", wintypes.DWORD),
        ("PeakWorkingSetSize", ctypes.c_size_t),
        ("WorkingSetSize", ctypes.c_size_t),
        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
        ("PagefileUsage", ctypes.c_size_t),
        ("PeakPagefileUsage", ctypes.c_size_t),
    ]


def process_peak_rss(pid):
    process = ctypes.windll.kernel32.OpenProcess(0x0010, False, pid)
    if not process:
        return 0
    counters = PROCESS_MEMORY_COUNTERS()
    counters.cb = ctypes.sizeof(PROCESS_MEMORY_COUNTERS)
    if ctypes.windll.psapi.GetProcessMemoryInfo(
        process, ctypes.byref(counters), ctypes.sizeof(counters)
    ):
        peak = int(counters.PeakWorkingSetSize)
    else:
        peak = 0
    ctypes.windll.kernel32.CloseHandle(process)
    return peak


def run_instrumented(
    case, mode, output, checkpoint, distribution_integration="center",
    frozen_config_metadata=None,
):
    command = [
        str(PYTHON),
        str(INVESTIGATE),
        "--case", case,
        "--output", str(output),
        "--checkpoint", checkpoint,
        "--ion-rate", "amjuel",
        "--h-nv", "10",
        "--h2-nv", "6",
        "--grid-factor", "0.3",
        "--truncate", "1e-5",
        "--compute-errors",
        "--distribution-integration", distribution_integration,
    ]
    if frozen_config_metadata is not None:
        command.extend(["--frozen-config-metadata", str(frozen_config_metadata)])
    if mode == "standard":
        command.append("--no-trace")

    env = os.environ.copy()
    env.update({
        "OPENBLAS_NUM_THREADS": "1",
        "OMP_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
    })
    started = time.perf_counter()
    process = subprocess.Popen(
        command,
        cwd=ROOT,
        env=env,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    peak_rss = 0
    while process.poll() is None:
        peak_rss = max(peak_rss, process_peak_rss(process.pid))
        time.sleep(0.01)
    elapsed = time.perf_counter() - started
    if process.returncode != 0:
        raise RuntimeError(
            f"{case} {mode} failed with exit code {process.returncode}; "
            f"see {output / 'simulation.log'}"
        )
    try:
        peak_rss = max(peak_rss, process_peak_rss(process.pid))
    except Exception:
        pass
    if peak_rss == 0:
        peak_rss = None
    return elapsed, peak_rss


def compare_raw_outputs(left, right):
    differences = []
    for species in ("H", "H2"):
        left_path = left / "raw" / f"KN1D_{species}.npz"
        right_path = right / "raw" / f"KN1D_{species}.npz"
        with np.load(left_path) as a, np.load(right_path) as b:
            for name in sorted(set(a.files).intersection(b.files)):
                equal = np.array_equal(a[name], b[name], equal_nan=True)
                if not equal:
                    left_value = np.asarray(a[name])
                    right_value = np.asarray(b[name])
                    finite_left = left_value[np.isfinite(left_value)]
                    finite_right = right_value[np.isfinite(right_value)]
                    max_delta = (
                        float(np.max(np.abs(left_value-right_value)))
                        if left_value.shape == right_value.shape
                        else None
                    )
                    differences.append({
                        "species": species,
                        "array": name,
                        "left_shape": list(left_value.shape),
                        "right_shape": list(right_value.shape),
                        "max_abs_delta": max_delta,
                    })
    return differences


def summarize_run(run):
    metadata = json.loads((run / "metadata.json").read_text(encoding="utf-8"))
    if metadata["status"] != "complete":
        raise RuntimeError(f"{run}: benchmark did not complete")
    result = {}
    audit_path = run / "audit.json"
    audit = json.loads(audit_path.read_text(encoding="utf-8")) if audit_path.exists() else {}
    result["metadata"] = metadata
    result["event_counts"] = audit.get("counts", {})
    result["events"] = audit.get("events_in_first_observation_order", [])

    for species in ("H", "H2"):
        suffix = species
        raw_path = run / "raw" / f"KN1D_{suffix}.npz"
        grid_path = run / f"{species}_grid.npz"
        if not raw_path.exists():
            raise RuntimeError(f"Missing {raw_path}")
        with np.load(raw_path) as data:
            f = data[f"f{suffix}"].copy()
            n = data[f"n{suffix}"].copy()
        with np.load(grid_path) as grid:
            vr = grid["vr"].copy()
            vx = grid["vx"].copy()
            vth = float(grid["vth"])
            x = grid["x"].copy()

        from KN1DPy.make_dvr_dvx import VSpace_Differentials
        vdiff = VSpace_Differentials(vr, vx)
        negative = np.minimum(f, 0.0)
        volume = vdiff.volume[:, :, None]
        negative_particle = float(np.sum(negative*volume))
        absolute_particle = float(np.sum(np.abs(f)*volume))
        result[f"{species}_negative"] = {
            "minimum": float(np.min(f)),
            "negative_cell_fraction": float(np.mean(f<0)),
            "negative_particle_integral": negative_particle,
            "negative_particle_fraction": (
                negative_particle/absolute_particle if absolute_particle != 0 else 0.0
            ),
        }
        result[f"{species}_shapes"] = {
            "nx": int(x.size),
            "nvr": int(vr.size),
            "nvx": int(vx.size),
            "distribution_shape": list(f.shape),
        }
    return result


def write_csv(path, rows, fieldnames):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    import platform
    try:
        python_version = sys.version.replace("\n", " ")
    except Exception:
        python_version = ""
    manifest = {
        "branch": subprocess.run(
            ["git","branch","--show-current"], cwd=ROOT,
            capture_output=True, text=True, check=True
        ).stdout.strip(),
        "head": subprocess.run(
            ["git","rev-parse","HEAD"], cwd=ROOT,
            capture_output=True, text=True, check=True
        ).stdout.strip(),
        "python": python_version,
        "platform": platform.platform(),
        "thread_environment": {
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
        },
        "cases": {},
    }
    runs = {}
    all_run_rows = []
    equivalence_rows = []
    lifecycle_rows = []

    for case in CASES:
        case_dir = OUTPUT / case.replace("-", "_")
        manifest["cases"][case] = {}
        runs[case] = {}
        for mode in ("standard", "instrumented"):
            run_dir = case_dir / mode
            elapsed, peak_rss = run_instrumented(
                case, mode, run_dir, manifest["head"]
            )
            summary = summarize_run(run_dir)
            runs[case][mode] = run_dir
            manifest["cases"][case][mode] = {
                "elapsed_seconds": elapsed,
                "peak_rss_bytes": peak_rss,
                "metadata_elapsed_seconds":
                    summary["metadata"]["elapsed_seconds"],
                "iterations": summary["metadata"]["iterations"],
                "H_negative": summary["H_negative"],
                "H2_negative": summary["H2_negative"],
                "H_shapes": summary["H_shapes"],
                "H2_shapes": summary["H2_shapes"],
                "event_counts": summary["event_counts"],
            }
            all_run_rows.append({
                "case": case,
                "mode": mode,
                "elapsed_seconds": elapsed,
                "peak_rss_bytes": peak_rss,
                "solver_elapsed_seconds":
                    summary["metadata"]["elapsed_seconds"],
                "iterations": summary["metadata"]["iterations"],
                "h_negative_min": summary["H_negative"]["minimum"],
                "h2_negative_min": summary["H2_negative"]["minimum"],
                "h_negative_fraction":
                    summary["H_negative"]["negative_cell_fraction"],
                "h2_negative_fraction":
                    summary["H2_negative"]["negative_cell_fraction"],
            })
            for stage,count in summary["event_counts"].items():
                lifecycle_rows.append({
                    "case": case,
                    "mode": mode,
                    "stage": stage,
                    "count": count,
                })

        differences = compare_raw_outputs(
            runs[case]["standard"], runs[case]["instrumented"]
        )
        equivalence_rows.append({
            "case": case,
            "standard_vs_instrumented_exact": len(differences) == 0,
            "different_array_count": len(differences),
        })

    (OUTPUT/"benchmark_manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False),
        encoding="utf-8",
    )
    write_csv(
        OUTPUT/"performance.csv",
        all_run_rows,
        list(all_run_rows[0]),
    )
    write_csv(
        OUTPUT/"equivalence.csv",
        equivalence_rows,
        list(equivalence_rows[0]),
    )
    write_csv(
        OUTPUT/"distribution_lifecycle.csv",
        lifecycle_rows,
        ["case","mode","stage","count"],
    )
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
