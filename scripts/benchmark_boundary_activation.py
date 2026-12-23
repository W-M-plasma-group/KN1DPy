"""Prepare and run the center/PCHIP production boundary comparison.

Each case/method run uses the frozen configuration metadata and the existing
NUM-020 instrumentation harness. Outputs are written to a new directory.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

OUTPUT = ROOT / "Results" / "production_boundary_benchmarks"
FROZEN_ROOT = ROOT / "Results" / "step3c2_boundary_activation_final"
CASES = ("C-Mod", "MAST-U")
METHODS = ("center", "pchip")


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def frozen_metadata_path(case, method="center"):
    case_dir = "C_Mod" if case == "C-Mod" else "MAST_U"
    return FROZEN_ROOT / case_dir / method / "metadata.json"


def main():
    from scripts.benchmark_1b_1e import run_instrumented, summarize_run, write_csv

    if OUTPUT.exists():
        raise FileExistsError(
            f"Refusing to overwrite existing benchmark output: {OUTPUT}"
        )
    frozen_runs = {}
    for case in CASES:
        frozen_runs[case] = {}
        for method in METHODS:
            path = frozen_metadata_path(case, method)
            frozen_runs[case][method] = json.loads(
                path.read_text(encoding="utf-8")
            )
        if (
            frozen_runs[case]["center"]["config"]
            != frozen_runs[case]["pchip"]["config"]
        ):
            raise ValueError(f"{case}: frozen center/PCHIP configurations differ")
    OUTPUT.mkdir(parents=True, exist_ok=False)

    head = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    branch = subprocess.run(
        ["git", "branch", "--show-current"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    manifest = {
        "branch": branch,
        "head": head,
        "python": sys.version.replace("\n", " "),
        "platform": platform.platform(),
        "run_mode": "instrumented",
        "thread_environment": {
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
        },
        "configuration_source": "frozen Task C center-run metadata",
        "cases": {},
    }
    performance_rows = []
    boundary_rows = []

    for case in CASES:
        frozen_path = frozen_metadata_path(case)
        manifest["cases"][case] = {
            "frozen_config_metadata": {
                method: {
                    "path": str(frozen_metadata_path(case, method).relative_to(ROOT)),
                    "sha256": sha256(frozen_metadata_path(case, method)),
                }
                for method in METHODS
            },
            "frozen_config": frozen_runs[case]["center"]["config"],
            "methods": {},
        }
        case_dir = OUTPUT / case.replace("-", "_")
        for method in METHODS:
            run_dir = case_dir / method
            elapsed, peak_rss = run_instrumented(
                case,
                "instrumented",
                run_dir,
                head,
                distribution_integration=method,
                frozen_config_metadata=frozen_path,
            )
            summary = summarize_run(run_dir)
            diagnostics = json.loads(
                (run_dir / "boundary_diagnostics.json").read_text(encoding="utf-8")
            )
            wall_history = json.loads(
                (run_dir / "wall_particle_balance.json").read_text(encoding="utf-8")
            )
            run_metadata = summary["metadata"]
            if run_metadata["distribution_integration"] != method:
                raise RuntimeError(f"{run_dir}: integration method metadata mismatch")
            manifest["cases"][case]["methods"][method] = {
                "output": str(run_dir.relative_to(ROOT)),
                "elapsed_seconds": elapsed,
                "solver_elapsed_seconds": run_metadata["elapsed_seconds"],
                "peak_rss_bytes": peak_rss,
                "iterations": run_metadata["iterations"],
                "final_delta": run_metadata["final_delta"],
                "wall_balance_records": len(wall_history),
                "requested_normalization_method": diagnostics["requested_method"],
                "effective_normalization_method": diagnostics["effective_method"],
                "smooth_parent_available": diagnostics["smooth_parent_available"],
            }
            performance_rows.append({
                "case": case,
                "method": method,
                "elapsed_seconds": elapsed,
                "solver_elapsed_seconds": run_metadata["elapsed_seconds"],
                "peak_rss_bytes": peak_rss,
                "iterations": run_metadata["iterations"],
                "final_delta": run_metadata["final_delta"],
            })
            boundary_rows.append({
                "case": case,
                "method": method,
                "requested_method": diagnostics["requested_method"],
                "effective_method": diagnostics["effective_method"],
                "normalization_factor": diagnostics["normalization_factor"],
                "prescribed_physical_incoming_flux":
                    diagnostics["prescribed_physical_incoming_flux"],
                "center_incoming_flux": diagnostics["center_incoming_flux"],
                "pchip_incoming_flux": diagnostics["pchip_incoming_flux"],
                "smooth_parent_available": diagnostics["smooth_parent_available"],
                "wall_balance_records": len(wall_history),
            })

    (OUTPUT / "benchmark_manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False),
        encoding="utf-8",
    )
    write_csv(OUTPUT / "performance.csv", performance_rows, list(performance_rows[0]))
    write_csv(OUTPUT / "boundary_comparison.csv", boundary_rows, list(boundary_rows[0]))
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
