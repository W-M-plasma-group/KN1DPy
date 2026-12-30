"""Run one packaged C-Mod grid/conservation study from a clean checkout."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path


STUDIES = {
    "V2c": ("V2c_cmod_hybrid_grid_sensitivity_20261229", ("H0", "H1", "H2", "H3", "H4")),
    "V2d": ("V2d_cmod_center_grid_sensitivity_20261229", ("C0", "C1", "C2", "C3", "C4")),
    "V2e": ("V2e_cmod_hybrid_conservation_20261229", ("H2", "H3", "H4")),
}
EXPECTED_FAILURES = {
    ("V2c", "H0"): "PchipCompensationError",
    ("V2c", "H1"): "PchipCompensationError",
    ("V2d", "C0"): "RemappingCompensationError",
    ("V2d", "C1"): "RemappingCompensationError",
}


def repository_root(start: Path) -> Path:
    for parent in (start, *start.parents):
        if (parent / "pyproject.toml").is_file():
            return parent
    raise RuntimeError("Could not locate repository root (pyproject.toml)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", choices=STUDIES)
    parser.add_argument(
        "--results-root",
        type=Path,
        help="Output directory (default: <repository>/Results); must not already contain this study.",
    )
    args = parser.parse_args()

    root = repository_root(Path(__file__).resolve())
    study_dir_name, cases = STUDIES[args.study]
    results_root = (args.results_root or (root / "Results")).resolve()
    study_output = results_root / study_dir_name
    if study_output.exists():
        raise SystemExit(
            f"Refusing to overwrite existing results: {study_output}. "
            "Choose a new --results-root to preserve prior outputs."
        )

    study_output.mkdir(parents=True)
    asset_root = root / "reproducibility" / "cmod" / args.study
    summary = {
        "study": args.study,
        "started_at_utc": datetime.now(timezone.utc).isoformat(),
        "repository_commit": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=root, text=True
        ).strip(),
        "results_root": str(results_root),
        "cases": {},
    }
    env = os.environ.copy()
    env["KN1DPY_CMOD_RESULTS_ROOT"] = str(results_root)
    unexpected_failure = False

    for case in cases:
        input_dir = asset_root / case
        output_dir = study_output / case
        output_dir.mkdir()
        for name in (
            "run_configuration.json",
            "config.toml",
            "case_metadata.json",
            "resolved_configuration.json",
        ):
            shutil.copy2(input_dir / name, output_dir / name)
        log_path = output_dir / "launcher.log"
        started = time.perf_counter()
        with log_path.open("w", encoding="utf-8") as log:
            result = subprocess.run(
                [sys.executable, str(input_dir / "run_i1g_instrumented.py")],
                cwd=root,
                env=env,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=False,
            )
        elapsed = time.perf_counter() - started
        run_summary_path = output_dir / "run_summary.json"
        failure_path = output_dir / "failure.json"
        run_summary = (
            json.loads(run_summary_path.read_text(encoding="utf-8"))
            if run_summary_path.is_file()
            else None
        )
        failure = (
            json.loads(failure_path.read_text(encoding="utf-8"))
            if failure_path.is_file()
            else None
        )
        solver_status = run_summary.get("status") if run_summary else "launcher_failed"
        expected_type = EXPECTED_FAILURES.get((args.study, case))
        expected = bool(
            expected_type
            and failure
            and failure.get("type") == expected_type
            and result.returncode == 0
        )
        status = "expected_failure" if expected else solver_status
        if status != "completed" and not expected:
            unexpected_failure = True
        summary["cases"][case] = {
            "status": status,
            "solver_status": solver_status,
            "expected_failure_type": expected_type,
            "failure_type": failure.get("type") if failure else None,
            "return_code": result.returncode,
            "launcher_elapsed_seconds": elapsed,
            "runtime_seconds": run_summary.get("runtime_seconds") if run_summary else None,
            "run_summary": run_summary,
            "failure": failure,
            "launcher_log": str(log_path.relative_to(results_root)),
        }
        (study_output / "reproduction_run_summary.json").write_text(
            json.dumps(summary, indent=2, allow_nan=True) + "\n", encoding="utf-8"
        )
        print(f"{case}: {status} ({elapsed:.1f} s)", flush=True)

    summary["finished_at_utc"] = datetime.now(timezone.utc).isoformat()
    summary["study_status"] = "finished_with_unexpected_failures" if unexpected_failure else "finished"
    summary_path = study_output / "reproduction_run_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, allow_nan=True) + "\n", encoding="utf-8")
    return 1 if unexpected_failure else 0


if __name__ == "__main__":
    raise SystemExit(main())
