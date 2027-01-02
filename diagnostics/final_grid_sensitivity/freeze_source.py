from __future__ import annotations

import hashlib
import json
import os
import platform
import subprocess
import sys
from pathlib import Path

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[2]
STUDY = Path(__file__).resolve().parent


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def canonical_hash(value: object) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def main() -> None:
    production = sorted((ROOT / "KN1DPy").rglob("*.py"))
    extras = [
        ROOT / "examples" / "C-Mod" / "python_output" / "config.toml",
        ROOT / "examples" / "C-Mod" / "input" / "cmod_test_in.sav",
        ROOT / "diagnostics" / "recovery_grid_sensitivity" / "run_comparison.py",
        ROOT / "diagnostics" / "recovery_grid_sensitivity" / "rerun_balance_diagnostics.py",
        STUDY / "run_campaign.py",
        STUDY / "freeze_source.py",
    ]
    files = sorted(set(production + extras))
    file_rows = [
        {
            "path": path.relative_to(ROOT).as_posix(),
            "sha256": sha256(path),
            "bytes": path.stat().st_size,
            "role": "production" if ROOT / "KN1DPy" in path.parents else "input_or_runner",
        }
        for path in files
    ]
    production_rows = [row for row in file_rows if row["role"] == "production"]
    try:
        head = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True,
        ).strip()
        status = subprocess.check_output(
            ["git", "status", "--short"], cwd=ROOT, text=True,
        ).splitlines()
    except (OSError, subprocess.CalledProcessError):
        head, status = "unavailable", []
    manifest = {
        "frozen_utc": __import__("datetime").datetime.now(
            __import__("datetime").timezone.utc
        ).isoformat(),
        "git_head": head,
        "git_status_at_freeze": status,
        "python": sys.version,
        "platform": platform.platform(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "thread_environment": {
            key: os.environ.get(key)
            for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS")
        },
        "production_source_sha256": canonical_hash(production_rows),
        "files": file_rows,
    }
    manifest["manifest_sha256"] = canonical_hash(manifest)
    path = STUDY / "source_manifest.json"
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "manifest": str(path.relative_to(ROOT)),
        "manifest_sha256": manifest["manifest_sha256"],
        "production_source_sha256": manifest["production_source_sha256"],
        "file_count": len(file_rows),
    }, indent=2))


if __name__ == "__main__":
    main()
