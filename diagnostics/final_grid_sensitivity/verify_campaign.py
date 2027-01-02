from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
STUDY = Path(__file__).resolve().parent
RESOLUTIONS = ((12, 6), (16, 8), (20, 10), (24, 12), (32, 16), (40, 20), (48, 24))


def canonical_hash(value: object) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def main() -> None:
    manifest = json.loads((STUDY / "source_manifest.json").read_text(encoding="utf-8"))
    content = {key: value for key, value in manifest.items() if key != "manifest_sha256"}
    manifest_ok = canonical_hash(content) == manifest["manifest_sha256"]
    bad_files = [
        row["path"] for row in manifest["files"]
        if hashlib.sha256((ROOT / row["path"]).read_bytes()).hexdigest() != row["sha256"]
    ]
    production_rows = [row for row in manifest["files"] if row["role"] == "production"]
    production_ok = canonical_hash(production_rows) == manifest["production_source_sha256"]

    run_count = converged = nonfinite = 0
    grid_arrays = compared = 0
    for h, h2 in RESOLUTIONS:
        center_path = STUDY / "runs" / f"{h:02d}_{h2:02d}" / "center"
        hybrid_path = STUDY / "runs" / f"{h:02d}_{h2:02d}" / "hybrid"
        center_grids = np.load(center_path / "actual_velocity_spatial_grids.npz")
        hybrid_grids = np.load(hybrid_path / "actual_velocity_spatial_grids.npz")
        if set(center_grids.files) != set(hybrid_grids.files):
            raise AssertionError(f"Grid-array names differ at {h}/{h2}")
        for name in center_grids.files:
            compared += 1
            if not np.array_equal(center_grids[name], hybrid_grids[name]):
                raise AssertionError(f"CENTER/HYBRID grid mismatch at {h}/{h2}: {name}")
        grid_arrays += len(center_grids.files)
        for method, folder in (("center", center_path), ("hybrid", hybrid_path)):
            metadata = json.loads((folder / "metadata.json").read_text(encoding="utf-8"))
            run_count += 1
            converged += metadata["coupled_convergence_status"] == "density_converged"
            nonfinite += sum(metadata["profile_nonfinite"].values())
            if metadata["production_source_sha256"] != manifest["production_source_sha256"]:
                raise AssertionError(f"Production source hash mismatch: {h}/{h2} {method}")
            if metadata["production_source_manifest_sha256"] != manifest["manifest_sha256"]:
                raise AssertionError(f"Manifest hash mismatch: {h}/{h2} {method}")
    if not manifest_ok or not production_ok or bad_files:
        raise AssertionError({"manifest_ok": manifest_ok, "production_ok": production_ok, "bad_files": bad_files})
    print(json.dumps({
        "manifest_hash_valid": manifest_ok,
        "production_hash_valid": production_ok,
        "manifest_files_valid": len(manifest["files"]) - len(bad_files),
        "run_count": run_count,
        "density_converged": converged,
        "nonfinite_physical_values": nonfinite,
        "matched_grid_arrays_checked": compared,
        "matched_grid_arrays_bitwise_equal": grid_arrays == compared,
    }, indent=2))


if __name__ == "__main__":
    main()
