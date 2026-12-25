"""Verify selected CENTER/PCHIP remaps against saved E2 distributions."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import sys
import time
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from KN1DPy.distribution_integration import integrate_distribution_moments
from KN1DPy.interp_fvrvxx import interp_fvrvxx
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from scripts import f2c_remapping_resolution_assessment as remapping
from scripts import f2d1_pchip_compensation_assessment as f2d1

DEFAULT_OUTPUT = ROOT / "Results" / "g_pchip_remapping_activation_assessment"
DEVICES = ("C_Mod", "MAST_U")
MODES = ("center", "pchip")
TRANSFERS = (
    ("H", "H2"),
    ("H2", "H"),
    ("fSH", "H"),
)


def _read_source(device, mode, species):
    return f2d1._load_source(device, mode, species)


def _source_target(source, indices, fraction, method):
    moments = []
    for index in indices:
        moments.append(
            integrate_distribution_moments(
                source["distribution"][:, :, index],
                source["state"]["vr"],
                source["state"]["vx"],
                ("density", "axial_flux", "total_random_energy"),
                vdiff=source["state"]["vdiff"],
                reference_velocity=0.0,
                method=method,
            )
        )
    densities = np.asarray([item["density"] for item in moments])
    means = np.zeros(2)
    energies = np.zeros(2)
    for index, item in enumerate(moments):
        if densities[index] > 0.0:
            means[index] = (
                np.sqrt(source["Tnorm"])
                * item["axial_flux"]
                / densities[index]
            )
            energies[index] = (
                source["Tnorm"]
                * item["total_random_energy"]
                / densities[index]
            )
    density = (1.0 - fraction) * densities[0] + fraction * densities[1]
    mean = (1.0 - fraction) * means[0] + fraction * means[1]
    energy = (1.0 - fraction) * energies[0] + fraction * energies[1]
    return density, mean, energy


def _moment_values(distribution, mesh, method):
    differential = VSpace_Differentials(mesh.vr, mesh.vx)
    return integrate_distribution_moments(
        distribution,
        mesh.vr,
        mesh.vx,
        ("density", "axial_flux", "total_random_energy"),
        vdiff=differential,
        reference_velocity=0.0,
        method=method,
    )


def _relative_residual(actual, expected):
    scale = max(abs(float(expected)), np.finfo(float).tiny)
    return abs(float(actual) - float(expected)) / scale


def _case_key(device, mode, source_name, destination_name, method):
    return "_".join(
        (device, mode, source_name, destination_name, method)
    )


def _run_case(device, mode, source_name, destination_name, method, rows, arrays):
    source = _read_source(device, mode, source_name)
    destination = _read_source(device, mode, destination_name)
    target_x, left, right, fraction = remapping._overlap_sample(
        source["x"], destination["x"]
    )
    indices = (left, right)
    source_mesh = SimpleNamespace(
        vr=source["state"]["vr"],
        vx=source["state"]["vx"],
        x=source["x"][list(indices)],
        Tnorm=source["Tnorm"],
    )
    destination_mesh = SimpleNamespace(
        vr=destination["state"]["vr"],
        vx=destination["state"]["vx"],
        x=np.asarray([target_x]),
        Tnorm=destination["Tnorm"],
    )
    source_planes = source["distribution"][:, :, list(indices)]
    target_density, target_mean, target_energy = _source_target(
        source, indices, fraction, method
    )
    key = _case_key(
        device, mode, source_name, destination_name, method
    )
    arrays[f"{key}_source_planes"] = source_planes
    arrays[f"{key}_source_vr"] = source_mesh.vr
    arrays[f"{key}_source_vx"] = source_mesh.vx
    arrays[f"{key}_destination_vr"] = destination_mesh.vr
    arrays[f"{key}_destination_vx"] = destination_mesh.vx

    start = time.perf_counter()
    try:
        mapped = interp_fvrvxx(
            source_planes,
            source_mesh,
            destination_mesh,
            correct=1,
            distribution_integration=method,
        )[:, :, 0]
    except (ValueError, FloatingPointError, RuntimeError) as error:
        rows.append(
            {
                "device": device,
                "solution": mode,
                "transfer": f"{source_name}->{destination_name}",
                "integration": method,
                "status": "failed",
                "error_type": type(error).__name__,
                "error": str(error),
                "target_density": target_density,
                "target_mean_scaled": target_mean,
                "target_energy_scaled": target_energy,
                "runtime_seconds": time.perf_counter() - start,
            }
        )
        return

    elapsed = time.perf_counter() - start
    output = _moment_values(mapped, destination_mesh, method)
    raw_planes = remapping._raw_velocity_projection(
        source_planes, source_mesh, destination_mesh
    )
    raw = (
        (1.0 - fraction) * raw_planes[:, 0]
        + fraction * raw_planes[:, 1]
    ).reshape(mapped.shape, order="F")
    destination_volume = VSpace_Differentials(
        destination_mesh.vr, destination_mesh.vx
    ).volume
    raw_norm = float(np.sum(np.abs(raw) * destination_volume))
    shape_change = (
        float(np.sum(np.abs(mapped - raw) * destination_volume) / raw_norm)
        if raw_norm > 0.0
        else 0.0
    )
    arrays[f"{key}_raw_projection"] = raw
    arrays[f"{key}_remapped"] = mapped
    rows.append(
        {
            "device": device,
            "solution": mode,
            "transfer": f"{source_name}->{destination_name}",
            "integration": method,
            "status": "success",
            "target_density": target_density,
            "target_mean_scaled": target_mean,
            "target_energy_scaled": target_energy,
            "density_relative_residual": _relative_residual(
                output["density"], target_density
            ),
            "axial_momentum_relative_residual": _relative_residual(
                output["axial_flux"] * np.sqrt(destination_mesh.Tnorm),
                target_density * target_mean,
            ),
            "kinetic_energy_relative_residual": _relative_residual(
                output["total_random_energy"] * destination_mesh.Tnorm,
                target_density * target_energy,
            ),
            "minimum_sample": float(np.min(mapped)),
            "negative_sample_count": int(np.count_nonzero(mapped < 0.0)),
            "shape_change_l1": shape_change,
            "runtime_seconds": elapsed,
        }
    )


def _write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def run(output_dir=DEFAULT_OUTPUT):
    if output_dir.exists():
        raise FileExistsError(
            f"Refusing to overwrite existing assessment directory: {output_dir}"
        )
    output_dir.mkdir(parents=True)
    rows = []
    arrays = {}
    for device in DEVICES:
        for mode in MODES:
            for source_name, destination_name in TRANSFERS:
                for method in ("center", "pchip"):
                    _run_case(
                        device,
                        mode,
                        source_name,
                        destination_name,
                        method,
                        rows,
                        arrays,
                    )

    _write_csv(output_dir / "remapping_results.csv", rows)
    np.savez_compressed(output_dir / "distributions.npz", **arrays)
    metadata = {
        "source_directory": str(remapping.SOURCE_DIR),
        "case_count": len(rows),
        "successful_cases": sum(row["status"] == "success" for row in rows),
        "failed_cases": sum(row["status"] == "failed" for row in rows),
        "output_files": [
            "remapping_results.csv",
            "distributions.npz",
            "metadata.json",
        ],
    }
    (output_dir / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )
    return metadata


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    print(json.dumps(run(args.output_dir), indent=2))


if __name__ == "__main__":
    main()
