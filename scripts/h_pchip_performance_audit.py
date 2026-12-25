"""Profile PCHIP integration and compensation without running kinetic solvers."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import statistics
import sys
import time
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from KN1DPy.common import constants as CONST
from KN1DPy.create_shifted_maxwellian import (
    PchipCompensationError,
    compensate_distribution_pchip,
    create_shifted_maxwellian,
)
from KN1DPy.distribution_integration import (
    PCHIPDistribution,
    PCHIPGridData,
    integrate_distribution_moments,
    pchip_nonnegative_second_moment_lower_bounds,
)
from KN1DPy.interp_fvrvxx import interp_fvrvxx
from KN1DPy.make_dvr_dvx import VSpace_Differentials

DEFAULT_OUTPUT = ROOT / "Results" / "h_pchip_performance_audit"
GRID_SIZES = (16, 32, 64, 128)
HIGH_LEVEL_GRID_SIZES = (16, 32, 64)
MOMENTS = (
    "density",
    "axial_flux",
    "total_random_energy",
    "radial_second",
    "axial_second_centered",
    "axial_energy_flux",
)


def _grid(nvr):
    vr = (np.arange(nvr, dtype=float) + 0.5) * 6.0 / nvr
    vx = (np.arange(2 * nvr, dtype=float) - nvr + 0.5) * 12.0 / nvr
    return vr, vx


def _distribution(vr, vx, drift=0.0):
    return np.exp(-vr[:, None] ** 2 - (vx[None, :] - drift) ** 2)


def _median_seconds(call, repeats):
    call()
    samples = []
    for _ in range(repeats):
        start = time.perf_counter()
        call()
        samples.append(time.perf_counter() - start)
    return statistics.median(samples)


def _moments(distribution, vr, vx, vdiff, method):
    return integrate_distribution_moments(
        distribution,
        vr,
        vx,
        MOMENTS,
        vdiff=vdiff,
        method=method,
        reference_velocity=None,
    )


def _measure_backend(nvr):
    vr, vx = _grid(nvr)
    distribution = _distribution(vr, vx)
    vdiff = VSpace_Differentials(vr, vx)

    start = time.perf_counter()
    VSpace_Differentials(vr, vx)
    differential_setup = time.perf_counter() - start

    start = time.perf_counter()
    PCHIPGridData(vr, vx, vdiff)
    grid_data_setup = time.perf_counter() - start

    start = time.perf_counter()
    first_grouped = _moments(distribution, vr, vx, vdiff, "pchip")
    cold_call = time.perf_counter() - start
    cache_reused = getattr(vdiff, "_pchip_grid_data", None) is not None
    warm_grouped = _median_seconds(
        lambda: _moments(distribution, vr, vx, vdiff, "pchip"), 7
    )
    bounds_vdiff = VSpace_Differentials(vr, vx)

    def bounds_call():
        return pchip_nonnegative_second_moment_lower_bounds(
            vr, vx, bounds_vdiff, axial_mean=0.0
        )

    start = time.perf_counter()
    bounds_call()
    nonnegative_bounds_cold = time.perf_counter() - start
    nonnegative_bounds_warm = _median_seconds(bounds_call, 7)
    one_moment = _median_seconds(
        lambda: integrate_distribution_moments(
            distribution,
            vr,
            vx,
            ("density",),
            vdiff=vdiff,
            method="pchip",
        ),
        7,
    )

    def separate():
        for name in MOMENTS:
            integrate_distribution_moments(
                distribution,
                vr,
                vx,
                (name,),
                vdiff=vdiff,
                method="pchip",
                reference_velocity=None,
            )

    separate_moments = _median_seconds(separate, 5)
    center_grouped = _median_seconds(
        lambda: _moments(distribution, vr, vx, vdiff, "center"), 7
    )

    start = time.perf_counter()
    backend = PCHIPDistribution(distribution, vr, vx, vdiff)
    reconstruction = time.perf_counter() - start
    start = time.perf_counter()
    backend.moments(MOMENTS, reference_velocity=None)
    backend_moments = time.perf_counter() - start

    return {
        "nvr": nvr,
        "nvx": vx.size,
        "differential_setup_seconds": differential_setup,
        "uncached_grid_data_setup_seconds": grid_data_setup,
        "first_grouped_call_seconds": cold_call,
        "nonnegative_bounds_cold_seconds": nonnegative_bounds_cold,
        "nonnegative_bounds_warm_seconds": nonnegative_bounds_warm,
        "warm_one_moment_seconds": one_moment,
        "warm_grouped_moments_seconds": warm_grouped,
        "six_separate_moments_seconds": separate_moments,
        "warm_center_grouped_moments_seconds": center_grouped,
        "direct_axial_reconstruction_seconds": reconstruction,
        "direct_moment_integration_seconds": backend_moments,
        "pchip_grid_cache_populated": cache_reused,
        "density": first_grouped["density"],
    }


def _measure_compensation(nvr):
    vr, vx = _grid(nvr)
    vdiff = VSpace_Differentials(vr, vx)
    initial = _distribution(vr, vx)
    target_distribution = _distribution(vr, vx, drift=0.1)
    target = integrate_distribution_moments(
        target_distribution,
        vr,
        vx,
        ("density", "axial_flux", "total_random_energy"),
        vdiff=vdiff,
        method="pchip",
        reference_velocity=0.0,
    )
    values = (
        target["density"],
        target["axial_flux"],
        0.5 * target["total_random_energy"],
    )
    start = time.perf_counter()
    try:
        _, diagnostics = compensate_distribution_pchip(
            initial,
            vdiff,
            vr,
            vx,
            1.0,
            1.0,
            *values,
        )
    except (PchipCompensationError, ValueError, FloatingPointError) as error:
        return {
            "nvr": nvr,
            "status": "failed",
            "error_type": type(error).__name__,
            "error": str(error),
            "runtime_seconds": time.perf_counter() - start,
        }
    return {
        "nvr": nvr,
        "status": "success",
        "iterations": diagnostics.iterations,
        "pchip_reconstructions": diagnostics.pchip_reconstructions,
        "runtime_seconds": time.perf_counter() - start,
        "normalization_factor": diagnostics.normalization_factor,
        "max_normalized_residual": max(
            abs(diagnostics.normalized_velocity_residual),
            abs(diagnostics.normalized_energy_residual),
        ),
    }


def _measure_maxwellian(nvr):
    vr, vx = _grid(nvr)
    vth = np.sqrt(2.0 * CONST.Q * 2.0 / CONST.H_MASS)
    temperatures = np.asarray([2.5, 2.5])
    drifts = np.asarray([0.05 * vth, 0.05 * vth])
    rows = []
    for method in ("center", "pchip"):
        start = time.perf_counter()
        try:
            result = create_shifted_maxwellian(
                vr,
                vx,
                temperatures,
                drifts,
                1,
                1,
                2.0,
                distribution_integration=method,
            )
        except (PchipCompensationError, ValueError, FloatingPointError) as error:
            rows.append(
                {
                    "nvr": nvr,
                    "method": method,
                    "status": "failed",
                    "error_type": type(error).__name__,
                    "error": str(error),
                    "runtime_seconds": time.perf_counter() - start,
                }
            )
            continue
        rows.append(
            {
                "nvr": nvr,
                "method": method,
                "status": "success",
                "runtime_seconds": time.perf_counter() - start,
                "finite_sample_count": int(np.count_nonzero(np.isfinite(result))),
            }
        )
    return rows


def _remap_residuals(source, source_mesh, mapped, destination_mesh, method):
    source_diff = VSpace_Differentials(source_mesh.vr, source_mesh.vx)
    destination_diff = VSpace_Differentials(
        destination_mesh.vr, destination_mesh.vx
    )
    before = integrate_distribution_moments(
        source[:, :, 0],
        source_mesh.vr,
        source_mesh.vx,
        ("density", "axial_flux", "total_random_energy"),
        vdiff=source_diff,
        method=method,
        reference_velocity=0.0,
    )
    after = integrate_distribution_moments(
        mapped[:, :, 0],
        destination_mesh.vr,
        destination_mesh.vx,
        ("density", "axial_flux", "total_random_energy"),
        vdiff=destination_diff,
        method=method,
        reference_velocity=0.0,
    )
    density_scale = max(abs(before["density"]), np.finfo(float).tiny)
    momentum_scale = max(
        np.sqrt(
            abs(
                before["density"]
                * before["total_random_energy"]
            )
        ),
        np.finfo(float).tiny,
    )
    energy_scale = max(
        abs(before["total_random_energy"]),
        np.finfo(float).tiny,
    )
    return {
        "density_relative_residual": (
            abs(after["density"] - before["density"]) / density_scale
        ),
        "momentum_characteristic_residual": (
            abs(after["axial_flux"] - before["axial_flux"])
            / momentum_scale
        ),
        "energy_relative_residual": (
            abs(after["total_random_energy"] - before["total_random_energy"])
            / energy_scale
        ),
    }


def _measure_remap(nvr):
    source_vr, source_vx = _grid(nvr)
    destination_vr, destination_vx = _grid(nvr + 8)
    source_mesh = SimpleNamespace(
        vr=source_vr,
        vx=source_vx,
        x=np.asarray([0.0, 1.0]),
        Tnorm=2.0,
    )
    destination_mesh = SimpleNamespace(
        vr=destination_vr,
        vx=destination_vx,
        x=np.asarray([0.5]),
        Tnorm=2.0,
    )
    slice_2d = _distribution(source_vr, source_vx)
    source = np.stack((slice_2d, slice_2d), axis=2)
    rows = []
    arrays = {}
    for method in ("center", "pchip"):
        start = time.perf_counter()
        try:
            mapped = interp_fvrvxx(
                source,
                source_mesh,
                destination_mesh,
                distribution_integration=method,
            )
        except (PchipCompensationError, ValueError, FloatingPointError) as error:
            rows.append(
                {
                    "nvr_source": nvr,
                    "nvr_destination": nvr + 8,
                    "method": method,
                    "status": "failed",
                    "error_type": type(error).__name__,
                    "error": str(error),
                    "runtime_seconds": time.perf_counter() - start,
                }
            )
            continue
        elapsed = time.perf_counter() - start
        arrays[f"n{nvr}_{method}"] = mapped
        rows.append(
            {
                "nvr_source": nvr,
                "nvr_destination": nvr + 8,
                "method": method,
                "status": "success",
                "runtime_seconds": elapsed,
                **_remap_residuals(
                    source, source_mesh, mapped, destination_mesh, method
                ),
            }
        )
    return rows, arrays


def _write_csv(path, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def run(output_dir=DEFAULT_OUTPUT):
    if output_dir.exists():
        raise FileExistsError(
            f"Refusing to overwrite existing audit directory: {output_dir}"
        )
    output_dir.mkdir(parents=True)

    backend_rows = [_measure_backend(nvr) for nvr in GRID_SIZES]
    compensation_rows = [_measure_compensation(nvr) for nvr in HIGH_LEVEL_GRID_SIZES]
    maxwellian_rows = [
        row
        for nvr in HIGH_LEVEL_GRID_SIZES
        for row in _measure_maxwellian(nvr)
    ]
    remap_rows = []
    remap_arrays = {}
    for nvr in HIGH_LEVEL_GRID_SIZES:
        rows, arrays = _measure_remap(nvr)
        remap_rows.extend(rows)
        remap_arrays.update(arrays)

    _write_csv(output_dir / "integration_scaling.csv", backend_rows)
    _write_csv(output_dir / "compensation_scaling.csv", compensation_rows)
    _write_csv(output_dir / "maxwellian_timing.csv", maxwellian_rows)
    _write_csv(output_dir / "remapping_timing.csv", remap_rows)
    np.savez_compressed(output_dir / "remapped_distributions.npz", **remap_arrays)
    metadata = {
        "grid_sizes": list(GRID_SIZES),
        "high_level_grid_sizes": list(HIGH_LEVEL_GRID_SIZES),
        "repeat_counts": {"warm_integration": 7, "separate_moments": 5},
        "files": [
            "integration_scaling.csv",
            "compensation_scaling.csv",
            "maxwellian_timing.csv",
            "remapping_timing.csv",
            "remapped_distributions.npz",
            "metadata.json",
        ],
    }
    (output_dir / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    print(json.dumps(run(args.output_dir), indent=2))


if __name__ == "__main__":
    main()
