"""Compare saved center/PCHIP-boundary distributions with both moment methods."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from KN1DPy.common import constants as CONST
from KN1DPy.distribution_integration import integrate_distribution_moments
from KN1DPy.kn1d import (
    _physical_moment_report,
    _pchip_h2_final_moments,
    _pchip_h_final_moments,
)
from KN1DPy.make_dvr_dvx import VSpace_Differentials


BENCHMARK_ROOT = ROOT / "Results" / "production_boundary_benchmarks"
OUTPUT = BENCHMARK_ROOT / "E3_offline_moment_comparison"
CASES = ("C_Mod", "MAST_U")
BOUNDARIES = ("center", "pchip")
METHODS = ("center", "pchip")
MOMENTS = {
    "density": ("n", "m^-3"),
    "particle_flux": ("Gammax", "m^-2 s^-1"),
    "mean_velocity": ("Vx", "m s^-1"),
    "pressure": ("p", "eV m^-3"),
    "temperature": ("TH", "eV"),
    "conductive_heat_flux": ("qx", "W m^-2"),
    "total_kinetic_energy_flux": ("qx_total", "W m^-2"),
}
RAW_FIELDS = {
    "density": "n{species}",
    "particle_flux": "Gammax{species}",
    "mean_velocity": "Vx{species}",
    "pressure": "p{species}",
    "temperature": "T{species}",
    "conductive_heat_flux": "qx{species}",
    "total_kinetic_energy_flux": "qx{species}_total",
}
REPORT_TOLERANCE = 2e-11


def _center_physical_moment_report(
    distribution: np.ndarray,
    mesh: SimpleNamespace,
    mu: float,
    vth: float,
    vdiff: VSpace_Differentials,
    molecular: bool,
) -> dict[str, np.ndarray]:
    mass = (2.0 if molecular else 1.0) * mu * CONST.H_MASS
    names = (
        "density",
        "axial_flux",
        "radial_second",
        "axial_second_centered",
        "total_random_energy",
        "axial_energy_flux",
    )
    n = np.empty(mesh.x.size)
    gammax = np.empty(mesh.x.size)
    vx = np.empty(mesh.x.size)
    pressure = np.empty(mesh.x.size)
    pi_xx = np.empty(mesh.x.size)
    pi_yy = np.empty(mesh.x.size)
    qx = np.empty(mesh.x.size)

    for k in range(mesh.x.size):
        moments = integrate_distribution_moments(
            distribution[:, :, k],
            mesh.vr,
            mesh.vx,
            names,
            vdiff=vdiff,
            method="center",
            reference_velocity=None,
        )
        n[k] = moments["density"]
        gammax[k] = vth * moments["axial_flux"]
        vx[k] = gammax[k] / n[k]
        pressure[k] = (
            mass * vth**2 / (3.0 * CONST.Q)
            * moments["total_random_energy"]
        )
        pi_xx[k] = (
            mass * vth**2 / CONST.Q
            * moments["axial_second_centered"]
            - pressure[k]
        )
        pi_yy[k] = (
            0.5 * mass * vth**2 / CONST.Q
            * moments["radial_second"]
            - pressure[k]
        )
        qx[k] = (
            0.5 * mass * vth**3 * moments["axial_energy_flux"]
        )

    return _physical_moment_report(
        n, gammax, vx, pressure, pi_xx, pi_yy, qx, mass
    )


def _load_solution(case: str, boundary: str, species: str) -> dict:
    run = BENCHMARK_ROOT / case / boundary
    suffix = "H" if species == "H" else "H2"
    with np.load(run / "raw" / f"KN1D_{suffix}.npz") as raw:
        distribution = raw[f"f{suffix}"].copy()
        x_raw = raw[f"x{suffix}"].copy()
        saved = {key: raw[key].copy() for key in raw.files}
    with np.load(run / f"{species}_grid.npz") as grid:
        x = grid["x"].copy()
        vr = grid["vr"].copy()
        vx = grid["vx"].copy()
        vth = float(grid["vth"])
    with np.load(run / "raw" / "KN1D_input.npz") as inputs:
        mu = float(inputs["mu"])

    if not np.array_equal(x_raw, x):
        raise ValueError(f"{run}: saved {species} distribution/grid x arrays differ")
    if distribution.shape != (vr.size, vx.size, x.size):
        raise ValueError(f"{run}: saved {species} distribution shape is inconsistent")

    vdiff = VSpace_Differentials(vr, vx)
    mesh = SimpleNamespace(x=x, vr=vr, vx=vx)
    return {
        "run": run,
        "distribution": distribution,
        "saved": saved,
        "mesh": mesh,
        "mu": mu,
        "vth": vth,
        "vdiff": vdiff,
    }


def _relative_max_difference(actual: np.ndarray, expected: np.ndarray) -> float:
    scale = max(
        float(np.max(np.abs(actual))),
        float(np.max(np.abs(expected))),
        np.finfo(float).tiny,
    )
    return float(np.max(np.abs(actual - expected)) / scale)


def _validate_against_saved(
    report: dict[str, np.ndarray],
    saved: dict[str, np.ndarray],
    species: str,
    method: str,
    run: Path,
) -> tuple[int, float | None]:
    suffix = "H" if species == "H" else "H2"
    method_suffix = "_pchip" if method == "pchip" else ""
    errors = []
    for moment, (report_name, _) in MOMENTS.items():
        field = RAW_FIELDS[moment].format(species=suffix) + method_suffix
        if field not in saved:
            continue
        error = _relative_max_difference(report[report_name], saved[field])
        if error > REPORT_TOLERANCE:
            raise ArithmeticError(
                f"{run}: recomputed {method} {species} {moment} differs "
                f"from saved production result by {error:.3e}"
            )
        errors.append(error)
    if errors and len(errors) != len(MOMENTS):
        raise KeyError(
            f"{run}: saved {method} {species} moment report is incomplete"
        )
    return len(errors), max(errors) if errors else None


def _moment_reports(solution: dict, species: str, method: str) -> dict:
    args = (
        solution["distribution"],
        solution["mesh"],
        solution["mu"],
        solution["vth"],
        solution["vdiff"],
    )
    if method == "center":
        return _center_physical_moment_report(*args, molecular=(species == "H2"))
    report_function = (
        _pchip_h_final_moments if species == "H" else _pchip_h2_final_moments
    )
    return report_function(*args)


def _comparison_stats(profiles: dict[str, np.ndarray]) -> dict[str, float]:
    center_center = profiles["center_boundary_center"]
    center_pchip = profiles["center_boundary_pchip"]
    pchip_center = profiles["pchip_boundary_center"]
    pchip_pchip = profiles["pchip_boundary_pchip"]
    scale = max(
        *(float(np.max(np.abs(profile))) for profile in profiles.values()),
        np.finfo(float).tiny,
    )
    contrasts = {
        "integration_center_boundary": center_pchip - center_center,
        "integration_pchip_boundary": pchip_pchip - pchip_center,
        "kinetic_change_center_method": pchip_center - center_center,
        "kinetic_change_pchip_method": pchip_pchip - center_pchip,
        "integration_boundary_interaction":
            (pchip_pchip - pchip_center) - (center_pchip - center_center),
    }
    stats = {"profile_scale": scale}
    for name, delta in contrasts.items():
        stats[f"{name}_rms_over_scale"] = float(
            np.sqrt(np.mean(delta**2)) / scale
        )
        stats[f"{name}_max_over_scale"] = float(
            np.max(np.abs(delta)) / scale
        )
    return stats


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=OUTPUT,
        help="new output directory (must not already exist)",
    )
    output = parser.parse_args().output_dir.resolve()

    if not BENCHMARK_ROOT.is_dir():
        raise FileNotFoundError(f"Saved production runs not found: {BENCHMARK_ROOT}")
    if output.exists():
        raise FileExistsError(
            f"Refusing to overwrite existing E3 artifacts: {output}"
        )

    profiles = {}
    x_arrays = {}
    summary_rows = []
    validation_rows = []

    for case in CASES:
        for species in ("H", "H2"):
            loaded = {
                boundary: _load_solution(case, boundary, species)
                for boundary in BOUNDARIES
            }
            reference = loaded["center"]
            for boundary, solution in loaded.items():
                if (
                    not np.array_equal(solution["mesh"].x, reference["mesh"].x)
                    or not np.array_equal(solution["mesh"].vr, reference["mesh"].vr)
                    or not np.array_equal(solution["mesh"].vx, reference["mesh"].vx)
                    or solution["mu"] != reference["mu"]
                    or solution["vth"] != reference["vth"]
                ):
                    raise ValueError(
                        f"{case}/{species}: center and PCHIP-boundary grids or "
                        "physical scaling differ"
                    )

                x_arrays[f"{case}_{species}_x"] = solution["mesh"].x
                for method in METHODS:
                    report = _moment_reports(solution, species, method)
                    matched_count, maximum_error = _validate_against_saved(
                        report, solution["saved"], species, method,
                        solution["run"],
                    )
                    validation_rows.append(
                        (
                            case,
                            species,
                            boundary,
                            method,
                            "matched_saved_output" if matched_count else "not_stored",
                            matched_count,
                            "" if maximum_error is None else maximum_error,
                        )
                    )
                    for moment, (report_name, unit) in MOMENTS.items():
                        key = f"{case}_{species}_{boundary}_boundary_{method}"
                        profiles.setdefault((case, species, moment), {})[
                            key
                        ] = np.asarray(report[report_name]).copy()

    output_arrays = dict(x_arrays)
    for (case, species, moment), values in profiles.items():
        aliases = {
            "center_boundary_center": values[
                f"{case}_{species}_center_boundary_center"
            ],
            "center_boundary_pchip": values[
                f"{case}_{species}_center_boundary_pchip"
            ],
            "pchip_boundary_center": values[
                f"{case}_{species}_pchip_boundary_center"
            ],
            "pchip_boundary_pchip": values[
                f"{case}_{species}_pchip_boundary_pchip"
            ],
        }
        for alias, profile in aliases.items():
            output_arrays[f"{case}_{species}_{alias}_{moment}"] = profile
        stats = _comparison_stats(aliases)
        row = {
            "case": case,
            "species": species,
            "moment": moment,
            "unit": MOMENTS[moment][1],
            "profile_scale": stats["profile_scale"],
        }
        for alias, profile in aliases.items():
            row[f"{alias}_mean"] = float(np.mean(profile))
            row[f"{alias}_min"] = float(np.min(profile))
            row[f"{alias}_max"] = float(np.max(profile))
        row.update({
            name: value
            for name, value in stats.items()
            if name != "profile_scale"
        })
        summary_rows.append(row)

    output.mkdir(parents=False, exist_ok=False)
    np.savez_compressed(output / "four_way_moment_profiles.npz", **output_arrays)

    with (output / "moment_summary.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary_rows[0]))
        writer.writeheader()
        writer.writerows(summary_rows)

    with (output / "report_validation.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.writer(stream)
        writer.writerow((
            "case", "species", "boundary_solution", "method", "status",
            "matched_moment_count", "maximum_relative_error",
        ))
        writer.writerows(validation_rows)

    metadata = {
        "source": "Saved E2 production distributions; no solver reruns",
        "reporting_functions": [
            "KN1DPy.kn1d._physical_moment_report",
            "KN1DPy.kn1d._pchip_h_final_moments",
            "KN1DPy.kn1d._pchip_h2_final_moments",
        ],
        "cases": list(CASES),
        "species": ["H", "H2"],
        "boundary_solutions": list(BOUNDARIES),
        "integration_methods": list(METHODS),
        "four_way_profile_keys": {
            "center_boundary_center": "center-boundary kinetic solution, center integration",
            "center_boundary_pchip": "center-boundary kinetic solution, PCHIP integration",
            "pchip_boundary_center": "PCHIP-boundary kinetic solution, center integration",
            "pchip_boundary_pchip": "PCHIP-boundary kinetic solution, PCHIP integration",
        },
        "moments_and_units": {
            moment: {"report_field": field, "unit": unit}
            for moment, (field, unit) in MOMENTS.items()
        },
        "profile_summary": (
            "Profile mean/minimum/maximum are unweighted across saved spatial "
            "points. Each contrast RMS and maximum absolute profile difference "
            "is normalized by the largest absolute value among that metric's "
            "four profiles."
        ),
        "summary_normalization": (
            "integration_center_boundary = center_boundary_pchip - center_boundary_center; "
            "integration_pchip_boundary = pchip_boundary_pchip - pchip_boundary_center; "
            "kinetic_change_center_method = pchip_boundary_center - center_boundary_center; "
            "kinetic_change_pchip_method = pchip_boundary_pchip - center_boundary_pchip; "
            "integration_boundary_interaction is the difference between the two "
            "integration effects."
        ),
        "report_validation_relative_max_tolerance": REPORT_TOLERANCE,
        "artifacts": [
            "four_way_moment_profiles.npz",
            "moment_summary.csv",
            "report_validation.csv",
            "metadata.json",
        ],
    }
    (output / "metadata.json").write_text(
        json.dumps(metadata, indent=2, allow_nan=False),
        encoding="utf-8",
    )

    print(f"Saved offline four-way moment comparison to {output}")
    matched_reports = sum(bool(row[5]) for row in validation_rows)
    print(
        f"Recomputed {len(validation_rows)} combinations; matched "
        f"{matched_reports} reports stored by production."
    )
    print(f"Summary rows: {len(summary_rows)}")


if __name__ == "__main__":
    main()
