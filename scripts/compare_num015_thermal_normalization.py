"""Run and compare MAST-U/C-Mod cases across the NUM-015 normalization fix."""

import argparse
from contextlib import redirect_stdout
import copy
import csv
import hashlib
import importlib
import io
import json
from pathlib import Path
import re
import subprocess
import tomllib
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import readsav

from num015_normalization_experiment import legacy_method, profile_only_method
from KN1DPy.kinetic_mesh import KineticMesh
from KN1DPy.rates.amjuel.sigmav_ion_h0 import sigmav_ion_h0_amjuel
from KN1DPy.rates.amjuel.sigmav_rec_h1s import sigmav_rec_h1s_amjuel
from KN1DPy.rates.janev.sigmav_rec_h1s import sigmav_rec_h1s
from KN1DPy.rates.janev.sigmav_ion_h0 import sigmav_ion_h0


ROOT_DIR = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = ROOT_DIR / "Results" / "num015_thermal_normalization"
CASES = {
    "MAST-U": (
        ROOT_DIR / "examples" / "MAST-U" / "input" / "mastu_test_in.sav",
        ROOT_DIR / "examples" / "MAST-U" / "python_output" / "config.toml",
    ),
    "C-Mod": (
        ROOT_DIR / "examples" / "C-Mod" / "input" / "cmod_test_in.sav",
        ROOT_DIR / "examples" / "C-Mod" / "python_output" / "config.toml",
    ),
}
MODELS = (("Janev recombination", "janev"), ("AMJUEL recombination", "amjuel"))
MODEL_LABELS = {
    "janev": "Janev recombination",
    "amjuel": "AMJUEL recombination",
}
VARIANTS = {
    "standard": {"cases": ("MAST-U", "C-Mod"), "atomic_energy_bins_eV": None},
    "atomic_extra_bins": {
        "cases": ("MAST-U",),
        "atomic_energy_bins_eV": [20.0, 100.0, 500.0],
    },
}
MOLECULAR_BUILTIN_BINS_EV = [0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0]
TRUNCATE = 1.0e-3
MAX_GENERATIONS = 100
CONVERGENCE_PATTERN = re.compile(
    r"Maximum Normalized change in nH2:\s*"
    r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?|nan|inf)",
    re.IGNORECASE,
)
KN1D_MODULE = importlib.import_module("KN1DPy.kn1d")

PROFILE_FIELDS = {
    "atomic_H": {
        "file": "KN1D_H.npz",
        "coordinate": "xH",
        "fields": {
            "nH": ("Atomic H density", "m^-3"),
            "GammaxH": ("Atomic H flux", "m^-2 s^-1"),
            "VxH": ("Atomic H mean velocity", "m s^-1"),
            "pH": ("Atomic H pressure", "Pa"),
            "TH": ("Atomic H temperature", "eV"),
            "qxH": ("Atomic H heat flux", "W m^-2"),
            "Sion": ("Atomic ionization source", "m^-3 s^-1"),
            "SRecomb": ("Atomic recombination source", "m^-3 s^-1"),
            "NetHSource": ("Net atomic source", "m^-3 s^-1"),
            "RxHCX": ("Atomic CX momentum transfer", "N m^-3"),
            "EHCX": ("Atomic CX energy transfer", "W m^-3"),
        },
    },
    "molecular_H2": {
        "file": "KN1D_H2.npz",
        "coordinate": "xH2",
        "fields": {
            "nH2": ("Molecular H2 density", "m^-3"),
            "GammaxH2": ("Molecular H2 flux", "m^-2 s^-1"),
            "VxH2": ("Molecular H2 mean velocity", "m s^-1"),
            "pH2": ("Molecular H2 pressure", "Pa"),
            "TH2": ("Molecular H2 temperature", "eV"),
            "qxH2": ("Molecular H2 heat flux", "W m^-2"),
            "RxH2CX": ("Molecular H2 CX momentum transfer", "N m^-3"),
            "EH2CX": ("Molecular H2 CX energy transfer", "W m^-3"),
        },
    },
}


def _read_profiles(path: Path) -> dict:
    data = readsav(path)
    profiles = {
        "x": np.asarray(data["x"], dtype=float).squeeze(),
        "Ti": np.asarray(data["ti"], dtype=float).squeeze() * 1.0e3,
        "Te": np.asarray(data["te"], dtype=float).squeeze() * 1.0e3,
        "n": np.asarray(data["n"], dtype=float).squeeze() * 1.0e20,
        "vxi": np.asarray(data["vxi"], dtype=float).squeeze(),
        "LC": np.asarray(data["lc"], dtype=float).squeeze(),
        "PipeDia": np.asarray(data["pipedia"], dtype=float).squeeze(),
        "xlimiter": float(np.asarray(data["xlimiter"]).squeeze()),
        "xsep": float(np.asarray(data["xsep"]).squeeze()),
        "GaugeH2": float(np.asarray(data["gaugeh2"]).squeeze()),
        "mu": float(np.asarray(data["mu"]).squeeze()),
    }
    for name in ("x", "Ti", "Te", "n", "vxi", "LC", "PipeDia"):
        if profiles[name].ndim != 1 or not np.all(np.isfinite(profiles[name])):
            raise ValueError(f"Input profile {name} must be finite and one-dimensional")
    return profiles


def _jsonable(value):
    if isinstance(value, dict):
        return {key: _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    return value


def _state_arrays(solver, species: str) -> dict[str, np.ndarray]:
    mesh = solver.mesh
    state = {
        "x": np.asarray(mesh.x, dtype=float),
        "Ti_eV": np.asarray(mesh.Ti, dtype=float),
        "Te_eV": np.asarray(mesh.Te, dtype=float),
        "ne_m3": np.asarray(mesh.ne, dtype=float),
        "vr_normalized": np.asarray(mesh.vr, dtype=float),
        "vx_normalized": np.asarray(mesh.vx, dtype=float),
        "vr_m_s": np.asarray(mesh.vr, dtype=float) * solver.vth,
        "vx_m_s": np.asarray(mesh.vx, dtype=float) * solver.vth,
        "Tnorm_eV": np.asarray(mesh.Tnorm, dtype=float),
        "vth_m_s": np.asarray(solver.vth, dtype=float),
    }
    internal = solver.Internal
    if species == "atomic_H":
        internal_fields = {
            "cx_relative_energy_eV": "ErelH_P",
            "cx_normalized_frequency": "Alpha_CX",
            "ionization_normalized_frequency": "alpha_ion",
            "recombination_normalized_frequency": "Rec",
        }
    else:
        internal_fields = {
            "cx_relative_energy_eV": "EH2_P",
            "cx_normalized_frequency": "Alpha_CX",
        }
    for output_name, attribute in internal_fields.items():
        value = getattr(internal, attribute, None)
        if value is not None:
            state[output_name] = np.asarray(value, dtype=float)
    for name, value in state.items():
        if not np.all(np.isfinite(value)):
            raise ValueError(f"{species} state contains nonfinite {name}")
    return state


def _write_solver_state(run_dir: Path, audited: dict) -> dict:
    metadata = {}
    for species in ("atomic_H", "molecular_H2"):
        solver = audited[species]
        state = _state_arrays(solver, species)
        state_path = run_dir / f"{species}_state.npz"
        np.savez_compressed(state_path, **state)
        metadata[species] = {
            "state_file": state_path.name,
            "Tnorm_eV": float(solver.mesh.Tnorm),
            "vth_m_s": float(solver.vth),
            "profile_mean_Ti_eV": float(np.nanmean(solver.mesh.Ti)),
            "radial_velocity_cells": int(solver.mesh.vr.size),
            "axial_velocity_cells": int(solver.mesh.vx.size),
            "radial_physical_min_m_s": float(np.min(state["vr_m_s"])),
            "radial_physical_max_m_s": float(np.max(state["vr_m_s"])),
            "axial_physical_min_m_s": float(np.min(state["vx_m_s"])),
            "axial_physical_max_m_s": float(np.max(state["vx_m_s"])),
        }
        energy_name = (
            "cx_relative_energy_eV"
            if "cx_relative_energy_eV" in state
            else None
        )
        if energy_name:
            energy = state[energy_name]
            metadata[species]["cx_energy_min_eV"] = float(np.min(energy))
            metadata[species]["cx_energy_median_eV"] = float(np.median(energy))
            metadata[species]["cx_energy_max_eV"] = float(np.max(energy))
    return metadata


def _run_one(
    case_name: str,
    variant_name: str,
    model_label: str,
    recombination_option: str,
    stage: str,
    output_root: Path,
) -> dict:
    input_path, config_path = CASES[case_name]
    variant = VARIANTS[variant_name]
    profiles = _read_profiles(input_path)
    base_config = tomllib.loads(config_path.read_text(encoding="utf-8"))
    config = copy.deepcopy(base_config)
    config["kinetic_h"]["ion_rate"] = "amjuel"
    config["kinetic_h"]["recomb_rate"] = recombination_option
    energy_bins = variant["atomic_energy_bins_eV"]
    if energy_bins is not None:
        config["kinetic_h"]["extra_energy_bins_eV"] = list(energy_bins)

    case_slug = case_name.replace("-", "").lower()
    run_dir = output_root / stage / case_slug / variant_name / recombination_option
    raw_dir = run_dir / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)
    log_path = run_dir / "simulation.log"
    log_stream = io.StringIO()
    audited = {}
    original_h = KN1D_MODULE.KineticH
    original_h2 = KN1D_MODULE.KineticH2

    class AuditedKineticH(original_h):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            audited["atomic_H"] = self

    class AuditedKineticH2(original_h2):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            audited["molecular_H2"] = self

    KN1D_MODULE.KineticH = AuditedKineticH
    KN1D_MODULE.KineticH2 = AuditedKineticH2
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        try:
            with redirect_stdout(log_stream):
                result = KN1D_MODULE.kn1d(
                    **profiles,
                    truncate=TRUNCATE,
                    max_gen=MAX_GENERATIONS,
                    compute_errors=1,
                    debrief=1,
                    File=raw_dir,
                    config=config,
                )
        finally:
            KN1D_MODULE.KineticH = original_h
            KN1D_MODULE.KineticH2 = original_h2

    log_text = log_stream.getvalue()
    warning_messages = list(
        dict.fromkeys(
            f"{Path(item.filename).name}:{item.lineno}: {item.message}"
            for item in caught_warnings
        )
    )
    warning_messages.extend(
        line.strip() for line in log_text.splitlines() if "WARNING" in line
    )
    warning_messages = list(dict.fromkeys(warning_messages))
    if warning_messages:
        log_text += "\nCaptured warnings:\n" + "\n".join(warning_messages) + "\n"
    log_path.write_text(log_text, encoding="utf-8")

    if set(audited) != {"atomic_H", "molecular_H2"}:
        raise RuntimeError(f"Expected both kinetic solvers to be audited, got {set(audited)}")
    atomic_solver = audited["atomic_H"]
    if (
        atomic_solver.ion_rate_option != "amjuel"
        or atomic_solver.recomb_rate_option != recombination_option
    ):
        raise RuntimeError(
            f"Unexpected rate selection: {atomic_solver.ion_rate_option}/"
            f"{atomic_solver.recomb_rate_option}"
        )
    ne = np.asarray(atomic_solver.mesh.ne, dtype=float)
    te = np.asarray(atomic_solver.mesh.Te, dtype=float)
    expected_ionization = np.asarray(sigmav_ion_h0_amjuel(ne, te), dtype=float)
    actual_ionization = np.asarray(atomic_solver.Internal.sigv[:, 1], dtype=float)
    if recombination_option == "janev":
        expected_recombination = np.asarray(sigmav_rec_h1s(te), dtype=float)
    else:
        expected_recombination = np.asarray(
            sigmav_rec_h1s_amjuel(ne, te), dtype=float
        )
    actual_recombination = np.asarray(atomic_solver.Internal.sigv[:, 2], dtype=float)
    np.testing.assert_allclose(
        actual_ionization, expected_ionization, rtol=2.0e-14, atol=0.0
    )
    np.testing.assert_allclose(
        actual_recombination, expected_recombination, rtol=2.0e-14, atol=0.0
    )
    np.testing.assert_allclose(
        atomic_solver.Internal.alpha_ion,
        ne * actual_ionization / atomic_solver.vth,
        rtol=2.0e-14,
        atol=0.0,
    )
    np.testing.assert_allclose(
        atomic_solver.Internal.Rec,
        ne * actual_recombination / atomic_solver.vth,
        rtol=2.0e-14,
        atol=0.0,
    )
    deltas = [
        float(match.group(1))
        for match in CONVERGENCE_PATTERN.finditer(log_text)
    ]
    if not deltas or not np.all(np.isfinite(deltas)):
        raise RuntimeError(f"{case_name}/{variant_name}/{model_label} has no finite convergence record")
    converged = deltas[-1] <= TRUNCATE
    if not converged:
        raise RuntimeError(
            f"{case_name}/{variant_name}/{model_label} did not converge: "
            f"{deltas[-1]:.6g} > {TRUNCATE:g}"
        )

    for field in ("xH", "nH", "GammaxH", "Sion", "xH2", "nH2", "GammaxH2"):
        values = np.asarray(getattr(result, field), dtype=float)
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{case_name}/{variant_name} has nonfinite {field}")
    if np.any(np.diff(result.xH) <= 0.0) or np.any(np.diff(result.xH2) <= 0.0):
        raise ValueError(f"{case_name}/{variant_name} has a non-increasing spatial mesh")

    raw_outputs = {}
    for species, file_name in (
        ("atomic_H", "KN1D_H.npz"),
        ("molecular_H2", "KN1D_H2.npz"),
    ):
        with np.load(raw_dir / file_name, allow_pickle=False) as archive:
            raw_outputs[species] = {key: np.asarray(archive[key]) for key in archive.files}
    for species, values in raw_outputs.items():
        for field in PROFILE_FIELDS[species]["fields"]:
            if not np.all(np.isfinite(values[field])):
                raise ValueError(f"{case_name}/{variant_name} raw {species} {field} is nonfinite")

    solver_state = _write_solver_state(run_dir, audited)
    diagnostics = {
        "case": case_name,
        "variant": variant_name,
        "model": model_label,
        "recombination_option": recombination_option,
        "ionization_option": atomic_solver.ion_rate_option,
        "outer_iterations": len(deltas),
        "last_normalized_nH2_change": deltas[-1],
        "converged": converged,
        "finite_outputs": True,
        "warnings": warning_messages,
        "input_path": str(input_path.resolve()),
        "config_path": str(config_path.resolve()),
        "config": _jsonable(config),
        "atomic_extra_energy_bins_eV": energy_bins or [],
        "molecular_config_energy_bins_eV": config["kinetic_h2"]["extra_energy_bins_eV"],
        "molecular_builtin_energy_bins_eV": MOLECULAR_BUILTIN_BINS_EV,
        "solver_state": solver_state,
        "raw_output_directory": str(raw_dir.resolve()),
        "log_path": str(log_path.resolve()),
    }
    return diagnostics


def run_stage(stage: str, output_root: Path) -> Path:
    stage_dir = output_root / stage
    if stage_dir.exists():
        raise FileExistsError(f"Refusing to overwrite existing results: {stage_dir}")
    git_revision = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=ROOT_DIR,
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    kinetic_mesh_source_sha256 = hashlib.sha256(
        (ROOT_DIR / "KN1DPy" / "kinetic_mesh.py").read_bytes()
    ).hexdigest()
    legacy, legacy_hash = legacy_method()
    original_method = KineticMesh.create_vr_vx_mesh
    KineticMesh.create_vr_vx_mesh = legacy if stage == "before" else profile_only_method
    stage_records = {}
    try:
        for variant_name, variant in VARIANTS.items():
            for case_name in variant["cases"]:
                for model_label, option in MODELS:
                    key = f"{case_name}/{variant_name}/{option}"
                    print(f"Running {stage}: {key}")
                    stage_records[key] = _run_one(
                        case_name,
                        variant_name,
                        model_label,
                        option,
                        stage,
                        output_root,
                    )
    finally:
        KineticMesh.create_vr_vx_mesh = original_method
    metadata = {
        "stage": stage,
        "git_revision": git_revision,
        "kinetic_mesh_source_sha256": kinetic_mesh_source_sha256,
        "convention": "legacy" if stage == "before" else "profile_only",
        "legacy_mesh_source_sha256": legacy_hash,
        "experiment_source_sha256": hashlib.sha256(
            (ROOT_DIR / "scripts" / "num015_normalization_experiment.py").read_bytes()
        ).hexdigest(),
        "truncate": TRUNCATE,
        "max_generations": MAX_GENERATIONS,
        "molecular_builtin_energy_bins_eV": MOLECULAR_BUILTIN_BINS_EV,
        "runs": stage_records,
    }
    stage_dir = output_root / stage
    stage_dir.mkdir(parents=True, exist_ok=True)
    (stage_dir / "run_metadata.json").write_text(
        json.dumps(metadata, indent=2), encoding="utf-8"
    )
    return stage_dir


def _load_raw(run_record: dict, species: str) -> dict:
    filename = PROFILE_FIELDS[species]["file"]
    path = Path(run_record["raw_output_directory"]) / filename
    with np.load(path, allow_pickle=False) as archive:
        return {key: np.asarray(archive[key], dtype=float) for key in archive.files}


def _load_state(run_record: dict, species: str) -> dict:
    state_path = (
        Path(run_record["raw_output_directory"]).parent
        / run_record["solver_state"][species]["state_file"]
    )
    with np.load(state_path, allow_pickle=False) as archive:
        return {key: np.asarray(archive[key], dtype=float) for key in archive.files}


def _profile_grid(before_x: np.ndarray, after_x: np.ndarray) -> np.ndarray:
    lower = max(float(before_x[0]), float(after_x[0]))
    upper = min(float(before_x[-1]), float(after_x[-1]))
    if not lower < upper:
        raise ValueError("Before/after profiles have no overlapping spatial domain")
    return np.linspace(lower, upper, 500)


def _scaled_change(before: np.ndarray, after: np.ndarray) -> float:
    scale = max(
        float(np.max(np.abs(before))),
        float(np.max(np.abs(after))),
        np.finfo(float).tiny,
    )
    return float(np.max(np.abs(after - before)) / scale * 100.0)


def _write_csv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _save_figure(figure, output_root: Path, stem: str) -> None:
    figure.tight_layout()
    figure.savefig(output_root / f"{stem}.png", dpi=180, bbox_inches="tight")
    figure.savefig(output_root / f"{stem}.pdf", bbox_inches="tight")
    plt.close(figure)


def _plot_profiles(output_root: Path, variant: str, case: str, profile_data: dict) -> None:
    figure, axes = plt.subplots(2, 2, figsize=(12, 9))
    specifications = (
        ("atomic_H", "nH", "Atomic H density", "m^-3", "log"),
        ("molecular_H2", "nH2", "Molecular H2 density", "m^-3", "log"),
        ("atomic_H", "Sion", "Atomic ionization/recombination sources", "m^-3 s^-1", "log"),
        ("atomic_H", "GammaxH", "Atomic H neutral flux", "m^-2 s^-1", "linear"),
    )
    colors = {"janev": "tab:blue", "amjuel": "tab:orange"}
    styles = {"before": "-", "after": "--"}
    for axis, (species, field, title, units, scale) in zip(axes.flat, specifications):
        if field == "Sion":
            plotted_fields = ("Sion", "SRecomb")
        else:
            plotted_fields = (field,)
        for model in ("janev", "amjuel"):
            for stage in ("before", "after"):
                values = profile_data[(model, stage)][species]
                for plotted_field in plotted_fields:
                    suffix = f" {plotted_field}" if len(plotted_fields) > 1 else ""
                    axis.plot(
                        values["x"],
                        values[plotted_field],
                        color=colors[model],
                        linestyle=styles[stage],
                        label=f"{MODEL_LABELS[model]}, {stage}{suffix}",
                    )
        axis.set_title(title)
        axis.set_xlabel("x (m)")
        axis.set_ylabel(units)
        if scale == "log":
            axis.set_yscale("log")
        axis.grid(True, which="both", alpha=0.25)
        axis.legend(fontsize=7)
    figure.suptitle(f"{case}: {variant} profiles before/after NUM-015")
    _save_figure(figure, output_root, f"{case.lower().replace('-', '')}_{variant}_profiles")


def _plot_cx(output_root: Path, variant: str, case: str, profile_data: dict) -> None:
    figure, axes = plt.subplots(2, 2, figsize=(12, 9))
    specifications = (
        ("atomic_H", "RxHCX", "Atomic CX momentum transfer", "N m^-3"),
        ("atomic_H", "EHCX", "Atomic CX energy transfer", "W m^-3"),
        ("molecular_H2", "RxH2CX", "Molecular CX momentum transfer", "N m^-3"),
        ("molecular_H2", "EH2CX", "Molecular CX energy transfer", "W m^-3"),
    )
    colors = {"janev": "tab:blue", "amjuel": "tab:orange"}
    styles = {"before": "-", "after": "--"}
    for axis, (species, field, title, units) in zip(axes.flat, specifications):
        for model in ("janev", "amjuel"):
            for stage in ("before", "after"):
                values = profile_data[(model, stage)][species]
                axis.plot(
                    values["x"],
                    values[field],
                    color=colors[model],
                    linestyle=styles[stage],
                    label=f"{MODEL_LABELS[model]}, {stage}",
                )
        axis.set_title(title)
        axis.set_xlabel("x (m)")
        axis.set_ylabel(units)
        axis.grid(True, alpha=0.25)
        axis.legend(fontsize=8)
    figure.suptitle(f"{case}: {variant} charge-exchange transfer")
    _save_figure(figure, output_root, f"{case.lower().replace('-', '')}_{variant}_cx")


def _plot_velocity_grids(output_root: Path, variant: str, case: str, states: dict) -> None:
    figure, axes = plt.subplots(2, 2, figsize=(12, 8))
    colors = {"janev": "tab:blue", "amjuel": "tab:orange"}
    styles = {"before": "-", "after": "--"}
    for column, species in enumerate(("atomic_H", "molecular_H2")):
        for row, axis_name in enumerate(("vr_m_s", "vx_m_s")):
            axis = axes[row, column]
            for model in ("janev", "amjuel"):
                for stage in ("before", "after"):
                    velocities = states[(model, stage)][species][axis_name]
                    if axis_name == "vx_m_s":
                        velocities = np.sort(np.abs(velocities))
                    axis.plot(
                        np.arange(velocities.size),
                        velocities,
                        color=colors[model],
                        linestyle=styles[stage],
                        label=f"{MODEL_LABELS[model]}, {stage}",
                    )
            axis.set_title(f"{species}: {'radial' if row == 0 else 'axial'} speeds")
            axis.set_xlabel("Velocity-cell index")
            axis.set_ylabel("Physical speed (m s^-1)")
            axis.grid(True, alpha=0.25)
            axis.legend(fontsize=7)
    figure.suptitle(f"{case}: {variant} physical velocity grids")
    _save_figure(
        figure,
        output_root,
        f"{case.lower().replace('-', '')}_{variant}_velocity_grids",
    )


def compare_stages(output_root: Path) -> Path:
    before_path = output_root / "before" / "run_metadata.json"
    after_path = output_root / "after" / "run_metadata.json"
    if not before_path.is_file() or not after_path.is_file():
        raise FileNotFoundError("Run both --stage before and --stage after before comparing")
    before = json.loads(before_path.read_text(encoding="utf-8"))
    after = json.loads(after_path.read_text(encoding="utf-8"))
    if set(before["runs"]) != set(after["runs"]):
        raise ValueError("Before/after run sets differ")

    comparison_dir = output_root / "comparison"
    comparison_dir.mkdir(parents=True, exist_ok=False)
    profile_rows = []
    normalization_rows = []
    velocity_rows = []
    cx_energy_rows = []
    mesh_rows = []
    grouped_data = {}
    summary = [
        "# NUM-015 thermal-normalization comparison",
        "",
        f"- Before: legacy convention; repository revision `{before['git_revision']}`.",
        f"- After: profile-only experiment; repository revision `{after['git_revision']}`.",
        "- Rate models, plasma inputs, collision configuration, and mesh-grading "
        "algorithm are held fixed within each case/variant/model pair.",
        "- Ionization is AMJUEL in every run; Janev and AMJUEL identify the "
        "independently selected recombination model.",
        "- Standard MAST-U/C-Mod configurations have no configured atomic extra "
        "energy bins. Their molecular mesh still uses the built-in E0 targets "
        f"{MOLECULAR_BUILTIN_BINS_EV} eV. The controlled MAST-U variant adds "
        f"atomic E0 targets {VARIANTS['atomic_extra_bins']['atomic_energy_bins_eV']} eV.",
        "",
    ]
    for key, before_run in before["runs"].items():
        after_run = after["runs"][key]
        if before_run["config"] != after_run["config"]:
            raise ValueError(f"{key} configuration changed between stages")
        if not (
            before_run["converged"]
            and after_run["converged"]
            and before_run["finite_outputs"]
            and after_run["finite_outputs"]
        ):
            raise ValueError(f"{key} contains a nonconverged or nonfinite run")

        case, variant, model = key.split("/")
        model_label = MODEL_LABELS[model]
        grouped = grouped_data.setdefault(
            (case, variant), {"profiles": {}, "states": {}}
        )
        summary.extend(
            [
                f"## {case} / {variant} / {model_label}",
                "",
                f"- Convergence ({model_label}): "
                f"{before_run['outer_iterations']} iterations before "
                f"({before_run['last_normalized_nH2_change']:.6g}) and "
                f"{after_run['outer_iterations']} after "
                f"({after_run['last_normalized_nH2_change']:.6g}); both converged.",
            ]
        )
        warnings_seen = list(
            dict.fromkeys(before_run["warnings"] + after_run["warnings"])
        )
        summary.append(
            "- Warnings: " + ("; ".join(warnings_seen) if warnings_seen else "none.")
        )

        profile_data = {}
        states = {}
        for stage, record in (("before", before_run), ("after", after_run)):
            profile_data[(model, stage)] = {}
            states[(model, stage)] = {}
            for species in PROFILE_FIELDS:
                raw = _load_raw(record, species)
                state = _load_state(record, species)
                raw["x"] = raw[PROFILE_FIELDS[species]["coordinate"]]
                profile_data[(model, stage)][species] = raw
                states[(model, stage)][species] = state
                coordinate = PROFILE_FIELDS[species]["coordinate"]
                mesh_rows.append(
                    {
                        "case": case,
                        "variant": variant,
                        "model": model_label,
                        "stage": stage,
                        "species": species,
                        "mesh_nodes": raw[coordinate].size,
                        "mesh_start_m": float(raw[coordinate][0]),
                        "mesh_end_m": float(raw[coordinate][-1]),
                    }
                )
                for direction in ("vr_normalized", "vx_normalized"):
                    physical_key = direction.replace("_normalized", "_m_s")
                    for index, (normalized, physical) in enumerate(
                        zip(state[direction], state[physical_key])
                    ):
                        velocity_rows.append(
                            {
                                "case": case,
                                "variant": variant,
                                "model": model_label,
                                "stage": stage,
                                "species": species,
                                "direction": direction,
                                "cell_index": index,
                                "normalized_velocity": float(normalized),
                                "physical_velocity_m_s": float(physical),
                            }
                        )
                normalization_rows.append(
                    {
                        "case": case,
                        "variant": variant,
                        "model": model_label,
                        "stage": stage,
                        "species": species,
                        "Tnorm_eV": float(state["Tnorm_eV"]),
                        "profile_mean_Ti_eV": float(np.nanmean(state["Ti_eV"])),
                        "vth_m_s": float(state["vth_m_s"]),
                        "vr_cells": int(state["vr_normalized"].size),
                        "vx_cells": int(state["vx_normalized"].size),
                        "vr_physical_max_m_s": float(np.max(state["vr_m_s"])),
                        "vx_physical_abs_max_m_s": float(np.max(np.abs(state["vx_m_s"]))),
                    }
                )
                if "cx_relative_energy_eV" in state:
                    energy = state["cx_relative_energy_eV"]
                    alpha = state.get("cx_normalized_frequency", np.array([]))
                    cx_energy_rows.append(
                        {
                            "case": case,
                            "variant": variant,
                            "model": model_label,
                            "stage": stage,
                            "species": species,
                            "energy_min_eV": float(np.min(energy)),
                            "energy_median_eV": float(np.median(energy)),
                            "energy_p95_eV": float(np.percentile(energy, 95)),
                            "energy_max_eV": float(np.max(energy)),
                            "normalized_cx_frequency_median": (
                                float(np.median(alpha)) if alpha.size else ""
                            ),
                        }
                    )

        for species, specification in PROFILE_FIELDS.items():
            coordinate = specification["coordinate"]
            before_raw = profile_data[(model, "before")][species]
            after_raw = profile_data[(model, "after")][species]
            grid = _profile_grid(before_raw[coordinate], after_raw[coordinate])
            before_values = {}
            after_values = {}
            for field, (_, units) in specification["fields"].items():
                b = np.interp(grid, before_raw[coordinate], before_raw[field])
                a = np.interp(grid, after_raw[coordinate], after_raw[field])
                before_values[field] = b
                after_values[field] = a
                change_pct = _scaled_change(b, a)
                summary.append(
                    f"- {model_label} {species} {field}: peak-scaled maximum change "
                    f"{change_pct:.6g}%."
                )
                profile_rows.extend(
                    {
                        "case": case,
                        "variant": variant,
                        "model": model_label,
                        "species": species,
                        "field": field,
                        "units": units,
                        "x_m": float(x),
                        "before": float(b[index]),
                        "after": float(a[index]),
                        "difference": float(a[index] - b[index]),
                        "change_percent_of_peak_scale": float(
                            (a[index] - b[index])
                            / max(
                                float(np.max(np.abs(b))),
                                float(np.max(np.abs(a))),
                                np.finfo(float).tiny,
                            )
                            * 100.0
                        ),
                    }
                    for index, x in enumerate(grid)
                )
            before_state = states[(model, "before")][species]
            after_state = states[(model, "after")][species]
            before_tnorm = float(before_state["Tnorm_eV"])
            after_tnorm = float(after_state["Tnorm_eV"])
            before_vth = float(before_state["vth_m_s"])
            after_vth = float(after_state["vth_m_s"])
            summary.append(
                f"- {model_label} {species} normalization/velocity grid: "
                f"Tnorm {before_tnorm:.7g} → {after_tnorm:.7g} eV "
                f"({(after_tnorm / before_tnorm - 1.0) * 100.0:+.6g}%), "
                f"vth {before_vth:.7g} → {after_vth:.7g} m/s "
                f"({(after_vth / before_vth - 1.0) * 100.0:+.6g}%); "
                f"vr/vx cells {before_state['vr_normalized'].size}/"
                f"{before_state['vx_normalized'].size} → "
                f"{after_state['vr_normalized'].size}/"
                f"{after_state['vx_normalized'].size}; maximum physical "
                f"vr/vx speeds {np.max(before_state['vr_m_s']):.7g}/"
                f"{np.max(np.abs(before_state['vx_m_s'])):.7g} → "
                f"{np.max(after_state['vr_m_s']):.7g}/"
                f"{np.max(np.abs(after_state['vx_m_s'])):.7g} m/s."
            )
        grouped["profiles"].update(profile_data)
        grouped["states"].update(states)
        for stage in ("before", "after"):
            state = states[(model, stage)]
            for species in PROFILE_FIELDS:
                data = state[species]
                mesh = profile_data[(model, stage)][species]
                coordinate = PROFILE_FIELDS[species]["coordinate"]
                dx = np.diff(mesh[coordinate])
                summary.append(
                    f"- {stage} {species} spatial mesh: {mesh[coordinate].size} nodes, "
                    f"extent {mesh[coordinate][0]:.7g}–{mesh[coordinate][-1]:.7g} m; "
                    f"cell width {np.min(dx):.4g}–{np.max(dx):.4g} m."
                )
        summary.append("")

    for (case, variant), data in grouped_data.items():
        _plot_profiles(comparison_dir, variant, case, data["profiles"])
        _plot_cx(comparison_dir, variant, case, data["profiles"])
        _plot_velocity_grids(comparison_dir, variant, case, data["states"])

    _write_csv(
        comparison_dir / "profile_changes.csv",
        ["case", "variant", "model", "species", "field", "units", "x_m",
         "before", "after", "difference", "change_percent_of_peak_scale"],
        profile_rows,
    )
    _write_csv(
        comparison_dir / "normalization_and_velocity_grids.csv",
        ["case", "variant", "model", "stage", "species", "Tnorm_eV",
         "profile_mean_Ti_eV", "vth_m_s", "vr_cells", "vx_cells",
         "vr_physical_max_m_s", "vx_physical_abs_max_m_s"],
        normalization_rows,
    )
    _write_csv(
        comparison_dir / "physical_velocity_nodes.csv",
        ["case", "variant", "model", "stage", "species", "direction",
         "cell_index", "normalized_velocity", "physical_velocity_m_s"],
        velocity_rows,
    )
    _write_csv(
        comparison_dir / "cx_energy_metrics.csv",
        ["case", "variant", "model", "stage", "species", "energy_min_eV",
         "energy_median_eV", "energy_p95_eV", "energy_max_eV",
         "normalized_cx_frequency_median"],
        cx_energy_rows,
    )
    _write_csv(
        comparison_dir / "spatial_mesh_metrics.csv",
        ["case", "variant", "model", "stage", "species", "mesh_nodes",
         "mesh_start_m", "mesh_end_m"],
        mesh_rows,
    )
    summary.extend(
        [
            "## Interpretation and limitations",
            "",
            "Only the normalization expression changes between the selected methods. The "
            "temperature profile, E0 targets, collision flags, ionization model, and "
            "recombination model are identical within every comparison pair. Standard "
            "example configurations have no extra atomic E0 bins; H2 receives its "
            "existing hard-coded target energies. The controlled MAST-U variant adds "
            "atomic energy targets inside the input Ti range to isolate normalization "
            "from changes in min/max grid grading.",
            "The outputs compare model responses and do not establish database accuracy. "
            "CX transfer output is recorded from the existing solver results; no CX "
            "operator, regression reference, or mesh-grading rule is modified.",
            f"Figures, tables, logs, metadata, and raw outputs are retained under "
            f"`{output_root.resolve()}`.",
            "",
        ]
    )
    (comparison_dir / "scientific_summary.md").write_text(
        "\n".join(summary), encoding="utf-8"
    )
    return comparison_dir


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("before", "after"), required=True)
    parser.add_argument("--output-root", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--compare-only",
        action="store_true",
        help="Generate comparisons from existing before/after run directories only.",
    )
    args = parser.parse_args()
    output_root = args.output_root.resolve()
    if not args.compare_only:
        run_stage(args.stage, output_root)
    if args.stage == "after" or args.compare_only:
        compare_stages(output_root)
    print(f"NUM-015 outputs written under {output_root}")


if __name__ == "__main__":
    main()
