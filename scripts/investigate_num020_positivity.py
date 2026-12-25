"""Reproduce NUM-020 with read-only, process-local solver instrumentation.

Run using the repository virtual environment. Historical runs accept a source
tree made with ``git archive``; the C-Mod inputs always come from this checkout.
Results are written to a new directory and never modify the solver sources.
"""

import argparse
from contextlib import redirect_stdout
import hashlib
import importlib
import inspect
import json
import linecache
import os
from pathlib import Path
import re
import sys
import time
import tomllib
import traceback
import warnings

import numpy as np
from scipy.io import readsav


ROOT = Path(__file__).resolve().parents[1]


def describe(array):
    a = np.asarray(array)
    if not a.size:
        return {"size": 0}
    finite = np.isfinite(a)
    result = {"size": int(a.size), "nonfinite": int(np.count_nonzero(~finite))}
    if np.any(finite):
        values = a[finite]
        result.update(
            minimum=float(np.min(values)),
            maximum=float(np.max(values)),
            negative_count=int(np.count_nonzero(values < 0)),
            peak_abs=float(np.max(np.abs(values))),
        )
    return result


def capture_h2_boundary_diagnostics(solver, output):
    from KN1DPy.distribution_integration import integrate_distribution_moments
    from KN1DPy.make_dvr_dvx import VSpace_Differentials

    mesh = solver.mesh
    vdiff = VSpace_Differentials(mesh.vr, mesh.vx)
    incoming_samples = np.asarray(solver.fH2BC_input, dtype=float)
    positive_indices = np.flatnonzero(mesh.vx > 0)
    center_flux = float(
        solver.vth * integrate_distribution_moments(
            incoming_samples,
            mesh.vr,
            mesh.vx,
            ("axial_flux",),
            vdiff=vdiff,
            method="center",
            axial_indices=positive_indices,
        )["axial_flux"]
    )
    parent_available = solver.full_fH2BC is not None
    if parent_available:
        smooth_parent = np.asarray(solver.full_fH2BC, dtype=float)
        normalization_factor = float(solver.boundary_normalization_scale)
        normalized_parent = smooth_parent * normalization_factor
        pchip_flux = float(
            solver.vth * integrate_distribution_moments(
                normalized_parent,
                mesh.vr,
                mesh.vx,
                ("axial_flux",),
                vdiff=vdiff,
                method="pchip",
                axial_limits=(0.0, float(vdiff.vx_right_bound[-1])),
            )["axial_flux"]
        )
    else:
        smooth_parent = np.empty((0, 0), dtype=float)
        normalized_parent = np.empty((0, 0), dtype=float)
        normalization_factor = float(solver.boundary_normalization_scale)
        pchip_flux = None

    prescribed_flux = float(solver.GammaxH2BC)
    diagnostics = {
        "requested_method": solver.distribution_integration,
        "effective_method": solver.effective_distribution_integration,
        "smooth_parent_available": parent_available,
        "normalization_factor": normalization_factor,
        "prescribed_boundary_flux_input": prescribed_flux,
        "prescribed_physical_incoming_flux": prescribed_flux,
        "center_incoming_flux": center_flux,
        "pchip_incoming_flux": pchip_flux,
    }
    np.savez_compressed(
        output / "boundary_diagnostics.npz",
        smooth_parent=smooth_parent,
        normalized_smooth_parent=normalized_parent,
        incoming_transport_samples=incoming_samples,
        normalization_factor=np.asarray(normalization_factor),
        prescribed_boundary_flux_input=np.asarray(prescribed_flux),
        center_incoming_flux=np.asarray(center_flux),
        pchip_incoming_flux=np.asarray(
            np.nan if pchip_flux is None else pchip_flux
        ),
    )
    (output / "boundary_diagnostics.json").write_text(
        json.dumps(diagnostics, indent=2, allow_nan=False),
        encoding="utf-8",
    )
    return diagnostics


def install_wall_balance_capture(kn1d_module):
    records = []
    original = kn1d_module.coupled_wall_particle_balance

    def captured(*args, **kwargs):
        result = original(*args, **kwargs)
        records.append({name: float(value) for name, value in result.items()})
        return result

    kn1d_module.coupled_wall_particle_balance = captured
    return records, original


class Audit:
    def __init__(self, output):
        self.events = []
        self.counts = {}
        self.first = {}
        self.pending = {}
        self.output = output
        self.remap = None

    def observe(self, stage, value, **details):
        stats = describe(value)
        self.counts[stage] = self.counts.get(stage, 0) + 1
        if stats.get("negative_count", 0) or stats.get("nonfinite", 0):
            if stage not in self.first:
                event = {"stage": stage, **stats, **details}
                self.first[stage] = event
                self.events.append(event)
            peak = stats.get("peak_abs", 0)
            significant = peak > 0 and stats.get("minimum", 0) < -1e-8 * peak
            significant_stage = f"{stage}:significant"
            if significant and significant_stage not in self.first:
                event = {"stage": significant_stage, **stats, **details}
                self.first[significant_stage] = event
                self.events.append(event)
        return stats

    def wrap_array(self, module, name):
        original = getattr(module, name)

        def wrapped(*args, **kwargs):
            previous_remap = self.remap
            if name == "interp_fvrvxx":
                caller = inspect.currentframe().f_back
                source_line = linecache.getline(caller.f_code.co_filename, caller.f_lineno)
                self.remap = source_line.split("=", 1)[0].strip()
            label = f"{module.__name__}.{name}"
            if name == "compensate_distribution" and self.remap:
                label += f":{self.remap}"
            input_stats = self.observe(f"{label}:input", args[0])
            try:
                output = original(*args, **kwargs)
            finally:
                self.remap = previous_remap
            array = output[0] if isinstance(output, tuple) else output
            details = {"input": input_stats}
            if name == "create_shifted_maxwellian":
                caller = inspect.currentframe().f_back
                details.update(caller=caller.f_code.co_name, caller_line=caller.f_lineno)
            if name == "compensate_distribution":
                caller = inspect.currentframe().f_back
                parent = caller.f_back
                if parent and parent.f_code.co_name == "wrapped":
                    parent = parent.f_back
                details.update(
                    assume_pos=kwargs.get("assume_pos", True),
                    density_normalization=float(kwargs.get("nb", 1)),
                    target_vx=float(args[5]), target_energy=float(args[6]),
                    scale=float(output[1]),
                    caller=caller.f_code.co_name,
                    parent=parent.f_code.co_name if parent else None,
                    parent_line=parent.f_lineno if parent else None,
                    spatial_index=caller.f_locals.get("k"),
                )
                if not details["assume_pos"]:
                    weighted = args[0] * args[1].volume / details["density_normalization"]
                    cutoff = 1e-6 * np.max(weighted)
                    weighted = np.where((np.abs(weighted) < cutoff) & (weighted != 0), 0, weighted)
                    details["allow_neg"] = bool(np.max(weighted[1, :]) <= 0)
                values = np.asarray(array)
                peak = np.max(np.abs(values))
                key = f"{label}:output:significant"
                if peak and np.min(values) < -1e-8 * peak and key not in self.first:
                    suffix = (self.remap or previous_remap or "shifted").replace(" ", "_")
                    np.savez_compressed(
                        self.output / f"first_compensation_{suffix}.npz",
                        before=args[0], after=array, vr=args[2], vx=args[3], volume=args[1].volume,
                        vth=args[4], target_vx=args[5], target_energy=args[6],
                        nb=kwargs.get("nb", 1),
                    )
            self.observe(f"{label}:output", array, **details)
            return output

        setattr(module, name, wrapped)

    def trace(self, frame, event, arg):
        code = frame.f_code
        if event == "call":
            if code.co_name in ("_run_iteration_scheme", "_run_generations") and (
                Path(code.co_filename).name == "kinetic_h.py"
            ):
                return self.trace
            return None
        if event != "line":
            return self.trace
        key = id(frame)
        if key in self.pending:
            distribution, indices, destination, obj, metadata = self.pending.pop(key)
            target = distribution[:, indices, destination]
            stage = metadata.pop("stage")
            if np.any(target < 0) and stage not in self.first:
                ir, iv = np.unravel_index(np.argmin(target), target.shape)
                metadata.update(radial_index=int(ir), axial_index=int(indices[iv]),
                                vx_normalized=float(obj.mesh.vx[indices[iv]]),
                                vr_normalized=float(obj.mesh.vr[ir]))
            self.observe(stage, target, **metadata)
        line = frame.f_lineno
        source = self.lines.get(line, "")
        loc = frame.f_locals
        if "fHG[:,self.vx_pos,k+1] =" in source:
            k, obj, coeffs = loc["k"], loc["self"], loc["meq_coeffs"]
            incoming = loc["fHG"][:, obj.vx_pos, k]
            coef = coeffs.A[:, obj.vx_pos, k]
            src = coeffs.F[:, obj.vx_pos, k]
            self.pending[key] = (
                loc["fHG"], obj.vx_pos, k + 1, obj,
                {"stage": "atomic_transport_update", "direction": "positive", "spatial_index": k + 1,
                 "x_m": float(obj.mesh.x[k + 1]), "incoming": describe(incoming),
                 "coefficient": describe(coef), "source": describe(src)},
            )
        elif "fHG[:,self.vx_neg,k-1] =" in source:
            k, obj, coeffs = loc["k"], loc["self"], loc["meq_coeffs"]
            incoming = loc["fHG"][:, obj.vx_neg, k]
            coef = coeffs.C[:, obj.vx_neg, k]
            src = coeffs.G[:, obj.vx_neg, k]
            self.pending[key] = (
                loc["fHG"], obj.vx_neg, k - 1, obj,
                {"stage": "atomic_transport_update", "direction": "negative", "spatial_index": k - 1,
                 "x_m": float(obj.mesh.x[k - 1]), "incoming": describe(incoming),
                 "coefficient": describe(coef), "source": describe(src)},
            )
        elif ("fHG[:,vxp,k+1] =" in source or "fHG[:,vxn,k-1] =" in source) and (
            "atomic_collision_generation_update:significant" not in self.first
        ):
            k, obj, coeffs = loc["k"], loc["self"], loc["meq_coeffs"]
            positive = "vxp" in source
            indices = obj.vx_pos if positive else obj.vx_neg
            destination = k + 1 if positive else k - 1
            coefficient = (coeffs.A if positive else coeffs.C)[:, indices, k]
            weight = (coeffs.B if positive else coeffs.D)[:, indices, k]
            beta, omega = loc["Beta_CX"], loc["OmegaM"]
            source_term = weight * (
                beta[:, indices, destination] + omega[:, indices, destination]
                + beta[:, indices, k] + omega[:, indices, k]
            )
            self.pending[key] = (
                loc["fHG"], indices, destination, obj,
                {"stage": "atomic_collision_generation_update",
                 "direction": "positive" if positive else "negative",
                 "generation": int(loc["igen"]), "spatial_index": destination,
                 "x_m": float(obj.mesh.x[destination]),
                 "incoming": describe(loc["fHG"][:, indices, k]),
                 "coefficient": describe(coefficient), "source": describe(source_term)},
            )
        return self.trace


def profiles(path):
    data = readsav(path)
    result = {}
    for name in ("x", "ti", "te", "n", "vxi", "lc", "pipedia"):
        value = np.asarray(data[name], dtype=float).squeeze()
        if not np.all(np.isfinite(value)):
            raise ValueError(f"Nonfinite input {name}")
        result[{"ti": "Ti", "te": "Te", "lc": "LC", "pipedia": "PipeDia"}.get(name, name)] = value
    result["Ti"] *= 1e3
    result["Te"] *= 1e3
    result["n"] *= 1e20
    for name in ("xlimiter", "xsep", "gaugeh2", "mu"):
        result[{"gaugeh2": "GaugeH2"}.get(name, name)] = float(np.asarray(data[name]).squeeze())
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-root", type=Path, default=ROOT)
    parser.add_argument("--case", choices=("C-Mod", "MAST-U"), default="C-Mod")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--checkpoint", required=True)
    parser.add_argument("--frozen-config-metadata", type=Path)
    parser.add_argument("--ion-rate", choices=("janev", "adas", "amjuel"), default="janev")
    parser.add_argument("--h-nv", type=int, default=10)
    parser.add_argument("--h2-nv", type=int, default=6)
    parser.add_argument("--grid-factor", type=float, default=0.3)
    parser.add_argument("--h-grid-factor", type=float)
    parser.add_argument("--truncate", type=float, default=1e-5)
    parser.add_argument("--atomic-energy-bins", nargs="+", type=float)
    parser.add_argument("--feasibility-audit", action="store_true")
    parser.add_argument("--transport-audit", action="store_true")
    parser.add_argument("--shifted-projection-experiment", action="store_true")
    parser.add_argument("--remap-projection-experiment", action="store_true")
    parser.add_argument("--remap-project-small", action="store_true")
    parser.add_argument("--compute-errors", action="store_true")
    parser.add_argument(
        "--distribution-integration",
        choices=("center", "pchip"),
        default="center",
    )
    parser.add_argument("--no-trace", action="store_true")
    args = parser.parse_args()
    if args.remap_project_small and not args.remap_projection_experiment:
        parser.error("--remap-project-small requires --remap-projection-experiment")
    source = args.source_root.resolve()
    sys.path.insert(0, str(source))
    kn1d = importlib.import_module("KN1DPy.kn1d")
    kh = importlib.import_module("KN1DPy.kinetic_h")
    kh2 = importlib.import_module("KN1DPy.kinetic_h2")
    interp = importlib.import_module("KN1DPy.interp_fvrvxx")
    shifted = importlib.import_module("KN1DPy.create_shifted_maxwellian")
    wall_balance_records, original_wall_balance = install_wall_balance_capture(kn1d)
    input_name = "cmod_test_in.sav" if args.case == "C-Mod" else "mastu_test_in.sav"
    input_path = ROOT / "examples" / args.case / "input" / input_name
    config_path = ROOT / "examples" / args.case / "python_output" / "config.toml"
    frozen_config_path = None
    if args.frozen_config_metadata is not None:
        frozen_config_path = args.frozen_config_metadata.resolve()
        frozen_metadata = json.loads(frozen_config_path.read_text(encoding="utf-8"))
        config = frozen_metadata["config"]
        expected_h_grid_factor = (
            args.h_grid_factor if args.h_grid_factor is not None else args.grid_factor
        )
        expected_values = {
            ("kinetic_h", "ion_rate"): args.ion_rate,
            ("kinetic_h", "mesh_size"): args.h_nv,
            ("kinetic_h", "grid_fctr"): expected_h_grid_factor,
            ("kinetic_h2", "mesh_size"): args.h2_nv,
            ("kinetic_h2", "grid_fctr"): args.grid_factor,
        }
        for (section, name), expected in expected_values.items():
            if config[section][name] != expected:
                raise ValueError(
                    f"Frozen configuration {section}.{name}={config[section][name]!r} "
                    f"does not match requested benchmark value {expected!r}"
                )
    else:
        config = tomllib.loads(config_path.read_text(encoding="utf-8"))
        config["kinetic_h"]["ion_rate"] = args.ion_rate
        config["kinetic_h"]["mesh_size"] = args.h_nv
        config["kinetic_h2"]["mesh_size"] = args.h2_nv
        config["kinetic_h"]["grid_fctr"] = (
            args.h_grid_factor if args.h_grid_factor is not None else args.grid_factor
        )
        config["kinetic_h2"]["grid_fctr"] = args.grid_factor
    if args.atomic_energy_bins is not None:
        if not all(np.isfinite(v) and v > 0 for v in args.atomic_energy_bins):
            raise ValueError("Atomic energy bins must be finite and positive")
        config["kinetic_h"]["extra_energy_bins_eV"] = args.atomic_energy_bins
    # Omit recomb_rate: at every checkpoint this selects the legacy matching
    # model (Janev for AMJUEL ionization, ADAS for ADAS ionization).
    config["kinetic_h"].pop("recomb_rate", None)
    config.setdefault("numerical", {})["distribution_integration"] = (
        args.distribution_integration
    )
    args.output.mkdir(parents=True, exist_ok=False)
    raw = args.output / "raw"
    raw.mkdir()
    audit = Audit(args.output)
    transport = None
    if args.transport_audit:
        from num020_transport_audit import TransportAudit
        transport = TransportAudit(args.output / "transport_audit.csv")
    solver_objects = {}
    original_h, original_h2 = kn1d.KineticH, kn1d.KineticH2

    class AuditedH(original_h):
        def __init__(self, *a, **kw):
            super().__init__(*a, **kw)
            solver_objects["H"] = self
            audit.observe("H_boundary", self.fHBC)

        def run_procedure(self, fH2, fSH, fH, *a, **kw):
            audit.observe("H_input_fH2", fH2)
            audit.observe("H_input_fSH", fSH)
            audit.observe("H_input_fH", fH)
            result = super().run_procedure(fH2, fSH, fH, *a, **kw)
            audit.observe("H_output_fH", result.fH)
            return result

        def _compute_mesh_equation_coefficients(self, alpha_c):
            coeffs = super()._compute_mesh_equation_coefficients(alpha_c)
            audit.observe("atomic_transport_A", coeffs.A)
            audit.observe("atomic_transport_C", coeffs.C)
            return coeffs

        def _test_grid_spacing(self, alpha_c):
            if transport is not None:
                transport.observe("H", self, alpha_c)
            try:
                return super()._test_grid_spacing(alpha_c)
            finally:
                limit = self.Errors.Max_dx
                if limit is not None and np.size(limit) == self.mesh.x.size - 1:
                    dx = np.diff(self.mesh.x)
                    if np.any(dx > limit):
                        np.savez_compressed(args.output / "H_grid_spacing_failure.npz",
                                            x=self.mesh.x, dx=dx, max_dx=limit)

        def _compute_beta_cx(self, distribution):
            output = super()._compute_beta_cx(distribution)
            if not args.no_trace:
                audit.observe("H_collision_generation_input", distribution)
                audit.observe("H_CX_generation_source", output)
            return output

        def _compute_mh_values(self, distribution, density):
            output = super()._compute_mh_values(distribution, density)
            if not args.no_trace:
                for name in ("H_H", "H_P", "H_H2"):
                    audit.observe(f"H_elastic_generation_{name}", getattr(output, name))
            return output

    class AuditedH2(original_h2):
        def __init__(self, *a, **kw):
            super().__init__(*a, **kw)
            solver_objects["H2"] = self
            audit.observe("H2_boundary", self.fH2BC)
            capture_h2_boundary_diagnostics(self, args.output)

        def run_procedure(self, fH, *a, **kw):
            audit.observe("H2_input_fH", fH)
            result = super().run_procedure(fH, *a, **kw)
            audit.observe("H2_output_fH2", result.fH2)
            audit.observe("H2_output_fSH", result.fSH)
            return result

        def _test_grid_spacing(self, alpha_c):
            if transport is not None:
                transport.observe("H2", self, alpha_c)
            return super()._test_grid_spacing(alpha_c)

        def _compute_beta_cx(self, distribution, nHP):
            output = super()._compute_beta_cx(distribution, nHP)
            if not args.no_trace:
                audit.observe("H2_collision_generation_input", distribution)
                audit.observe("H2_CX_generation_source", output)
            return output

        def _compute_mh_values(self, distribution, density):
            output = super()._compute_mh_values(distribution, density)
            if not args.no_trace:
                for name in ("H2_H2", "H2_P", "H2_H"):
                    audit.observe(f"H2_elastic_generation_{name}", getattr(output, name))
            return output

    kn1d.KineticH, kn1d.KineticH2 = AuditedH, AuditedH2
    original_pchip_compensation = interp.compensate_distribution_pchip

    def capture_pchip_compensation_failure(*compensation_args, **compensation_kwargs):
        try:
            return original_pchip_compensation(
                *compensation_args, **compensation_kwargs
            )
        except Exception as error:
            if not (args.output / "failed_pchip_compensation.npz").exists():
                np.savez_compressed(
                    args.output / "failed_pchip_compensation.npz",
                    distribution=compensation_args[0],
                    vr=compensation_args[2],
                    vx=compensation_args[3],
                    vth=compensation_args[4],
                    mass=compensation_args[5],
                    target_density=compensation_args[6],
                    target_momentum=compensation_args[7],
                    target_kinetic_energy=compensation_args[8],
                )
                (args.output / "failed_pchip_compensation.txt").write_text(
                    f"{type(error).__name__}: {error}\\n",
                    encoding="utf-8",
                )
            raise

    interp.compensate_distribution_pchip = capture_pchip_compensation_failure
    if not args.no_trace:
        for module, name in ((kn1d, "interp_fvrvxx"), (interp, "compensate_distribution"),
                             (shifted, "compensate_distribution")):
            audit.wrap_array(module, name)
        for module in (kn1d, kh, kh2):
            if hasattr(module, "create_shifted_maxwellian"):
                audit.wrap_array(module, "create_shifted_maxwellian")
        src, start = inspect.getsourcelines(original_h)
        audit.lines = {start + i: line for i, line in enumerate(src)}
    feasibility = None
    if args.feasibility_audit:
        if not args.no_trace:
            raise ValueError("Use --no-trace with --feasibility-audit")
        from num020_feasibility_audit import FeasibilityAudit
        feasibility = FeasibilityAudit(args.output)
        feasibility.install(kn1d, interp, shifted)
    projection = None
    if args.shifted_projection_experiment:
        if args.feasibility_audit or not args.no_trace:
            raise ValueError("Shifted projection requires --no-trace and no feasibility audit")
        from num020_shifted_experiment import ShiftedProjectionExperiment
        projection = ShiftedProjectionExperiment(args.output / "shifted_projection.json")
        projection.install(shifted)
    remap_projection = None
    if args.remap_projection_experiment:
        if args.feasibility_audit or not args.no_trace:
            raise ValueError("Remap projection requires --no-trace and no feasibility audit")
        from num020_shifted_experiment import RemapProjectionExperiment
        remap_projection = RemapProjectionExperiment(
            args.output / "remap_projection.json", project_small=args.remap_project_small)
        remap_projection.install(interp)
    metadata = {
        "case": args.case,
        "checkpoint": args.checkpoint, "source_root": str(source),
        "source_sha256": {name: hashlib.sha256((source / "KN1DPy" / name).read_bytes()).hexdigest()
                          for name in ("kinetic_h.py", "kinetic_h2.py", "kinetic_mesh.py",
                                       "create_shifted_maxwellian.py", "interp_fvrvxx.py")},
        "input_sha256": hashlib.sha256(input_path.read_bytes()).hexdigest(),
        "config_sha256": hashlib.sha256(
            (frozen_config_path or config_path).read_bytes()
        ).hexdigest(),
        "frozen_config_metadata": (
            str(frozen_config_path) if frozen_config_path is not None else None
        ),
        "diagnostic_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "config": config, "truncate": args.truncate, "max_gen": 100,
        "distribution_integration": args.distribution_integration,
        "compute_errors": args.compute_errors,
        "feasibility_audit": args.feasibility_audit,
        "transport_audit": args.transport_audit,
        "shifted_projection_experiment": args.shifted_projection_experiment,
        "remap_projection_experiment": args.remap_projection_experiment,
        "remap_project_small": args.remap_project_small,
        "trace": not args.no_trace,
        "thread_environment": {key: os.environ.get(key) for key in
                               ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")},
        "status": "running",
    }
    started = time.perf_counter()
    caught = []
    try:
        with (args.output / "simulation.log").open("w", encoding="utf-8") as log:
            with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                if not args.no_trace:
                    sys.settrace(audit.trace)
                try:
                    result = kn1d.kn1d(
                        **profiles(input_path), truncate=args.truncate, max_gen=100,
                        compute_errors=args.compute_errors, debrief=1, Hdebrief=1, H2debrief=1,
                        File=raw, config=config,
                        distribution_integration=args.distribution_integration,
                    )
                except Exception:
                    traceback.print_exc(file=log)
                    raise
                finally:
                    sys.settrace(None)
        for species, solver in solver_objects.items():
            mesh = solver.mesh
            state = dict(x=mesh.x, Ti=mesh.Ti, Te=mesh.Te, ne=mesh.ne, vr=mesh.vr, vx=mesh.vx,
                         Tnorm=mesh.Tnorm, vth=solver.vth)
            if species == "H":
                if solver.ion_rate_option != args.ion_rate:
                    raise ValueError(f"Unexpected ionization model: {solver.ion_rate_option}")
                if args.ion_rate == "adas":
                    rates = importlib.import_module("KN1DPy.rates.adas.adas_ionisation")
                    expected_ion = rates.scd_adas(mesh.ne, mesh.Te)
                    expected_rec = rates.acd_adas(mesh.ne, mesh.Te)
                    recombination = "adas"
                else:
                    if args.ion_rate == "amjuel":
                        ion = importlib.import_module("KN1DPy.rates.amjuel.sigmav_ion_h0")
                        expected_ion = ion.sigmav_ion_h0_amjuel(mesh.ne, mesh.Te)
                    else:
                        ion = importlib.import_module("KN1DPy.rates.janev.sigmav_ion_h0")
                        expected_ion = ion.sigmav_ion_h0(mesh.Te)
                    rec = importlib.import_module("KN1DPy.rates.janev.sigmav_rec_h1s")
                    expected_rec = rec.sigmav_rec_h1s(mesh.Te)
                    recombination = "janev"
                np.testing.assert_allclose(solver.Internal.sigv[:, 1], expected_ion, rtol=2e-14, atol=0)
                np.testing.assert_allclose(solver.Internal.sigv[:, 2], expected_rec, rtol=2e-14, atol=0)
                state["reaction_coefficients"] = solver.Internal.sigv
                metadata["verified_reaction_models"] = {
                    "ionization": solver.ion_rate_option, "recombination": recombination,
                }
            else:
                state["reaction_coefficients"] = solver.Internal.sigv
            np.savez_compressed(args.output / f"{species}_grid.npz", **state)
            errs = {name: np.asarray(value) for name, value in vars(solver.Errors).items()
                    if value is not None and np.asarray(value).dtype.kind in "fiu"}
            np.savez_compressed(args.output / f"{species}_errors.npz", **errs)
        for name in ("nH", "nH2", "GammaxH", "GammaxH2", "Sion"):
            if not np.all(np.isfinite(getattr(result, name))):
                raise ValueError(f"Nonfinite result: {name}")
        log_text = (args.output / "simulation.log").read_text(encoding="utf-8")
        deltas = [float(v) for v in re.findall(
            r"Maximum Normalized change in nH2:\s*([-+0-9.eE]+)", log_text)]
        if not deltas or deltas[-1] > args.truncate:
            raise RuntimeError(f"No converged iteration: {deltas}")
        metadata.update(status="complete", iterations=len(deltas), final_delta=deltas[-1])
    except Exception as exc:
        metadata.update(status="failed", exception=f"{type(exc).__name__}: {exc}")
        raise
    finally:
        metadata["elapsed_seconds"] = time.perf_counter() - started
        metadata["warnings"] = list(dict.fromkeys(
            f"{Path(w.filename).name}:{w.lineno}: {w.message}" for w in caught))
        (args.output / "metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
        (args.output / "audit.json").write_text(json.dumps({
            "events_in_first_observation_order": audit.events,
            "counts": audit.counts,
        }, indent=2), encoding="utf-8")
        if feasibility is not None:
            feasibility.save()
        if transport is not None:
            transport.save()
        if projection is not None:
            projection.save()
        if remap_projection is not None:
            remap_projection.save()
        kn1d.coupled_wall_particle_balance = original_wall_balance
        (args.output / "wall_particle_balance.json").write_text(
            json.dumps(wall_balance_records, indent=2),
            encoding="utf-8",
        )


if __name__ == "__main__":
    main()
