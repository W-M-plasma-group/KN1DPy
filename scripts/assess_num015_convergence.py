"""Compare C-Mod velocity resolutions using legacy and profile-only Tnorm.

Run from the repository root with .venv's Python. Both studied mesh methods
are selected only inside the comparison process.
Outputs are written to a new directory under Results.
"""

import argparse
from contextlib import redirect_stdout
import copy
import hashlib
import importlib
import json
import os
from pathlib import Path
import time
import tomllib
import traceback
import warnings

import numpy as np

from compare_num015_thermal_normalization import (
    CASES,
    CONVERGENCE_PATTERN,
    MAX_GENERATIONS,
    TRUNCATE,
    _jsonable,
    _read_profiles,
    _state_arrays,
)
from num015_normalization_experiment import LEGACY_COMMIT, legacy_method, profile_only_method
from KN1DPy.kinetic_mesh import KineticMesh
from KN1DPy.rates.amjuel.sigmav_ion_h0 import sigmav_ion_h0_amjuel
from KN1DPy.rates.janev.sigmav_rec_h1s import sigmav_rec_h1s
from KN1DPy.utils import interp_1d


ROOT = Path(__file__).resolve().parents[1]
KN1D = importlib.import_module("KN1DPy.kn1d")


def run(convention, nv, output, fixed_spatial_reference=None, truncate=TRUNCATE):
    run_dir = output / f"{convention}_h2nv{nv}"
    run_dir.mkdir(parents=True, exist_ok=False)
    raw = run_dir / "raw"
    raw.mkdir()
    input_path, config_path = CASES["C-Mod"]
    config = copy.deepcopy(tomllib.loads(config_path.read_text(encoding="utf-8")))
    config["kinetic_h"]["ion_rate"] = "amjuel"
    config["kinetic_h"]["recomb_rate"] = "janev"
    config["kinetic_h2"]["mesh_size"] = nv
    profiles = _read_profiles(input_path)
    legacy, legacy_hash = legacy_method()
    original_method = KineticMesh.create_vr_vx_mesh
    original_init = KineticMesh.__init__
    original_h, original_h2 = KN1D.KineticH, KN1D.KineticH2
    audited = {}

    def fixed_spatial_init(self, mesh_type, mu, x, Ti, Te, n, PipeDia,
                           jh=None, E0=None, nv=10, fctr=0.3, ion_rate="adas"):
        original_init(self, mesh_type, mu, x, Ti, Te, n, PipeDia,
                      jh=jh, E0=E0, nv=nv, fctr=fctr, ion_rate=ion_rate)
        name = "atomic_H" if mesh_type == "h" else "molecular_H2"
        with np.load(fixed_spatial_reference / f"{name}_state.npz") as reference:
            self.x = reference["x"].copy()
            self.Ti = reference["Ti_eV"].copy()
            self.Te = reference["Te_eV"].copy()
            self.ne = reference["ne_m3"].copy()
        self.PipeDia = interp_1d(x, PipeDia, self.x, fill_value="extrapolate")
        self.vx, self.vr, self.Tnorm = self.create_vr_vx_mesh(nv, self.Ti, E0=E0)

    class AuditedH(original_h):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            audited["atomic_H"] = self

    class AuditedH2(original_h2):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            audited["molecular_H2"] = self

    metadata = {
        "convention": convention, "h2_mesh_size": nv, "config": config,
        "input_file": str(input_path), "input_sha256": hashlib.sha256(input_path.read_bytes()).hexdigest(),
        "config_file": str(config_path), "legacy_commit": LEGACY_COMMIT,
        "legacy_mesh_source_sha256": legacy_hash,
        "experiment_source_sha256": hashlib.sha256(
            (ROOT / "scripts" / "num015_normalization_experiment.py").read_bytes()).hexdigest(),
        "worktree_mesh_source_sha256": hashlib.sha256(
            (ROOT / "KN1DPy" / "kinetic_mesh.py").read_bytes()).hexdigest(),
        "truncate": truncate, "max_generations": MAX_GENERATIONS,
        "fixed_spatial_reference": (
            str(fixed_spatial_reference.resolve()) if fixed_spatial_reference else None),
        "detailed_diagnostics": {"compute_errors": 1, "debrief": 1,
                                 "Hdebrief": 1, "H2debrief": 1},
        "thread_environment": {key: os.environ.get(key) for key in
                               ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")},
        "status": "running",
    }
    start = time.perf_counter()
    caught = []
    try:
        KineticMesh.create_vr_vx_mesh = legacy if convention == "legacy" else profile_only_method
        if fixed_spatial_reference:
            KineticMesh.__init__ = fixed_spatial_init
        KN1D.KineticH, KN1D.KineticH2 = AuditedH, AuditedH2
        with (run_dir / "simulation.log").open("w", encoding="utf-8") as log:
            with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                try:
                    result = KN1D.kn1d(
                        **profiles, truncate=truncate, max_gen=MAX_GENERATIONS,
                        compute_errors=1, debrief=1, Hdebrief=1, H2debrief=1,
                        File=raw, config=config,
                    )
                except Exception:
                    traceback.print_exc(file=log)
                    raise
        for species, solver in audited.items():
            state = _state_arrays(solver, species)
            if species == "atomic_H":
                if solver.ion_rate_option != "amjuel" or solver.recomb_rate_option != "janev":
                    raise ValueError("Unexpected atomic reaction-model selection")
                np.testing.assert_allclose(
                    state["ionization_normalized_frequency"],
                    state["ne_m3"] * sigmav_ion_h0_amjuel(state["ne_m3"], state["Te_eV"])
                    / state["vth_m_s"], rtol=2e-14, atol=0,
                )
                np.testing.assert_allclose(
                    state["recombination_normalized_frequency"],
                    state["ne_m3"] * sigmav_rec_h1s(state["Te_eV"]) / state["vth_m_s"],
                    rtol=2e-14, atol=0,
                )
            np.savez_compressed(run_dir / f"{species}_state.npz", **state)
            errors = {name: np.asarray(value) for name, value in vars(solver.Errors).items()
                      if value is not None and np.asarray(value).dtype.kind in "fiu"}
            np.savez_compressed(run_dir / f"{species}_errors.npz", **errors)
        if set(audited) != {"atomic_H", "molecular_H2"}:
            raise RuntimeError("Both kinetic solvers must be captured")
        for name in ("xH", "nH", "GammaxH", "Sion", "xH2", "nH2", "GammaxH2"):
            if not np.all(np.isfinite(getattr(result, name))):
                raise ValueError(f"Nonfinite result: {name}")
        log_text = (run_dir / "simulation.log").read_text(encoding="utf-8")
        deltas = [float(m.group(1)) for m in CONVERGENCE_PATTERN.finditer(log_text)]
        if not deltas or not np.isfinite(deltas[-1]) or deltas[-1] > truncate:
            raise RuntimeError(f"Nonconverged nH2 iterations: {deltas}")
        metadata.update(status="complete", iterations=len(deltas), final_delta=deltas[-1])
    except Exception as exc:
        metadata.update(status="failed", exception=f"{type(exc).__name__}: {exc}")
        raise
    finally:
        KineticMesh.create_vr_vx_mesh = original_method
        KineticMesh.__init__ = original_init
        KN1D.KineticH, KN1D.KineticH2 = original_h, original_h2
        metadata["elapsed_seconds"] = time.perf_counter() - start
        metadata["warnings"] = list(dict.fromkeys(
            f"{Path(w.filename).name}:{w.lineno}: {w.message}" for w in caught))
        (run_dir / "metadata.json").write_text(
            json.dumps(_jsonable(metadata), indent=2), encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--convention", choices=("legacy", "profile"), required=True)
    parser.add_argument("--h2-nv", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--fixed-spatial-reference", type=Path)
    parser.add_argument("--truncate", type=float, default=TRUNCATE)
    args = parser.parse_args()
    if not 0 < args.truncate < 1:
        parser.error("--truncate must lie between 0 and 1")
    run(args.convention, args.h2_nv, args.output.resolve(),
        args.fixed_spatial_reference, args.truncate)
