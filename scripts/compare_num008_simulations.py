"""Run four NUM-008 coefficient pairs on unchanged example meshes (simple CX).

Run this script with the repository's .venv Python interpreter.
Pass --output NEW_DIRECTORY to repeat without overwriting any previous evidence.
Each coefficient runs in a fresh, single-threaded worker with a wall-clock limit.
--refined-control runs a separate C-Mod AMJUEL/HYDHEL sensitivity pair at H
grid_fctr=0.2 (H2 unchanged); it never replaces the guarded example pair.
"""

import argparse
from collections import Counter
from contextlib import ExitStack, redirect_stdout
import csv
import hashlib
import importlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
import tomllib
import warnings
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
THREAD_VARS = ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS',
               'BLIS_NUM_THREADS', 'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')
CASES = ('C-Mod', 'MAST-U')
MODELS = ('A_janev', 'D_amjuel_hydhel')
COEFFICIENTS = ('pi', 'legacy_2pi')
DEFAULT_OUTPUT = ROOT / 'Results' / 'num008_simulations'
SETTINGS = dict(truncate=1e-3, max_gen=100, max_iter=50, compute_errors=1,
                debrief=1, Hdebrief=1, H2debrief=1)


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False), encoding='utf-8')


def write_csv(path, rows):
    if rows:
        with path.open('w', newline='', encoding='utf-8') as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def simulate(run, case, model, coefficient, *, refined=False):
    import numpy as np
    import scipy
    from compare_atomic_hydrogen_physics import CASES as INPUTS, MODELS as RATES, _config_with_options, _load_profiles
    from summarize_num020_positivity import measure
    from KN1DPy.kn1d import KineticH, KineticH2, kn1d

    module = importlib.import_module('KN1DPy.interp_fvrvxx')
    original = module._raw_velocity_projection
    assert original.__kwdefaults__['overlap_factor'] == np.pi
    input_file, base_config = INPUTS[case]
    profiles = _load_profiles(input_file)
    config = _config_with_options(tomllib.loads(base_config.read_text()), RATES[model], True)
    if refined:
        assert (case, model) == ('C-Mod', 'D_amjuel_hydhel')
        config['kinetic_h']['grid_fctr'] = 0.2
    revision = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
    meta = dict(case=case, model=model, coefficient=coefficient, config=config, settings=SETTINGS,
                input=str(input_file.relative_to(ROOT)), input_sha256=digest(input_file),
                config_sha256=digest(base_config), remap_source_sha256=digest(Path(module.__file__)),
                checkpoint=revision, python=sys.version, numpy=np.__version__, scipy=scipy.__version__,
                thread_limits={key: os.environ[key] for key in THREAD_VARS})
    calls = 0
    solvers = {}

    def project(*args):
        nonlocal calls
        calls += 1
        if coefficient == 'legacy_2pi':
            return original(*args, overlap_factor=2*np.pi)
        return original(*args, overlap_factor=np.pi)

    def observe(method, species):
        def run_procedure(solver, *args, **kwargs):
            solvers[species] = solver
            return method(solver, *args, **kwargs)
        return run_procedure

    raw_dir = run / 'raw'
    raw_dir.mkdir()
    error = None
    with ExitStack() as stack:
        stack.enter_context(patch.object(module, '_raw_velocity_projection', project))
        for cls, name in ((KineticH, 'H'), (KineticH2, 'H2')):
            stack.enter_context(patch.object(cls, 'run_procedure', observe(cls.run_procedure, name)))
        with warnings.catch_warnings(record=True) as emitted, (run / 'solver.txt').open('w', encoding='utf-8') as log, redirect_stdout(log):
            warnings.simplefilter('always')
            start = time.perf_counter()
            try:
                kn1d(**profiles, **SETTINGS, config=config, File=raw_dir)
            except Exception as exc:
                # Only classify the specific production guard; propagate all other solver errors.
                if str(exc) != 'x mesh spacing is too large':
                    raise
                error = str(exc)
            elapsed = time.perf_counter() - start
    assert module._raw_velocity_projection is original and calls > 0
    lines = (run / 'solver.txt').read_text(encoding='utf-8').splitlines()
    history = {}
    for key, label in (('outer_delta', 'Maximum Normalized change in nH2'),
                       ('flux_error', 'Normalized Hydrogen Flux Error'),
                       ('momentum_error', 'Normalized H2 <-> H Momentum Transfer Error')):
        history[key] = [float(line.rsplit(':', 1)[1]) for line in lines if label + ':' in line]
    warning_events = [f'{Path(w.filename).name}: {w.category.__name__}: {w.message}' for w in emitted]
    warning_events.extend(line.strip() for line in lines if re.search(r'\bwarning\b', line, re.I))
    meta.update(status='guard' if error else 'complete', error=error, elapsed_seconds=elapsed,
                projection_calls=calls, iterations=len(history['outer_delta']), history=history,
                converged=bool(not error and history['outer_delta'] and history['outer_delta'][-1] <= SETTINGS['truncate']),
                warning_counts=dict(Counter(warning_events)))
    for name, solver in solvers.items():
        mesh = solver.mesh
        np.savez_compressed(run / f'{name}_grid.npz', x=mesh.x, vr=mesh.vr, vx=mesh.vx, vth=solver.vth, Tnorm=mesh.Tnorm)
        errors = {k: v for k, v in vars(solver.Errors).items() if v is not None and np.asarray(v).dtype.kind in 'fiu'}
        np.savez_compressed(run / f'{name}_errors.npz', **errors)
        if error and 'Max_dx' in errors:
            ratio = np.diff(mesh.x) / errors['Max_dx']
            meta[f'{name}_max_spacing_ratio'] = float(ratio.max())
            meta[f'{name}_violating_intervals'] = np.flatnonzero(ratio > 1).tolist()
    write_json(run / 'metadata.json', meta)
    if not error:
        signed = {}
        summary = {}
        for species in ('H', 'H2'):
            s, rows, _ = measure(run, species)
            summary[species] = s
            for key in rows[0]:
                if key not in ('run', 'species'):
                    signed[f'{species}_{key}'] = [r[key] for r in rows]
        write_json(run / 'negativity.json', summary)
        np.savez_compressed(run / 'signed_moments.npz', **signed)
    print(case, model, coefficient, meta['status'], f'{elapsed:.2f}s', flush=True)


def difference(a, b):
    import numpy as np
    if a.shape != b.shape:
        raise ValueError(f'Different shapes {a.shape} and {b.shape}')
    a, b = a.astype(float), b.astype(float)
    finite = np.isfinite(a) & np.isfinite(b)
    mismatched = int(np.sum(np.isnan(a) != np.isnan(b)) + np.sum(np.isposinf(a) != np.isposinf(b))
                     + np.sum(np.isneginf(a) != np.isneginf(b)))
    delta = float(np.max(np.abs(a[finite] - b[finite]))) if finite.any() else None
    peak = max(np.abs(a[finite]).max(), np.abs(b[finite]).max()) if finite.any() else None
    return dict(max_abs=delta, peak_scaled=delta / peak if peak else delta,
                finite_peak=peak, baseline_nonfinite=int(np.sum(~np.isfinite(a))),
                experimental_nonfinite=int(np.sum(~np.isfinite(b))), nonfinite_mismatches=mismatched)


def summarize(output, cases, models):
    import numpy as np
    pairs, fields = [], []
    for case in cases:
        for model in models:
            dirs = [output / case / model / c for c in COEFFICIENTS]
            a, b = [json.loads((p / 'metadata.json').read_text()) for p in dirs]
            for key in ('config', 'settings', 'input_sha256', 'remap_source_sha256', 'checkpoint'):
                if a[key] != b[key]:
                    raise ValueError(f'Unpaired {key}')
            files = [sorted(p.relative_to(d) for p in d.rglob('*.npz')) for d in dirs]
            if files[0] != files[1]:
                raise ValueError(f'Archive sets differ for {case} {model}')
            rows = []
            for file in files[0]:
                with np.load(dirs[0] / file) as aa, np.load(dirs[1] / file) as bb:
                    if set(aa.files) != set(bb.files):
                        raise ValueError(f'Field sets differ in {file}')
                    for key in aa.files:
                        rows.append(dict(case=case, model=model, archive=str(file), field=key,
                                         **difference(aa[key], bb[key])))
            fields.extend(rows)
            logs = [(d / 'solver.txt').read_text(encoding='utf-8').replace(str(d / 'raw'), '<output>') for d in dirs]
            history = {key: series[-1] if series else None for key, series in a['history'].items()}
            physics = {}
            if a['status'] == 'complete':
                negativity = json.loads((dirs[0] / 'negativity.json').read_text())
                for sp in ('H', 'H2'):
                    s = negativity[sp]
                    with np.load(dirs[0] / 'raw' / f'KN1D_{sp}.npz') as archive:
                        physics[sp] = dict(nx_vr_vx=[s['nx'], s['nvr'], s['nvx']],
                                           density_peak_m3=s['density_peak_m3'],
                                           flux_abs_peak_m2_s=float(np.max(np.abs(archive[f'Gammax{sp}']))),
                                           minimum_over_peak=s['minimum_over_peak'],
                                           negative_cell_fraction=s['negative_cell_fraction'],
                                           peak_density_negative_particle_weight_fraction=s['peak_density_negative_particle_weight_fraction'])
            pairs.append(dict(case=case, model=model, atomic_grid_fctr=a['config']['kinetic_h']['grid_fctr'],
                              pi_final_diagnostics=history, pi_physics=physics,
                              guard_H_dx_over_max_dx=[m.get('H_max_spacing_ratio') for m in (a, b)] if a['error'] or b['error'] else None,
                              pi_status=a['status'], legacy_status=b['status'], same_solver_log=logs[0] == logs[1],
                              pi_converged=a['converged'], legacy_converged=b['converged'],
                              pi_seconds=a['elapsed_seconds'], legacy_seconds=b['elapsed_seconds'],
                              iterations=[a['iterations'], b['iterations']], projection_calls=[a['projection_calls'], b['projection_calls']],
                              same_history=a['history'] == b['history'], same_warning_counts=a['warning_counts'] == b['warning_counts'],
                              worst_peak_scaled=max(r['peak_scaled'] for r in rows if r['peak_scaled'] is not None),
                              changed_fields=sum(r['max_abs'] not in (None, 0) or bool(r['nonfinite_mismatches']) for r in rows),
                              fields_compared=len(rows)))
    write_csv(output / 'field_differences.csv', fields)
    write_json(output / 'pairs.json', pairs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--refined-control', action='store_true')
    parser.add_argument('--worker', nargs=3, metavar=('CASE', 'MODEL', 'COEFFICIENT'), help=argparse.SUPPRESS)
    args = parser.parse_args()
    default = DEFAULT_OUTPUT.with_name('num008_simulations_refined') if args.refined_control else DEFAULT_OUTPUT
    output = (args.output or default).resolve()
    for name in THREAD_VARS:
        os.environ[name] = '1'
    if args.worker:
        simulate(output, *args.worker, refined=args.refined_control)
        return
    output.mkdir(parents=True, exist_ok=False)
    cases = ('C-Mod',) if args.refined_control else CASES
    models = ('D_amjuel_hydhel',) if args.refined_control else MODELS
    extra = ['--refined-control'] if args.refined_control else []
    for case in cases:
        for model in models:
            for c in COEFFICIENTS:
                run = output / case / model / c
                run.mkdir(parents=True)
                subprocess.run([sys.executable, str(Path(__file__).resolve()), *extra, '--output', str(run), '--worker', case, model, c],
                               cwd=run, check=True, timeout=600,
                               env={**os.environ, 'MPLCONFIGDIR': str(output / '.mplcache'), 'PYTHONDONTWRITEBYTECODE': '1'})
    summarize(output, cases, models)
    cache = output / '.mplcache'
    if cache.exists():
        shutil.rmtree(cache)


if __name__ == '__main__':
    main()
