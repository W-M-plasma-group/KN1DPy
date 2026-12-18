"""NUM-008 compensation and full-path experiments, using the existing .venv.

Run from repository root: python scripts/num008_compensation_paths.py
The production π path and explicit legacy 2π path exist only in a worker.
The parent enforces a wall-clock timeout independently of the solver/retry loop.
NUM-020 replay inputs: original FeasibilityAudit captures in baseline_v3.
"""
import argparse
import csv
from collections import Counter
from hashlib import sha256
import importlib
import inspect
import json
import multiprocessing as mp
from pathlib import Path
import platform
import subprocess
import sys
import time
from types import SimpleNamespace
from unittest.mock import patch
import warnings

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
remap = importlib.import_module('KN1DPy.interp_fvrvxx')
from KN1DPy.common import constants as K
from KN1DPy.make_dvr_dvx import VSpace_Differentials as VD
from scripts.num020_certified_projection import exact, exact_hull

CAPTURES = ROOT / 'Results' / 'num020_grid_feasibility' / 'baseline_v3'
SCALES = [1., .5, 2., 1.e-8, 1.e8]
CASES = ['noop', 'noop_edge', 'genuine', 'limiter', 'cutoff_tie', 'allow_negative', 'lower_near',
         'upper_near', 'infeasible', 'long_retry', 'fHM_feasible', 'fH2A_infeasible',
         'fSHA_infeasible', 'shifted_kinetic_h2_py__compute_mh_values_feasible']
PATHS = ['identity', 'resolution', 'partial', 'zero_planes', 'all_zero', 'small_volume',
         'no_radial_centers', 'captured_fH2A', 'captured_fSHA']


def axes(n, limit):
    return ((np.arange(n) + .5) * limit / n,
            (np.arange(2*n) - n + .5) * limit / n)


def samples(case):
    if case.startswith(('fH', 'fS', 'shifted')):
        path = CAPTURES / ('feasibility_' + case + '.npz')
        with np.load(path) as z:
            return (z['vr'], z['vx'], z['before'], float(z['nb']), float(z['vth']),
                    float(z['target_vx']), float(z['target_energy']), case.startswith('shifted'))
    vr, vx = axes(4, 6.)
    vd = VD(vr, vx)
    if case == 'long_retry':
        # A deterministic sparse distribution and an independently constructed
        # positive convex combination of destination nodes (hence feasible).
        rng = np.random.default_rng(2839)
        for _ in range(42):
            f = np.exp(rng.uniform(-9, 0, (4, 8)))
            f[rng.random(f.shape) < .6] = 0.
            witness = rng.random(f.shape)**16
        witness /= witness.sum()
        return (vr, vx, f, np.sum(f*vd.volume), 1., (witness*vx).sum(),
                (witness*vd.vmag_squared).sum(), False)
    f = np.exp(-vr[:, None]**2 - (vx - .14)**2)
    if case == 'genuine':
        f = np.exp(-.12 * (vr[:, None]**2 + (vx-.35)**2))
    if case == 'allow_negative':
        f[1:] = 0.
    if case == 'cutoff_tie':
        weights = np.arange(1., 33.).reshape(4, 8) / 32.
        weights[0, :3] = [0., 1.e-6, np.nextafter(1.e-6, 0.)]
        f = weights / vd.volume
    n = np.sum(vd.dvr_vol * (f @ vd.dvx))
    u = np.sum(f*vd.volume*vx)/n
    e = np.sum(f*vd.volume*vd.vmag_squared)/n
    if case == 'noop':
        u = np.nextafter(u, np.inf)
    elif case == 'noop_edge':
        # One representable step inside the c=1 upper no-op bound.
        gamma0 = (f.size + 4)*np.finfo(float).eps
        tolerance = gamma0/(1-gamma0)*np.abs(vd.dvr_vol[:,None]*f*(vx*vd.dvx)).sum()/n
        current = np.sum(vd.dvr_vol*(f@(vx*vd.dvx)))/n
        u = np.nextafter(current+tolerance, -np.inf)
    elif case in ('lower_near', 'upper_near', 'infeasible'):
        u = .125
        lo, hi = exact_hull(vr, vx, u)
        e = {'lower_near': float(lo) + 1.e-12, 'upper_near': float(hi) - 1.e-12,
             'infeasible': float(lo) - .25}[case]
    elif case == 'limiter':
        u += 1.
        e += 1.
    else:
        u += .03
        e -= .1
    return vr, vx, f, float(n), 1., float(u), float(e), False


def inputs(case):
    if case.startswith('captured_'):
        with np.load(CAPTURES / ('first_' + case.split('_')[1] + '_source.npz')) as z:
            def mesh(suffix):
                return SimpleNamespace(**{k:z[k+suffix] for k in ['vr', 'vx', 'x', 'Tnorm']})
            return z['f'], mesh(''), mesh('_destination')
    x = np.array([0., .5, 1.])
    vr, vx = axes(4, .12 if case == 'small_volume' else 4.)
    a = SimpleNamespace(vr=vr, vx=vx, x=x, Tnorm=1.)
    r, v = (axes(6, 4.) if case == 'resolution' else
            axes(3, 3.) if case == 'partial' else (vr, vx))
    if case == 'no_radial_centers':
        r = np.array([4., 5.])
    xb = x.copy() if case in ('zero_planes', 'all_zero', 'small_volume') else np.array([-.1, 0., .3, .8, 1., 1.1])
    b = SimpleNamespace(vr=r, vx=v, x=xb, Tnorm=1.)
    f = np.exp(-.28 * (vr[:, None]**2 + (vx-.3)**2))[:, :, None] * (1 + x)
    if case == 'small_volume':
        f[:] = 1.
    elif case == 'zero_planes':
        f[:, :, 1] = 0.
    elif case == 'all_zero':
        f[:] = 0.
    return f, a, b


def totals(f, vr, vx, vth=1., mass=1.):
    vol = VD(vr, vx).volume
    p = f * vol[(...,) + (None,)*(f.ndim-2)]
    v = vx[None, :] * vth
    e = .5 * mass * vth**2 * (vr[:, None]**2 + vx**2)
    if f.ndim == 3:
        v, e = v[..., None], e[..., None]
    data = {}
    for name, weighted in [('density', p), ('momentum', p*v*mass), ('energy', p*e)]:
        denom = np.abs(weighted).sum(axis=(0, 1))
        contribution = np.where(p < 0, weighted, 0.).sum(axis=(0, 1))
        data[name] = weighted.sum(axis=(0, 1))
        data['signed_' + name + '_from_negative_cells'] = contribution
        data[name + '_absolute_negative_fraction'] = np.divide(
            np.where(p < 0, np.abs(weighted), 0.).sum(axis=(0, 1)), denom,
            out=np.zeros_like(denom), where=denom != 0)
    return dict(data, negative_cells=(f < 0).sum(axis=(0, 1)), minimum=f.min(axis=(0, 1)))


def residuals(f, vr, vx, nb, vth, u, e):
    # Normalized residuals use the caller's fixed nb, not the output density.
    p = f * VD(vr, vx).volume / nb
    q = vr[:, None]**2 + vx**2
    return dict(density_over_nb_minus_1=p.sum()-1.,
                mean_vx_over_vth_residual=(p*vx).sum()-u/vth,
                mean_v2_over_vth2_residual=(p*q).sum()-e/vth**2,
                actual_mean_vx_over_vth_residual=(p*vx).sum()/p.sum()-u/vth,
                actual_mean_v2_over_vth2_residual=(p*q).sum()/p.sum()-e/vth**2,
                negative_cells=(p < 0).sum(), minimum_weight=p.min(),
                negative_density_over_nb=-np.minimum(p, 0.).sum())


def lines(fn, anchors):
    text, start = inspect.getsourcelines(fn)
    numbers = {}
    for anchor in anchors:
        matches = [start+i for i, line in enumerate(text) if line.strip() == anchor]
        if len(matches) != 1:
            raise ValueError(f'Observer anchor not unique: {anchor!r}')
        numbers[matches[0]] = anchor
    return numbers


def experiment(kind, case, scale, report):
    stages, info = {}, {}
    fn = remap.compensate_distribution
    count = 0
    retries = 0
    branches = Counter()
    plane_calls = Counter()
    history = []
    min_s = 1.
    if kind == 'compensation':
        vr, vx, f0, n, vth, u, e, assume_pos = samples(case)
        f, nb = scale*f0, scale*n
        vd = VD(vr, vx)
        hull = exact_hull(vr, vx, u/vth)
        if hull is not None:
            gap = [exact(e/vth**2)-hull[0], hull[1]-exact(e/vth**2)]
            info.update(lower_gap=float(gap[0]), upper_gap=float(gap[1]),
                        nonnegative_feasible=min(gap) >= 0)
        else:
            info['nonnegative_feasible'] = False
        info.update(target_u=u/vth, target_e=e/vth**2, nb=nb, assume_pos=assume_pos,
                    input=residuals(f, vr, vx, nb, vth, u, e))
    else:
        fa, a, b = inputs(case)
        vr, vx = b.vr, b.vx
        mu = 2 if case.startswith('captured_') else 1
        mass = mu*K.H_MASS * (2 if case == 'captured_fH2A' else 1)
        vth_si = np.sqrt(2*K.Q*b.Tnorm/(mu*K.H_MASS))
        info.update(mass_kg=mass, destination_vth_m_s=vth_si, guards=[], boundary_probes=[],
                    energy_and_momentum_are_source_rates=(case == 'captured_fSHA'),
                    source=totals(fa, a.vr, a.vx, np.sqrt(2*K.Q*a.Tnorm/(mu*K.H_MASS)), mass))
    info['calls_by_plane'] = plane_calls
    info['branch_counts'] = branches
    info['first_steps'] = history
    comp_code = fn.__code__
    remap_code = remap.interp_fvrvxx.__code__
    raw_code = remap._raw_velocity_projection.__code__
    bounds_code = remap._test_bounds.__code__
    anchors = lines(remap.interp_fvrvxx, ['if target_energy[k] is None:',
                      'if do_warn is not None:',
                      'status, scale = _density_rescale_decision(fb[:, :, k], vdiff_b, tot_b[k])'])

    def comp_return(frame, event, arg):
        nonlocal count, retries, min_s
        if event != 'return' or arg is None:
            return comp_return
        z = frame.f_locals
        out, s = arg
        count += 1
        retries += int(s < 1)
        min_s = min(min_s, s)
        k = frame.f_back.f_locals['k'] if kind == 'path' else 0
        plane_calls[str(k)] += 1
        noop = 'weighted_dist' not in z
        clipped = len(z['ii'][0]) if 'ii' in z else 0
        branch = ('noop' if noop else 'allow_negative' if z['allow_neg'] else
                  'assume_positive' if z['assume_pos'] else 'limited' if s < 1 else 'full')
        branches[branch] += 1
        branches['clipped_cells_total'] += clipped
        if count <= 8 or (count & (count-1)) == 0 or s >= 1:
            detail = dict(call=count, k=k, s=s, branch=branch, clipped=clipped,
                          vx_noop_tolerance=z['vx_tolerance'], energy_noop_tolerance=z['energy_tolerance'],
                          **residuals(out, vr, vx, z['nb'], z['vth'], z['target_vx'], z['target_energy']))
            if not noop:
                detail.update(direction=[z['ia'], z['ib']], sign_pair_accepted=z['do_break'])
            if count == 1 and kind == 'compensation' and case.startswith(('fH', 'fS', 'shifted')):
                with np.load(CAPTURES / ('feasibility_' + case + '.npz')) as zsample:
                    info['first_step_vs_historical_after'] = difference(out/scale, zsample['after'])
            if len(history) < 20:
                history.append(detail)
            info.update(calls=count, limited_steps=retries, min_s=min_s, last_step=detail)
            if count == 1 or count & (count-1) == 0:
                checkpoint = out.copy() if kind == 'compensation' and count in (1, 128) else None
                report(('progress', (info, count, checkpoint)))
        return comp_return

    def remap_line(frame, event, arg):
        if event != 'line' or frame.f_lineno not in anchors:
            return remap_line
        z = frame.f_locals
        label = anchors[frame.f_lineno]
        if label.startswith('if target_energy') and 'spatial' not in stages:
            stages['spatial'] = z['fb'].copy()
            info['targets'] = [z['target_vx'].copy(), z['target_energy'].copy()]
        elif label.startswith('if do_warn'):
            stages['before_boundary_and_rescale'] = z['fb'].copy()
        elif label.startswith('status, scale ='):
            k = z['k']
            tot = float(np.sum(z['vdiff_b'].dvr_vol * (z['fb'][:, :, k] @ z['vdiff_b'].dvx)))
            status, scale = remap._density_rescale_decision(
                z['fb'][:, :, k], z['vdiff_b'], z['tot_b'][k])
            info['guards'].append(dict(k=k, tot=tot, minimum_positive='',
                                       rescale=status == 'rescale',
                                       target=z['tot_b'][k], status=status, scale=scale))
        return remap_line

    def trace(frame, event, arg):
        if event == 'call':
            if frame.f_code is comp_code:
                frame.f_trace_lines = False
                return comp_return
            if frame.f_code is remap_code:
                return remap_line
            if frame.f_code is bounds_code:
                frame.f_trace_lines = False
                def boundary_return(fr, ev, result):
                    if ev == 'return':
                        z = fr.f_locals
                        bound = z['test_bound']
                        probe = dict(axis=z['var_name'], start=bound.start, end=bound.end,
                                     axis_length=z['var_len'], threshold=z['do_warn']*z['big'])
                        if 'min_slice' in z:
                            probe.update(min_side_peak=z['min_slice'].max(), max_side_peak=z['max_slice'].max())
                        info['boundary_probes'].append(probe)
                return boundary_return
            if frame.f_code is raw_code:
                frame.f_trace_lines = False
                def raw_return(fr, ev, result):
                    if ev == 'return' and result is not None:
                        stages['raw'] = result.reshape((len(vr), len(vx), len(a.x)), order='F').copy()
                return raw_return
        return None

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        try:
            sys.settrace(trace)
            if kind == 'path':
                original = remap._raw_velocity_projection
                def legacy_raw(*args):
                    return original(*args, overlap_factor=2*np.pi)
                def pi_raw(*args):
                    return original(*args, overlap_factor=np.pi)
                with patch.object(remap, '_raw_velocity_projection', legacy_raw if scale == 2 else pi_raw):
                    if case == 'no_radial_centers':
                        remap._raw_velocity_projection(fa, a, b)
                        try:
                            remap.interp_fvrvxx(fa, a, b, do_warn=.01)
                        except Exception as err:
                            if str(err) != 'No values of Vrb are within range of Vra':
                                raise
                            info['preflight_rejection'] = str(err)
                        else:
                            raise AssertionError('Expected center-range preflight rejection')
                    else:
                        stages['final'] = remap.interp_fvrvxx(fa, a, b, do_warn=.01)
            else:
                while True:
                    f, s = fn(f, vd, vr, vx, vth, u, e, nb=nb, assume_pos=assume_pos)
                    if 'first' not in stages:
                        stages['first'] = f.copy()
                    if s >= 1:
                        break
                stages['final'] = f
        finally:
            sys.settrace(None)
        info['warnings'] = [f'{w.category.__name__}: {w.message}' for w in caught]
    info.update(calls=count, limited_steps=retries, min_s=min_s)
    if kind == 'path':
        info['stage_moments'] = {tag:totals(arr, vr, vx, vth_si, mass) for tag, arr in stages.items()}
    return info, stages


def worker(conn, capture_dir):
    global CAPTURES
    CAPTURES = capture_dir
    conn.send(('ready', None))
    while True:
        try:
            task = conn.recv()
        except EOFError:
            return
        try:
            conn.send(('result', experiment(*task, conn.send)))
        except Exception as err:
            conn.send(('error', f'{type(err).__name__}: {err}'))


def difference(a, b):
    delta = float(np.max(np.abs(a-b)))
    peak = float(np.max(np.abs(b)))
    return dict(max_abs=delta, peak_scaled=delta/peak if peak else (0. if not delta else None))


def plain(x):
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, np.generic):
        return x.item()
    raise TypeError(type(x))


def write_summary(path, data):
    rows = []
    for kind in ('compensation', 'path'):
        for case, runs in data[kind].items():
            for run in runs:
                info = run.get('progress_lower_bound', run)
                row = dict(kind=kind, case=case, c_or_pi=run.get('scale_or_pi_multiple'),
                           status=run['status'], missing_file=run.get('required_capture'),
                           calls_or_lower_bound=info.get('calls'), limited_steps=info.get('limited_steps'),
                           min_limiter=info.get('min_s'), feasible=info.get('nonnegative_feasible'),
                           energy_minus_lower_hull=info.get('lower_gap'), upper_hull_minus_energy=info.get('upper_gap'),
                           wall_s=run.get('wall_s'))
                if kind == 'compensation':
                    step = info.get('last_step', {})
                    for key in ('density_over_nb_minus_1', 'actual_mean_vx_over_vth_residual',
                                'actual_mean_v2_over_vth2_residual', 'negative_density_over_nb'):
                        row[key] = step.get(key)
                    for tag, d in run.get('vs_unit', {}).items():
                        row[tag+'_scaled_max_abs'] = d['max_abs']
                        row[tag+'_scaled_over_peak'] = d['peak_scaled']
                else:
                    for tag, d in run.get('vs_unit', {}).items():
                        row[tag+'_over_pi_peak'] = d['as_returned']['peak_scaled']
                        row[tag+'_half_over_pi_peak'] = d['half']['peak_scaled']
                    for tag in ('density', 'momentum', 'energy', 'density_absolute_negative_fraction'):
                        d = run.get('final_moment_differences', {}).get(tag, {})
                        row['final_'+tag+'_max_abs'] = d.get('max_abs')
                    row['warning_count'] = len(info.get('warnings', []))
                    row['rescaled_planes'] = sum(g['rescale'] for g in info.get('guards', []))
                rows.append(row)
    with path.open('w', newline='', encoding='utf-8') as file:
        writer = csv.DictWriter(file, fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT/'Results'/'num008_overlap'/'compensation_paths.json')
    parser.add_argument('--timeout', type=float, default=2.)
    parser.add_argument('--capture-dir', type=Path, default=CAPTURES)
    parser.add_argument('--smoke', action='store_true',
                        help='Run only identity/path at scale 1 for rescale-anchor smoke verification')
    args = parser.parse_args()
    data = dict(command='python scripts/num008_compensation_paths.py', timeout_s=args.timeout,
                python=platform.python_version(), numpy=np.__version__,
                head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
                path_moment_units='Synthetic H; captured C-Mod mu=2, fH2A molecular D2, fSHA atomic D source per second. vth=sqrt(2 Q Tnorm/(mu H_MASS)) m/s, density m^-3, momentum kg/(m^2 s), energy J/m^3. Source rates carry one additional s^-1.',
                source_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in
                               [Path(__file__), Path(inspect.getfile(remap)), Path(inspect.getfile(remap.compensate_distribution))]},
                retry_definition='limited_steps counts returns s<1; remap retries per plane; s>=1 is a stop condition, not a moment or positivity certificate. Timeout progress is a lower bound, never proof of infeasibility.',
                comparisons='Compensation divides outputs by c before subtracting c=1. Path compares legacy 2pi vs production pi, full amplitudes and legacy/2 before rescale. Negative fractions use absolute integral denominator.',
                capture_hashes={}, compensation={}, path={})
    ctx = mp.get_context('spawn')
    proc = conn = None
    def stop():
        if proc is not None:
            if proc.is_alive():
                proc.terminate()
            proc.join(10)
            conn.close()
    errors = []
    try:
        experiment_loops = ([('path', ['identity'], [1.])] if args.smoke else
                            [('compensation', CASES, SCALES), ('path', PATHS, [1.,2.])])
        for kind, cases, factors in experiment_loops:
            for case in cases:
                base, checkpoints = {}, {}
                rows = data[kind][case] = []
                filename = None
                if kind == 'compensation' and case.startswith(('fH','fS','shifted')):
                    filename = 'feasibility_' + case + '.npz'
                elif case.startswith('captured_'):
                    filename = 'first_' + case.split('_')[1] + '_source.npz'
                if filename is not None:
                    capture = args.capture_dir / filename
                    if not capture.is_file():
                        rows.append(dict(status='input_unavailable', required_capture=filename))
                        print(kind, case, 'missing optional capture:', filename, flush=True)
                        continue
                    data['capture_hashes'][filename] = sha256(capture.read_bytes()).hexdigest()
                for scale in factors:
                    if proc is None:
                        conn, child = ctx.Pipe()
                        proc = ctx.Process(target=worker, args=(child, args.capture_dir))
                        proc.start()
                        child.close()
                        if not conn.poll(90) or conn.recv()[0] != 'ready':
                            raise RuntimeError('Worker startup failed')
                    start = time.monotonic()
                    conn.send((kind, case, scale))
                    row = dict(scale_or_pi_multiple=scale)
                    rows.append(row)
                    while True:
                        left = args.timeout - (time.monotonic()-start)
                        if left <= 0 or not conn.poll(left):
                            row['status'] = 'external_timeout'
                            stop()
                            proc = None
                            break
                        tag, value = conn.recv()
                        if tag == 'progress':
                            row['progress_lower_bound'], step, snapshot = value
                            if snapshot is not None:
                                if scale == 1:
                                    checkpoints[step] = snapshot
                                elif step in checkpoints:
                                    row.setdefault('checkpoint_differences', {})[step] = difference(
                                        snapshot/scale, checkpoints[step])
                            continue
                        if tag == 'error':
                            row.update(status='error', message=value)
                            errors.append((case, scale, value))
                            break
                        info, stages = value
                        row.pop('progress_lower_bound', None)
                        row.update(status='center_preflight_rejected' if 'preflight_rejection' in info else 'returned', **info)
                        if scale == 1:
                            base = stages
                        elif base:
                            comparisons = row['vs_unit'] = {}
                            for name, arr in stages.items():
                                if kind == 'compensation':
                                    comparisons[name] = difference(arr/scale, base[name])
                                else:
                                    comparisons[name] = dict(as_returned=difference(arr, base[name]),
                                                             half=difference(arr/2., base[name]))
                            if kind == 'path' and 'final' in stages:
                                row['final_moment_differences'] = {
                                    key:difference(val, rows[0]['stage_moments']['final'][key])
                                    for key,val in info['stage_moments']['final'].items()}
                        break
                    row['wall_s'] = time.monotonic()-start
                print(kind, case, [(row['status'], row.get('calls')) for row in rows], flush=True)
    finally:
        stop()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(data, indent=1, default=plain, allow_nan=False)+'\n', encoding='utf-8')
    write_summary(args.output.with_suffix('.csv'), data)
    if errors:
        raise RuntimeError(errors)


if __name__ == '__main__':
    main()
