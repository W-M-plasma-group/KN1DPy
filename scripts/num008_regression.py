"""Run from the repository root: python -m scripts.num008_regression {production,legacy}.

Run production (π) first. Each invocation runs pytest in a fresh interpreter.
The legacy mode explicitly patches the private projection coefficient to 2π.
The actual snaptol assertions still run against the existing references.
"""
import argparse
from collections import Counter
from contextlib import nullcontext
from importlib import import_module
import json
import os
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest


class Evidence:
    def __init__(self):
        self.arrays = {}
        self.snapshots = {}
        self.outcomes = {}
        self.warnings = []

    def pytest_configure(self, config):
        if any(config.getoption(name) for name in ('--snaptol-update', '--snaptol-update-all')):
            raise pytest.UsageError('NUM-008 comparisons must not update reference data')

    def pytest_runtest_call(self, item):
        if item.path.name != 'test_regression.py':
            return
        args = item.funcargs
        values = np.asarray(getattr(args['results'], args['label'])).copy()
        expected = np.asarray(args['snaptolshot'].expected)
        diff = np.abs(values - expected)
        self.arrays[item.name] = values
        self.snapshots[item.name] = {
            'max_abs_vs_snapshot': float(diff.max()),
            'max_fraction_of_snapshot_budget': float(np.max(diff / (1e-3 + 1e-3 * np.abs(expected)))),
        }

    def pytest_runtest_logreport(self, report):
        if report.when == 'call' or report.failed or report.skipped:
            self.outcomes[report.nodeid] = report.outcome

    def pytest_collectreport(self, report):
        if report.failed or report.skipped:
            self.outcomes[report.nodeid] = report.outcome

    def pytest_warning_recorded(self, warning_message, nodeid):
        self.warnings.append([nodeid, warning_message.category.__name__, str(warning_message.message)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('production', 'legacy'))
    mode = parser.parse_args().mode
    output = Path('Results/num008_regression').resolve()
    output.mkdir(parents=True, exist_ok=True)
    baseline = output / 'production_arrays.npz'
    if mode == 'legacy' and not baseline.exists():
        parser.error('run production first to capture paired output arrays')
    raw = import_module('KN1DPy.interp_fvrvxx')._raw_velocity_projection
    original = raw.__kwdefaults__['overlap_factor']
    evidence = Evidence()
    coefficient = np.pi if mode == 'production' else 2*np.pi
    experiment = patch.dict(raw.__kwdefaults__, overlap_factor=coefficient)
    with experiment:
        factor = raw.__kwdefaults__['overlap_factor']
        status = pytest.main(['-q', '-rs', '--tb=line', 'tests'], plugins=[evidence])
    assert raw.__kwdefaults__['overlap_factor'] == original
    if mode == 'production':
        np.savez_compressed(baseline, **evidence.arrays)
    else:
        with np.load(baseline) as arrays:
            for key, values in evidence.arrays.items():
                ref = arrays[key]
                delta = float(np.max(np.abs(values - ref)))
                peak = float(np.max(np.abs(ref)))
                evidence.snapshots[key].update(max_abs_vs_production=delta,
                                               peak_scaled_vs_production=delta/peak if peak else (0 if not delta else None))
    rows = {k.rsplit('::', 1)[-1]: v for k, v in evidence.outcomes.items() if 'test_regression.py::' in k}
    for key, row in evidence.snapshots.items():
        row['status'] = rows[key]
    report = dict(coefficient_over_pi=float(factor / np.pi), counts=Counter(evidence.outcomes.values()),
                  other_than_pass={k:v for k,v in evidence.outcomes.items() if v != 'passed'},
                  warnings=evidence.warnings, snapshots=evidence.snapshots,
                  numpy=np.__version__, pytest=pytest.__version__, openblas_threads=os.getenv('OPENBLAS_NUM_THREADS'))
    (output / f'{mode}.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    return status


if __name__ == '__main__':
    raise SystemExit(main())
