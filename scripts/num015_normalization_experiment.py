"""Reproduce the two velocity-normalization conventions studied for NUM-015."""

import ast
import hashlib
from pathlib import Path
import subprocess

import numpy as np

import KN1DPy.kinetic_mesh as mesh_module
from KN1DPy.utils import reverse


ROOT = Path(__file__).resolve().parents[1]
LEGACY_COMMIT = "938bbc0dd5ddc266ded82db8be0689e56bfa87ca"


def legacy_method():
    source = subprocess.run(
        ["git", "show", f"{LEGACY_COMMIT}:KN1DPy/kinetic_mesh.py"],
        cwd=ROOT, check=True, capture_output=True, text=True,
    ).stdout
    tree = ast.parse(source)
    cls = next(node for node in tree.body if isinstance(node, ast.ClassDef)
               and node.name == "KineticMesh")
    method = next(node for node in cls.body if isinstance(node, ast.FunctionDef)
                  and node.name == "create_vr_vx_mesh")
    namespace = dict(vars(mesh_module))
    exec(compile(ast.Module(body=[method], type_ignores=[]),
                 f"{LEGACY_COMMIT}:kinetic_mesh.py", "exec"), namespace)
    return namespace["create_vr_vx_mesh"], hashlib.sha256(source.encode()).hexdigest()


def profile_only_method(self, nv, Ti, E0=None, Tmax=0.0):
    """Apply the studied profile-only Tnorm with unchanged E0 grading."""
    if E0 is None:
        E0 = np.array([0.0])

    Ti_profile = np.array(Ti)
    Ti_for_grid = np.concatenate([Ti_profile, E0[E0 > 0]])
    if Tmax > 0:
        Ti_profile = Ti_profile[Ti_profile < Tmax]
        Ti_for_grid = Ti_for_grid[Ti_for_grid < Tmax]

    maxTi = Ti_for_grid.max()
    minTi = Ti_for_grid.min()
    Tnorm = np.nanmean(Ti_profile)
    vmax = 3.5
    if (maxTi - minTi) <= (0.1 * maxTi):
        v = (np.arange(nv + 1) * vmax) / nv
    else:
        g = 2 * nv * np.sqrt(minTi / maxTi) / (1 - np.sqrt(minTi / maxTi))
        b = vmax / (nv * (nv + g))
        v = (g * b) * np.arange(nv + 1) + b * (np.arange(nv + 1) ** 2)

    for energy in E0:
        if energy > 0.0:
            v0 = np.sqrt(energy / Tnorm)
            ii = np.argwhere(v > v0).T[0]
            if np.size(ii) > 0:
                v = np.concatenate([v[0:ii[0]], [v0], v[ii[0]:]])
            else:
                v = np.concatenate([v, [v0]])
    vr = v[1:]
    vx = np.concatenate([-reverse(vr), vr])
    return vx, vr, Tnorm
