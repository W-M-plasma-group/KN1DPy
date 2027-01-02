from types import SimpleNamespace

import numpy as np
import pytest

from KN1DPy.distribution_integration import integrate_boundary_distribution_moments
from KN1DPy.kinetic_h import KineticH
from KN1DPy.kinetic_h2 import KineticH2
from KN1DPy.make_dvr_dvx import VSpace_Differentials


@pytest.mark.parametrize("solver_type, distribution_name, target_name", [
    (KineticH, "fHBC", "GammaxHBC"),
    (KineticH2, "fH2BC", "GammaxH2BC"),
])
def test_hybrid_boundary_initializers_use_one_sided_flux_normalization(
    solver_type, distribution_name, target_name,
):
    vr = np.array([0.10, 0.22, 0.41, 0.69, 1.08, 1.60, 2.30, 3.20])
    vx = np.array([-4.0, -2.3, -1.2, -0.45, 0.35, 1.10, 2.20, 3.70])
    vdiff = VSpace_Differentials(vr, vx)
    parent = np.exp(-0.4 * vr[:, None] ** 2 - ((vx[None, :] - 0.35) / 0.75) ** 2)
    target_flux = 7.5
    incoming = np.zeros_like(parent)
    incoming[:, vx > 0.0] = parent[:, vx > 0.0]
    values = {
        "mesh": SimpleNamespace(vr=vr, vx=vx),
        "vx_pos": vx > 0.0,
        "vth": 2.3,
        "vdiff": vdiff,
        "dvr_vol": vdiff.dvr_vol,
        "dvx": vdiff.dvx,
        "distribution_integration": "pchip",
        "truncate": 0.5,
        "full_fH2BC": None,
        "effective_distribution_integration": "pchip",
        distribution_name: incoming.copy(),
        target_name: target_flux,
    }
    solver = SimpleNamespace(**values)

    if solver_type is KineticH:
        solver_type._init_fhbc_input(solver)
        normalized = solver.fHBC_input
    else:
        solver_type._init_fh2bc_input(solver)
        normalized = solver.fH2BC_input
        assert solver.effective_distribution_integration == "pchip"

    moments = integrate_boundary_distribution_moments(
        normalized, np.zeros_like(normalized), vr, vx,
        ("density", "axial_flux"), vdiff=vdiff,
    )
    assert np.all(normalized[:, vx <= 0.0] == 0.0)
    assert 2.3 * moments["axial_flux"] == pytest.approx(target_flux, rel=3e-14)
