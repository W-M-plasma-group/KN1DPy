import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from KN1DPy.distribution_integration import integrate_distribution_moments
from KN1DPy.kn1d import coupled_wall_particle_balance
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from scripts.investigate_num020_positivity import (
    capture_h2_boundary_diagnostics,
    install_wall_balance_capture,
)
CAPTURE = Path(__file__).resolve().parent / "fixtures" / "num020_velocity_grid.npz"


def test_boundary_capture_retains_parent_samples_and_fluxes(tmp_path):
    with np.load(CAPTURE) as data:
        vr = data["vr"].copy()
        vx = data["vx"].copy()
    parent = np.ones((vr.size, vx.size))
    incoming_samples = np.zeros_like(parent)
    incoming_samples[:, vx > 0] = 2.5
    scale = 3.0
    solver = SimpleNamespace(
        mesh=SimpleNamespace(vr=vr, vx=vx),
        fH2BC_input=incoming_samples,
        full_fH2BC=parent,
        boundary_normalization_scale=scale,
        GammaxH2BC=4.2e18,
        distribution_integration="pchip",
        effective_distribution_integration="pchip",
        vth=2.0,
    )

    diagnostics = capture_h2_boundary_diagnostics(solver, tmp_path)
    vdiff = VSpace_Differentials(vr, vx)
    center_expected = solver.vth * integrate_distribution_moments(
        incoming_samples,
        vr,
        vx,
        ("axial_flux",),
        vdiff=vdiff,
        method="center",
        axial_indices=np.flatnonzero(vx > 0),
    )["axial_flux"]
    pchip_expected = solver.vth * integrate_distribution_moments(
        scale * parent,
        vr,
        vx,
        ("axial_flux",),
        vdiff=vdiff,
        method="pchip",
        axial_limits=(0.0, float(vdiff.vx_right_bound[-1])),
    )["axial_flux"]

    assert diagnostics["requested_method"] == "pchip"
    assert diagnostics["effective_method"] == "pchip"
    assert diagnostics["normalization_factor"] == scale
    assert diagnostics["prescribed_physical_incoming_flux"] == solver.GammaxH2BC
    assert diagnostics["center_incoming_flux"] == center_expected
    assert diagnostics["pchip_incoming_flux"] == pchip_expected
    saved = np.load(tmp_path / "boundary_diagnostics.npz")
    np.testing.assert_array_equal(saved["smooth_parent"], parent)
    np.testing.assert_array_equal(saved["normalized_smooth_parent"], scale * parent)
    np.testing.assert_array_equal(saved["incoming_transport_samples"], incoming_samples)
    assert json.loads(
        (tmp_path / "boundary_diagnostics.json").read_text(encoding="utf-8")
    ) == diagnostics


def test_wall_balance_capture_records_production_helper_result():
    module = SimpleNamespace(coupled_wall_particle_balance=coupled_wall_particle_balance)
    records, original = install_wall_balance_capture(module)
    result = module.coupled_wall_particle_balance(100, 30, 140, 100, 0, 100)

    assert original is coupled_wall_particle_balance
    assert records == [result]
    assert records[0]["molecular_net_flux"] == 70.0
    assert records[0]["prescribed_molecular_incoming_flux"] == 100.0
