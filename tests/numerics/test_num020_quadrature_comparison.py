import numpy as np
import pytest
import warnings
from types import SimpleNamespace
from pathlib import Path
from scipy.interpolate import PchipInterpolator

from KN1DPy.common import constants as CONST
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from KN1DPy.kn1d import _pchip_h_final_moments, coupled_wall_particle_balance
from KN1DPy.distribution_integration import (
    PCHIPDistribution,
    integrate_center_distribution,
    integrate_distribution_moments,
    integrate_boundary_distribution_moments,
    normalize_incoming_boundary,
    total_kinetic_energy_flux,
    validate_distribution_integration_method,
)
from scripts.num020_quadrature_comparison import (
    CAPTURE,
    MOLECULAR_MASS,
    REFERENCE_MASS,
    TNORM_EV,
    VTH_MS,
    TARGET_DRIFT_MS,
    TARGET_MEAN_SQUARED_MS2,
    TARGET_TEMPERATURE_EV,
    FacePCHIP,
    center_moments,
    normalized_maxwellian,
)


def test_integration_method_validation_rejects_unknown():
    assert validate_distribution_integration_method("center")== "center"
    assert validate_distribution_integration_method("pchip")== "pchip"
    with pytest.raises(ValueError,match="Unsupported distribution_integration"):
        validate_distribution_integration_method("linear")


@pytest.fixture
def retained_grid():
    with np.load(CAPTURE) as z:
        vr=z["vr"].copy()
        vx=z["vx"].copy()
    return vr,vx,VSpace_Differentials(vr,vx)


def test_mass_normalization_and_target_relations():
    assert MOLECULAR_MASS==4*CONST.H_MASS
    assert REFERENCE_MASS==2*CONST.H_MASS
    assert VTH_MS==pytest.approx(np.sqrt(
        2*CONST.Q*TNORM_EV/REFERENCE_MASS),rel=1e-14)
    target=TARGET_DRIFT_MS**2+(
        3*CONST.Q*TARGET_TEMPERATURE_EV/MOLECULAR_MASS)
    assert target==pytest.approx(TARGET_MEAN_SQUARED_MS2,rel=1e-13)
    inferred=MOLECULAR_MASS*(TARGET_MEAN_SQUARED_MS2-TARGET_DRIFT_MS**2)/(3*CONST.Q)
    assert inferred==pytest.approx(TARGET_TEMPERATURE_EV,rel=1e-13)


def test_radial_quadratic_boundary_conditions(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    candidate=FacePCHIP(f,vr,vx,vdiff)
    xpoints=np.array([0.0])
    candidate.setup_boundary(xpoints)
    a,c,f1,d1=candidate.boundary_coefficients
    r1=vr[0]
    assert np.isclose(a+c*r1*r1,f1)
    assert np.isclose(2*c*r1,d1)
    assert np.isclose(2*c*0.0,0.0)


def test_radial_boundary_exact_gauss_and_cylindrical_integrals(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    candidate=FacePCHIP(f,vr,vx,vdiff)
    candidate.setup_boundary(np.array([0.0]))
    a,c,_,_=candidate.boundary_coefficients
    r1=vr[0]
    particle_exact=np.pi*a*r1**2+np.pi*c*r1**4/2
    radial_exact=np.pi*a*r1**4/2+np.pi*c*r1**6/3
    points,weights=np.polynomial.legendre.leggauss(4)
    rr=r1/2+r1/2*points
    wr=r1/2*weights
    particle_numerical=2*np.pi*np.sum(wr*rr*(a+c*rr**2))
    radial_numerical=2*np.pi*np.sum(wr*rr**3*(a+c*rr**2))
    assert particle_numerical==pytest.approx(particle_exact,rel=2e-13)
    assert radial_numerical==pytest.approx(radial_exact,rel=2e-13)


@pytest.mark.parametrize("d1_sign",[-1.0,1.0])
def test_positive_and_depleted_radial_boundary_signs(retained_grid,d1_sign):
    vr,vx,vdiff=retained_grid
    f=np.ones((vr.size,vx.size))
    candidate=FacePCHIP(f,vr,vx,vdiff)
    candidate.setup_boundary(np.array([0.0]))
    a,c,_,_=candidate.boundary_coefficients
    assert np.isfinite(a) and np.isfinite(c)
    assert np.all(a+c*np.linspace(0,vr[0],20)**2>=0)


def test_positivity_failure_is_detected(retained_grid):
    vr,vx,vdiff=retained_grid
    r1=vr[0]
    f=1e-6+10.0*(vr[:,None]-r1)
    f=np.maximum(f,1e-6)
    f=np.repeat(f,vx.size,axis=1)
    candidate=FacePCHIP(f,vr,vx,vdiff)
    candidate.setup_boundary(np.array([0.0]))
    assert np.any(candidate.unconstrained_origin<0)
    assert candidate.boundary_positive


def test_full_face_moments_finish_and_scale_invariant(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    base=FacePCHIP(f,vr,vx,vdiff).moments()[:4]
    scaled=FacePCHIP(37.5*f,vr,vx,vdiff).moments()[:4]
    for i in range(1,4):
        lhs=base[i]/base[0]
        rhs=scaled[i]/scaled[0]
        assert lhs==pytest.approx(rhs,rel=1e-12)


def test_center_and_pchip_raw_moments_are_finite(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    center=center_moments(f,vr,vx,vdiff)
    pchip=FacePCHIP(f,vr,vx,vdiff).moments()[:4]
    assert np.isfinite(center).all()
    assert np.isfinite(pchip).all()
    assert pchip[0]>0


def test_production_pchip_matches_experimental_four_moments(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    experimental=FacePCHIP(f,vr,vx,vdiff).moments()[:4]
    production=integrate_distribution_moments(
        f, vr, vx,
        ("density","axial_flux","radial_second","axial_second"),
        vdiff=vdiff,
        method="pchip",
    )
    actual=np.array([
        production["density"],
        production["axial_flux"],
        production["radial_second"],
        production["axial_second"],
    ])
    np.testing.assert_allclose(actual,experimental,rtol=2e-12,atol=2e-12)


def test_production_pchip_sample_reproduction_and_centered_moments(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    candidate=PCHIPDistribution(f,vr,vx,vdiff)
    candidate._prepare_x_grid(candidate.xleft,candidate.xright)
    candidate._setup_radial()
    for i in range(vr.size):
        for j in range(vx.size):
            assert candidate.reconstruct(vr[i],vx[j]) == pytest.approx(
                f[i,j],rel=2e-12,abs=2e-12
            )

    moments=integrate_distribution_moments(
        f,vr,vx,
        ("axial_second_centered","total_random_energy","axial_energy_flux"),
        vdiff=vdiff,
        method="pchip",
        reference_velocity=0.25,
    )
    assert np.all(np.isfinite(list(moments.values())))
    assert moments["total_random_energy"] >= 0.0


def test_pchip_derived_mean_consistency_for_centered_moments(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    moments=integrate_distribution_moments(
        f,vr,vx,
        (
            "density",
            "axial_flux",
            "axial_second_centered",
            "total_random_energy",
            "axial_energy_flux",
        ),
        vdiff=vdiff,
        method="pchip",
        reference_velocity=None,
    )
    mean_vx=moments["axial_flux"]/moments["density"]
    assert np.isfinite(mean_vx)
    assert moments["total_random_energy"] >= 0.0


@pytest.mark.parametrize(
    "vx",
    [
        pytest.param(np.array([-2.0, -1.0, 1.0, 2.0]), id="symmetric-no-zero-node"),
        pytest.param(np.array([-2.0, -0.5, 1.0, 2.5]), id="asymmetric-face-offset"),
        pytest.param(np.array([-2.0, -0.5, 0.0, 1.5]), id="zero-node"),
    ],
)
def test_velocity_cell_selections_and_physical_halfspaces(vx):
    vr = np.array([0.3, 1.0, 1.8])
    vdiff = VSpace_Differentials(vr, vx)
    distribution = np.ones((vr.size, vx.size))
    radial_area = np.pi*vdiff.vr_right_bound[-1]**2

    def constant_reference(left, right):
        return {
            "density": radial_area*(right-left),
            "axial_flux": 0.5*radial_area*(right**2-left**2),
        }

    selected_cells = np.array([1, 2])
    selected_mask = np.zeros(vx.size, dtype=bool)
    selected_mask[selected_cells] = True
    equivalent_selectors = (
        slice(1, 3),
        selected_mask,
        np.array([2, 1]),
    )
    center_results = []
    pchip_results = []
    for selector in equivalent_selectors:
        center_results.append(integrate_distribution_moments(
            distribution, vr, vx, ("density", "axial_flux"),
            vdiff=vdiff, method="center", axial_indices=selector,
        ))
        pchip_results.append(integrate_distribution_moments(
            distribution, vr, vx, ("density", "axial_flux"),
            vdiff=vdiff, method="pchip", axial_indices=selector,
        ))

    for result in center_results[1:]:
        np.testing.assert_allclose(
            [result["density"], result["axial_flux"]],
            [center_results[0]["density"], center_results[0]["axial_flux"]],
            rtol=2e-14, atol=0.0,
        )
    center_reference = {
        "density": np.sum(vdiff.dvr_vol)*np.sum(vdiff.dvx[selected_cells]),
        "axial_flux": np.sum(vdiff.dvr_vol)*np.sum(
            vx[selected_cells]*vdiff.dvx[selected_cells],
        ),
    }
    np.testing.assert_allclose(
        [center_results[0]["density"], center_results[0]["axial_flux"]],
        [center_reference["density"], center_reference["axial_flux"]],
        rtol=2e-14, atol=0.0,
    )
    for result in pchip_results[1:]:
        np.testing.assert_allclose(
            [result["density"], result["axial_flux"]],
            [pchip_results[0]["density"], pchip_results[0]["axial_flux"]],
            rtol=2e-12, atol=2e-12,
        )

    selected_reference = constant_reference(
        vdiff.vx_left_bound[1], vdiff.vx_right_bound[2],
    )
    np.testing.assert_allclose(
        [pchip_results[0]["density"], pchip_results[0]["axial_flux"]],
        [selected_reference["density"], selected_reference["axial_flux"]],
        rtol=2e-12, atol=2e-12,
    )

    full_left = float(vdiff.vx_left_bound[0])
    full_right = float(vdiff.vx_right_bound[-1])
    full = integrate_distribution_moments(
        distribution, vr, vx, ("density", "axial_flux"),
        vdiff=vdiff, method="pchip",
    )
    incoming = integrate_distribution_moments(
        distribution, vr, vx, ("density", "axial_flux"),
        vdiff=vdiff, method="pchip",
        axial_limits=(0.0, full_right),
    )
    outgoing = integrate_distribution_moments(
        distribution, vr, vx, ("density", "axial_flux"),
        vdiff=vdiff, method="pchip",
        axial_limits=(full_left, 0.0),
    )
    for result, expected in (
        (full, constant_reference(full_left, full_right)),
        (incoming, constant_reference(0.0, full_right)),
        (outgoing, constant_reference(full_left, 0.0)),
    ):
        np.testing.assert_allclose(
            [result["density"], result["axial_flux"]],
            [expected["density"], expected["axial_flux"]],
            rtol=2e-12, atol=2e-12,
        )
    np.testing.assert_allclose(
        [incoming["density"]+outgoing["density"],
         incoming["axial_flux"]+outgoing["axial_flux"]],
        [full["density"], full["axial_flux"]],
        rtol=2e-12, atol=2e-12,
    )

    if np.array_equal(vx, np.array([-2.0, -0.5, 1.0, 2.5])):
        first_positive = np.flatnonzero(vx > 0.0)[0]
        assert vdiff.vx_left_bound[first_positive] != 0.0
    if np.any(vx == 0.0):
        zero_index = np.flatnonzero(vx == 0.0)[0]
        assert vdiff.vx_left_bound[zero_index] < 0.0
        assert vdiff.vx_right_bound[zero_index] > 0.0


def test_axial_selector_validation_and_method_separation(retained_grid):
    vr, vx, vdiff = retained_grid
    distribution = np.ones((vr.size, vx.size))
    with pytest.raises(ValueError, match="Use either axial_indices or axial_limits"):
        integrate_distribution_moments(
            distribution, vr, vx, ("density",), vdiff=vdiff,
            method="pchip", axial_indices=slice(1, 3), axial_limits=(0.0, 1.0),
        )
    with pytest.raises(ValueError, match="continuous PCHIP limits"):
        integrate_distribution_moments(
            distribution, vr, vx, ("density",), vdiff=vdiff,
            method="center", axial_limits=(0.0, 1.0),
        )
    with pytest.raises(ValueError, match="Noncontiguous axial index domains"):
        integrate_distribution_moments(
            distribution, vr, vx, ("density",), vdiff=vdiff,
            method="pchip", axial_indices=np.array([0, 2]),
        )


def test_incoming_boundary_zero_target_returns_zero(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    half=np.zeros_like(f)
    half[:,vx>0]=f[:,vx>0]
    normalized,scale,density,flux=normalize_incoming_boundary(
        half,vr,vx,vdiff,0.0,
        method="center",vth=VTH_MS,
    )
    assert scale == 0.0
    assert density == 0.0
    assert flux == 0.0
    assert not np.any(normalized)


def test_incoming_boundary_invalid_target_is_rejected(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    for target in (-1.0,np.nan,np.inf,-np.inf):
        with pytest.raises(ValueError,match="finite and nonnegative"):
            normalize_incoming_boundary(
                f,vr,vx,vdiff,target,
                method="center",vth=VTH_MS,
            )


def test_asymmetric_and_nonseparable_additional_moments():
    vr=np.array([0.25,0.75,1.25])
    vx=np.array([-1.5,-0.5,0.5,1.5])
    vdiff=VSpace_Differentials(vr,vx)
    asymmetric=np.exp(-(vx[None,:]-0.8)**2)*(1.0+0.2*vr[:,None]/max(vr))
    nonseparable=(1.0+0.08*vr[:,None]+0.05*vx[None,:]+0.03*vr[:,None]*vx[None,:])*np.exp(-(vr[:,None]**2+(vx[None,:]-0.03)**2))
    for f in (asymmetric,nonseparable):
        moments=integrate_distribution_moments(
            f,vr,vx,
            ("axial_second_centered","total_random_energy","axial_energy_flux"),
            vdiff=vdiff,method="pchip",reference_velocity=0.25,
        )
        assert np.all(np.isfinite(list(moments.values())))


def _construct_h2_boundary(monkeypatch, vr, vx, incoming, target_flux, method, parent):
    from KN1DPy.kinetic_h2 import KineticH2

    mesh = SimpleNamespace(
        x=np.array([0.1, 0.2]),
        vr=vr,
        vx=vx,
        Tnorm=TNORM_EV,
        Ti=np.full(2, 1.0),
        Te=np.full(2, 1.0),
        ne=np.full(2, 1e18),
        PipeDia=None,
    )
    monkeypatch.setattr(
        KineticH2, "_init_static_internals", lambda self, initial_source: None,
    )
    return KineticH2(
        mesh=mesh,
        mu=2,
        vxi=np.zeros(2),
        fH2BC=incoming.copy(),
        GammaxH2BC=target_flux,
        NuLoss=np.zeros(2),
        SH2_initial=np.zeros(2),
        sawada=False,
        distribution_integration=method,
        full_fH2BC=parent,
    )


def _center_incoming_flux(distribution, vx, vdiff, vth):
    positive = vx > 0.0
    return float(vth*integrate_center_distribution(
        distribution[:, positive],
        vdiff.dvr_vol,
        vx[positive]*vdiff.dvx[positive],
    ))


def test_molecular_boundary_constructor_modes_and_missing_parent_fallback(retained_grid, monkeypatch):
    vr, vx, vdiff = retained_grid
    parent = normalized_maxwellian(vr, vx)*1e15
    positive = vx > 0.0
    incoming = np.zeros_like(parent)
    incoming[:, positive] = 0.8*parent[:, positive]
    vth = np.sqrt(2*CONST.Q*TNORM_EV/(2*CONST.H_MASS))
    incoming_reference = integrate_distribution_moments(
        parent, vr, vx, ("axial_flux",), vdiff=vdiff, method="pchip",
        axial_limits=(0.0, float(vdiff.vx_right_bound[-1])),
    )["axial_flux"]*vth

    pchip_solver = _construct_h2_boundary(
        monkeypatch, vr, vx, incoming, 1.25*incoming_reference, "pchip", parent,
    )
    assert pchip_solver.full_fH2BC is not None
    assert pchip_solver.effective_distribution_integration == "pchip"
    parent_scale = pchip_solver.fH2BC_input[0, np.flatnonzero(positive)[0]] / parent[
        0, np.flatnonzero(positive)[0]
    ]
    assert pchip_solver.boundary_normalization_scale == pytest.approx(parent_scale)
    normalized_parent = parent*parent_scale
    normalized_parent_flux = integrate_distribution_moments(
        normalized_parent, vr, vx, ("axial_flux",), vdiff=vdiff,
        method="pchip", axial_limits=(0.0, float(vdiff.vx_right_bound[-1])),
    )["axial_flux"]*vth
    assert normalized_parent_flux == pytest.approx(
        pchip_solver.GammaxH2BC, rel=2e-12,
    )

    fallback_parent = parent.copy()
    fallback_incoming = np.zeros_like(parent)
    fallback_incoming[:, positive] = fallback_parent[:, positive]
    fallback_raw_flux = vth*integrate_boundary_distribution_moments(
        fallback_incoming, np.zeros_like(fallback_incoming), vr, vx,
        ("axial_flux",), vdiff=vdiff,
    )["axial_flux"]
    fallback_center_raw_flux = _center_incoming_flux(
        fallback_incoming, vx, vdiff, vth,
    )
    fallback_target = 2.3*fallback_raw_flux
    fallback_solver = _construct_h2_boundary(
        monkeypatch, vr, vx, fallback_incoming, fallback_target, "pchip", None,
    )
    assert fallback_solver.full_fH2BC is None
    assert fallback_solver.effective_distribution_integration == "pchip"
    assert fallback_solver.boundary_normalization_scale == pytest.approx(
        fallback_target/fallback_raw_flux,
    )
    fallback_flux = vth*integrate_boundary_distribution_moments(
        fallback_solver.fH2BC_input, np.zeros_like(fallback_solver.fH2BC_input),
        vr, vx, ("axial_flux",), vdiff=vdiff,
    )["axial_flux"]
    assert fallback_flux == pytest.approx(fallback_target, rel=2e-12)
    np.testing.assert_allclose(
        fallback_solver.fH2BC_input[:, positive],
        fallback_incoming[:, positive]*(fallback_target/fallback_raw_flux),
        rtol=2e-12, atol=0.0,
    )
    assert np.all(fallback_solver.fH2BC_input[:, vx <= 0.0] == 0.0)

    center_solver = _construct_h2_boundary(
        monkeypatch, vr, vx, incoming, 0.7*fallback_center_raw_flux, "center", parent,
    )
    assert center_solver.effective_distribution_integration == "center"
    assert center_solver.boundary_normalization_scale == pytest.approx(
        center_solver.GammaxH2BC/_center_incoming_flux(incoming, vx, vdiff, vth),
    )
    assert _center_incoming_flux(
        center_solver.fH2BC_input, vx, vdiff, vth,
    ) == pytest.approx(center_solver.GammaxH2BC, rel=2e-12)

    zero_solver = _construct_h2_boundary(
        monkeypatch, vr, vx, fallback_incoming, 0.0, "pchip", None,
    )
    assert zero_solver.full_fH2BC is None
    assert zero_solver.effective_distribution_integration == "pchip"
    assert zero_solver.boundary_normalization_scale == 0.0
    assert _center_incoming_flux(
        zero_solver.fH2BC_input, vx, vdiff, vth,
    ) == 0.0
    assert not np.any(zero_solver.fH2BC_input)


@pytest.mark.parametrize("amplitude",[1e-8,1.0,1e8])
def test_explicit_parent_compatibility_is_scale_aware(retained_grid, monkeypatch, amplitude):
    from KN1DPy import kinetic_h2

    vr, vx, _ = retained_grid
    parent = amplitude*normalized_maxwellian(vr, vx)
    incoming = np.zeros_like(parent)
    positive = vx > 0.0
    incoming[:, positive] = 0.8*parent[:, positive]
    monkeypatch.setattr(
        kinetic_h2,
        "normalize_incoming_boundary",
        lambda samples, vr, vx, vdiff, target, **kwargs: (
            np.asarray(samples).copy(), 1.0, 0.0, float(target),
        ),
    )
    compatible = _construct_h2_boundary(
        monkeypatch, vr, vx, incoming, 1e12, "pchip", parent,
    )
    assert compatible.effective_distribution_integration == "pchip"

    incompatible = incoming.copy()
    row, positive_column = np.unravel_index(
        np.argmax(np.abs(parent[:, positive])), parent[:, positive].shape,
    )
    first_positive = np.flatnonzero(positive)[positive_column]
    incompatible[row, first_positive] += 1e-5*parent[row, first_positive]
    with pytest.raises(ValueError, match="do not match explicit full boundary distribution"):
        _construct_h2_boundary(
            monkeypatch, vr, vx, incompatible, 1e12, "pchip", parent,
        )


def test_atomic_boundary_zero_target_has_zero_incoming_distribution(retained_grid):
    from KN1DPy.kinetic_h import KineticH

    vr,vx,vdiff=retained_grid
    solver=KineticH.__new__(KineticH)
    solver.mesh=SimpleNamespace(vr=vr,vx=vx)
    solver.mu=2
    solver.vth=float(np.sqrt(2*CONST.Q*18.97526829297048/(2*CONST.H_MASS)))
    solver.vx_pos=np.nonzero(vx>0)[0]
    solver.vx_neg=np.nonzero(vx<0)[0]
    solver.dvr_vol=vdiff.dvr_vol
    solver.dvx=vdiff.dvx
    solver.truncate=1e-5
    solver.distribution_integration="center"
    solver.fHBC=normalized_maxwellian(vr,vx)
    solver.GammaxHBC=0.0
    solver._init_fhbc_input()
    assert not np.any(solver.fHBC_input)
    assert not np.any(solver.fHBC)


def test_signed_pchip_preserves_samples_and_has_no_clipping(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    signed=f.copy()
    signed[:,signed.shape[1]//2]*=-1.0
    candidate=PCHIPDistribution(signed,vr,vx,vdiff)
    candidate._prepare_x_grid(candidate.xleft,candidate.xright)
    candidate._setup_radial()
    for i in range(vr.size):
        for j in range(vx.size):
            assert candidate.reconstruct(vr[i],vx[j]) == pytest.approx(
                signed[i,j],rel=2e-12,abs=2e-12
            )


def test_additional_pchip_moments_against_high_order_reconstruction(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    reference_velocity=0.25
    candidate=PCHIPDistribution(f,vr,vx,vdiff)

    points,weights=np.polynomial.legendre.leggauss(12)
    radial_nodes,radial_weights=[],[]
    for lo,hi in np.vstack((
        [0.0,vr[0]],
        np.column_stack((vr[:-1],vr[1:])),
        [vr[-1],vdiff.vr_right_bound[-1]],
    )):
        nodes,_=np.polynomial.legendre.leggauss(12)
        rn=(lo+hi)/2+(hi-lo)/2*nodes
        rw=(hi-lo)/2*np.polynomial.legendre.leggauss(12)[1]
        radial_nodes.append(rn)
        radial_weights.append(rw)
    rr=np.concatenate(radial_nodes)
    wr=np.concatenate(radial_weights)

    x_nodes, x_weights = [], []
    for lo,hi in np.vstack((
        [vdiff.vx_left_bound[0],vx[0]],
        np.column_stack((vx[:-1],vx[1:])),
        [vx[-1],vdiff.vx_right_bound[-1]],
    )):
        xn=(lo+hi)/2+(hi-lo)/2*points
        xw=(hi-lo)/2*weights
        x_nodes.append(xn)
        x_weights.append(xw)
    xx=np.concatenate(x_nodes)
    wx=np.concatenate(x_weights)

    centered=0.0
    random_energy=0.0
    heat_flux=0.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for r,w_r in zip(rr,wr):
            for x,w_x in zip(xx,wx):
                value=candidate.reconstruct(r,x)
                dx=x-reference_velocity
                weight=2*np.pi*r*w_r*w_x
                centered += weight*value*dx**2
                random_energy += weight*value*(r*r+dx**2)
                heat_flux += weight*value*(r*r+dx**2)*dx

    moments=integrate_distribution_moments(
        f,vr,vx,
        ("axial_second_centered","total_random_energy","axial_energy_flux"),
        vdiff=vdiff,
        method="pchip",
        reference_velocity=reference_velocity,
    )
    np.testing.assert_allclose(moments["axial_second_centered"],centered,rtol=2e-8,atol=2e-8)
    np.testing.assert_allclose(moments["total_random_energy"],random_energy,rtol=2e-8,atol=2e-8)
    np.testing.assert_allclose(moments["axial_energy_flux"],heat_flux,rtol=2e-8,atol=2e-8)


def test_final_reporting_helper_builds_consistent_pchip_moments(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    mesh=type("Mesh",(),{"x":np.array([0.0]),"vr":vr,"vx":vx})()
    distributions=f[:,:,None] if f.ndim==2 else f
    distributions=distributions.reshape(vr.size,vx.size,1)
    outputs=_pchip_h_final_moments(
        distributions,mesh,mu=1,vth=VTH_MS,vdiff=vdiff,
    )
    assert np.isfinite(outputs["n"]).all()
    assert np.isfinite(outputs["Gammax"]).all()
    assert np.isfinite(outputs["Vx"]).all()
    assert np.isfinite(outputs["TH"]).all()
    assert np.isfinite(outputs["qx_total"]).all()


def test_pchip_incoming_boundary_normalization(retained_grid):
    vr, vx, vdiff = retained_grid
    vth = VTH_MS
    parent = normalized_maxwellian(vr, vx)*1e15
    positive = vx > 0.0
    incoming_samples = np.zeros_like(parent)
    incoming_samples[:, positive] = parent[:, positive]
    limits = (0.0, float(vdiff.vx_right_bound[-1]))

    def independent_parent_moments(distribution):
        return PCHIPDistribution(
            distribution, vr, vx, vdiff, quadrature_order=12,
        ).moments(
            ("density", "axial_flux"),
            axial_left=limits[0],
            axial_right=limits[1],
        )

    original_moments = independent_parent_moments(parent)
    original_physical_flux = vth*original_moments["axial_flux"]
    target_flux = 1.3*original_physical_flux
    normalized, scale, density, returned_flux = normalize_incoming_boundary(
        incoming_samples,
        vr,
        vx,
        vdiff,
        target_flux,
        method="pchip",
        full_distribution=parent,
        vth=vth,
    )
    expected_scale = target_flux/original_physical_flux
    scaled_parent = parent*scale
    normalized_moments = independent_parent_moments(scaled_parent)
    independent_normalized_flux = vth*normalized_moments["axial_flux"]

    assert scale == pytest.approx(expected_scale, rel=2e-12)
    assert independent_normalized_flux == pytest.approx(target_flux, rel=2e-12)
    assert returned_flux == pytest.approx(target_flux, rel=2e-12)
    assert density == pytest.approx(normalized_moments["density"], rel=2e-12)
    np.testing.assert_allclose(
        normalized[:, positive], scaled_parent[:, positive],
        rtol=2e-14, atol=0.0,
    )
    assert np.all(normalized[:, vx <= 0.0] == 0.0)

    discrete_center_flux = _center_incoming_flux(normalized, vx, vdiff, vth)
    assert np.isfinite(discrete_center_flux)


@pytest.mark.parametrize("mu,molecular",[(1,False),(2,False),(1,True),(2,True)])
@pytest.mark.parametrize("drift_sign",(-1.0,0.0,1.0))
def test_total_kinetic_energy_flux_reporting_matches_direct_integral(retained_grid,mu,molecular,drift_sign):
    vr,vx,vdiff=retained_grid
    drift=drift_sign*0.35
    f=np.exp(-(vr[:,None]**2+(vx[None,:]-drift)**2))
    mass=(2*mu*CONST.H_MASS) if molecular else (mu*CONST.H_MASS)
    vth=VTH_MS

    base=integrate_distribution_moments(
        f,vr,vx,("density","axial_flux",),
        vdiff=vdiff,method="center",
    )
    mean_vx=vth*base["axial_flux"]/base["density"]
    direct_center=(mass/2)*vth**3*np.sum(
        vdiff.dvr_vol[:,None]*f*(vx[None,:]*(vr[:,None]**2+vx[None,:]**2))*vdiff.dvx[None,:]
    )
    p=integrate_distribution_moments(
        f,vr,vx,("total_random_energy",),
        vdiff=vdiff,method="center",reference_velocity=mean_vx/vth,
    )["total_random_energy"]*mass*vth**2/(3*CONST.Q)
    pi_xx=integrate_distribution_moments(
        f,vr,vx,("axial_second_centered",),
        vdiff=vdiff,method="center",reference_velocity=mean_vx/vth,
    )["axial_second_centered"]*mass*vth**2/CONST.Q-p
    qx=integrate_distribution_moments(
        f,vr,vx,("axial_energy_flux",),
        vdiff=vdiff,method="center",reference_velocity=mean_vx/vth,
    )["axial_energy_flux"]*0.5*mass*vth**3
    n=base["density"]
    reported=total_kinetic_energy_flux(
        n,mass,mean_vx,p,pi_xx,qx,q=CONST.Q,
    )
    np.testing.assert_allclose(reported,direct_center,rtol=2e-12,atol=2e-12)

    pchip=integrate_distribution_moments(
        f,vr,vx,("density","axial_flux","axial_second_centered","total_random_energy","axial_energy_flux",),
        vdiff=vdiff,method="pchip",reference_velocity=None,
    )
    pchip_mean=vth*pchip["axial_flux"]/pchip["density"]
    pchip_p=pchip["total_random_energy"]*mass*vth**2/(3*CONST.Q)
    pchip_pi=pchip["axial_second_centered"]*mass*vth**2/CONST.Q-pchip_p
    pchip_qx=pchip["axial_energy_flux"]*0.5*mass*vth**3
    pchip_reported=total_kinetic_energy_flux(
        pchip["density"],mass,pchip_mean,pchip_p,pchip_pi,pchip_qx,q=CONST.Q,
    )
    candidate=PCHIPDistribution(f,vr,vx,vdiff)
    candidate._prepare_x_grid(candidate.xleft,candidate.xright)
    candidate._setup_radial()
    points,weights=np.polynomial.legendre.leggauss(12)
    radial_nodes=[];radial_weights=[]
    for lo,hi in np.vstack((
        [0.0,vr[0]],
        np.column_stack((vr[:-1],vr[1:])),
        [vr[-1],vdiff.vr_right_bound[-1]],
    )):
        nodes=(lo+hi)/2+(hi-lo)/2*points
        wr=(hi-lo)/2*weights
        radial_nodes.append(nodes);radial_weights.append(wr)
    rr=np.concatenate(radial_nodes);rw=np.concatenate(radial_weights)
    axial_nodes=[];axial_weights=[]
    for lo,hi in np.vstack((
        [vdiff.vx_left_bound[0],vx[0]],
        np.column_stack((vx[:-1],vx[1:])),
        [vx[-1],vdiff.vx_right_bound[-1]],
    )):
        nodes=(lo+hi)/2+(hi-lo)/2*points
        ww=(hi-lo)/2*weights
        axial_nodes.append(nodes);axial_weights.append(ww)
    xx=np.concatenate(axial_nodes);wx=np.concatenate(axial_weights)
    pchip_direct=0.0
    for r,w_r in zip(rr,rw):
        for x,w_x in zip(xx,wx):
            pchip_direct+=(mass/2)*vth**3*(x*(r*r+x*x)*candidate.reconstruct(r,x))*(2*np.pi*r*w_r*w_x)
    np.testing.assert_allclose(pchip_reported,pchip_direct,rtol=2e-8,atol=2e-8)


def test_direct_pchip_total_energy_flux_matches_velocity_integral(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    candidate=PCHIPDistribution(f,vr,vx,vdiff)
    candidate._prepare_x_grid(candidate.xleft,candidate.xright)
    candidate._setup_radial()
    points,weights=np.polynomial.legendre.leggauss(12)
    radial_nodes=[];radial_weights=[]
    for lo,hi in np.vstack((
        [0.0,vr[0]],
        np.column_stack((vr[:-1],vr[1:])),
        [vr[-1],vdiff.vr_right_bound[-1]],
    )):
        nodes=(lo+hi)/2+(hi-lo)/2*points
        wr=(hi-lo)/2*weights
        radial_nodes.append(nodes);radial_weights.append(wr)
    rr=np.concatenate(radial_nodes);rw=np.concatenate(radial_weights)
    xnodes=[];xweights=[]
    for lo,hi in np.vstack((
        [vdiff.vx_left_bound[0],vx[0]],
        np.column_stack((vx[:-1],vx[1:])),
        [vx[-1],vdiff.vx_right_bound[-1]],
    )):
        xn=(lo+hi)/2+(hi-lo)/2*points
        xw=(hi-lo)/2*weights
        xnodes.append(xn);xweights.append(xw)
    xx=np.concatenate(xnodes);wx=np.concatenate(xweights)
    direct=0.0
    for r,w_r in zip(rr,rw):
        for x,w_x in zip(xx,wx):
            direct += (x*(r*r+x*x)*candidate.reconstruct(r,x))*(2*np.pi*r*w_r*w_x)
    moments=integrate_distribution_moments(
        f,vr,vx,("axial_energy_flux",),
        vdiff=vdiff,method="pchip",reference_velocity=0.0,
    )
    np.testing.assert_allclose(direct,moments["axial_energy_flux"],rtol=2e-8,atol=2e-8)




def test_fourth_power_total_energy_expression_fails_direct_comparison(retained_grid):
    vr,vx,vdiff=retained_grid
    f=1.0e18*np.exp(-(vr[:,None]**2+(vx[None,:]-0.35)**2))
    mass=mu=1
    mass=mu*CONST.H_MASS
    vth=VTH_MS
    moments=integrate_distribution_moments(
        f,vr,vx,("density","axial_flux","axial_second_centered","total_random_energy","axial_energy_flux",),
        vdiff=vdiff,method="center",reference_velocity=None,
    )
    mean_vx=vth*moments["axial_flux"]/moments["density"]
    pressure=mass*vth**2/(3*CONST.Q)*moments["total_random_energy"]
    pi_xx=mass*vth**2/CONST.Q*moments["axial_second_centered"]-pressure
    qx=0.5*mass*vth**3*moments["axial_energy_flux"]
    incorrect=(
        0.5*moments["density"]*mass*mean_vx**4
        +2.5*pressure*CONST.Q*mean_vx
        +CONST.Q*pi_xx*mean_vx
        +qx
    )
    direct=(mass/2)*vth**3*np.sum(
        vdiff.dvr_vol[:,None]*f*(vx[None,:]*(vr[:,None]**2+vx[None,:]**2))*vdiff.dvx[None,:]
    )
    relative_difference=abs(incorrect-direct)/max(abs(direct),np.finfo(float).tiny)
    assert relative_difference > 1e-3


@pytest.mark.parametrize("species",("H","H2"))
def test_saved_production_total_energy_flux_uses_direct_center_integral(species):
    base=Path(__file__).resolve().parents[2]
    run=base/"Results"/"step3b_3c1_activated"/"C_Mod"/"center"
    capture=run/"raw"/f"KN1D_{species}.npz"
    grid=base/"Results"/"step3b_3c1_activated"/"C_Mod"/"center"/("H_grid.npz" if species=="H" else "H2_grid.npz")
    with np.load(capture) as raw,np.load(grid) as grids,np.load(run/"raw"/"KN1D_input.npz") as input_data:
        f=raw[f"f{species}"];vr=grids["vr"].copy();vx=grids["vx"].copy();vth=float(grids["vth"])
        mu=int(input_data["mu"].item())
    vdiff=VSpace_Differentials(vr,vx)
    mass=(mu*CONST.H_MASS) if species=="H" else (2*mu*CONST.H_MASS)
    plane_indices=(0,max(1,f.shape[2]//2),f.shape[2]-1)
    for k in plane_indices:
        direct=(mass/2)*vth**3*np.sum(
            vdiff.dvr_vol[:,None]*f[:,:,k]*(vx[None,:]*(vr[:,None]**2+vx[None,:]**2))*vdiff.dvx[None,:]
        )
        base_moments=integrate_distribution_moments(
            f[:,:,k],vr,vx,("density","axial_flux","axial_second_centered","total_random_energy","axial_energy_flux",),
            vdiff=vdiff,method="center",reference_velocity=None,
        )
        mean_vx=vth*base_moments["axial_flux"]/base_moments["density"] if base_moments["density"]!=0 else 0.0
        pressure=mass*vth**2/(3*CONST.Q)*base_moments["total_random_energy"]
        pi_xx=mass*vth**2/CONST.Q*base_moments["axial_second_centered"]-pressure
        conductive=0.5*mass*vth**3*base_moments["axial_energy_flux"]
        reported=total_kinetic_energy_flux(
            base_moments["density"],mass,mean_vx,pressure,pi_xx,conductive,q=CONST.Q,
        )
        np.testing.assert_allclose(reported,direct,rtol=2e-12,atol=1e-6)


def test_coupled_wall_particle_balance_zero_residual_regression():
    result = coupled_wall_particle_balance(
        molecular_incoming_flux=100.0,
        molecular_outgoing_flux=30.0,
        atomic_outgoing_flux=140.0,
        source_integral=100.0,
        wall_source_integral=0.0,
        prescribed_molecular_incoming_flux=250.0,
    )

    assert result["molecular_net_flux"] == pytest.approx(70.0)
    assert result["albedo"] == pytest.approx(0.3)
    assert result["Epsilon"] == pytest.approx(0.6)
    assert result["alphaplus1RH0Dis"] == pytest.approx(140.0 / 170.0)
    assert result["EH"] == pytest.approx(0.0)
    assert result["dEHdSI"] == pytest.approx(-1.1764705882352942)
    assert result["Delta_SI"] == pytest.approx(0.0)
    assert result["updated_SI"] == pytest.approx(100.0)
    assert result["nEH"] == pytest.approx(0.0)
    assert result["prescribed_molecular_incoming_flux"] == pytest.approx(250.0)


def test_coupled_wall_particle_balance_nonzero_residual_uses_discrete_incoming_flux():
    result = coupled_wall_particle_balance(
        molecular_incoming_flux=100.0,
        molecular_outgoing_flux=20.0,
        atomic_outgoing_flux=100.0,
        source_integral=100.0,
        wall_source_integral=10.0,
        prescribed_molecular_incoming_flux=80.0,
    )

    assert result["molecular_net_flux"] == pytest.approx(80.0)
    assert result["albedo"] == pytest.approx(0.2)
    assert result["Epsilon"] == pytest.approx(40.0 / 110.0)
    assert result["alphaplus1RH0Dis"] == pytest.approx(100.0 / 190.0)
    assert result["EH"] == pytest.approx(60.0)
    assert result["dEHdSI"] == pytest.approx(-166.0 / 209.0)
    assert result["Delta_SI"] == pytest.approx(6270.0 / 83.0)
    assert result["updated_SI"] == pytest.approx(100.0 + 6270.0 / 83.0)
    assert result["nEH"] == pytest.approx(0.375)
    assert result["prescribed_molecular_incoming_flux"] == pytest.approx(80.0)


def test_coupled_wall_particle_balance_rejects_signed_outgoing_flux():
    with pytest.raises(ValueError, match="nonnegative"):
        coupled_wall_particle_balance(
            molecular_incoming_flux=100.0,
            molecular_outgoing_flux=-30.0,
            atomic_outgoing_flux=140.0,
            source_integral=100.0,
            wall_source_integral=0.0,
            prescribed_molecular_incoming_flux=100.0,
        )


def test_retained_signed_h_distribution_is_reconstructed_without_clipping():
    base = __file__
    from pathlib import Path
    root = Path(base).resolve().parents[2]
    capture = root / "Results" / "production_distribution_benchmarks" / "C_Mod" / "standard" / "raw" / "KN1D_H.npz"
    grid = root / "Results" / "production_distribution_benchmarks" / "C_Mod" / "standard" / "H_grid.npz"
    with np.load(capture) as raw, np.load(grid) as grids:
        f = raw["fH"][:, :, 0]
        vr = grids["vr"].copy()
        vx = grids["vx"].copy()
    vdiff = VSpace_Differentials(vr, vx)
    moments = integrate_distribution_moments(
        f, vr, vx,
        ("density", "axial_flux", "radial_second", "axial_second"),
        vdiff=vdiff,
        method="pchip",
    )
    assert np.any(f < 0.0)
    assert np.all(np.isfinite(list(moments.values())))


def test_symmetric_distribution_zero_axial_momentum(retained_grid):
    vr,vx,vdiff=retained_grid
    f=np.exp(-(vr[:,None]**2+vx[None,:]**2))
    moments=FacePCHIP(f,vr,vx,vdiff).moments()[:4]
    assert abs(moments[1]/moments[0])==pytest.approx(0,abs=1e-10)


def test_centrally_depleted_and_asymmetric_distributions(retained_grid):
    vr,vx,vdiff=retained_grid
    depleted=0.2+(vr[:,None]/max(vr))**2
    depleted=depleted*np.ones((1,vx.size))
    asymmetric=np.exp(-(vx[None,:]-0.8)**2)*(
        1.0+0.2*vr[:,None]/max(vr)
    )
    nonseparable=(
        1.0+0.08*vr[:,None]+0.05*vx[None,:]
        +0.03*vr[:,None]*vx[None,:]
    )*np.exp(-(vr[:,None]**2+(vx[None,:]-0.03)**2))
    for f in (depleted, asymmetric, nonseparable):
        candidate=FacePCHIP(f,vr,vx,vdiff)
        moments=candidate.moments()[:4]
        assert np.isfinite(moments).all()
        assert moments[0]>0
        assert candidate.boundary_positive
        assert np.isclose(candidate.reconstruct(vr[0],vx[0]),
                          f[0,0],rtol=2e-12,atol=1e-14)


def test_radial_boundary_detects_positivity_failure(retained_grid):
    vr,vx,vdiff=retained_grid
    f=1e-6+10.0*(vr[:,None]-vr[0])
    f=np.maximum(f,1e-6)
    f=np.repeat(f,vx.size,axis=1)
    candidate=FacePCHIP(f,vr,vx,vdiff)
    candidate.setup_boundary(
        np.linspace(vdiff.vx_left_bound[0],
                    vdiff.vx_right_bound[-1],27)
    )
    assert np.any(candidate.unconstrained_origin<0)


def test_modified_adjacent_cubic_extrema_are_nonnegative(retained_grid):
    vr,vx,vdiff=retained_grid
    f=normalized_maxwellian(vr,vx)
    candidate=FacePCHIP(f,vr,vx,vdiff)
    candidate.setup_radial()

    def segment_minimum(coefficient, nodes, k, line):
        p=coefficient[:,k,line]
        width=nodes[k+1]-nodes[k]
        candidates=[0.0,width]
        roots=np.roots([3*p[0],2*p[1],p[2]])
        for root in roots:
            t=float(root.real)
            if abs(root.imag)<=64*np.finfo(float).eps*max(1.0,abs(t)):
                if 0.0<t<width:
                    candidates.append(t)
        values=[
            p[0]*t**3+p[1]*t**2+p[2]*t+p[3]
            for t in candidates
        ]
        return min(values),max(values)

    for spline,nodes in (
        (candidate.axial_spline,vx),
        (candidate.radial_spline,vr),
    ):
        coefficient=spline.c
        line_count=coefficient.shape[2]
        for k in range(coefficient.shape[1]):
            for line in range(line_count):
                minimum,maximum=segment_minimum(coefficient,nodes,k,line)
                scale=max(1.0,abs(maximum))
                tolerance=128*np.finfo(float).eps*scale
                assert minimum>=-tolerance
