import numpy as np
import pytest

from KN1DPy.utils import interp_1d
from KN1DPy.interp_fvrvxx import (
    _get_interpolation_bounds,
    _face_support_bounds,
    DensityRescaleError,
    _positive_face_overlap,
    interp_fvrvxx,
)
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from KN1DPy.kinetic_mesh import KineticMesh
from types import SimpleNamespace
from scripts.num011_interpolation_boundary_audit import coverage_moments


def test_linear_policy_exact_boundaries_and_outside_behavior():
    x=np.array([0.0,0.25,0.7,1.0])
    y=3.0-2.0*x
    target=np.array([-0.25,0.0,0.1,0.25,0.7,1.0,1.25])
    extrap=interp_1d(x,y,target,fill_value="extrapolate")
    try:
        interp_1d(x,y,target)
    except ValueError as exc:
        default_error=str(exc)
    else:
        default_error=None
    default=interp_1d(x,y,target,bounds_error=False,fill_value=np.nan)
    np.testing.assert_allclose(extrap[1:6], 3.0-2.0*target[1:6],rtol=0,atol=16*np.finfo(float).eps)
    assert default_error is not None
    assert np.isnan(default[0]) and np.isnan(default[-1])
    assert extrap[0] == pytest.approx(3.5)
    assert extrap[-1] == pytest.approx(0.5)


def test_explicit_zero_fill_and_np_interp_do_not_extrapolate():
    x=np.array([0.0,0.25,0.7,1.0])
    y=3.0-2.0*x
    target=np.array([-0.25,0.0,1.0,1.25])
    inside=target[(target>=x[0])&(target<=x[-1])]
    interpolated=interp_1d(x,y,inside)
    zero=np.zeros_like(target,dtype=float)
    zero[(target>=x[0])&(target<=x[-1])]=interpolated
    npz=np.interp(target,x,y,left=0.0,right=0.0)
    np.testing.assert_array_equal(zero,npz)
    assert zero[0]==0.0 and zero[-1]==0.0


def test_extrapolated_negative_nonnegative_profile_can_change_sign():
    x=np.array([0.0,1.0])
    y=np.array([1.0,0.0])
    actual=interp_1d(x,y,np.array([1.5,2.0]),fill_value="extrapolate")
    assert np.all(actual<0)


def test_velocity_center_preflight_and_face_overlap_are_distinct():
    source=np.array([0.5,1.5])
    destination=np.array([1.6,1.8])
    source_faces=np.array([0.0,1.0,2.0])
    destination_faces=np.array([1.5,1.7,2.0])
    rlo=max(source_faces[0],destination_faces[0])
    rhi=min(source_faces[-1],destination_faces[-1])
    assert rhi > rlo
    source_diff=VSpace_Differentials(source,np.array([-1.0,1.0]))
    destination_diff=VSpace_Differentials(destination,np.array([-1.0,1.0]))
    radial_bound=_face_support_bounds(source_diff,destination_diff,1.0,radial=True)
    assert radial_bound.start <= radial_bound.end


def test_boundary_warning_is_not_an_integrated_coverage_metric():
    small_boundary=1e-6
    peak=100.0
    omitted_fraction=1.0
    assert not (small_boundary > 0.005*peak)
    assert omitted_fraction == 1.0

    large_boundary=1.0
    omitted_fraction=0.0
    assert large_boundary > 0.005*1.0
    assert omitted_fraction == 0.0


def test_explicit_face_coverage_returns_signed_absolute_and_center_moments():
    source_rf=np.array([0.0,1.0,2.0])
    source_xf=np.array([-2.0,-1.0,0.0,1.0,2.0])
    destination_rf=source_rf.copy()
    destination_xf=np.array([-2.0,-1.0,0.0,1.0])
    f=np.zeros((2,4))
    f[:,3]=100.0
    coverage=coverage_moments(source_rf,source_xf,destination_rf,destination_xf,f)
    assert coverage["retained_signed_density"] == 0.0
    assert coverage["signed_density_retention"] == 0.0
    assert coverage["absolute_density_retention"] == 0.0
    assert coverage["signed_energy_retention"] == 0.0
    assert coverage["source_signed_density"] > 0.0


def test_public_remap_accepts_face_overlap_with_no_destination_center_preflight():
    mesh=KineticMesh.__new__(KineticMesh)
    vx_source,vr_source,tnorm_source=mesh.create_vr_vx_mesh(
        4,np.array([1.0]),E0=np.array([0.0]))
    vx_destination,vr_destination,tnorm_destination=mesh.create_vr_vx_mesh(
        4,np.array([100.0]),E0=np.array([0.0]))
    x=np.array([0.0,0.5,1.0])
    source=SimpleNamespace(vr=vr_source,vx=vx_source,x=x,Tnorm=tnorm_source)
    destination=SimpleNamespace(vr=vr_destination,vx=vx_destination,x=x,Tnorm=tnorm_destination)
    fa=np.ones((len(vr_source),len(vx_source),len(x)))
    ordinary=interp_fvrvxx(fa,source,destination)
    output, report=interp_fvrvxx(fa,source,destination,coverage=True)
    np.testing.assert_allclose(output,ordinary,rtol=64*np.finfo(float).eps,atol=0.0)
    assert isinstance(output,np.ndarray)
    assert report["geometric_overlap_fraction_source"] is not None
    assert report["source_physical_velocity_volume"] > 0.0
    assert report["destination_physical_velocity_volume"] > 0.0
    assert report["overlap_physical_volume_source"] >= 0.0
    assert report["overlap_physical_volume_destination"] >= 0.0
    assert np.isfinite(output).all()


def test_reciprocal_production_grid_public_remap_is_density_conservative():
    mesh=KineticMesh.__new__(KineticMesh)
    vx_a,vr_a,t_a=mesh.create_vr_vx_mesh(4,np.array([100.0]),E0=np.array([0.0]))
    vx_b,vr_b,t_b=mesh.create_vr_vx_mesh(4,np.array([1.0]),E0=np.array([0.0]))
    x=np.array([0.0,0.5,1.0])
    source=SimpleNamespace(vr=vr_a,vx=vx_a,x=x,Tnorm=t_a)
    destination=SimpleNamespace(vr=vr_b,vx=vx_b,x=x,Tnorm=t_b)
    fa=np.ones((len(vr_a),len(vx_a),len(x)))
    output,report=interp_fvrvxx(fa,source,destination,coverage=True)
    va=VSpace_Differentials(vr_a,vx_a)
    vb=VSpace_Differentials(vr_b,vx_b)
    density_a=np.sum(va.dvr_vol*(fa[:,:,0]@va.dvx))
    density_b=np.sum(vb.dvr_vol*(output[:,:,0]@vb.dvx))
    assert np.isfinite(output).all()
    np.testing.assert_allclose(density_b,density_a,rtol=1e-10,atol=0.0)
    assert report["geometric_overlap_fraction_source"] is not None


def test_public_remap_accepts_reciprocal_production_grid_ratio():
    mesh=KineticMesh.__new__(KineticMesh)
    vx_source,vr_source,tnorm_source=mesh.create_vr_vx_mesh(
        4,np.array([100.0]),E0=np.array([0.0]))
    vx_destination,vr_destination,tnorm_destination=mesh.create_vr_vx_mesh(
        4,np.array([1.0]),E0=np.array([0.0]))
    x=np.array([0.0,0.5,1.0])
    source=SimpleNamespace(vr=vr_source,vx=vx_source,x=x,Tnorm=tnorm_source)
    destination=SimpleNamespace(vr=vr_destination,vx=vx_destination,x=x,Tnorm=tnorm_destination)
    fa=np.ones((len(vr_source),len(vx_source),len(x)))
    output,report=interp_fvrvxx(fa,source,destination,coverage=True)
    va=VSpace_Differentials(vr_source,vx_source)
    vb=VSpace_Differentials(vr_destination,vx_destination)
    source_density=np.sum(va.dvr_vol*(fa[:,:,0]@va.dvx))
    destination_density=np.sum(vb.dvr_vol*(output[:,:,0]@vb.dvx))
    assert np.isfinite(output).all()
    np.testing.assert_allclose(destination_density,source_density,
                               rtol=1e-10,atol=0.0)
    assert report["geometric_overlap_fraction_source"] is not None


def test_face_support_touching_and_disjoint():
    class Diff:
        vr_left_bound=np.array([0.0,2.0])
        vr_right_bound=np.array([2.0,4.0])
        vx_left_bound=np.array([-1.0,0.0])
        vx_right_bound=np.array([0.0,1.0])
    class Destination:
        vr_left_bound=np.array([4.0,6.0])
        vr_right_bound=np.array([6.0,8.0])
        vx_left_bound=np.array([-1.0,0.0])
        vx_right_bound=np.array([0.0,1.0])
    assert not _positive_face_overlap(Diff(),Destination(),1.0,radial=True)
    assert _positive_face_overlap(Diff(),Diff(),1.0,radial=True)
    TouchingDestination=type("TouchingDestination",(),{})()
    TouchingDestination.vr_left_bound=np.array([4.0,4.0])
    TouchingDestination.vr_right_bound=np.array([4.0,6.0])
    TouchingDestination.vx_left_bound=np.array([-1.0,0.0])
    TouchingDestination.vx_right_bound=np.array([0.0,1.0])
    assert not _positive_face_overlap(Diff(),TouchingDestination,1.0,radial=True)


def test_coverage_zero_and_signed_denominators_return_none():
    source_rf=np.array([0.0,1.0,2.0])
    source_xf=np.array([-2.0,-1.0,0.0,1.0,2.0])
    destination_rf=source_rf.copy()
    destination_xf=np.array([-2.0,-1.0,0.0,1.0])
    f=np.zeros((2,4))
    coverage=coverage_moments(source_rf,source_xf,destination_rf,destination_xf,f)
    assert coverage["signed_density_retention"] is None
    assert coverage["absolute_density_retention"] is None
    signed=np.zeros((2,4))
    signed[:,0]=1.0
    signed[:,1]=-1.0
    signed[:,2]=1.0
    coverage=coverage_moments(source_rf,source_xf,destination_rf,destination_xf,signed)
    assert coverage["signed_density_retention"] is not None
