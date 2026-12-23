"""NUM-020 positivity-limited full-domain PCHIP experiment."""

from __future__ import annotations

import csv
import json
import statistics
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator, CubicHermiteSpline

from KN1DPy.common import constants as CONST
from KN1DPy.make_dvr_dvx import VSpace_Differentials


ROOT = Path(__file__).resolve().parents[1]
CAPTURE = (
    ROOT / "Results" / "num020_grid_feasibility" / "baseline_v3"
    / "feasibility_shifted_kinetic_h2_py__compute_mh_values_feasible.npz"
)
OUTPUT = ROOT / "Results" / "num020_quadrature_comparison"

REFERENCE_MASS = 2.0*CONST.H_MASS
MOLECULAR_MASS = 4.0*CONST.H_MASS
TNORM_EV = 18.97526829297048
VTH_MS = 42633.419140557795
TARGET_TEMPERATURE_EV = 0.0185777000689814
TARGET_DRIFT_MS = 1262.555862290959
TARGET_MEAN_SQUARED_MS2 = 2928691.8420355073


def limited_derivative(d_inward, f_node, h):
    """Limit a positive inward derivative to keep F+d*h*(s-h)/? nonnegative."""
    d = np.asarray(d_inward, dtype=float)
    f = np.asarray(f_node, dtype=float)
    bound = np.where(f > 0.0, 2.0*f/h, 0.0)
    positive = d > 0.0
    return np.where(positive, np.minimum(d, bound), d)


def normalized_maxwellian(vr, vx):
    coefficient = (
        MOLECULAR_MASS/(2*np.pi*CONST.Q*TARGET_TEMPERATURE_EV)
    )**1.5
    physical = coefficient*np.exp(
        -MOLECULAR_MASS*(
            (vr[:,None]*VTH_MS)**2
            +(vx[None,:]*VTH_MS-TARGET_DRIFT_MS)**2
        )/(2*CONST.Q*TARGET_TEMPERATURE_EV)
    )
    return VTH_MS**3*physical


def gauss_legendre(a, b, order=4):
    points, weights = np.polynomial.legendre.leggauss(order)
    return (a+b)/2+(b-a)/2*points, (b-a)/2*weights


def center_moments(f, vr, vx, vdiff):
    density=float(np.sum(vdiff.dvr_vol[:,None]*f*vdiff.dvx[None,:]))
    flux=float(np.sum(vdiff.dvr_vol[:,None]*f*vx[None,:]*vdiff.dvx[None,:]))
    radial=float(np.sum(vdiff.dvr_vol[:,None]*f*vr[:,None]**2*vdiff.dvx[None,:]))
    axial=float(np.sum(vdiff.dvr_vol[:,None]*f*vx[None,:]**2*vdiff.dvx[None,:]))
    return density,flux,radial,axial


class LimitedFacePCHIP:
    """Sequential axial-first PCHIP with positive quadratic boundary closure."""

    def __init__(self, f, vr, vx, vdiff):
        self.f=np.asarray(f)
        self.vr=np.asarray(vr)
        self.vx=np.asarray(vx)
        self.vdiff=vdiff
        self.r1=float(vr[0])
        self.rface=float(vdiff.vr_right_bound[-1])
        self.xleft=float(vdiff.vx_left_bound[0])
        self.xright=float(vdiff.vx_right_bound[-1])
        self.boundary_records=[]
        self.boundary_positive=True
        self.unconstrained_origin=None

        started=time.perf_counter()
        self._prepare_grid(4)
        self.grid_setup_seconds=time.perf_counter()-started

        started=time.perf_counter()
        self._build_axial_spline()
        self.coefficient_seconds=time.perf_counter()-started

    def _prepare_grid(self, order):
        x_nodes=[];x_weights=[]
        for lo,hi in np.vstack((
            [self.xleft,self.vx[0]],
            np.column_stack((self.vx[:-1],self.vx[1:])),
            [self.vx[-1],self.xright],
        )):
            nodes,weights=gauss_legendre(lo,hi,order)
            x_nodes.append(nodes);x_weights.append(weights)
        self.x_points=np.concatenate(x_nodes)
        self.x_weights=np.concatenate(x_weights)
        self.xx=self.x_points[None,:]

        r_nodes=[];r_weights=[]
        for lo,hi in np.column_stack((self.vr[:-1],self.vr[1:])):
            nodes,weights=gauss_legendre(lo,hi,order)
            r_nodes.append(nodes);r_weights.append(weights)
        self.r_interior=np.concatenate(r_nodes)
        self.r_interior_weights=np.concatenate(r_weights)
        nodes,weights=gauss_legendre(self.vr[-1],self.rface,order)
        self.r_outer=nodes
        self.r_outer_weights=weights

    def _build_axial_spline(self):
        original=PchipInterpolator(self.vx,self.f,axis=1,extrapolate=False)
        dydx=original.derivative(1)(self.vx)
        dydx=np.asarray(dydx)
        original_dydx=dydx.copy()

        hl=self.vx[0]-self.xleft
        hr=self.xright-self.vx[-1]
        left=limited_derivative(dydx[:,0],self.f[:,0],hl)
        right=limited_derivative(-dydx[:,-1],self.f[:,-1],hr)
        dydx[:,0]=left
        dydx[:,-1]=-right
        self.axial_dydx=dydx
        self.axial_spline=CubicHermiteSpline(
            self.vx,self.f,dydx,axis=1,extrapolate=False
        )
        self.boundary_records.extend([
            {"boundary":"negative_axial","distance":hl,
             "original":original_dydx[:,0].copy(),
             "limited":left.copy(),
             "node_value":self.f[:,0].copy()},
            {"boundary":"positive_axial","distance":hr,
             "original":(-original_dydx[:,-1]).copy(),
             "limited":right.copy(),
             "node_value":self.f[:,-1].copy()},
        ])

    def _axial_values(self,x_points):
        values=np.empty((self.f.shape[0],x_points.size),dtype=float)
        inside=(x_points>=self.vx[0])&(x_points<=self.vx[-1])
        values[:,inside]=self.axial_spline(x_points[inside])
        left=x_points<self.vx[0]
        right=x_points>self.vx[-1]
        hl=self.vx[0]-self.xleft
        hr=self.xright-self.vx[-1]
        if np.any(left):
            F=self.f[:,0]
            D=self.axial_dydx[:,0]
            s=x_points[left][None,:]-self.xleft
            values[:,left]=F[:,None]+D[:,None]/(2*hl)*(s*s-hl*hl)
        if np.any(right):
            F=self.f[:,-1]
            D=-self.axial_dydx[:,-1]
            s=self.xright-x_points[right][None,:]
            values[:,right]=F[:,None]+D[:,None]/(2*hr)*(s*s-hr*hr)
        return values

    def setup_boundary(self, x_points):
        axial_values=self._axial_values(np.asarray(x_points))
        original=PchipInterpolator(
            self.vr,axial_values,axis=0,extrapolate=False
        )
        dydx=np.asarray(original.derivative(1)(self.vr))
        origin_limited=limited_derivative(
            dydx[0],axial_values[0],self.r1
        )
        outer_limited=limited_derivative(
            -dydx[-1],axial_values[-1],self.rface-self.vr[-1]
        )
        origin_c=origin_limited/(2*self.r1)
        origin_a=axial_values[0]-origin_c*self.r1**2
        self.boundary_coefficients=(origin_a,origin_c,axial_values[0],origin_limited)
        self.boundary_positive=bool(np.min(origin_a)>=0.0)
        self.unconstrained_origin=(
            axial_values[0]-dydx[0]*self.r1/2
        )
        return None

    def setup_radial(self):
        axial_values=self._axial_values(self.x_points)
        original=PchipInterpolator(
            self.vr,axial_values,axis=0,extrapolate=False
        )
        dydx=original.derivative(1)(self.vr)
        dydx=np.asarray(dydx)
        original_dydx=dydx.copy()

        origin_limited=limited_derivative(
            dydx[0],axial_values[0],self.r1
        )
        outer_inward=-dydx[-1]
        outer_limited=limited_derivative(
            outer_inward,axial_values[-1],self.rface-self.vr[-1]
        )
        dydx[0]=origin_limited
        dydx[-1]=-outer_limited
        self.radial_spline=CubicHermiteSpline(
            self.vr,axial_values,dydx,axis=0,extrapolate=False
        )

        origin_F=axial_values[0]
        origin_D=origin_limited
        origin_c=origin_D/(2*self.r1)
        origin_a=origin_F-origin_c*self.r1**2
        self.unconstrained_origin=origin_F-original_dydx[0]*self.r1/2

        outer_h=self.rface-self.vr[-1]
        outer_F=axial_values[-1]
        outer_D=outer_limited
        outer_c=outer_D/(2*outer_h)
        outer_a=outer_F-outer_D*outer_h/2+outer_D/(2*outer_h)*self.rface**2
        outer_b=-outer_D*self.rface/outer_h

        self.origin_coeff=(origin_a,origin_c)
        self.outer_coeff=(outer_a,outer_b,outer_c)
        self.boundary_coefficients=(origin_a,origin_c,origin_F,origin_D)
        self.origin_positive=np.min(origin_a)>=0.0
        outer_boundary=outer_F-outer_c*outer_h**2
        self.outer_positive=np.min(outer_boundary)>=0.0
        self.boundary_positive=bool(
            self.origin_positive and self.outer_positive
        )
        self.boundary_records.extend([
            {"boundary":"radial_origin","distance":self.r1,
             "original":original_dydx[0].copy(),"limited":origin_limited.copy(),
             "node_value":axial_values[0].copy()},
            {"boundary":"outer_radial","distance":outer_h,
             "original":(-original_dydx[-1]).copy(),"limited":outer_limited.copy(),
             "node_value":axial_values[-1].copy()},
        ])

    def reconstruct_axial(self,x):
        if x<self.vx[0]:
            hl=self.vx[0]-self.xleft
            s=x-self.xleft
            F=self.f[:,0]
            D=self.axial_dydx[:,0]
            return F+D/(2*hl)*(s*s-hl*hl)
        if x>self.vx[-1]:
            hr=self.xright-self.vx[-1]
            s=self.xright-x
            F=self.f[:,-1]
            D=-self.axial_dydx[:,-1]
            return F+D/(2*hr)*(s*s-hr*hr)
        return np.asarray(self.axial_spline(x),dtype=float)

    def reconstruct(self,r,x):
        axial=self.reconstruct_axial(x)
        if r<self.r1:
            F=axial[0]
            if hasattr(self,"radial_spline"):
                pass
            original=PchipInterpolator(
                self.vr,axial[:,None],axis=0,extrapolate=False
            )
            D=limited_derivative(
                float(original.derivative(1)(self.r1)[0]),
                F,
                self.r1,
            )
            c=D/(2*self.r1)
            a=F-c*self.r1**2
            return float(a+c*r*r)
        if r>self.vr[-1]:
            h=self.rface-self.vr[-1]
            F=axial[-1]
            original=PchipInterpolator(
                self.vr,axial[:,None],axis=0,extrapolate=False
            )
            D=limited_derivative(
                -float(original.derivative(1)(self.vr[-1])[0]),
                F,
                h,
            )
            s=self.rface-r
            return float(F+D/(2*h)*(s*s-h*h))
        original=PchipInterpolator(
            self.vr,axial[:,None],axis=0,extrapolate=False
        )
        dydx=original.derivative(1)(self.vr)
        dydx=np.asarray(dydx).reshape(-1)
        D0=limited_derivative(dydx[0],axial[0],self.r1)
        Dout=limited_derivative(-dydx[-1],axial[-1],self.rface-self.vr[-1])
        dydx[0]=D0
        dydx[-1]=-Dout
        return float(CubicHermiteSpline(
            self.vr,axial,dydx,extrapolate=False
        )(r))

    def moments(self):
        started=time.perf_counter()
        self.setup_radial()
        setup_time=time.perf_counter()-started

        density=flux=radial=axial=0.0
        origin_particle=origin_radial=0.0
        a,c=self.origin_coeff
        for j,x in enumerate(self.x_points):
            wx=self.x_weights[j]
            aj=float(a[j]);cj=float(c[j])
            particle=2*np.pi*(aj*self.r1**2/2+cj*self.r1**4/4)*wx
            radial_particle=2*np.pi*(aj*self.r1**4/4+cj*self.r1**6/6)*wx
            density+=particle
            origin_particle+=particle
            flux+=particle*x
            radial+=radial_particle
            origin_radial+=radial_particle
            axial+=particle*x*x

        rr=self.r_interior[:,None]
        wx=self.x_weights[None,:]
        values=self.radial_spline(self.r_interior)
        weight=2*np.pi*rr*self.r_interior_weights[:,None]*wx
        density+=float(np.sum(weight*values))
        flux+=float(np.sum(weight*values*self.xx))
        radial+=float(np.sum(weight*values*rr**2))
        axial+=float(np.sum(weight*values*self.xx**2))

        ra=self.r_outer[:,None]
        A,B,C=self.outer_coeff
        values=np.empty((self.r_outer.size,self.x_points.size),dtype=float)
        for j in range(self.x_points.size):
            aj=float(A[j]);bj=float(B[j]);cj=float(C[j])
            values[:,j]=aj+bj*ra[:,0]+cj*ra[:,0]**2
        weight=2*np.pi*ra*self.r_outer_weights[:,None]*wx
        density+=float(np.sum(weight*values))
        flux+=float(np.sum(weight*values*self.xx))
        radial+=float(np.sum(weight*values*ra**2))
        axial+=float(np.sum(weight*values*self.xx**2))

        return density,flux,radial,axial,{
            "grid_setup_seconds":self.grid_setup_seconds,
            "coefficient_seconds":self.coefficient_seconds,
            "setup_boundary_seconds":setup_time,
            "integration_seconds":0.0,
            "origin_particle":origin_particle,
            "origin_radial_moment":origin_radial,
        }


FacePCHIP = LimitedFacePCHIP


def distribution_error(f, vr, vx, vdiff, exact, candidate, order=12):
    r_intervals=np.vstack((
        [0.0,vr[0]],
        np.column_stack((vr[:-1],vr[1:])),
        [vr[-1],vdiff.vr_right_bound[-1]],
    ))
    x_intervals=np.vstack((
        [vdiff.vx_left_bound[0],vx[0]],
        np.column_stack((vx[:-1],vx[1:])),
        [vx[-1],vdiff.vx_right_bound[-1]],
    ))
    numerator=denominator=0.0
    for r0,r1 in r_intervals:
        rr,rw=gauss_legendre(r0,r1,order)
        for x0,x1 in x_intervals:
            xx,xw=gauss_legendre(x0,x1,order)
            for i,r in enumerate(rr):
                for j,x in enumerate(xx):
                    weight=2*np.pi*r*rw[i]*xw[j]
                    exact_value=float(exact(np.array([r]),np.array([x]))[0,0])
                    if candidate=="center":
                        ir=int(np.argmin(abs(vr-r)))
                        jx=int(np.argmin(abs(vx-x)))
                        value=float(f[ir,jx])
                    else:
                        value=candidate.reconstruct(r,x)
                    numerator+=weight*abs(value-exact_value)
                    denominator+=weight*exact_value
    return numerator/denominator


def segment_extrema(coefficients,nodes,k,line):
    """Correct descending-order Hermite polynomial extrema over [0,width]."""
    p=coefficients[:,k,line]
    width=float(nodes[k+1]-nodes[k])
    candidates=[0.0,width]
    roots=np.roots([3*p[0],2*p[1],p[2]])
    imaginary_tolerance=128*np.finfo(float).eps*max(1.0,width)
    for root in roots:
        t=float(root.real)
        if abs(root.imag)<=imaginary_tolerance and 0.0<t<width:
            candidates.append(t)
    values=[
        p[0]*t**3+p[1]*t**2+p[2]*t+p[3]
        for t in candidates
    ]
    locations=[
        float(nodes[k]+t)
        for t in candidates
    ]
    minimum_index=int(np.argmin(values))
    maximum_index=int(np.argmax(values))
    return {
        "minimum":float(values[minimum_index]),
        "minimum_location":locations[minimum_index],
        "maximum":float(values[maximum_index]),
        "maximum_location":locations[maximum_index],
        "width":width,
    }


def benchmark_lifecycle_strategies(f, vr, vx, vdiff, repeats=30):
    """Small isolated center/PCHIP moment-integration benchmark."""
    import time

    def timed(function):
        times=[]
        function()
        for _ in range(repeats):
            started=time.perf_counter()
            function()
            times.append((time.perf_counter()-started)*1000)
        return {
            "median_ms":float(statistics.median(times)),
            "p10_ms":float(np.percentile(times,10)),
            "p90_ms":float(np.percentile(times,90)),
        }

    center_density=lambda:center_moments(f,vr,vx,vdiff)[0]
    center_m4=lambda:center_moments(f,vr,vx,vdiff)

    pchip=LimitedFacePCHIP(f,vr,vx,vdiff)
    pchip_density=lambda:pchip.moments()[0]
    pchip_m4=lambda:pchip.moments()[:4]

    return {
        "center_density":timed(center_density),
        "center_m4":timed(center_m4),
        "pchip_density":timed(pchip_density),
        "pchip_m4":timed(pchip_m4),
        "pchip_scaled_m4":timed(
            lambda:[value*37.5 for value in pchip.moments()[:4]]
        ),
        "repeated_center_only_for_equivalent_m4":timed(center_m4),
    }


def main():
    import subprocess

    with np.load(CAPTURE) as z:
        vr=z["vr"].copy()
        vx=z["vx"].copy()
    vdiff=VSpace_Differentials(vr,vx)

    maxwell=normalized_maxwellian(vr,vx)
    depleted=(
        0.2+(vr[:,None]/vr[-1])**2
    )*np.ones((1,vx.size))
    asymmetric=(
        np.exp(-(vx[None,:]-0.8)**2)
        *(1.0+0.2*vr[:,None]/vr[-1])
    )
    nonseparable=(
        1.0+0.08*vr[:,None]+0.05*vx[None,:]
        +0.03*vr[:,None]*vx[None,:]
    )*np.exp(-(vr[:,None]**2+(vx[None,:]-0.03)**2))
    violation=np.maximum(
        1e-6+10*(vr[:,None]-vr[0]),1e-6
    )*np.ones((1,vx.size))

    distributions={
        "maxwellian":maxwell,
        "depleted":depleted,
        "asymmetric":asymmetric,
        "nonseparable":nonseparable,
        "positivity_violation":violation,
    }

    rows=[];positivity=[];benchmarks={}
    coefficient_export={}
    dense_export={}
    boundary_export={}
    for name,f in distributions.items():
        candidate=LimitedFacePCHIP(f,vr,vx,vdiff)
        raw=candidate.moments()
        axial_coefficient=candidate.axial_spline.c.copy()
        radial_coefficient=candidate.radial_spline.c.copy()
        axial_extrema=[]
        for k in range(axial_coefficient.shape[1]):
            for line in range(axial_coefficient.shape[2]):
                axial_extrema.append(segment_extrema(axial_coefficient,vx,k,line))
        radial_extrema=[]
        for k in range(radial_coefficient.shape[1]):
            for line in range(radial_coefficient.shape[2]):
                radial_extrema.append(segment_extrema(radial_coefficient,vr,k,line))
        coefficient_export[name]={
            "axial_coefficients":axial_coefficient.tolist(),
            "radial_coefficients":radial_coefficient.tolist(),
            "axial_extrema":axial_extrema,
            "radial_extrema":radial_extrema,
            "boundary_records":[
                {
                    key:(value.tolist() if isinstance(value,np.ndarray) else value)
                    for key,value in record.items()
                }
                for record in candidate.boundary_records
            ],
        }
        dense_r=np.linspace(0.0,vdiff.vr_right_bound[-1],201)
        dense_vx=np.linspace(vdiff.vx_left_bound[0],vdiff.vx_right_bound[-1],401)
        dense_values=np.empty((dense_r.size,dense_vx.size),dtype=float)
        candidate.x_points=dense_vx
        candidate.setup_radial()
        A,C=candidate.origin_coeff
        OA,OB,OC=candidate.outer_coeff
        for i,r in enumerate(dense_r):
            if r<candidate.r1:
                dense_values[i,:]=A+C*r*r
            elif r<=candidate.vr[-1]:
                dense_values[i,:]=candidate.radial_spline(r)
            else:
                dense_values[i,:]=OA+OB*r+OC*r*r
        dense_export[name]={
            "r":dense_r,
            "vx":dense_vx,
            "values":dense_values,
        }
        candidate._prepare_grid(4)
        density,flux,radial,axial=raw[:4]
        mean_vx=flux/density*VTH_MS
        mean_vr2=radial/density*VTH_MS**2
        mean_vx2=axial/density*VTH_MS**2
        parallel=MOLECULAR_MASS*(mean_vx2-mean_vx**2)/(CONST.Q)
        perpendicular=MOLECULAR_MASS*mean_vr2/(2*CONST.Q)
        scalar=(parallel+2*perpendicular)/3
        a,c,f1,d1=candidate.boundary_coefficients
        unconstrained=candidate.unconstrained_origin
        rows.append({
            "distribution":name,
            "raw_density":density,
            "raw_axial_flux_normalized":flux,
            "raw_radial_second_normalized":radial,
            "raw_axial_second_normalized":axial,
            "mean_vx_ms":mean_vx,
            "mean_vr2_ms2":mean_vr2,
            "mean_vx2_ms2":mean_vx2,
            "parallel_temperature_ev":parallel,
            "perpendicular_temperature_ev":perpendicular,
            "scalar_temperature_ev":scalar,
        })
        positivity.append({
            "distribution":name,
            "limited_origin_minimum":
                float(np.min(
                    a[:,None]+c[:,None]*np.linspace(0,vr[0],50)[None,:]**2
                )),
            "unconstrained_origin_minimum":
                float(np.min(unconstrained)) if unconstrained is not None else 0.0,
            "boundary_positive":bool(candidate.boundary_positive),
        })
        candidate.moments()
        repeats=[]
        for _ in range(30):
            start=time.perf_counter()
            candidate.moments()
            repeats.append((time.perf_counter()-start)*1000)
        benchmarks[name]={
            "median_ms":float(statistics.median(repeats)),
            "minimum_ms":float(np.min(repeats)),
            "maximum_ms":float(np.max(repeats)),
            "p10_ms":float(np.percentile(repeats,10)),
            "p90_ms":float(np.percentile(repeats,90)),
        }

    branch=subprocess.run(
        ["git","branch","--show-current"],capture_output=True,text=True,
        check=True,cwd=ROOT
    ).stdout.strip()
    head=subprocess.run(
        ["git","rev-parse","HEAD"],capture_output=True,text=True,
        check=True,cwd=ROOT
    ).stdout.strip()
    benchmark_report={}
    for name,f in distributions.items():
        benchmark_report[name]=benchmark_lifecycle_strategies(
            f,vr,vx,vdiff,repeats=30
        )
    report={
        "branch":branch,"starting_commit":head,
        "mass_conventions":{
            "mu":2,"mol":2,"reference_mass_kg":REFERENCE_MASS,
            "molecular_mass_kg":MOLECULAR_MASS,
        },
        "grid":{
            "vr":vr.tolist(),"vx":vx.tolist(),
            "vr_nodes":int(vr.size),"vx_nodes":int(vx.size),
            "vr_left_bound":vdiff.vr_left_bound.tolist(),
            "vr_right_bound":vdiff.vr_right_bound.tolist(),
            "vx_left_bound":vdiff.vx_left_bound.tolist(),
            "vx_right_bound":vdiff.vx_right_bound.tolist(),
        },
        "moments":rows,
        "positivity":positivity,
        "benchmarks":benchmarks,
        "lifecycle_benchmark":benchmark_report,
        "coefficient_extrema":coefficient_export,
        "known_limitations":[
            "The quadratic limiter preserves boundary quadratic positivity.",
            "No general theorem certifies positivity of every modified adjacent Hermite cubic.",
            "This implementation does not claim compensation or transport positivity.",
        ],
    }
    OUTPUT.mkdir(parents=True,exist_ok=True)
    (OUTPUT/"quadrature_comparison.json").write_text(
        json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    with (OUTPUT/"moments.csv").open("w",newline="",encoding="utf-8") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
    with (OUTPUT/"positivity.csv").open("w",newline="",encoding="utf-8") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(positivity[0]))
        writer.writeheader();writer.writerows(positivity)
    with (OUTPUT/"performance.csv").open("w",newline="",encoding="utf-8") as handle:
        writer=csv.DictWriter(handle,fieldnames=[
            "distribution","median_ms","minimum_ms","maximum_ms","p10_ms","p90_ms"
        ])
        writer.writeheader()
        for name,values in benchmarks.items():
            writer.writerow({"distribution":name,**values})
    with (OUTPUT/"lifecycle_benchmark.json").open("w",encoding="utf-8") as handle:
        json.dump(benchmark_report,handle,indent=2,allow_nan=False)
    lifecycle_rows=[]
    for distribution,strategies in benchmark_report.items():
        for strategy,values in strategies.items():
            lifecycle_rows.append({"distribution":distribution,"strategy":strategy,**values})
    with (OUTPUT/"lifecycle_benchmark.csv").open("w",newline="",encoding="utf-8") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(lifecycle_rows[0]))
        writer.writeheader();writer.writerows(lifecycle_rows)
    np.savez_compressed(
        OUTPUT/"pchip_reproducibility.npz",
        vr=vr,vx=vx,
        vr_left_bound=vdiff.vr_left_bound,
        vr_right_bound=vdiff.vr_right_bound,
        vx_left_bound=vdiff.vx_left_bound,
        vx_right_bound=vdiff.vx_right_bound,
        maxwellian=maxwell,
        depleted=depleted,
        asymmetric=asymmetric,
        nonseparable=nonseparable,
        positivity_violation=violation,
        dense_r=dense_export["maxwellian"]["r"],
        dense_vx=dense_export["maxwellian"]["vx"],
        **{
            f"{name}_dense_reconstruction":
                export["values"]
            for name,export in dense_export.items()
        },
        **{
            f"{name}_axial_coefficients":
                np.asarray(export["axial_coefficients"])
            for name,export in coefficient_export.items()
        },
        **{
            f"{name}_radial_coefficients":
                np.asarray(export["radial_coefficients"])
            for name,export in coefficient_export.items()
        },
        boundary_records_json=json.dumps(coefficient_export,allow_nan=False),
        **{
            f"{name}_axial_extrema":
                np.asarray([
                    [item["minimum"],item["minimum_location"],
                     item["maximum"],item["maximum_location"],item["width"]]
                    for item in export["axial_extrema"]
                ],dtype=float)
            for name,export in coefficient_export.items()
        },
        **{
            f"{name}_radial_extrema":
                np.asarray([
                    [item["minimum"],item["minimum_location"],
                     item["maximum"],item["maximum_location"],item["width"]]
                    for item in export["radial_extrema"]
                ],dtype=float)
            for name,export in coefficient_export.items()
        },
    )
    fig,axis=plt.subplots(figsize=(8,4))
    axis.bar(list(benchmarks),[benchmarks[n]["median_ms"] for n in benchmarks])
    axis.set_ylabel("Median ms")
    axis.tick_params(axis="x",rotation=30)
    fig.tight_layout()
    fig.savefig(OUTPUT/"pchip_profiles_and_timing.png",dpi=160)
    plt.close(fig)
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
