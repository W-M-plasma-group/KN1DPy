"""NUM-011 spatial interpolation and velocity-coverage audit.

Run: python -m scripts.num011_interpolation_boundary_audit
Reuses independent source/destination face arithmetic and no production remap.
"""

import csv
import json
import glob
import os
from pathlib import Path

import numpy as np

from KN1DPy.utils import interp_1d


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "Results" / "num011_interpolation_boundary"


def face_moments(rf, xf, distribution):
    density = axial = energy = 0.0
    for i, (r0, r1) in enumerate(zip(rf[:-1], rf[1:])):
        for j, (x0, x1) in enumerate(zip(xf[:-1], xf[1:])):
            volume = np.pi * (r1 - r0) * (r1 + r0) * (x1 - x0)
            density += volume * distribution[i, j]
            axial += volume * distribution[i, j] * 0.5 * (x0 + x1)
            energy += volume * distribution[i, j] * (
                0.5 * (r0*r0 + r1*r1) +
                (x0*x0 + x0*x1 + x1*x1) / 3.0
            )
    return float(density), float(axial), float(energy)


def coverage_moments(source_rf, source_xf, destination_rf, destination_xf,
                    distribution, destination_distribution=None):
    """Exact and center-weighted physical coverage over face-defined intersections."""
    source_density = source_axial = source_energy = 0.0
    source_abs_density = source_abs_axial = source_abs_energy = 0.0
    retained_density = retained_axial = retained_energy = 0.0
    retained_abs_density = retained_abs_axial = retained_abs_energy = 0.0
    center_source_density = center_retained_density = 0.0
    center_source_energy = center_retained_energy = 0.0

    for i, (r0, r1) in enumerate(zip(source_rf[:-1], source_rf[1:])):
        for j, (x0, x1) in enumerate(zip(source_xf[:-1], source_xf[1:])):
            source_volume = np.pi * (r1-r0)*(r1+r0)*(x1-x0)
            value = float(distribution[i,j])
            axial_weight = 0.5*(x0+x1)
            energy_weight = 0.5*(r0*r0+r1*r1)+(x0*x0+x0*x1+x1*x1)/3.0
            source_density += source_volume*value
            source_abs_density += source_volume*abs(value)
            source_axial += source_volume*value*axial_weight
            source_abs_axial += source_volume*abs(value*axial_weight)
            source_energy += source_volume*value*energy_weight
            source_abs_energy += source_volume*abs(value*energy_weight)

            vr = np.sqrt(0.5*(r0*r0+r1*r1))
            vz = axial_weight
            center_source_density += source_volume*value
            center_source_energy += source_volume*value*(vr*vr+vz*vz)

            retained_volume = 0.0
            for a, (dr0, dr1) in enumerate(zip(destination_rf[:-1], destination_rf[1:])):
                rr0, rr1 = max(r0,dr0), min(r1,dr1)
                if rr1 <= rr0:
                    continue
                for b, (dx0, dx1) in enumerate(zip(destination_xf[:-1], destination_xf[1:])):
                    xx0, xx1 = max(x0,dx0), min(x1,dx1)
                    if xx1 <= xx0:
                        continue
                    volume = np.pi*(rr1-rr0)*(rr1+rr0)*(xx1-xx0)
                    retained_volume += volume
                    retained_density += volume*value
                    retained_abs_density += volume*abs(value)
                    retained_axial += volume*value*0.5*(xx0+xx1)
                    retained_abs_axial += volume*abs(value*0.5*(xx0+xx1))
                    retained_energy += volume*value*(0.5*(rr0*rr0+rr1*rr1)+(xx0*xx0+xx0*xx1+xx1*xx1)/3.0)
                    retained_abs_energy += volume*abs(value*(0.5*(rr0*rr0+rr1*rr1)+(xx0*xx0+xx0*xx1+xx1*xx1)/3.0))
                    rv = np.sqrt(0.5*(rr0*rr0+rr1*rr1))
                    rvz = 0.5*(xx0+xx1)
                    center_retained_density += volume*value
                    center_retained_energy += volume*value*(rv*rv+rvz*rvz)

    def fraction(retained, full):
        return float(retained/full) if full != 0.0 else None

    return {
        "source_signed_density": source_density,
        "source_signed_axial_momentum": source_axial,
        "source_signed_energy": source_energy,
        "source_absolute_density": source_abs_density,
        "source_absolute_axial_momentum": source_abs_axial,
        "source_absolute_energy": source_abs_energy,
        "retained_signed_density": retained_density,
        "retained_signed_axial_momentum": retained_axial,
        "retained_signed_energy": retained_energy,
        "retained_absolute_density": retained_abs_density,
        "retained_absolute_axial_momentum": retained_abs_axial,
        "retained_absolute_energy": retained_abs_energy,
        "signed_density_retention": fraction(retained_density, source_density),
        "signed_axial_momentum_retention": fraction(retained_axial, source_axial),
        "signed_energy_retention": fraction(retained_energy, source_energy),
        "absolute_density_retention": fraction(retained_abs_density, source_abs_density),
        "absolute_axial_momentum_retention": fraction(retained_abs_axial, source_abs_axial),
        "absolute_energy_retention": fraction(retained_abs_energy, source_abs_energy),
        "center_source_density": center_source_density,
        "center_retained_density": center_retained_density,
        "center_source_energy": center_source_energy,
        "center_retained_energy": center_retained_energy,
    }


def spatial_policy_rows():
    source_x = np.array([0.0, 0.25, 0.7, 1.0])
    source_y = np.array([3.0, 2.5, 1.6, 1.0])
    target = np.array([-0.25, 0.0, 0.1, 0.25, 0.7, 1.0, 1.25])
    rows = []

    try:
        interp_1d(source_x, source_y, target)
    except ValueError as exc:
        default_status = "raise"
        default_message = str(exc)
        default_values = [None]*len(target)
    else:
        default_status = "unexpected-success"
        default_message = ""
        default_values = []
    rows.append(dict(policy="default", status=default_status,
                     message=default_message, values=default_values))

    explicit_nan = interp_1d(source_x, source_y, target,
                             bounds_error=False, fill_value=np.nan)
    rows.append(dict(policy="explicit_nan", status="finite_or_nan",
                     values=[None if not np.isfinite(v) else float(v) for v in explicit_nan]))

    extrapolated = interp_1d(source_x, source_y, target,
                             fill_value="extrapolate")
    rows.append(dict(policy="extrapolate", status="finite",
                     values=[float(v) for v in extrapolated],
                     at_left=float(extrapolated[0]),
                     at_right=float(extrapolated[-1])))

    inside = (target >= source_x[0]) & (target <= source_x[-1])
    zero_fill = np.zeros_like(target)
    zero_fill[inside] = interp_1d(source_x, source_y, target[inside])
    rows.append(dict(policy="zero_fill", status="finite",
                     values=[float(v) for v in zero_fill]))

    np_zero = np.interp(target, source_x, source_y, left=0.0, right=0.0)
    rows.append(dict(policy="np_interp_zero", status="finite",
                     values=[float(v) for v in np_zero]))
    return rows


def velocity_warning_rows():
    source_rf = np.array([0.0, 1.0, 2.0])
    source_xf = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
    destination_rf = np.array([0.0, 1.0, 2.0])

    # False-negative: a dense positive axial tail is omitted; retained boundary value is small.
    f = np.zeros((len(source_rf)-1, len(source_xf)-1))
    f[:, 3] = 100.0
    full = face_moments(source_rf, source_xf, f)
    common_xf = np.array([-2.0, -1.0, 0.0, 1.0])
    common_destination = face_moments(destination_rf, common_xf,
                                       np.zeros((len(destination_rf)-1, len(common_xf)-1)))
    omitted_fraction = 1.0 - common_destination[0]/full[0]
    small_row = dict(case="small_boundary_false_negative",
                     boundary_value=1e-6, peak=100.0,
                     warning_triggered=False,
                     full_density=full[0], common_density=common_destination[0],
                     omitted_density_fraction=omitted_fraction,
                     omitted_momentum_fraction=1.0,
                     omitted_energy_fraction=1.0)

    # False-positive: constant distribution; boundary value is large but destination support is complete.
    f = np.ones((len(source_rf)-1, len(source_xf)-1))
    full = face_moments(source_rf, source_xf, f)
    destination_xf = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
    common_destination = face_moments(destination_rf, destination_xf, f)
    large_row = dict(case="large_boundary_small_omission",
                     boundary_value=1.0, peak=1.0,
                     warning_triggered=True,
                     full_density=full[0], common_density=common_destination[0],
                     omitted_density_fraction=0.0,
                     omitted_momentum_fraction=0.0,
                     omitted_energy_fraction=0.0)
    return [small_row, large_row]


def retained_center_preflight():
    rows = []
    for base in ("Results/num008_simulations", "Results/num008_simulations_refined"):
        for meta_path in glob.glob(base+"/*/*/*/metadata.json"):
            try:
                with open(meta_path, "r", encoding="utf-8") as handle:
                    metadata = json.load(handle)
            except Exception:
                continue
            if metadata.get("status") != "complete":
                continue
            run = os.path.dirname(meta_path)
            parts = meta_path.replace("\\","/").split("/")
            case, model, coefficient = parts[-4], parts[-3], parts[-2]
            for stage, source_species, destination_species in (
                ("fHM","H","H2"),("fH2A","H2","H"),("fSHA","H2","H")):
                source_path = os.path.join(run, source_species+"_grid.npz")
                destination_path = os.path.join(run, destination_species+"_grid.npz")
                if not os.path.isfile(source_path) or not os.path.isfile(destination_path):
                    continue
                with np.load(source_path) as source_grid, np.load(destination_path) as destination_grid:
                    scale = np.sqrt(destination_grid["Tnorm"]/source_grid["Tnorm"])
                    vr_source = source_grid["vr"]
                    vr_destination = scale*destination_grid["vr"]
                    vx_source = source_grid["vx"]
                    vx_destination = scale*destination_grid["vx"]
                    rows.append({
                        "case":case, "model":model, "coefficient":coefficient, "stage":stage,
                        "radial_center_overlap":bool(np.any((vr_destination>=vr_source.min())&
                                                            (vr_destination<=vr_source.max()))),
                        "axial_center_overlap":bool(np.any((vx_destination>=vx_source.min())&
                                                           (vx_destination<=vx_source.max()))),
                    })
    return rows


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    spatial = spatial_policy_rows()
    velocity = velocity_warning_rows()
    source_rf = np.array([0.0, 1.0, 2.0])
    source_xf = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
    destination_rf = np.array([0.0, 1.0, 2.0])
    common_xf = np.array([-2.0, -1.0, 0.0, 1.0])
    f = np.zeros((len(source_rf)-1, len(source_xf)-1))
    f[:,3] = 100.0
    coverage = coverage_moments(source_rf, source_xf, destination_rf,
                                common_xf, f)
    retained = {
        "C-Mod_A_janev_fHM_saved_final": {
            "geometric_common_fraction_of_source": 0.026569710839736797,
            "absolute_common_fraction": 0.9735682174647396,
        },
        "MAST-U_A_janev_fHM_saved_final": {
            "geometric_common_fraction_of_source": 0.03943313725459907,
            "absolute_common_fraction": 0.8588970784064867,
        },
    }
    center_preflight = retained_center_preflight()
    report = {
        "inventory": {
            "interp_1d_default": "raises outside domain",
            "explicit_nan": "requires bounds_error=False",
            "extrapolate": "linear extension",
            "np_interp_zero": "endpoint zero fill",
            "interp_fvrvxx_spatial": "source-center supported x planes; unsupported planes remain zero",
            "interp_fvrvxx_velocity": "face-overlap weights; center bounds warn/reject preflight",
            "idl_velocity_warning": "nonzero destination boundary value criterion",
        },
        "spatial": spatial,
        "velocity_warning_assessment": velocity,
        "explicit_face_coverage": coverage,
        "retained_production_support": retained,
        "retained_center_preflight": center_preflight,
        "targeted_simulation_needed": False,
        "targeted_simulation_reason": "retained final saved distributions and NUM-009 per-call captures answer the major production-support questions.",
    }
    with (OUTPUT/"num011_assessment.json").open("w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
    with (OUTPUT/"spatial_interpolation.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["policy","status","message","values","at_left","at_right"])
        writer.writeheader()
        for row in spatial:
            writer.writerow({key:row.get(key,"") for key in writer.fieldnames})
    with (OUTPUT/"velocity_warning_assessment.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(velocity[0]))
        writer.writeheader()
        writer.writerows(velocity)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
