"""Admissibility audit for NUM-011 face preflight on production-style grids."""

import csv
import json
from pathlib import Path

import numpy as np

from KN1DPy.kinetic_mesh import KineticMesh
from KN1DPy.make_dvr_dvx import VSpace_Differentials


OUTPUT = Path(__file__).resolve().parents[1] / "Results" / "num011_admissible_preflight"


def faces(diff, radial):
    return (diff.vr_left_bound, diff.vr_right_bound) if radial else (diff.vx_left_bound, diff.vx_right_bound)


def overlap(source, destination, radial, ratio):
    if radial:
        source_faces = (source.vr_left_bound, source.vr_right_bound)
        destination_faces = (ratio*destination.vr_left_bound, ratio*destination.vr_right_bound)
    else:
        source_faces = (source.vx_left_bound, source.vx_right_bound)
        destination_faces = (ratio*destination.vx_left_bound, ratio*destination.vx_right_bound)
    left = np.maximum(destination_faces[0][:,None], source_faces[0][None,:])
    right = np.minimum(destination_faces[1][:,None], source_faces[1][None,:])
    return np.any(right > left)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    rows = []
    temperatures = ((1.0,), (10.0,), (100.0,), (1.0,4.0), (1.0,100.0),
                    (10.0,100.0), (1.0,10.0,100.0))
    for nv_source in (4,8,10,16,32):
        for nv_destination in (4,8,10,16,32):
            for temperature_source in temperatures:
                source_mesh = KineticMesh.__new__(KineticMesh)
                vx_source, vr_source, tnorm_source = source_mesh.create_vr_vx_mesh(
                    nv_source, np.asarray(temperature_source), E0=np.array([0.0]))
                for temperature_destination in temperatures:
                    destination_mesh = KineticMesh.__new__(KineticMesh)
                    vx_destination, vr_destination, tnorm_destination = destination_mesh.create_vr_vx_mesh(
                        nv_destination, np.asarray(temperature_destination),
                        E0=np.array([0.0]))
                    source_diff = VSpace_Differentials(vr_source, vx_source)
                    destination_diff = VSpace_Differentials(vr_destination, vx_destination)
                    ratio = np.sqrt(tnorm_destination/tnorm_source)
                    radial_overlap = overlap(source_diff,destination_diff,True,ratio)
                    axial_overlap = overlap(source_diff,destination_diff,False,ratio)
                    radial_centers = np.any((ratio*vr_destination >= vr_source.min()) &
                                            (ratio*vr_destination <= vr_source.max()))
                    axial_centers = np.any((ratio*vx_destination >= vx_source.min()) &
                                           (ratio*vx_destination <= vx_source.max()))
                    rows.append({
                        "nv_source":nv_source,"nv_destination":nv_destination,
                        "temperature_source":",".join(map(str,temperature_source)),
                        "temperature_destination":",".join(map(str,temperature_destination)),
                        "tnorm_source":tnorm_source,"tnorm_destination":tnorm_destination,
                        "ratio":ratio,"radial_overlap":radial_overlap,
                        "axial_overlap":axial_overlap,
                        "radial_center_overlap":radial_centers,
                        "axial_center_overlap":axial_centers,
                        "counterexample":radial_overlap and axial_overlap and
                                         (not radial_centers or not axial_centers),
                    })
    counterexamples=[row for row in rows if row["counterexample"]]
    OUTPUT.mkdir(parents=True,exist_ok=True)
    with (OUTPUT/"production_grid_preflight.csv").open("w",newline="",encoding="utf-8") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    summary={
        "cases":int(len(rows)),
        "counterexamples":int(len(counterexamples)),
        "radial_overlap_false":int(sum(not row["radial_overlap"] for row in rows)),
        "axial_overlap_false":int(sum(not row["axial_overlap"] for row in rows)),
        "radial_center_overlap_true":int(sum(row["radial_center_overlap"] for row in rows)),
        "axial_center_overlap_true":int(sum(row["axial_center_overlap"] for row in rows)),
    }
    (OUTPUT/"production_grid_preflight_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    main()
