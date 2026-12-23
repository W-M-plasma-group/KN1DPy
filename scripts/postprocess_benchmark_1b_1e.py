"""Post-process retained 1B-1E benchmark runs without rerunning the solver."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "Results" / "production_distribution_benchmarks"

if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


INVENTORY = {
    "D1": ("kn1d.py:263-270", "Molecular wall seed density/flux", "C-Mod standard 1; MAST-U standard 1"),
    "D2": ("kn1d.py:303-317", "Molecular wall Maxwellian density/mean/temperature", "C-Mod 1; MAST-U 1"),
    "D3": ("kinetic_h.py:389-390", "Atomic initial density", "C-Mod 59 spatial planes; MAST-U 204"),
    "D4": ("kinetic_h.py:483-484", "Atomic H first-flight density", "C-Mod 9 outer passes; MAST-U 6"),
    "D5": ("kinetic_h.py:499-501", "Atomic H outer-pass/final density", "C-Mod 9; MAST-U 6"),
    "D6": ("kinetic_h.py:610-612", "Atomic H flux/mean velocity", "Measured at H result and selected inner passes"),
    "D7": ("kinetic_h.py:625-627", "Atomic H pressure/temperature", "Final/iteration moment"),
    "D8": ("kinetic_h.py:634-646", "Atomic H stress/heat moments", "Final result compilation"),
    "D9": ("kinetic_h.py:665-690", "Atomic source/RHS moments", "Excluded initially"),
    "D10": ("kinetic_h.py:738-748", "Atomic elastic-frequency moments", "Excluded"),
    "D11": ("kinetic_h.py:769-782", "Atomic H-H elastic moments", "Excluded"),
    "D12": ("kinetic_h.py:875-878", "Atomic shifted-Maxwellian targets", "C-Mod instrumented 1319; MAST-U 953"),
    "D13": ("kinetic_h.py:927-929", "Atomic boundary flux", "One boundary scaling event"),
    "D14": ("kinetic_h.py:987-988", "Atomic fi_hat Maxwellian normalization", "C-Mod 1; MAST-U 1"),
    "D15": ("kinetic_h.py:1420-1432", "Diagnostic atomic Maxwellian moments", "Diagnostic only"),
    "D16": ("kinetic_h.py:582", "Atomic generation density", "Per generation/outer pass"),
    "D17": ("kinetic_h.py:1473-1497", "Atomic collision conservation diagnostics", "Compute-errors only"),
    "D18": ("kinetic_h2.py:398-399", "Molecular H2 initial/final density", "C-Mod 52 planes; MAST-U 147"),
    "D19": ("kinetic_h2.py:498", "H2 first-flight density", "C-Mod 9 outer passes; MAST-U 6"),
    "D20": ("kinetic_h2.py:623-645", "H2 density/flux/pressure/temperature", "Every outer pass"),
    "D21": ("kinetic_h2.py:684-695", "H2 stress/heat moments", "Final result compilation"),
    "D22": ("kinetic_h2.py:710-732", "H2 source/RHS moments", "Excluded initially"),
    "D23": ("kinetic_h2.py:597-598", "H2 generation density", "C-Mod instrumented 84; MAST-U 41"),
    "D24": ("kinetic_h2.py:786-831", "H2 elastic-frequency moments", "Excluded"),
    "D25": ("kinetic_h2.py:942-945", "H2 shifted-Maxwellian targets", "C-Mod instrumented 254; MAST-U 127"),
    "D26": ("kinetic_h2.py:1084-1098", "H2 diagnostic Maxwellian moments", "Diagnostic only"),
    "D27": ("kinetic_h2.py:1113-1123", "Atomic source fSH moments", "C-Mod 180; MAST-U 3264 remap compensation calls"),
    "D28": ("kinetic_h2.py:1245-1248", "Molecular wall boundary flux", "C-Mod 1; MAST-U 1"),
    "D29": ("kinetic_h2.py:1729-1753", "H2 collision conservation diagnostics", "Compute-errors only"),
    "D30": ("create_shifted_maxwellian.py:69-94", "Shifted-Maxwellian compensation moments", "C-Mod 90927 calls; MAST-U 212789"),
    "D31": ("create_shifted_maxwellian.py:278-283", "Shifted-Maxwellian density normalization", "C-Mod 90927 outputs; MAST-U 212789"),
    "D32": ("interp_fvrvxx.py:462-487", "Remap source density/momentum/energy", "C-Mod 27 remaps; MAST-U 18"),
    "D33": ("interp_fvrvxx.py:491-504", "Remap destination compensation moments", "C-Mod fH2A 243/fSHA 180/fHM 1609; MAST-U fH2A 2719/fSHA 3264/fHM 1687"),
    "D34": ("interp_fvrvxx.py:508-556", "Remap density rescaling", "C-Mod 27; MAST-U 18"),
    "D35": ("interp_fvrvxx.py:180-238", "Coverage diagnostics", "Disabled in production benchmarks"),
}


def instrumented_counts(case, mode):
    run = OUTPUT / case.replace("-", "_") / mode
    audit_path = run / "audit.json"
    if not audit_path.exists():
        return {}
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    return audit.get("counts", {})


def center_moments_npz(run, species):
    suffix = "H" if species == "H" else "H2"
    with np.load(run/"raw"/f"KN1D_{suffix}.npz") as data:
        f=data[f"f{suffix}"].copy()
        n=data[f"n{suffix}"].copy()
        flux=data[f"Gammax{suffix}"].copy()
    with np.load(run/f"{species}_grid.npz") as grid:
        vr=grid["vr"].copy()
        vx=grid["vx"].copy()
        vth=float(grid["vth"])
        x=grid["x"].copy()
    from KN1DPy.make_dvr_dvx import VSpace_Differentials
    vdiff=VSpace_Differentials(vr,vx)
    density=np.sum(
        vdiff.dvr_vol[:,None,None]*f*vdiff.dvx[None,:,None],
        axis=(0,1),
    )
    return {
        "density_m3":n,
        "particle_flux_m2_s":flux,
        "minimum":float(np.min(f)),
        "negative_cell_fraction":float(np.mean(f<0)),
        "negative_particle_weight_fraction":float(
            np.sum(np.minimum(f,0)*vdiff.volume[:,:,None])
            /np.sum(np.abs(f)*vdiff.volume[:,:,None])
        ),
        "shape":list(f.shape),
    }


def compensation_rows(run, case, mode):
    rows=[]
    for path in sorted(run.glob("first_compensation_*.npz")):
        with np.load(path) as z:
            before=z["before"].copy()
            after=z["after"].copy()
            vr=z["vr"].copy()
            vx=z["vx"].copy()
            volume=z["volume"].copy()
            vth=float(z["vth"])
            target_vx=float(z["target_vx"])
            target_energy=float(z["target_energy"])
            nb=float(z["nb"])
        before_density=np.sum(before*volume)/nb
        after_density=np.sum(after*volume)/nb
        before_vx=vth*np.sum(before*volume*vx[None,:])/nb/before_density
        after_vx=vth*np.sum(after*volume*vx[None,:])/nb/after_density
        before_e=vth**2*np.sum(before*volume*(vr[:,None]**2+vx[None,:]**2))/nb/before_density
        after_e=vth**2*np.sum(after*volume*(vr[:,None]**2+vx[None,:]**2))/nb/after_density
        rows.append({
            "case":case,"mode":mode,"event":path.stem,
            "negative_before":int(np.count_nonzero(before<0)),
            "negative_after":int(np.count_nonzero(after<0)),
            "minimum_after":float(np.min(after)),
            "target_vx_m_s":target_vx,
            "achieved_vx_m_s":after_vx,
            "target_mean_squared_m2_s2":target_energy,
            "achieved_mean_squared_m2_s2":after_e,
        })
    return rows


def remapping_rows(run, case, mode):
    rows=[]
    for suffix in ("fH2A","fSHA","fHM"):
        for path in run.glob(f"first_compensation_{suffix}.npz"):
            with np.load(path) as z:
                before=z["before"].copy()
                after=z["after"].copy()
                vr=z["vr"].copy()
                vx=z["vx"].copy()
                volume=z["volume"].copy()
                vth=float(z["vth"])
                target_vx=float(z["target_vx"])
                target_energy=float(z["target_energy"])
                nb=float(z["nb"])
            rows.append({
                "case":case,"mode":mode,"stage":suffix,
                "negative_before":int(np.count_nonzero(before<0)),
                "negative_after":int(np.count_nonzero(after<0)),
                "minimum_after":float(np.min(after)),
                "target_vx":target_vx,
                "target_energy":target_energy,
            })
    return rows


def main():
    rows = []
    snapshot_rows = []
    for case in ("C-Mod", "MAST-U"):
        for mode in ("standard", "instrumented"):
            run = OUTPUT / case.replace("-", "_") / mode
            if not run.exists():
                continue
            counts = instrumented_counts(case, mode)
            for did, (source, description, reference) in INVENTORY.items():
                measured = ""
                if did == "D30" and mode == "instrumented":
                    measured = counts.get(
                        "KN1DPy.create_shifted_maxwellian.compensate_distribution:input", 0
                    )
                elif did == "D32" and mode == "instrumented":
                    measured = counts.get("KN1DPy.kn1d.interp_fvrvxx:input", 0)
                elif did == "D33" and mode == "instrumented":
                    measured = sum(counts.get(k, 0) for k in counts
                                   if "compensate_distribution:" in k)
                elif did == "D23" and mode == "instrumented":
                    key = "H2_collision_generation_input"
                    measured = counts.get(key, 0)
                elif did == "D12" and mode == "instrumented":
                    measured = counts.get(
                        "KN1DPy.kinetic_h.create_shifted_maxwellian:input", 0
                    )
                elif did == "D25" and mode == "instrumented":
                    measured = counts.get(
                        "KN1DPy.kinetic_h2.create_shifted_maxwellian:input", 0
                    )
                rows.append({
                    "case": case,
                    "mode": mode,
                    "D-ID": did,
                    "source": source,
                    "description": description,
                    "reference_count": reference,
                    "measured_count": measured,
                })

            for path in sorted(run.rglob("*")):
                if path.is_file() and path.suffix in (".npz", ".json", ".csv", ".log"):
                    snapshot_rows.append({
                        "case": case,
                        "mode": mode,
                        "relative_path": str(path.relative_to(run)),
                        "sha256": sha256(path),
                        "bytes": path.stat().st_size,
                    })

    with (OUTPUT / "integration_calls.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    with (OUTPUT / "snapshot_manifest.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(snapshot_rows[0]))
        writer.writeheader()
        writer.writerows(snapshot_rows)

    moment_rows=[]; compensation=[]; remapping=[]; convergence=[]; figures=[]
    for case in ("C-Mod","MAST-U"):
        for mode in ("standard","instrumented"):
            run=OUTPUT/case.replace("-","_")/mode
            if not run.exists():
                continue
            for species in ("H","H2"):
                summary=center_moments_npz(run,species)
                moment_rows.append({"case":case,"mode":mode,"species":species,**summary})
            compensation.extend(compensation_rows(run,case,mode))
            remapping.extend(remapping_rows(run,case,mode))
            metadata=json.loads((run/"metadata.json").read_text(encoding="utf-8"))
            convergence.append({
                "case":case,"mode":mode,
                "status":metadata["status"],
                "iterations":metadata["iterations"],
                "final_delta":metadata["final_delta"],
                "elapsed_seconds":metadata["elapsed_seconds"],
                "peak_rss_status":"unavailable",
            })

    with (OUTPUT/"moments.csv").open("w",newline="",encoding="utf-8") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(moment_rows[0]))
        writer.writeheader();writer.writerows(moment_rows)
    with (OUTPUT/"compensation.csv").open("w",newline="",encoding="utf-8") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(compensation[0]))
        writer.writeheader();writer.writerows(compensation)
    with (OUTPUT/"remapping.csv").open("w",newline="",encoding="utf-8") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(remapping[0]))
        writer.writeheader();writer.writerows(remapping)
    with (OUTPUT/"convergence.csv").open("w",newline="",encoding="utf-8") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(convergence[0]))
        writer.writeheader();writer.writerows(convergence)

    performance=OUTPUT/"performance.csv"
    performance_rows=list(csv.DictReader(performance.open())) if performance.exists() else []
    fig,axes=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
    for case in ("C-Mod","MAST-U"):
        rows=[r for r in performance_rows if r["case"]==case]
        axes[0].plot(
            [r["mode"] for r in rows],
            [float(r["elapsed_seconds"]) for r in rows],
            marker="o",label=case,
        )
    axes[0].set_ylabel("Elapsed seconds")
    axes[0].set_title("Standard versus instrumented runtime")
    axes[0].legend()
    axes[0].grid(True,alpha=.25)

    for case in ("C-Mod","MAST-U"):
        rows=[r for r in moment_rows if r["case"]==case]
        h=[r for r in rows if r["species"]=="H"]
        if h:
            axes[1].bar(
                [case],
                [h[0]["negative_cell_fraction"]],
                label=case,
            )
    axes[1].set_ylabel("Negative H cell fraction")
    axes[1].set_title("Final H negativity")
    axes[1].legend()
    axes[1].grid(True,axis="y",alpha=.25)
    fig.savefig(OUTPUT/"benchmark_summary.png",dpi=160)
    plt.close(fig)

    manifest_path=OUTPUT/"benchmark_manifest.json"
    if manifest_path.exists():
        manifest=json.loads(manifest_path.read_text(encoding="utf-8"))
        manifest["integration_calls_csv"]=str(OUTPUT/"integration_calls.csv")
        manifest["snapshot_manifest_csv"]=str(OUTPUT/"snapshot_manifest.csv")
        manifest_path.write_text(json.dumps(manifest,indent=2,allow_nan=False),encoding="utf-8")

    manifest_path = OUTPUT / "benchmark_manifest.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        manifest["integration_calls_csv"] = str(OUTPUT / "integration_calls.csv")
        manifest["snapshot_manifest_csv"] = str(OUTPUT / "snapshot_manifest.csv")
        for case in manifest["cases"]:
            for mode in ("standard", "instrumented"):
                manifest["cases"][case][mode]["peak_rss_bytes"] = None
                manifest["cases"][case][mode]["peak_rss_status"] = "unavailable"
        manifest_path.write_text(json.dumps(manifest, indent=2, allow_nan=False), encoding="utf-8")

    performance = OUTPUT / "performance.csv"
    if performance.exists():
        content = list(csv.DictReader(performance.open()))
        for row in content:
            row["peak_rss_bytes"] = "unavailable"
        with performance.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(content[0]))
            writer.writeheader()
            writer.writerows(content)


if __name__ == "__main__":
    main()
