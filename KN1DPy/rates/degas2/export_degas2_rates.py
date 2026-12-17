"""One-time export of DEGAS2 rate-coefficient tables (dd_chargex.nc, hionize5.nc, h2dis_jcr.nc,
h2dision_jcr.nc, h2pdis_jcr.nc, h2pdision_jcr.nc) to plain .npz, so KN1DPy's pixi Python (no OMFIT) can
use them without needing OMFITncDataset at runtime."""
import os

import numpy as np
from omfit_classes.omfit_data import OMFITncDataset

DATA_DIR = "/fusion/projects/codes/degas2/c8/241202/data/"
OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "")  # this folder


def get_cross_section(filename):
    ds = OMFITncDataset(f"{DATA_DIR}{filename}")
    convert = lambda s: np.squeeze(s).decode("utf-8").strip()
    xs_var = ds["xs_var"].data
    for i in range(xs_var.shape[0]):
        row = [convert(s) for s in xs_var[i]]
        if row[0] != "cross_section":
            continue
        rank = int(ds["xs_rank"].data[i])
        dims = ds["xs_tab_index"].data[i][:rank]
        indep_vars = [s for s in row[1:] if s != "unknown"]
        indep_min = ds["xs_min"].data[i][:rank]
        indep_max = ds["xs_max"].data[i][:rank]
        start = ds["xs_data_base"].data[i]
        end = start + ds["xs_data_inc"].data[i]
        data = ds["xs_data_tab"].data[start:end].reshape(dims, order="F")
        grids = [np.exp(np.linspace(np.log(mn), np.log(mx), n)) for mn, mx, n in zip(indep_min, indep_max, dims)]
        return dict(indep_vars=indep_vars, grids=grids, data=data,
                    description=ds.attrs["description"], data_version=ds.attrs["data_version"])
    raise ValueError(f"no cross_section quantity in {filename}")


def get_reaction_rate(filename):
    ds = OMFITncDataset(f"{DATA_DIR}{filename}")
    convert = lambda s: np.squeeze(s).decode("utf-8").strip()
    xs_var = ds["xs_var"].data
    for i in range(xs_var.shape[0]):
        row = [convert(s) for s in xs_var[i]]
        if row[0] != "reaction_rate":
            continue
        rank = int(ds["xs_rank"].data[i])
        dims = ds["xs_tab_index"].data[i][:rank]
        indep_vars = [s for s in row[1:] if s != "unknown"]
        indep_min = ds["xs_min"].data[i][:rank]
        indep_max = ds["xs_max"].data[i][:rank]
        start = ds["xs_data_base"].data[i]
        end = start + ds["xs_data_inc"].data[i]
        data = ds["xs_data_tab"].data[start:end].reshape(dims, order="F")
        grids = [np.exp(np.linspace(np.log(mn), np.log(mx), n)) for mn, mx, n in zip(indep_min, indep_max, dims)]
        return dict(indep_vars=indep_vars, grids=grids, data=data,
                    description=ds.attrs["description"], data_version=ds.attrs["data_version"])
    raise ValueError(f"no reaction_rate quantity in {filename}")


cx = get_reaction_rate("dd_chargex.nc")
assert cx["indep_vars"] == ["specific_energy", "specific_temperature"], cx["indep_vars"]
np.savez(OUT_DIR + "dd_chargex.npz", specific_energy=cx["grids"][0], specific_temperature=cx["grids"][1],
         reaction_rate_cm3s=cx["data"], description=cx["description"], data_version=cx["data_version"])
print(f"dd_chargex.npz: {cx['data'].shape}, {cx['description']} ({cx['data_version']})")

ion = get_reaction_rate("hionize5.nc")
assert ion["indep_vars"] == ["temperature", "density"], ion["indep_vars"]
np.savez(OUT_DIR + "hionize5.npz", temperature=ion["grids"][0], density=ion["grids"][1],
         reaction_rate_cm3s=ion["data"], description=ion["description"], data_version=ion["data_version"])
print(f"hionize5.npz: {ion['data'].shape}, {ion['description']} ({ion['data_version']})")

# Effective H2 dissociation rate (collisional-radiative, matches AMJUEL 2.2.5) -- replaces the combined
# contribution of KN1DPy's R2+R3+R5+R6 channels (kinetic_h2.py) when h2_rate='degas2', since it already
# includes the decay of dissociative-excitation products that those separate Janev channels don't
# (see Doc/h2dis_jcr.html for the derivation).
h2dis = get_reaction_rate("h2dis_jcr.nc")
assert h2dis["indep_vars"] == ["temperature", "density"], h2dis["indep_vars"]
np.savez(OUT_DIR + "h2dis_jcr.npz", temperature=h2dis["grids"][0], density=h2dis["grids"][1],
         reaction_rate_cm3s=h2dis["data"], description=h2dis["description"], data_version=h2dis["data_version"])
print(f"h2dis_jcr.npz: {h2dis['data'].shape}, {h2dis['description']} ({h2dis['data_version']})")

# R4 (e+H2->e+p+H(1s), dissociative ionisation), R7+R8 combined (e+H2(+)->e+p+H(1s)/H*(n=2), H2(+)
# dissociation), R9 (e+H2(+)->e+p+p+e, H2(+) dissociative ionisation) -- same "old rate too low at
# higher Te" pattern as h2dis_jcr, documented in Doc/h2{dision,pdis,pdision}_jcr.html.
for fname, outname in [("h2dision_jcr.nc", "h2dision_jcr.npz"),
                        ("h2pdis_jcr.nc", "h2pdis_jcr.npz"),
                        ("h2pdision_jcr.nc", "h2pdision_jcr.npz")]:
    d = get_reaction_rate(fname)
    assert d["indep_vars"] == ["temperature", "density"], d["indep_vars"]
    np.savez(OUT_DIR + outname, temperature=d["grids"][0], density=d["grids"][1],
             reaction_rate_cm3s=d["data"], description=d["description"], data_version=d["data_version"])
    print(f"{outname}: {d['data'].shape}, {d['description']} ({d['data_version']})")

# R1 (e+H2->e+H2(+)+e, H2 ionisation) and R10 (e+H2(+)->e+H(1s)+H*(n>=2), H2(+) dissociative
# recombination) -- for full consistency with h2_rate='degas2' covering every channel, even though
# DEGAS2's own docs describe these two corrections as small ("nearly trivial" for R1; "slightly larger"
# for R10) relative to the others.
for fname, outname in [("h2ion_jcr.nc", "h2ion_jcr.npz"), ("h2pdisrec_jcr.nc", "h2pdisrec_jcr.npz")]:
    d = get_reaction_rate(fname)
    assert d["indep_vars"] == ["temperature", "density"], d["indep_vars"]
    np.savez(OUT_DIR + outname, temperature=d["grids"][0], density=d["grids"][1],
             reaction_rate_cm3s=d["data"], description=d["description"], data_version=d["data_version"])
    print(f"{outname}: {d['data'].shape}, {d['description']} ({d['data_version']})")

# H+-H and H+-H2 elastic momentum-transfer cross sections (5-degree cutoff), ORNL/CFADC data. Verified
# numerically (see conversation/memory notes) that "cross_section" here is the momentum-transfer (diffusion)
# cross section sigma_d, not the total: ratecalc's "reaction_rate" at near-zero drift exactly reproduces the
# standard single-Maxwellian average of "cross_section" (ratio ~1.000 across the relevant T range), matching
# the manual's explicit statement that the track-length estimator's rate expressions "involve the momentum
# transfer (or diffusion) cross section, sigma_d". This makes it the direct physical counterpart of KN1DPy's
# sigma_el_p_h/sigma_el_p_hh (also momentum-transfer, from Janev Ch. 11 / Schultz-Ovchinnikov-Passovets).
# specific_energy (eV/amu) is used directly as E (eV) in degas2_elastic_p_h/hh, matching sigma_el_p_h/hh's
# convention, since the projectile (H+/D+) has mass ~1 amu -- confirmed numerically to give comparable
# magnitudes to sigma_el_p_h over 0.001-99 eV.
for fname, outname in [("dd_05_elastic.nc", "dd_05_elastic.npz"), ("dd2_05_elastic.nc", "dd2_05_elastic.npz")]:
    d = get_cross_section(fname)
    assert d["indep_vars"] == ["specific_energy"], d["indep_vars"]
    np.savez(OUT_DIR + outname, specific_energy=d["grids"][0], cross_section_cm2=d["data"],
             description=d["description"], data_version=d["data_version"])
    print(f"{outname}: {d['data'].shape}, {d['description']} ({d['data_version']})")
