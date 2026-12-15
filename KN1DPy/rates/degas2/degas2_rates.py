'''
Option to use DEGAS2's own rate coefficients for CX, ionisation and molecular (H2) dissociation,
exported (once, under the system Python -- see export_degas2_rates.py in this folder) from this
cluster's DEGAS2 install (dd_chargex.nc: D-D+ charge exchange, ORNL quantum data; hionize5.nc: e+H
ionisation, CR data from ehr5.dat; h2dis_jcr.nc: effective H2 dissociation, collisional-radiative,
matches AMJUEL 2.2.5) to .npz files.

The .npz files are NOT distributed with KN1DPy (DEGAS2 is licensed). Generate them with
export_degas2_rates.py from a DEGAS2 install. They are read from $KN1DPY_DEGAS2_DIR if set,
otherwise from this folder, and only when a 'degas2' rate option is used.
'''

import os
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline

DEGAS2_DIR = Path(os.environ.get('KN1DPY_DEGAS2_DIR', Path(__file__).resolve().parent))


def _degas2_path(filename):
    """Return the full path to a DEGAS2 data file; raise a clear error if it is missing."""
    path = DEGAS2_DIR / filename
    if not path.exists():
        raise FileNotFoundError(
            f"DEGAS2 rate file {path} not found. DEGAS2 data are not distributed with KN1DPy: "
            "generate the .npz files with rates/degas2/export_degas2_rates.py and put them in "
            "that folder or set KN1DPY_DEGAS2_DIR.")
    return path


def _make_1d_interpolator(npz_path, x_name, y_name):
    d = np.load(npz_path)
    x, y = d[x_name], d[y_name]
    log_x, log_y = np.log10(x), np.log10(y)
    from scipy.interpolate import CubicSpline
    spl = CubicSpline(log_x, log_y)
    x_lo, x_hi = log_x[0], log_x[-1]

    def interpolator(x_val):
        x_val = np.asarray(x_val, dtype=float)
        lx = np.clip(np.log10(x_val), x_lo, x_hi)
        return 10.0 ** spl(lx)

    return interpolator


def _make_interpolator(npz_path, x_name, y_name):
    d = np.load(npz_path)
    x, y, rate = d[x_name], d[y_name], d['reaction_rate_cm3s']

    log_x, log_y, log_rate = np.log10(x), np.log10(y), np.log10(rate)
    spl = RectBivariateSpline(log_x, log_y, log_rate, kx=3, ky=3)

    x_lo, x_hi = log_x[0], log_x[-1]
    y_lo, y_hi = log_y[0], log_y[-1]

    def interpolator(x_val, y_val):
        x_val = np.asarray(x_val, dtype=float)
        y_val = np.asarray(y_val, dtype=float)
        scalar = (x_val.ndim == 0 and y_val.ndim == 0)
        shape = np.broadcast_shapes(x_val.shape, y_val.shape)  # e.g. (nvr,nvx,nx) in kinetic_h.py
        x_b, y_b = np.broadcast_to(x_val, shape), np.broadcast_to(y_val, shape)
        lx = np.clip(np.log10(x_b.ravel()), x_lo, x_hi)
        ly = np.clip(np.log10(y_b.ravel()), y_lo, y_hi)
        result = np.array([float(spl(lx[i], ly[i]).item(0)) for i in range(lx.size)])
        result = (10.0 ** result).reshape(shape)
        return float(result.item()) if scalar else result

    return interpolator


# Built on first use (not at import), so KN1DPy works without the DEGAS2 files
_TABLES = {
    'cx':             ('dd_chargex.npz',    'specific_energy', 'specific_temperature'),
    'ion':            ('hionize5.npz',      'temperature',     'density'),
    'h2dis':          ('h2dis_jcr.npz',     'temperature',     'density'),
    'h2dision':       ('h2dision_jcr.npz',  'temperature',     'density'),
    'h2pdis':         ('h2pdis_jcr.npz',    'temperature',     'density'),
    'h2pdision':      ('h2pdision_jcr.npz', 'temperature',     'density'),
    'h2ion':          ('h2ion_jcr.npz',     'temperature',     'density'),
    'h2pdisrec':      ('h2pdisrec_jcr.npz', 'temperature',     'density'),
    'elastic_p_h':    ('dd_05_elastic.npz', 'specific_energy', 'cross_section_cm2'),
    'elastic_p_hh':   ('dd2_05_elastic.npz','specific_energy', 'cross_section_cm2'),
}


@lru_cache(maxsize=None)
def _interp(name):
    filename, x_name, y_name = _TABLES[name]
    if name.startswith('elastic'):
        return _make_1d_interpolator(_degas2_path(filename), x_name, y_name)
    return _make_interpolator(_degas2_path(filename), x_name, y_name)


def degas2_cx(Ti_mu_eV, E_mu_eV):
    """
    D-D+ charge exchange rate coefficient from DEGAS2's dd_chargex.nc (ORNL quantum data).
    Same calling convention as KN1DPy.rates.janev.sigmav_cx_h0: both arguments are "specific"
    (per-amu) energies (eV/amu) -- Ti/mu and the relative neutral/ion energy per amu -- matching
    how kinetic_h.py already computes Ti_mu and ErelH_P before calling the CX rate function.

    Parameters
    ----------
    Ti_mu_eV : array-like, ion temperature per amu (eV/amu)
    E_mu_eV  : array-like, neutral/ion relative energy per amu (eV/amu)

    Returns
    -------
    ndarray, CX rate coefficient in m^3 s^-1
    """
    return _interp('cx')(np.asarray(E_mu_eV), np.asarray(Ti_mu_eV)) * 1e-6


def degas2_ionize(ne_m3, Te_eV):
    """
    Effective (collisional-radiative) e+H ionisation rate coefficient from DEGAS2's hionize5.nc.

    Parameters
    ----------
    ne_m3 : array-like, electron density in m^-3
    Te_eV : array-like, electron temperature in eV

    Returns
    -------
    ndarray, ionisation rate coefficient in m^3 s^-1
    """
    return _interp('ion')(np.asarray(Te_eV), np.asarray(ne_m3) * 1e-6) * 1e-6


def degas2_h2dis(ne_m3, Te_eV):
    """
    Effective (collisional-radiative) H2 dissociation rate coefficient from DEGAS2's h2dis_jcr.nc,
    matching the standard AMJUEL 2.2.5 quantity (same one EIRENE uses). This is the COMBINED rate for
    e + H2 -> (ground- or excited-state atom pair), already including the decay of dissociative
    excitation products back to the ground state -- physics that KN1DPy's separate Janev channels
    (R2, R3, R5, R6 in kinetic_h2.py) don't capture even summed together (see Doc/h2dis_jcr.html).
    When used, it's meant to REPLACE the combined R2+R3+R5+R6 contribution (as a single effective R2
    slot, with R3/R5/R6 zeroed out), not add to it -- see kinetic_h2.py's h2_rate_option handling.
    DEGAS2's own rate above ~1 keV is a collisional-radiative extrapolation rescaled to match AMJUEL at
    1 keV (AMJUEL's polynomial fit is documented as unreliable above that), not a direct fit there.

    Parameters
    ----------
    ne_m3 : array-like, electron density in m^-3
    Te_eV : array-like, electron temperature in eV

    Returns
    -------
    ndarray, effective H2 dissociation rate coefficient in m^3 s^-1
    """
    return _interp('h2dis')(np.asarray(Te_eV), np.asarray(ne_m3) * 1e-6) * 1e-6


def degas2_h2dision(ne_m3, Te_eV):
    """
    Effective (collisional-radiative) H2 dissociative ionisation rate from DEGAS2's h2dision_jcr.nc
    (e + H2 -> e + p + H(1s)). Replaces KN1DPy's R4 directly, but also implicitly includes the share of
    R3/R5/R6's excited dissociation products that get re-ionized rather than decaying to ground (same
    underlying distribution degas2_h2dis's decayed share draws on -- see Doc/h2dision_jcr.html). R3/R5/R6
    are already zeroed via the R2 slot (degas2_h2dis), so no further zeroing is needed here.

    Parameters
    ----------
    ne_m3 : array-like, electron density in m^-3
    Te_eV : array-like, electron temperature in eV

    Returns
    -------
    ndarray, effective H2 dissociative ionisation rate coefficient in m^3 s^-1
    """
    return _interp('h2dision')(np.asarray(Te_eV), np.asarray(ne_m3) * 1e-6) * 1e-6


def degas2_h2pdis(ne_m3, Te_eV):
    """
    Effective (collisional-radiative) H2(+) dissociation rate from DEGAS2's h2pdis_jcr.nc
    (e + H2(+) -> e + p + H(1s), combined with decayed dissociative-excitation products that would
    otherwise appear as R8). Replaces KN1DPy's combined R7+R8 contribution (as a single effective R7
    slot, with R8 zeroed out) -- see kinetic_h2.py's h2_rate_option handling.

    Parameters
    ----------
    ne_m3 : array-like, electron density in m^-3
    Te_eV : array-like, electron temperature in eV

    Returns
    -------
    ndarray, effective H2(+) dissociation rate coefficient in m^3 s^-1
    """
    return _interp('h2pdis')(np.asarray(Te_eV), np.asarray(ne_m3) * 1e-6) * 1e-6


def degas2_h2pdision(ne_m3, Te_eV):
    """
    Effective (collisional-radiative) H2(+) dissociative ionisation rate from DEGAS2's
    h2pdision_jcr.nc (e + H2(+) -> e + p + p + e). Replaces KN1DPy's R9 directly, plus the share of R8's
    excited product that gets re-ionized rather than decaying to ground (R8 is already zeroed via the R7
    slot, degas2_h2pdis -- see Doc/h2pdision_jcr.html).

    Parameters
    ----------
    ne_m3 : array-like, electron density in m^-3
    Te_eV : array-like, electron temperature in eV

    Returns
    -------
    ndarray, effective H2(+) dissociative ionisation rate coefficient in m^3 s^-1
    """
    return _interp('h2pdision')(np.asarray(Te_eV), np.asarray(ne_m3) * 1e-6) * 1e-6


def degas2_h2ion(ne_m3, Te_eV):
    """
    Effective (collisional-radiative) H2 ionisation rate from DEGAS2's h2ion_jcr.nc
    (e + H2 -> e + H2(+) + e). Replaces KN1DPy's R1 (sigmav_ion_hh) alone. DEGAS2's own documentation
    describes this correction as "nearly trivial" relative to the dissociation channels (R1 is "the only
    molecular process not connected with the H collisional radiative code") -- included anyway, for
    consistency with the rest of h2_rate='degas2' rather than excluding it based on an expectation that
    it won't matter much.

    Parameters
    ----------
    ne_m3 : array-like, electron density in m^-3
    Te_eV : array-like, electron temperature in eV

    Returns
    -------
    ndarray, effective H2 ionisation rate coefficient in m^3 s^-1
    """
    return _interp('h2ion')(np.asarray(Te_eV), np.asarray(ne_m3) * 1e-6) * 1e-6


def degas2_h2pdisrec(ne_m3, Te_eV):
    """
    Effective (collisional-radiative) H2(+) dissociative recombination rate from DEGAS2's
    h2pdisrec_jcr.nc (e + H2(+) -> e + H(1s) + H*(n>=2), decayed to ground). Replaces KN1DPy's R10
    (sigmav_h1s_hn_hp) alone. This is the complement of degas2_h2pdis's re-ionization term: of the
    dissociative-recombination-produced excited atoms, the fraction that survives to decay (not get
    re-ionized first) is counted here. DEGAS2's docs describe the correction here as only "slightly
    larger" than the Janev rate -- included anyway, for the same consistency reason as degas2_h2ion.

    Parameters
    ----------
    ne_m3 : array-like, electron density in m^-3
    Te_eV : array-like, electron temperature in eV

    Returns
    -------
    ndarray, effective H2(+) dissociative recombination rate coefficient in m^3 s^-1
    """
    return _interp('h2pdisrec')(np.asarray(Te_eV), np.asarray(ne_m3) * 1e-6) * 1e-6


def degas2_elastic_p_h(E):
    """
    Momentum transfer (diffusion) cross section for elastic H+ + H collisions from DEGAS2's
    dd_05_elastic.nc (ORNL/CFADC quantum data, 5-degree small-angle cutoff for Monte Carlo
    efficiency -- does not affect the diffusion cross section itself, see the DEGAS2 manual
    Sec. 2.11.1). Verified numerically that the "cross_section" quantity here is sigma_d, not
    sigma_t: ratecalc's "reaction_rate" at near-zero drift reproduces a direct Maxwellian average
    of "cross_section" to ~0.1-1% across the relevant temperature range. Same calling convention
    as KN1DPy.rates.janev.sigma_el_p_h: E is the H+/D+ energy in eV (target atom at rest).

    Parameters
    ----------
    E : array-like, energy of the ion in eV

    Returns
    -------
    ndarray, momentum-transfer cross section in m^2
    """
    return _interp('elastic_p_h')(np.asarray(E)) * 1e-4


def degas2_elastic_p_hh(E):
    """
    Momentum transfer (diffusion) cross section for elastic H+ + H2 collisions from DEGAS2's
    dd2_05_elastic.nc (ORNL/CFADC quantum data, 5-degree small-angle cutoff). This is the process
    the DEGAS2 manual (Sec. 2.12.4) calls "critical" for divertor molecule penetration, since it
    heats cold recycled molecules via ion collisions. Same calling convention as
    KN1DPy.rates.janev.sigma_el_p_hh: E is the H+/D+ energy in eV (target molecule at rest).

    Parameters
    ----------
    E : array-like, energy of the ion in eV

    Returns
    -------
    ndarray, momentum-transfer cross section in m^2
    """
    return _interp('elastic_p_hh')(np.asarray(E)) * 1e-4
