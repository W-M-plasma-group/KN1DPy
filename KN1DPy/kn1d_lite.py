from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy import interpolate

from .common import constants as CONST
from .distribution_integration import (
    integrate_center_distribution,
    integrate_distribution_moments,
    validate_distribution_integration_method,
    total_kinetic_energy_flux,
)
from .kinetic_h import KineticH
from .kinetic_mesh import KineticMesh
from .make_dvr_dvx import VSpace_Differentials
from .rates.johnson_hinnov.johnson_hinnov import Johnson_Hinnov
from .utils import (
    convert_config_dict_to_dataclasses,
    convert_config_file_to_dataclasses,
)


@dataclass
class KN1DLiteResults:
    '''
    Data structure to hold and pass the results for kn1d_lite.
    Includes mesh information so that runs can be chained.
    '''
    xH: NDArray
    vr: NDArray
    vx: NDArray
    Tnorm: float
    fH: NDArray
    nH: NDArray
    GammaxH: NDArray
    VxH: NDArray
    TH: NDArray
    qxH_total: NDArray
    Sion: NDArray
    fHBC: NDArray
    GammaxHBC: float
    distribution_integration: str = 'center'
    nH_pchip: NDArray | None = None
    GammaxH_pchip: NDArray | None = None
    VxH_pchip: NDArray | None = None
    TH_pchip: NDArray | None = None
    qxH_total_pchip: NDArray | None = None
    nH_gen0: NDArray | None = None
    nH_generations: NDArray | None = None


def kn1d_lite(
    x, mu, Ti, Te, n, vxi,
    incident_n0,

    # Simple mode
    energies_eV=None,
    velocities_ms=None,
    fractions=None,

    # Advanced mode
    fH_BC=None,
    fH_BC_vr=None,
    fH_BC_vx=None,

    # Other
    truncate=1e-3,
    max_gen=50,
    compute_errors=False,
    debrief=False,
    debug=False,
    config=None,
    config_path=None,
    return_gen0=False,
    return_all_generations=False,
    distribution_integration=None,
) -> KN1DLiteResults:
    '''
    Run KN1D atomic neutral transport with a user-specified incident neutral
    boundary condition, bypassing the H2 molecular stage entirely.

    Parameters
    ----------
    x : ndarray(nx)
        Cross-field coordinate (meters).
    mu : float
        1 = hydrogen, 2 = deuterium.
    Ti : ndarray(nx)
        Ion temperature profile (eV).
    Te : ndarray(nx)
        Electron temperature profile (eV).
    n : ndarray(nx)
        Density profile (m^-3).
    vxi : ndarray(nx)
        Plasma velocity profile (m/s, negative is towards wall).
    incident_n0 : float
        Incident neutral density at the boundary (m^-3).  This is the
        *incident* flux only — output nH will be higher due to reflections
        and charge exchange.

    Simple mode (assumes one or more mono-energetic components for incoming neutrals)
    ---------------------------------------------------
    energies_eV : array-like, optional
        Energy of each component in eV.  Default [3.0].
    velocities_ms : array-like, optional
        Speed of each component in m/s.  Overrides energies_eV if given.
    fractions : array-like, optional
        Fraction of incident_n0 in each component (must sum to 1).
        Default [1.0].

    # NOTE
    The default is that all the neutrals enter with 3eV.
    An input of energies_eV=[3, 10] and fractions=[0.7, 0.3] would mean that 70% of the incident neutrals have 3eV and 30% have 10eV.
    If velocities_ms is given instead, those speeds are used directly (and energies_eV is ignored).

    Advanced mode (arbitrary distribution function)
    ------------------------------------------------
    fH_BC : ndarray(nvr, nvx), optional
        Boundary distribution function with arbitrary normalisation.
        Scaled internally so that integral = incident_n0.  Negative-vx
        entries are zeroed out before use.
    fH_BC_vr : ndarray(nvr,), optional
        Physical radial velocity grid (m/s) on which fH_BC is defined.
        If provided together with fH_BC_vx, fH_BC is interpolated from this
        physical grid onto kn1d_lite's own physical velocity grid before use.
        This corrects for Tnorm normalisation differences between runs.
    fH_BC_vx : ndarray(nvx,), optional
        Physical axial velocity grid (m/s) on which fH_BC is defined.

    # NOTE
    The simple mode should suffice for most users. Only use advanced if you want to explore the
    shape of the distribution function on the neutral penetration.

    Other
    -----
    truncate : float
        Convergence threshold.  Default 1e-3.
    max_gen : int
        Maximum collision generations.  Default 50.
    compute_errors : bool
    debrief : bool
    debug : bool
    config_path : str
    distribution_integration : {"center", "pchip"}, optional
        Final-only distribution moment integration. Default is "center".
        PCHIP adds separate PCHIP result fields and leaves kinetic calculations center-based.

    Returns
    -------
    KN1DLiteResults
    '''

    prompt = 'KN1D_lite => '

    # ------------------------------------------------------------------
    # Validate / resolve BC inputs
    # ------------------------------------------------------------------

    advanced_mode = fH_BC is not None
    simple_mode = not advanced_mode

    if advanced_mode and (energies_eV is not None or velocities_ms is not None or fractions is not None):
        print(prompt + 'Warning: fH_BC supplied; energies_eV/velocities_ms/fractions are ignored.')

    if simple_mode:
        if velocities_ms is not None and energies_eV is not None:
            print(prompt + 'Warning: both velocities_ms and energies_eV supplied; velocities_ms takes precedence.')

        if velocities_ms is not None:
            component_vs = np.atleast_1d(np.asarray(velocities_ms, dtype=float))
        else:
            if energies_eV is None:
                energies_eV = [3.0]
            energies_eV = np.atleast_1d(np.asarray(energies_eV, dtype=float))
            component_vs = np.sqrt(2.0 * CONST.Q * energies_eV / (mu * CONST.H_MASS))

        if fractions is None:
            fractions = np.ones(len(component_vs)) / len(component_vs)
        fractions = np.atleast_1d(np.asarray(fractions, dtype=float))

        if len(fractions) != len(component_vs):
            raise ValueError(prompt + 'fractions and energies/velocities must have the same length.')
        if not np.isclose(np.sum(fractions), 1.0):
            raise ValueError(prompt + f'fractions must sum to 1.0 (got {np.sum(fractions):.4f}).')

    # ------------------------------------------------------------------
    # Build velocity-space mesh (E0 targets energy bins on component energies)
    # ------------------------------------------------------------------

    if simple_mode:
        if velocities_ms is not None:
            E0 = 0.5 * mu * CONST.H_MASS * component_vs**2 / CONST.Q
        else:
            E0 = energies_eV
    else:
        # When a physical vx grid is supplied, automatically add an extra
        # velocity bin at the minimum positive velocity of the input so that
        # the slowest neutrals are always resolved
        if fH_BC_vx is not None:
            vx_arr = np.asarray(fH_BC_vx)
            vx_min_phys = vx_arr[vx_arr > 0].min()
            E0 = np.array([0.5 * mu * CONST.H_MASS * vx_min_phys**2 / CONST.Q])
        else:
            E0 = np.array([0.0])

    jh = Johnson_Hinnov()

    cfg_h, coll_h, _, _ = convert_config_dict_to_dataclasses(config) if isinstance(config, dict) else convert_config_file_to_dataclasses(config_path)
    selected_integration = (
        distribution_integration
        if distribution_integration is not None
        else cfg_h.distribution_integration
    )
    selected_integration = validate_distribution_integration_method(selected_integration)

    # Merge E0 with extra_energy_bins_eV from config
    if len(cfg_h.extra_energy_bins_eV) > 0:
        E0 = np.unique(np.concatenate([E0[E0 > 0], np.atleast_1d(cfg_h.extra_energy_bins_eV)]))
        if len(E0) == 0:
            E0 = np.array([0.0])

    kh_mesh = KineticMesh('h', mu, x, Ti, Te, n, np.zeros_like(x), jh=jh,
                          E0=E0, nv=cfg_h.mesh_size, fctr=cfg_h.grid_fctr,
                          ion_rate=cfg_h.ion_rate, cx_rate=cfg_h.cx_rate,
                          simple_cx=coll_h.SIMPLE_CX)

    vth = np.sqrt(2.0 * CONST.Q * kh_mesh.Tnorm / (mu * CONST.H_MASS))
    kh_differentials = VSpace_Differentials(kh_mesh.vr, kh_mesh.vx)

    # ------------------------------------------------------------------
    # Build boundary distribution function fHBC and GammaxHBC
    # ------------------------------------------------------------------

    fHBC = np.zeros((kh_mesh.vr.size, kh_mesh.vx.size))

    if simple_mode:
        GammaxHBC = 0.0
        for frac, v_ms in zip(fractions, component_vs, strict=False):
            v_norm = v_ms / vth
            ix = int(np.argmin(np.abs(kh_mesh.vx - v_norm)))
            fHBC[0, ix] += (frac * incident_n0) / (kh_differentials.dvr_vol[0] * kh_differentials.dvx[ix])
            GammaxHBC += frac * incident_n0 * v_ms
    else:
        fH_BC = np.array(fH_BC, dtype=float)

        # If physical velocity grids are supplied, interpolate fH_BC from
        # those physical grids onto kn1d_lite's own velocity grid.
        # This corrects for the Tnorm normalisation difference: the existing
        # incident_n0/current_n scaling then automatically converts the
        # amplitude to kn1d_lite's normalisation.
        if fH_BC_vr is not None and fH_BC_vx is not None:
            from scipy.interpolate import RectBivariateSpline
            fH_BC_vr_arr = np.asarray(fH_BC_vr)
            fH_BC_vx_arr = np.asarray(fH_BC_vx)
            vr_phys = kh_mesh.vr * vth
            vx_phys = kh_mesh.vx * vth

            vr_eval = np.clip(vr_phys, fH_BC_vr_arr.min(), fH_BC_vr_arr.max())
            vx_eval = np.clip(vx_phys, fH_BC_vx_arr.min(), fH_BC_vx_arr.max())
            # Interpolate in log space so steep drops in the distribution
            # are smooth gradients rather than step-functions that linear
            # interpolation overestimates at intermediate grid points.
            _eps = np.finfo(float).tiny
            log_fH = np.log(np.maximum(fH_BC, _eps))
            spline = RectBivariateSpline(
                fH_BC_vr_arr, fH_BC_vx_arr,
                log_fH, kx=3, ky=3,
            )
            fH_BC = np.exp(spline(vr_eval, vx_eval))
            fH_BC = np.clip(fH_BC, 0.0, None)

        # Zero out negative-vx entries
        neg_vx = kh_mesh.vx < 0
        fH_BC[:, neg_vx] = 0.0

        # Scale so density integral equals incident_n0
        current_n = integrate_distribution_moments(
            fH_BC, kh_mesh.vr, kh_mesh.vx, ("density",),
            vdiff=kh_differentials,
        )["density"]
        if current_n <= 0:
            raise ValueError(prompt + 'fH_BC integrates to zero or negative density after zeroing negative vx.')
        scale = incident_n0 / current_n
        fHBC = fH_BC * scale

        # GammaxHBC from the scaled distribution (positive-vx flux)
        pos_vx_flux = np.maximum(kh_mesh.vx, 0.0) * kh_differentials.dvx
        GammaxHBC = vth * integrate_distribution_moments(
            fHBC, kh_mesh.vr, kh_mesh.vx, ("axial_flux",),
            vdiff=kh_differentials,
            axial_indices=kh_mesh.vx > 0,
        )["axial_flux"]

    # ------------------------------------------------------------------
    # Interpolate vxi onto atomic mesh
    # ------------------------------------------------------------------

    vxiA = interpolate.interp1d(x, vxi, fill_value='extrapolate')(kh_mesh.x)

    # ------------------------------------------------------------------
    # Set up zero molecular inputs
    # ------------------------------------------------------------------

    fH2A = np.zeros((kh_mesh.vr.size, kh_mesh.vx.size, kh_mesh.x.size))
    fSHA = np.zeros_like(fH2A)
    nHPA = np.zeros(kh_mesh.x.size)
    THPA = np.ones(kh_mesh.x.size)    # avoid divide-by-zero in rate calculations
    fH_init = np.zeros_like(fH2A)

    # ------------------------------------------------------------------
    # Run KineticH
    # ------------------------------------------------------------------

    kinetic_h = KineticH(kh_mesh, mu, vxiA, fHBC, GammaxHBC, jh=jh,
                         ni_correct=True, truncate=truncate, max_gen=max_gen,
                         compute_errors=compute_errors, debrief=debrief, debug=debug,
                         config=cfg_h, coll_config=coll_h,
                         return_gen0=return_gen0, return_all_generations=return_all_generations,
                         distribution_integration=selected_integration)

    kh_results = kinetic_h.run_procedure(fH2A, fSHA, fH_init, nHPA, THPA)

    pchip_h = None
    if selected_integration == "pchip":
        n = np.zeros(kh_mesh.x.size)
        gammax = np.zeros(kh_mesh.x.size)
        vx_h = np.zeros(kh_mesh.x.size)
        th = np.zeros(kh_mesh.x.size)
        qx_total = np.zeros(kh_mesh.x.size)
        for k in range(kh_mesh.x.size):
            group = integrate_distribution_moments(
                kh_results.fH[:, :, k],
                kh_mesh.vr,
                kh_mesh.vx,
                (
                    "density",
                    "axial_flux",
                    "radial_second",
                    "axial_second_centered",
                    "total_random_energy",
                    "axial_energy_flux",
                ),
                vdiff=kh_differentials,
                method="pchip",
                reference_velocity=None,
            )
            n[k] = group["density"]
            gammax[k] = vth*group["axial_flux"]
            vx_h[k] = gammax[k]/n[k] if n[k] != 0.0 else 0.0
            p = (mu*CONST.H_MASS*vth**2/(3*CONST.Q))*group["total_random_energy"]
            th[k] = p/n[k] if n[k] != 0.0 else 0.0
            pi_xx = (mu*CONST.H_MASS*vth**2/CONST.Q)*group["axial_second_centered"]-p
            qx = 0.5*mu*CONST.H_MASS*vth**3*group["axial_energy_flux"]
            qx_total[k] = total_kinetic_energy_flux(
                n[k], mu*CONST.H_MASS, vx_h[k], p,
                pi_xx, qx, q=CONST.Q,
            )
        pchip_h = dict(n=n, Gammax=gammax, Vx=vx_h, TH=th, qx_total=qx_total)

    # ------------------------------------------------------------------
    # Pack results
    # ------------------------------------------------------------------

    return KN1DLiteResults(
        xH=kh_mesh.x,
        vr=kh_mesh.vr,
        vx=kh_mesh.vx,
        Tnorm=kh_mesh.Tnorm,
        fH=kh_results.fH,
        nH=kh_results.nH,
        GammaxH=kh_results.GammaxH,
        VxH=kh_results.VxH,
        TH=kh_results.TH,
        qxH_total=kh_results.qxH_total,
        Sion=kh_results.Sion,
        fHBC=fHBC,
        GammaxHBC=GammaxHBC,
        distribution_integration=selected_integration,
        nH_pchip=(pchip_h['n'] if pchip_h is not None else None),
        GammaxH_pchip=(pchip_h['Gammax'] if pchip_h is not None else None),
        VxH_pchip=(pchip_h['Vx'] if pchip_h is not None else None),
        TH_pchip=(pchip_h['TH'] if pchip_h is not None else None),
        qxH_total_pchip=(pchip_h['qx_total'] if pchip_h is not None else None),
        nH_gen0=kh_results.nH_gen0,
        nH_generations=kh_results.nH_generations,
    )
