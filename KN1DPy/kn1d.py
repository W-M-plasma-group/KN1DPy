from dataclasses import dataclass
from pathlib import Path

import numpy as np
import tomli_w
from numpy.typing import NDArray
from scipy import interpolate

from .common import constants as CONST
from .create_shifted_maxwellian import create_shifted_maxwellian
from .distribution_integration import (
    integrate_center_distribution,
    integrate_distribution_moments,
    validate_distribution_integration_method,
    total_kinetic_energy_flux,
)
from .interp_fvrvxx import interp_fvrvxx
from .kinetic_h import KineticH
from .kinetic_h2 import KineticH2
from .kinetic_mesh import KineticMesh
from .make_dvr_dvx import VSpace_Differentials
from .rates.adas import adas_emissivity
from .rates.johnson_hinnov.johnson_hinnov import Johnson_Hinnov
from .velocity_grid_diagnostics import (
    assess_distribution_energy_resolution,
    distribution_energy_weights,
    select_targeted_energy_nodes,
)
from .utils import (
    convert_config_dict_to_dataclasses,
    convert_config_file_to_dataclasses,
    get_config,
    interp_1d,
    sval,
    VALID_CX_RATE_OPTIONS,
    VALID_ELASTIC_RATE_OPTIONS,
    VALID_H2_RATE_OPTIONS,
    VALID_RECOMB_RATE_OPTIONS,
)


@dataclass
class KN1DResults:
    '''
    Data structure to hold and pass the results for kn1d
    '''
    # Molecular Info
    xH2: NDArray
    nH2: NDArray
    GammaxH2: NDArray
    TH2: NDArray
    qxH2_total: NDArray
    nHP: NDArray
    THP: NDArray
    SH: NDArray
    SP: NDArray

    # Atomic Info
    xH: NDArray
    nH: NDArray
    GammaxH: NDArray
    TH: NDArray
    qxH_total: NDArray
    NetHSource: NDArray
    Sion: NDArray
    QH_total: NDArray
    SideWallH: NDArray
    Lyman: NDArray
    Balmer: NDArray

    # Combined
    GammaHLim: NDArray
    distribution_integration: str = 'center'
    nH2_pchip: NDArray | None = None
    GammaxH2_pchip: NDArray | None = None
    VxH2_pchip: NDArray | None = None
    pH2_pchip: NDArray | None = None
    TH2_pchip: NDArray | None = None
    piH2_xx_pchip: NDArray | None = None
    piH2_yy_pchip: NDArray | None = None
    piH2_zz_pchip: NDArray | None = None
    qxH2_pchip: NDArray | None = None
    qxH2_total_pchip: NDArray | None = None
    nH_pchip: NDArray | None = None
    GammaxH_pchip: NDArray | None = None
    VxH_pchip: NDArray | None = None
    pH_pchip: NDArray | None = None
    TH_pchip: NDArray | None = None
    piH_xx_pchip: NDArray | None = None
    piH_yy_pchip: NDArray | None = None
    piH_zz_pchip: NDArray | None = None
    qxH_pchip: NDArray | None = None
    qxH_total_pchip: NDArray | None = None
    coupled_convergence_status: str = "not_run"
    coupled_iterations: int = 0
    coupled_density_residual: float = np.nan
    coupled_wall_residual: float = np.nan


def coupled_wall_particle_balance(
    molecular_incoming_flux,
    molecular_outgoing_flux,
    atomic_outgoing_flux,
    source_integral,
    wall_source_integral,
    prescribed_molecular_incoming_flux,
):
    """Return the coupled wall balance and source adjustment.

    The incoming and outgoing flux arguments are positive magnitudes evaluated at
    the external boundary with the selected distribution-integration method. The
    prescribed molecular incoming flux is retained separately from the evaluated
    incoming flux used by the balance. Internal CENTER wall recycling and source
    normalization are handled by the species solvers, not by this balance helper.
    """
    molecular_incoming_flux = float(molecular_incoming_flux)
    molecular_outgoing_flux = float(molecular_outgoing_flux)
    atomic_outgoing_flux = float(atomic_outgoing_flux)
    if (
        molecular_incoming_flux < 0.0
        or molecular_outgoing_flux < 0.0
        or atomic_outgoing_flux < 0.0
    ):
        raise ValueError("Wall particle-balance flux magnitudes must be nonnegative")
    source_integral = float(source_integral)
    wall_source_integral = float(wall_source_integral)
    prescribed_molecular_incoming_flux = float(prescribed_molecular_incoming_flux)
    inputs = np.array((source_integral, wall_source_integral, prescribed_molecular_incoming_flux))
    if not np.all(np.isfinite(inputs)):
        raise ValueError("Wall particle-balance source terms must be finite")
    total_source = source_integral + wall_source_integral

    def ratio(numerator, denominator, name):
        if denominator == 0.0:
            if numerator == 0.0:
                return 0.0
            raise ValueError(f"Cannot compute wall particle balance: zero {name} denominator")
        value = numerator/denominator
        if not np.isfinite(value):
            raise ValueError(f"Wall particle-balance {name} is nonfinite")
        return float(value)

    albedo = ratio(molecular_outgoing_flux, molecular_incoming_flux, "albedo")
    molecular_net_flux = molecular_incoming_flux-molecular_outgoing_flux
    epsilon = ratio(2.0*molecular_outgoing_flux, total_source, "source normalization")
    alpha_denominator = (1.0-0.5*epsilon)*total_source+molecular_incoming_flux
    alpha_plus_one_rh0_dis = ratio(atomic_outgoing_flux, alpha_denominator, "atomic normalization")
    hydrogen_wall_residual = 2.0*molecular_net_flux-atomic_outgoing_flux
    d_eh_d_si = -epsilon-alpha_plus_one_rh0_dis*(1.0-0.5*epsilon)
    delta_si = ratio(-hydrogen_wall_residual, d_eh_d_si, "source update")
    residual_scale = np.max(np.abs(np.array([2.0*molecular_net_flux, atomic_outgoing_flux])))
    normalized_hydrogen_wall_residual = ratio(
        np.abs(hydrogen_wall_residual), residual_scale, "normalized residual"
    )
    return dict(
        molecular_incoming_flux=molecular_incoming_flux,
        molecular_outgoing_flux=molecular_outgoing_flux,
        molecular_net_flux=molecular_net_flux,
        atomic_outgoing_flux=atomic_outgoing_flux,
        prescribed_molecular_incoming_flux=prescribed_molecular_incoming_flux,
        total_source=total_source,
        Epsilon=epsilon,
        alphaplus1RH0Dis=alpha_plus_one_rh0_dis,
        EH=hydrogen_wall_residual,
        albedo=albedo,
        dEHdSI=d_eh_d_si,
        Delta_SI=delta_si,
        updated_SI=source_integral+delta_si,
        nEH=normalized_hydrogen_wall_residual,
    )


def _physical_moment_report(n, gammax, vx, p, pi_xx, pi_yy, qx, mass):
    th = np.divide(p, n, out=np.zeros_like(p), where=n != 0.0)
    pi_zz = pi_yy.copy()
    qx_total = total_kinetic_energy_flux(
        n, mass, vx, p, pi_xx, qx, q=CONST.Q,
    )
    return dict(
        n=n, Gammax=gammax, Vx=vx, p=p, TH=th,
        pi_xx=pi_xx, pi_yy=pi_yy, pi_zz=pi_zz,
        qx=qx, qx_total=qx_total,
    )


def _pchip_physical_moment_report(distribution, mesh, mu, vth, vdiff, molecular=False):
    mass = (2*mu*CONST.H_MASS) if molecular else (mu*CONST.H_MASS)
    n = np.zeros(mesh.x.size)
    gammax = np.zeros(mesh.x.size)
    vx = np.zeros(mesh.x.size)
    p = np.zeros(mesh.x.size)
    pi_xx = np.zeros(mesh.x.size)
    pi_yy = np.zeros(mesh.x.size)
    qx = np.zeros(mesh.x.size)
    for k in range(mesh.x.size):
        group = integrate_distribution_moments(
            distribution[:, :, k],
            mesh.vr,
            mesh.vx,
            (
                "density",
                "axial_flux",
                "radial_second",
                "axial_second_centered",
                "total_random_energy",
                "axial_energy_flux",
            ),
            vdiff=vdiff,
            method="pchip",
            reference_velocity=None,
        )
        n[k] = group["density"]
        gammax[k] = vth*group["axial_flux"]
        vx[k] = gammax[k]/n[k] if n[k] != 0.0 else 0.0
        p[k] = (mass*vth**2/(3*CONST.Q))*group["total_random_energy"]
        pi_xx[k] = (mass*vth**2/CONST.Q)*group["axial_second_centered"]-p[k]
        pi_yy[k] = 0.5*(mass*vth**2/CONST.Q)*group["radial_second"]-p[k]
        qx[k] = 0.5*mass*vth**3*group["axial_energy_flux"]

    return _physical_moment_report(
        n, gammax, vx, p, pi_xx, pi_yy, qx,
        mass,
    )


def _pchip_h2_final_moments(fH2, mesh, mu, vth, vdiff):
    return _pchip_physical_moment_report(fH2, mesh, mu, vth, vdiff, molecular=True)


def _pchip_h_final_moments(fH, mesh, mu, vth, vdiff):
    return _pchip_physical_moment_report(fH, mesh, mu, vth, vdiff, molecular=False)


def _wall_maxwellian_and_atomic_e0(
    vr, vx, tnorm, mu, wall_temperature, selected_integration, vdiff,
):
    maxwellian = create_shifted_maxwellian(
        vr,
        vx,
        np.array([wall_temperature]),
        np.array([0.0]),
        mu,
        2,
        tnorm,
        distribution_integration=selected_integration,
        vdiff=vdiff,
    )
    if selected_integration == "pchip":
        energy, weights = distribution_energy_weights(
            maxwellian[:, :, 0], vr, vx, vdiff, tnorm
        )
        energy_nodes, _ = select_targeted_energy_nodes(energy, weights)
    else:
        energy_nodes = np.array([], dtype=float)
    return maxwellian, energy_nodes


def _atomic_grid_energy_nodes(selected_integration, configured_nodes, reference_nodes):
    configured_nodes = np.asarray(configured_nodes, dtype=float)
    if configured_nodes.size == 0:
        configured_nodes = np.array([0.0])
    else:
        configured_nodes = np.unique(configured_nodes)
    if selected_integration == "center":
        return configured_nodes
    return np.unique(np.concatenate((
        configured_nodes[configured_nodes > 0.0],
        np.asarray(reference_nodes, dtype=float),
    )))


def _coupled_velocity_remap(
    distribution, mesh_source, mesh_destination, selected_integration,
    do_warn, debug,
):
    return interp_fvrvxx(
        distribution,
        mesh_source,
        mesh_destination,
        do_warn=do_warn,
        debug=debug,
        distribution_integration=selected_integration,
        remapping_method=selected_integration,
        compensation_diagnostics=True,
    )


def kn1d(x, xlimiter, xsep, GaugeH2, mu, Ti, Te, n, vxi, LC, PipeDia,
         truncate = 1.0e-3, max_gen = 100,
         max_iter = 50,
         compute_errors = 0, debrief = 0,
         Hdebug = 0, Hdebrief = 0,
         H2debug = 0, H2debrief = 0, interp_debug = 0, File=None,
         config = None,
         config_path = None,
         return_gen0 = False, return_all_generations = False,
         return_fH_gen0 = False,
         distribution_integration = None,
         atomic_spacing_policy = "raise") -> dict:
    '''
    Computes the molecular and atomic neutral profiles for inputted profiles
    of Ti(x), Te(x), n(x), and molecular neutral pressure, GaugeH2, at the boundary using
    IDL routines Kinetic_H and Kinetic_H2. Molecular densities, ionization profiles,
    atomic densities and moments of the atomic distribution function, such as
    T0(x), Qin(x), qx0_total(x),... are returned.

    It is assumed that molecular neutrals with temperature equal to the wall temperature
    (~ 1/40 eV) are attacking the plasma at x=x(0).

    History: First coding 5/1/2001  -  B. LaBombard

    Parameters
    ----------
        x : ndarray(nx)
            Cross-field coordinate (meters)
        xlimiter : float
            Cross-field coordinate of limiter edge (meters) (for graphic on plots)
        xsep : float
            Cross-field coordinate separatrix (meters) (for graphic on plots)
        GaugeH2	: float
            Molecular pressure (mtorr)
        mu : float
            1=hydrogen, 2=deuterium
        Ti : ndarray(nx)
            Ion temperature profile (eV)
        Te : ndarray(nx)
            Electron temperature profile (eV)
        n : ndarray(nx)
            Density profile (m^-3)
        vxi	: ndarray(nx)
            Plasma velocity profile [negative is towards 'wall' (m s^-1)]
        LC : ndarray(nx)
            Connection length (surface to surface) along field lines to nearest limiters (meters)
                Zero values of LC are treated as LC=infinity.
        PipeDia	: ndarray(nx)
            Effective pipe diameter (meters)
                This variable allows collisions with the 'side-walls' to be simulated.
                If this variable is undefined, then PipeDia set set to zero. Zero values
                of PipeDia are ignored (i.e., treated as an infinite diameter).
        truncate : float, default=1.0e-3
            Convergence threshold for generations
                fH and fH2 are refined by iteration via routines Kinetic_H2 and Kinetic_H
                until the maximum change in molecular neutral density (over its profile) normalized to
                the maximum value of molecular density is less than this
                value in a subsequent iteration.
        max_gen : int, default=50
            Maximum number of collision generations to try including before giving up.
        max_iter : int, default=50
            Maximum number of outer fH/fH2 iterations before giving up. This guards against
            the loop cycling between two nearly identical states without ever meeting
            `truncate`. A warning is printed if the cap is reached.
        distribution_integration : {"center", "pchip"}, optional
            Selects final H/H2 physical moments and molecular boundary
            normalization, including one-sided PCHIP normalization when no smooth
            parent is supplied. It also selects compensation for Maxwellian
            construction and velocity remapping.
            Discrete transport, coupled wall particle accounting, internal
            kinetic moments, and collisions remain center-based. Default is
            "center".

    Returns
    -------
    KN1DResults

        Molecular info
            - xH2: ndarray(nxH2), Cross-field coordinate for molecular quantities (meters)
            - nH2: ndarray(nxH2), Neutral moleular density profile (m^-3)
            - GammaxH2: ndarray(nxH2), Neutral flux profile (# m^-2 s^-1)
            - TH2: ndarray(nxH2), Molecular neutral temperature profile (m^-3)
            - qxH2_total: ndarray(nxH2), Molecular neutral heat flux profile (watts m^-2)
            - nHP: ndarray(nxH2), Molecular ion density profile (m^-3)
            - THP: ndarray(nxH2), Molecular ion temperature profile (eV)
            - SH: ndarray(nxH2), Atomic source profile (m^-3 s^-1)
            - SP: ndarray(nxH2), Ion source profile (m^-3 s^-1)

        Atomic info
            - xH: ndarray(nxH), Cross-field coordinate for atomic quantities (meters)
            - nH: ndarray(nxH), Neutral atomic density profile (m^-3)
            - GammaxH: ndarray(nxH), Neutral flux profile (# m^-2 s^-1)
            - TH: ndarray(nxH), Atomic neutral temperature profile (m^-3)
            - qxH_total: ndarray(nxH), Atomic neutral heat flux profile (watts m^-2)
            - NetHSource: ndarray(nxH), Net source of atomic neutrals from molecular dissociation and recomb minus ionization (# m^-3)
            - Sion: ndarray(nxH), Atomic ionization rate (# m^-3)
            - QH_total: ndarray(nxH), Net rate of total energy transfer to atomic neutral species (watts m^-3)
            - SideWallH: ndarray(nxH), Atomic neutral sink rate arising from hitting the 'side walls' (m^-3 s^-1)
                    Unlike the molecules in Kinetic_H2, wall collisions result in the destruction of atoms.
                    This parameter is used to specify a resulting source of molecular
                    neutrals in Kinetic_H2. (molecular source = 2 times SideWallH)
            - Lyman: ndarray(nxH), Lyman-alpha emissivity (watts m^-3) using rate coefficients of L.C.Johnson and E. Hinnov
            - Balmer: ndarray(nxH), Balmer-alpha emissivity (watts m^-3) using rate coefficients of L.C.Johnson and E. Hinnov

        Combined
            - GammaHLim: float, 2*GammaxH2 + GammaxH at edge of limiter (# m^-2 s^-1)
    '''

    prompt = 'KN1D => '

    # --- Validate Config Options ---

    valid_ion_rates = ['collrad', 'jh', 'janev', 'adas', 'amjuel', 'degas2']
    valid_cx_rates = VALID_CX_RATE_OPTIONS
    valid_h2_rates = VALID_H2_RATE_OPTIONS
    valid_elastic_rates = VALID_ELASTIC_RATE_OPTIONS
    cfg_h, coll_h, cfg_h2, coll_h2 = convert_config_dict_to_dataclasses(config) if isinstance(config, dict) else convert_config_file_to_dataclasses(config_path or './config.toml')
    selected_integration = (
        distribution_integration
        if distribution_integration is not None
        else cfg_h.distribution_integration
    )
    selected_integration = validate_distribution_integration_method(selected_integration)
    if atomic_spacing_policy not in {"raise", "warn"}:
        raise ValueError("atomic_spacing_policy must be 'raise' or 'warn'")
    ion_rate_option = cfg_h.ion_rate
    recomb_rate_option = cfg_h.recomb_rate
    if cfg_h.cx_rate not in valid_cx_rates:
        raise ValueError(
            prompt
            + f"Invalid atomic CX rate option {cfg_h.cx_rate!r}; "
            + f"expected one of {', '.join(valid_cx_rates)}."
        )
    if cfg_h2.h2_rate not in valid_h2_rates:
        raise ValueError(
            prompt
            + f"Invalid H2 rate option {cfg_h2.h2_rate!r}; "
            + f"expected one of {', '.join(valid_h2_rates)}."
        )
    if cfg_h.elastic_rate not in valid_elastic_rates:
        raise ValueError(
            prompt
            + f"Invalid atomic elastic rate option {cfg_h.elastic_rate!r}; "
            + f"expected one of {', '.join(valid_elastic_rates)}."
        )
    if cfg_h2.elastic_rate not in valid_elastic_rates:
        raise ValueError(
            prompt
            + f"Invalid molecular elastic rate option {cfg_h2.elastic_rate!r}; "
            + f"expected one of {', '.join(valid_elastic_rates)}."
        )
    mesh_size_h2 = cfg_h2.mesh_size
    mesh_size_h = cfg_h.mesh_size
    grid_fctr_h2 = cfg_h2.grid_fctr
    grid_fctr_h = cfg_h.grid_fctr
    extra_bins_h2 = cfg_h2.extra_energy_bins_eV
    extra_bins_h = cfg_h.extra_energy_bins_eV
    nv_h2 = mesh_size_h2
    if ion_rate_option not in valid_ion_rates:
        raise Exception(prompt+"Invalid Ionization Rate Option used: '"+ion_rate_option+"', check config.toml")
    if (
        recomb_rate_option is not None
        and recomb_rate_option not in VALID_RECOMB_RATE_OPTIONS
    ):
        raise ValueError(
            prompt
            + f"Invalid recombination rate option {recomb_rate_option!r}; "
            + f"expected one of {', '.join(VALID_RECOMB_RATE_OPTIONS)}."
        )


    # --- Generate Meshes ---

    # Determine optimized vr, vx, grid for kinetc_h2 (molecules, M)
    Eneut = np.unique(np.concatenate([[0.003,0.01,0.03,0.1,0.3,1.0,3.0], extra_bins_h2]))
    fctr_h2 = grid_fctr_h2
    if GaugeH2 > 15.0:
        fctr_h2 = fctr_h2 * 15 / GaugeH2

    kh2_mesh = KineticMesh(
        'h2', mu, x, Ti, Te, n, PipeDia, E0=Eneut, nv=nv_h2,
        fctr=fctr_h2, h2_rate=cfg_h2.h2_rate,
    )

    molecular_differentials = VSpace_Differentials(kh2_mesh.vr, kh2_mesh.vx)
    Maxwell, targeted_atomic_e0 = _wall_maxwellian_and_atomic_e0(
        kh2_mesh.vr,
        kh2_mesh.vx,
        kh2_mesh.Tnorm,
        mu,
        CONST.TWALL,
        selected_integration,
        molecular_differentials,
    )
    full_fh2BC = Maxwell[:, :, 0].copy()
    E0_h = _atomic_grid_energy_nodes(
        selected_integration, extra_bins_h, targeted_atomic_e0
    )
    native_E0_h = _atomic_grid_energy_nodes("center", extra_bins_h, np.array([]))

    # Determine optimized vr, vx grid for kinetic_h (atoms, A)
    fctr_h = grid_fctr_h
    if GaugeH2 > 30.0:
        fctr_h = fctr_h * 30 / GaugeH2

    # Generates Johnson_Hinnov class, Used in place of IDL version's JH_Coef Common block
    jh = Johnson_Hinnov()

    nv_h = mesh_size_h
    kh_mesh = KineticMesh(
        'h', mu, x, Ti, Te, n, PipeDia, jh=jh, E0=native_E0_h, nv=nv_h,
        fctr=fctr_h, ion_rate=ion_rate_option, cx_rate=cfg_h.cx_rate,
        simple_cx=coll_h.SIMPLE_CX,
    )
    if selected_integration == "pchip":
        kh_mesh.insert_radial_velocity_nodes(
            np.sqrt(targeted_atomic_e0 / kh_mesh.Tnorm)
        )


    # --- Initialize variables ---

    # Initialize fH and fH2

    fH = np.zeros((kh_mesh.vr.size,kh_mesh.vx.size,kh_mesh.x.size))
    fH2 = np.zeros((kh2_mesh.vr.size,kh2_mesh.vx.size,kh2_mesh.x.size))
    nH2 = np.zeros(kh2_mesh.x.size)
    nHP = np.zeros(kh2_mesh.x.size)
    THP = np.zeros(kh2_mesh.x.size)

    # Directed random velocity of diatomic molecule
    v0_bar = np.sqrt((8.0*CONST.TWALL*CONST.Q) / (np.pi*2*mu*CONST.H_MASS))
    # Set up molecular flux BC from inputted neutral pressure
    ipM = np.where(kh2_mesh.vx > 0)

    # Convert pressure (mtorr) to molecular density and flux
    fh2BC = np.zeros((kh2_mesh.vr.size,kh2_mesh.vx.size), float)
    DensM = 3.537e19*GaugeH2
    GammaxH2BC = 0.25*DensM*v0_bar
    fh2BC[:, ipM] = full_fh2BC[:, ipM]

    # Compute NuLoss (Cs/LC)
    Cs_LC = np.zeros(LC.size)
    for ii in range(LC.size):
        if LC[ii] > 0:
            Cs_LC[ii] = np.sqrt(CONST.Q*(Ti[ii] + Te[ii]) / (mu*CONST.H_MASS)) / LC[ii]
    NuLoss = interp_1d(x, Cs_LC, kh2_mesh.x)


    #  Compute first guess SpH2
    #_____________________________________________________________________________________________________________
    #   If plasma recycling accounts for molecular source, then SpH2 = 1/2 n Cs/LC (1/2 accounts for H2 versus H)
    #   But, allow for SpH2 to be proportional to this function:
    #      SpH2 = beta n Cs/LC
    #   with beta being an adjustable parameter, set by achieving a net H flux of zero onto the wall.
    #   For first guess of beta, set the total molecular source according to the formula
    #
    # (See notes "Procedure to adjust the normalization of the molecular source at the
    #   limiters (SpH2) to attain a net zero atom/molecule flux from wall")
    #
    #	Integral{SpH2}dx =  (2/3) GammaxH2BC = beta Integral{n Cs/LC}dx
    #______________________________________________________________________________________________________________

    SpH2_hat = interp_1d(x, n*Cs_LC, kh2_mesh.x, fill_value="extrapolate")

    SpH2_hat /= np.trapezoid(SpH2_hat, kh2_mesh.x)
    beta = (2/3)*GammaxH2BC
    SpH2 = beta*SpH2_hat
    SH2 = SpH2


    #   Interpolate for vxiM and vxiA

    interpfunc = interpolate.interp1d(x, vxi, fill_value="extrapolate")
    vxiM = interpfunc(kh2_mesh.x)
    vxiA = interpfunc(kh_mesh.x)


    # Compute mesh differentials

    vthM = np.sqrt(2*CONST.Q*kh2_mesh.Tnorm/(mu*CONST.H_MASS))
    kh2_differentials = molecular_differentials

    #NOTE Used in gammalim calculation, will be needed later
    vthA = np.sqrt(2*CONST.Q*kh_mesh.Tnorm/(mu*CONST.H_MASS))  # noqa: F841
    kh_differentials = VSpace_Differentials(kh_mesh.vr, kh_mesh.vx)  # noqa: F841

    #  Test for v0_bar consistency in the numerics by computing it from a half maxwellian at the wall temperature

    wall_moments = integrate_distribution_moments(
        fh2BC, kh2_mesh.vr, kh2_mesh.vx, ("density", "axial_flux"),
        vdiff=kh2_differentials,
        axial_indices=kh2_mesh.vx > 0,
    )
    nbarHMax = wall_moments["density"]
    fh2BC_axial_flux = wall_moments["axial_flux"]
    vbarM = 2*vthM*fh2BC_axial_flux/nbarHMax
    vbarM_error = abs(vbarM - v0_bar)/max(vbarM, v0_bar)

    mwell = Maxwell[:,:,0]

    maxwell_moments = integrate_distribution_moments(
        mwell, kh2_mesh.vr, kh2_mesh.vx, ("density", "axial_flux"),
        vdiff=kh2_differentials,
    )
    nbarMax = maxwell_moments["density"]
    UxMax = vthM*maxwell_moments["axial_flux"]/nbarMax

    TMax = 2*mu*CONST.H_MASS*(vthM**2)*integrate_distribution_moments(
        mwell, kh2_mesh.vr, kh2_mesh.vx, ("total_random_energy",),
        vdiff=kh2_differentials, reference_velocity=UxMax/vthM,
    )["total_random_energy"]/(3*CONST.Q*nbarMax)

    UxHMax = vthM*fh2BC_axial_flux/nbarHMax
    THMax = (2*mu*CONST.H_MASS)*(vthM**2)*integrate_distribution_moments(
        fh2BC, kh2_mesh.vr, kh2_mesh.vx, ("total_random_energy",),
        vdiff=kh2_differentials, reference_velocity=UxHMax/vthM,
        axial_indices=kh2_mesh.vx > 0,
    )["total_random_energy"]/(3*CONST.Q*nbarHMax)

    if compute_errors and debrief:
        print(prompt+'VbarM_error: '+sval(vbarM_error))
        print(prompt+'TWall Maxwellian: '+sval(TMax))
        print(prompt+'TWall Half Maxwellian: '+sval(THMax))


    # --- Setup Procedure Classes ---

    GammaxHBC = 0
    fHBC = np.zeros((kh_mesh.vr.size,kh_mesh.vx.size))
    kinetic_h = KineticH(kh_mesh, mu, vxiA, fHBC, GammaxHBC, jh=jh,
                         ni_correct=True, truncate=truncate, max_gen=max_gen,
                         compute_errors=compute_errors, debrief=Hdebrief, debug=Hdebug,
                         config=cfg_h, coll_config=coll_h,
                         return_gen0=return_gen0, return_all_generations=return_all_generations,
                         return_fH_gen0=return_fH_gen0,
                         distribution_integration=selected_integration,
                         grid_spacing_policy=atomic_spacing_policy)

    kinetic_h2 = KineticH2(kh2_mesh, mu, vxiM, fh2BC, GammaxH2BC, NuLoss, SH2,
                            compute_h_source=True, ni_correct=True, truncate=truncate, max_gen=max_gen,
                            compute_errors=compute_errors, debrief=H2debrief, debug=H2debug,
                            config=cfg_h2, coll_config=coll_h2,
                            distribution_integration=selected_integration,
                            full_fH2BC=full_fh2BC)


    # --- Begin Iteration ---

    print(prompt+"Satisfaction condition: ", truncate)


    if isinstance(max_iter, (bool, np.bool_)) or not isinstance(max_iter, (int, np.integer)) or max_iter < 1:
        raise ValueError("max_iter must be a positive integer")
    counter = 0
    coupled_convergence_status = "iteration_limit"
    coupled_density_residual = np.inf
    coupled_wall_residual = np.inf
    EH_hist = np.array([0.0])
    SI_hist = np.array([0.0])
    grid_evolution_diagnostics = []
    remapping_compensation_diagnostics = []
    while True:
        # Iterates through solving fh and fh2 until they satisfy boltzmans equation

        counter += 1
        if debrief:
            print(prompt+'fH/fH2 Iteration: '+sval(counter))
        nH2_saved = nH2

        # interpolate fH data onto H2 mesh: fH -> fHM
        do_warn = 5e-3
        fHM, diagnostics = _coupled_velocity_remap(
            fH, kh_mesh, kh2_mesh, selected_integration, do_warn, interp_debug
        )
        remapping_compensation_diagnostics.extend(
            {"iteration": counter, "transfer": "fH->fHM", **row}
            for row in diagnostics
        )

        # --- Run kinetic_h2 ---

        kh2_results = kinetic_h2.run_procedure(fHM, SH2, fH2, nHP, THP)

        fH2 = kh2_results.fH2
        nHP = kh2_results.nHP
        THP = kh2_results.THP
        nH2 = kh2_results.nH2
        for spatial_index, x_value in enumerate(kh2_mesh.x):
            diagnostic = assess_distribution_energy_resolution(
                fH2[:, :, spatial_index],
                kh2_mesh.vr,
                kh2_mesh.vx,
                kh2_differentials,
                kh2_mesh.Tnorm,
                E0_h[E0_h > 0.0],
            )
            grid_evolution_diagnostics.append({
                "iteration": counter,
                "x_index": spatial_index,
                "x": float(x_value),
                **diagnostic,
            })

        # Interpolate H2 data onto H mesh: fH2 -> fH2A, fSH -> fSHA, nHP -> nHPA, THP -> THPA
        do_warn = 5.0E-3
        fH2A, diagnostics = _coupled_velocity_remap(
            fH2, kh2_mesh, kh_mesh, selected_integration, do_warn, interp_debug
        )
        remapping_compensation_diagnostics.extend(
            {"iteration": counter, "transfer": "fH2->fH2A", **row}
            for row in diagnostics
        )
        fSHA, diagnostics = _coupled_velocity_remap(
            kh2_results.fSH, kh2_mesh, kh_mesh,
            selected_integration, do_warn, interp_debug,
        )
        remapping_compensation_diagnostics.extend(
            {"iteration": counter, "transfer": "fSH->fSHA", **row}
            for row in diagnostics
        )

        nHPA = np.interp(kh_mesh.x, kh2_mesh.x, nHP, left=0, right=0)
        THPA = np.interp(kh_mesh.x, kh2_mesh.x, THP, left=0, right=0)


        # --- Run kinetic_h ---

        kh_results = kinetic_h.run_procedure(fH2A, fSHA, fH, nHPA, THPA)

        fH = kh_results.fH


        # Interpolate SideWallH data onto H2 mesh: SideWallH -> SideWallHM
        SideWallHM = np.interp(kh2_mesh.x, kh_mesh.x, kh_results.SideWallH, left=0, right=0)

        # Adjust SpH2 to achieve net zero hydrogen atom/molecule flux from wall
        # (See notes "Procedure to adjust the normalization of the molecular source at the
        # limiters (SpH2) to attain a net zero atom/molecule flux from wall")

        # Compute source integrals and the coupled wall particle balance
        SI = np.trapezoid(SpH2, kh2_mesh.x)
        SwallI = np.trapezoid(0.5*SideWallHM, kh2_mesh.x)
        molecular_incoming_flux = kinetic_h2.GammaxH2_incoming
        molecular_outgoing_flux_signed = kinetic_h2.GammaxH2_outgoing
        if molecular_incoming_flux < 0.0 or molecular_outgoing_flux_signed > 0.0:
            raise ValueError("Selected-method molecular boundary flux has an unexpected sign")
        molecular_outgoing_flux = -molecular_outgoing_flux_signed
        atomic_outgoing_flux = float(-kh_results.GammaxH[0])
        if atomic_outgoing_flux < 0.0:
            raise ValueError("Selected-method atomic outgoing flux has an unexpected sign")
        particle_balance = coupled_wall_particle_balance(
            molecular_incoming_flux,
            molecular_outgoing_flux,
            atomic_outgoing_flux,
            SI,
            SwallI,
            GammaxH2BC,
        )
        molecular_flux_tolerance = 1e-12*max(
            abs(molecular_incoming_flux),
            abs(molecular_outgoing_flux),
        )
        if not np.isclose(
            particle_balance["molecular_net_flux"],
            kh2_results.GammaxH2[0],
            rtol=1e-12,
            atol=molecular_flux_tolerance,
        ):
            raise RuntimeError(
                "Selected-method molecular incoming minus outgoing flux does not "
                "match kh2_results.GammaxH2[0]"
            )
        EH = particle_balance["EH"]

        # Option: print normalized flux error
        nEH = particle_balance["nEH"]
        coupled_wall_residual = float(nEH)
        if debrief and compute_errors:
            print(prompt, 'Normalized Hydrogen Flux Error: ', sval(nEH))

        # Compute Adjustment
        SI = particle_balance["updated_SI"]

        # Rescale SpH2 to have new integral value, SI
        SpH2 = SI*SpH2_hat
        EH_hist = np.append(EH_hist, EH)
        SI_hist = np.append(SI_hist, SI)

        # Set total H2 source
        SH2 = SpH2 + 0.5*SideWallHM

        if compute_errors:
            _RxH_H2 = np.interp(kh_mesh.x, kh2_mesh.x, kinetic_h2.Output.RxH_H2, left=0, right=0)
            DRx = _RxH_H2 + kinetic_h.Output.RxH2_H
            nDRx = np.max(np.abs(DRx)) / np.max(np.abs(np.array([_RxH_H2, kinetic_h.Output.RxH2_H])))
            if debrief:
                print(prompt, 'Normalized H2 <-> H Momentum Transfer Error: ', sval(nDRx))


        Delta_nH2 = np.abs(kh2_results.nH2-nH2_saved)
        density_change = float(np.max(Delta_nH2))
        density_scale = float(np.max(np.abs(kh2_results.nH2)))
        coupled_density_residual = (
            density_change/density_scale if density_scale > 0.0
            else (0.0 if density_change == 0.0 else np.inf)
        )
        density_converged = (
            density_change == 0.0 if density_scale == 0.0
            else density_change <= truncate*density_scale
        )
        if debrief:
            print(prompt, 'Maximum Normalized change in nH2: ', sval(coupled_density_residual))

        if density_converged:
            coupled_convergence_status = "density_converged"
            break

        if counter >= max_iter:
            coupled_convergence_status = "iteration_limit"
            print(
                prompt + f'WARNING: fH/fH2 loop reached {max_iter} iterations without '
                f'converging: nDelta_nH2 = {coupled_density_residual:.3e} '
                f'(truncate = {truncate:.1e})'
            )
            break

    # --- End Iteration ---

    pchip_h2 = None
    pchip_h = None
    if selected_integration == "pchip":
        pchip_h2 = dict(
            n=kh2_results.nH2,
            Gammax=kh2_results.GammaxH2,
            Vx=kh2_results.VxH2,
            p=kh2_results.pH2,
            TH=kh2_results.TH2,
            pi_xx=kinetic_h2.Output.piH2_xx,
            pi_yy=kinetic_h2.Output.piH2_yy,
            pi_zz=kinetic_h2.Output.piH2_zz,
            qx=kh2_results.qxH2,
            qx_total=kh2_results.qxH2_total,
        )
        pchip_h = dict(
            n=kh_results.nH,
            Gammax=kh_results.GammaxH,
            Vx=kh_results.VxH,
            p=kh_results.pH,
            TH=kh_results.TH,
            pi_xx=kinetic_h.Output.piH_xx,
            pi_yy=kinetic_h.Output.piH_yy,
            pi_zz=kinetic_h.Output.piH_zz,
            qx=kh_results.qxH,
            qx_total=kh_results.qxH_total,
        )

    #NOTE Add gammaHLim
    gamma_h2 = np.interp(kh_mesh.x, kh2_mesh.x, kh2_results.GammaxH2)
    gam = 2*gamma_h2 + kh_results.GammaxH
    GammaHLim = interp_1d(kh_mesh.x, gam, xlimiter)



    # --- Compute Lyman and Balmer Alpha ---

    _use_adas_emissivity = (ion_rate_option != 'jh') and adas_emissivity.available
    if _use_adas_emissivity:
        Lyman = adas_emissivity.lyman_alpha(kh_mesh.ne, kh_mesh.Te, kh_results.nH)
        Balmer = adas_emissivity.balmer_alpha(kh_mesh.ne, kh_mesh.Te, kh_results.nH)
        print(prompt, 'Lyman/Balmer emissivity: ADAS PEC')
    else:
        Lyman = jh.lyman_alpha(kh_mesh.ne, kh_mesh.Te, kh_results.nH, no_null=1)
        Balmer = jh.balmer_alpha(kh_mesh.ne, kh_mesh.Te, kh_results.nH, no_null=1)
        if ion_rate_option != 'jh':
            print(prompt, 'Warning: ADAS PEC data unavailable; Lyman/Balmer emissivity using Johnson-Hinnov')


    # --- Store Results ---

    # Determine output directory
    out_dir = Path('Results') / 'output' if File is None else Path(File)
    out_dir.mkdir(parents=True, exist_ok=True)
    print(prompt, "Saving files to", out_dir)
    diagnostic_fields = (
        "positive_energy_weight",
        "energy_peak_log_bin_eV",
        "energy_q10_eV",
        "energy_q75_eV",
        "energy_q90_eV",
        "energy_width_q90_minus_q10_eV",
        "selected_node_count",
        "selected_nodes_in_q10_q90",
        "nearest_log_distance_to_peak",
        "nearest_log_distance_to_quantiles",
    )
    np.savez_compressed(
        out_dir / "KN1D_remapping_compensation_diagnostics.npz",
        selected_integration=np.asarray(selected_integration),
        iteration=np.asarray([
            row["iteration"] for row in remapping_compensation_diagnostics
        ], dtype=int),
        transfer=np.asarray([
            row["transfer"] for row in remapping_compensation_diagnostics
        ]),
        plane=np.asarray([
            row["plane"] for row in remapping_compensation_diagnostics
        ], dtype=int),
        status=np.asarray([
            row["status"] for row in remapping_compensation_diagnostics
        ]),
        iterations=np.asarray([
            row["iterations"] for row in remapping_compensation_diagnostics
        ], dtype=int),
        pchip_reconstructions=np.asarray([
            row["pchip_reconstructions"] for row in remapping_compensation_diagnostics
        ], dtype=int),
        runtime_seconds=np.asarray([
            row["runtime_seconds"] for row in remapping_compensation_diagnostics
        ]),
        normalization_factor=np.asarray([
            row["normalization_factor"] for row in remapping_compensation_diagnostics
        ]),
        normalized_velocity_residual=np.asarray([
            row["normalized_velocity_residual"] for row in remapping_compensation_diagnostics
        ]),
        normalized_energy_residual=np.asarray([
            row["normalized_energy_residual"] for row in remapping_compensation_diagnostics
        ]),
    )
    np.savez_compressed(
        out_dir / "KN1D_atomic_grid_resolution.npz",
        iteration=np.asarray([
            row["iteration"] for row in grid_evolution_diagnostics
        ], dtype=int),
        x_index=np.asarray([
            row["x_index"] for row in grid_evolution_diagnostics
        ], dtype=int),
        x=np.asarray([row["x"] for row in grid_evolution_diagnostics]),
        selected_E0_nodes_eV=E0_h[E0_h > 0.0],
        **{
            field: np.asarray([row[field] for row in grid_evolution_diagnostics])
            for field in diagnostic_fields
        },
    )

    # KN1D_input: raw user inputs + interpolated profiles on each mesh
    np.savez(out_dir / 'KN1D_input.npz',
            x=x, xlimiter=xlimiter, xsep=xsep, GaugeH2=GaugeH2,
            mu=mu, Ti=Ti, Te=Te, n=n, vxi=vxi, LC=LC,
            PipeDia=PipeDia, truncate=truncate,
            xH2=kh2_mesh.x, TiM=kh2_mesh.Ti, TeM=kh2_mesh.Te, nM=kh2_mesh.ne,
            PipeDiaM=kh2_mesh.PipeDia, vxM=kh2_mesh.vx, vrM=kh2_mesh.vr, TnormM=kh2_mesh.Tnorm,
            xH=kh_mesh.x, TiA=kh_mesh.Ti, TeA=kh_mesh.Te, nA=kh_mesh.ne,
            PipeDiaA=kh_mesh.PipeDia, vxA=kh_mesh.vx, vrA=kh_mesh.vr, TnormA=kh_mesh.Tnorm,
            E0A=E0_h)

    # KN1D_mesh: snapshot of mesh state (mirrors IDL KN1D_mesh save set, used for restart/comparison)
    np.savez(out_dir / 'KN1D_mesh.npz',
            x_s=x, GaugeH2_s=GaugeH2, mu_s=mu,
            Ti_s=Ti, Te_s=Te, n_s=n, vxi_s=vxi,
            LC_s=LC, PipeDia_s=PipeDia,
            xH2_s=kh2_mesh.x, vxM_s=kh2_mesh.vx, vrM_s=kh2_mesh.vr, TnormM_s=kh2_mesh.Tnorm,
            xH_s=kh_mesh.x, vxA_s=kh_mesh.vx, vrA_s=kh_mesh.vr, TnormA_s=kh_mesh.Tnorm,
            E0A_s=E0_h)

    # KN1D_H2: full molecular output
    np.savez(out_dir / 'KN1D_H2.npz',
            xH2=kh2_mesh.x,
            fH2=kh2_results.fH2,
            nH2=kh2_results.nH2,
            GammaxH2=kh2_results.GammaxH2,
            VxH2=kh2_results.VxH2,
            pH2=kh2_results.pH2,
            TH2=kh2_results.TH2,
            qxH2=kh2_results.qxH2,
            qxH2_total=kh2_results.qxH2_total,
            Sloss=kh2_results.Sloss,
            QH2=kh2_results.QH2,
            RxH2=kh2_results.RxH2,
            QH2_total=kh2_results.QH2_total,
            AlbedoH2=kh2_results.AlbedoH2,
            nHP=kh2_results.nHP,
            THP=kh2_results.THP,
            fSH=kh2_results.fSH,
            SH=kh2_results.SH,
            SP=kh2_results.SP,
            SHP=kh2_results.SHP,
            NuE=kh2_results.NuE,
            NuDis=kh2_results.NuDis,
            piH2_xx=kinetic_h2.Output.piH2_xx,
            piH2_yy=kinetic_h2.Output.piH2_yy,
            piH2_zz=kinetic_h2.Output.piH2_zz,
            RxH2CX=kinetic_h2.Output.RxH2CX,
            RxH_H2=kinetic_h2.Output.RxH_H2,
            RxP_H2=kinetic_h2.Output.RxP_H2,
            RxW_H2=kinetic_h2.Output.RxW_H2,
            EH2CX=kinetic_h2.Output.EH2CX,
            EH_H2=kinetic_h2.Output.EH_H2,
            EP_H2=kinetic_h2.Output.EP_H2,
            EW_H2=kinetic_h2.Output.EW_H2,
            Epara_PerpH2_H2=kinetic_h2.Output.Epara_PerpH2_H2,
            GammaxH2_plus=kh2_results.GammaxH2[0],
            GammaxH2_minus=kh2_results.GammaxH2[-1],
            **({
                'nH2_pchip': pchip_h2['n'],
                'GammaxH2_pchip': pchip_h2['Gammax'],
                'VxH2_pchip': pchip_h2['Vx'],
                'pH2_pchip': pchip_h2['p'],
                'TH2_pchip': pchip_h2['TH'],
                'piH2_xx_pchip': pchip_h2['pi_xx'],
                'piH2_yy_pchip': pchip_h2['pi_yy'],
                'piH2_zz_pchip': pchip_h2['pi_zz'],
                'qxH2_pchip': pchip_h2['qx'],
                'qxH2_total_pchip': pchip_h2['qx_total'],
            } if pchip_h2 is not None else {}))

    # KN1D_H: full atomic output
    np.savez(out_dir / 'KN1D_H.npz',
            xH=kh_mesh.x,
            fH=kh_results.fH,
            nH=kh_results.nH,
            GammaxH=kh_results.GammaxH,
            VxH=kh_results.VxH,
            pH=kh_results.pH,
            TH=kh_results.TH,
            qxH=kh_results.qxH,
            qxH_total=kh_results.qxH_total,
            NetHSource=kh_results.NetHSource,
            Sion=kh_results.Sion,
            SideWallH=kh_results.SideWallH,
            QH=kh_results.QH,
            RxH=kh_results.RxH,
            QH_total=kh_results.QH_total,
            AlbedoH=kh_results.AlbedoH,
            GammaHLim=GammaHLim,
            piH_xx=kinetic_h.Output.piH_xx,
            piH_yy=kinetic_h.Output.piH_yy,
            piH_zz=kinetic_h.Output.piH_zz,
            RxHCX=kinetic_h.Output.RxHCX,
            RxH2_H=kinetic_h.Output.RxH2_H,
            RxP_H=kinetic_h.Output.RxP_H,
            RxW_H=kinetic_h.Output.RxW_H,
            EHCX=kinetic_h.Output.EHCX,
            EH2_H=kinetic_h.Output.EH2_H,
            EP_H=kinetic_h.Output.EP_H,
            EW_H=kinetic_h.Output.EW_H,
            Epara_PerpH_H=kinetic_h.Output.Epara_PerpH_H,
            SourceH=kinetic_h.Output.SourceH,
            SRecomb=kinetic_h.Output.SRecomb,
            EH_hist=EH_hist,
            SI_hist=SI_hist,
            Lyman=Lyman,
            Balmer=Balmer,
            **({'nH_gen0': kh_results.nH_gen0} if kh_results.nH_gen0 is not None else {}),
            **({'nH_generations': kh_results.nH_generations} if kh_results.nH_generations is not None else {}),
            **({'fH_gen0': kh_results.fH_gen0} if kh_results.fH_gen0 is not None else {}),
            **({
                'nH_pchip': pchip_h['n'],
                'GammaxH_pchip': pchip_h['Gammax'],
                'VxH_pchip': pchip_h['Vx'],
                'pH_pchip': pchip_h['p'],
                'TH_pchip': pchip_h['TH'],
                'piH_xx_pchip': pchip_h['pi_xx'],
                'piH_yy_pchip': pchip_h['pi_yy'],
                'piH_zz_pchip': pchip_h['pi_zz'],
                'qxH_pchip': pchip_h['qx'],
                'qxH_total_pchip': pchip_h['qx_total'],
            } if pchip_h is not None else {}))

    # config snapshot — read before opening to avoid truncating the source file
    if config_path is not None:
        config_snapshot = get_config(config_path)
        config_snapshot.setdefault("numerical", {})["distribution_integration"] = selected_integration
        config_toml = out_dir / 'config.toml'
        with config_toml.open('wb') as f:
            tomli_w.dump(config_snapshot, f)

    # Format Results into Dataclass
    results = KN1DResults(kh2_mesh.x,
                          kh2_results.nH2,
                          kh2_results.GammaxH2,
                          kh2_results.TH2,
                          kh2_results.qxH2_total,
                          kh2_results.nHP,
                          kh2_results.THP,
                          kh2_results.SH,
                          kh2_results.SP,

                          kh_mesh.x,
                          kh_results.nH,
                          kh_results.GammaxH,
                          kh_results.TH,
                          kh_results.qxH_total,
                          kh_results.NetHSource,
                          kh_results.Sion,
                          kh_results.QH_total,
                          kh_results.SideWallH,
                          Lyman,
                          Balmer,

                          GammaHLim,
                          distribution_integration=selected_integration,
                          coupled_convergence_status=coupled_convergence_status,
                          coupled_iterations=counter,
                          coupled_density_residual=float(coupled_density_residual),
                          coupled_wall_residual=float(coupled_wall_residual),
                          nH2_pchip=(pchip_h2['n'] if pchip_h2 is not None else None),
                          GammaxH2_pchip=(pchip_h2['Gammax'] if pchip_h2 is not None else None),
                          VxH2_pchip=(pchip_h2['Vx'] if pchip_h2 is not None else None),
                          pH2_pchip=(pchip_h2['p'] if pchip_h2 is not None else None),
                          TH2_pchip=(pchip_h2['TH'] if pchip_h2 is not None else None),
                          piH2_xx_pchip=(pchip_h2['pi_xx'] if pchip_h2 is not None else None),
                          piH2_yy_pchip=(pchip_h2['pi_yy'] if pchip_h2 is not None else None),
                          piH2_zz_pchip=(pchip_h2['pi_zz'] if pchip_h2 is not None else None),
                          qxH2_pchip=(pchip_h2['qx'] if pchip_h2 is not None else None),
                          qxH2_total_pchip=(pchip_h2['qx_total'] if pchip_h2 is not None else None),
                          nH_pchip=(pchip_h['n'] if pchip_h is not None else None),
                          GammaxH_pchip=(pchip_h['Gammax'] if pchip_h is not None else None),
                          VxH_pchip=(pchip_h['Vx'] if pchip_h is not None else None),
                          pH_pchip=(pchip_h['p'] if pchip_h is not None else None),
                          TH_pchip=(pchip_h['TH'] if pchip_h is not None else None),
                          piH_xx_pchip=(pchip_h['pi_xx'] if pchip_h is not None else None),
                          piH_yy_pchip=(pchip_h['pi_yy'] if pchip_h is not None else None),
                          piH_zz_pchip=(pchip_h['pi_zz'] if pchip_h is not None else None),
                          qxH_pchip=(pchip_h['qx'] if pchip_h is not None else None),
                          qxH_total_pchip=(pchip_h['qx_total'] if pchip_h is not None else None))

    return results
