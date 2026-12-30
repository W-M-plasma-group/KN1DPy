import numpy as np
from numpy.typing import NDArray

from .common import constants as CONST
from .rates.collrad.collrad_sigmav_ion_h0 import collrad_sigmav_ion_h0
from .rates.adas.adas_ionisation import scd_adas
from .rates.janev.sigmav_cx_h0 import sigmav_cx_h0
from .rates.janev.sigmav_cx_hh import sigmav_cx_hh
from .rates.janev.sigmav_h1s_h1s_hh import sigmav_h1s_h1s_hh
from .rates.janev.sigmav_h1s_h2s_hh import sigmav_h1s_h2s_hh
from .rates.janev.sigmav_ion_h0 import sigmav_ion_h0
from .rates.janev.sigmav_ion_hh import sigmav_ion_hh
from .rates.amjuel.sigmav_ion_h0 import sigmav_ion_h0_amjuel
from .rates.degas2.degas2_rates import (
    degas2_cx,
    degas2_h2dis,
    degas2_h2dision,
    degas2_h2ion,
    degas2_ionize,
)
from .rates.hydhel import (
    hydhel_reference_energy_ev,
    sigmav_cx_h0_hydhel_h3,
)
from .rates.hydhel.h1_cx_h0_data import CROSS_SECTION_MASS_AMU
from .rates.hydhel.sigma_cx_h0 import AMU_KG
from .rates.johnson_hinnov.johnson_hinnov import Johnson_Hinnov
from .utils import (
    VALID_CX_RATE_OPTIONS,
    VALID_H2_RATE_OPTIONS,
    interp_1d,
    reverse,
)


class KineticMesh:
    '''
    Mesh data for kinetic_neutrals procedure

    Attributes
    ----------
        mesh_type : str
            Type of mesh data
            - 'h' for atomic
            - 'h2' for molecular
        x : ndarray
            spatial coordinates
        vx : ndarray
            axial velocity coordinates
        vr : ndarray
            radial velocity coordinates
        Ti : ndarray
            ion temperature profile interpolated over x
        Te : ndarray
            electron temperature profile interpolated over x
        ne : ndarray
            density profile interpolated over x
        PipeDia : ndarray
            effective pipe diameter interpolated over x
        Tnorm : float
            Average ion temperature
    '''

    def __init__( #NOTE Simplify this later, consider using class inheritance
            self,
            mesh_type   : str, #'h' for kinetic_h_mesh, 'h2' for kinetic_h2_mesh
            mu          : int,
            x           : NDArray,
            Ti          : NDArray,
            Te          : NDArray,
            n           : NDArray,
            PipeDia     : NDArray,
            jh          : Johnson_Hinnov = None,
            E0          : NDArray | None = None,
            nv          : int      = 10,
            fctr        : float    = 0.3,
            ion_rate    : str      = 'adas',
            cx_rate     : str      = 'janev',
            h2_rate     : str      = 'janev',
            simple_cx   : bool     = False,
        ):
        """Build the neutral spatial and velocity meshes.

        For atomic hydrogen, ADAS, AMJUEL, and DEGAS-2 ionization coefficients
        are used in both initial and refined estimates. The legacy initial
        estimate for COLLRAD and Johnson-Hinnov remains Janev; their selected
        coefficients are used in the refined estimate. Density-dependent
        coefficients receive electron density in m^-3 and temperature in eV.
        The molecular mesh uses the selected ``h2_rate`` for its destruction
        estimate. A DEGAS-2 CX estimate is used only with simple CX; full CX
        retains the Janev cross-section kernel because DEGAS-2 supplies only
        a Maxwellian-averaged coefficient.
        """

        print("generating kinetic_" + mesh_type + "_mesh")

        if mesh_type == 'h' and cx_rate not in VALID_CX_RATE_OPTIONS:
            raise ValueError(
                f"Invalid atomic CX rate option {cx_rate!r}; "
                f"expected one of {', '.join(VALID_CX_RATE_OPTIONS)}."
            )
        if mesh_type == 'h2' and h2_rate not in VALID_H2_RATE_OPTIONS:
            raise ValueError(
                f"Invalid H2 rate option {h2_rate!r}; "
                f"expected one of {', '.join(VALID_H2_RATE_OPTIONS)}."
            )

        x, Ti, Te, n, PipeDia = (
            np.asarray(value, dtype=float) for value in (x, Ti, Te, n, PipeDia)
        )
        if x.ndim != 1 or x.size < 2 or not np.all(np.isfinite(x)) or np.any(np.diff(x) <= 0.0):
            raise ValueError("x must be a finite, strictly increasing one-dimensional grid")
        if any(value.shape != x.shape or not np.all(np.isfinite(value)) for value in (Ti, Te, n, PipeDia)):
            raise ValueError("Ti, Te, n, and PipeDia must be finite profiles matching x")
        if np.any(Ti <= 0.0) or np.any(Te <= 0.0) or np.any(n < 0.0) or np.any(PipeDia < 0.0):
            raise ValueError("Temperatures must be positive; density and PipeDia must be nonnegative")
        if not np.isfinite(mu) or mu <= 0.0:
            raise ValueError("mu must be finite and strictly positive")
        if not np.isfinite(fctr) or fctr <= 0.0:
            raise ValueError("fctr must be finite and strictly positive")
        if isinstance(nv, (bool, np.bool_)) or not isinstance(nv, (int, np.integer)) or nv < 1:
            raise ValueError("nv must be a positive integer")
        E0 = np.array([0.0]) if E0 is None else np.asarray(E0, dtype=float)
        if E0.ndim != 1 or not np.all(np.isfinite(E0)):
            raise ValueError("E0 must be a one-dimensional array of finite energies")

        #Get mesh size from config file (should be passed as inputs!)
        #cfg = get_config(config_path) if isinstance(config_path, str) else {}
        #if nv is None:
        #    nv = cfg.get("kinetic_" + mesh_type, {}).get("mesh_size", 10)
        #if fctr is None:
        #    fctr = cfg.get("kinetic_" + mesh_type, {}).get("grid_fctr", 0.3)

        # estimate Interaction rate with side walls
        #NOTE Commented gamma_wall calculations here, revisit later

        if mesh_type == 'h':
            # Estimate total reaction rate for destruction of hydrogen atoms and for interation with side walls
            if ion_rate == 'adas':
                ioniz_rate = scd_adas(n, Te)
            elif ion_rate == 'amjuel':
                ioniz_rate = sigmav_ion_h0_amjuel(n, Te)
            elif ion_rate == 'degas2':
                ioniz_rate = degas2_ionize(n, Te)
            else:
                ioniz_rate = sigmav_ion_h0(Te)
            react_rate = n*ioniz_rate
            # Set v0 to thermal speed to 10 eV neutral
            v0 = np.sqrt(2*10*CONST.Q / (mu*CONST.H_MASS))

        elif mesh_type == 'h2':
            #Estimate total reaction rate for destruction of molecules and for interation with side walls
            if h2_rate == 'degas2':
                h2_loss_rate = (
                    degas2_h2ion(n, Te)
                    + degas2_h2dis(n, Te)
                    + degas2_h2dision(n, Te)
                )
                react_rate = n*h2_loss_rate
            else:
                react_rate = (
                    n*sigmav_ion_hh(Te)
                    + n*sigmav_h1s_h1s_hh(Te)
                    + n*sigmav_h1s_h2s_hh(Te)
                )
            #directed random velocity of diatomic molecule
            v0 = np.sqrt(8.0*CONST.TWALL*CONST.Q / (np.pi*2*mu*CONST.H_MASS))

        else:
            raise Exception("ERROR: Mesh type invalid:", mesh_type)


        # Determine x range for atoms by finding distance into plasma where density persists.
        y = np.zeros(np.size(x), float)
        for k in range(1, np.size(x)):
            y[k] = y[k-1] - ((x[k] - x[k-1])*0.5*(react_rate[k] + react_rate[k-1]))/v0
        if mesh_type == 'h':
            # Find x location where Y = -5, i.e. where nH should be down by exp(-5)
            expdown = max(-5, np.min(y))
            xmax = np.minimum(interp_1d(y, x, expdown, fill_value="extrapolate"), max(x))
        elif mesh_type == 'h2':
            #Find x location where Y = -10, i.e., where nH2 should be down by exp(-10)
            expdown = max(-10, np.min(y))
            xmax = np.minimum(interp_1d(y, x, expdown, fill_value="extrapolate"), max(x))
        xmin = x[0]


        # Interpolate Ti and Te onto a fine mesh between xmin and xmax
        xfine = xmin + (xmax - xmin)*np.arange(1001)/1000
        xfine = np.clip(xfine, xmin, max(x)) # prevents numerical issues with interpolation outside of x range

        Tifine = interp_1d(x, Ti, xfine, fill_value="extrapolate")
        Tefine = interp_1d(x, Te, xfine, fill_value="extrapolate")
        nfine = interp_1d(x, n, xfine, fill_value="extrapolate")
        PipeDiafine = interp_1d(x, PipeDia, xfine, fill_value="extrapolate")


        # Set up a vx, vr mesh based on raw data to get typical vx, vr values
        vx, vr, Tnorm = self.create_vr_vx_mesh(nv, Tifine, E0=E0)

        vth = np.sqrt( (2*CONST.Q*Tnorm) / (mu*CONST.H_MASS))
        # Estimate interaction rate with side walls
        nxfine = np.size(xfine)
        gamma_wall = np.zeros(nxfine, float)
        for k in range(nxfine):
            if PipeDiafine[k] > 0:
                gamma_wall[k] = 2 * max(vr) * vth / PipeDiafine[k]

        # Estimate total reaction rate, including charge exchange and elastic scattering, and interaction with side walls
        if mesh_type == 'h':
            minVr = vth*min(vr)
            minE0 = 0.5*CONST.H_MASS*(minVr**2) / CONST.Q

            ion_rate_option = ion_rate  #get_config(config_path)['kinetic_h']['ion_rate']
            if ion_rate_option == 'collrad':
                ioniz_rate = collrad_sigmav_ion_h0(nfine, Tefine)
            elif ion_rate_option == 'jh':
                if (jh is None):
                    jh = Johnson_Hinnov()
                ioniz_rate = jh.jhs_coef(nfine, Tefine, no_null = True)
            elif ion_rate_option == 'adas':
                ioniz_rate = scd_adas(nfine, Tefine)
            elif ion_rate_option == 'amjuel':
                ioniz_rate = sigmav_ion_h0_amjuel(nfine, Tefine)
            elif ion_rate_option == 'degas2':
                ioniz_rate = degas2_ionize(nfine, Tefine)
            else:
                ioniz_rate = sigmav_ion_h0(Tefine)
            if cx_rate == 'hydhel':
                # Preserve the mesh proxy's minimum radial-speed, zero-flow
                # estimate while converting it to the H.3 reference frame.
                temperature_ref = np.clip(
                    Tifine
                    * (CROSS_SECTION_MASS_AMU * AMU_KG)
                    / (mu * CONST.H_MASS),
                    0.1,
                    20100.0,
                )
                beam_energy_ref = np.clip(
                    hydhel_reference_energy_ev(minVr),
                    0.1,
                    20100.0,
                )
                cx_rate_fine = sigmav_cx_h0_hydhel_h3(
                    temperature_ref,
                    np.full(xfine.shape, beam_energy_ref),
                )
            elif cx_rate == 'degas2' and simple_cx:
                cx_rate_fine = degas2_cx(
                    Tifine / mu,
                    np.full(xfine.shape, minE0),
                )
            else:
                cx_rate_fine = sigmav_cx_h0(
                    Tifine,
                    np.full(xfine.shape, minE0),
                )
            react_rate = nfine*(ioniz_rate + cx_rate_fine) + gamma_wall

        elif mesh_type == 'h2':
            if h2_rate == 'degas2':
                h2_loss_rate = (
                    degas2_h2ion(nfine, Tefine)
                    + degas2_h2dis(nfine, Tefine)
                    + degas2_h2dision(nfine, Tefine)
                )
                react_rate = nfine*(
                    h2_loss_rate + 0.1*sigmav_cx_hh(Tifine, Tifine)
                ) + gamma_wall
            else:
                react_rate = nfine*(
                    sigmav_ion_hh(Tefine)
                    + sigmav_h1s_h1s_hh(Tefine)
                    + sigmav_h1s_h2s_hh(Tefine)
                    + 0.1*sigmav_cx_hh(Tifine, Tifine)
                ) + gamma_wall

        # Compute local maximum grid spacing dx_max = 2
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            dx_max = np.minimum(fctr*0.8*(2*vth*min(vr)/react_rate), 0.02*fctr)
        if not np.all(np.isfinite(dx_max)) or np.any(dx_max <= 0.0):
            raise ValueError("Spatial mesh spacing estimate must be finite and positive")
        if not np.isfinite(xmax) or xmax <= xmin:
            raise ValueError("Spatial mesh extent must be finite and positive")

        # Construct xH Axis
        xpt = xmax
        xH = np.array([xpt])

        while xpt > xmin:
            xH = np.concatenate([np.array([xpt]), xH])
            dxpt1 = float(interp_1d(xfine, dx_max, xpt, fill_value="extrapolate"))
            dxpt2 = np.copy(dxpt1)
            xpt_test = xpt - dxpt1
            if xpt_test > xmin:
                dxpt2 = float(interp_1d(xfine, dx_max, xpt_test, fill_value="extrapolate"))

            dxpt = min(dxpt1, dxpt2)
            next_xpt = xpt - dxpt
            if not np.isfinite(dxpt) or dxpt <= 0.0 or next_xpt >= xpt:
                raise RuntimeError("Spatial mesh generation stagnated at a nonpositive or unrepresentable step")
            xpt = next_xpt
        xH = np.concatenate([np.array([xmin]), xH[0:np.size(xH) - 1]])


        #TiH = np.interp(xH, xfine, Tifine)
        TiH = interp_1d(xfine, Tifine, xH, fill_value="extrapolate")
        TeH = interp_1d(xfine, Tefine, xH, fill_value="extrapolate")
        neH = interp_1d(xfine, nfine, xH, fill_value="extrapolate")
        PipeDiaH = interp_1d(xfine, PipeDiafine, xH, fill_value="extrapolate")

        vx, vr, Tnorm = self.create_vr_vx_mesh(nv, TiH, E0=E0)


        self.mesh_type : str = mesh_type
        self.x : NDArray = xH
        self.Ti : NDArray = TiH
        self.Te : NDArray = TeH
        self.ne : NDArray = neH
        self.PipeDia : NDArray = PipeDiaH
        self.vx : NDArray = vx
        self.vr : NDArray = vr
        self.Tnorm : float = Tnorm


    def insert_radial_velocity_nodes(self, nodes: NDArray) -> None:
        """Add normalized radial nodes and their axial mirrors without changing Tnorm."""
        nodes = np.asarray(nodes, dtype=float)
        if nodes.ndim != 1 or not np.all(np.isfinite(nodes)) or np.any(nodes <= 0.0):
            raise ValueError("Radial velocity nodes must be a one-dimensional array of positive finite values")
        if nodes.size == 0:
            return
        self.vr = np.unique(np.concatenate((self.vr, nodes)))
        self.vx = np.unique(np.concatenate((self.vx, nodes, -nodes)))

    def create_vr_vx_mesh(self, nv: int, Ti: NDArray, E0: NDArray | None = None, Tmax: float = 0.0) -> tuple[NDArray, NDArray, float] :
        # Gwendolyn Galleher
        '''
        Sets up optimum Vr and Vx velocity space mesh for Kinetic_Neutrals procedure

        Parameters
        ----------
            nv : int
                number of elements desired in vr mesh
            Ti : ndarray
                ion temperature profile in eV
            E0 : ndarray
                target energies in eV where velocity bins are desired (optional).
                Positive values also contribute to grid grading and Tnorm.
            Tmax : float
                maximum value in eV; exclude profile and grid values at or above it

        Returns
        -------
            vr: ndarray
                radial velocities
            vx: ndarray
                axial velocities
            Tnorm
                mean of the ion temperatures and positive E0 values in eV,
                after applying Tmax
        '''

        if isinstance(nv, (bool, np.bool_)) or not isinstance(nv, (int, np.integer)) or nv < 1:
            raise ValueError("nv must be a positive integer")
        Ti = np.asarray(Ti, dtype=float)
        E0 = np.array([0.0]) if E0 is None else np.asarray(E0, dtype=float)
        if Ti.ndim != 1 or Ti.size == 0 or not np.all(np.isfinite(Ti)) or np.any(Ti <= 0.0):
            raise ValueError("Ti must be a nonempty one-dimensional array of finite positive temperatures")
        if E0.ndim != 1 or not np.all(np.isfinite(E0)):
            raise ValueError("E0 must be a one-dimensional array of finite energies")
        if not np.isfinite(Tmax):
            raise ValueError("Tmax must be finite")
        temperature_samples = np.concatenate((Ti, E0[E0 > 0.0]))
        if Tmax > 0:
            temperature_samples = temperature_samples[temperature_samples < Tmax]
        if temperature_samples.size == 0:
            raise ValueError("Tmax filtering removed every temperature sample")

        maxTi = temperature_samples.max()
        minTi = temperature_samples.min()
        Tnorm = np.mean(temperature_samples)
        vmax = 3.5
        if (maxTi-minTi) <= (0.1*maxTi):
            v = (np.arange(nv+1)*vmax) / nv
        else:
            g = 2*nv*np.sqrt(minTi/maxTi) / (1 - np.sqrt(minTi/maxTi))
            b = vmax / (nv*(nv + g))
            v = (g*b)*np.arange(nv+1) + b*(np.arange(nv+1)**2)

        # Option: add velocity bins corresponding to E0 without duplicate nodes.
        for energy in E0:
            if energy > 0.0:
                v0 = np.sqrt(energy/Tnorm)
                if np.any(v == v0):
                    continue
                ii = np.argwhere(v > v0).T[0]
                if np.size(ii) > 0:
                    v = np.concatenate([v[0:ii[0]], [v0], v[ii[0]:]])
                else:
                    v = np.concatenate([v, [v0]])
        vr = v[1:]
        vx = np.concatenate([-reverse(vr), vr])

        return vx,vr,Tnorm


    #Setup string conversion for printing
    def __str__(self):
        string = "Kinetic Mesh:\n"
        string += "    x: " + str(self.x) + "\n"
        string += "    Ti: " + str(self.Ti) + "\n"
        string += "    Te: " + str(self.Te) + "\n"
        string += "    ne: " + str(self.ne) + "\n"
        string += "    PipeDia: " + str(self.PipeDia) + "\n"
        string += "    vx: " + str(self.vx) + "\n"
        string += "    vr: " + str(self.vr) + "\n"
        string += "    Tnorm: " + str(self.Tnorm) + "\n"
        return string
