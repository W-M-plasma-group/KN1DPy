import numpy as np

from .common import constants as CONST
from .make_dvr_dvx import VSpace_Differentials


def compensate_distribution(f_slice, vdiff, vr, vx, vth, target_vx, target_energy, nb = 1, assume_pos = True):
    '''
    Custom Compensation scheme to give a distribution desired moments. Performs on one slice of the distribution.

    Parameters
    ----------
        f_slice : ndarray
            Slice of distribution fucntion
        vdiff : VSpace_Differentials
            Velocity space differentials for distribution function
        vr : ndarray
            Radial Velocities
        vx : ndarray
            Axial Velocities
        vth : ndarray
            Thermal Velocities
        target_vx : ndarray
            Target vx moment for distribution slice
        target_energy : ndarray
            Target energy moment for distribution slice
        nb : ndarray
            Density factor (Used in interp_fvrvxx)
        assume_pos : bool
            Sets whether the function assumes the distribution is positive
            Defaults to (True)

    Returns
    -------
        f_slice : ndarray
            Adjusted distribution function
        s : float
            Correction scalar (Used in interp_fvrvxx)

    Notes
    -------
        Applies _compensate_all_positions() to this one slice.
    '''

    f, s = _compensate_all_positions(np.asarray(f_slice)[:, :, np.newaxis], vdiff, vx, vth, np.array([target_vx]),
                                     np.array([target_energy]), nb=np.array([nb]), assume_pos=assume_pos)
    return f[:, :, 0], s[0]


def _velocity_integral(g, vdiff):
    '''
    Integral over the velocity mesh at every position: sum over i, j of dvr_vol[i]*g[i,j,k]*dvx[j]

    Parameters
    ----------
        g : ndarray
            Quantity on the velocity mesh at each position, shape (nvr, nvx, nk)
        vdiff : VSpace_Differentials
            Velocity space differentials

    Returns
    -------
        ndarray
            Integral at each position, shape (nk,)
    '''

    return np.sum(vdiff.dvr_vol[:, np.newaxis]*np.sum(g*vdiff.dvx[np.newaxis, :, np.newaxis], axis=1), axis=0)


def _compensate_all_positions(f, vdiff, vx, vth, target_vx, target_energy, nb = 1, assume_pos = True):
    '''
    Custom Compensation scheme to give distributions desired moments, applied to every position at once.
    Each position is treated exactly as compensate_distribution() treats a single slice.

    Parameters
    ----------
        f : ndarray
            Distribution functions, shape (nvr, nvx, nk); the last index is position
        vdiff : VSpace_Differentials
            Velocity space differentials for distribution function
        vx : ndarray
            Axial Velocities
        vth : float
            Thermal Velocity
        target_vx : ndarray
            Target vx moment at each position, shape (nk,)
        target_energy : ndarray
            Target energy moment at each position, shape (nk,)
        nb : float or ndarray
            Density factor at each position, scalar or shape (nk,) (Used in interp_fvrvxx)
        assume_pos : bool
            Sets whether the function assumes the distributions are positive
            Defaults to (True)

    Returns
    -------
        f : ndarray
            Adjusted distribution functions, shape (nvr, nvx, nk)
        s : ndarray
            Correction scalar at each position, shape (nk,) (Used in interp_fvrvxx)
    '''

    nvr, nvx, nk = f.shape
    nb = np.broadcast_to(np.asarray(nb, dtype=float), (nk,))
    vx_3d = vx[np.newaxis, :, np.newaxis]
    vmag_squared_3d = vdiff.vmag_squared[:, :, np.newaxis]

    # Compute present moments of each distribution (x_moment, energy_moment), shape (nk,)
    vx_moment = vth*_velocity_integral(f*vx_3d, vdiff) / nb
    energy_moment = (vth**2)*_velocity_integral(vmag_squared_3d*f, vdiff) / nb

    # Compute weighted function from distribution, padded with zeros in the vr and vx directions
    weighted_dist = np.zeros((nvr+2, nvx+2, nk), dtype=np.float64)

    #Shorthand slices for center of padded distribution
    vr_center = slice(1, nvr+1)
    vx_center = slice(1, nvx+1)

    weighted_dist[vr_center, vx_center] = f*vdiff.volume[:, :, np.newaxis] / nb

    # Used for interp_fvrvxx
    # Run additional correction if the distribution is not assumed to be positive
    allow_neg = np.zeros(nk, dtype=bool)
    if not assume_pos:
        # At each position, zero values below 1e-6 of the largest value (the largest of the padded array, so at least 0)
        cutoff = 1.0e-6*np.max(weighted_dist, axis=(0, 1))
        weighted_dist[(abs(weighted_dist) < cutoff) & (abs(weighted_dist) > 0)] = 0.0

        # allow_neg where row 2 of the padded array (the second vr) has no positive value
        allow_neg = ~np.any(weighted_dist[2, :, :] > 0, axis=0)

    vx_dist = weighted_dist*vdiff.vx_dvx[:, :, np.newaxis]
    vr_dist = weighted_dist*vdiff.vr_dvr[:, :, np.newaxis]
    vth_dist = weighted_dist*vdiff.vth_dvx[:, :, np.newaxis]

    # Compute Ap, Am, Bp, and Bm (0=p 1=m); each has shape (nvr, nvx, nk)
    # vth_diffs[0][i,j,k] = vth_dist at (i, j-1) minus vth_dist at (i, j); vth_diffs[1] uses (i, j) and (i, j+1)
    vth_diffs = [vth_dist[vr_center, 0:nvx] - vth_dist[vr_center, vx_center],
                 -vth_dist[vr_center, 2:nvx+2] + vth_dist[vr_center, vx_center]]

    # Indices for pos/neg vx values
    pos_start = vdiff.vx_pos_start  # First positive vx index
    pos_end   = vdiff.vx_pos_end    # Last positive vx index
    neg_start = vdiff.vx_neg_start  # First negative vx index
    neg_end   = vdiff.vx_neg_end    # Last negative vx index

    vrvx_diffs = [np.zeros((nvr, nvx, nk)), np.zeros((nvr, nvx, nk))]

    vrvx_diffs[0][:, pos_start+1:pos_end+1] =  vx_dist[vr_center, pos_start+1:pos_end+1] - vx_dist[vr_center, pos_start+2:pos_end+2]
    vrvx_diffs[0][:, pos_start]             = -vx_dist[vr_center, pos_start+1]
    vrvx_diffs[0][:, neg_end]               =  vx_dist[vr_center, neg_end+1]
    vrvx_diffs[0][:, neg_start:neg_end]     = -vx_dist[vr_center, neg_start+2:neg_end+2] + vx_dist[vr_center, neg_start+1:neg_end+1]
    vrvx_diffs[0]                          +=  vr_dist[0:nvr, vx_center]                  - vr_dist[vr_center, vx_center]

    vrvx_diffs[1][:, pos_start+1:pos_end+1] = -vx_dist[vr_center, pos_start+3:pos_end+3] + vx_dist[vr_center, pos_start+2:pos_end+2]
    vrvx_diffs[1][:, pos_start]             = -vx_dist[vr_center, pos_start+2]
    vrvx_diffs[1][:, neg_end]               =  vx_dist[vr_center, neg_end]
    vrvx_diffs[1][:, neg_start:neg_end]     =  vx_dist[vr_center, neg_start:neg_end]     - vx_dist[vr_center, neg_start+1:neg_end+1]
    vrvx_diffs[1][1:nvr, :]                +=  vr_dist[2:nvr+1, vx_center]                - vr_dist[3:nvr+2, vx_center]
    vrvx_diffs[1][0, :]                    -=  vr_dist[2, vx_center]

    #   If negative values for weighted distribution must be allowed, then add postive particles to i=0 and negative particles to i=1 (beta is negative here)
    #   (only at the positions where allow_neg is set)
    if np.any(allow_neg):
        vrvx_diffs[1][0] = np.where(allow_neg, vrvx_diffs[1][0] - vr_dist[1, vx_center], vrvx_diffs[1][0])
        vrvx_diffs[1][1] = np.where(allow_neg, vrvx_diffs[1][1] + vr_dist[1, vx_center], vrvx_diffs[1][1])

    # Remove padded zeros in weighted distribution
    weighted_dist = weighted_dist[vr_center, vx_center]

    # TA1, TA2, TB1, TB2 for each sign choice, each of shape (nk,)
    TA1 = [vth*np.sum(diffs*vx_3d, axis=(0, 1)) for diffs in vth_diffs]
    TA2 = [(vth**2)*np.sum(vmag_squared_3d*diffs, axis=(0, 1)) for diffs in vth_diffs]
    TB1 = [vth*np.sum(diffs*vx_3d, axis=(0, 1)) for diffs in vrvx_diffs]
    TB2 = [(vth**2)*np.sum(vmag_squared_3d*diffs, axis=(0, 1)) for diffs in vrvx_diffs]

    # Cycle through 4 possibilies of sign(a_Max),sign(b_Max). At each position, use the first combination
    # whose scalars have the required signs; if none does, use the last combination
    sign = [1,-1]
    ia_k = np.ones(nk, dtype=int)
    ib_k = np.ones(nk, dtype=int)
    vth_scalar = np.zeros(nk)
    vrvx_scalar = np.zeros(nk)
    undecided = np.ones(nk, dtype=bool)
    combinations = [(0, 0), (0, 1), (1, 0), (1, 1)]
    for ia, ib in combinations:
        denom = TA2[ia]*TB1[ib] - TA1[ia]*TB2[ib]

        # Scalars are left as zero where denom or TA1 is zero
        solvable = (denom != 0) & (TA1[ia] != 0)
        safe_denom = np.where(solvable, denom, 1.0)
        safe_TA1 = np.where(solvable, TA1[ia], 1.0)
        vrvx_scalar_c = np.where(solvable, (TA2[ia]*(target_vx - vx_moment) - TA1[ia]*(target_energy - energy_moment)) / safe_denom, 0.0)
        vth_scalar_c = np.where(solvable, (target_vx - vx_moment - TB1[ib]*vrvx_scalar_c) / safe_TA1, 0.0)

        if (ia, ib) == combinations[-1]:
            use = undecided
        else:
            use = undecided & (vth_scalar_c*sign[ia] > 0) & (vrvx_scalar_c*sign[ib] > 0)

        ia_k[use] = ia
        ib_k[use] = ib
        vth_scalar[use] = vth_scalar_c[use]
        vrvx_scalar[use] = vrvx_scalar_c[use]
        undecided &= ~use

    correction = (np.where(ia_k == 0, vth_diffs[0], vth_diffs[1])*vth_scalar
                  + np.where(ib_k == 0, vrvx_diffs[0], vrvx_diffs[1])*vrvx_scalar)

    # Additional stuff for interp_fvrvxx: where negative values are not allowed, scale the correction by
    # s = min(1/max(-correction/weighted_dist), 1), the max taken over the nonzero cells, so the result stays positive
    s = np.ones(nk)
    if not assume_pos:
        nonzero = weighted_dist != 0
        limit = ~allow_neg & np.any(nonzero, axis=(0, 1))
        if np.any(limit):
            k_limit = np.nonzero(limit)[0]
            nz = nonzero[:, :, k_limit]
            ratio = np.where(nz, -correction[:, :, k_limit] / np.where(nz, weighted_dist[:, :, k_limit], 1.0), -np.inf)
            largest = np.max(ratio, axis=(0, 1))
            # Where the largest ratio is zero, its sign (+0 or -0) decides between s = 1 and s = -inf. The sign numpy
            # returns depends on the order the cells are visited, so take it from a max over the nonzero cells of that
            # position in row order, as the original one-position-at-a-time code did. (Only reached when the correction is exactly zero.)
            for n in np.nonzero(largest == 0)[0]:
                k = k_limit[n]
                nz_k = nonzero[:, :, k]
                largest[n] = np.max(-correction[:, :, k][nz_k] / weighted_dist[:, :, k][nz_k])
            s_limit = 1/largest
            s[limit] = np.where(1 < s_limit, 1.0, s_limit)      # min(s_limit, 1); a NaN stays NaN, as with min()

    f = nb*(weighted_dist + s*correction) / vdiff.volume[:, :, np.newaxis]

    return f, s


# NOTE Look at PlasmaPy, specifically plasmapy.formulary.distribution.Maxwellian_velocity_2D
# NOTE Adjust Docstring for accuracy
def create_shifted_maxwellian(vr,vx,Tmaxwell,vx_shift,mu,mol,Tnorm):
    '''
    Creates a shifted maxwellian distrubution with a desired temperature and vx moment

    Parameters
    ----------
        vr : ndarray
            radial velocities
        vx : ndarray
            axial velocities
        Tmaxwell : ndarray
            Desired temperature moments, (eV)
        vx_shift : ndarray
            Desired vx moments, (m s^-1)
        mu : int
            1=hydrogen, 2=deuterium
        mol : int
            1=atom, 2=diatomic molecule
        Tnorm : ndarray
            Average Temperatures

    Returns
    -------
        Maxwell : ndarray
           3D array of shape (len(vr), len(vx), len(vx_shift))
           Shifted Maxwellian distribution function having numerically
           evaluated vx moment close to Vx_shift and temperature close to Tmaxwell

    Notes
    -------
        One might think that Maxwell could be simply computed by a direct evaluation of the EXP function:

            for i=0,nvr-1 do begin
                arg=-(vr(i)^2+(vx-Vx_shift/vth)^2) * mol*Tnorm/Tmaxwell
                Maxwell(i,*,k)=exp(arg > (-80))
            endfor

        But owing to the discrete velocity space bins, this method does not necessarily lead to a digital representation
        of a shifted Maxwellian (Maxwell) that when integrated numerically has the desired vx moment of Vx_shift
        and temperature, Tmaxwell.

        In order to insure that Maxwell has the desired vx and T moments when evaluated numerically, a compensation
        scheme is employed - similar to that used in Interp_fVrVxX. See _compensate_all_positions(), which
        applies it to all positions at once
    '''

    maxwell = np.zeros((vr.size, vx.size, vx_shift.size), float)
    vth = np.sqrt(2*CONST.Q*Tnorm / (mu*CONST.H_MASS)) #Thermal Velocity

    #--- Generate Velocity Differentials ---
    vdiff = VSpace_Differentials(vr, vx)

    # All positions are handled at once; positions with Tmaxwell <= 0 are left as zero.
    # Tmaxwell is read one position at a time, as in the original per-position loop, so that unusual inputs
    # (a list, a scalar, Tmaxwell longer or shorter than vx_shift) are accepted or rejected exactly as before
    k_set = [k for k in range(vx_shift.size) if not (Tmaxwell[k] <= 0)]
    if len(k_set) == 0:
        return maxwell
    T_set = np.array([Tmaxwell[k] for k in k_set])
    k_set = np.array(k_set)
    vx_shift_set = vx_shift[k_set]

    # Exponent at every (vr[i], vx[j], position k)
    arg = -((vr[:, None, None]**2 + (vx[None, :, None] - (vx_shift_set[None, None, :] / vth))**2)*mol*Tnorm) / T_set[None, None, :]
    arg = np.where(np.logical_and((arg > -80), (arg < 0.0)), arg, -80)
    maxwell_set = np.exp(arg)

    density = np.nansum(vdiff.dvr_vol[:, None]*np.sum(maxwell_set*vdiff.dvx[None, :, None], axis=1), axis=0)
    maxwell_set = maxwell_set / density[None, None, :]

    # Target energy density
    target_energy = (vx_shift_set**2) + (3*CONST.Q*T_set / (mol*mu*CONST.H_MASS))

    maxwell_set, _ = _compensate_all_positions(maxwell_set, vdiff, vx, vth, vx_shift_set, target_energy)

    density = _velocity_integral(maxwell_set, vdiff)
    maxwell[:, :, k_set] = maxwell_set / density[None, None, :]

    return maxwell
