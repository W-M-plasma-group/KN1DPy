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
    '''

    #NOTE Get nb name checked

    vth_diffs = np.zeros((vr.size, vx.size, 2), float)
    vrvx_diffs = np.zeros((vr.size, vx.size, 2), float)
    sign = [1,-1]

    # Compute present moments of Maxwell, WxMax, and EMax (x_moment, energy_moment)
    vx_moment = vth*np.sum(vdiff.dvr_vol*np.matmul(f_slice, (vx*vdiff.dvx))) / nb
    energy_moment = (vth**2)*np.sum(vdiff.dvr_vol*np.matmul((vdiff.vmag_squared*f_slice), vdiff.dvx)) / nb

    # Compute weighted function from distribution, padded with zeros
    weighted_dist = np.zeros((vr.size+2, vx.size+2), dtype=np.float64) #NOTE Check with someone if this name is accurate

    #Shorthand slices for center of padded distribution
    vr_center = slice(1, vr.size+1)
    vx_center = slice(1, vx.size+1)

    weighted_dist[vr_center, vx_center] = f_slice*vdiff.volume / nb

    # Used for interp_fvrvxx
    # Run additional correction if the distribution is not assumed to be positive
    allow_neg = False
    if not assume_pos:
        cutoff = 1.0e-6*np.max(weighted_dist)
        ii = np.where((abs(weighted_dist) < cutoff) & (abs(weighted_dist) > 0))
        if ii[0].size > 0:
            weighted_dist[ii] = 0.0

        if max(weighted_dist[2,:]) <= 0:
            allow_neg = True

    vx_dist = weighted_dist*vdiff.vx_dvx
    vr_dist = weighted_dist*vdiff.vr_dvr
    vth_dist = weighted_dist*vdiff.vth_dvx

    # Compute Ap, Am, Bp, and Bm (0=p 1=m)

    diff_padded = np.roll(vth_dist, shift=1, axis=1) - vth_dist
    vth_diffs[:,:,0]   = np.copy(diff_padded[vr_center, vx_center])

    diff_padded = -np.roll(vth_dist, shift=-1, axis=1) + vth_dist
    vth_diffs[:,:,1]   = np.copy(diff_padded[vr_center, vx_center])

    # Indices for pos/neg vx values
    pos_start = vdiff.vx_pos_start  # First positive vx index
    pos_end   = vdiff.vx_pos_end    # Last positive vx index
    neg_start = vdiff.vx_neg_start  # First negative vx index
    neg_end   = vdiff.vx_neg_end    # Last negative vx index

    vrvx_diffs[:, pos_start+1:pos_end+1, 0] =  vx_dist[vr_center, pos_start+1:pos_end+1] - vx_dist[vr_center, pos_start+2:pos_end+2]
    vrvx_diffs[:, pos_start, 0]             = -vx_dist[vr_center, pos_start+1]
    vrvx_diffs[:, neg_end, 0]               =  vx_dist[vr_center, neg_end+1]
    vrvx_diffs[:, neg_start:neg_end, 0]     = -vx_dist[vr_center, neg_start+2:neg_end+2] + vx_dist[vr_center, neg_start+1:neg_end+1]
    vrvx_diffs[:,:,0]                      +=  vr_dist[0:vr.size, vx_center]             - vr_dist[vr_center, vx_center     ]

    vrvx_diffs[:, pos_start+1:pos_end+1, 1] = -vx_dist[vr_center, pos_start+3:pos_end+3] + vx_dist[vr_center, pos_start+2:pos_end+2]
    vrvx_diffs[:, pos_start, 1]             = -vx_dist[vr_center, pos_start+2]
    vrvx_diffs[:, neg_end, 1]               =  vx_dist[vr_center, neg_end]
    vrvx_diffs[:, neg_start:neg_end, 1]     =  vx_dist[vr_center, neg_start:neg_end]     - vx_dist[vr_center, neg_start+1:neg_end+1]
    vrvx_diffs[1:vr.size, :, 1]            +=  vr_dist[2:vr.size+1, vx_center]           - vr_dist[3:vr.size+2, vx_center]
    vrvx_diffs[0,:,1]                      -=  vr_dist[2, vx_center]

    #   If negative values for weighted distribution must be allowed, then add postive particles to i=0 and negative particles to i=1 (beta is negative here)
    if allow_neg:
        vrvx_diffs[0,:,1] = vrvx_diffs[0,:,1] - vr_dist[1,vx_center]
        vrvx_diffs[1,:,1] = vrvx_diffs[1,:,1] + vr_dist[1,vx_center]

    # Remove padded zeros in weighted distribution
    weighted_dist = weighted_dist[vr_center,vx_center]

    # Cycle through 4 possibilies of sign(a_Max),sign(b_Max)
    TB1 = np.zeros(2, float)
    TB2 = np.zeros(2, float)

    for ia in range(2):

        # Compute TA1, TA2
        TA1 = vth*np.sum(np.matmul(vth_diffs[:,:,ia], vx))
        TA2 = (vth**2)*np.sum(vdiff.vmag_squared*vth_diffs[:,:,ia])

        for ib in range(2):

            # Compute TB1, TB2
            if TB1[ib] == 0:
                TB1[ib] = vth*np.sum(np.matmul(vrvx_diffs[:,:,ib], vx))

            if TB2[ib] == 0:
                TB2[ib] = (vth**2)*np.sum(vdiff.vmag_squared*vrvx_diffs[:,:,ib])

            denom = TA2*TB1[ib] - TA1*TB2[ib]

            vrvx_scalar = 0
            vth_scalar = 0
            if (denom != 0) and (TA1 != 0):
                vrvx_scalar = (TA2*(target_vx - vx_moment) - TA1*(target_energy - energy_moment)) / denom
                vth_scalar = (target_vx - vx_moment - TB1[ib]*vrvx_scalar) / TA1

            do_break = (vth_scalar*sign[ia] > 0) and (vrvx_scalar*sign[ib] > 0)
                #End While Loops
            if do_break:
                break
        if do_break:
            break

    correction = vth_diffs[:,:,ia]*vth_scalar + vrvx_diffs[:,:,ib]*vrvx_scalar

    # Additional stuff for interp_fvrvxx
    s = 1
    if (not assume_pos) and (not allow_neg):
        ii = np.nonzero(weighted_dist)
        if np.size(ii) > 0:
            s = min(1/np.max(-correction[ii]/weighted_dist[ii]),1)

    f_slice = nb*(weighted_dist + s*correction) / vdiff.volume

    return f_slice, s


def _compensate_maxwellians(f, vdiff, vx, vth, target_vx, target_energy):
    '''
    Same compensation scheme as compensate_distribution() with nb=1 and assume_pos=True (the case used by
    create_shifted_maxwellian), applied to every position at once instead of one slice at a time.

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

    Returns
    -------
        f : ndarray
            Adjusted distribution functions, shape (nvr, nvx, nk)
    '''

    nvr, nvx, nk = f.shape
    vx_3d = vx[None, :, None]
    vmag_squared_3d = vdiff.vmag_squared[:, :, None]

    def vspace_sum(g):
        # sum over i, j of dvr_vol[i]*g[i,j,k]*dvx[j], for each position k
        return np.sum(vdiff.dvr_vol[:, None]*np.sum(g*vdiff.dvx[None, :, None], axis=1), axis=0)

    # Compute present moments of each Maxwellian (x_moment, energy_moment), shape (nk,)
    vx_moment = vth*vspace_sum(f*vx_3d)
    energy_moment = (vth**2)*vspace_sum(vmag_squared_3d*f)

    # Compute weighted function from distribution, padded with zeros in the vr and vx directions
    weighted_dist = np.zeros((nvr+2, nvx+2, nk), dtype=np.float64)

    #Shorthand slices for center of padded distribution
    vr_center = slice(1, nvr+1)
    vx_center = slice(1, nvx+1)

    weighted_dist[vr_center, vx_center] = f*vdiff.volume[:, :, None]

    vx_dist = weighted_dist*vdiff.vx_dvx[:, :, None]
    vr_dist = weighted_dist*vdiff.vr_dvr[:, :, None]
    vth_dist = weighted_dist*vdiff.vth_dvx[:, :, None]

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

    return (weighted_dist + correction) / vdiff.volume[:, :, None]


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
        scheme is employed - similar to that used in Interp_fVrVxX. See compensate_distribution(), and
        _compensate_maxwellians(), which applies the same scheme to all positions at once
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

    maxwell_set = _compensate_maxwellians(maxwell_set, vdiff, vx, vth, vx_shift_set, target_energy)

    density = np.sum(vdiff.dvr_vol[:, None]*np.sum(maxwell_set*vdiff.dvx[None, :, None], axis=1), axis=0)
    maxwell[:, :, k_set] = maxwell_set / density[None, None, :]

    return maxwell
