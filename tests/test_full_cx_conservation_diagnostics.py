from types import SimpleNamespace

import numpy as np
import pytest

import KN1DPy.kinetic_h as atomic_module
import KN1DPy.kinetic_h2 as molecular_module
from KN1DPy.common import constants as CONST
from KN1DPy.distribution_integration import (
    HybridCXKernel,
    HybridPCHIPDistribution,
    factorized_hybrid_product,
    integrate_distribution_moments,
)
from test_full_cx_hybrid import (
    COS_THETA,
    DTHETA,
    VDIFF,
    VR,
    VX,
    _full_solver,
    _neutral_slices,
)


@pytest.mark.skip(
    reason="This diagnostic tests the retired production hybrid CX kernel; CENTER production coverage is in test_full_cx_hybrid.py."
)
@pytest.mark.parametrize(
    ("kind", "rate_option"),
    (("atomic", "janev"), ("atomic", "hydhel"), ("molecular", "janev")),
)
def test_full_cx_quadrature_balance_and_nodal_reconstruction_diagnostics(
    kind, rate_option,
):
    solver = _full_solver(kind, rate_option)
    nHP = np.array([1.7e18, 2.4e18]) if kind == "molecular" else None
    if kind == "molecular":
        solver._compute_alpha_cx(nHP, np.array([2.0, 3.0]))
        ion_distribution = solver.Internal.fHp_hat
        density = nHP
    else:
        solver._compute_alpha_cx()
        ion_distribution = solver.Internal.fi_hat
        density = solver.Internal.ni

    neutral = _neutral_slices()
    ion_reps = [
        HybridPCHIPDistribution(ion_distribution[:, :, k], VR, VX, VDIFF)
        .quadrature_representation()
        for k in range(solver.nx)
    ]
    neutral_reps = [
        HybridPCHIPDistribution(neutral[:, :, k], VR, VX, VDIFF)
        .quadrature_representation()
        for k in range(solver.nx)
    ]

    def evaluate(relative_squared):
        if kind == "molecular":
            energy = relative_squared * (CONST.H_MASS * solver.vth**2 / CONST.Q)
            return np.sqrt(relative_squared) * molecular_module.sigma_cx_hh(energy)
        if rate_option == "hydhel":
            return atomic_module.sigma_v_cx_h0_hydhel(
                np.sqrt(relative_squared) * solver.vth
            ) / solver.vth
        energy = relative_squared * (
            0.5 * CONST.H_MASS * solver.vth**2 / CONST.Q
        )
        return np.sqrt(relative_squared) * atomic_module.sigma_cx_h0(energy)

    beta = (
        solver._compute_beta_cx(neutral, nHP, neutral_reps)
        if kind == "molecular"
        else solver._compute_beta_cx(neutral, neutral_reps)
    )
    nodal_gain = []
    nodal_loss = []
    quadrature_gain = []
    quadrature_loss = []
    quadrature_asymmetry = []
    ion_normalization = []
    decomposition_errors = []
    moment_errors_by_slice = []
    for k, (ion_rep, neutral_rep) in enumerate(zip(ion_reps, neutral_reps)):
        kernel = HybridCXKernel(
            neutral_rep.radial_velocity,
            neutral_rep.axial_velocity,
            neutral_rep,
            COS_THETA,
            DTHETA,
            evaluate,
            block_rows=8,
        )
        kernel64 = kernel.matrix.astype(np.float64)
        ion_weighted = ion_rep.weighted_values
        neutral_weighted = neutral_rep.weighted_values
        gain_inner = kernel64 @ neutral_weighted
        loss_inner = kernel64.T @ ion_weighted
        quadrature_gain.append(float(density[k] * (ion_weighted @ gain_inner)))
        quadrature_loss.append(float(density[k] * (neutral_weighted @ loss_inner)))
        quadrature_asymmetry.append(
            float(np.max(np.abs(kernel64 - kernel64.T)) / np.max(np.abs(kernel64)))
        )
        ion_normalization.append(float(np.sum(ion_weighted)))
        amplitude_q = kernel64 @ neutral_weighted
        amplitude_nodes = solver._full_cx_hybrid_kernel_cache.contract(
            neutral_weighted
        ).reshape((solver.nvr, solver.nvx), order="F")
        amplitude_rep = HybridPCHIPDistribution(
            amplitude_nodes, VR, VX, VDIFF
        ).quadrature_representation()
        beta_nodes = density[k] * ion_distribution[:, :, k] * amplitude_nodes
        np.testing.assert_allclose(
            beta[:, :, k], beta_nodes, rtol=2.0e-7, atol=0.0
        )
        beta_rep = HybridPCHIPDistribution(
            beta_nodes, VR, VX, VDIFF
        ).quadrature_representation()
        factorized_rep = factorized_hybrid_product(ion_rep, amplitude_rep)
        direct_beta_q = density[k] * ion_rep.values * amplitude_q
        factorized_beta_q = density[k] * factorized_rep.values
        weights = neutral_rep.weights
        relative_l2 = lambda values, reference: float(
            np.sqrt(np.sum(weights * (values - reference) ** 2)
                    / max(np.sum(weights * reference**2), 1e-300))
        )
        decomposition = (
            relative_l2(ion_rep.values, ion_rep.values),
            relative_l2(amplitude_rep.values, amplitude_q),
            relative_l2(beta_rep.values, direct_beta_q),
        )
        moment_factors = (
            np.ones(neutral_rep.size),
            neutral_rep.axial_velocity,
            neutral_rep.radial_velocity**2 + neutral_rep.axial_velocity**2,
        )
        direct_moments = np.array([
            np.sum(weights * factor * direct_beta_q)
            for factor in moment_factors
        ])
        nodal_moments = np.array([
            np.sum(weights * factor * beta_rep.values)
            for factor in moment_factors
        ])
        moment_scales = np.array([
            np.sum(weights * np.abs(factor * direct_beta_q))
            for factor in moment_factors
        ])
        factorized_moments = np.array([
            np.sum(weights * factor * factorized_beta_q)
            for factor in moment_factors
        ])
        moment_errors = np.abs(nodal_moments - direct_moments) / np.maximum(
            moment_scales, 1e-300
        )
        factorized_moment_errors = np.abs(
            factorized_moments - direct_moments
        ) / np.maximum(moment_scales, 1e-300)
        factorized_l2 = relative_l2(factorized_beta_q, direct_beta_q)
        assert factorized_l2 < decomposition[2]
        assert np.all(np.isfinite(factorized_moment_errors))
        decomposition_errors.append((*decomposition, factorized_l2))
        moment_errors_by_slice.append((moment_errors, factorized_moment_errors))
        nodal_gain.append(
            integrate_distribution_moments(
                beta[:, :, k], VR, VX, ("density",),
                vdiff=VDIFF, method="pchip",
            )["density"]
        )
        nodal_loss.append(
            integrate_distribution_moments(
                solver.Internal.Alpha_CX[:, :, k] * neutral[:, :, k],
                VR, VX, ("density",), vdiff=VDIFF, method="pchip",
            )["density"]
        )

    quadrature_gain = np.asarray(quadrature_gain)
    quadrature_loss = np.asarray(quadrature_loss)
    nodal_gain = np.asarray(nodal_gain)
    nodal_loss = np.asarray(nodal_loss)
    rq = np.abs(quadrature_gain - quadrature_loss) / np.maximum(
        np.abs(quadrature_gain), np.abs(quadrature_loss)
    )
    rn = np.abs(nodal_gain - nodal_loss) / np.maximum(
        np.abs(nodal_gain), np.abs(nodal_loss)
    )
    delta_gain = np.abs(nodal_gain - quadrature_gain) / np.maximum(
        np.abs(nodal_gain), np.abs(quadrature_gain)
    )
    delta_loss = np.abs(nodal_loss - quadrature_loss) / np.maximum(
        np.abs(nodal_loss), np.abs(quadrature_loss)
    )

    assert np.max(rq) < 2.0e-7
    assert np.max(quadrature_asymmetry) < 2.0e-7
    np.testing.assert_allclose(ion_normalization, np.ones(solver.nx), rtol=2.0e-12)
    assert np.all(np.isfinite(rn))
    assert np.all(np.isfinite(delta_gain))
    assert np.all(np.isfinite(delta_loss))
    assert np.all(np.isfinite(decomposition_errors))
    assert np.all(np.isfinite(moment_errors_by_slice))
    for k in range(solver.nx):
        print(
            f"{kind}/{rate_option}/x{k}: GQ={quadrature_gain[k]:.9e}, "
            f"LQ={quadrature_loss[k]:.9e}, GN={nodal_gain[k]:.9e}, "
            f"LN={nodal_loss[k]:.9e}, RQ={rq[k]:.3e}, RN={rn[k]:.3e}, "
            f"dG={delta_gain[k]:.3e}, dL={delta_loss[k]:.3e}, "
            f"asym={quadrature_asymmetry[k]:.3e}, "
            f"M/A/beta/factorized_L2={decomposition_errors[k]}, "
            f"nodal/factorized_moment_errors={moment_errors_by_slice[k]}"
        )
