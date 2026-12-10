import numpy as np

from test_kinetic_transport import VX, _build_solver
from KN1DPy.make_dvr_dvx import VSpace_Differentials


def test_source_loss_transport_satisfies_global_particle_balance():
    x = np.linspace(0.0, 1.0, 13)
    source_strength = 0.6
    loss_frequency = 0.4
    velocity_volume = VSpace_Differentials(
        np.array([0.5, 1.5]), VX
    ).volume

    for solver_name in ("H", "H2"):
        solver, _, _, run = _build_solver(
            solver_name, x, loss_frequency, source_strength
        )
        distribution = run()

        flux = np.array(
            [
                np.sum(velocity_volume * (VX[np.newaxis, :] * distribution[:, :, k]))
                for k in range(x.size)
            ]
        )
        if solver_name == "H":
            source_density = np.array(
                [np.sum(velocity_volume * solver.Internal.Sn[:, :, k]) for k in range(x.size)]
            )
            frequency = solver.Internal.alpha_ion
        else:
            source_density = np.full(
                x.size,
                np.sum(velocity_volume * solver.Internal.fw_hat) * source_strength,
            )
            frequency = solver.Internal.Alpha_Loss

        loss_density = np.array(
            [
                np.sum(velocity_volume * (frequency[k] * distribution[:, :, k]))
                for k in range(x.size)
            ]
        )
        integrated_source = np.trapezoid(source_density, x)
        integrated_loss = np.trapezoid(loss_density, x)
        boundary_flux_change = flux[-1] - flux[0]
        balance_rhs = integrated_source - integrated_loss

        roundoff_scale = (
            abs(flux[0])
            + abs(flux[-1])
            + np.trapezoid(np.abs(source_density) + np.abs(loss_density), x)
        )
        roundoff_bound = 256 * np.finfo(float).eps * max(1.0, roundoff_scale)
        assert abs(boundary_flux_change - balance_rhs) <= roundoff_bound
