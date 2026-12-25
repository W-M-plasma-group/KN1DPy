from math import erf, exp, pi, sqrt
from types import SimpleNamespace

import numpy as np
import pytest

from KN1DPy.common import constants as CONST
from KN1DPy.distribution_integration import integrate_distribution_moments
from KN1DPy.interp_fvrvxx import _raw_velocity_projection, interp_fvrvxx
from KN1DPy.kinetic_h2 import KineticH2
from KN1DPy.make_dvr_dvx import VSpace_Differentials
from KN1DPy.utils import interp_1d
from scripts import num008_geometry as geometry


def _physical_axes(nvr, radial_limit, axial_limit, vth):
    vr_physical = (np.arange(nvr, dtype=float) + 0.5) * radial_limit / nvr
    vx_physical = (np.arange(2 * nvr, dtype=float) - nvr + 0.5) * axial_limit / nvr
    return vr_physical / vth, vx_physical / vth


def _mesh(nvr, tnorm, radial_limit, axial_limit, x):
    vth = sqrt(2.0 * CONST.Q * tnorm / CONST.H_MASS)
    vr, vx = _physical_axes(nvr, radial_limit, axial_limit, vth)
    return SimpleNamespace(vr=vr, vx=vx, x=np.asarray(x, dtype=float), Tnorm=tnorm), vth


def _physical_maxwellian(mesh, vth, density, temperature_eV, drift, amplitude=None):
    mass = 2.0 * CONST.H_MASS
    thermal_speed = sqrt(2.0 * CONST.Q * temperature_eV / mass)
    vr_physical = mesh.vr[:, None] * vth
    vx_physical = mesh.vx[None, :] * vth
    distribution = density / (pi**1.5 * thermal_speed**3) * np.exp(
        -((vx_physical - drift) ** 2 + vr_physical**2) / thermal_speed**2
    )
    if amplitude is None:
        amplitude = np.ones(mesh.x.size)
    return vth**3 * distribution[:, :, None] * np.asarray(amplitude)[None, None, :]


def _finite_domain_reference(density, temperature_eV, drift, radial_limit, axial_left, axial_right):
    mass = 2.0 * CONST.H_MASS
    thermal_speed = sqrt(2.0 * CONST.Q * temperature_eV / mass)
    left = axial_left - drift
    right = axial_right - drift
    erf_difference = erf(right / thermal_speed) - erf(left / thermal_speed)
    exp_left = exp(-(left / thermal_speed) ** 2)
    exp_right = exp(-(right / thermal_speed) ** 2)

    axial_zero = 0.5 * thermal_speed * sqrt(pi) * erf_difference
    axial_centered_one = 0.5 * thermal_speed**2 * (exp_left - exp_right)
    axial_one = drift * axial_zero + axial_centered_one
    axial_centered_two = (
        thermal_speed**3 * sqrt(pi) * erf_difference / 4.0
        - 0.5
        * thermal_speed**2
        * (right * exp_right - left * exp_left)
    )
    axial_two = (
        drift**2 * axial_zero
        + 2.0 * drift * axial_centered_one
        + axial_centered_two
    )

    radial_exponent = (radial_limit / thermal_speed) ** 2
    radial_zero = pi * thermal_speed**2 * (1.0 - exp(-radial_exponent))
    radial_two = pi * thermal_speed**4 * (
        1.0 - (1.0 + radial_exponent) * exp(-radial_exponent)
    )
    normalization = density / (pi**1.5 * thermal_speed**3)
    finite_density = normalization * radial_zero * axial_zero
    finite_flux = normalization * radial_zero * axial_one
    mean_velocity = finite_flux / finite_density
    central_second = normalization * (
        radial_two * axial_zero
        + radial_zero * (axial_two - axial_one**2 / axial_zero)
    )
    pressure_eV = mass * central_second / (3.0 * CONST.Q)
    return {
        "density": finite_density,
        "flux": finite_flux,
        "mean_velocity": mean_velocity,
        "pressure_eV": pressure_eV,
        "temperature": pressure_eV / finite_density,
    }


def _production_moments(mesh, distribution):
    differentials = VSpace_Differentials(mesh.vr, mesh.vx)
    solver = KineticH2.__new__(KineticH2)
    solver.mesh = SimpleNamespace(
        vr=mesh.vr,
        vx=mesh.vx,
        ne=np.zeros(mesh.x.size),
        Ti=np.ones(mesh.x.size),
    )
    solver.nvr = mesh.vr.size
    solver.nvx = mesh.vx.size
    solver.nx = mesh.x.size
    solver.vdiff = differentials
    solver.dvr_vol = differentials.dvr_vol
    solver.dvx = differentials.dvx
    solver.vth = sqrt(2.0 * CONST.Q * mesh.Tnorm / CONST.H_MASS)
    solver.mu = 1
    solver.distribution_integration = "center"
    solver.Internal = SimpleNamespace(sigv=np.zeros((mesh.x.size, 11)))
    solver.NuLoss = np.ones(mesh.x.size)

    result = solver._compute_iteration_results(distribution)
    return {
        "density": result[0],
        "flux": result[1],
        "mean_velocity": result[2],
        "pressure_eV": result[4],
        "temperature": result[5],
    }


def _relative_physical_l1_error(mesh, vth, normalized_distribution, physical_reference):
    volume = VSpace_Differentials(mesh.vr, mesh.vx).volume[:, :, None] * vth**3
    physical_distribution = normalized_distribution / vth**3
    return np.sum(volume * np.abs(physical_distribution - physical_reference)) / np.sum(
        volume * np.abs(physical_reference)
    )


def _coarse_piecewise_constant_on_fine_grid(source_mesh, source_vth, source_distribution, target_mesh, target_vth):
    source_differentials = VSpace_Differentials(source_mesh.vr, source_mesh.vx)
    source_vr_right = source_differentials.vr_right_bound * source_vth
    source_vx_right = source_differentials.vx_right_bound * source_vth
    target_vr_physical = target_mesh.vr * target_vth
    target_vx_physical = target_mesh.vx * target_vth
    radial_indices = np.clip(np.searchsorted(source_vr_right, target_vr_physical), 0, source_mesh.vr.size - 1)
    axial_indices = np.clip(np.searchsorted(source_vx_right, target_vx_physical), 0, source_mesh.vx.size - 1)
    physical_source = source_distribution / source_vth**3
    return physical_source[radial_indices[:, None], axial_indices[None, :], :]


def _assert_density_matches(actual, expected):
    np.testing.assert_allclose(
        actual,
        expected,
        rtol=512 * np.finfo(float).eps,
        atol=512 * np.finfo(float).eps * max(1.0, float(np.max(np.abs(expected)))),
    )


def test_spatial_interpolation_recovers_a_linear_profile():
    x = np.array([0.0, 0.25, 0.7, 1.0])
    profile = 3.0 - 2.0 * x
    target_x = np.array([0.1, 0.5, 0.85])

    actual = interp_1d(x, profile, target_x)
    np.testing.assert_allclose(actual, 3.0 - 2.0 * target_x, rtol=0.0, atol=16 * np.finfo(float).eps)


def test_identical_mesh_remapping_preserves_distribution_and_moments():
    x = np.array([0.0, 0.5, 1.0])
    mesh, vth = _mesh(12, 2.5, 5.0e4, 6.0e4, x)
    distribution = _physical_maxwellian(
        mesh, vth, 1.0e18, 3.0, 0.2 * sqrt(2.0 * CONST.Q * 3.0 / (2.0 * CONST.H_MASS)),
        amplitude=1.0 + 0.2 * x,
    )

    remapped = interp_fvrvxx(distribution, mesh, mesh)
    roundoff_rtol = 512 * np.finfo(float).eps
    np.testing.assert_allclose(remapped, distribution, rtol=roundoff_rtol, atol=0.0)

    before = _production_moments(mesh, distribution)
    after = _production_moments(mesh, remapped)
    for name in ("density", "flux", "mean_velocity", "pressure_eV", "temperature"):
        np.testing.assert_allclose(after[name], before[name], rtol=roundoff_rtol, atol=0.0)
    assert np.all(remapped >= 0.0)


def test_resolution_remap_conserves_density_moments_and_improves_distribution():
    x = np.array([0.0, 0.5, 1.0])
    density = 1.0e18
    temperature_eV = 3.0
    drift = 0.3 * sqrt(2.0 * CONST.Q * temperature_eV / (2.0 * CONST.H_MASS))
    radial_limit = 5.0 * sqrt(2.0 * CONST.Q * temperature_eV / (2.0 * CONST.H_MASS))
    axial_limit = 6.0 * sqrt(2.0 * CONST.Q * temperature_eV / (2.0 * CONST.H_MASS))
    coarse_mesh, coarse_vth = _mesh(8, temperature_eV, radial_limit, axial_limit, x)
    fine_mesh, fine_vth = _mesh(16, temperature_eV, radial_limit, axial_limit, x)
    coarse = _physical_maxwellian(coarse_mesh, coarse_vth, density, temperature_eV, drift)

    remapped = interp_fvrvxx(coarse, coarse_mesh, fine_mesh)
    coarse_moments = _production_moments(coarse_mesh, coarse)
    fine_moments = _production_moments(fine_mesh, remapped)
    exact_moments = _finite_domain_reference(
        density,
        temperature_eV,
        drift,
        radial_limit,
        -axial_limit,
        axial_limit,
    )
    _assert_density_matches(fine_moments["density"], coarse_moments["density"])
    assert np.all(remapped >= 0.0)
    fine_reference = _physical_maxwellian(
        fine_mesh, fine_vth, density, temperature_eV, drift
    ) / fine_vth**3
    coarse_piecewise = _coarse_piecewise_constant_on_fine_grid(
        coarse_mesh, coarse_vth, coarse, fine_mesh, fine_vth
    )
    fine_error = _relative_physical_l1_error(fine_mesh, fine_vth, remapped, fine_reference)
    coarse_error = _relative_physical_l1_error(
        fine_mesh, fine_vth, coarse_piecewise, fine_reference
    )
    assert fine_error < coarse_error
    for name in ("flux", "mean_velocity", "pressure_eV", "temperature"):
        moment_scale = {
            "flux": density * axial_limit,
            "mean_velocity": axial_limit,
            "pressure_eV": density * (2.0 * CONST.H_MASS) * (radial_limit**2 + axial_limit**2) / (3.0 * CONST.Q),
            "temperature": (2.0 * CONST.H_MASS) * (radial_limit**2 + axial_limit**2) / (3.0 * CONST.Q),
        }[name]
        cutoff_budget = (
            1.0e-6
            * coarse_mesh.vr.size
            * coarse_mesh.vx.size
            * moment_scale
        )
        roundoff = 64 * np.finfo(float).eps * max(1.0, abs(exact_moments[name]))
        coarse_error = abs(coarse_moments[name] - exact_moments[name])
        remapped_error = abs(fine_moments[name] - exact_moments[name])
        assert np.all(remapped_error <= coarse_error + cutoff_budget + roundoff)


def test_normalization_remap_preserves_equivalent_physical_distribution():
    x = np.array([0.0, 0.5, 1.0])
    density = 1.2e18
    temperature_eV = 2.0
    mass = 2.0 * CONST.H_MASS
    drift = 0.25 * sqrt(2.0 * CONST.Q * temperature_eV / mass)
    radial_limit = 5.0 * sqrt(2.0 * CONST.Q * temperature_eV / mass)
    axial_limit = 6.0 * sqrt(2.0 * CONST.Q * temperature_eV / mass)
    mesh_a, vth_a = _mesh(12, 1.0, radial_limit, axial_limit, x)
    mesh_b, vth_b = _mesh(12, 4.0, radial_limit, axial_limit, x)
    distribution_a = _physical_maxwellian(mesh_a, vth_a, density, temperature_eV, drift)
    expected_b = _physical_maxwellian(mesh_b, vth_b, density, temperature_eV, drift)

    remapped = interp_fvrvxx(distribution_a, mesh_a, mesh_b)
    np.testing.assert_allclose(
        remapped,
        expected_b,
        rtol=512 * np.finfo(float).eps,
        atol=0.0,
    )

    moments_a = _production_moments(mesh_a, distribution_a)
    moments_b = _production_moments(mesh_b, remapped)
    for name in ("density", "flux", "mean_velocity", "pressure_eV", "temperature"):
        np.testing.assert_allclose(
            moments_b[name], moments_a[name], rtol=512 * np.finfo(float).eps, atol=0.0
        )
    assert np.all(remapped >= 0.0)


def test_default_and_explicit_center_remapping_are_identical():
    x = np.array([0.0, 0.5, 1.0])
    mesh, vth = _mesh(12, 2.5, 5.0e4, 6.0e4, x)
    distribution = _physical_maxwellian(
        mesh, vth, 1.0e18, 3.0, 0.15 * vth
    )

    default = interp_fvrvxx(distribution, mesh, mesh)
    explicit_center = interp_fvrvxx(
        distribution, mesh, mesh, distribution_integration="center"
    )
    np.testing.assert_array_equal(explicit_center, default)


def test_pchip_remapping_conserves_pchip_source_moments():
    x = np.array([0.0, 0.5, 1.0])
    radial_limit = 5.0e4
    axial_limit = 6.0e4
    source_mesh, source_vth = _mesh(16, 2.0, radial_limit, axial_limit, x)
    destination_mesh, _ = _mesh(
        24, 2.0, radial_limit, axial_limit, x
    )
    distribution = _physical_maxwellian(
        source_mesh,
        source_vth,
        1.0e18,
        3.0,
        0.2 * sqrt(2.0 * CONST.Q * 3.0 / (2.0 * CONST.H_MASS)),
        amplitude=1.0 + 0.2 * x,
    )

    remapped = interp_fvrvxx(
        distribution,
        source_mesh,
        destination_mesh,
        distribution_integration="pchip",
    )
    source_differentials = VSpace_Differentials(
        source_mesh.vr, source_mesh.vx
    )
    destination_differentials = VSpace_Differentials(
        destination_mesh.vr, destination_mesh.vx
    )
    for plane in range(x.size):
        source = integrate_distribution_moments(
            distribution[:, :, plane],
            source_mesh.vr,
            source_mesh.vx,
            ("density", "axial_flux", "total_random_energy"),
            vdiff=source_differentials,
            reference_velocity=0.0,
            method="pchip",
        )
        destination = integrate_distribution_moments(
            remapped[:, :, plane],
            destination_mesh.vr,
            destination_mesh.vx,
            ("density", "axial_flux", "total_random_energy"),
            vdiff=destination_differentials,
            reference_velocity=0.0,
            method="pchip",
        )
        np.testing.assert_allclose(
            destination["density"], source["density"], rtol=2e-9, atol=0.0
        )
        np.testing.assert_allclose(
            destination["axial_flux"] * sqrt(destination_mesh.Tnorm),
            source["axial_flux"] * sqrt(source_mesh.Tnorm),
            rtol=2e-9,
            atol=0.0,
        )
        np.testing.assert_allclose(
            destination["total_random_energy"] * destination_mesh.Tnorm,
            source["total_random_energy"] * source_mesh.Tnorm,
            rtol=2e-9,
            atol=0.0,
        )
    assert np.all(remapped >= 0.0)


def test_explicit_face_oracle_hand_volumes():
    target = (0., 2., 0., 2.)
    sources = [target, (1., 3., 0., 2.), (0., 2., 1., 3.),
               (1., 3., 1., 3.), (3., 4., 0., 2.), (2., 3., 0., 2.)]
    actual = [geometry.cell_integrals(geometry.intersect(source, target))[0] for source in sources]
    np.testing.assert_allclose(actual, pi * np.array([8, 6, 4, 3, 0, 0]), atol=0.)


def test_clipped_annulus_distinguishes_retained_projected_and_center_moments():
    # F=1 in [1,2] x [0,1]; intersect with [0,1.5] x [-1,0.5] (SI).
    source = geometry.Grid(np.array([1.5]), np.array([.5]), np.array([1., 2.]), np.array([0., 1.]))
    dest = geometry.Grid(np.array([.75]), np.array([-.25]), np.array([0., 1.5]), np.array([-1., .5]))
    source_f = np.ones((1, 1, 1))
    projected = geometry.face_projection(source, dest, source_f)
    np.testing.assert_allclose(projected, 5/27, rtol=geometry.RTOL, atol=0.)
    retained = 5*pi/8
    for actual, n, mean_z, mean_speed2 in (
        (geometry.integrate(source, source_f), 3*pi, .5, 2.5 + 1/3),
        (geometry.integrate(source, source_f, domain=(0., 1.5, -1., .5)), retained, .25, 13/8 + 1/12),
        (geometry.integrate(dest, projected), retained, -.25, 9/8 + .25),
        (geometry.integrate(dest, projected, discrete=True), retained, -.25, .75**2 + .25**2),
    ):
        expected = n * np.array([1., mean_z, CONST.H_MASS * mean_z, .5 * CONST.H_MASS * mean_speed2])
        np.testing.assert_allclose(actual[:, 0], expected, rtol=geometry.RTOL, atol=0.)


@pytest.mark.parametrize('case', geometry.CASES)
def test_physical_projection_and_retention(case):
    dest, s = geometry.CASES[case]
    fa = geometry.source_values(case)
    source_f = fa / geometry.VTH_A**3
    reference = geometry.face_projection(geometry.SOURCE, dest, source_f)
    vth_b = s * geometry.VTH_A
    actual = geometry.raw_projection(fa, dest, s)
    np.testing.assert_allclose(actual, reference * vth_b**3, rtol=geometry.RTOL,
                               atol=geometry.RTOL * np.max(reference * vth_b**3))
    if dest is geometry.SOURCE:
        np.testing.assert_allclose(actual, s**3 * fa, rtol=geometry.RTOL, atol=0.)
    common = (dest.rf[0], dest.rf[-1], dest.zf[0], dest.zf[-1])
    expected_density = geometry.integrate(geometry.SOURCE, source_f, domain=common)[0]
    observed_density = geometry.integrate(dest, actual / vth_b**3)[0]
    np.testing.assert_allclose(observed_density, expected_density, rtol=geometry.RTOL, atol=0.)


def test_raw_projection_default_is_pi_and_legacy_option_is_two_pi():
    source = SimpleNamespace(
        vr=np.array([0.5, 1.5]),
        vx=np.array([-1.5, -0.5, 0.5, 1.5]),
        x=np.array([0.0]),
        Tnorm=1.0,
    )
    fa = np.ones((2, 4, 1))
    corrected = _raw_velocity_projection(fa, source, source)
    legacy = _raw_velocity_projection(fa, source, source, overlap_factor=2*pi)
    np.testing.assert_allclose(legacy, 2.0*corrected, rtol=32*np.finfo(float).eps, atol=0.0)


def test_correct_zero_disables_public_projection():
    x = np.array([0.0, 0.5, 1.0])
    mesh, _ = _mesh(4, 2.0, 4.0e4, 4.0e4, x)
    f = np.ones((mesh.vr.size, mesh.vx.size, mesh.x.size))
    actual = interp_fvrvxx(f, mesh, mesh, correct=0)
    assert np.count_nonzero(actual) == 0
