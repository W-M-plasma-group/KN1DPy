"""NUM-008 raw projection study. Run from the repository root: python -m scripts.num008_geometry.

The oracle accepts physical faces (m/s) and physical F; it does not reconstruct
faces from production centers or call KN1DPy geometry or moment routines.
"""

import csv
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from KN1DPy.common.constants import H_MASS, Q
from KN1DPy.interp_fvrvxx import _raw_velocity_projection


MASS = H_MASS  # atomic hydrogen, kg; mu = 1
VTH_A = np.sqrt(2 * Q / MASS)  # Tnorm,a = 1 eV
# A conservative summation/face-roundoff allowance: <= 32 cells per mesh,
# a few dozen operations per term, and no near-tangent slivers in these grids.
RTOL = 256 * np.finfo(float).eps
MOMENTS = ('density_m-3', 'axial_first_m-2_s-1', 'axial_momentum_kg_m-2_s-1', 'kinetic_energy_J_m-3')
OUTPUT = Path('Results') / 'num008_geometry'


@dataclass(frozen=True)
class Grid:
    r: np.ndarray
    z: np.ndarray
    rf: np.ndarray
    zf: np.ndarray

    def mesh(self, s):
        return SimpleNamespace(vr=self.r / (s * VTH_A), vx=self.z / (s * VTH_A),
                               Tnorm=s**2, x=np.array([0., 1.]))


def grid(r, z, rf, zf):
    return Grid(*(np.asarray(axis) * VTH_A for axis in (r, z, rf, zf)))


SOURCE = grid([.5, 1.5], [-1.5, -.5, .5, 1.5], [0, 1, 2], [-2, -1, 0, 1, 2])
SMALL = grid([.5, 1.25], [-.75, 0, .75], [0, .875, 1.625], [-1.125, -.375, .375, 1.125])
CASES = {
    'identical': (SOURCE, 1.),
    'nested': (grid([.25, .75, 1.25, 1.75], np.arange(-1.75, 2., .5),
                    np.arange(0., 2.5, .5), np.arange(-2., 2.5, .5)), 1.),
    'nonaligned_radial': (grid([.4, 1.2, 2.], [-1.5, -.5, .5, 1.5],
                               [0, .8, 1.6, 2.4], [-2, -1, 0, 1, 2]), 1.),
    'nonaligned_axial': (grid([.5, 1.5], [-1.7, -.7, .3, 1.3, 2.3],
                              [0, 1, 2], [-2.2, -1.2, -.2, .8, 1.8, 2.8]), 1.),
    'destination_smaller': (SMALL, 1.),
    'destination_larger': (grid([.5, 1.5, 2.5], np.arange(-2.5, 3.),
                                [0, 1, 2, 3], np.arange(-3., 4.)), 1.),
    's2_identical': (SOURCE, 2.), 's2_partial': (SMALL, 2.),
    's0.5_identical': (SOURCE, .5), 's0.5_partial': (SMALL, .5),
}


def source_values(case):
    # Same two nonproportional spatial planes and zero cells as the original tests.
    values = np.arange(1., 17.).reshape(2, 4, 2)
    values[0, 0, :] = 0.
    if case not in ('identical', 'nested') and not case.endswith('_identical'):
        values[1, 2, :] = 0.
    return values


def cells(grid):
    for i, (r0, r1) in enumerate(zip(grid.rf[:-1], grid.rf[1:])):
        for j, (z0, z1) in enumerate(zip(grid.zf[:-1], grid.zf[1:])):
            yield i, j, (r0, r1, z0, z1)


def intersect(a, b):
    return max(a[0], b[0]), min(a[1], b[1]), max(a[2], b[2]), min(a[3], b[3])


def cell_integrals(bounds, center=None):
    """Integrals of 1, vz and |v|² against 2πr dr dz (or center quadrature)."""
    r0, r1, z0, z1 = bounds
    if r1 <= r0 or z1 <= z0:
        return np.zeros(3)
    volume = np.pi * (r1 - r0) * (r1 + r0) * (z1 - z0)
    if center is None:
        vz = (z1 + z0) / 2
        speed2 = (r0**2 + r1**2) / 2 + (z0**2 + z0*z1 + z1**2) / 3
    else:
        vr, vz = center
        speed2 = vr**2 + vz**2
    return volume * np.array([1., vz, speed2])


def integrate(grid, physical_f, *, domain=None, discrete=False):
    """Clip directly to the common bounding cylinder, independent of destination subdivision."""
    result = np.zeros((3, physical_f.shape[-1]))
    for i, j, bounds in cells(grid):
        region = bounds if domain is None else intersect(bounds, domain)
        center = (grid.r[i], grid.z[j]) if discrete else None
        result += cell_integrals(region, center)[:, None] * physical_f[i, j]
    density, first, speed2 = result
    return np.stack([density, first, MASS * first, .5 * MASS * speed2])


def face_projection(src, dest, physical_f):
    """Deposit mass into destination cells, with zero extension beyond the source."""
    projected = np.zeros((len(dest.rf)-1, len(dest.zf)-1, physical_f.shape[-1]))
    for i, j, target in cells(dest):
        for k, l, source in cells(src):
            volume = cell_integrals(intersect(target, source))[0]
            projected[i, j] += volume * physical_f[k, l]
        projected[i, j] /= cell_integrals(target)[0]
    return projected


def raw_projection(values, dest, s, **kwargs):
    raw = _raw_velocity_projection(values, SOURCE.mesh(1.), dest.mesh(s), **kwargs)
    return raw.reshape((len(dest.r), len(dest.z), values.shape[-1]), order='F')


def measure_case(name):
    dest, s = CASES[name]
    values = source_values(name)
    source_f = values / VTH_A**3
    target_vth = s * VTH_A
    oracle = face_projection(SOURCE, dest, source_f)
    expected = oracle * target_vth**3
    pi_raw = raw_projection(values, dest, s, overlap_factor=np.pi)
    legacy_raw = raw_projection(values, dest, s, overlap_factor=2*np.pi)
    pi_raw_f = pi_raw / target_vth**3
    legacy_raw_f = legacy_raw / target_vth**3
    common = (dest.rf[0], dest.rf[-1], dest.zf[0], dest.zf[-1])
    quantities = {}
    for discrete in (False, True):
        kind = 'center' if discrete else 'exact'
        for label, mesh, distribution, clip in (
            ('source', SOURCE, source_f, None), ('common', SOURCE, source_f, common),
            ('oracle', dest, oracle, None),
            ('raw_pi', dest, pi_raw_f, None),
            ('raw_legacy', dest, legacy_raw_f, None),
        ):
            quantities[f'{label}_{kind}'] = integrate(mesh, distribution, domain=clip, discrete=discrete)
        quantities[f'raw_legacy_half_minus_oracle_{kind}'] = quantities[f'raw_legacy_{kind}']/2 - quantities[f'oracle_{kind}']
        quantities[f'raw_pi_minus_oracle_{kind}'] = quantities[f'raw_pi_{kind}'] - quantities[f'oracle_{kind}']
    quantities['projection_minus_common_exact'] = quantities['oracle_exact'] - quantities['common_exact']
    quantities['destination_center_minus_exact'] = quantities['oracle_center'] - quantities['oracle_exact']
    geometry, moments = [], []
    for plane in range(values.shape[-1]):
        retained = quantities['common_exact'][0, plane]
        produced_pi = quantities['raw_pi_exact'][0, plane]
        produced_legacy = quantities['raw_legacy_exact'][0, plane]
        peak = np.max(np.abs(expected[:, :, plane]))
        legacy_diff = np.max(np.abs(legacy_raw[:, :, plane]/2 - expected[:, :, plane]))
        pi_diff = np.max(np.abs(pi_raw[:, :, plane] - expected[:, :, plane]))
        geometry.append(dict(case=name, s=s, plane=plane, source=quantities['source_exact'][0, plane],
                             expected_retained=retained, raw_legacy=produced_legacy,
                             raw_legacy_half=produced_legacy/2, raw_pi=produced_pi,
                             legacy_max_abs_cell_error=legacy_diff,
                             legacy_peak_scaled_cell_error=legacy_diff/peak,
                             pi_max_abs_cell_error=pi_diff, pi_peak_scaled_cell_error=pi_diff/peak,
                             legacy_relative_content_error=(produced_legacy-retained)/retained,
                             legacy_half_relative_content_error=(produced_legacy/2-retained)/retained,
                             pi_relative_content_error=(produced_pi-retained)/retained,
                             max_abs_cell_tolerance=RTOL*peak, relative_content_tolerance=RTOL))
        for label, array in quantities.items():
            moments.append(dict(case=name, plane=plane, measure=label, **dict(zip(MOMENTS, array[:, plane]))))
    return geometry, moments


def write_csv(path, rows):
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def main():
    geometry, moments = [], []
    for name in CASES:
        g, m = measure_case(name)
        geometry.extend(g)
        moments.extend(m)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    write_csv(OUTPUT / 'geometry.csv', geometry)
    write_csv(OUTPUT / 'moments.csv', moments)
    print(f'{len(CASES)} cases, {len(geometry)} planes; outputs: {OUTPUT}')
    print('Worst legacy/2 peak-scaled cell error:',
          max(row['legacy_peak_scaled_cell_error'] for row in geometry))
    print('Worst pi peak-scaled cell error:',
          max(row['pi_peak_scaled_cell_error'] for row in geometry))
    print('Worst legacy absolute relative content error:',
          max(abs(row['legacy_relative_content_error']) for row in geometry))
    print('Worst legacy/2 absolute relative content error:',
          max(abs(row['legacy_half_relative_content_error']) for row in geometry))
    print('Worst pi absolute relative content error:',
          max(abs(row['pi_relative_content_error']) for row in geometry))


if __name__ == '__main__':
    main()
