import numpy as np
from scipy.interpolate import PchipInterpolator, CubicHermiteSpline


def integrate_center_distribution(distribution, radial_weights, axial_weights):
    """Return a raw center-quadrature integral of one 2-D velocity slice.

    The caller supplies fixed center-quadrature weights, including any moment weight
    or partial-domain selection. Normalization and physical units stay outside.
    """
    return np.sum(radial_weights * (distribution @ axial_weights))


def integrate_center_distribution_batch(distributions, radial_weights, axial_weights):
    """Return CENTER density integrals for a batch shaped (vr, vx, position)."""
    axial_integrals = np.matmul(distributions.transpose(2, 0, 1), axial_weights)
    return np.sum(radial_weights[None, :] * axial_integrals, axis=1)


def compute_sidewall_source(distribution, gamma_wall, fw_hat, radial_weights, axial_weights):
    """Compute CENTER side-wall source for independent spatial positions."""
    density = integrate_center_distribution_batch(
        gamma_wall * distribution, radial_weights, axial_weights
    )
    return fw_hat[:, :, None] * density[None, None, :]


SUPPORTED_MOMENTS = (
    "density",
    "axial_flux",
    "radial_second",
    "axial_second",
    "axial_second_centered",
    "total_random_energy",
    "axial_energy_flux",
    "speed",
)

PCHIP_QUADRATURE_ORDER = 4
_PEAK_ROUNDOFF_MULTIPLIER = 32.0


def validate_distribution_integration_method(method):
    if method not in ("center", "pchip"):
        raise ValueError(
            f"Unsupported distribution_integration={method!r}; "
            "expected 'center' or 'pchip'"
        )
    return method


def total_kinetic_energy_flux(n, mass, mean_vx, pressure, pi_xx, conductive_heat_flux, q=1.602176634e-19):
    """Return total kinetic energy flux in watts/m^2.

    `n` is number density, `mass` is kg, `mean_vx` is m/s, pressure and
    `pi_xx` are Pa represented by eV/m^3 converted through `q`, and conductive
    heat flux is watts/m^2.
    """
    n = np.asarray(n, dtype=float)
    mean_vx = np.asarray(mean_vx, dtype=float)
    pressure = np.asarray(pressure, dtype=float)
    pi_xx = np.asarray(pi_xx, dtype=float)
    conductive_heat_flux = np.asarray(conductive_heat_flux, dtype=float)
    return (
        0.5*n*mass*mean_vx**2*mean_vx
        +2.5*pressure*q*mean_vx
        +q*pi_xx*mean_vx
        +conductive_heat_flux
    )


def _validate_moment_names(moment_names):
    if isinstance(moment_names, str):
        moment_names = (moment_names,)
    if len(moment_names) != len(set(moment_names)):
        raise ValueError("Moment names must be unique")
    unknown = set(moment_names).difference(SUPPORTED_MOMENTS)
    if unknown:
        raise ValueError(f"Unsupported moment names: {sorted(unknown)}")
    return tuple(moment_names)


def _normalize_axial_cell_indices(axial_indices, axial_size):
    if isinstance(axial_indices, slice):
        indices = np.arange(axial_size, dtype=np.intp)[axial_indices]
    else:
        selected = np.asarray(axial_indices)
        if selected.ndim != 1:
            raise ValueError("axial_indices must be a one-dimensional slice, mask, or index array")
        if selected.dtype == bool:
            if selected.size != axial_size:
                raise ValueError("Boolean axial_indices must match the axial grid size")
            indices = np.flatnonzero(selected)
        elif np.issubdtype(selected.dtype, np.integer):
            if np.any((selected < -axial_size) | (selected >= axial_size)):
                raise ValueError("axial_indices contains an out-of-range cell index")
            indices = selected.astype(np.intp, copy=True)
            indices[indices < 0] += axial_size
            if np.unique(indices).size != indices.size:
                raise ValueError("axial_indices must not repeat cell indices")
        else:
            raise ValueError("axial_indices must be a slice, Boolean mask, or integer index array")
    return np.sort(indices)


def _limited_derivative(d_inward, f_node, h):
    d = np.asarray(d_inward, dtype=float)
    f = np.asarray(f_node, dtype=float)
    bound = np.where(f > 0.0, 2.0*f/h, 0.0)
    positive = d > 0.0
    return np.where(positive, np.minimum(d, bound), d)


def _gauss_legendre(a, b, order=4):
    points, weights = _legendre_reference(order)
    return (a+b)/2+(b-a)/2*points, (b-a)/2*weights


_LEGENDRE_REFERENCE_CACHE = {}


def _legendre_reference(order):
    """Cache immutable reference nodes/weights for one quadrature order."""
    reference = _LEGENDRE_REFERENCE_CACHE.get(order)
    if reference is None:
        reference = np.polynomial.legendre.leggauss(order)
        reference = tuple(np.array(value, dtype=float, copy=True) for value in reference)
        _LEGENDRE_REFERENCE_CACHE[order] = reference
    return reference


def gauss_legendre_cache_info():
    return tuple(sorted(_LEGENDRE_REFERENCE_CACHE))


def normalize_incoming_boundary(
    distribution,
    vr,
    vx,
    vdiff,
    target_flux,
    *,
    method="center",
    full_distribution=None,
    vth=1.0,
):
    """Scale an incoming half-space boundary distribution to one particle flux.

    `distribution` is the velocity slice actually sent to the solver. If
    `full_distribution` is supplied for PCHIP, it is the smooth underlying
    distribution before the negative-velocity half was removed. Return values
    are the incoming-only transport samples, amplitude scale, incoming density,
    and physical incoming flux; PCHIP moments use the continuous positive
    half-space while center moments use positive-velocity cell samples.
    """
    method = validate_distribution_integration_method(method)
    if not np.isfinite(target_flux) or target_flux < 0:
        raise ValueError("Incoming particle flux must be finite and nonnegative")
    if not np.isfinite(vth) or vth <= 0:
        raise ValueError("Thermal speed must be finite and strictly positive")

    if target_flux == 0:
        zero = np.zeros_like(distribution, dtype=float)
        return zero, 0.0, 0.0, 0.0

    if method == "center":
        positive = np.asarray(vx) > 0
        density = integrate_center_distribution(
            distribution[:, positive],
            vdiff.dvr_vol,
            vdiff.dvx[positive],
        )
        flux = integrate_center_distribution(
            distribution[:, positive], vdiff.dvr_vol,
            np.asarray(vx)[positive]*np.asarray(vdiff.dvx)[positive],
        )
        if not np.isfinite(flux) or flux <= 0:
            raise ValueError("Cannot normalize boundary with zero or nonfinite incoming flux")
        physical_flux = float(vth*flux)
        if not np.isfinite(physical_flux) or physical_flux <= 0.0:
            raise ValueError("Physical incoming flux must be finite and positive")
        scale = float(target_flux/physical_flux)
        if not np.isfinite(scale):
            raise ValueError("Boundary normalization scale must be finite")
        normalized = np.asarray(distribution, dtype=float)*scale
        if not np.all(np.isfinite(normalized)):
            raise ValueError("Normalized boundary distribution must be finite")
        normalized[:, np.asarray(vx) <= 0] = 0.0
        normalized_density = integrate_center_distribution(
            normalized[:, positive], vdiff.dvr_vol, vdiff.dvx[positive],
        )
        normalized_physical_flux = vth*integrate_center_distribution(
            normalized[:, positive], vdiff.dvr_vol,
            np.asarray(vx)[positive]*vdiff.dvx[positive],
        )
        return normalized, scale, float(normalized_density), float(normalized_physical_flux)

    source = full_distribution if full_distribution is not None else distribution
    if full_distribution is None:
        moments = integrate_boundary_distribution_moments(
            distribution, np.zeros_like(distribution), vr, vx,
            ("density", "axial_flux"), vdiff=vdiff,
        )
    else:
        moments = integrate_distribution_moments(
            source,
            vr,
            vx,
            ("density", "axial_flux"),
            vdiff=vdiff,
            method="pchip",
            axial_limits=(0.0, float(vdiff.vx_right_bound[-1])),
        )
    flux = moments["axial_flux"]
    density = moments["density"]

    if not np.isfinite(flux) or flux <= 0:
        raise ValueError("Cannot normalize boundary with zero or nonfinite incoming flux")
    physical_flux = float(vth*flux)
    if not np.isfinite(physical_flux) or physical_flux <= 0.0:
        raise ValueError("Physical incoming flux must be finite and positive")
    scale = float(target_flux/physical_flux)
    if not np.isfinite(scale):
        raise ValueError("Boundary normalization scale must be finite")
    normalized = np.asarray(source, dtype=float)*scale
    if not np.all(np.isfinite(normalized)):
        raise ValueError("Normalized boundary distribution must be finite")
    normalized[:, np.asarray(vx) <= 0] = 0.0
    if full_distribution is None:
        normalized_moments = integrate_boundary_distribution_moments(
            normalized, np.zeros_like(normalized), vr, vx,
            ("density", "axial_flux"), vdiff=vdiff,
        )
        normalized_density = normalized_moments["density"]
        normalized_physical_flux = vth*normalized_moments["axial_flux"]
    else:
        normalized_density = scale*density
        normalized_physical_flux = scale*physical_flux
    return normalized, scale, float(normalized_density), float(normalized_physical_flux)


class PCHIPGridData:
    """Immutable grid-dependent quadrature state for one velocity differential grid."""

    def __init__(self, vr, vx, vdiff, quadrature_order=PCHIP_QUADRATURE_ORDER):
        self.vr = np.array(vr, dtype=float, copy=True)
        self.vx = np.array(vx, dtype=float, copy=True)
        self.quadrature_order = quadrature_order
        self.r1 = float(vr[0])
        self.rface = float(vdiff.vr_right_bound[-1])
        self.xleft = float(vdiff.vx_left_bound[0])
        self.xright = float(vdiff.vx_right_bound[-1])

        r_interior_nodes = []
        r_interior_weights = []
        for lo, hi in np.column_stack((self.vr[:-1], self.vr[1:])):
            nodes, weights = _gauss_legendre(lo, hi, quadrature_order)
            r_interior_nodes.append(nodes)
            r_interior_weights.append(weights)
        self.r_interior = np.concatenate(r_interior_nodes)
        self.r_interior_weights = np.concatenate(r_interior_weights)

        self.r_outer, self.r_outer_weights = _gauss_legendre(
            self.vr[-1], self.rface, quadrature_order
        )
        self.r_interior_measure = (
            2.0 * np.pi * self.r_interior * self.r_interior_weights
        )
        self.r_outer_measure = 2.0 * np.pi * self.r_outer * self.r_outer_weights
        self.origin_r, self.origin_weights = _gauss_legendre(
            0.0, self.r1, quadrature_order
        )
        self.domain_cache = {}
        self.geometry_cache = {}
        self.geometry_build_count = 0

    def x_grid(self, left, right):
        left = float(max(left, self.xleft))
        right = float(min(right, self.xright))
        if right < left:
            raise ValueError("Partial axial domain has no positive face overlap")
        key = (left, right)
        grid = self.domain_cache.get(key)
        if grid is not None:
            return grid

        intervals = np.vstack((
            [self.xleft, self.vx[0]],
            np.column_stack((self.vx[:-1], self.vx[1:])),
            [self.vx[-1], self.xright],
        ))
        x_nodes = []
        x_weights = []
        for lo, hi in intervals:
            lo = float(lo)
            hi = float(hi)
            pieces = ((lo, 0.0), (0.0, hi)) if lo < 0.0 < hi else ((lo, hi),)
            for piece_lo, piece_hi in pieces:
                clipped_lo = max(piece_lo, left)
                clipped_hi = min(piece_hi, right)
                if clipped_hi > clipped_lo:
                    nodes, weights = _gauss_legendre(
                        clipped_lo, clipped_hi, self.quadrature_order
                    )
                    x_nodes.append(nodes)
                    x_weights.append(weights)
        if not x_nodes:
            raise ValueError("Partial axial domain has no supported quadrature interval")

        x_points = np.concatenate(x_nodes)
        x_weights = np.concatenate(x_weights)
        interior_weight = (
            self.r_interior_measure[:, None] * x_weights[None, :]
        )
        outer_weight = self.r_outer_measure[:, None] * x_weights[None, :]
        interior_axial_weight = interior_weight * x_points[None, :]
        outer_axial_weight = outer_weight * x_points[None, :]
        interior_axial_second_weight = interior_axial_weight * x_points[None, :]
        outer_axial_second_weight = outer_axial_weight * x_points[None, :]
        interior_radial_second_weight = (
            interior_weight * self.r_interior[:, None]**2
        )
        outer_radial_second_weight = outer_weight * self.r_outer[:, None]**2
        origin_weight = (
            2.0 * np.pi * self.origin_r * self.origin_weights
        )[:, None] * x_weights[None, :]
        grid = (
            x_points,
            x_weights,
            x_points[None, :],
            x_points**2,
            x_points**3,
            2.0 * np.pi * x_weights,
            interior_weight,
            outer_weight,
            origin_weight,
            interior_axial_weight,
            outer_axial_weight,
            interior_axial_second_weight,
            outer_axial_second_weight,
            interior_radial_second_weight,
            outer_radial_second_weight,
            interior_weight * np.sqrt(
                self.r_interior[:, None]**2 + x_points[None, :]**2
            ),
            outer_weight * np.sqrt(
                self.r_outer[:, None]**2 + x_points[None, :]**2
            ),
            origin_weight * np.sqrt(
                self.origin_r[:, None]**2 + x_points[None, :]**2
            ),
        )
        self.domain_cache[key] = grid
        return grid

    def flattened_geometry(self, left, right):
        left = float(max(left, self.xleft))
        right = float(min(right, self.xright))
        if right < left:
            raise ValueError("Partial axial domain has no positive face overlap")
        key = (left, right)
        geometry = self.geometry_cache.get(key)
        if geometry is not None:
            return geometry

        grid = self.x_grid(left, right)
        x_points = grid[0]
        radial_parts = (self.origin_r, self.r_interior, self.r_outer)
        weight_parts = (grid[8], grid[6], grid[7])
        radial, axial, weights = [], [], []
        for radial_nodes, part_weights in zip(radial_parts, weight_parts):
            rr, xx = np.meshgrid(radial_nodes, x_points, indexing="ij")
            radial.append(rr.reshape(-1))
            axial.append(xx.reshape(-1))
            weights.append(part_weights.reshape(-1))
        geometry = tuple(
            np.concatenate(parts) for parts in (radial, axial, weights)
        )
        for array in geometry:
            array.setflags(write=False)
        self.geometry_cache[key] = geometry
        self.geometry_build_count += 1
        return geometry


def _pchip_grid_signature(vr, vx, vdiff, quadrature_order):
    return (
        tuple(np.asarray(vr).tolist()),
        tuple(np.asarray(vx).tolist()),
        tuple(np.asarray(vdiff.vr_left_bound).tolist()),
        tuple(np.asarray(vdiff.vr_right_bound).tolist()),
        tuple(np.asarray(vdiff.vx_left_bound).tolist()),
        tuple(np.asarray(vdiff.vx_right_bound).tolist()),
        quadrature_order,
    )


def _get_pchip_grid_data(
    vr, vx, vdiff, quadrature_order=PCHIP_QUADRATURE_ORDER
):
    signature = _pchip_grid_signature(vr, vx, vdiff, quadrature_order)
    grid_data = getattr(vdiff, "_pchip_grid_data", None)
    if grid_data is None or getattr(grid_data, "signature", None) != signature:
        grid_data = PCHIPGridData(vr, vx, vdiff, quadrature_order)
        grid_data.signature = signature
        vdiff._pchip_grid_data = grid_data
    return grid_data


def pchip_nonnegative_second_moment_lower_bounds(vr, vx, vdiff, axial_mean):
    """Return necessary axial and radial second-moment bounds for positive PCHIP.

    The axial bound is the lower convex envelope of ``x**2`` at the exact
    PCHIP axial quadrature nodes. The radial bound follows from the quadratic
    origin reconstruction on ``[0, vr[0]]`` and the fact that all remaining
    radial quadrature points have ``r >= vr[0]``. The bounds apply only to
    nonnegative reconstructions.

    Return ``None`` when the requested axial mean lies outside the quadrature
    support.
    """
    if not np.isfinite(axial_mean):
        raise ValueError("PCHIP axial mean must be finite")
    grid = _get_pchip_grid_data(vr, vx, vdiff)
    x_points = grid.x_grid(grid.xleft, grid.xright)[0]
    if axial_mean < x_points[0] or axial_mean > x_points[-1]:
        return None

    axial_bound = float(np.interp(axial_mean, x_points, x_points**2))
    radial_bound = float(vr[0] ** 2 / 3.0)
    return axial_bound, radial_bound


def remap_distribution_pchip(
    distribution,
    vr_source,
    vx_source,
    vdiff_source,
    vr_destination,
    vx_destination,
    source_temperature,
    destination_temperature,
):
    """Directly remap a 2-D distribution onto destination velocity centers.

    The destination arrays are one-dimensional structured-grid axes. With
    ``s = sqrt(T_destination / T_source)``, this evaluates ``s**3 * f(s*v)``
    inside the source velocity faces and returns zero outside those faces.
    """
    source_temperature = float(source_temperature)
    destination_temperature = float(destination_temperature)
    if (not np.isfinite(source_temperature) or source_temperature <= 0.0
            or not np.isfinite(destination_temperature)
            or destination_temperature <= 0.0):
        raise ValueError("Normalization temperatures must be finite and positive")

    vr_destination = np.asarray(vr_destination, dtype=float)
    vx_destination = np.asarray(vx_destination, dtype=float)
    if vr_destination.ndim != 1 or vx_destination.ndim != 1:
        raise ValueError("Destination velocity axes must be one-dimensional")

    reconstruction = HybridPCHIPDistribution(
        distribution, np.asarray(vr_source), np.asarray(vx_source), vdiff_source
    )
    scale = np.sqrt(destination_temperature / source_temperature)
    radial, axial = np.meshgrid(vr_destination, vx_destination, indexing="ij")
    source_radial = scale * radial
    source_axial = scale * axial
    inside = (
        (source_radial >= 0.0)
        & (source_radial <= reconstruction.rface)
        & (source_axial >= reconstruction.xleft)
        & (source_axial <= reconstruction.xright)
    )
    result = np.zeros(radial.shape, dtype=float)
    if np.any(inside):
        result[inside] = scale**3 * reconstruction.evaluate(
            source_radial[inside], source_axial[inside]
        )
    return result


class _HybridAxialSpline:
    """One-dimensional smooth PCHIP/log-PCHIP reconstruction for each line."""

    D1 = 0.591361
    D2 = 2.903616

    def __init__(self, x, values):
        self.x = np.asarray(x, dtype=float)
        self.values = np.asarray(values, dtype=float)
        self.polynomial = PchipInterpolator(self.x, self.values, axis=1, extrapolate=False)
        self.eligible_indices = np.flatnonzero(np.all(self.values > 0.0, axis=1))
        self.eligible_mask = np.zeros(self.values.shape[0], dtype=bool)
        self.eligible_mask[self.eligible_indices] = True
        self.logarithmic = None
        self.tail_bounds = np.zeros((self.values.shape[0], 2), dtype=np.intp)
        self.endpoint_corrections = None
        if self.eligible_indices.size:
            eligible_values = self.values[self.eligible_indices]
            self.logarithmic = PchipInterpolator(
                self.x, np.log(eligible_values), axis=1, extrapolate=False
            )
            self.tail_bounds[self.eligible_indices] = self._peak_bounds(eligible_values)

    @staticmethod
    def _peak_bounds(lines):
        lines = np.asarray(lines, dtype=float)
        row_count, node_count = lines.shape
        previous = lines[:, :-1]
        following = lines[:, 1:]
        equal = np.abs(following - previous) <= (
            _PEAK_ROUNDOFF_MULTIPLIER * np.finfo(float).eps
            * np.maximum(np.abs(previous), np.abs(following))
        )
        increasing = (following > previous) & ~equal
        decreasing = (following < previous) & ~equal

        nodes = np.arange(node_count, dtype=np.intp)
        starts = np.ones((row_count, node_count), dtype=bool)
        starts[:, 1:] = ~equal
        ends = np.ones((row_count, node_count), dtype=bool)
        ends[:, :-1] = ~equal
        end_after_start = ends[:, None, :] & (
            nodes[None, None, :] >= nodes[None, :, None]
        )
        plateau_end = np.argmax(end_after_start, axis=2)
        rises = starts.copy()
        rises[:, 1:] = increasing
        falls = np.ones_like(ends)
        has_next = plateau_end < node_count - 1
        falls[has_next] = decreasing[
            np.nonzero(has_next)[0], plateau_end[has_next]
        ]
        peaks = starts & rises & falls & (
            (nodes[None, :] > 0) | (plateau_end < node_count - 1)
        )
        has_peak = np.any(peaks, axis=1)
        first = np.min(np.where(peaks, nodes[None, :], node_count), axis=1)
        last = np.max(np.where(peaks, plateau_end, -1), axis=1)
        fallback = np.argmax(lines, axis=1)
        first = np.where(has_peak, first, fallback)
        last = np.where(has_peak, last, fallback)
        first = np.where(~np.any(decreasing, axis=1), node_count - 1, first)
        last = np.where(~np.any(decreasing, axis=1), node_count - 1, last)
        first = np.where(np.any(decreasing, axis=1) & ~np.any(increasing, axis=1), 0, first)
        last = np.where(np.any(decreasing, axis=1) & ~np.any(increasing, axis=1), 0, last)
        return np.column_stack((first, last)).astype(np.intp, copy=False)

    @staticmethod
    def _peak_indices(line):
        line = np.asarray(line, dtype=float)
        n = line.size
        previous = line[:-1]
        following = line[1:]
        equal = np.abs(following - previous) <= (
            _PEAK_ROUNDOFF_MULTIPLIER * np.finfo(float).eps
            * np.maximum(np.abs(previous), np.abs(following))
        )
        increasing = (following > previous) & ~equal
        decreasing = (following < previous) & ~equal
        if not np.any(decreasing):
            return np.array([n - 1])
        if not np.any(increasing):
            return np.array([0])

        peaks = []
        start = 0
        while start < n:
            end = start
            while end + 1 < n and equal[end]:
                end += 1
            rises = start == 0 or increasing[start - 1]
            falls = end == n - 1 or decreasing[end]
            if rises and falls and (start > 0 or end < n - 1):
                peaks.extend((start, end))
            start = end + 1
        if not peaks:
            return np.array([int(np.argmax(line))])
        return np.unique(peaks)

    def set_endpoint_derivatives(self, left, right, base_left=None, base_right=None):
        """Match limited boundary-extension slopes without changing node values."""
        if base_left is None:
            base_left = self(points=self.x[0], nu=1)
        if base_right is None:
            base_right = self(points=self.x[-1], nu=1)
        self.endpoint_corrections = (
            np.asarray(left, dtype=float).reshape(-1)
            - np.asarray(base_left, dtype=float).reshape(-1),
            np.asarray(right, dtype=float).reshape(-1)
            - np.asarray(base_right, dtype=float).reshape(-1),
        )

    def __call__(self, points, nu=0):
        points = np.asarray(points, dtype=float)
        point_shape = points.shape
        flat_points = points.reshape(-1)
        polynomial = np.asarray(self.polynomial(flat_points, nu=nu), dtype=float)
        if nu not in (0, 1):
            return polynomial.reshape((self.values.shape[0],) + point_shape)
        result = polynomial.copy()
        if self.eligible_indices.size:
            eligible = self.eligible_indices
            q = np.asarray(self.logarithmic(flat_points), dtype=float)
            tail = (
                (flat_points[None, :] <= self.x[self.tail_bounds[eligible, 0], None])
                | (flat_points[None, :] >= self.x[self.tail_bounds[eligible, 1], None])
            )
            decrease = np.log(np.max(self.values[eligible], axis=1))[:, None] - q
            t = np.clip((decrease - self.D1) / (self.D2 - self.D1), 0.0, 1.0)
            weight = np.where(tail, t*t*(3.0-2.0*t), 0.0)
            if nu == 0:
                result[eligible] = (1.0-weight)*polynomial[eligible] + weight*np.exp(q)
            else:
                q_prime = np.asarray(self.logarithmic(flat_points, nu=1), dtype=float)
                p_value = np.asarray(self.polynomial(flat_points), dtype=float)[eligible]
                dweight = np.where(
                    tail & (t > 0.0) & (t < 1.0),
                    6.0*t*(1.0-t)*(-q_prime)/(self.D2-self.D1),
                    0.0,
                )
                result[eligible] = (
                    (1.0-weight)*polynomial[eligible] + weight*np.exp(q)*q_prime
                    + dweight*(np.exp(q)-p_value)
                )
        if self.endpoint_corrections is not None:
            left_delta, right_delta = self.endpoint_corrections
            h_left = self.x[1] - self.x[0]
            h_right = self.x[-1] - self.x[-2]
            u_left = (flat_points - self.x[0]) / h_left
            u_right = (flat_points - self.x[-2]) / h_right
            left_inside = (u_left >= 0.0) & (u_left <= 1.0)
            right_inside = (u_right >= 0.0) & (u_right <= 1.0)
            if nu == 0:
                if np.any(left_inside):
                    u = u_left[left_inside]
                    result[:, left_inside] += left_delta[:, None] * h_left * (u**3 - 2*u**2 + u)
                if np.any(right_inside):
                    u = u_right[right_inside]
                    result[:, right_inside] += right_delta[:, None] * h_right * (u**3 - u**2)
            elif nu == 1:
                if np.any(left_inside):
                    u = u_left[left_inside]
                    result[:, left_inside] += left_delta[:, None] * (3*u**2 - 4*u + 1)
                if np.any(right_inside):
                    u = u_right[right_inside]
                    result[:, right_inside] += right_delta[:, None] * (3*u**2 - 2*u)
        return result.reshape((self.values.shape[0],) + point_shape)

    def evaluate_pairs(self, points, line_indices, nu=0):
        """Evaluate one selected velocity point per reconstruction line."""
        points = np.asarray(points, dtype=float).reshape(-1)
        line_indices = np.asarray(line_indices, dtype=np.intp).reshape(-1)
        if points.size != line_indices.size:
            raise ValueError("Paired points and line indices must have matching sizes")
        intervals = np.clip(np.searchsorted(self.x, points, side="right") - 1,
                            0, self.x.size - 2)
        delta = points - self.x[intervals]

        def evaluate_cubic(spline):
            c = spline.c[:, intervals, line_indices]
            if nu == 0:
                return ((c[0]*delta + c[1])*delta + c[2])*delta + c[3]
            return (3*c[0]*delta + 2*c[1])*delta + c[2]

        p = evaluate_cubic(self.polynomial)
        result = p.copy()
        is_eligible = self.eligible_mask[line_indices]
        if np.any(is_eligible):
            selected_lines = line_indices[is_eligible]
            eligible_rows = np.searchsorted(self.eligible_indices, selected_lines)
            q_c = self.logarithmic.c[:, intervals[is_eligible], eligible_rows]
            d = delta[is_eligible]
            q = ((q_c[0]*d + q_c[1])*d + q_c[2])*d + q_c[3]
            q_prime = (3*q_c[0]*d + 2*q_c[1])*d + q_c[2]
            bounds = self.tail_bounds[selected_lines]
            tail = ((points[is_eligible] <= self.x[bounds[:, 0]])
                    | (points[is_eligible] >= self.x[bounds[:, 1]]))
            decrease = np.log(np.max(self.values[selected_lines], axis=1)) - q
            t = np.clip((decrease-self.D1)/(self.D2-self.D1), 0.0, 1.0)
            weight = np.where(tail, t*t*(3.0-2.0*t), 0.0)
            if nu == 0:
                result[is_eligible] = (1.0-weight)*p[is_eligible] + weight*np.exp(q)
            else:
                dw = np.where(tail & (t > 0.0) & (t < 1.0),
                              6.0*t*(1.0-t)*(-q_prime)/(self.D2-self.D1), 0.0)
                p_coefficients = self.polynomial.c[
                    :, intervals[is_eligible], selected_lines
                ]
                p_value = (
                    (p_coefficients[0]*d + p_coefficients[1])*d
                    + p_coefficients[2]
                )*d + p_coefficients[3]
                p_derivative = p[is_eligible]
                result[is_eligible] = (
                    (1.0-weight)*p_derivative
                    + weight*np.exp(q)*q_prime
                    + dw*(np.exp(q)-p_value)
                )
        if self.endpoint_corrections is not None:
            left_delta, right_delta = self.endpoint_corrections
            hl, hr = self.x[1]-self.x[0], self.x[-1]-self.x[-2]
            ul, ur = (points-self.x[0])/hl, (points-self.x[-2])/hr
            left_delta, right_delta = left_delta[line_indices], right_delta[line_indices]
            left_inside = (ul >= 0.0) & (ul <= 1.0)
            right_inside = (ur >= 0.0) & (ur <= 1.0)
            if nu == 0:
                result[left_inside] += left_delta[left_inside]*hl*(ul[left_inside]**3-2*ul[left_inside]**2+ul[left_inside])
                result[right_inside] += right_delta[right_inside]*hr*(ur[right_inside]**3-ur[right_inside]**2)
            else:
                result[left_inside] += left_delta[left_inside]*(3*ul[left_inside]**2-4*ul[left_inside]+1)
                result[right_inside] += right_delta[right_inside]*(3*ur[right_inside]**2-2*ur[right_inside])
        return result

    def derivative(self, nu=1):
        if nu == 1:
            return _HybridDerivative(self)
        return self


class _TransposedHybridSpline:
    """Expose radial hybrid lines in the same shape as axis-0 SciPy splines."""

    def __init__(self, spline):
        self.spline = spline

    def __call__(self, points, nu=0):
        return np.asarray(self.spline(points, nu=nu)).T


class _HybridDerivative:
    def __init__(self, spline):
        self.spline = spline

    def __call__(self, points, nu=0):
        if nu != 0:
            return np.asarray(self.spline.polynomial(points, nu=nu+1))
        return self.spline(points, nu=1)


class HybridCXKernel:
    """Cached, float32 physical kernel with blocked float64 contractions."""

    def __init__(
        self, transport_radial, transport_axial, representation,
        cos_theta, angular_weights, kernel_evaluator, *, block_rows=16,
    ):
        self.transport_radial = np.asarray(transport_radial, dtype=float).reshape(-1)
        self.transport_axial = np.asarray(transport_axial, dtype=float).reshape(-1)
        self.radial_velocity = representation.radial_velocity
        self.axial_velocity = representation.axial_velocity
        self.weights = representation.weights
        self.n_transport = self.transport_radial.size
        self.n_quadrature = representation.size
        if self.transport_axial.size != self.n_transport:
            raise ValueError("Transport velocity coordinates must have equal sizes")
        self.matrix = np.empty(
            (self.n_transport, self.n_quadrature), dtype=np.float32
        )
        cos_theta = np.asarray(cos_theta, dtype=float).reshape(-1)
        angular_weights = np.asarray(angular_weights, dtype=float).reshape(-1)
        if cos_theta.size != angular_weights.size or cos_theta.size == 0:
            raise ValueError("Angular nodes and weights must have equal nonzero sizes")
        radial_q = self.radial_velocity[None, :]
        axial_q = self.axial_velocity[None, :]
        for start in range(0, self.n_transport, block_rows):
            stop = min(start + block_rows, self.n_transport)
            radial_i = self.transport_radial[start:stop, None]
            axial_i = self.transport_axial[start:stop, None]
            averaged = np.zeros((stop - start, self.n_quadrature), dtype=float)
            for cosine, weight in zip(cos_theta, angular_weights):
                relative_squared = (
                    radial_i**2 + radial_q**2
                    - 2.0 * radial_i * radial_q * cosine
                    + (axial_i - axial_q)**2
                )
                averaged += weight * kernel_evaluator(relative_squared)
            self.matrix[start:stop] = averaged
        self.matrix.setflags(write=False)

    @property
    def memory_bytes(self):
        return self.matrix.nbytes

    def contract(self, weighted_values):
        weighted_values = np.asarray(weighted_values, dtype=float).reshape(-1)
        if weighted_values.size != self.n_quadrature:
            raise ValueError("Weighted quadrature values do not match the kernel")
        result = np.empty(self.n_transport, dtype=float)
        for start in range(0, self.n_transport, 16):
            stop = min(start + 16, self.n_transport)
            result[start:stop] = self.matrix[start:stop].astype(float) @ weighted_values
        return result


class HybridQuadratureRepresentation:
    """Immutable weighted samples from one hybrid reconstruction state."""

    def __init__(
        self, radial_velocity, axial_velocity, weights, values, *,
        shared_geometry=False, _copy_values=True,
    ):
        arrays = []
        for index, (source, share) in enumerate(zip(
            (radial_velocity, axial_velocity, weights, values),
            (shared_geometry, shared_geometry, shared_geometry, False),
        )):
            if share:
                if (
                    not isinstance(source, np.ndarray)
                    or source.dtype != np.dtype(float)
                    or source.ndim != 1
                    or source.flags.writeable
                ):
                    raise ValueError("Shared quadrature geometry must be read-only 1-D float arrays")
                array = source
            elif index == 3 and not _copy_values:
                array = np.asarray(source, dtype=float).reshape(-1)
                array.setflags(write=False)
            else:
                array = np.array(source, dtype=float, copy=True).reshape(-1)
                array.setflags(write=False)
            arrays.append(array)
        if len({array.size for array in arrays}) != 1:
            raise ValueError("Quadrature coordinates, weights, and values must align")
        self.radial_velocity, self.axial_velocity, self.weights, self.values = arrays
        weighted_values = self.weights * self.values
        weighted_values.setflags(write=False)
        self.weighted_values = weighted_values

    @property
    def size(self):
        return self.weighted_values.size

    def integrate(self, coefficient=1.0):
        """Integrate a coefficient evaluated at the stored quadrature coordinates."""
        if callable(coefficient):
            coefficient = coefficient(self.radial_velocity, self.axial_velocity)
        coefficient = np.asarray(coefficient, dtype=float)
        try:
            coefficient = np.broadcast_to(coefficient, self.weighted_values.shape)
        except ValueError as error:
            raise ValueError("Coefficient must broadcast to the quadrature samples") from error
        return float(np.sum(coefficient * self.weighted_values))

    def contract(self, kernel):
        """Contract a supplied kernel whose final axis indexes quadrature samples."""
        kernel = np.asarray(kernel)
        if kernel.ndim == 0 or kernel.shape[-1] != self.size:
            raise ValueError("Kernel final axis must match the quadrature sample count")
        return np.tensordot(kernel, self.weighted_values, axes=([-1], [0]))

    def bilinear(self, kernel):
        """Evaluate weighted self-collision contractions for a supplied kernel."""
        kernel = np.asarray(kernel)
        if kernel.ndim < 2 or kernel.shape[-2:] != (self.size, self.size):
            raise ValueError("Kernel final two axes must match the quadrature sample count")
        return np.einsum(
            "i,...ij,j->...", self.weighted_values, kernel, self.weighted_values,
            optimize=True,
        )

    def moments(self, moment_names, reference_velocity=0.0):
        moment_names = _validate_moment_names(moment_names)
        if reference_velocity is None and set(moment_names).intersection((
            "axial_second_centered", "total_random_energy", "axial_energy_flux"
        )):
            density = self.integrate()
            if density == 0.0 or not np.isfinite(density):
                raise ValueError("Cannot derive reference velocity from zero or nonfinite density")
            reference_velocity = self.integrate(lambda r, x: x) / density
        elif reference_velocity is None:
            reference_velocity = 0.0
        result = {}
        for name in moment_names:
            if name == "density":
                coefficient = 1.0
            elif name == "axial_flux":
                coefficient = self.axial_velocity
            elif name == "radial_second":
                coefficient = self.radial_velocity**2
            elif name == "axial_second":
                coefficient = self.axial_velocity**2
            elif name == "axial_second_centered":
                coefficient = (self.axial_velocity - reference_velocity)**2
            elif name == "total_random_energy":
                coefficient = self.radial_velocity**2 + (self.axial_velocity - reference_velocity)**2
            elif name == "axial_energy_flux":
                delta = self.axial_velocity - reference_velocity
                coefficient = (self.radial_velocity**2 + delta**2) * delta
            else:
                coefficient = np.hypot(self.radial_velocity, self.axial_velocity)
            result[name] = self.integrate(coefficient)
        return result


def factorized_hybrid_product(first, second):
    """Return the pointwise product of two factors on identical hybrid geometry.

    Inputs may be ``HybridQuadratureRepresentation`` instances or objects that
    provide ``quadrature_representation()``. Passing an existing representation
    avoids repeating its PCHIP reconstruction, so a background factor can be
    reused across generation-dependent products.
    """
    representations = []
    for factor in (first, second):
        if isinstance(factor, HybridQuadratureRepresentation):
            representation = factor
        else:
            make_representation = getattr(factor, "quadrature_representation", None)
            if not callable(make_representation):
                raise TypeError(
                    "Factors must be hybrid quadrature representations or "
                    "provide quadrature_representation()"
                )
            representation = make_representation()
            if not isinstance(representation, HybridQuadratureRepresentation):
                raise TypeError("quadrature_representation() returned an unsupported type")
        representations.append(representation)

    left, right = representations
    geometry_matches = all(
        left_values is right_values or np.array_equal(left_values, right_values)
        for left_values, right_values in zip(
            (left.radial_velocity, left.axial_velocity, left.weights),
            (right.radial_velocity, right.axial_velocity, right.weights),
        )
    )
    if not geometry_matches:
        raise ValueError("Factor representations must have identical hybrid quadrature geometry")

    product_values = left.values * right.values
    return HybridQuadratureRepresentation(
        left.radial_velocity,
        left.axial_velocity,
        left.weights,
        product_values,
        shared_geometry=True,
        _copy_values=False,
    )


class PCHIPDistribution:
    """Accepted limited-face PCHIP reconstruction and moment integrator."""

    def __init__(
        self,
        distribution,
        vr,
        vx,
        vdiff,
        quadrature_order=PCHIP_QUADRATURE_ORDER,
    ):
        self.f = np.asarray(distribution)
        self.reconstruction_count = 1
        self.vr = np.asarray(vr)
        self.vx = np.asarray(vx)
        self.vdiff = vdiff
        self.quadrature_order = quadrature_order
        self.r1 = float(vr[0])
        self.rface = float(vdiff.vr_right_bound[-1])
        self.xleft = float(vdiff.vx_left_bound[0])
        self.xright = float(vdiff.vx_right_bound[-1])

        grid_data = _get_pchip_grid_data(
            vr, vx, vdiff, quadrature_order
        )
        self.grid_data = grid_data
        self.r1 = grid_data.r1
        self.rface = grid_data.rface
        self.xleft = grid_data.xleft
        self.xright = grid_data.xright

        if self.f.shape != (vr.size, vx.size):
            raise ValueError("Distribution shape must match the radial and axial velocity grids")

        self._build_axial_spline()

    def _build_axial_spline(self):
        original = PchipInterpolator(self.vx, self.f, axis=1, extrapolate=False)
        dydx = np.asarray(original.derivative(1)(self.vx))

        hl = self.vx[0]-self.xleft
        hr = self.xright-self.vx[-1]
        left = _limited_derivative(dydx[:, 0], self.f[:, 0], hl)
        right = _limited_derivative(-dydx[:, -1], self.f[:, -1], hr)
        dydx[:, 0] = left
        dydx[:, -1] = -right
        self.axial_dydx = dydx
        self.axial_spline = CubicHermiteSpline(
            self.vx, self.f, dydx, axis=1, extrapolate=False
        )

    def _prepare_x_grid(self, left, right):
        left = max(left, self.xleft)
        right = min(right, self.xright)
        (
            self.x_points,
            self.x_weights,
            self.xx,
            self.x_points_squared,
            self.x_points_cubed,
            self.x_measure,
            self.interior_weight,
            self.outer_weight,
            self.origin_weight,
            self.interior_axial_weight,
            self.outer_axial_weight,
            self.interior_axial_second_weight,
            self.outer_axial_second_weight,
            self.interior_radial_second_weight,
            self.outer_radial_second_weight,
            self.interior_speed_weight,
            self.outer_speed_weight,
            self.origin_speed_weight,
        ) = self.grid_data.x_grid(left, right)

    def _axial_values(self, x_points):
        x_points = np.asarray(x_points)
        values = np.empty((self.f.shape[0], x_points.size), dtype=float)
        inside = (x_points >= self.vx[0]) & (x_points <= self.vx[-1])
        values[:, inside] = self.axial_spline(x_points[inside])
        left = x_points < self.vx[0]
        right = x_points > self.vx[-1]
        hl = self.vx[0]-self.xleft
        hr = self.xright-self.vx[-1]
        if np.any(left):
            s = x_points[left][None, :]-self.xleft
            values[:, left] = (
                self.f[:, 0, None]
                + self.axial_dydx[:, 0, None]/(2*hl)*(s*s-hl*hl)
            )
        if np.any(right):
            s = self.xright-x_points[right][None, :]
            values[:, right] = (
                self.f[:, -1, None]
                + (-self.axial_dydx[:, -1, None])/(2*hr)*(s*s-hr*hr)
            )
        return values

    def _build_radial_reconstruction(self, axial_values):
        original = PchipInterpolator(
            self.vr, axial_values, axis=0, extrapolate=False
        )
        dydx = np.asarray(original.derivative(1)(self.vr))
        original_dydx = dydx.copy()
        origin_limited = _limited_derivative(dydx[0], axial_values[0], self.r1)
        outer_limited = _limited_derivative(
            -dydx[-1], axial_values[-1], self.rface-self.vr[-1]
        )
        dydx[0] = origin_limited
        dydx[-1] = -outer_limited
        spline = CubicHermiteSpline(
            self.vr, axial_values, dydx, axis=0, extrapolate=False
        )
        return spline, origin_limited, outer_limited, original_dydx

    def _setup_radial(self):
        axial_values = self._axial_values(self.x_points)
        radial_spline, origin_limited, outer_limited, original_dydx = (
            self._build_radial_reconstruction(axial_values)
        )
        self.radial_spline = radial_spline

        origin_F = axial_values[0]
        origin_D = origin_limited
        origin_c = origin_D/(2*self.r1)
        origin_a = origin_F-origin_c*self.r1**2

        outer_h = self.rface-self.vr[-1]
        outer_F = axial_values[-1]
        outer_D = outer_limited
        outer_c = outer_D/(2*outer_h)
        outer_a = outer_F-outer_D*outer_h/2+outer_D/(2*outer_h)*self.rface**2
        outer_b = -outer_D*self.rface/outer_h

        self.origin_coeff = (origin_a, origin_c)
        self.outer_coeff = (outer_a, outer_b, outer_c)
        self.origin_positive = bool(np.min(origin_a) >= 0.0)
        outer_boundary = outer_F-outer_c*outer_h**2
        self.outer_positive = bool(np.min(outer_boundary) >= 0.0)
        self.boundary_positive = self.origin_positive and self.outer_positive
        self.unconstrained_origin = origin_F-original_dydx[0]*self.r1/2

    def reconstruct_axial(self, x):
        if x < self.vx[0]:
            hl = self.vx[0]-self.xleft
            s = x-self.xleft
            F = self.f[:, 0]
            D = self.axial_dydx[:, 0]
            return F+D/(2*hl)*(s*s-hl*hl)
        if x > self.vx[-1]:
            hr = self.xright-self.vx[-1]
            s = self.xright-x
            F = self.f[:, -1]
            D = -self.axial_dydx[:, -1]
            return F+D/(2*hr)*(s*s-hr*hr)
        return np.asarray(self.axial_spline(x), dtype=float)

    def evaluate(self, radial_velocity, axial_velocity):
        """Evaluate paired, broadcastable radial/axial destination coordinates."""
        radial, axial = np.broadcast_arrays(
            np.asarray(radial_velocity, dtype=float),
            np.asarray(axial_velocity, dtype=float),
        )
        shape = radial.shape
        radial = radial.reshape(-1)
        axial = axial.reshape(-1)
        axial_values = self._axial_values(axial)
        spline, origin_d, outer_d, _ = self._build_radial_reconstruction(axial_values)
        result = np.empty(axial.size, dtype=float)

        origin = radial < self.r1
        interior = (radial >= self.r1) & (radial <= self.vr[-1])
        outer = radial > self.vr[-1]
        if np.any(origin):
            h = self.r1
            c = origin_d[origin] / (2 * h)
            result[origin] = axial_values[0, origin] - c*h*h + c*radial[origin]**2
        if np.any(interior):
            positions = np.flatnonzero(interior)
            selected_r = radial[interior]
            intervals = np.clip(
                np.searchsorted(self.vr, selected_r, side="right") - 1,
                0,
                self.vr.size - 2,
            )
            delta = selected_r - self.vr[intervals]
            if isinstance(spline, _TransposedHybridSpline):
                result[interior] = spline.spline.evaluate_pairs(selected_r, positions)
            else:
                coefficients = spline.c[:, intervals, positions]
                result[interior] = (
                    ((coefficients[0] * delta + coefficients[1]) * delta
                     + coefficients[2]) * delta + coefficients[3]
                )
        if np.any(outer):
            h = self.rface - self.vr[-1]
            s = self.rface-radial[outer]
            result[outer] = axial_values[-1, outer] + outer_d[outer]/(2*h)*(s*s-h*h)
        return result.reshape(shape)

    def reconstruct(self, r, x):
        axial = self.reconstruct_axial(x)
        axial_values = axial[:, None]
        spline, origin_d, outer_d, _ = self._build_radial_reconstruction(axial_values)
        if r < self.r1:
            h = self.r1
            c = origin_d[0] / (2*h)
            return float(axial[0] - c*h*h + c*r*r)
        if r > self.vr[-1]:
            h = self.rface-self.vr[-1]
            s = self.rface-r
            return float(axial[-1] + outer_d[0] / (2*h) * (s*s-h*h))
        return float(np.asarray(spline(r)).reshape(-1)[0])

    def quadrature_representation(self, axial_left=None, axial_right=None):
        """Snapshot this reconstruction at its existing hybrid quadrature points."""
        left = self.xleft if axial_left is None else max(axial_left, self.xleft)
        right = self.xright if axial_right is None else min(axial_right, self.xright)
        if right < left:
            raise ValueError("Partial axial domain has no positive face overlap")
        self._prepare_x_grid(left, right)
        self._setup_radial()

        origin_a, origin_c = self.origin_coeff
        origin_values = (
            origin_a[None, :]
            + origin_c[None, :] * self.grid_data.origin_r[:, None]**2
        )
        interior_values = self.radial_spline(self.grid_data.r_interior)
        outer_a, outer_b, outer_c = self.outer_coeff
        outer_values = (
            outer_a[None, :]
            + self.grid_data.r_outer[:, None] * outer_b[None, :]
            + self.grid_data.r_outer[:, None]**2 * outer_c[None, :]
        )

        radial, axial, weights = self.grid_data.flattened_geometry(left, right)
        values = np.concatenate((
            origin_values.reshape(-1),
            interior_values.reshape(-1),
            outer_values.reshape(-1),
        ))
        return HybridQuadratureRepresentation(
            radial, axial, weights, values, shared_geometry=True,
        )

    def moments(self, moment_names=("density", "axial_flux", "radial_second", "axial_second"),
                axial_left=None, axial_right=None, reference_velocity=0.0):
        moment_names = _validate_moment_names(moment_names)
        left = self.xleft if axial_left is None else max(axial_left, self.xleft)
        right = self.xright if axial_right is None else min(axial_right, self.xright)
        if right < left:
            raise ValueError("Partial axial domain has no positive face overlap")

        self._prepare_x_grid(left, right)
        self._setup_radial()

        requested = set(moment_names)
        derive_reference = (
            reference_velocity is None
            and bool(requested.intersection((
                "axial_second_centered",
                "total_random_energy",
                "axial_energy_flux",
            )))
        )
        interior_values = None
        outer_values = None
        if derive_reference:
            a, c = self.origin_coeff
            origin_particle = a*self.r1**2/2+c*self.r1**4/4
            origin_density = float(np.sum(self.x_measure*origin_particle))
            origin_flux = float(np.sum(self.x_measure*self.x_points*origin_particle))

            rr = self.grid_data.r_interior[:, None]
            interior_values = self.radial_spline(self.grid_data.r_interior)
            interior_density = float(np.sum(self.interior_weight*interior_values))
            interior_flux = float(np.sum(self.interior_axial_weight*interior_values))

            ra = self.grid_data.r_outer[:, None]
            outer_a, outer_b, outer_c = self.outer_coeff
            outer_values = outer_a[None, :] + ra*outer_b[None, :] + ra**2*outer_c[None, :]
            outer_density = float(np.sum(self.outer_weight*outer_values))
            outer_flux = float(np.sum(self.outer_axial_weight*outer_values))

            density = origin_density+interior_density+outer_density
            flux = origin_flux+interior_flux+outer_flux
            if not np.isfinite(density) or density == 0.0:
                raise ValueError("Cannot derive PCHIP reference velocity from zero or nonfinite density")
            reference_velocity = flux/density
            self.derived_reference_velocity = float(reference_velocity)
        elif reference_velocity is None:
            reference_velocity = 0.0

        result = {name: 0.0 for name in requested}
        a, c = self.origin_coeff
        particle = self.x_measure * (a*self.r1**2/2+c*self.r1**4/4)
        radial_particle = self.x_measure * (a*self.r1**4/4+c*self.r1**6/6)
        dx = self.x_points-reference_velocity
        if "speed" in requested:
            origin_values = (
                a[None, :] + c[None, :]*self.grid_data.origin_r[:, None]**2
            )
            result["speed"] = float(np.sum(self.origin_speed_weight*origin_values))
        if "density" in requested:
            result["density"] = float(np.sum(particle))
        if "axial_flux" in requested:
            result["axial_flux"] = float(np.sum(particle*self.x_points))
        if "axial_second" in requested:
            result["axial_second"] = float(np.sum(particle*self.x_points_squared))
        if "radial_second" in requested:
            result["radial_second"] = float(np.sum(radial_particle))
        if "axial_second_centered" in requested:
            result["axial_second_centered"] = float(np.sum(particle*dx**2))
        if "total_random_energy" in requested:
            result["total_random_energy"] = float(np.sum(radial_particle+particle*dx**2))
        if "axial_energy_flux" in requested:
            result["axial_energy_flux"] = float(np.sum(
                radial_particle*dx+particle*dx**3
            ))

        rr = self.grid_data.r_interior
        rr_column = rr[:, None]
        values = (
            interior_values
            if interior_values is not None
            else self.radial_spline(rr)
        )
        weight = self.interior_weight

        if "speed" in requested:
            result["speed"] += float(np.sum(self.interior_speed_weight*values))
        if "density" in requested:
            result["density"] += float(np.sum(weight*values))
        if "axial_flux" in requested:
            result["axial_flux"] += float(np.sum(self.interior_axial_weight*values))
        if "axial_second" in requested:
            result["axial_second"] += float(np.sum(self.interior_axial_second_weight*values))
        if "radial_second" in requested:
            result["radial_second"] += float(np.sum(self.interior_radial_second_weight*values))
        dx = self.xx-reference_velocity
        if "axial_second_centered" in requested:
            result["axial_second_centered"] += float(np.sum(weight*values*dx**2))
        if "total_random_energy" in requested:
            result["total_random_energy"] += float(
                np.sum(weight*values*(rr_column**2+dx**2))
            )
        if "axial_energy_flux" in requested:
            result["axial_energy_flux"] += float(np.sum(weight*values*(rr_column**2+dx**2)*dx))

        ra_nodes = self.grid_data.r_outer
        ra = ra_nodes[:, None]
        outer_a, outer_b, outer_c = self.outer_coeff
        values = (
            outer_values
            if outer_values is not None
            else outer_a[None, :] + ra*outer_b[None, :] + ra**2*outer_c[None, :]
        )
        weight = self.outer_weight

        if "speed" in requested:
            result["speed"] += float(np.sum(self.outer_speed_weight*values))
        if "density" in requested:
            result["density"] += float(np.sum(weight*values))
        if "axial_flux" in requested:
            result["axial_flux"] += float(np.sum(self.outer_axial_weight*values))
        if "axial_second" in requested:
            result["axial_second"] += float(np.sum(self.outer_axial_second_weight*values))
        if "radial_second" in requested:
            result["radial_second"] += float(np.sum(self.outer_radial_second_weight*values))
        dx = self.xx-reference_velocity
        if "axial_second_centered" in requested:
            result["axial_second_centered"] += float(np.sum(weight*values*dx**2))
        if "total_random_energy" in requested:
            result["total_random_energy"] += float(np.sum(weight*values*(ra**2+dx**2)))
        if "axial_energy_flux" in requested:
            result["axial_energy_flux"] += float(np.sum(weight*values*(ra**2+dx**2)*dx))

        return {name: float(result[name]) for name in moment_names}



class HybridPCHIPDistribution(PCHIPDistribution):
    """Hybrid axial and radial reconstruction with existing domain treatment."""

    def _build_radial_reconstruction(self, axial_values):
        hybrid = _HybridAxialSpline(self.vr, axial_values.T)
        endpoint_derivatives = np.asarray(
            hybrid(self.vr[[0, -1]], nu=1), dtype=float
        ).T
        original_left = endpoint_derivatives[0].copy()
        origin_limited = _limited_derivative(
            endpoint_derivatives[0], axial_values[0], self.r1
        )
        outer_limited = _limited_derivative(
            -endpoint_derivatives[1], axial_values[-1], self.rface-self.vr[-1]
        )
        hybrid.set_endpoint_derivatives(
            origin_limited, -outer_limited,
            base_left=endpoint_derivatives[0], base_right=endpoint_derivatives[1],
        )
        return _TransposedHybridSpline(hybrid), origin_limited, outer_limited, original_left

    def _build_axial_spline(self):
        original = _HybridAxialSpline(self.vx, self.f)
        endpoint_derivatives = np.asarray(
            original(self.vx[[0, -1]], nu=1), dtype=float
        )
        hl = self.vx[0]-self.xleft
        hr = self.xright-self.vx[-1]
        left = _limited_derivative(endpoint_derivatives[:, 0], self.f[:, 0], hl)
        right = _limited_derivative(-endpoint_derivatives[:, 1], self.f[:, -1], hr)
        original.set_endpoint_derivatives(
            left, -right,
            base_left=endpoint_derivatives[:, 0],
            base_right=endpoint_derivatives[:, 1],
        )
        self.axial_dydx = np.column_stack((left, -right))
        self.axial_spline = original


def integrate_distribution_moments(
    distribution,
    vr,
    vx,
    moment_names,
    *,
    vdiff=None,
    method="center",
    reference_velocity=0.0,
    axial_indices=None,
    axial_limits=None,
    dvr_vol=None,
    dvx=None,
):
    """Integrate named raw moments (including speed magnitude) from one distribution.

    This is the production method-neutral boundary. ``method="center"`` uses
    fixed cell-weight sums; ``method="pchip"`` uses the hybrid ordinary/log
    PCHIP reconstruction once and integrates requested moments from that same
    reconstruction.
    ``axial_indices`` selects velocity cells; for PCHIP, their contiguous face
    interval is integrated. ``axial_limits`` specifies continuous physical
    limits for PCHIP and cannot be combined with a cell selection.
    PCHIP is available only through explicit interface selection. Collision
        coefficient-weighted solver terms continue using
        ``integrate_center_distribution`` directly; particle-conservation diagnostics
        integrate their accumulated gain and loss distributions through this interface.
    """
    if method not in ("center", "pchip"):
        raise ValueError(f"Unsupported distribution integration method: {method}")
    moment_names = _validate_moment_names(moment_names)

    vr = np.asarray(vr)
    vx = np.asarray(vx)
    distribution = np.asarray(distribution)
    if distribution.shape != (vr.size, vx.size):
        raise ValueError(
            "Distribution shape must match the radial and axial velocity grids"
        )
    if axial_indices is not None and axial_limits is not None:
        raise ValueError("Use either axial_indices or axial_limits, not both")
    needs_derived_reference = (
        reference_velocity is None
        and bool(set(moment_names).intersection((
            "axial_second_centered", "total_random_energy", "axial_energy_flux"
        )))
    )

    if method == "center":
        if dvr_vol is None and vdiff is None:
            raise ValueError("Center integration requires dvr_vol or vdiff")
        if dvx is None and vdiff is None:
            raise ValueError("Center integration requires dvx or vdiff")
        if axial_limits is not None:
            raise ValueError(
                "axial_limits are continuous PCHIP limits; center integration requires axial_indices"
            )
        if not np.any(distribution) and not needs_derived_reference:
            return {name: 0.0 for name in moment_names}

    if method == "pchip":
        if vdiff is None:
            raise ValueError("PCHIP integration requires vdiff velocity-cell boundaries")

        if axial_limits is not None:
            limits = np.asarray(axial_limits, dtype=float)
            if limits.shape != (2,):
                raise ValueError("axial_limits must contain (left,right)")
            axial_left = float(limits[0])
            axial_right = float(limits[1])
            if not np.isfinite(axial_left) or not np.isfinite(axial_right):
                raise ValueError("axial_limits must be finite")
            if axial_right < axial_left:
                raise ValueError("axial_limits right boundary must be >= left boundary")
            if (
                axial_left < vdiff.vx_left_bound[0]
                or axial_right > vdiff.vx_right_bound[-1]
            ):
                raise ValueError("axial_limits must lie within the velocity-grid faces")
        elif axial_indices is None:
            axial_left = float(vdiff.vx_left_bound[0])
            axial_right = float(vdiff.vx_right_bound[-1])
        else:
            indices = _normalize_axial_cell_indices(axial_indices, vx.size)
            if indices.size == 0:
                raise ValueError("Partial axial domain is empty")
            if indices.size == vx.size and np.array_equal(indices, np.arange(vx.size)):
                axial_left = float(vdiff.vx_left_bound[0])
                axial_right = float(vdiff.vx_right_bound[-1])
            else:
                if not np.array_equal(indices, np.arange(indices[0], indices[-1]+1)):
                    raise ValueError("Noncontiguous axial index domains are ambiguous")
                axial_left = float(vdiff.vx_left_bound[indices[0]])
                axial_right = float(vdiff.vx_right_bound[indices[-1]])

        if not np.any(distribution) and not needs_derived_reference:
            return {name: 0.0 for name in moment_names}
        backend = HybridPCHIPDistribution(distribution, vr, vx, vdiff)
        return backend.moments(
            moment_names,
            axial_left=axial_left,
            axial_right=axial_right,
            reference_velocity=reference_velocity,
        )

    indices = (
        np.arange(vx.size, dtype=np.intp)
        if axial_indices is None
        else _normalize_axial_cell_indices(axial_indices, vx.size)
    )
    full_domain = indices.size == vx.size and np.array_equal(
        indices, np.arange(vx.size),
    )
    if full_domain:
        vx_domain = vx
        dvx_domain = np.asarray(dvx if dvx is not None else vdiff.dvx)
        distribution_domain = distribution
    else:
        vx_domain = vx[indices]
        dvx_domain = np.asarray(dvx if dvx is not None else vdiff.dvx)[indices]
        distribution_domain = distribution[:, indices]
    if dvr_vol is None:
        dvr_vol = vdiff.dvr_vol
    radial_weights = np.asarray(dvr_vol)
    vr_domain = vr

    if reference_velocity is None:
        derive_names = {
            "axial_second_centered",
            "total_random_energy",
            "axial_energy_flux",
        }
        if derive_names.intersection(moment_names):
            density = integrate_center_distribution(
                distribution_domain, radial_weights, dvx_domain
            )
            flux = integrate_center_distribution(
                distribution_domain, radial_weights, vx_domain*dvx_domain
            )
            if not np.isfinite(density):
                raise ValueError("Cannot derive reference velocity from nonfinite density")
            if density == 0.0:
                raise ValueError("Cannot derive reference velocity from zero density")
            reference_velocity = float(flux/density)

    moments = {}
    for name in moment_names:
        if name == "density":
            moments[name] = integrate_center_distribution(
                distribution_domain, radial_weights, dvx_domain
            )
        elif name == "axial_flux":
            moments[name] = integrate_center_distribution(
                distribution_domain, radial_weights, vx_domain * dvx_domain
            )
        elif name == "radial_second":
            moments[name] = integrate_center_distribution(
                distribution_domain, radial_weights * vr_domain**2, dvx_domain
            )
        elif name == "axial_second":
            moments[name] = integrate_center_distribution(
                distribution_domain, radial_weights, vx_domain**2 * dvx_domain
            )
        elif name == "axial_second_centered":
            moments[name] = integrate_center_distribution(
                distribution_domain,
                radial_weights,
                (vx_domain - reference_velocity) ** 2 * dvx_domain,
            )
        elif name == "total_random_energy":
            moments[name] = integrate_center_distribution(
                (
                    vr_domain[:, None] ** 2
                    + (vx_domain[None, :] - reference_velocity) ** 2
                )
                * distribution_domain,
                radial_weights,
                dvx_domain,
            )
        elif name == "axial_energy_flux":
            moments[name] = integrate_center_distribution(
                (
                    vr_domain[:, None] ** 2
                    + (vx_domain[None, :] - reference_velocity) ** 2
                )
                * distribution_domain,
                radial_weights,
                (vx_domain - reference_velocity) * dvx_domain,
            )
        elif name == "speed":
            moments[name] = integrate_center_distribution(
                np.sqrt(vr_domain[:, None]**2+vx_domain[None, :]**2)
                * distribution_domain, radial_weights, dvx_domain,
            )
    return moments


def relative_particle_conservation_error(
    gain, loss, vr, vx, *, vdiff, method="center",
):
    """Return the normalized particle imbalance of accumulated collision terms."""
    gain_density = integrate_distribution_moments(
        gain, vr, vx, ("density",), vdiff=vdiff, method=method,
    )["density"]
    loss_density = integrate_distribution_moments(
        loss, vr, vx, ("density",), vdiff=vdiff, method=method,
    )["density"]
    scale = max(abs(gain_density), abs(loss_density))
    if scale == 0.0:
        return 0.0
    return abs(gain_density - loss_density) / scale


class _BoundaryHalfSpaceDifferentials:
    """Velocity-face view clipped at the physical axial boundary."""

    def __init__(self, vdiff, indices, positive):
        self.vr_left_bound = vdiff.vr_left_bound
        self.vr_right_bound = vdiff.vr_right_bound
        self.vx_left_bound = np.asarray(vdiff.vx_left_bound)[indices].copy()
        self.vx_right_bound = np.asarray(vdiff.vx_right_bound)[indices].copy()
        if positive:
            self.vx_left_bound[0] = 0.0
        else:
            self.vx_right_bound[-1] = 0.0


def integrate_boundary_distribution_moments(
    incoming_distribution,
    returning_distribution,
    vr,
    vx,
    moment_names,
    *,
    vdiff,
    incoming_full_distribution=None,
    return_components=False,
):
    """Integrate independent incoming and returning PCHIP populations at a wall.

    The returning reconstruction uses only negative-axial-velocity samples and
    terminates at the physical endpoint ``vx=0``. A supplied incoming parent
    distribution is integrated with the same full-grid, positive-half-space
    representation used by incoming-boundary normalization.
    """
    moment_names = _validate_moment_names(moment_names)
    vr = np.asarray(vr)
    vx = np.asarray(vx)
    incoming_distribution = np.asarray(incoming_distribution)
    returning_distribution = np.asarray(returning_distribution)
    expected_shape = (vr.size, vx.size)
    if incoming_distribution.shape != expected_shape or returning_distribution.shape != expected_shape:
        raise ValueError("Boundary populations must match the velocity-grid shape")
    if vdiff is None:
        raise ValueError("Boundary PCHIP integration requires vdiff")

    positive = np.flatnonzero(vx > 0.0)
    negative = np.flatnonzero(vx < 0.0)

    def integrate_side(population, indices, is_positive, full_parent=None, names=None, reference=0.0):
        names = moment_names if names is None else names
        if full_parent is not None:
            return integrate_distribution_moments(
                full_parent, vr, vx, names, vdiff=vdiff, method="pchip",
                axial_limits=(0.0, float(vdiff.vx_right_bound[-1])),
                reference_velocity=reference,
            )
        if indices.size == 0:
            return {name: 0.0 for name in names}
        side_vdiff = _BoundaryHalfSpaceDifferentials(vdiff, indices, is_positive)
        return integrate_distribution_moments(
            population[:, indices], vr, vx[indices], names,
            vdiff=side_vdiff, method="pchip", reference_velocity=reference,
        )

    incoming_parent = None
    if incoming_full_distribution is not None:
        incoming_parent = np.asarray(incoming_full_distribution)
        if incoming_parent.shape != expected_shape:
            raise ValueError("Full incoming parent must match the velocity-grid shape")
    density_flux_names = ("density", "axial_flux")
    incoming_base = integrate_side(
        incoming_distribution, positive, True, incoming_parent, density_flux_names,
    )
    returning_base = integrate_side(
        returning_distribution, negative, False, None, density_flux_names,
    )
    total_density = incoming_base["density"] + returning_base["density"]
    reference = (
        (incoming_base["axial_flux"] + returning_base["axial_flux"]) / total_density
        if total_density != 0.0 else 0.0
    )
    incoming_components = dict(incoming_base)
    returning_components = dict(returning_base)
    base = {
        "density": total_density,
        "axial_flux": incoming_base["axial_flux"] + returning_base["axial_flux"],
    }
    remaining = tuple(name for name in moment_names if name not in base)
    if remaining:
        incoming_extra = integrate_side(
            incoming_distribution, positive, True, incoming_parent, remaining, reference,
        )
        returning_extra = integrate_side(
            returning_distribution, negative, False, None, remaining, reference,
        )
        incoming_components.update(incoming_extra)
        returning_components.update(returning_extra)
        base.update({name: incoming_extra[name] + returning_extra[name] for name in remaining})
    total = {name: base[name] for name in moment_names}
    if return_components:
        return {
            "incoming": {name: incoming_components[name] for name in moment_names},
            "returning": {name: returning_components[name] for name in moment_names},
            "total": total,
        }
    return total


def integrate_half_space_flux(
    distribution, vr, vx, *, positive, vdiff=None, method="center",
    dvr_vol=None, dvx=None,
):
    """Integrate signed axial flux on one side of zero consistently."""
    method = validate_distribution_integration_method(method)
    vx = np.asarray(vx)
    if method == "center":
        indices = vx > 0.0 if positive else vx < 0.0
        return integrate_distribution_moments(
            distribution, vr, vx, ("axial_flux",), axial_indices=indices,
            dvr_vol=dvr_vol, dvx=dvx, vdiff=vdiff, method=method,
        )["axial_flux"]

    if vdiff is None:
        raise ValueError("PCHIP half-space integration requires vdiff")
    left = float(vdiff.vx_left_bound[0])
    right = float(vdiff.vx_right_bound[-1])
    limits = (max(0.0, left), right) if positive else (left, min(0.0, right))
    if limits[1] <= limits[0]:
        return 0.0
    return integrate_distribution_moments(
        distribution, vr, vx, ("axial_flux",), axial_limits=limits,
        vdiff=vdiff, method=method,
    )["axial_flux"]
