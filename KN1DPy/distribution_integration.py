import numpy as np
from scipy.interpolate import PchipInterpolator, CubicHermiteSpline


def integrate_center_distribution(distribution, radial_weights, axial_weights):
    """Return a raw center-quadrature integral of one 2-D velocity slice.

    The caller supplies fixed center-quadrature weights, including any moment weight
    or partial-domain selection. Normalization and physical units stay outside.
    """
    return np.sum(radial_weights * (distribution @ axial_weights))


SUPPORTED_MOMENTS = (
    "density",
    "axial_flux",
    "radial_second",
    "axial_second",
    "axial_second_centered",
    "total_random_energy",
    "axial_energy_flux",
)

PCHIP_QUADRATURE_ORDER = 4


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
        scale = float(target_flux/physical_flux)
        normalized = np.asarray(distribution, dtype=float)*scale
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
    scale = float(target_flux/physical_flux)
    normalized = np.asarray(source, dtype=float)*scale
    normalized[:, np.asarray(vx) <= 0] = 0.0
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
        self.domain_cache = {}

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
            clipped_lo = max(float(lo), left)
            clipped_hi = min(float(hi), right)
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
        grid = (
            x_points,
            x_weights,
            x_points[None, :],
            x_points**2,
            x_points**3,
        )
        self.domain_cache[key] = grid
        return grid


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

    def _setup_radial(self):
        axial_values = self._axial_values(self.x_points)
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
        self.radial_spline = CubicHermiteSpline(
            self.vr, axial_values, dydx, axis=0, extrapolate=False
        )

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

    def reconstruct(self, r, x):
        axial = self.reconstruct_axial(x)
        if r < self.r1:
            original = PchipInterpolator(
                self.vr, axial[:, None], axis=0, extrapolate=False
            )
            derivative = float(original.derivative(1)(self.r1)[0])
            d = _limited_derivative(
                derivative, axial[0], self.r1
            )
            c = d/(2*self.r1)
            a = axial[0]-c*self.r1**2
            return float(a+c*r*r)
        if r > self.vr[-1]:
            h = self.rface-self.vr[-1]
            original = PchipInterpolator(
                self.vr, axial[:, None], axis=0, extrapolate=False
            )
            derivative = -float(original.derivative(1)(self.vr[-1])[0])
            d = _limited_derivative(derivative, axial[-1], h)
            s = self.rface-r
            return float(axial[-1]+d/(2*h)*(s*s-h*h))
        original = PchipInterpolator(
            self.vr, axial[:, None], axis=0, extrapolate=False
        )
        dydx = np.asarray(original.derivative(1)(self.vr)).reshape(-1)
        d0 = _limited_derivative(dydx[0], axial[0], self.r1)
        dout = _limited_derivative(
            -dydx[-1], axial[-1], self.rface-self.vr[-1]
        )
        dydx[0] = d0
        dydx[-1] = -dout
        return float(CubicHermiteSpline(
            self.vr, axial, dydx, extrapolate=False
        )(r))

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
            origin_density = float(np.sum(
                2*np.pi*self.x_weights
                * (a*self.r1**2/2+c*self.r1**4/4)
            ))
            origin_flux = float(np.sum(
                2*np.pi*self.x_weights*self.x_points
                * (a*self.r1**2/2+c*self.r1**4/4)
            ))

            rr = self.grid_data.r_interior[:, None]
            wr = self.grid_data.r_interior_weights[:, None]
            wx = self.x_weights[None, :]
            interior_values = self.radial_spline(self.grid_data.r_interior)
            weight = 2*np.pi*rr*wr*wx
            interior_density = float(np.sum(weight*interior_values))
            interior_flux = float(np.sum(weight*interior_values*self.xx))

            ra = self.grid_data.r_outer[:, None]
            ra_w = self.grid_data.r_outer_weights[:, None]
            outer_a, outer_b, outer_c = self.outer_coeff
            outer_values = outer_a[None, :] + ra*outer_b[None, :] + ra**2*outer_c[None, :]
            outer_weight = 2*np.pi*ra*ra_w*wx
            outer_density = float(np.sum(outer_weight*outer_values))
            outer_flux = float(np.sum(outer_weight*outer_values*self.xx))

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
        particle = (
            2*np.pi*self.x_weights
            * (a*self.r1**2/2+c*self.r1**4/4)
        )
        radial_particle = (
            2*np.pi*self.x_weights
            * (a*self.r1**4/4+c*self.r1**6/6)
        )
        dx = self.x_points-reference_velocity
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
        wr = self.grid_data.r_interior_weights
        rr_column = rr[:, None]
        wx = self.x_weights[None, :]
        values = (
            interior_values
            if interior_values is not None
            else self.radial_spline(rr)
        )
        weight = 2*np.pi*rr_column*wr[:, None]*wx

        if "density" in requested:
            result["density"] += float(np.sum(weight*values))
        if "axial_flux" in requested:
            result["axial_flux"] += float(np.sum(weight*values*self.xx))
        if "axial_second" in requested:
            result["axial_second"] += float(np.sum(weight*values*self.xx**2))
        if "radial_second" in requested:
            result["radial_second"] += float(np.sum(weight*values*rr_column**2))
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
        ra_weights = self.grid_data.r_outer_weights
        ra = ra_nodes[:, None]
        outer_a, outer_b, outer_c = self.outer_coeff
        values = (
            outer_values
            if outer_values is not None
            else outer_a[None, :] + ra*outer_b[None, :] + ra**2*outer_c[None, :]
        )
        weight = 2*np.pi*ra*ra_weights[:, None]*wx

        if "density" in requested:
            result["density"] += float(np.sum(weight*values))
        if "axial_flux" in requested:
            result["axial_flux"] += float(np.sum(weight*values*self.xx))
        if "axial_second" in requested:
            result["axial_second"] += float(np.sum(weight*values*self.xx**2))
        if "radial_second" in requested:
            result["radial_second"] += float(np.sum(weight*values*ra**2))
        dx = self.xx-reference_velocity
        if "axial_second_centered" in requested:
            result["axial_second_centered"] += float(np.sum(weight*values*dx**2))
        if "total_random_energy" in requested:
            result["total_random_energy"] += float(np.sum(weight*values*(ra**2+dx**2)))
        if "axial_energy_flux" in requested:
            result["axial_energy_flux"] += float(np.sum(weight*values*(ra**2+dx**2)*dx))

        return {name: float(result[name]) for name in moment_names}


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
    """Integrate named raw moments from one unchanged distribution.

    This is the production method-neutral boundary. ``method="center"`` uses
    fixed cell-weight sums; ``method="pchip"`` reconstructs the original
    distribution once and integrates requested moments from that reconstruction.
    ``axial_indices`` selects velocity cells; for PCHIP, their contiguous face
    interval is integrated. ``axial_limits`` specifies continuous physical
    limits for PCHIP and cannot be combined with a cell selection.
    PCHIP is available only through explicit interface selection. Collision
    coefficient-weighted integrals must continue using
    ``integrate_center_distribution`` directly.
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

    if method == "center":
        if dvr_vol is None and vdiff is None:
            raise ValueError("Center integration requires dvr_vol or vdiff")
        if dvx is None and vdiff is None:
            raise ValueError("Center integration requires dvx or vdiff")
        if axial_limits is not None:
            raise ValueError(
                "axial_limits are continuous PCHIP limits; center integration requires axial_indices"
            )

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

        backend = PCHIPDistribution(distribution, vr, vx, vdiff)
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
    return moments
