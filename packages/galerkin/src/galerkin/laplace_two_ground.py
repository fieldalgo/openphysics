# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Homogeneous 2D Laplace panels between two grounded planes.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

This explicit API does not change the bottom-ground or volume solvers.
Coordinates are metres; capacitance divided by permittivity is dimensionless.
"""
from dataclasses import dataclass
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import cho_factor, cho_solve
from . import _laplace_panels as kernel

_positive, _integer, _relative, _cross = kernel.positive, kernel.integer, kernel.relative, kernel.cross

@dataclass(frozen=True)
class TwoGroundRectangleResult:
    """Immutable snapshots, ordered conductors, bottom ground, top ground.

    current_gram[k] is integral(j_i*j_j ds), in 1/metre, for unit integrated
    signal currents. current_integrals[k,i] is that surface's signed return.
    These homogeneous static factors contain no frequency or material law.
    smooth_interpolation_boxes is 1 when one bounding box met the matrix check;
    otherwise the check was repeated on plane-scaled boxes, and
    single_box_matrix_error keeps the failed one-box value.
    """
    capacitance_per_permittivity: np.ndarray
    current_gram: np.ndarray
    current_integrals: np.ndarray
    panel_count: int
    condition_bound: float
    reciprocity_error: float
    residual_error: float
    current_error: float
    matrix_refinement_error: float
    ground_refinement_error: float
    minimum_scaled_eigenvalue: float
    smooth_interpolation_boxes: int = 1
    single_box_matrix_error: float | None = None

    def __post_init__(self):
        for name in ('capacitance_per_permittivity', 'current_gram', 'current_integrals'):
            value = np.asarray(getattr(self, name), dtype=float)
            frozen = np.frombuffer(value.tobytes(), dtype=float).reshape(value.shape)
            object.__setattr__(self, name, frozen)

def _admit(polygons, width, height, count, side_walls=True, max_aspect=16):
    accepted, unit, w, h = kernel.admit_polygons(polygons, width, height, count, max_aspect=max_aspect)
    points = np.concatenate(accepted)
    lower, upper = (points.min(axis=0), points.max(axis=0))
    if side_walls and min(lower[0], w - upper[0]) < np.max(upper - lower):
        raise ValueError('conductor cluster must be one cluster extent away from side walls')
    return (accepted, unit, w, h)

def _image_bound(low, high, height):
    """Upper bound of |dd| for every horizontal shift in [low, high].

    dd is half the difference of log1p(-2e cos(a)+e^2) and log1p(-2e cos(b)+e^2)
    with e = exp(-pi |shift| / height), so |dd| <= x/(1-x), x = 2e+e^2.
    """
    nearest = 0.0 if low <= 0 <= high else min(abs(low), abs(high))
    e = np.exp(-np.pi * nearest / height)
    x = 2 * e + e * e
    return x / (1 - x) if x < 1 else np.inf

def _add_image(out, bound, term):
    """Add one image term unless it cannot change any entry of ``out``.

    fl(v + t) == v whenever |t| < |v| 2**-54 (below half an ulp of v), so an
    image whose doubled bound is below 2**-54 min|out| is skipped with a
    bit-identical result. Laterally distant images of wide, low rectangles
    are far below that; the image count itself is unchanged.
    """
    if out.size and 2 * bound < 2.0 ** -54 * np.min(np.abs(out)):
        return out
    out += term()
    return out

def _smooth(targets, sources, width, height, images):
    dx = targets[:, None, 0] - sources[None, :, 0]
    yt = targets[:, None, 1]
    ys = sources[None, :, 1]
    out = kernel.dd_minus_half(dx, yt, ys, height / 2)
    t_low, t_high = targets[:, 0].min(), targets[:, 0].max()
    s_low, s_high = sources[:, 0].min(), sources[:, 0].max()
    for n in range(-images, images + 1):
        shift = 2 * n * width
        if n:
            out = _add_image(out, _image_bound(t_low - s_high - shift, t_high - s_low - shift, height),
                             lambda: kernel.dd(dx - shift, yt, ys, height / 2))
        out = _add_image(out, _image_bound(t_low + s_low - shift, t_high + s_high - shift, height),
                         lambda: kernel.dd(targets[:, None, 0] + sources[None, :, 0] - shift, yt, ys, height / 2))
    return out

def _point_green(targets, sources, width, height, images=8):
    targets = np.asarray(targets, dtype=float)
    sources = np.asarray(sources, dtype=float)
    dx = targets[:, None, 0] - sources[None, :, 0]
    dy = targets[:, None, 1] - sources[None, :, 1]
    distance = dx * dx + dy * dy
    if np.any(distance == 0):
        raise ValueError('point Green function is singular at its source')
    half = 0.5 * np.log1p(4 * targets[:, None, 1] * sources[None, :, 1] / distance)
    return half + _smooth(targets, sources, width, height, images)

def _projection(a, b, lower, upper, degree):
    grid, _ = kernel.tensor_basis((a + b) / 2, lower, upper, degree)
    projection = np.zeros((len(a), degree ** 2))
    nodes, weights = leggauss(degree)
    for node, weight in zip(nodes, weights / 2):
        _, values = kernel.tensor_basis(a + (node + 1) / 2 * (b - a), lower, upper, degree)
        projection += weight * values
    return grid, projection

def _direct(a, b, degree):
    """Panel Gauss points and weights of one plane-scaled box: the smooth kernel
    is integrated directly with ``degree`` points per panel instead of being
    interpolated on a degree x degree tensor grid.

    Used when the box has fewer panels than ``degree``, so it has fewer points
    (panels x degree) than the grid (degree squared). The returned pair has
    the shape of ``_projection``'s: points, and the (panels, points) weights.
    """
    nodes, weights = leggauss(degree)
    points = (a[:, None] + ((nodes + 1) / 2)[None, :, None] * (b - a)[:, None]).reshape(-1, 2)
    return points, np.kron(np.eye(len(a)), weights[None] / 2)

def _box(a, b, degree):
    """Points and panel weights of one plane-scaled box: panel Gauss points when
    it has fewer panels than ``degree``, else the interpolation grid."""
    box = np.concatenate((a, b))
    if np.any(box.max(axis=0) <= box.min(axis=0)):
        raise ValueError('plane-scaled interpolation box has zero extent')
    if len(a) < degree:
        return _direct(a, b, degree)
    return _projection(a, b, box.min(axis=0), box.max(axis=0), degree)

def _clusters(a, b, owners, width, height):
    """Panel groups of each conductor no wider than its distance to the nearest
    plane or side wall (kernel.wall_labels with the bottom plane included).

    The smooth kernel holds the plane and side-wall images. Interpolating it over
    one box much wider than a conductor's distance from them converges slowly
    (coupled, layered and broadside striplines, conductors near a side wall).
    """
    return kernel.wall_labels(a, b, owners, width, height, bottom=True)

def _box_pairs(count):
    """Box pairs (i, j) whose smooth block is computed on plane-scaled boxes.

    The smooth kernel is reciprocal (dx changes sign, yt and ys swap), so a
    block (i, j) with j > i + 1 also fills (j, i) by transposition. Diagonal
    blocks and both orders of each neighbouring pair (j = i + 1, the nearest
    boxes in conductor and x order) are computed independently, so the raw
    reciprocity check still compares independently interpolated entries.
    """
    return [(i, j) for i in range(count) for j in range(max(0, i - 1), count)]

def _matrix(a, b, width, height, *, degree, order, images, labels=None):
    points = np.concatenate((a, b))
    lower = points.min(axis=0)
    upper = points.max(axis=0)
    if np.any(upper <= lower) or lower[1] <= 0 or upper[1] >= height or (lower[0] <= 0) or (upper[0] >= width):
        raise ValueError('panels must be strictly inside the two-plane rectangle')
    if labels is None:
        grid, _ = kernel.tensor_basis((a + b) / 2, lower, upper, degree)
        projection = np.zeros((len(a), degree ** 2))
        nodes, weights = leggauss(degree)
        for node, weight in zip(nodes, weights / 2):
            _, values = kernel.tensor_basis(a + (node + 1) / 2 * (b - a), lower, upper, degree)
            projection += weight * values
        result = kernel.half_matrix(a, b, order=order) + projection @ _smooth(grid, grid, width, height, images) @ projection.T
    else:
        groups = [np.flatnonzero(labels == label) for label in np.unique(labels)]
        boxes = [_box(a[group], b[group], degree) for group in groups]
        result = kernel.half_matrix(a, b, order=order)
        for i, j in _box_pairs(len(groups)):
            block = boxes[i][1] @ _smooth(boxes[i][0], boxes[j][0], width, height, images) @ boxes[j][1].T
            result[np.ix_(groups[i], groups[j])] += block
            if j > i + 1:
                result[np.ix_(groups[j], groups[i])] += block.T
    reciprocity = _relative(result, result.T)
    if not np.isfinite(reciprocity) or reciprocity > 1e-10:
        raise ValueError('raw matrix reciprocity failed')
    return ((result + result.T) / 2, reciprocity)

def _solve(polygons, *, width, height, panels_per_edge=32, interpolation_degree=12):
    width = _positive(width, 'width')
    height = _positive(height, 'height')
    count = _integer(panels_per_edge, 'panels_per_edge', 1, 256)
    degree = _integer(interpolation_degree, 'interpolation_degree', 10, 16)
    if degree % 2:
        raise ValueError('even interpolation degree required')
    polygons, unit, w, h = _admit(polygons, width, height, count, side_walls=False, max_aspect=64)
    points = np.concatenate(polygons)
    lower, upper = (points.min(axis=0), points.max(axis=0))
    clear = bool(min(lower[0], w - upper[0]) >= np.max(upper - lower))
    if not clear and kernel.wall_box_count(polygons, w, h, bottom=True) > kernel.WALL_BOXES:
        raise ValueError('conductors are too close to the side walls for wall-scaled interpolation')
    a, b, owners = kernel.panels(polygons, count, 'cubic')
    length = np.linalg.norm(b - a, axis=1)
    if np.any(length <= 128 * np.finfo(float).eps):
        raise ValueError('unresolved graded panel length')
    images = max(8, int(np.ceil(h / w * np.log(100000000000000.0) / np.pi)) + 1)
    clustered = {}
    if clear:
        coarse, _ = _matrix(a, b, w, h, degree=degree - 2, order=6, images=images)
        fine, reciprocity = _matrix(a, b, w, h, degree=degree, order=8, images=images + 2)
        error = _relative(coarse, fine)
    if not clear or not np.isfinite(error) or error > 1e-10:
        # The one-box check failed, or the cluster is nearer a side wall than its
        # extent: use boxes scaled to each conductor's plane and wall distance.
        labels = _clusters(a, b, owners, w, h)
        if labels.max() > 0 or not clear:
            coarse, _ = _matrix(a, b, w, h, degree=degree - 2, order=6, images=images, labels=labels)
            fine, reciprocity = _matrix(a, b, w, h, degree=degree, order=8, images=images + 2, labels=labels)
            clustered = {'single_box_matrix_error': error if clear else None,
                             'smooth_interpolation_boxes': int(labels.max() + 1)}
            error = _relative(coarse, fine)
    if not np.isfinite(error) or error > 1e-10:
        raise ValueError(f'matrix quadrature/interpolation failed: {error}')
    factor = cho_factor(fine)
    inverse = cho_solve(factor, np.eye(len(a)))
    condition = float(np.linalg.norm(fine, np.inf) * np.linalg.norm(inverse, np.inf))
    if not np.isfinite(condition) or condition >= 10000000000.0:
        raise ValueError('condition bound exceeded')
    values = (owners[:, None] == np.arange(len(polygons))[None]).astype(float)
    charges = cho_solve(factor, 2 * np.pi * values)
    capacitance = values.T @ charges
    residual = _relative(fine @ charges, 2 * np.pi * values)
    symmetry = _relative(capacitance, capacitance.T)
    energy = charges.T @ fine @ charges / (2 * np.pi)
    energy_error = _relative(energy, capacitance)
    if max(residual, symmetry, energy_error) > 1e-10:
        raise ValueError('capacitance solve consistency failed')
    np.linalg.cholesky((capacitance + capacitance.T) / 2)
    return {'capacitance_per_permittivity': capacitance, 'panel_charge_per_permittivity': charges, 'normalized_panel_starts': a, 'normalized_panel_ends': b, 'owners': owners, 'length_unit_m': unit, 'checks': dict(matrix_error=error, raw_matrix_reciprocity=reciprocity, residual=residual, capacitance_reciprocity=symmetry, charge_energy=energy_error, condition=condition, **clustered), 'panels': len(a)}

def _ground_coefficients(a, b, charges, width, height, *, modes, order):
    """Cosine coefficients of the two grounded-plane charge densities.

    Charges are integrated panel charges. The strip Poisson kernels have
    zero modes (1-y/H)/W and y/(HW), and positive modes
    2 cos(k xs) sinh(k(H-y))/(W sinh(kH)), with the reversed top ratio.
    No sampled ground differentiation or FEM quantities enter this expansion.
    """
    k = np.arange(1, modes + 1) * np.pi / width
    integrated = np.zeros((2, modes + 1, len(a)))
    nodes, weights = leggauss(order)
    for node, weight in zip(nodes, weights / 2):
        p = a + (node + 1) / 2 * (b - a)
        x = p[:, 0]
        y = p[:, 1]
        integrated[0, 0] += weight * (1 - y / height) / width
        integrated[1, 0] += weight * y / (height * width)
        common = 2 / width * np.cos(k[:, None] * x) / (1 - np.exp(-2 * k[:, None] * height))
        integrated[0, 1:] += weight * common * np.exp(-k[:, None] * y) * (1 - np.exp(-2 * k[:, None] * (height - y)))
        integrated[1, 1:] += weight * common * np.exp(-k[:, None] * (height - y)) * (1 - np.exp(-2 * k[:, None] * y))
    return -integrated @ charges

GROUND_INTERVAL_FRACTION = 0.75
GROUND_IMAGE_FLOOR = 1e-30
# Bands use finer intervals than the whole plane: a small band far from the conductors is
# checked against its own scale, not the whole plane's.
BAND_INTERVAL_FRACTION = 0.5

def _ground_intervals(xs, distance, width, fraction=GROUND_INTERVAL_FRACTION):
    """Edges of x intervals over [0, width] for one grounded plane.

    The plane density of a source at (xs, d) is analytic in x except at
    xs +- i*d, so r(x) = min over sources of hypot(x - xs, d) is the distance
    to the nearest singularity. Each interval starting at x0 has width
    fraction*r(x0); r changes by at most that much across it, so the interval
    is at most fraction/(1-fraction) times r at any of its points (3 for 0.75).
    Intervals are fine only near conductors and wide where the density is smooth.
    """
    edges = [0.0]
    while edges[-1] < width:
        step = fraction * float(np.min(np.hypot(edges[-1] - xs, distance)))
        if not step > 0 or len(edges) > 100000:
            raise ValueError('ground interval subdivision failed')
        edges.append(min(width, edges[-1] + step))
    return np.asarray(edges)

def _ground_sources(a, b, charges, order):
    """Gauss rule, its points on every panel, their weighted charges and x positions."""
    nodes, weights = leggauss(order)
    points = a[:, None] + ((nodes + 1) / 2)[None, :, None] * (b - a)[:, None]
    sources = np.repeat(charges, order, axis=0) * np.tile(weights / 2, len(a))[:, None]
    xs = points[..., 0].ravel()
    return nodes, weights, points, sources, xs

def _interval_rule(edges, nodes, weights):
    """Gauss points and weights on each x interval between ``edges``."""
    middle, half = (edges[:-1] + edges[1:]) / 2, (edges[1:] - edges[:-1]) / 2
    x = (middle[:, None] + half[:, None] * nodes[None]).ravel()
    dx_weights = (half[:, None] * weights[None]).ravel()
    return x, dx_weights

def _plane_density(x, xs, distance, sources, width, height):
    """Plane charge density at ``x`` of point charges ``sources`` at (xs, distance from the plane)."""
    angle = np.pi * distance / height
    numerator, half_sine = np.sin(angle) / height, 4 * np.sin(angle / 2) ** 2
    images = []
    # Beyond |m| > reach every image factor is below the floor: exp(-pi(2|m|w - 2w)/H) < floor.
    reach = int(np.ceil(-np.log(GROUND_IMAGE_FLOOR) * height / (2 * np.pi * width))) + 2
    for m in range(-reach, reach + 1):
        for sign in (1, -1):
            low = x.min() - (xs.max() if sign == 1 else -xs.min()) - 2 * m * width
            high = x.max() - (xs.min() if sign == 1 else -xs.max()) - 2 * m * width
            nearest = 0.0 if low <= 0 <= high else min(abs(low), abs(high))
            if np.exp(-np.pi * nearest / height) > GROUND_IMAGE_FLOOR:
                images.append((sign, 2 * m * width))
    density = np.empty((len(x), sources.shape[1]))
    for first in range(0, len(x), 256):
        target = x[first:first + 256, None]
        kernel_values = np.zeros((len(target), len(xs)))
        for sign, shift in images:
            e = np.exp(-np.pi / height * np.abs(target - sign * xs[None] - shift))
            kernel_values += numerator * e / ((1 - e) ** 2 + half_sine * e)
        density[first:first + 256] = -(kernel_values @ sources)
    return density

def _ground_gram(a, b, charges, width, height, *, order):
    """Plane current Gram int sigma_i sigma_j dx of both grounded planes.

    sigma is the induced plane charge density of unit integrated conductor
    currents, evaluated in physical space with the closed-form strip Poisson
    kernel P = sin(c) E / (H ((1-E)^2 + 4E sin^2(c/2))), E = exp(-pi|dx|/H),
    c = pi d/H for a source at distance d from the plane, plus lateral
    side-wall images whose factor exp(-pi |shift|/H) can exceed 1e-30 over the
    whole x range. Panels and x intervals use ``order``-point Gauss rules.
    Unlike a cosine (Parseval) sum, a small entry between conductors with
    little overlap is not left by cancellation, so it keeps its own relative
    accuracy. Normalized coordinates; divide by the length unit for 1/metre.
    """
    nodes, weights, points, sources, xs = _ground_sources(a, b, charges, order)
    result = []
    for plane in range(2):
        distance = (points[..., 1] if plane == 0 else height - points[..., 1]).ravel()
        edges = _ground_intervals(xs, distance, width)
        x, dx_weights = _interval_rule(edges, nodes, weights)
        density = _plane_density(x, xs, distance, sources, width, height)
        result.append((density * dx_weights[:, None]).T @ density)
    return np.asarray(result)

def _ground_band_values(a, b, charges, width, height, *, order, bands):
    """Per plane and x band: Gram int sigma_i sigma_j dx and signed int sigma_i dx.

    The density and rule are those of :func:`_ground_gram`; the band boundaries
    ``bands`` (normalized, 0 .. width) are added to each plane's x intervals, so
    every interval lies in one band. Shapes (2, B, n, n) and (2, B, n).
    """
    nodes, weights, points, sources, xs = _ground_sources(a, b, charges, order)
    count = len(bands) - 1
    grams = np.zeros((2, count, charges.shape[1], charges.shape[1]))
    integrals = np.zeros((2, count, charges.shape[1]))
    for plane in range(2):
        distance = (points[..., 1] if plane == 0 else height - points[..., 1]).ravel()
        edges = np.union1d(_ground_intervals(xs, distance, width, BAND_INTERVAL_FRACTION), bands)
        x, dx_weights = _interval_rule(edges, nodes, weights)
        density = _plane_density(x, xs, distance, sources, width, height)
        middle = np.repeat((edges[:-1] + edges[1:]) / 2, len(nodes))
        owner = np.clip(np.searchsorted(bands, middle, side='right') - 1, 0, count - 1)
        weighted = density * dx_weights[:, None]
        for band in range(count):
            selected = owner == band
            gram = weighted[selected].T @ density[selected]
            grams[plane, band] = (gram + gram.T) / 2
            integrals[plane, band] = weighted[selected].sum(axis=0)
    return grams, integrals

def _factors(solution, width, height, *, order=16):
    a = solution['normalized_panel_starts']
    b = solution['normalized_panel_ends']
    owner = solution['owners']
    unit = solution['length_unit_m']
    w = width / unit
    h = height / unit
    charges = solution['panel_charge_per_permittivity'] @ np.linalg.inv(solution['capacitance_per_permittivity'])
    length = np.linalg.norm(b - a, axis=1) * unit
    parts = []
    integrals = []
    for name in range(charges.shape[1]):
        selected = owner == name
        q = charges[selected]
        parts.append(q.T @ (q / length[selected, None]))
        integrals.append(q.sum(axis=0))
    # Plane totals are the zero cosine mode, (1-y/H) and y/H of each charge.
    coeff = _ground_coefficients(a, b, charges, w, h, modes=0, order=order)
    ground_parts = _ground_gram(a, b, charges, w, h, order=order) / unit
    parts.append(ground_parts.sum(axis=0))
    integrals.append(w * coeff[:, 0].sum(axis=0))
    return {'parts': np.array(parts), 'current_integrals': np.array(integrals), 'ground_parts': ground_parts, 'ground_integrals': w * coeff[:, 0]}

def solve_two_ground_rectangle(polygons, *, width, height, panels_per_edge=32, ground_modes=128, interpolation_degree=12):
    """Solve convex closed conductors with grounded bottom and top planes.

    Side normal flux is zero. Accept 1..16 disjoint convex polygons, strictly
    inside a rectangle of width/height in [0.25,64], separated from side walls
    by at least the cluster extent. At most 2048 cubic-graded panels are used.
    Interpolation degree explicitly selects 10,12,14,16. The plane current
    Gram is integrated in physical space with 12- and 16-point rules on the
    same intervals. ground_modes is kept for compatibility: it is still
    required to be an integer in 64..4096 and refused otherwise, but no result
    depends on it (results are bit for bit the same for every admitted value).
    No fallback occurs.

    Matrix and ground refinement, reciprocity, charge conservation and energy
    checks use 1e-10; condition bound must be below 1e10. These internal checks
    do not establish panel or outer-domain convergence. Callers must compare
    resolutions and finite outer dimensions for their geometry and quantity.
    """
    return _rectangle_result(polygons, width=width, height=height,
        panels_per_edge=panels_per_edge, ground_modes=ground_modes,
        interpolation_degree=interpolation_degree)[0]

def _rectangle_result(polygons, *, width, height, panels_per_edge, ground_modes, interpolation_degree):
    """One original checked solve; retain charges for optional edge output."""
    width, height = (_positive(width, 'width'), _positive(height, 'height'))
    # ground_modes stays admitted and range-checked for compatibility (stored
    # controls pass it); the physical-space plane Gram does not use it.
    _integer(ground_modes, 'ground_modes', 64, 4096)
    try:
        raw = _solve(polygons, width=width, height=height, panels_per_edge=panels_per_edge, interpolation_degree=interpolation_degree)
        coarse = _factors(raw, width, height, order=12)
        fine = _factors(raw, width, height, order=16)
    except np.linalg.LinAlgError as exc:
        raise ValueError('boundary system must be positive definite and nonsingular') from exc
    ground_error = _entrywise_relative(coarse['ground_parts'], fine['ground_parts'])
    if not np.isfinite(ground_error) or ground_error > 1e-10:
        raise ValueError('ground Fourier/quadrature refinement did not converge')
    parts = np.concatenate((fine['parts'][:-1], fine['ground_parts']))
    integrated = np.concatenate((fine['current_integrals'][:-1], fine['ground_integrals']))
    n = len(raw['capacitance_per_permittivity'])
    current_error = max(float(np.max(abs(integrated[:n] - np.eye(n)))), float(np.max(abs(integrated.sum(axis=0)))))
    if not np.isfinite(current_error) or current_error > 1e-10 or (not np.isfinite(parts).all()):
        raise ValueError('boundary currents must be finite and conserved')
    scale = np.max(abs(parts), axis=(-1, -2))
    eigenvalues = np.linalg.eigvalsh(parts)
    scaled = np.divide(eigenvalues, scale[:, None], out=np.zeros_like(eigenvalues), where=scale[:, None] != 0)
    minimum = float(np.min(scaled))
    if minimum < -1e-10:
        raise ValueError('boundary current Gram must be positive semidefinite')
    checks = raw['checks']
    return TwoGroundRectangleResult(raw['capacitance_per_permittivity'], parts, integrated, raw['panels'], checks['condition'], max(checks['raw_matrix_reciprocity'], checks['capacitance_reciprocity']), checks['residual'], current_error, checks['matrix_error'], ground_error, minimum, checks.get('smooth_interpolation_boxes', 1), checks.get('single_box_matrix_error')), raw

@dataclass(frozen=True)
class TwoGroundRectangleEdgesResult:
    """Whole surfaces and their straight conductor-edge decomposition.

    Edges follow conductor order and its admitted CCW boundary. A clockwise
    input is reversed; the first vertex is not otherwise canonicalized.
    Endpoints are in metres, Gram entries in 1/metre, and signed integrals
    dimensionless for unit total conductor currents. Grounded planes are
    retained separately as the last two surfaces of ``whole``.
    """
    whole: TwoGroundRectangleResult
    edge_owners: np.ndarray
    edge_starts: np.ndarray
    edge_ends: np.ndarray
    edge_current_gram: np.ndarray
    edge_current_integrals: np.ndarray
    partition_error: float

    def __post_init__(self):
        for name in ('edge_owners', 'edge_starts', 'edge_ends',
                     'edge_current_gram', 'edge_current_integrals'):
            dtype = np.int64 if name == 'edge_owners' else float
            value = np.asarray(getattr(self, name), dtype=dtype)
            frozen = np.frombuffer(value.tobytes(), dtype=dtype).reshape(value.shape)
            object.__setattr__(self, name, frozen)

def solve_two_ground_rectangle_edges(polygons, *, width, height,
        panels_per_edge=32, ground_modes=128, interpolation_degree=12):
    """Add straight-edge currents to one original checked rectangle solve.

    The domain, admission rules, defaults and all whole-surface checks are
    those of :func:`solve_two_ground_rectangle`. Each edge Gram is integrated
    directly from its panel currents; no normal-flux finite difference or
    material weighting is used. Edge sums must reproduce each whole conductor
    at entrywise relative 1e-10, without a diagonal floor. Signed sums and
    scaled PSD/reciprocity checks also use 1e-10. Failure raises ValueError,
    without fallback. These consistency checks are not convergence estimates:
    independently refine panels and outer bounds for each edge quantity.
    """
    whole, raw = _rectangle_result(polygons, width=width, height=height,
        panels_per_edge=panels_per_edge, ground_modes=ground_modes,
        interpolation_degree=interpolation_degree)
    return _edges_result(whole, raw, panels_per_edge)

def _edges_result(whole, raw, panels_per_edge):
    """The straight-edge decomposition of one checked solve (``whole`` and its ``raw`` panels)."""
    n = len(whole.capacitance_per_permittivity)
    count = panels_per_edge  # Already admitted by the original solve.
    q = raw['panel_charge_per_permittivity'] @ np.linalg.inv(
        raw['capacitance_per_permittivity'])
    a, b = raw['normalized_panel_starts'], raw['normalized_panel_ends']
    unit = raw['length_unit_m']
    lengths = np.linalg.norm(b-a, axis=1) * unit
    owners = raw['owners'][::count]
    grams, currents = [], []
    for first in range(0, len(a), count):
        selected = slice(first, first+count)
        edge_q = q[selected]
        grams.append(edge_q.T @ (edge_q / lengths[selected, None]))
        currents.append(edge_q.sum(axis=0))
    grams, currents = np.asarray(grams), np.asarray(currents)
    if not np.isfinite(grams).all() or not np.isfinite(currents).all():
        raise ValueError('edge currents must be finite')
    combined = np.asarray([grams[owners == i].sum(axis=0) for i in range(n)])
    integrated = np.asarray([currents[owners == i].sum(axis=0) for i in range(n)])
    partition = _entrywise_relative(combined, whole.current_gram[:n])
    current_error = float(np.max(abs(integrated-whole.current_integrals[:n])))
    if partition > 1e-10 or current_error > 1e-10:
        raise ValueError('edge partition does not preserve whole-surface currents')
    symmetry = _entrywise_relative(grams, grams.swapaxes(-1, -2))
    scale = np.max(abs(grams), axis=(-1, -2))
    eigenvalues = np.linalg.eigvalsh(grams)
    scaled = np.divide(eigenvalues, scale[:, None], out=np.zeros_like(eigenvalues),
                       where=scale[:, None] != 0)
    if symmetry > 1e-10 or np.min(scaled) < -1e-10:
        raise ValueError('edge current Gram must be reciprocal and positive semidefinite')
    return TwoGroundRectangleEdgesResult(whole, owners, a[::count]*unit,
        b[count-1::count]*unit, grams, currents, partition)

@dataclass(frozen=True)
class TwoGroundRectangleGroundBandsResult:
    """A two-ground edges result and both grounded planes split into the same x bands.

    ``edges`` is the edges result of the same solve, bit for bit. Band k spans
    ``band_starts[k]``..``band_ends[k]`` (m), left to right, on both planes.
    ``band_current_gram[p, k]`` is integral over band k of plane p (0 bottom,
    1 top) of j_i*j_j dx (1/m) and ``band_current_integrals[p, k]`` integral of
    j_i dx (dimensionless) for unit integrated current on conductor i.
    ``band_partition_error`` is the larger, over both planes, of the bands' Gram
    sum against the whole plane (entrywise, relative to the whole plane's
    sqrt(G_ii G_jj)) and their current sum (absolute); ``band_refinement_error``
    the largest band change between the levels the solver already compares,
    relative to the band's sqrt(G_ii G_jj).
    """
    edges: TwoGroundRectangleEdgesResult
    band_starts: np.ndarray
    band_ends: np.ndarray
    band_current_gram: np.ndarray
    band_current_integrals: np.ndarray
    band_partition_error: float
    band_refinement_error: float

    def __post_init__(self):
        for name in ('band_starts', 'band_ends', 'band_current_gram', 'band_current_integrals'):
            value = np.asarray(getattr(self, name), dtype=float)
            frozen = np.frombuffer(value.tobytes(), dtype=float).reshape(value.shape)
            object.__setattr__(self, name, frozen)

def _bands_result(bands, edges_result, normalized, unit, grams, integrals, refinement):
    whole = edges_result.whole
    n = len(whole.capacitance_per_permittivity)
    partition = max(bands.check(grams[plane], integrals[plane], whole.current_gram[n + plane],
                                whole.current_integrals[n + plane], refinement, surface)
                    for plane, surface in enumerate(('bottom plane', 'top plane')))
    return TwoGroundRectangleGroundBandsResult(edges_result, normalized[:-1] * unit, normalized[1:] * unit,
                                               grams, integrals, partition, refinement)

def solve_two_ground_rectangle_ground_bands(polygons, *, width, height, ground_breaks,
        panels_per_edge=32, ground_modes=128, interpolation_degree=12):
    """:func:`solve_two_ground_rectangle_edges` with both grounded planes split into x bands.

    ``ground_breaks`` are 1..64 strictly increasing x positions in metres strictly
    inside (0, width); they split the bottom and the top plane alike into len+1
    bands, left to right. Each band is integrated like the whole plane (the same
    physical-space density and Gauss rules, 16 points checked against 12), on the
    plane's own x intervals with the band breaks added. ``edges`` is the
    :func:`solve_two_ground_rectangle_edges` result of the same arguments, bit for
    bit. Per plane, bands must sum to the whole plane (Gram entrywise within 1e-12
    of the whole plane's sqrt(G_ii G_jj), currents within 1e-12), agree between
    the two rules within 1e-10 of each band's own scale, and be symmetric and
    positive semidefinite (1e-10 of the trace). Failure raises ValueError.
    Return :class:`TwoGroundRectangleGroundBandsResult`.
    """
    from . import _laplace_ground_bands as bands
    breaks = bands.breaks_m(ground_breaks, _positive(width, 'width'))
    whole, raw = _rectangle_result(polygons, width=width, height=height,
        panels_per_edge=panels_per_edge, ground_modes=ground_modes,
        interpolation_degree=interpolation_degree)
    edges_result = _edges_result(whole, raw, panels_per_edge)
    a, b = raw['normalized_panel_starts'], raw['normalized_panel_ends']
    unit = raw['length_unit_m']
    w, h = _positive(width, 'width') / unit, _positive(height, 'height') / unit
    normalized = bands.normalized_edges(breaks, unit, w)
    charges = raw['panel_charge_per_permittivity'] @ np.linalg.inv(raw['capacitance_per_permittivity'])
    grams, integrals = _ground_band_values(a, b, charges, w, h, order=16, bands=normalized)
    coarse, _ = _ground_band_values(a, b, charges, w, h, order=12, bands=normalized)
    grams, coarse = grams / unit, coarse / unit
    refinement = max(bands.scaled_difference(coarse[plane], grams[plane]) for plane in range(2))
    return _bands_result(bands, edges_result, normalized, unit, grams, integrals, refinement)

def solve_two_ground_corner_rectangle_ground_bands(polygons, *, width, height, ground_breaks,
        panels_per_edge=128, ground_modes=512, interpolation_degree=24):
    """:func:`solve_two_ground_corner_rectangle_edges` with both planes split into x bands.

    ``ground_breaks`` as in :func:`solve_two_ground_rectangle_ground_bands`. Each
    plane's cosine coefficients of that solve (order 32, the ones its whole-plane
    Gram sums by Parseval) are integrated over each band in closed form, checked
    against order 16 and against half of ``ground_modes`` within 1e-10 of each
    band's scale; partition (1e-12), symmetry and PSD (1e-10) are checked as there.
    ``edges`` is the :func:`solve_two_ground_corner_rectangle_edges` result of the
    same arguments, bit for bit. ``ground_modes`` defaults to 512, not the edges
    solver's 256: a band's value is linear in the cosine coefficients, so 128
    modes against 256 left 1e-7 of a band's scale for a strip 0.2 mm over the
    bottom of a 6 mm box, and the check refuses that; 512 against 256 left 3e-14.
    """
    from . import _laplace_ground_bands as bands
    from ._laplace_corner_field import solve
    breaks = bands.breaks_m(ground_breaks, _positive(width, 'width'))
    levels = []
    try:
        edges_result = solve(polygons, width=width, height=height,
            panels_per_edge=panels_per_edge, ground_modes=ground_modes,
            interpolation_degree=interpolation_degree, ground=levels)
    except np.linalg.LinAlgError as exc:
        raise ValueError('corner boundary system must be positive definite and nonsingular') from exc
    (low, high), w, unit = levels[0]
    modes = high.shape[1] - 1
    normalized = bands.normalized_edges(breaks, unit, w)
    planes, refinement = [], 0.0
    for plane in range(2):
        grams, integrals = bands.band_values(high[plane], normalized, w, unit)
        quadrature, _ = bands.band_values(low[plane], normalized, w, unit)
        truncated, _ = bands.band_values(high[plane][:modes // 2 + 1], normalized, w, unit)
        refinement = max(refinement, bands.scaled_difference(quadrature, grams),
                         bands.scaled_difference(truncated, grams))
        planes.append((grams, integrals))
    grams = np.asarray([plane[0] for plane in planes])
    integrals = np.asarray([plane[1] for plane in planes])
    return _bands_result(bands, edges_result, normalized, unit, grams, integrals, refinement)

def _entrywise_relative(a, b):
    """No diagonal floor: each finite entry retains its own relative scale."""
    difference = abs(a - b)
    scale = np.maximum(abs(a), abs(b))
    if not np.isfinite(difference).all():
        return float('inf')
    return float(np.max(np.divide(difference, scale, out=np.zeros_like(difference), where=scale != 0)))


def solve_two_ground_corner_rectangle_edges(polygons, *, width, height,
        panels_per_edge=128, ground_modes=256, interpolation_degree=24):
    """Explicit corner-power field for one or two all-active convex conductors.

    Coordinates are metres. The homogeneous static rectangle has grounded
    bottom/top planes and zero side normal flux. Geometry admission is the
    same as the original rectangle solver; this separate method accepts only
    1..2 conductor voltage/current bases and no fixed-ground trace reduction.
    Require even cubic subdivisions 16..512, merged to n-6 panels per edge,
    at most 4096 panels. Corner density is p*u**(p-1), with
    p=pi/(2*pi-interior_angle); interior panels are constant. The normalized
    densities' analytic squared-current moments are integrated per edge.

    Interpolation degree is fixed at 24, checked against 20. ground_modes is
    the actual fine Fourier count (even 64..4096), compared with half that
    count; power quadrature compares 16/32. Two fixed portable residual
    corrections precede unit-current normalization. Internal refinement,
    reciprocity, conservation, energy, edge partition and PSD checks retain
    1e-10 and condition <1e10. Failure raises ValueError, with no fallback.
    These gates do not estimate discretization or outer-domain error: refine
    panels and outer dimensions independently for every requested quantity.

    Return the immutable whole/edge result contract of the existing solver.
    A corner exponent is valid here only in a homogeneous exterior medium;
    this does not model metal/dielectric interface corners or finite-metal
    diffusion. Existing solvers, resolutions and defaults remain unchanged.
    """
    from ._laplace_corner_field import solve
    try:
        return solve(polygons, width=width, height=height,
            panels_per_edge=panels_per_edge, ground_modes=ground_modes,
            interpolation_degree=interpolation_degree)
    except np.linalg.LinAlgError as exc:
        raise ValueError('corner boundary system must be positive definite and nonsingular') from exc


# Public names of helpers shared with other galerkin panel modules (tests/galerkin/test_layers.py).
admit = _admit
entrywise_relative = _entrywise_relative
integer = _integer
positive = _positive
smooth = _smooth
