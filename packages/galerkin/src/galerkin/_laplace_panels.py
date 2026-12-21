# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Internal constant-panel Green integrals for a grounded rectangle.

The side and top walls have zero normal flux. The singular half-space
contribution is integrated on both source and target panels; only the smooth
image correction is interpolated. See the public laplace_boundary contract.
"""
from numbers import Integral, Real

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import xlogy

from .core import threads as _parallel

def _dd(dx, yt, ys, H):
    """Dirichlet strip Green function of height 2H, with common log(cosh) terms cancelled before evaluation."""
    k = np.pi / (2 * H)
    e = np.exp(-abs(k * dx))
    plus = -2 * e * np.cos(k * (yt + ys)) + e * e
    minus = -2 * e * np.cos(k * (yt - ys)) + e * e
    return 0.5 * (np.log1p(plus) - np.log1p(minus))

def _dd_minus_half(dx, yt, ys, H):
    """Smooth strip correction after removing the singular grounded half-space kernel."""
    k = np.pi / (2 * H)
    u = k * dx / 2
    sinhc = np.ones_like(u)
    np.divide(np.sinh(u), u, out=sinhc, where=u != 0)

    def ratio(dy):
        v = k * dy / 2
        denominator = dx * dx + dy * dy
        result = np.ones_like(denominator)
        np.divide(dx * dx * sinhc * sinhc + dy * dy * np.sinc(v / np.pi) ** 2, denominator, out=result, where=denominator != 0)
        return result
    return 0.5 * np.log(ratio(yt + ys) / ratio(yt - ys))

def _dn(dx, yt, ys, H):
    """Bottom Dirichlet/top Neumann strip via reflection in the top wall."""
    return _dd(dx, yt, ys, H) + _dd(dx, yt, 2 * H - ys, H)

def ground_part(a, b, current, W, H, *, modes=512, order=8):
    """Parseval sum of Neumann cosine harmonic measure on grounded bottom."""
    nodes, weights = leggauss(order)
    p = (a[:, None] + (nodes[None, :, None] + 1) / 2 * (b - a)[:, None]).reshape(-1, 2)
    q = (current[:, None, :] * (weights[None, :, None] / 2)).reshape(-1, current.shape[1])
    total = current.sum(axis=0)
    result = np.outer(total, total) / W
    for first in range(1, modes + 1, 128):
        k = (np.arange(first, min(first + 128, modes + 1)) * np.pi / W)[:, None]
        ratio = np.exp(-k * p[None, :, 1]) * (1 + np.exp(-2 * k * (H - p[None, :, 1]))) / (1 + np.exp(-2 * k * H))
        coefficients = np.cos(k * p[None, :, 0]) * ratio @ q
        result += 2 / W * (coefficients.T @ coefficients)
    return (result + result.T) / 2

def nodes_and_basis(points, lo, hi, degree):
    theta = (np.arange(degree) + 0.5) * np.pi / degree
    nodes = np.cos(theta)
    weights = (-1.0) ** np.arange(degree) * np.sin(theta)
    x = 2 * (np.asarray(points) - lo) / (hi - lo) - 1
    delta = x[:, None] - nodes[None]
    exact = delta == 0
    safe = np.where(exact, 1.0, delta)
    v = weights[None] / safe
    v /= v.sum(axis=1)[:, None]
    hit = np.any(exact, axis=1)
    v[hit] = exact[hit].astype(float)
    return ((lo + hi) / 2 + (hi - lo) / 2 * nodes, v)

def tensor_basis(points, lower, upper, degree):
    x, bx = nodes_and_basis(points[:, 0], lower[0], upper[0], degree)
    y, by = nodes_and_basis(points[:, 1], lower[1], upper[1], degree)
    grid = np.stack(np.meshgrid(x, y, indexing='ij'), axis=-1).reshape(-1, 2)
    return (grid, np.einsum('pi,pj->pij', bx, by).reshape(len(points), -1))

def smooth_correction(targets, sources, W, H, images):
    """Smooth image correction: the terms of ``_dd``/``_dn`` summed over the side-wall images.

    The vertical cosines do not depend on the image shift and the two strips of ``_dn`` share
    its exponential, so each is evaluated once; every term keeps the operations and the
    summation order of ``_dd``/``_dn``, so the result is the same to the last bit.
    """
    dx = targets[:, None, 0] - sources[None, :, 0]
    total = targets[:, None, 0] + sources[None, :, 0]
    yt = targets[:, None, 1]
    ys = sources[None, :, 1]
    reflected = 2 * H - ys
    k = np.pi / (2 * H)
    cosines = [np.cos(k * value) for value in (yt + ys, yt - ys, yt + reflected, yt - reflected)]

    def strips(shift, pairs):
        e = np.exp(-abs(k * shift))
        square = e * e
        out = None
        for plus, minus in pairs:
            value = 0.5 * (np.log1p(-2 * e * plus + square) - np.log1p(-2 * e * minus + square))
            out = value if out is None else out + value
        return out
    direct, image = cosines[:2], cosines[2:]
    out = _dd_minus_half(dx, yt, ys, H) + strips(dx, (image,))
    # Image terms in the order they are summed; with worker threads a few are evaluated at a
    # time (independent arrays) and still added one by one in this order.
    shifts = [(base, n) for n in range(-images, images + 1) for base in ((dx,) if n else ()) + (total,)]
    count = _parallel.thread_count()
    batch = 2 * count if count > 1 else 1
    for first in range(0, len(shifts), batch):
        for term in _parallel.ordered_map(lambda item: strips(item[0] - 2 * item[1] * W, (direct, image)),
                                          shifts[first:first + batch]):
            out += term
    return out

def _unequal_panel_integral(a, b, c, d):
    """Mean log distance for unequal panels. Normalize the longer source to unit length before subtracting its one-dimensional primitive. Integrate the shorter target with a cubic endpoint map; require the 32/64-point estimates to agree to 1e-12."""
    swap = np.linalg.norm(b - a, axis=1) > np.linalg.norm(d - c, axis=1)
    aa = np.where(swap[:, None], c, a)
    bb = np.where(swap[:, None], d, b)
    cc = np.where(swap[:, None], a, c)
    dd = np.where(swap[:, None], b, d)
    length = np.linalg.norm(dd - cc, axis=1)
    direction = (dd - cc) / length[:, None]

    def primitive(u, h):
        return 0.5 * xlogy(u, u * u + h * h) - u + h * np.arctan2(u, h)

    def integrate(order, *, local=False):
        nodes, weights = leggauss(order)
        result = np.zeros(len(aa))
        for t, weight in zip((nodes + 1) / 2, weights / 2):
            p, q = (t ** 3, (1 - t) ** 3)
            u = p / (p + q)
            jacobian = 3 * t * t * (1 - t) ** 2 / (p + q) ** 2
            if local:
                # Avoid rounding short target motion at a large world origin.
                offset = (cc - aa) / length[:, None] - u * ((bb - aa) / length[:, None])
            else:
                target = aa + u * (bb - aa)
                offset = (cc - target) / length[:, None]
            longitudinal = np.einsum('ij,ij->i', offset, direction)
            height = abs(offset[:, 0] * direction[:, 1] - offset[:, 1] * direction[:, 0])
            mean = np.log(length) + primitive(longitudinal + 1, height) - primitive(longitudinal, height)
            result += weight * jacobian * mean
        return result
    coarse, fine = (integrate(32), integrate(64))
    unresolved = abs(fine - coarse) > 1e-12 * np.maximum(1.0, abs(fine))
    if np.any(unresolved):
        # Preserve already accepted entries exactly. Retry only failed entries
        # with a better coordinate evaluation, retaining the original gate.
        local_coarse, local_fine = integrate(32, local=True), integrate(64, local=True)
        if np.any(abs(local_fine[unresolved] - local_coarse[unresolved]) >
                  1e-12 * np.maximum(1.0, abs(local_fine[unresolved]))):
            raise ValueError('unequal-panel quadrature did not converge')
        fine[unresolved] = local_fine[unresolved]
    return fine

def exact_double_log(a, b, c, d):
    """Double mean log distance. The self integral is log(length)-3/2. Balanced disjoint pairs use the second primitive F(z)=z^2*(log(z)-3/2)/2 in a separating half-plane to avoid crossing the logarithm branch cut. Length ratios above 64 use the independently refined stable integral."""
    a, b, c, d = (np.asarray(p, dtype=float) for p in (a, b, c, d))
    z = a[:, 0] - c[:, 0] + 1j * (a[:, 1] - c[:, 1])
    A = b[:, 0] - a[:, 0] + 1j * (b[:, 1] - a[:, 1])
    B = d[:, 0] - c[:, 0] + 1j * (d[:, 1] - c[:, 1])
    if np.any(abs(A) == 0) or np.any(abs(B) == 0):
        raise ValueError('positive panel lengths required')
    same = np.all(a == c, axis=1) & np.all(b == d, axis=1) | np.all(a == d, axis=1) & np.all(b == c, axis=1)
    result = np.empty(len(a))
    result[same] = np.log(abs(A[same])) - 1.5
    unequal = ~same & (np.maximum(abs(A), abs(B)) / np.minimum(abs(A), abs(B)) > 64)
    if np.any(unequal):
        result[unequal] = _unequal_panel_integral(a[unequal], b[unequal], c[unequal], d[unequal])
    use = ~(same | unequal)
    if not np.any(use):
        return result
    z, A, B = (z[use], A[use], B[use])
    corners = np.stack([z, z + A, z - B, z + A - B], axis=1)
    scale = np.maximum.reduce([abs(A), abs(B), np.max(abs(corners), axis=1)])
    rotation = np.ones(len(z), dtype=complex)
    found = np.zeros(len(z), dtype=bool)
    for axis in [A, 1j * A, B, 1j * B, z + (A - B) / 2]:
        length = abs(axis)
        rot = np.conj(axis) / np.where(length > 0, length, 1.0)
        projection = (corners * rot[:, None]).real
        for sign in [1.0, -1.0]:
            values = sign * projection
            selected = ~found & (length > 0) & (values.min(axis=1) >= -1e-12 * scale) & (values.max(axis=1) > 1e-12 * scale)
            rotation[selected] = sign * rot[selected]
            found[selected] = True
    if not np.all(found):
        raise ValueError('distinct panels must not overlap or cross')
    z = z * rotation / scale
    A = A * rotation / scale
    B = B * rotation / scale

    def F(value):
        safe = np.where(value == 0, 1.0 + 0j, value)
        return 0.5 * value * value * (np.log(safe) - 1.5)
    result[use] = np.log(scale) + ((F(z + A) + F(z - B) - F(z + A - B) - F(z)) / (A * B)).real
    return result

def mean_log_pairs(a, b, c, d, *, order=8):
    a, b, c, d = map(np.asarray, (a, b, c, d))
    la = np.linalg.norm(b - a, axis=1)
    lb = np.linalg.norm(d - c, axis=1)
    near = np.linalg.norm((a + b - c - d) / 2, axis=1) <= 8 * np.maximum(la, lb)
    result = np.empty(len(a))
    if np.any(near):
        result[near] = exact_double_log(a[near], b[near], c[near], d[near])
    if np.any(~near):
        aa, bb, cc, dd = (a[~near], b[~near], c[~near], d[~near])
        value = np.zeros(len(aa))
        nodes, weights = leggauss(order)
        for u, wu in zip(nodes, weights / 2):
            target = aa + (u + 1) / 2 * (bb - aa)
            for v, wv in zip(nodes, weights / 2):
                source = cc + (v + 1) / 2 * (dd - cc)
                delta = target - source
                value += wu * wv * 0.5 * np.log(np.sum(delta * delta, axis=1))
        result[~near] = value
    return result

def half_matrix(a, b, *, order=8):
    """Source-and-target averaged image Green function above a grounded line. Use log1p for distant pairs and the double integral for near pairs."""
    a, b = (np.asarray(a), np.asarray(b))
    length = np.linalg.norm(b - a, axis=1)
    mid = (a + b) / 2
    if np.any(a[:, 1] <= 0) or np.any(b[:, 1] <= 0):
        raise ValueError('panels must be above ground')
    image_mid = mid.copy()
    image_mid[:, 1] *= -1
    limit = 8 * np.maximum(length[:, None], length[None])
    near = (np.linalg.norm(mid[:, None] - mid[None], axis=-1) <= limit) | (np.linalg.norm(mid[:, None] - image_mid[None], axis=-1) <= limit)
    value = np.zeros((len(a), len(a)))
    nodes, weights = leggauss(order)
    for u, wu in zip(nodes, weights / 2):
        target = a + (u + 1) / 2 * (b - a)
        for v, wv in zip(nodes, weights / 2):
            source = a + (v + 1) / 2 * (b - a)
            dx = target[:, None, 0] - source[None, :, 0]
            dy = target[:, None, 1] - source[None, :, 1]
            distance = np.where(near, 1.0, dx * dx + dy * dy)
            value += wu * wv * 0.5 * np.log1p(4 * target[:, None, 1] * source[None, :, 1] / distance)
    i, j = np.nonzero(near)
    aa, bb, cc, dd = (a[i], b[i], a[j], b[j])
    ci, di = (cc.copy(), dd.copy())
    ci[:, 1] *= -1
    di[:, 1] *= -1
    value[i, j] = mean_log_pairs(aa, bb, ci, di, order=order) - mean_log_pairs(aa, bb, cc, dd, order=order)
    return value

WALL_BOXES = 256


def wall_distance(lower, upper, W, H, *, bottom):
    """Distance from a box to the nearest image source: side walls, top wall,
    and with bottom=True the bottom plane."""
    gaps = [lower[0], W - upper[0], H - upper[1]] + ([lower[1]] if bottom else [])
    return min(gaps)


def wall_box_count(polygons, W, H, *, bottom):
    """Boxes wall_labels makes for these conductors (from their bounding boxes)."""
    total = 0
    for polygon in polygons:
        lower, upper = polygon.min(axis=0), polygon.max(axis=0)
        total += max(1, int(np.ceil((upper[0] - lower[0]) / wall_distance(lower, upper, W, H, bottom=bottom))))
    return total


def wall_labels(a, b, owners, W, H, *, bottom):
    """Equal x intervals of each conductor no wider than its wall_distance.

    The smooth kernel holds the wall and plane images; on one box much wider
    than a conductor's distance to them the tensor interpolation converges
    slowly. Labels follow conductor order, then x.
    """
    mids = (a + b) / 2
    labels = np.empty(len(a), dtype=int)
    start = 0
    for owner in np.unique(owners):
        group = np.flatnonzero(owners == owner)
        points = np.concatenate((a[group], b[group]))
        lower, upper = points.min(axis=0), points.max(axis=0)
        count = max(1, int(np.ceil((upper[0] - lower[0]) / wall_distance(lower, upper, W, H, bottom=bottom))))
        bins = np.minimum(((mids[group, 0] - lower[0]) / (upper[0] - lower[0]) * count).astype(int), count - 1)
        labels[group] = start + bins
        start += count
    return labels


def blockwise(a, b, labels, W, H, degree, smooth):
    """Sum of the smooth kernel on separate interpolation boxes per label."""
    groups = [np.flatnonzero(labels == label) for label in np.unique(labels)]
    boxes = []
    nodes, weights = leggauss(degree)
    for group in groups:
        points = np.concatenate((a[group], b[group]))
        lower, upper = points.min(axis=0), points.max(axis=0)
        if np.any(upper <= lower):
            raise ValueError('wall-scaled interpolation box has zero extent')
        grid, _ = tensor_basis((a[group] + b[group]) / 2, lower, upper, degree)
        S = np.zeros((len(group), degree ** 2))
        for node, weight in zip(nodes, weights / 2):
            _, values = tensor_basis(a[group] + (node + 1) / 2 * (b[group] - a[group]), lower, upper, degree)
            S += weight * values
        boxes.append((grid, S))
    out = np.zeros((len(a), len(a)))
    for i, rows in enumerate(groups):
        for j, columns in enumerate(groups):
            out[np.ix_(rows, columns)] = boxes[i][1] @ smooth(boxes[i][0], boxes[j][0]) @ boxes[j][1].T
    return out


def matrix(a, b, W, H, *, degree=10, order=8, images=8, labels=None):
    """Symmetric Galerkin energy matrix. Interpolate only the smooth wall correction; verify raw reciprocity before averaging roundoff. Return the matrix and raw relative residual."""
    points = np.concatenate((a, b))
    lower = points.min(axis=0)
    upper = points.max(axis=0)
    span = upper - lower
    if np.any(span <= 0) or lower[1] <= 0:
        raise ValueError('positive-height two-dimensional panel cluster required')
    if labels is not None:
        result = half_matrix(a, b, order=order) + blockwise(
            a, b, labels, W, H, degree, lambda t, u: smooth_correction(t, u, W, H, images))
        symmetry = float(np.max(abs(result - result.T)) / np.max(abs(result)))
        if symmetry > 1e-10:
            raise ValueError('panel integration reciprocity residual exceeded')
        return ((result + result.T) / 2, symmetry)
    if min(lower[0], W - upper[0], H - upper[1]) < max(span):
        raise ValueError('panel cluster too close to side/top walls')
    grid, _ = tensor_basis((a + b) / 2, lower, upper, degree)
    S = np.zeros((len(a), degree ** 2))
    nodes, weights = leggauss(degree)
    for node, weight in zip(nodes, weights / 2):
        _, values = tensor_basis(a + (node + 1) / 2 * (b - a), lower, upper, degree)
        S += weight * values
    result = half_matrix(a, b, order=order) + S @ smooth_correction(grid, grid, W, H, images) @ S.T
    symmetry = float(np.max(abs(result - result.T)) / np.max(abs(result)))
    if symmetry > 1e-10:
        raise ValueError('panel integration reciprocity residual exceeded')
    return ((result + result.T) / 2, symmetry)

def panels(polygons, count, grading):
    """Subdivide polygon edges with explicit uniform or cubic endpoint grading."""
    u = np.linspace(0.0, 1.0, count + 1)
    if grading == 'cubic':
        u = u ** 3 / (u ** 3 + (1 - u) ** 3)
    elif grading != 'uniform':
        raise ValueError('explicit uniform or cubic grading required')
    aa = []
    bb = []
    owners = []
    for owner, polygon in enumerate(polygons):
        polygon = np.asarray(polygon, dtype=float)
        for first, last in zip(polygon, np.roll(polygon, -1, axis=0)):
            points = first[None] + u[:, None] * (last - first)[None]
            aa.extend(points[:-1])
            bb.extend(points[1:])
            owners.extend([owner] * count)
    return (np.asarray(aa), np.asarray(bb), np.asarray(owners))


def positive(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise ValueError(f"{name} must be a finite positive real number")
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be a finite positive real number")
    return value


def integer(value, name, low, high):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral):
        raise ValueError(f"{name} must be an integer in [{low}, {high}]")
    if not low <= value <= high:
        raise ValueError(f"{name} must be an integer in [{low}, {high}]")
    return int(value)


def cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def relative(a, b):
    return float(np.max(abs(a - b)) / np.max(abs(b)))


def admit_polygons(polygons, width, height, count, *, max_aspect):
    """1..16 strictly convex, disjoint, separated polygons strictly inside the rectangle.

    Return them normalized by unit=max(width, height), counter-clockwise,
    with unit and the normalized width and height. No wall-clearance rule.
    """
    if not isinstance(polygons, (list, tuple)) or not 1 <= len(polygons) <= 16:
        raise ValueError('polygons must be a list or tuple of 1..16 convex conductor boundaries')
    unit = max(width, height)
    w, h = (width / unit, height / unit)
    if not 0.25 <= w / h <= max_aspect:
        raise ValueError(f'width/height must lie in [0.25, {max_aspect}]')
    accepted = []
    vertices = 0
    tolerance = 128 * np.finfo(float).eps
    for polygon in polygons:
        raw = np.asarray(polygon)
        if raw.ndim != 2 or raw.shape[1] != 2 or raw.shape[0] < 3:
            raise ValueError('each polygon needs at least three 2D vertices without a closing duplicate')
        vertices += len(raw)
        if vertices * count > 2048:
            raise ValueError('total boundary panel count exceeds 2048')
        if raw.dtype.kind not in 'fiu' or not np.all(np.isfinite(raw)):
            raise ValueError('polygon coordinates must be finite real numbers')
        points = np.asarray(raw, dtype=float) / unit
        if np.any(points <= 0) or np.any(points[:, 0] >= w) or np.any(points[:, 1] >= h):
            raise ValueError('conductors must lie strictly inside the rectangle')
        edges = np.roll(points, -1, axis=0) - points
        lengths = np.linalg.norm(edges, axis=1)
        if np.any(lengths <= tolerance):
            raise ValueError('polygon edge is unresolved at the domain scale')
        turns = cross(edges, np.roll(edges, -1, axis=0))
        turn_scale = lengths * np.roll(lengths, -1)
        if np.all(turns < -tolerance * turn_scale):
            points = points[::-1].copy()
            edges = np.roll(points, -1, axis=0) - points
            lengths = np.linalg.norm(edges, axis=1)
        elif not np.all(turns > tolerance * turn_scale):
            raise ValueError('polygons must be strictly convex, without collinear edges')
        distances = cross(edges[:, None], points[None] - points[:, None]) / lengths[:, None]
        if np.any(distances < -tolerance):
            raise ValueError('polygon boundary must be simple and convex')
        accepted.append(points.copy())
    for i, first in enumerate(accepted):
        for second in accepted[i + 1:]:
            separated = False
            for polygon in (first, second):
                edge = np.roll(polygon, -1, axis=0) - polygon
                normals = np.column_stack((-edge[:, 1], edge[:, 0]))
                normals /= np.linalg.norm(normals, axis=1)[:, None]
                p, q = (first @ normals.T, second @ normals.T)
                if np.any(p.max(axis=0) < q.min(axis=0) - tolerance) or np.any(q.max(axis=0) < p.min(axis=0) - tolerance):
                    separated = True
            if not separated:
                raise ValueError('conductor boundaries must be disjoint and separated')
    return (accepted, unit, w, h)


def entrywise_relative(a, b):
    """Largest entry difference relative to that entry's own size, without a diagonal floor."""
    difference = abs(a - b)
    scale = np.maximum(abs(a), abs(b))
    if not np.isfinite(difference).all():
        return float('inf')
    return float(np.max(np.divide(difference, scale, out=np.zeros_like(difference), where=scale != 0)))


def edge_currents(current, a, b, owners, count, unit, whole_gram, whole_integrals):
    """Split each conductor's current Gram and signed current over its straight edges.

    ``current`` holds the panel currents of a finished solve (panels x basis), in
    the order of ``panels``: ``count`` consecutive panels per edge, edges in each
    conductor's admitted counter-clockwise order. An edge Gram is the same panel
    sum as the conductor's, restricted to that edge; nothing is solved again.
    ``whole_gram`` and ``whole_integrals`` are the conductors' rows of the whole
    result. The edge sums must reproduce them at entrywise relative 1e-10 (no
    diagonal floor) and absolute 1e-10; each edge Gram must be symmetric and
    positive semidefinite at scaled 1e-10. Failure raises ValueError.

    Returns edge owners, start and end points in metres, Grams in 1/metre, signed
    integrals and the measured partition error.
    """
    length = np.linalg.norm(b - a, axis=1)
    grams, currents = [], []
    for first in range(0, len(a), count):
        selected = slice(first, first + count)
        j = current[selected]
        grams.append(j.T @ (j / length[selected, None]) / unit)
        currents.append(j.sum(axis=0))
    grams, currents = np.asarray(grams), np.asarray(currents)
    edge_owners = owners[::count]
    if not np.isfinite(grams).all() or not np.isfinite(currents).all():
        raise ValueError('edge currents must be finite')
    conductors = range(len(whole_gram))
    combined = np.asarray([grams[edge_owners == i].sum(axis=0) for i in conductors])
    integrated = np.asarray([currents[edge_owners == i].sum(axis=0) for i in conductors])
    partition = entrywise_relative(combined, whole_gram)
    current_error = float(np.max(abs(integrated - whole_integrals)))
    if partition > 1e-10 or current_error > 1e-10:
        raise ValueError('edge partition does not preserve whole-surface currents')
    symmetry = entrywise_relative(grams, grams.swapaxes(-1, -2))
    scale = np.max(abs(grams), axis=(-1, -2))
    eigenvalues = np.linalg.eigvalsh(grams)
    scaled = np.divide(eigenvalues, scale[:, None], out=np.zeros_like(eigenvalues), where=scale[:, None] != 0)
    if symmetry > 1e-10 or np.min(scaled) < -1e-10:
        raise ValueError('edge current Gram must be reciprocal and positive semidefinite')
    return edge_owners, a[::count] * unit, b[count - 1::count] * unit, grams, currents, partition


def freeze_edges(result):
    """Replace the edge arrays of a frozen edges result by read-only snapshots."""
    for name in ('edge_owners', 'edge_starts', 'edge_ends', 'edge_current_gram', 'edge_current_integrals'):
        dtype = np.int64 if name == 'edge_owners' else float
        value = np.asarray(getattr(result, name), dtype=dtype)
        frozen = np.frombuffer(value.tobytes(), dtype=dtype).reshape(value.shape)
        object.__setattr__(result, name, frozen)


# Public names of helpers shared with other galerkin panel modules (tests/galerkin/test_layers.py).
dd = _dd
dd_minus_half = _dd_minus_half
