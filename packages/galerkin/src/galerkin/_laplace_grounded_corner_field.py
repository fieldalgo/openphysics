# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal corner-power field over a grounded bottom; only admitted panel geometry reaches helpers.

The wall condition is that of ``laplace_boundary``: grounded bottom, zero normal
flux on the top and side walls. The singular half-space part, the power-panel
quadratures and the centred smooth projection are those of the two-ground
corner field (``_laplace_corner_field``), whose bottom is grounded in the same
way; only the smooth image correction (``_laplace_panels.smooth_correction``)
and the grounded plane's cosine series differ. This module is internal; use
``laplace_boundary.solve_grounded_corner_rectangle_edges``.
"""
import numpy as np
from scipy.linalg import cho_factor, cho_solve

from . import _laplace_corner_field as field
from . import _laplace_panels as kernel
from .core import threads as _parallel
from .dense_residual import bounded_dense_residual
from .laplace_corner import power_panel_gram
from .laplace_corner_geometry import prepare_grounded as _prepare_grounded

__all__ = []


def _kernel(cache, targets, sources, width, height, images):
    """``smooth_correction``, reused for bit-identical arguments.

    The interpolation grids and the cluster centre depend on the conductors' extent, not on
    the panel subdivision, so the two extrapolation levels evaluate the same kernels; the key
    holds the exact bytes of every argument, so a reused matrix is the one that would be computed.
    """
    key = (targets.shape, targets.tobytes(), sources.shape, sources.tobytes(), width, height, images)
    if key not in cache:
        cache[key] = kernel.smooth_correction(targets, sources, width, height, images)
    return cache[key]


def _smooth(a, b, grid, projection, width, height, images, cache):
    points = np.concatenate((a, b))
    center = (points.min(axis=0) + points.max(axis=0)) / 2
    matrix = _kernel(cache, grid, grid, width, height, images)
    left = _kernel(cache, grid, center[None], width, height, images)[:, 0]
    right = _kernel(cache, center[None], grid, width, height, images)[0]
    anchor = float(_kernel(cache, center[None], center[None], width, height, images)[0, 0])
    return field.centered_projection(projection, matrix, left, right, anchor)


def _ground(a, p, charges, width, height, modes, order, direction):
    """Cosine coefficients of the grounded bottom's charge for the given panel charges.

    A unit source at (x, y) induces -1 in total on the bottom; its density is
    (1/W)(1 + 2 sum_k cos(k x) cos(k x') cosh(k (H - y)) / cosh(k H)), k = n pi / W,
    written overflow-safe with exponentials of non-positive arguments.
    """
    k = np.arange(1, modes + 1) * np.pi / width
    integrated = np.zeros((modes + 1, len(a)))
    # The denominator does not depend on the source point: evaluated once, same operations.
    denominator = 1 + np.exp(-2 * k[:, None] * height)
    for exponent in np.unique(p):
        mask = p == exponent
        nodes, weights = field.rule(float(exponent), order)
        local = np.zeros((modes + 1, np.count_nonzero(mask)))
        for u, w in zip(nodes, weights):
            x, y = (a[mask] + u * direction[mask]).T
            local[0] += w / width
            ratio = np.exp(-k[:, None] * y) * (1 + np.exp(-2 * k[:, None] * (height - y))) / denominator
            local[1:] += w * 2 / width * np.cos(k[:, None] * x) * ratio
        integrated[:, mask] = local
    return -integrated @ charges


def solve(polygons, *, width, height, panels_per_edge, ground_modes, interpolation_degree, extrapolate,
          extrapolation_stages=3, ground=None):
    """Internal implementation of the grounded-bottom corner-power solve.

    ``ground``, if a list, receives each solved level's bottom cosine coefficients (see
    ``_level``) in solve order; the returned result does not depend on it.
    """
    from .laplace_boundary import RectangleBoundaryEdgesResult, RectangleBoundaryResult
    if not isinstance(polygons, (list, tuple)) or not 1 <= len(polygons) <= 16:
        raise ValueError('polygons must be a list or tuple of 1..16 convex conductor boundaries')
    if not isinstance(extrapolate, (bool, np.bool_)):
        raise ValueError('extrapolate must be True or False')
    if isinstance(extrapolation_stages, (bool, np.bool_)) or extrapolation_stages not in (2, 3):
        raise ValueError('extrapolation_stages must be 2 or 3')
    width, height = kernel.positive(width, 'width'), kernel.positive(height, 'height')
    three = extrapolate and extrapolation_stages == 3
    count = kernel.integer(panels_per_edge, 'panels_per_edge', 32 if three else 16, 256 if extrapolate else 512)
    modes = kernel.integer(ground_modes, 'ground_modes', 64, 4096)
    degree = kernel.integer(interpolation_degree, 'interpolation_degree', 24, 24)
    if count % 2 or modes % 2:
        raise ValueError('panel subdivisions and ground modes must be even')
    if three and count % 4:
        raise ValueError('panels_per_edge must be a multiple of 4 with three extrapolation stages')
    if extrapolate:
        # Admission and the panel budget of the finest level, before any field is assembled.
        _geometry(polygons, width, height, 2 * count)
    cache = {}
    if three:
        # Cancels the 1/n and 1/n**4 terms of the level error: (L(n/2) - 18 L(n) + 32 L(2n)) / 15.
        half = _level(polygons, width, height, count // 2, modes, degree, cache, ground)
    coarse = _level(polygons, width, height, count, modes, degree, cache, ground)
    if not extrapolate:
        return coarse
    fine = _level(polygons, width, height, 2 * count, modes, degree, cache, ground)
    levels = (half, coarse, fine) if three else (coarse, fine)
    for other in levels:
        if not (np.array_equal(coarse.edge_owners, other.edge_owners)
                and np.array_equal(coarse.edge_starts, other.edge_starts)
                and np.array_equal(coarse.edge_ends, other.edge_ends)):
            raise ValueError('corner field edges differ between the extrapolation levels')

    if three:
        def combine(name, a, b, h):
            return (getattr(h, name) - 18 * getattr(a, name) + 32 * getattr(b, name)) / 15
        wholes = (coarse.whole, fine.whole, half.whole)
        edges = (coarse, fine, half)
    else:
        def combine(name, a, b):
            return 2 * getattr(b, name) - getattr(a, name)
        wholes = (coarse.whole, fine.whole)
        edges = (coarse, fine)
    c, f = coarse.whole, fine.whole
    capacitance = combine('capacitance_per_permittivity', *wholes)
    capacitance = (capacitance + capacitance.T) / 2
    np.linalg.cholesky(capacitance)
    parts = combine('current_gram', *wholes)
    integrals = combine('current_integrals', *wholes)
    edge_parts = combine('edge_current_gram', *edges)
    edge_integrals = combine('edge_current_integrals', *edges)
    n = len(capacitance)
    owners = coarse.edge_owners
    combined = np.array([edge_parts[owners == j].sum(axis=0) for j in range(n)])
    partition = max(kernel.entrywise_relative(combined, parts[:n]), *(level.partition_error for level in levels))
    partition_current = float(np.max(abs(np.array([edge_integrals[owners == j].sum(axis=0)
                                                   for j in range(n)]) - integrals[:n])))
    current_error = max(*(w.current_error for w in wholes), partition_current,
                        float(np.max(abs(integrals[:n] - np.eye(n)))),
                        float(np.max(abs(integrals[n] + integrals[:n].sum(axis=0)))))
    field.require(max(partition, current_error), 'extrapolated edge partition/current conservation failed')
    symmetry, _ = field.gram_checks(np.concatenate((parts, edge_parts)))
    whole = RectangleBoundaryResult(
        capacitance, parts, integrals, f.panel_count, max(w.condition_bound for w in wholes),
        max(*(w.reciprocity_error for w in wholes), symmetry), max(w.residual_error for w in wholes),
        current_error, max(w.matrix_refinement_error for w in wholes),
        max(w.ground_refinement_error for w in wholes))
    return RectangleBoundaryEdgesResult(whole, owners, coarse.edge_starts, coarse.edge_ends,
                                        edge_parts, edge_integrals, partition)


def _geometry(polygons, width, height, count):
    """Admitted corner geometry and whether the cluster clears the side and top walls."""
    geometry, clear = _prepare_grounded(polygons, width, height, count)
    if geometry.panel_count > 4096:
        raise ValueError('corner field panel budget exceeds 4096')
    return geometry, clear


def _smooth_boxes(a, b, p, direction, labels, degree, width, height, images, cache):
    """The smooth part on wall-scaled boxes, centred about one point of the whole cluster.

    Each box's panels are projected onto that box's tensor grid with the power-panel rules, and
    block (i, j) is the centred projection of K(x_i, x_j) about the cluster centre c, as the
    one-box path does with one grid: P_i M_ij P_j^T with M_ij = K(x_i, x_j) - K(x_i, c) - K(c, x_j)
    + K(c, c) summed compensated, plus the rank-one terms of K(., c), K(c, .) and K(c, c).
    """
    points = np.concatenate((a, b))
    center = ((points.min(axis=0) + points.max(axis=0)) / 2)[None]
    groups = [np.flatnonzero(labels == label) for label in np.unique(labels)]
    boxes = []
    for group in groups:
        grid, project = field.projection(a[group], b[group], p[group], degree, direction[group])
        if np.max(abs(project.sum(axis=1) - 1)) > 1e-12:
            raise ValueError('interpolant constant moment unresolved')
        left = _kernel(cache, grid, center, width, height, images)[:, 0]
        right = _kernel(cache, center, grid, width, height, images)[0]
        boxes.append((grid, project, left, right))
    anchor = float(_kernel(cache, center, center, width, height, images)[0, 0])
    # The image kernel is symmetric, K(x, y) = K(y, x): each pair of boxes is evaluated once and
    # its transpose serves the mirrored block; left and right stay separate evaluations.
    kernels = {}
    for i, (grid_i, *_) in enumerate(boxes):
        for j in range(i, len(boxes)):
            kernels[i, j] = _kernel(cache, grid_i, boxes[j][0], width, height, images)
    out = np.zeros((len(a), len(a)))
    for i, (rows, (_, project_i, left_i, _)) in enumerate(zip(groups, boxes)):
        first = project_i @ (left_i - anchor)
        for j, (columns, (_, project_j, _, right_j)) in enumerate(zip(groups, boxes)):
            matrix = kernels[i, j] if i <= j else kernels[j, i].T
            mixed = field.mixed_difference(matrix, left_i, right_j, anchor)
            block = project_i @ mixed @ project_j.T
            block += first[:, None]
            block += (project_j @ (right_j - anchor))[None, :]
            block += anchor
            out[np.ix_(rows, columns)] = block
    if not np.isfinite(out).all():
        raise ValueError('smooth projection is not finite')
    return out


def _level(polygons, width, height, count, modes, degree, cache, ground=None):
    """One corner-power solve at ``count`` cubic subdivisions per edge; ``cache`` keeps smooth kernels.

    ``ground``, if a list, receives (order-16 and order-32 cosine coefficients of the bottom's
    current density, normalized width, length unit in m) after this level's checks pass.
    """
    from .laplace_boundary import RectangleBoundaryEdgesResult, RectangleBoundaryResult
    geometry, clear = _geometry(polygons, width, height, count)
    a, b = geometry.normalized_starts, geometry.normalized_ends
    p, owners, faces = geometry.exponents, geometry.owners, geometry.faces
    g = {'anchor': geometry.normalized_anchors,
         'local': geometry.normalized_local_starts,
         'direction': geometry.normalized_directions,
         'starts': geometry.endpoint_ids[:, 0], 'ends': geometry.endpoint_ids[:, 1]}
    direction = g['direction']
    length = np.linalg.norm(direction, axis=1)
    unit, w, h = geometry.length_unit_m, geometry.normalized_width, geometry.normalized_height
    halves = field.half(a, b, p, g)
    matrices, reciprocity = [], []
    # Images of the side walls decay as exp(-pi n w / h): the grounded solver's count.
    images = max(8, int(np.ceil(h / w * np.log(1e14) / np.pi)) + 1)
    # A cluster closer to the side/top walls than its extent is interpolated on boxes no wider
    # than each conductor's wall distance (laplace_boundary's rule); others keep one box.
    labels = None if clear else kernel.wall_labels(a, b, owners, w, h, bottom=False)

    def smooth(d, im):
        # The two interpolation degrees use different grids and kernel keys (worker threads).
        if labels is None:
            grid, project = field.projection(a, b, p, d, direction)
            return _smooth(a, b, grid, project, w, h, im, cache)
        return _smooth_boxes(a, b, p, direction, labels, d, w, h, im, cache)
    smooths = _parallel.ordered_map(lambda args: smooth(*args), ((degree - 4, images), (degree, images + 2)))
    for half_matrix, smooth_matrix in zip(halves, smooths):
        matrix = half_matrix + smooth_matrix
        if not np.isfinite(matrix).all():
            raise ValueError('corner field matrix must be finite')
        reciprocity.append(float(np.max(abs(matrix - matrix.T)) / np.max(abs(matrix))))
        matrices.append((matrix + matrix.T) / 2)
    matrix_error = float(np.max(abs(matrices[0] - matrices[1])) / np.max(abs(matrices[1])))
    field.require(max(matrix_error, *reciprocity), 'corner matrix refinement/reciprocity failed')
    matrix = matrices[1]
    factor = cho_factor(matrix)
    inverse = cho_solve(factor, np.eye(len(a)))
    condition = float(np.linalg.norm(matrix, np.inf) * np.linalg.norm(inverse, np.inf))
    if not np.isfinite(condition) or condition >= 1e10:
        raise ValueError('corner field condition bound exceeded')
    n = len(polygons)
    values = (owners[:, None] == np.arange(n)).astype(float)
    q = cho_solve(factor, 2 * np.pi * values)
    for _ in range(2):
        residual = bounded_dense_residual(matrix, q, 2 * np.pi * values)
        q = q + cho_solve(factor, residual)
    compensated = float(np.max(abs(bounded_dense_residual(matrix, q, 2 * np.pi * values))) / (2 * np.pi))
    capacitance = values.T @ q
    direct = float(np.max(abs(matrix @ q - 2 * np.pi * values)) / (2 * np.pi))
    energy = kernel.entrywise_relative(q.T @ matrix @ q / (2 * np.pi), capacitance)
    cap_reciprocity = kernel.entrywise_relative(capacitance, capacitance.T)
    field.require(max(compensated, direct, energy, cap_reciprocity), 'corner capacitance consistency failed')
    capacitance = (capacitance + capacitance.T) / 2
    np.linalg.cholesky(capacitance)
    currents = q @ np.linalg.inv(capacitance)
    gram = np.array([power_panel_gram(l * unit, exponent) for l, exponent in zip(length, p)])
    face_parts = np.array([currents[faces == j].T @ (currents[faces == j] * gram[faces == j, None])
                           for j in np.unique(faces)])
    whole_parts = np.array([currents[owners == j].T @ (currents[owners == j] * gram[owners == j, None])
                            for j in range(n)])
    integrals = np.array([currents[owners == j].sum(axis=0) for j in range(n)])
    face_integrals = np.array([currents[faces == j].sum(axis=0) for j in np.unique(faces)])
    coefficients = _parallel.ordered_map(lambda order: _ground(a, p, currents, w, h, modes, order, direction), (16, 32))

    def plane(c):
        return w / unit * (np.outer(c[0], c[0]) + .5 * c[1:].T @ c[1:])
    bottom = plane(coefficients[1])
    ground_error = kernel.entrywise_relative(plane(coefficients[0]), bottom)
    mode_error = kernel.entrywise_relative(plane(coefficients[1][:modes // 2 + 1]), bottom)
    ground_integral = w * coefficients[1][0]
    current_error = max(float(np.max(abs(integrals - np.eye(n)))),
                        float(np.max(abs(ground_integral + integrals.sum(axis=0)))))
    field.require(max(ground_error, mode_error, current_error),
                  'corner ground refinement/current conservation failed')
    if ground is not None:
        ground.append((coefficients, w, unit))
    first = np.r_[0, np.flatnonzero(faces[1:] != faces[:-1]) + 1]
    last = np.r_[first[1:] - 1, len(faces) - 1]
    edge_owners = owners[first]
    combined = np.array([face_parts[edge_owners == j].sum(axis=0) for j in range(n)])
    integrated = np.array([face_integrals[edge_owners == j].sum(axis=0) for j in range(n)])
    partition = kernel.entrywise_relative(combined, whole_parts)
    partition_current = float(np.max(abs(integrated - integrals)))
    field.require(max(partition, partition_current), 'corner edge partition failed')
    all_parts = np.concatenate((whole_parts, bottom[None]))
    all_integrals = np.concatenate((integrals, ground_integral[None]))
    symmetry, _ = field.gram_checks(np.concatenate((all_parts, face_parts)))
    whole = RectangleBoundaryResult(
        capacitance, all_parts, all_integrals, len(a), condition,
        max(*reciprocity, cap_reciprocity, symmetry), max(direct, compensated, energy),
        max(current_error, partition_current), matrix_error, max(ground_error, mode_error))
    return RectangleBoundaryEdgesResult(whole, edge_owners, g['anchor'][first] * unit, g['anchor'][last] * unit,
                                        face_parts, face_integrals, partition)
