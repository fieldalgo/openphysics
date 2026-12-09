# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Homogeneous 2D Laplace boundary panels in a grounded rectangle.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

Use ``solve_grounded_rectangle`` explicitly; this does not change the P1
volume electrostatics API. Coordinates are metres. The returned capacitance
is divided by homogeneous absolute permittivity, and is dimensionless.
"""
from dataclasses import dataclass

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from . import _laplace_panels as kernel


@dataclass(frozen=True)
class RectangleBoundaryResult:
    """Read-only snapshots; surface order is input conductors then ground.

    ``capacitance_per_permittivity`` maps conductor voltage to charge divided
    by permittivity. ``current_gram[k]`` is integral(j_i*j_j ds) in 1/metre
    for unit integrated current on conductor i, with grounded return current.
    These are homogeneous static boundary factors, not frequency-domain loss.
    ``smooth_interpolation_boxes`` is 1 for a conductor cluster at least its
    own extent from the side/top walls; closer clusters use wall-scaled boxes.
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
    smooth_interpolation_boxes: int = 1

    def __post_init__(self):
        for name in ("capacitance_per_permittivity", "current_gram", "current_integrals"):
            value = np.asarray(getattr(self, name), dtype=float)
            # An immutable bytes owner also prevents re-enabling writes.
            frozen = np.frombuffer(value.tobytes(), dtype=float).reshape(value.shape)
            object.__setattr__(self, name, frozen)


_positive = kernel.positive


_integer = kernel.integer


_cross = kernel.cross


def _admit(polygons, width, height, count):
    if not isinstance(polygons, (list, tuple)) or not 1 <= len(polygons) <= 16:
        raise ValueError("polygons must be a list or tuple of 1..16 convex conductor boundaries")
    unit = max(width, height)
    w, h = width / unit, height / unit
    if not .25 <= w / h <= 4:
        raise ValueError("width/height must lie in [0.25, 4]")
    accepted = []
    vertices = 0
    tolerance = 128 * np.finfo(float).eps
    for polygon in polygons:
        raw = np.asarray(polygon)
        if raw.ndim != 2 or raw.shape[1] != 2 or raw.shape[0] < 3:
            raise ValueError("each polygon needs at least three 2D vertices without a closing duplicate")
        vertices += len(raw)
        if vertices * count > 2048:
            raise ValueError("total boundary panel count exceeds 2048")
        if raw.dtype.kind not in "fiu" or not np.all(np.isfinite(raw)):
            raise ValueError("polygon coordinates must be finite real numbers")
        points = np.asarray(raw, dtype=float) / unit
        if np.any(points <= 0) or np.any(points[:, 0] >= w) or np.any(points[:, 1] >= h):
            raise ValueError("conductors must lie strictly inside the rectangle")
        edges = np.roll(points, -1, axis=0) - points
        lengths = np.linalg.norm(edges, axis=1)
        if np.any(lengths <= tolerance):
            raise ValueError("polygon edge is unresolved at the domain scale")
        turns = _cross(edges, np.roll(edges, -1, axis=0))
        turn_scale = lengths * np.roll(lengths, -1)
        if np.all(turns < -tolerance * turn_scale):
            points = points[::-1].copy()
            edges = np.roll(points, -1, axis=0) - points
            lengths = np.linalg.norm(edges, axis=1)
        elif not np.all(turns > tolerance * turn_scale):
            raise ValueError("polygons must be strictly convex, without collinear edges")
        # Local turns alone also admit star polygons; every vertex must lie
        # in every oriented edge's closed interior half-plane.
        distances = _cross(edges[:, None], points[None] - points[:, None]) / lengths[:, None]
        if np.any(distances < -tolerance):
            raise ValueError("polygon boundary must be simple and convex")
        accepted.append(points.copy())
    for i, first in enumerate(accepted):
        for second in accepted[i + 1:]:
            separated = False
            for polygon in (first, second):
                edge = np.roll(polygon, -1, axis=0) - polygon
                normals = np.column_stack((-edge[:, 1], edge[:, 0]))
                normals /= np.linalg.norm(normals, axis=1)[:, None]
                p, q = first @ normals.T, second @ normals.T
                if np.any(p.max(axis=0) < q.min(axis=0) - tolerance) or np.any(q.max(axis=0) < p.min(axis=0) - tolerance):
                    separated = True
            if not separated:
                raise ValueError("conductor boundaries must be disjoint and separated")
    points = np.concatenate(accepted)
    lower, upper = points.min(axis=0), points.max(axis=0)
    clear = bool(min(lower[0], w - upper[0], h - upper[1]) >= np.max(upper - lower))
    if not clear and kernel.wall_box_count(accepted, w, h, bottom=False) > kernel.WALL_BOXES:
        raise ValueError("conductors are too close to the side/top walls for wall-scaled interpolation")
    return accepted, unit, w, h, clear


_relative = kernel.relative


def solve_grounded_rectangle(polygons, *, width, height, panels_per_edge=32, ground_modes=512,
                             interpolation_degree=10):
    """Solve convex closed conductors over a grounded bottom in a rectangle.

    Side/top normal flux is zero. All lengths are metres. Each polygon is a
    real (n,2) vertex array, implicitly closed. No touching, nested, concave
    or zero-thickness conductors are accepted. A cluster closer to the side/top
    walls than its own extent is interpolated on wall-scaled boxes (at most
    256; closer conductors are refused). There are at most
    16 conductors and 2048 total panels, with cubic endpoint grading on each
    edge. Width/height is in [0.25,4]. The total height includes all material
    layers when this homogeneous kernel is composed with a dielectric model.

    interpolation_degree explicitly selects 10, 12, 14 or 16 (default 10).
    Compare degree-2 with degree; never change the requested degree silently.
    Quadrature/interpolation and ground Fourier refinement must agree to
    1e-10; these checks do not replace panel and outer-domain convergence.
    Ill-conditioned or unresolved inputs raise ValueError without fallback.
    """
    return _rectangle_result(polygons, width=width, height=height, panels_per_edge=panels_per_edge,
                             ground_modes=ground_modes, interpolation_degree=interpolation_degree)[0]


def _rectangle_result(polygons, *, width, height, panels_per_edge, ground_modes, interpolation_degree):
    """The one checked solve; the panel currents are kept for the optional edge output."""
    width, height = _positive(width, "width"), _positive(height, "height")
    count = _integer(panels_per_edge, "panels_per_edge", 1, 256)
    modes = _integer(ground_modes, "ground_modes", 64, 4096)
    degree = _integer(interpolation_degree, "interpolation_degree", 10, 16)
    if degree % 2:
        raise ValueError("interpolation_degree must be one of 10, 12, 14, 16")
    polygons, unit, w, h, clear = _admit(polygons, width, height, count)
    a, b, owners = kernel.panels(polygons, count, "cubic")
    length = np.linalg.norm(b - a, axis=1)
    if np.any(length <= 128 * np.finfo(float).eps):
        raise ValueError("graded panel length is unresolved at the domain scale")
    images = max(8, int(np.ceil((h / w) * np.log(1e14) / np.pi)) + 1)
    # A cluster closer to the walls than its extent is interpolated on boxes no
    # wider than each conductor's wall distance; others keep the one-box path.
    labels = None if clear else kernel.wall_labels(a, b, owners, w, h, bottom=False)
    coarse, _ = kernel.matrix(a, b, w, h, degree=degree - 2, order=6, images=images, labels=labels)
    matrix, reciprocity = kernel.matrix(a, b, w, h, degree=degree, order=8, images=images + 2, labels=labels)
    matrix_error = _relative(coarse, matrix)
    if not np.isfinite(matrix_error) or matrix_error > 1e-10:
        raise ValueError("boundary matrix quadrature/interpolation did not converge")
    try:
        factor = cho_factor(matrix)
        inverse = cho_solve(factor, np.eye(len(a)))
        condition = float(np.linalg.norm(matrix, np.inf) * np.linalg.norm(inverse, np.inf))
        if not np.isfinite(condition) or condition >= 1e10:
            raise ValueError("boundary matrix condition bound exceeded")
        values = (owners[:, None] == np.arange(len(polygons))[None]).astype(float)
        charges = cho_solve(factor, 2 * np.pi * values)
        residual = _relative(matrix @ charges, 2 * np.pi * values)
        capacitance = values.T @ charges
        capacitance_reciprocity = _relative(capacitance, capacitance.T)
        if max(residual, capacitance_reciprocity) > 1e-10:
            raise ValueError("boundary solve residual or capacitance reciprocity exceeded")
        capacitance = (capacitance + capacitance.T) / 2
        np.linalg.cholesky(capacitance)
        current = np.linalg.solve(capacitance.T, charges.T).T
    except np.linalg.LinAlgError as exc:
        raise ValueError("boundary system must be positive definite and nonsingular") from exc
    parts, integrated = [], []
    for i in range(len(polygons)):
        use = owners == i
        j = current[use]
        parts.append(j.T @ (j / length[use, None]) / unit)
        integrated.append(j.sum(axis=0))
    ground_coarse = kernel.ground_part(a, b, current, w, h, modes=modes, order=6)
    ground = kernel.ground_part(a, b, current, w, h, modes=2 * modes, order=8)
    ground_error = _relative(ground_coarse, ground)
    if not np.isfinite(ground_error) or ground_error > 1e-10:
        raise ValueError("ground Fourier/quadrature refinement did not converge")
    parts.append(ground / unit)
    integrated.append(-current.sum(axis=0))
    integrated = np.asarray(integrated)
    expected = np.vstack((np.eye(len(polygons)), -np.ones((1, len(polygons)))))
    current_error = float(np.max(abs(integrated - expected)))
    if current_error > 1e-10 or not np.all(np.isfinite(parts)):
        raise ValueError("boundary currents must be finite and conserved")
    return RectangleBoundaryResult(
        capacitance, np.asarray(parts), integrated, len(a), condition,
        max(reciprocity, capacitance_reciprocity), residual, current_error,
        matrix_error, ground_error, 1 if labels is None else int(labels.max() + 1),
    ), {"current": current, "a": a, "b": b, "owners": owners, "unit": unit, "count": count}


@dataclass(frozen=True)
class RectangleBoundaryEdgesResult:
    """Whole surfaces and each conductor's straight-edge decomposition.

    The fields are those of the two-ground edges result. Edges follow conductor
    order and each conductor's admitted counter-clockwise boundary; a clockwise
    input is reversed and the first vertex is not otherwise moved. Endpoints are
    in metres, Gram entries in 1/metre and signed integrals dimensionless, for
    unit integrated conductor currents. The grounded bottom is not split: it
    stays the last surface of ``whole``.
    """

    whole: RectangleBoundaryResult
    edge_owners: np.ndarray
    edge_starts: np.ndarray
    edge_ends: np.ndarray
    edge_current_gram: np.ndarray
    edge_current_integrals: np.ndarray
    partition_error: float

    def __post_init__(self):
        kernel.freeze_edges(self)


@dataclass(frozen=True)
class RectangleBoundaryGroundBandsResult:
    """A grounded-bottom edges result and its bottom split into bands along x.

    ``edges`` is the edges result of the same solve, bit for bit. Band k spans
    ``band_starts[k]``..``band_ends[k]`` (m), left to right, covering the bottom.
    ``band_current_gram[k]`` is integral over the band of j_i*j_j dx (1/m) and
    ``band_current_integrals[k]`` integral of j_i dx (dimensionless) for unit
    integrated current on conductor i; the bands of conductor i sum to -1.
    ``band_partition_error`` is the larger of the bands' Gram sum against the
    whole bottom (entrywise, relative to sqrt(G_ii G_jj) of the whole bottom) and
    their current sum (absolute); ``band_refinement_error`` the largest band
    change between the Fourier/quadrature levels the solver already compares,
    relative to the band's sqrt(G_ii G_jj).
    """

    edges: RectangleBoundaryEdgesResult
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


def solve_grounded_rectangle_edges(polygons, *, width, height, panels_per_edge=32, ground_modes=512,
                                   interpolation_degree=10):
    """Add straight-edge currents to one :func:`solve_grounded_rectangle` solve.

    The domain, admission rules, defaults and whole-surface checks are those of
    :func:`solve_grounded_rectangle`, and ``whole`` is its result bit for bit.
    Each edge Gram is summed from that solve's panel currents on the edge. Edge
    sums must reproduce each whole conductor at entrywise relative 1e-10, without
    a diagonal floor; signed sums and scaled symmetry/PSD checks also use 1e-10.
    Failure raises ValueError, without fallback. These consistency checks are not
    convergence estimates: an edge Gram converges more slowly with panels than a
    whole conductor's, because the corner density is split between two edges.
    """
    whole, raw = _rectangle_result(polygons, width=width, height=height, panels_per_edge=panels_per_edge,
                                   ground_modes=ground_modes, interpolation_degree=interpolation_degree)
    n = len(whole.capacitance_per_permittivity)
    return RectangleBoundaryEdgesResult(whole, *kernel.edge_currents(
        raw['current'], raw['a'], raw['b'], raw['owners'], raw['count'], raw['unit'],
        whole.current_gram[:n], whole.current_integrals[:n]))


def solve_grounded_corner_rectangle_edges(polygons, *, width, height, panels_per_edge=64, ground_modes=512,
                                          interpolation_degree=24, extrapolate=True, extrapolation_stages=3):
    """Explicit corner-power field over a grounded bottom, with straight-edge currents.

    The wall condition is that of :func:`solve_grounded_rectangle`: grounded
    bottom, zero normal flux on the top and side walls; coordinates are
    metres. Admission is that solver's (1..16 convex, disjoint conductors,
    width/height in [0.25,4]) and the conductor cluster must be at least its own
    extent away from the side and top walls (one interpolation box).

    Each edge has even cubic subdivisions 16..512 (``panels_per_edge``), the
    first and last four merged into one corner-power panel each, so n-6 panels
    per edge, at most 4096 panels. The corner density is p*u**(p-1), with
    p = pi/(2*pi - interior angle); interior panels are constant. The squared-
    current moments of the normalized densities are integrated exactly per
    edge. ``interpolation_degree`` is fixed at 24 and checked against 20 with
    two more side-wall images; ``ground_modes`` is the even Fourier count of the
    bottom's current, checked against half that count, and the power quadrature
    of the bottom compares orders 16 and 32. Two residual corrections precede
    unit-current normalization. Internal refinement, reciprocity, conservation,
    energy, edge partition and PSD checks use 1e-10 and condition < 1e10.
    Failure raises ValueError, without fallback. These gates do not estimate
    discretization or outer-domain error.

    With ``extrapolate`` (the default) and ``extrapolation_stages=3`` (the
    default) the solve is repeated at n/2 and 2n subdivisions (so n is a multiple
    of 4 in 32..256) and every capacitance, Gram and signed-integral entry is
    returned as (value(n/2) - 18*value(n) + 32*value(2n)) / 15, which cancels
    the 1/n and 1/n**4 terms of the level error. The constant panels next to
    the corner panel leave a first-order error in the wide faces' squared
    density; on the bottom face of a ground strip next to a signal, a
    faster-decaying term of the opposite sign is still large at 64 and the
    two-level combination leaves about 1e-3 of such small entries.
    ``extrapolation_stages=2`` returns 2*value(2n) - value(n) (n in 16..256),
    the default before this argument existed, unchanged bit for bit. The
    combined result is checked again (symmetry, PSD, conservation, edge
    partition at 1e-10); ``panel_count`` is that of the 2n solve, and the other
    gates report the largest over the solves; a combination that is not
    positive semidefinite is refused, not repaired (possible at coarse n where a
    face Gram is nearly rank one). ``extrapolate=False`` returns the single
    solve at n and ignores ``extrapolation_stages``. Volume comparison
    (openphysics-lab, grounded corner near-wall accuracy study): see the
    package documentation, panel electrostatics, for the measured accuracy of
    both combinations.

    Return the :class:`RectangleBoundaryEdgesResult` contract of
    :func:`solve_grounded_rectangle_edges`; the bottom is the last surface of
    ``whole`` and is not split. A corner exponent is valid only in a homogeneous
    exterior medium; metal/dielectric interface corners and finite-metal
    diffusion are not modelled. Other solvers, their resolutions and defaults
    are unchanged.
    """
    from ._laplace_grounded_corner_field import solve
    try:
        return solve(polygons, width=width, height=height, panels_per_edge=panels_per_edge,
                     ground_modes=ground_modes, interpolation_degree=interpolation_degree, extrapolate=extrapolate,
                     extrapolation_stages=extrapolation_stages)
    except np.linalg.LinAlgError as exc:
        raise ValueError('corner boundary system must be positive definite and nonsingular') from exc


def solve_grounded_rectangle_ground_bands(polygons, *, width, height, ground_breaks, panels_per_edge=32,
                                          ground_modes=512, interpolation_degree=10):
    """:func:`solve_grounded_rectangle_edges` with the grounded bottom split into x bands.

    ``ground_breaks`` are 1..64 strictly increasing x positions in metres strictly inside
    (0, width); they split the bottom into len+1 bands, left to right. The bottom's current
    density is the solver's own cosine series (the one its whole-bottom Gram sums by
    Parseval, at twice ``ground_modes`` and Gauss order 8); each band's Gram and signed
    integral are that series integrated over the band in closed form, with no further
    approximation. ``edges`` is the :func:`solve_grounded_rectangle_edges` result of the same
    arguments, bit for bit. Bands must sum to the whole bottom (Gram entrywise within 1e-12
    of the whole bottom's sqrt(G_ii G_jj), currents within 1e-12), agree with the solver's
    coarse series (``ground_modes``, order 6) within 1e-10 of each band's own scale, and be
    symmetric and positive semidefinite (1e-10 of the trace). Failure raises ValueError.
    Return :class:`RectangleBoundaryGroundBandsResult`.
    """
    from ._laplace_ground_bands import breaks_m, constant
    breaks = breaks_m(ground_breaks, _positive(width, "width"))
    whole, raw = _rectangle_result(polygons, width=width, height=height, panels_per_edge=panels_per_edge,
                                   ground_modes=ground_modes, interpolation_degree=interpolation_degree)
    n = len(whole.capacitance_per_permittivity)
    edges = RectangleBoundaryEdgesResult(whole, *kernel.edge_currents(
        raw['current'], raw['a'], raw['b'], raw['owners'], raw['count'], raw['unit'],
        whole.current_gram[:n], whole.current_integrals[:n]))
    return constant(edges, dict(raw, height=_positive(height, "height")), breaks,
                    width=_positive(width, "width"), ground_modes=ground_modes)


def solve_grounded_corner_rectangle_ground_bands(polygons, *, width, height, ground_breaks, panels_per_edge=64,
                                                 ground_modes=512, interpolation_degree=24, extrapolate=True,
                                                 extrapolation_stages=3):
    """:func:`solve_grounded_corner_rectangle_edges` with the grounded bottom split into x bands.

    ``ground_breaks`` as in :func:`solve_grounded_rectangle_ground_bands`. Each solved level's
    bands come from its order-32 cosine coefficients, checked against order 16 and against
    half of ``ground_modes`` within 1e-10 of each band's scale, and are combined with the
    level weights of the edges result ((L(n/2) - 18 L(n) + 32 L(2n))/15, 2 L(2n) - L(n), or
    the single solve). The combined bands are checked like the constant-panel bands (sum
    against the whole bottom at 1e-12, symmetry and PSD at 1e-10); a combination that is not
    positive semidefinite is refused. ``edges`` is the
    :func:`solve_grounded_corner_rectangle_edges` result of the same arguments, bit for bit.
    """
    from ._laplace_ground_bands import corner
    try:
        return corner(polygons, width=width, height=height, ground_breaks=ground_breaks,
                      panels_per_edge=panels_per_edge, ground_modes=ground_modes,
                      interpolation_degree=interpolation_degree, extrapolate=extrapolate,
                      extrapolation_stages=extrapolation_stages)
    except np.linalg.LinAlgError as exc:
        raise ValueError('corner boundary system must be positive definite and nonsingular') from exc


# Public names of helpers shared with other galerkin panel modules (tests/galerkin/test_layers.py).
admit = _admit
