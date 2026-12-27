# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Broad-phase contact search: the points that lie in axis-aligned boxes, through a uniform grid.

Private. A contact pass needs, for every face of one surface, the nodes of the other surface that can come near
it within a step. Each face gives a capture box (its bounding box at the start and the end of the step, inflated
by the largest motion and a tolerance), and this module finds every (point, box) pair with the point inside the
closed box. It does no geometry beyond that: the closest points and gaps are the caller's.

Method (a bucket search, as in the contact literature):

- The grid cell is a cube of edge ``cell`` >= the largest box extent along any axis, so a box covers at most two
  cells along each axis, eight in all.
- The points are sorted once by the integer key of their cell. Each box looks up the point ranges of its cells
  with a binary search on the sorted keys, and the candidates are then tested exactly against the box.
- Cost: sorting the N points is O(N log N); each box costs O(log N) plus its candidates. For quasi-uniform
  surfaces, with boxes of about one cell, the candidates per box are bounded and the total is about linear.
  A graded surface, whose largest box sets the cell, puts more points in a cell; ``cell`` can then be given
  smaller (boxes then span more cells, which the search handles, at the cost of more lookups).
- Memory: the candidates are tested ``CANDIDATES`` at a time, so their number costs time and not memory. Where the
  pairs themselves are many and few of them are needed, ``pairs_in_parts`` hands them over part by part.

Everything is vectorised with NumPy: no Python loop over points or boxes. The result is sorted by (box, point),
so it does not depend on the order of the cells or on the sort's tie breaking.
"""

from __future__ import annotations

import numpy as np

__all__ = ["boxes_of_triangles", "brute_force_pairs", "in_order", "pairs_in_parts", "points_in_boxes"]

#: candidate pairs tested at once, about 0.1 GB: one table of all of them took 5.25 GB for two graded balls
CANDIDATES = 2**20


def _checked(name, value, columns):
    a = np.asarray(value, dtype=float)
    if a.ndim != 2 or a.shape[1] != columns:
        raise ValueError(f"{name} must be an (n, {columns}) array, got shape {a.shape}")
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be finite")
    return a


def boxes_of_triangles(vertices, triangles, *, moved=None, inflation=0.0, penetration=0.0):
    """Capture boxes (lo, hi), each (F, 3), of triangles (F, 3) of vertex indices.

    The box of a triangle covers its corners at ``vertices`` (N, 3) and, if given, at ``moved`` (N, 3) (the end of
    the step), and is inflated on every side by ``inflation`` >= 0 (the largest motion in the step and a tolerance)
    plus ``penetration`` >= 0, the largest current penetration of any pair: a node already inside the body by
    that depth stays within its face's box (deformable-contact amendment 1, change 8).
    """
    x = _checked("vertices", vertices, 3)
    tri = np.asarray(triangles)
    if tri.ndim != 2 or tri.shape[1] != 3 or not np.issubdtype(tri.dtype, np.integer):
        raise ValueError("triangles must be an (F, 3) integer array")
    if tri.size and (tri.min() < 0 or tri.max() >= len(x)):
        raise ValueError("triangles index vertices out of range")
    if not np.isfinite(inflation) or inflation < 0:
        raise ValueError("inflation must be a finite number >= 0")
    if not np.isfinite(penetration) or penetration < 0:
        raise ValueError("penetration must be a finite number >= 0")
    inflation = float(inflation) + float(penetration)
    corners = x[tri]
    if moved is not None:
        y = _checked("moved", moved, 3)
        if y.shape != x.shape:
            raise ValueError("moved must have the shape of vertices")
        corners = np.concatenate([corners, y[tri]], axis=1)
    return corners.min(axis=1) - inflation, corners.max(axis=1) + inflation


def brute_force_pairs(points, lo, hi):
    """The reference: every (box, point) pair with lo <= point <= hi componentwise, by testing all pairs.
    Returns (box indices, point indices), sorted by box then point."""
    p = _checked("points", points, 3)
    lo, hi = _checked("lo", lo, 3), _checked("hi", hi, 3)
    if not len(p) or not len(lo):
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    inside = np.all((p[None, :, :] >= lo[:, None, :]) & (p[None, :, :] <= hi[:, None, :]), axis=2)
    box, point = np.nonzero(inside)
    return box.astype(np.int64), point.astype(np.int64)


def points_in_boxes(points, lo, hi, *, cell=None, count=False):
    """Every (box, point) pair with lo <= point <= hi componentwise (closed boxes), through a uniform grid.

    points (N, 3), lo and hi (B, 3) with lo <= hi. ``cell`` is the grid edge (m); by default the largest box extent
    along any axis. It is raised to at least 2^-20 of the span of the data (so zero-size boxes work and the cell
    keys fit in 64 bits) and to at least a sixteenth of the largest box (at most 17 cells per axis per box). Returns (box indices, point indices)
    as int64 arrays sorted by box then point: the same pairs as brute_force_pairs, exactly. With ``count=True``
    a third value is the number of (box, point) candidates tested exactly, the measure of the search's work.
    """
    empty = np.zeros(0, dtype=np.int64)
    boxes, found, tested = [empty], [empty], 0
    for box, point, candidates in pairs_in_parts(points, lo, hi, cell=cell):
        boxes.append(box)
        found.append(point)
        tested += candidates
    out = in_order(np.concatenate(boxes), np.concatenate(found))
    return (*out, tested) if count else out


def in_order(box, point, *more):
    """The pairs of ``pairs_in_parts``, put together, sorted by box then point, with the values of each in ``more``."""
    # a point is in exactly one cell, and a box's cells are distinct, so no pair repeats; sort for determinism
    order = np.lexsort((point, box))
    return tuple(a[order] for a in (box, point, *more))


def pairs_in_parts(points, lo, hi, *, cell=None):
    """The pairs of ``points_in_boxes`` as they are found, (box indices, point indices, candidates tested) at a time, each from
    about CANDIDATES candidates: for a caller that needs few of many pairs and drops the others part by part. The pairs of a
    box can come in several parts; ``in_order`` puts what is kept into the order of ``points_in_boxes``."""
    p = _checked("points", points, 3)
    lo, hi = _checked("lo", lo, 3), _checked("hi", hi, 3)
    if lo.shape != hi.shape:
        raise ValueError("lo and hi must have the same shape")
    if np.any(lo > hi):
        raise ValueError("every box needs lo <= hi")
    if not len(p) or not len(lo):
        return
    extent = float(np.max(hi - lo))
    origin = np.minimum(p.min(axis=0), lo.min(axis=0))
    span = float(np.max(np.maximum(p.max(axis=0), hi.max(axis=0)) - origin))
    # at most 2^20 cells along an axis, so the cell keys fit in 64 bits; a larger cell never changes the pairs
    floor = max(span, 1e-300)*(1.0 + 1e-9)/2.0**20
    if cell is None:
        cell = extent
    elif not np.isfinite(cell) or cell <= 0:
        raise ValueError("cell must be a finite number > 0")
    # and at least a sixteenth of the largest box, so that a box covers at most 17 cells along an axis
    cell = max(float(cell), floor, extent/16.0)
    # integer cells; the box cell ranges are taken from the same floor so that a point on a box face is counted
    # in a cell the box covers
    ip = np.floor((p - origin)/cell).astype(np.int64)
    ilo = np.floor((lo - origin)/cell).astype(np.int64)
    ihi = np.floor((hi - origin)/cell).astype(np.int64)
    dims = np.maximum(ip.max(axis=0), ihi.max(axis=0)) + 1

    def key(i):
        return (i[..., 0]*dims[1] + i[..., 1])*dims[2] + i[..., 2]

    order = np.argsort(key(ip), kind="stable")
    sorted_keys = key(ip)[order]
    # the cells of each box: the box covers ihi - ilo + 1 cells along each axis
    counts = ihi - ilo + 1
    per_box = np.prod(counts, axis=1)
    box_of_cell = np.repeat(np.arange(len(lo)), per_box)
    # the offset of each cell within its box, decoded from a running index
    first = np.concatenate([[0], np.cumsum(per_box)[:-1]])
    local = np.arange(int(per_box.sum())) - np.repeat(first, per_box)
    c = counts[box_of_cell]
    off = np.stack([local//(c[:, 1]*c[:, 2]), (local//c[:, 2]) % c[:, 1], local % c[:, 2]], axis=1)
    cells = key(ilo[box_of_cell] + off)
    start = np.searchsorted(sorted_keys, cells, side="left")
    stop = np.searchsorted(sorted_keys, cells, side="right")
    n = stop - start
    if not n.sum():
        return
    # expand every (cell, point in that cell) candidate, then test it against its box exactly; about CANDIDATES at a time,
    # as a mesh much finer in one place puts most points into a few cells of the largest box's size
    through = np.cumsum(n)
    cuts = np.unique(np.searchsorted(through, np.arange(CANDIDATES, int(through[-1]), CANDIDATES), side="left") + 1)
    for part in np.split(np.arange(len(cells)), cuts):
        m = n[part]
        which = np.repeat(part, m)
        rank = np.arange(len(which)) - np.repeat(np.cumsum(m) - m, m)
        point = order[start[which] + rank]
        box = box_of_cell[which]
        keep = np.all((p[point] >= lo[box]) & (p[point] <= hi[box]), axis=1)
        yield box[keep].astype(np.int64), point[keep].astype(np.int64), len(which)
