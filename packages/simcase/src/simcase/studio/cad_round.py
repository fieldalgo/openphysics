# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Prepares a volume mesh for second-order elements whose edges follow the CAD's round faces.

A tetrahedron with two faces on the skin turns inside out where the two curved triangles, at a point of their common edge,
open to 180 degrees or more on its side: along that edge its volume element is the product of the two triangles' tangents.
Two triangles of one round face do so at any element size, and so do two faces that meet without a corner. Only the skin
decides it: no place of the nodes inside helps. The edge joining the other two nodes (the chord) runs inside the body. A node
on the chord cuts every tetrahedron round it in two, and neither half has both faces.

A triangle of a flat face can also turn over by itself: beside a round hole, where a corner at the arc is narrower than the arc's end
tangent, about half the arc's angle. ``unfold`` cuts such triangles anew, on the faces the mesher triangulates; it comes first. Last,
``thicken`` works on what is still thin, or turned over by an arc among its own edges.

``split`` adds the nodes on the chords. Faces, contacts, their triangles and the given nodes stay as they are, and a tetrahedron that is not
round such a chord is not changed. A chord that is itself an edge of the skin, and one no place on which leaves every new
tetrahedron a volume, stays; it is counted.

Decisions use Python and numpy floats in explicit formulas and a sorted order, not LAPACK, BLAS or trigonometric functions,
so that they do not depend on the platform's libraries.
"""
import itertools
import math

import numpy as np

from .cad_flat import volume6

#: where a node is tried: these shares of the way from the chord's middle to the middle of the other nodes round it
INWARD = tuple(0.05 * i for i in range(19))
#: how close to 180 degrees, in degrees, the opening of two curved triangles may come: nearer, the element is all but flat there
MARGIN = 1.0
#: the opening is taken at both ends of the common edge and at this many less one places between
ALONG = 8
_COS, _SIN = 0.9998476951563913, 0.01745240643728351       # of MARGIN
_PAIRS = tuple(itertools.combinations(range(4), 2))
_FACES = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])


def _codes(rows, n):
    """One integer for each sorted row of node numbers below ``n``."""
    rows = np.sort(np.asarray(rows, dtype=np.int64), axis=1)
    if n >= 2_000_000:                                     # n ** 3 must fit in 63 bits
        raise ValueError("Too many nodes.")
    code = rows[:, 0]
    for k in range(1, rows.shape[1]):
        code = code * n + rows[:, k]
    return code


def same_outside(before, after, were, now):
    """Whether the mesh ``after`` has the outside of ``before``: every triangle lies in one or two tetrahedra, every facet triangle ``now``
    is one of them, and the triangles in one tetrahedron differ from those before only by facet triangles cut anew (``were`` to ``now``)."""
    before, after = np.asarray(before, dtype=np.int64), np.asarray(after, dtype=np.int64)
    n = int(max(before.max(), after.max())) + 1
    code = lambda t: np.unique(_codes(np.asarray(t, dtype=np.int64).reshape(-1, 3), n))
    faces = lambda cells: np.unique(np.concatenate([_codes(cells[:, f], n) for f in _FACES]), return_counts=True)
    (was, old), (is_, new) = faces(before), faces(after)
    were, now = code(were), code(now)
    if new.max() > 2 or not np.isin(now, is_).all():
        return False
    old, new = was[old == 1], is_[new == 1]
    gone, come = np.setdiff1d(old, new), np.setdiff1d(new, old)
    return bool(np.isin(gone, np.setdiff1d(were, now)).all() and np.isin(come, np.setdiff1d(now, were)).all())


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def chords(nodes, cells, triangles, middles):
    """``(cell, a, b)`` for each tetrahedron with two faces among ``triangles`` that open to ``180 - MARGIN`` degrees or more
    when curved: its chord ``a b``, a < b. ``middles`` gives the point of each curved edge, ``{(a, b): point}`` with a < b; an
    edge without one is straight."""
    if not middles:
        return []
    nodes, cells = np.asarray(nodes, dtype=float), np.asarray(cells, dtype=np.int64)
    n = len(nodes)
    skin = np.unique(_codes(triangles, n))
    on = np.stack([np.isin(_codes(cells[:, f], n), skin) for f in _FACES], axis=1)
    pairs = [(i, p, q) for p, q in _PAIRS for i in np.flatnonzero(on[:, p] & on[:, q]).tolist()]
    # the nodes of each pair of faces: the common edge r s, then the other corners p and q, turned so that r s p q is positive
    rows = []
    for i, p, q in pairs:
        r, s = (k for k in range(4) if k not in (p, q))
        c = cells[i].tolist()
        order = (r, s, p, q)
        if sum(order[j] > order[k] for j, k in _PAIRS) % 2:
            r, s = s, r
        rows.append((c[r], c[s], c[p], c[q]))
    rows = [(k, v) for k, v in zip(pairs, rows)
            if any(tuple(sorted((v[j], v[m]))) in middles for j, m in _PAIRS if (j, m) != (2, 3))]
    if not rows:
        return []
    v = np.array([row for _, row in rows], dtype=np.int64)

    def middle(j, k):
        out = 0.5 * (nodes[v[:, j]] + nodes[v[:, k]])
        for i, (a, b) in enumerate(np.sort(v[:, [j, k]], axis=1).tolist()):
            if (a, b) in middles:
                out[i] = middles[a, b]
        return out.T
    r, s, p, q = (nodes[v[:, k]].T for k in range(4))
    rs, rp, sp, rq, sq = middle(0, 1), middle(0, 2), middle(1, 2), middle(0, 3), middle(1, 3)
    folded = np.zeros(len(v), dtype=bool)
    for k in range(ALONG + 1):
        t = k / ALONG
        # derivatives of the ten-node map by the corners' coordinates at (1 - t, t, 0, 0)
        dr = (3.0 - 4.0 * t) * r + 4.0 * t * rs
        e = (4.0 * t - 1.0) * s + 4.0 * (1.0 - t) * rs - dr
        a = _cross(e, 4.0 * (1.0 - t) * rp + 4.0 * t * sp - p - dr)
        b = _cross(e, 4.0 * (1.0 - t) * rq + 4.0 * t * sq - q - dr)
        # the angle from a to b about e is the opening w; w + MARGIN >= 180 degrees when its sine is not positive
        folded |= ~(_dot(_cross(a, b), e) / np.sqrt(_dot(e, e)) * _COS + _dot(a, b) * _SIN > 0)
    return [(i, min(c[2], c[3]), max(c[2], c[3])) for ((i, _, _), c), bad in zip(rows, folded.tolist()) if bad]


def _worst(points):
    """The smallest signed volume over the cube of the longest edge."""
    out = math.inf
    for p in points:
        longest2 = max(math.fsum((a - b) ** 2 for a, b in zip(p[i], p[j])) for i, j in _PAIRS)
        out = min(out, volume6(*p) / (6.0 * longest2 * math.sqrt(longest2)))
    return out


def split(nodes, cells, regions, triangles, middles, flat):
    """The mesh with a node on every chord, or None when there is nothing to split.

    ``nodes`` (N, 3), ``cells`` (T, 4) of positive orientation, ``regions`` (T,), ``triangles`` every triangle on a facet,
    ``middles`` the points of its curved edges (``chords``); ``flat(points, region)`` tells whether the caller would refuse a
    tetrahedron. Returns ``(nodes, cells, regions, counts)``: the given nodes first and unchanged, the unchanged cells in
    their order, then the new ones; ``counts`` is ``{"nodes", "left"}``, the nodes added and the tetrahedra that keep both faces."""
    nodes, cells, regions = np.asarray(nodes, dtype=float), np.asarray(cells, dtype=np.int64), np.asarray(regions)
    n = len(nodes)
    todo = chords(nodes, cells, triangles, middles)
    if not todo:
        return None
    fixed = {e for t in np.asarray(triangles).tolist() for e in itertools.combinations(sorted(t), 2)}
    ends = np.unique([[a, b] for _, a, b in todo])
    near = np.flatnonzero(np.isin(cells, ends).sum(axis=1) >= 2).tolist()    # every tetrahedron round some chord
    mesh = {i: (tuple(cells[i].tolist()), int(regions[i])) for i in near}
    at = {}
    for i in near:
        for v in mesh[i][0]:
            at.setdefault(v, set()).add(i)
    x = {v: tuple(nodes[v].tolist()) for v in at}
    fresh, count, gone = [], len(cells), set()
    left = set()
    for i, a, b in sorted(todo, key=lambda c: (c[1], c[2], c[0])):
        if i not in mesh:                                                    # cut already, round another chord
            continue
        ring = sorted(at[a] & at[b])
        place = None
        if (a, b) not in fixed and len({mesh[j][1] for j in ring}) == 1:
            region = mesh[i][1]
            others = sorted({v for j in ring for v in mesh[j][0]} - {a, b})
            middle = [0.5 * (p + q) for p, q in zip(x[a], x[b])]
            around = [math.fsum(x[v][k] for v in others) / len(others) for k in range(3)]
            halves = [tuple(None if v == end else v for v in mesh[j][0]) for j in ring for end in (a, b)]
            for s in INWARD:
                y = tuple(m + s * (o - m) for m, o in zip(middle, around))
                points = [[y if v is None else x[v] for v in c] for c in halves]
                worst = _worst(points)
                if worst > 0 and (place is None or worst > place[0]) and not any(flat(p, region) for p in points):
                    place = (worst, y)
        if place is None:
            left.add(i)
            continue
        new = n + len(fresh)
        fresh.append(place[1])
        x[new] = place[1]
        at[new] = set()
        for j in ring:
            for v in mesh[j][0]:
                at[v].discard(j)
            del mesh[j]
            gone.add(j)
        for c in halves:
            mesh[count] = (tuple(new if v is None else v for v in c), region)
            for v in mesh[count][0]:
                at[v].add(count)
            count += 1
    keep = np.ones(len(cells), dtype=bool)
    keep[[j for j in gone if j < len(cells)]] = False
    added = [mesh[j] for j in sorted(mesh) if j >= len(cells)]
    counts = dict(nodes=len(fresh), left=len(left & set(mesh)))
    if not fresh:
        return nodes, cells, regions, counts
    return (np.concatenate([nodes, np.array(fresh)]), np.concatenate([cells[keep], np.array([c for c, _ in added], dtype=np.int64)]),
            np.concatenate([regions[keep], np.array([r for _, r in added], dtype=regions.dtype)]), counts)


def _arrays(middles):
    edges = sorted(middles)
    return edges, [middles[e] for e in edges]


def unfold(nodes, cells, regions, facet_faces, free, middles, least_volume):
    """The mesh without triangles of flat faces that turn over by themselves once their edges are curved, or None when there is none:
    ``meshloom.unfold``. ``free`` tells for each facet whether it is flat and the mesher's to triangulate; ``middles`` is as for ``split``;
    ``least_volume`` is what no new tetrahedron may go below, one number or one a region."""
    import meshloom

    return meshloom.unfold(nodes, cells, regions, facet_faces, free, *_arrays(middles), least_volume)


def thicken(nodes, cells, regions, triangles, middles, least_volume, keep):
    """The mesh with its thin tetrahedra, and those that a curved edge of their own turns over, worked on from inside: ``meshloom.thicken``.
    The first ``keep`` nodes and every triangle of ``triangles`` stay."""
    import meshloom

    return meshloom.thicken(nodes, cells, regions, triangles, *_arrays(middles), least_volume, keep)
