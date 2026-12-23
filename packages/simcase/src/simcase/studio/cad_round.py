# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Prepares a volume mesh for second-order elements whose edges follow the CAD's round faces.

A tetrahedron with two faces on the skin turns inside out where the two curved triangles, at a point of their common edge,
open to 180 degrees or more on its side: along that edge its volume element is the product of the two triangles' tangents.
Two triangles of one round face do so at any element size, and so do two faces that meet without a corner. Only the skin
decides it: no place of the nodes inside helps. The edge joining the other two nodes (the chord) runs inside the body. A node
on the chord cuts every tetrahedron round it in two, and neither half has both faces.

A triangle of a flat face can also turn over by itself: beside a round hole, where a corner at the arc is narrower than the arc's end
tangent, about half the arc's angle. ``unfold`` cuts such triangles anew, on the faces the mesher triangulates; it comes first.

``split`` adds the nodes on the chords. Faces, contacts, their triangles and the given nodes stay as they are, and a tetrahedron that is not
round such a chord is not changed. A chord that is itself an edge of the skin, and one no place on which leaves every new
tetrahedron a volume, stays; it is counted.

Decisions use Python and numpy floats in explicit formulas and a sorted order, not LAPACK, BLAS or trigonometric functions,
so that they do not depend on the platform's libraries.
"""
import itertools
import math

import numpy as np

from .cad_flat import _polygon_triangulations, volume6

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


#: a six-node triangle folds when a Bernstein coefficient of its Jacobian over the straight triangle's is at or below this
FOLD = 0.05
#: a change that does not cure must take more than this off what the coefficients of the triangles it cuts lack
STEP = 0.05
#: volume over the cube of the longest edge (0.118 for a regular tetrahedron); one about 5 degrees thin has 0.004. Of several
#: changes, one whose tetrahedra all reach it goes first
SHAPE = 0.004
#: where a node goes on an edge of a flat face: these shares of the edge, then these of the way from there to either far corner
_ON_EDGE, _ASIDE = (0.5, 0.35, 0.65, 0.2, 0.8), (0.0, 0.15, 0.3, 0.45, 0.6)
#: and where, when none of those cures or the best is thinner than a quarter of SHAPE
_CLOSER = tuple(i / 16 for i in range(1, 16)), tuple(i / 16 for i in range(15))
_MAX_CHAIN = 8
ROUNDS = 8


def _fold(p, middles):
    """How far the six-node triangle ``p`` is from folding: 0 when every Bernstein coefficient of its Jacobian over the straight one's is
    above FOLD (all are 1 with straight edges), else minus the sum of what they lack. ``middles`` are the points on the edges 01, 12, 20."""
    x = p + middles
    normal = _cross([b - a for a, b in zip(p[0], p[1])], [b - a for a, b in zip(p[0], p[2])])
    size = _dot(normal, normal)
    if not size > 0:
        return -math.inf
    mid = {(0, 1): 3, (1, 0): 3, (1, 2): 4, (2, 1): 4, (2, 0): 5, (0, 2): 5}

    def jacobian(at):
        d = []
        for k in range(3):
            i, j = (k + 1) % 3, (k + 2) % 3
            d.append([(4 * at[k] - 1) * x[k][c] + 4 * at[i] * x[mid[k, i]][c] + 4 * at[j] * x[mid[k, j]][c] for c in range(3)])
        return _dot(_cross([d[1][c] - d[0][c] for c in range(3)], [d[2][c] - d[0][c] for c in range(3)]), normal) / size
    corner = [jacobian(at) for at in ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))]
    side = [2 * jacobian(at) - 0.5 * (corner[i] + corner[j])
            for at, i, j in (((0.5, 0.5, 0.0), 0, 1), ((0.0, 0.5, 0.5), 1, 2), ((0.5, 0.0, 0.5), 2, 0))]
    return -math.fsum(FOLD - c for c in corner + side if not c > FOLD) if min(corner + side) <= FOLD else 0.0


def _curved_worst(cells, x, middles):
    """``(-count, least)`` for tetrahedra whose edges follow ``middles``: those whose volume element is not positive at a corner, and
    the least of the others' corner volumes over the cube of the longest edge. With straight edges ``least`` is ``_worst``."""
    count, least = 0, math.inf
    for c in cells:
        p = [x(v) for v in c]
        longest2 = max(math.fsum((a - b) ** 2 for a, b in zip(p[i], p[j])) for i, j in _PAIRS)
        ends = []
        for i in range(4):
            to = []
            for j in range(4):
                m = None if j == i else middles.get((min(c[i], c[j]), max(c[i], c[j])))
                # the edge's tangent at corner i, as long as the straight edge would be
                to.append(p[j] if m is None else tuple(4 * b - 2 * a - d for a, b, d in zip(p[i], m, p[j])))
            ends.append(volume6(*to))
        value = min(ends) / (6.0 * longest2 * math.sqrt(longest2))
        if value > 0:
            least = min(least, value)
        else:
            count += 1
    return -count, least


class _Faces:
    """The mesh and the triangles on its facets, with the changes ``unfold`` makes."""

    def __init__(self, nodes, cells, regions, facet_faces, middles):
        self.nodes, self.cells, self.regions, self.middles = nodes, cells, regions, middles
        self.fresh, self.new, self.gone, self.at = [], [], set(), {}
        self.tri = {}                                              # sorted corners -> (facet, corners as given)
        self.on = {}                                               # edge -> sorted corners of the triangles on it
        for i, faces in enumerate(facet_faces):
            for t in np.asarray(faces, dtype=np.int64).reshape(-1, 3).tolist():
                self.put(i, tuple(t))

    def put(self, facet, t):
        k = tuple(sorted(t))
        self.tri[k] = (facet, t)
        for e in itertools.combinations(k, 2):
            self.on.setdefault(e, set()).add(k)

    def take(self, k):
        for e in itertools.combinations(k, 2):
            self.on[e].discard(k)
        return self.tri.pop(k)

    def x(self, v):
        n = len(self.nodes)
        return tuple(self.nodes[v].tolist()) if v < n else self.fresh[v - n]

    def cell(self, i):
        n = len(self.cells)
        return (tuple(self.cells[i].tolist()), int(self.regions[i])) if i < n else self.new[i - n]

    def star(self, v):
        if v not in self.at:
            found = set(np.flatnonzero((self.cells == v).any(axis=1)).tolist()) if v < len(self.nodes) else set()
            found |= {len(self.cells) + k for k, c in enumerate(self.new) if v in c[0]}
            self.at[v] = found - self.gone
        return self.at[v]

    def replace(self, old, cells):
        for i in old:
            for v in self.cell(i)[0]:
                if v in self.at:
                    self.at[v].discard(i)
            self.gone.add(i)
        for c in cells:
            i = len(self.cells) + len(self.new)
            self.new.append(c)
            for v in c[0]:
                if v in self.at:
                    self.at[v].add(i)

    def folds(self, t, points=None):
        """``_fold`` of a triangle of node numbers; ``points`` gives those of nodes not in the mesh yet."""
        mids = [self.middles.get((min(t[i], t[j]), max(t[i], t[j]))) for i, j in ((0, 1), (1, 2), (2, 0))]
        if mids == [None, None, None]:
            return 0.0
        p = [points[v] if points and v in points else self.x(v) for v in t]
        return _fold(p, [m or tuple(0.5 * (a + b) for a, b in zip(p[i], p[(i + 1) % 3])) for i, m in enumerate(mids)])

    def chains(self, u, v, a, b):
        """The tetrahedra round the edge ``u v`` of a flat face, by side: ``(cells, corners from a to b, region)`` each, or None. The corners
        turn positively about u -> v or the other way; ``cells`` are their numbers."""
        after = {}
        for i in sorted(self.star(u) & self.star(v)):
            c, _ = self.cell(i)
            p, q = (w for w in c if w not in (u, v))
            after.setdefault(p, []).append((q, i))
            after.setdefault(q, []).append((p, i))
        out = []
        for w, i in sorted(after.get(a, [])):
            chain, used = [a, w], [i]
            while chain[-1] != b:
                on = [(q, j) for q, j in after[chain[-1]] if j != used[-1]]
                if len(on) != 1 or len(chain) > 64:
                    return None
                chain.append(on[0][0])
                used.append(on[0][1])
            regions = {self.cell(j)[1] for j in used}
            if len(regions) != 1:
                return None
            out.append((used, chain, regions.pop()))
        if not out or sum(len(used) for used, _, _ in out) != len(self.star(u) & self.star(v)):
            return None
        return out


def unfold(nodes, cells, regions, facet_faces, free, middles, flat):
    """The mesh without triangles of flat faces that turn over by themselves once their edges are curved, or None when there is none.

    A thin triangle beside a round hole does where a corner at its arc is narrower than the arc's end tangent. Of its edges inside the
    face one is flipped, or gets a node moved aside in the face's plane; the tetrahedra round it follow, on both sides of a contact.
    Of all that leave no triangle they touch folded, the one with the best worst tetrahedron, its edges curved, is taken; where none
    does, the one that comes nearest, and the next step starts from there.

    ``facet_faces`` is the list of every facet's triangles and ``free`` tells for each facet whether it is flat and the mesher's to
    triangulate; the others, and all their edges, stay. ``middles`` and ``flat`` are as for ``split``. Returns ``(nodes, cells,
    regions, facet_faces, counts)``: the given nodes first and unchanged; ``counts`` is ``{"flips", "nodes", "left"}``."""
    nodes, cells, regions = np.asarray(nodes, dtype=float), np.asarray(cells, dtype=np.int64), np.asarray(regions)
    mesh = _Faces(nodes, cells, regions, facet_faces, middles)
    edged = {k for e in middles for k in mesh.on.get(e, ()) if free[mesh.tri[k][0]]}
    todo = sorted(k for k in edged if mesh.folds(mesh.tri[k][1]) < 0)
    if not todo:
        return None
    counts = dict(flips=0, nodes=0)

    def best(k):
        found = search(k, _ON_EDGE, _ASIDE)
        return found if found and found[0][0] == 0 and found[0][1] >= SHAPE / 4 else search(k, *_CLOSER, found)

    def search(k, on_edge, asides, found=None):
        """The best change for the folded triangle ``k``: ``((what its triangles still lack, shape, its _curved_worst), new point or None, old cells, cells, old triangles, triangles)``."""
        facet = mesh.tri[k][0]
        for u, v in itertools.combinations(k, 2):
            pair = mesh.on[u, v]
            if (u, v) in middles or len(pair) != 2 or any(mesh.tri[t][0] != facet for t in pair):
                continue
            pair = sorted(pair)
            a, b = (next(w for w in t if w not in (u, v)) for t in pair)
            sides = mesh.chains(u, v, a, b)
            if sides is None:
                continue
            old = [j for used, _, _ in sides for j in used]
            given = [mesh.tri[t][1] for t in pair]                       # their corners in the facet's sense
            swap = lambda t, w, y: tuple(y if c == w else c for c in t)
            y = len(nodes) + len(mesh.fresh)
            before = sum(mesh.folds(t) for t in given)
            tries = [(None, [swap(given[0], u, b), swap(given[0], v, b)])]
            p, q, far = mesh.x(u), mesh.x(v), (mesh.x(a), mesh.x(b))
            for s in on_edge:
                foot = [c + s * (d - c) for c, d in zip(p, q)]
                for w, r in itertools.product(far, asides):
                    if r or w is far[0]:
                        tries.append((tuple(c + r * (d - c) for c, d in zip(foot, w)), [swap(t, w, y) for t in given for w in (u, v)]))
            for point, triangles in tries:
                extra = {} if point is None else {y: point}
                x = lambda w, extra=extra: extra[w] if w in extra else mesh.x(w)
                # the two triangles, or the four, cover the same piece of the plane only when each keeps the face's sense
                normal = _cross(*([d - c for c, d in zip(x(given[0][0]), x(given[0][k]))] for k in (1, 2)))
                if any(not _dot(_cross(*([d - c for c, d in zip(x(t[0]), x(t[k]))] for k in (1, 2))), normal) > 0 for t in triangles):
                    continue
                lack = 0.0
                for t in triangles:                                      # 0 when it is cured, or else a step nearer to it
                    lack += mesh.folds(t, extra)
                    if lack < 0 and not lack > before + STEP or found and lack < found[0][0]:
                        lack = None
                        break
                if lack is None:
                    continue
                if point is not None:
                    new = [(swap(mesh.cell(j)[0], w, y), mesh.cell(j)[1]) for j in old for w in (u, v)]
                else:
                    new = []
                    for used, chain, region in sides:
                        if len(chain) > _MAX_CHAIN:
                            new = None
                            break
                        side = None
                        first = (chain[0], chain[1], u, v)
                        turned = volume6(*(x(w) for w in first)) > 0
                        order = chain if turned else chain[::-1]
                        for some in _polygon_triangulations(len(order)):
                            made = [c for i, j, m in some for c in ((order[i], order[j], order[m], v), (order[i], order[m], order[j], u))]
                            shape = _worst([[x(w) for w in c] for c in made])
                            if shape > 0:
                                r = (min(shape, SHAPE), *_curved_worst(made, x, middles))
                                if side is None or r > side[0]:
                                    side = (r, made)
                        if side is None:
                            new = None
                            break
                        new += [(c, region) for c in side[1]]
                shape = -math.inf if new is None else _worst([[x(w) for w in c] for c, _ in new])
                if not shape > 0 or found and (lack, min(shape, SHAPE)) < found[0][:2]:
                    continue
                worst = (lack, min(shape, SHAPE), *_curved_worst([c for c, _ in new], x, middles))
                if (found is None or worst > found[0]) and not any(flat([x(w) for w in c], region) for c, region in new):
                    found = (worst, point, old, new, pair, [(facet, t) for t in triangles])
                    if lack == 0 and shape >= SHAPE and worst[2] == 0 and worst[3] >= SHAPE:
                        return found                                     # good enough: the search ends
        return found

    for _ in range(ROUNDS):                                              # a change can make room beside it, or be a first step
        waiting, moved = [], False
        for k in todo:
            if k not in mesh.tri:
                continue
            found = best(k)
            if found is None:
                waiting.append(k)
                continue
            _, point, old, new, pair, triangles = found
            moved = True
            if point is None:
                counts["flips"] += 1
            else:
                mesh.fresh.append(point)
                counts["nodes"] += 1
            mesh.replace(old, new)
            for t in pair:
                mesh.take(t)
            for facet, t in triangles:
                mesh.put(facet, t)
                if mesh.folds(t) < 0:
                    waiting.append(tuple(sorted(t)))
        todo = waiting
        if not todo or not moved:
            break
    counts["left"] = sum(k in mesh.tri for k in todo)
    keep = np.ones(len(cells), dtype=bool)
    keep[[i for i in mesh.gone if i < len(cells)]] = False
    added = [c for i, c in enumerate(mesh.new, len(cells)) if i not in mesh.gone]
    faces = [[] for _ in facet_faces]
    for facet, t in mesh.tri.values():
        faces[facet].append(t)
    faces = [np.array(f, dtype=np.int64).reshape(-1, 3) for f in faces]
    if not added:
        return nodes, cells, regions, faces, counts
    return (np.concatenate([nodes, np.array(mesh.fresh, dtype=float).reshape(-1, 3)]),
            np.concatenate([cells[keep], np.array([c for c, _ in added], dtype=np.int64)]),
            np.concatenate([regions[keep], np.array([r for _, r in added], dtype=regions.dtype)]), faces, counts)
