# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Nearest distances to, the inside of, and the wall thickness behind a triangle surface: the answers of measuring every
triangle, or every pair of samples, bit for bit, from the few a tree of boxes leaves."""
import math

import numpy as np

EPS = np.finfo(float).eps
#: how many times the unit roundoff the bounds below allow for each rounding they stand for (our own choice, generous)
ROUNDINGS = 64.0
#: at most this many (point, box) or (point, triangle) pairs are taken in one array operation, and this many points
PAIRS = 50_000
POINTS = 20_000


def _dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def distances(p, a, b, c):
    """The distance of each point ``p`` to the triangle ``a``, ``b``, ``c``, each three arrays (x, y, z) that broadcast."""
    ab, ac = [v - u for u, v in zip(a, b)], [v - u for u, v in zip(a, c)]
    ap = [v - u for u, v in zip(a, p)]
    d1, d2 = _dot(ab, ap), _dot(ac, ap)
    bp = [v - u for u, v in zip(b, p)]
    d3, d4 = _dot(ab, bp), _dot(ac, bp)
    cp = [v - u for u, v in zip(c, p)]
    d5, d6 = _dot(ab, cp), _dot(ac, cp)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    denom = va + vb + vc
    with np.errstate(divide="ignore", invalid="ignore"):
        v = np.where(denom != 0, vb / denom, 0.0)
        w = np.where(denom != 0, vc / denom, 0.0)
        # Ericson's regions, from the corners outward; each test overrides the face projection
        on_ab = (vc <= 0) & (d1 >= 0) & (d3 <= 0)
        t_ab = np.clip(d1 / np.where(d1 - d3 != 0, d1 - d3, 1), 0, 1)
        on_ac = (vb <= 0) & (d2 >= 0) & (d6 <= 0)
        t_ac = np.clip(d2 / np.where(d2 - d6 != 0, d2 - d6, 1), 0, 1)
        on_bc = (va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0)
        t_bc = np.clip((d4 - d3) / np.where((d4 - d3) + (d5 - d6) != 0, (d4 - d3) + (d5 - d6), 1), 0, 1)
    at_a, at_b, at_c = (d1 <= 0) & (d2 <= 0), (d3 >= 0) & (d4 <= d3), (d6 >= 0) & (d5 <= d6)
    apart = []
    for x, xa, xb, xc, side, other in zip(p, a, b, c, ab, ac):
        q = xa + v * side + w * other                       # inside the face
        q = np.where(on_ab, xa + t_ab * side, q)
        q = np.where(on_ac, xa + t_ac * other, q)
        q = np.where(on_bc, xb + t_bc * (xc - xb), q)
        q = np.where(at_c, xc, np.where(at_b, xb, np.where(at_a, xa, q)))
        apart.append(x - q)
    return np.sqrt(_dot(apart, apart))


def columns(corners):
    """``distances``' x, y and z of an array (..., 3)."""
    return [corners[..., i] for i in range(3)]


class _Boxes:
    """A binary tree of boxes over the triangles ``tri`` (m, 3, 3), or over any (m, corners, coordinates), split by their
    centres or by the rows of ``by`` into 2^k leaves of at most ``size`` triangles each. ``order`` holds the triangles leaf
    by leaf, the last one repeated to fill it; ``levels`` the boxes ((x, y, z) low, (x, y, z) high) of each level, the root's
    first."""

    def __init__(self, tri, by=None, size=1):
        depth = max(0, math.ceil(math.log2(len(tri) / size)))
        order = np.minimum(np.arange(math.ceil(len(tri) / (1 << depth)) << depth), len(tri) - 1)
        centre = tri.mean(axis=1) if by is None else by
        for level in range(depth):                          # each group is halved along its longest side
            groups = order.reshape(1 << level, -1)
            at = centre[groups]
            axis = np.argmax(at.max(axis=1) - at.min(axis=1), axis=1)
            along = np.take_along_axis(at, axis[:, None, None], axis=2)[..., 0]
            order = np.take_along_axis(groups, np.argsort(along, axis=1, kind="stable"), axis=1).reshape(-1)
        self.order = order
        # every triangle's one place in ``order``
        self.last = np.zeros(len(order), dtype=bool)
        self.last[np.unique(order, return_index=True)[1]] = True
        leaves = tri[order].reshape(1 << depth, -1, tri.shape[2])
        boxes = [(leaves.min(axis=1), leaves.max(axis=1))]
        while len(boxes[0][0]) > 1:
            low, high = boxes[0]
            boxes.insert(0, (np.minimum(low[::2], low[1::2]), np.maximum(high[::2], high[1::2])))
        self.levels = [[[v.copy() for v in side.T] for side in pair] for pair in boxes]

    def pairs(self, count, keep, once=False):
        """The (point, triangle) pairs that ``keep(level, point, box)`` leaves on every level, for ``count`` points, in
        pieces of at most PAIRS; ``once``: no pair again for a triangle repeated in ``order``."""
        todo = [(0, np.arange(count), np.zeros(count, dtype=np.int64))]
        while todo:
            level, point, box = todo.pop()
            if len(point) > PAIRS:                          # one piece after another, so that few are held
                todo += [(level, point[lo:lo + PAIRS], box[lo:lo + PAIRS]) for lo in range(0, len(point), PAIRS)]
                continue
            kept = keep(level, point, box)
            point, box = point[kept], box[kept]
            if level == len(self.levels) - 1:
                if once:
                    kept = self.last[box]
                    point, box = point[kept], box[kept]
                yield point, self.order[box]
                continue
            point, box = np.repeat(point, 2), np.repeat(2 * box, 2)
            box[1::2] += 1
            todo.append((level + 1, point, box))


def _growth(tri):
    """The longest side of each triangle and how the rounding of its computed distance grows with the square of a point's
    distance (``Nearest``): inf where its area is itself rounding, which counts as none."""
    side = np.sqrt(((tri - np.roll(tri, 1, axis=1)) ** 2).sum(-1)).max(axis=1)
    area2 = (np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]) ** 2).sum(-1)
    flat = area2 <= (ROUNDINGS * EPS * side * (side + np.abs(tri).max(axis=(1, 2)))) ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        return side, np.where(flat, np.inf, side ** 3 / area2)


class Nearest:
    """The distance from points to the nearest of ``tri`` (m, 3, 3), the same double as the least of ``distances`` over
    every triangle.

    A box is ruled out for a point when its distance less ``margin`` is above a distance already computed. The margin
    bounds how far a computed distance can lie below the true one: the rounding of a triangle's barycentric coordinates
    grows as (longest side times the point's distance)² over the squared area, so a needle keeps a wide margin and a
    triangle without area is never ruled out. ``between`` is called before every POINTS points: it may raise to stop."""

    def __init__(self, tri, between=lambda: None):
        from scipy.spatial import cKDTree

        tri, self.between = np.asarray(tri, dtype=float), between
        self.corners = [[tri[:, k, i].copy() for i in range(3)] for k in range(3)]
        self.boxes = _Boxes(tri)
        self.near = cKDTree(np.concatenate([tri.mean(axis=1), tri.reshape(-1, 3)]))      # a first triangle for a point
        self.growth = [_growth(tri)[1][self.boxes.order]]
        while len(self.growth[0]) > 1:
            self.growth.insert(0, np.maximum(self.growth[0][::2], self.growth[0][1::2]))
        self.reach = float(np.abs(tri).max())

    def __call__(self, x):
        x = np.asarray(x, dtype=float)
        return np.concatenate([self._some(x[lo:lo + POINTS]) for lo in range(0, len(x), POINTS)] or [np.zeros(0)])

    def _some(self, x):
        self.between()
        first = self.near.query(x)[1]
        x, m = [x[:, i].copy() for i in range(3)], len(self.corners[0][0])
        best = self._measure(x, np.arange(len(first)), np.where(first < m, first, (first - m) // 3))
        scale = np.maximum(np.maximum(np.abs(x[0]), np.abs(x[1])), np.abs(x[2])) + self.reach

        def keep(level, point, box):
            below, above = [], []
            for p, low, high in zip(x, *self.boxes.levels[level]):
                p = p[point]
                below.append(low[box] - p)
                above.append(p - high[box])
            gap = [np.maximum(np.maximum(u, v), 0) for u, v in zip(below, above)]
            far = [np.maximum(np.abs(u), np.abs(v)) for u, v in zip(below, above)]
            gap, far2 = np.sqrt(_dot(gap, gap)), _dot(far, far)
            with np.errstate(invalid="ignore"):
                margin = ROUNDINGS * EPS * (scale[point] + self.growth[level][box] * far2)
                return ~(gap - margin > best[point])
        for point, triangle in self.boxes.pairs(len(first), keep):
            np.minimum.at(best, point, self._measure(x, point, triangle))
        return best

    def _measure(self, x, point, triangle):
        return distances([p[point] for p in x], *([v[triangle] for v in corner] for corner in self.corners))


def _rows(count, wanted):
    """Of lists laid end to end, ``count`` long each, the places of the members of the lists ``wanted``, in that order."""
    first, count = (np.cumsum(count) - count)[wanted], count[wanted]
    return np.repeat(first - (np.cumsum(count) - count), count) + np.arange(int(count.sum()))


class Lists:
    """For each cube of a block, the triangles that it still has to do with: ``count`` of each and ``triangle``, one
    cube's after another's."""

    def __init__(self, count, triangle):
        self.count, self.triangle = count, triangle

    def owner(self):
        return np.repeat(np.arange(len(self.count)), self.count)

    def where(self, kept):
        """The lists with the members ``kept`` (a mask) only."""
        return Lists(np.bincount(self.owner()[kept], minlength=len(self.count)), self.triangle[kept])

    def of(self, cubes):
        """The lists of ``cubes``, their numbers in increasing or any order, one of them often enough for its parts."""
        return Lists(self.count[cubes], self.triangle[_rows(self.count, cubes)])


class Field:
    """min over the triangles ``tri`` (m, 3, 3) of (``size`` + distance / 2) at points of cubes, the same double as from
    ``distances`` to every triangle, where a cube hands the triangles that can give the least in it down to its parts."""

    def __init__(self, tri, size):
        self.size, self.corners = size, [[tri[:, k, i].copy() for i in range(3)] for k in range(3)]
        self.side, self.growth = _growth(tri)
        self.reach = float(np.abs(tri).max())

    def at(self, x, lists):
        """(the least at each point of ``x``, the value of each member of ``lists``): inf where a list is empty."""
        owner, value = lists.owner(), np.empty(len(lists.triangle))
        for lo in range(0, len(owner), PAIRS):
            point, triangle = owner[lo:lo + PAIRS], lists.triangle[lo:lo + PAIRS]
            value[lo:lo + PAIRS] = self.size[triangle] + distances(
                [x[point, i] for i in range(3)], *([v[triangle] for v in corner] for corner in self.corners)) / 2
        out, some = np.full(len(x), np.inf), lists.count > 0
        if len(value):
            out[some] = np.minimum.reduceat(value, (np.cumsum(lists.count) - lists.count)[some])
        return out, value

    def within(self, lists, least, value, reach, largest):
        """The lists with the triangles that can give the least at a point within ``reach`` of the cubes' centres, where
        ``at`` found ``least`` and ``value``, and a least below ``largest`` there. A distance changes by at most ``reach``
        on the way, so one more than ``reach`` above the least cannot; the margin is ``Nearest``'s, for both ends."""
        far = 2 * (value - self.size[lists.triangle]) + self.side[lists.triangle] + 2 * reach
        with np.errstate(invalid="ignore"):
            margin = 2 * ROUNDINGS * EPS * (self.reach + far + self.growth[lists.triangle] * far * far)
            return lists.where(~(value - margin > np.minimum(np.repeat(least, lists.count) + reach, largest + reach / 2)))


#: a fixed direction no edge or wall of a drawn part is expected along: the third row is where the rays go
_TURN = np.linalg.qr(np.array([[0.36, 0.48, -0.8], [-0.8, 0.6, 0.017], [0.4717, 0.6433, 0.6031]]).T)[0].T


#: 1, or -1 where it turns a right-handed triple into a left-handed one
_TURNED = np.sign(np.linalg.det(_TURN))


class Inside:
    """Whether points lie inside a closed triangle surface: ``every(points)``, the winding number summed over every
    triangle, answered by the signed crossings of one ray where that leaves no doubt.

    ``rows`` (m, 3) are the triangles' corners as numbers of ``points``. For a surface whose every edge is used as often
    in one direction as in the other, the winding number of a point off the surface is the sum of the signs of its ray's
    crossings. A point whose ray passes an edge within rounding, or that lies on a crossed triangle within rounding, goes
    to ``every``; so does every point when the surface is not closed."""

    def __init__(self, points, rows, every):
        self.every, self.boxes = every, None
        count = len(points)
        there = np.concatenate([rows[:, [0, 1]], rows[:, [1, 2]], rows[:, [2, 0]]])
        there = there[there[:, 0] != there[:, 1]]
        one, other = there[:, 0] * count + there[:, 1], there[:, 1] * count + there[:, 0]
        if len(rows) and np.array_equal(np.sort(one), np.sort(other)):
            self.tri = points[rows] @ _TURN.T
            self.boxes = _Boxes(self.tri)
            self.reach = float(np.abs(self.tri).max())

    @property
    def closed(self):
        """Whether every edge is used as often in one direction as in the other."""
        return self.boxes is not None

    def __call__(self, x):
        x = np.asarray(x, dtype=float)
        if self.boxes is None:
            return self.every(x)
        turns = self.turns(x)
        inside, doubt = np.abs(turns) > 0.5, np.isnan(turns)
        if doubt.any():
            inside[doubt] = self.every(x[doubt])
        return inside

    def turns(self, x):
        """How often the closed surface goes round each point, by its orientation: nan where the ray leaves a doubt."""
        return np.concatenate([self._some(x[lo:lo + POINTS]) for lo in range(0, len(x), POINTS)] or [np.zeros(0)])

    def _some(self, x):
        p = x @ _TURN.T
        scale = np.abs(p).max(axis=1) + self.reach
        near = 1e-9 * scale                                 # far above rounding, far below any size of a mesh

        def keep(level, point, box):
            (lx, ly, _), (hx, hy, hz) = self.boxes.levels[level]
            x, y, z, d = p[point, 0], p[point, 1], p[point, 2], near[point]
            return (lx[box] - d <= x) & (x <= hx[box] + d) & (ly[box] - d <= y) & (y <= hy[box] + d) & (z <= hz[box] + d)
        turns, doubt = np.zeros(len(p)), np.zeros(len(p), dtype=bool)
        for point, triangle in self.boxes.pairs(len(p), keep, once=True):
            t, d = self.tri[triangle] - p[point][:, None], near[point]
            side = np.stack([t[:, i, 0] * t[:, j, 1] - t[:, i, 1] * t[:, j, 0] for i, j in ((1, 2), (2, 0), (0, 1))], axis=1)
            length = np.stack([np.hypot(*(t[:, j, :2] - t[:, i, :2]).T) for i, j in ((1, 2), (2, 0), (0, 1))], axis=1)
            within = np.abs(side) <= d[:, None] * length    # the ray passes the edge's line this near
            up, down = (side > 0) | within, (side < 0) | within
            hit = up.all(axis=1) | down.all(axis=1)
            area = side.sum(axis=1)
            unsure = hit & (within.any(axis=1) | (area == 0))
            with np.errstate(divide="ignore", invalid="ignore"):
                height = (side * t[:, :, 2]).sum(axis=1) / area
            # the height's rounding grows as the triangle leans along the ray
            lean = np.abs(t).max(axis=(1, 2)) ** 2 * EPS * ROUNDINGS * scale[point]
            unsure |= hit & ~(np.abs(height) * np.abs(area) > d * np.abs(area) + lean)
            np.logical_or.at(doubt, point, unsure)
            crossed = hit & ~unsure & (height > 0)
            np.add.at(turns, point[crossed], np.sign(area[crossed]))
        return np.where(doubt, np.nan, turns * _TURNED)


def passed(p, q, corners, near):
    """How the way from each point ``p`` straight to ``q`` passes the triangle ``corners`` (its three corners, each (n, 3)):
    1 where it leaves the side its orientation faces away from, -1 the other way, 0 where it does not pass it, and nan where
    it passes an edge, or starts or ends, within ``near`` of it."""
    way = [(q - p)[:, i] for i in range(3)]
    a, b, c = ([(corner - p)[:, i] for i in range(3)] for corner in corners)

    def cross(u, v):
        return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]

    def apart(u, v):
        return [y - x for x, y in zip(u, v)]
    length = np.sqrt(_dot(way, way))
    up = down = True
    grazed = False
    for u, v in ((b, c), (c, a), (a, b)):
        side, edge = _dot(way, cross(u, v)), apart(u, v)
        within = np.abs(side) <= near * length * np.sqrt(_dot(edge, edge))
        up, down, grazed = up & ((side > 0) | within), down & ((side < 0) | within), grazed | within
    normal = cross(apart(a, b), apart(a, c))
    before, along = -_dot(normal, a), _dot(normal, way)
    after, size = before + along, np.sqrt(_dot(normal, normal))
    ends = (np.abs(before) <= near * size) | (np.abs(after) <= near * size)
    hit, through = up | down, (before > 0) != (after > 0)
    out = np.where(hit & through, np.sign(along), 0.0)
    out[hit & (ends | (through & grazed))] = np.nan
    return out


#: the most samples ``thickness`` takes together, and the pairs of groups it measures at once
GROUP = 16
GROUPS_AT_ONCE = 1024


def _sum(x, y, z):
    """x + z + y in this order, which every product of two vectors below keeps. The order is one ``np.einsum`` takes on
    some processors; written out, the last bit does not depend on the processor."""
    return x + z + y


def _least(u, v):
    """The least product of a number of the interval ``u`` and one of ``v``, each (low, high)."""
    return np.minimum(np.minimum(u[0] * v[0], u[0] * v[1]), np.minimum(u[1] * v[0], u[1] * v[1]))


def _most(u, v):
    return np.maximum(np.maximum(u[0] * v[0], u[0] * v[1]), np.maximum(u[1] * v[0], u[1] * v[1]))


def _gap2(apart):
    """The least square of a distance whose three components lie in the intervals ``apart``."""
    return _sum(*(v * v for v in (np.maximum(np.maximum(low, -high), 0) for low, high in apart)))


def thickness(points, n, reach, least):
    """For each sample the distance along its inward unit normal ``n`` to the nearest sample within ``reach`` that faces
    it (normals within about 26 degrees of opposite) and lies more than ``least`` ahead, or inf: the same double as the
    least over every pair of samples.

    Where the triangles are much smaller than ``reach`` the pairs within it grow with the square of the samples: 34 million
    for a part of 190,000. The samples are taken in groups of up to GROUP that lie and face alike, and a group is left out for
    another, then for each sample of it, when its box shows that no sample in it is within reach, faces the sample, lies
    ahead and is nearer than one already found. The boxes need no margin for rounding: a rounded sum or product does not
    fall when what it is made of grows, so the bound taken from a box's ends by the operations that measure a pair is
    never past the measured value of a pair in it."""
    out = np.full(len(points), np.inf)
    if not len(points):
        return out
    boxes = _Boxes(np.hstack([points, n])[:, None, :], np.hstack([points, reach * n]), GROUP)
    order, levels = boxes.order, boxes.levels
    x, facing = ([v[order, i].reshape(1 << len(levels) - 1, -1) for i in range(3)] for v in (points, n))
    best, reach2 = np.full(x[0].shape, np.inf), reach * reach

    def possible(at, normal, low, high, nearest):
        """Whether samples at ``at`` with ``normal`` (three intervals each) may pair with samples of the boxes ``low``,
        ``high`` nearer ahead than ``nearest``, and the least distance ahead at which."""
        apart = [(low[i] - at[i][1], high[i] - at[i][0]) for i in range(3)]
        ahead = _sum(*map(_least, apart, normal))
        return ((_gap2(apart) <= reach2) & (_sum(*map(_least, normal, list(zip(low, high))[3:])) < -0.9)
                & (ahead < nearest) & (_sum(*map(_most, apart, normal)) > least)), ahead

    def measure(group, box):
        """``best`` of the samples of each ``group`` after those of ``box``."""
        at, normal = ([v[group] for v in side] for side in (x, facing))
        low, high = ([v[box][:, None] for v in side] for side in levels[-1])
        row, one = np.nonzero(possible([(v, v) for v in at], [(v, v) for v in normal], low, high, best[group])[0])
        at, normal, box = [v[row, one][:, None] for v in at], [v[row, one][:, None] for v in normal], box[row]
        apart = [v[box] - u for v, u in zip(x, at)]
        ahead = _sum(*(u * v for u, v in zip(apart, normal)))
        pairs = ((ahead > least) & (_sum(*(v * v for v in apart)) <= reach2)
                 & (_sum(*(u * v[box] for u, v in zip(normal, facing))) < -0.9))
        np.minimum.at(best, (group[row], one), np.where(pairs, ahead, np.inf).min(axis=1))

    todo = [(0, np.zeros(1, dtype=np.int64), np.zeros(1, dtype=np.int64))]
    while todo:                                             # both sides of a pair are halved from level to level
        level, group, box = todo.pop()
        if len(group) > PAIRS:
            todo += [(level, group[lo:lo + PAIRS], box[lo:lo + PAIRS]) for lo in range(0, len(group), PAIRS)]
            continue
        low, high = levels[level]
        mine = [(u[group], v[group]) for u, v in zip(low, high)]
        kept, ahead = possible(mine[:3], mine[3:], [v[box] for v in low], [v[box] for v in high],
                               best.reshape(1 << level, -1).max(axis=1)[group])
        group, box = group[kept], box[kept]
        if level < len(levels) - 1:
            if len(group):
                todo.append((level + 1, (2 * group[:, None] + [0, 0, 1, 1]).reshape(-1), (2 * box[:, None] + [0, 1, 0, 1]).reshape(-1)))
            continue
        nearest_first = np.argsort(ahead[kept], kind="stable")
        group, box = group[nearest_first], box[nearest_first]
        for lo in range(0, len(group), GROUPS_AT_ONCE):
            measure(group[lo:lo + GROUPS_AT_ONCE], box[lo:lo + GROUPS_AT_ONCE])
    np.minimum.at(out, order, best.reshape(-1))
    return out
