# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Tetrahedra of a box with one planar crack, for ``mechanics.crack3d``. NumPy only; no mesher.

The crack plane is meshed in 2D, stacked in layers along the crack's normal and cut into tetrahedra, so the elements
around the crack front repeat along it (the arrangement ``galerkin.fracture3d`` is most accurate on). Sizes are ``h``
at the front and grow away from it.

- An ellipse: rings at equal distances from it, then rings that grow to its centre and to the box's sides. The
  centre may lie inside the box, on one side (a semi-ellipse) or on two (a quarter); the rings then end on those sides.
- A straight front across the whole width: lines parallel to the front.

The two faces of the crack have their own vertices everywhere but on the front. Tags: x0, x1, y0, y1, z0, z1,
crack_upper (the side the normal points to) and crack_lower.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

GROWTH = 1.5
#: rings keep an equal distance to the front up to this part of its smallest radius of curvature (inside the crack) and
#: of the smaller semi-axis or the narrowest ligament (outside)
EVEN = 0.6
#: the fewest element edges of the front on a quarter of an ellipse
MINIMUM_PER_QUARTER = 8
#: a coordinate within this part of the box's size of a side lies on it
ON_SIDE = 1e-12


@dataclass(frozen=True)
class BoxCrack:
    """A crack in the box ``lower`` to ``upper`` (m), normal to ``axis``, at ``centre`` (m).

    ``semi_axes`` {axis: m} of an ellipse; or, with ``across`` (the axis a straight front runs along), ``centre`` lies
    on the front and ``direction`` (+1 or -1) tells to which side along the third axis the crack grows."""
    lower: tuple
    upper: tuple
    axis: int
    centre: tuple
    semi_axes: tuple = ()
    across: int | None = None
    direction: int = 1

    @property
    def plane_axes(self):
        """The two axes of the crack plane, in the order that makes (first, second, normal) right-handed."""
        return (self.axis + 1) % 3, (self.axis + 2) % 3


def graded(first, length, growth=GROWTH):
    """0 ... length: steps that start near ``first`` and grow by at most ``growth``."""
    if length <= first:
        return np.array([0.0, length])
    count = max(1, int(np.ceil(np.log1p(length / first * (growth - 1)) / np.log(growth) - 1e-9)))
    return length * _fractions(np.array([length / first]), count)[:, 0]


def _fractions(ratio, count):
    """(count + 1, N) partial sums, over their total, of ``count`` steps growing by a constant factor, whose total is
    ``ratio`` (N,) times the first step. A total below ``count`` steps gives equal steps."""
    low, high = np.ones_like(ratio), np.full_like(ratio, 1e6)
    total = lambda g: np.where(np.abs(g - 1) < 1e-9, count, (g ** count - 1) / np.where(g == 1, 1, g - 1))
    for _ in range(200):
        middle = np.sqrt(low * high)
        above = total(middle) > ratio
        low, high = np.where(above, low, middle), np.where(above, middle, high)
    steps = np.where(ratio > count, low, 1.0)[None] ** np.arange(count)[:, None]
    sums = np.vstack([np.zeros(len(ratio)), np.cumsum(steps, axis=0)])
    return sums / sums[-1]


def _grown(start, end, step):
    """Rings between ``start`` and ``end``, ``end`` included, whose spacing grows from about ``step`` on every ray."""
    ratio = np.linalg.norm(end - start, axis=1) / step
    count = max(1, int(np.ceil(np.log1p(ratio.max() * (GROWTH - 1)) / np.log(GROWTH) - 1e-9)))
    return [start + f[:, None] * (end - start) for f in _fractions(ratio, count)[1:]]


def _per_quarter(small, h):
    """Elements along a quarter of an ellipse with the smaller semi-axis ``small``. An even count: the ray at 45 degrees
    ends on the edge of the box, which would be cut off without it."""
    return max(MINIMUM_PER_QUARTER, 2 * int(np.ceil(np.pi / 2 * small / (4 * h) - 1e-9)))


def _ellipse_plane(room, axes, h):
    """(points (N, 2), triangles, vertices inside the crack, front vertices) around an ellipse at the origin; ``room``
    ((left, right), (below, above)) are the distances to the box's sides, 0 where the centre lies on one."""
    small, per_quarter = min(axes), _per_quarter(min(axes), h)
    # the quarters whose two sides both leave room, as one run of angles
    quarters = [k for k, (i, j) in enumerate(((1, 1), (0, 1), (0, 0), (1, 0))) if room[0][i] > 0 and room[1][j] > 0]
    whole = len(quarters) == 4
    start = next(k for k in quarters if whole or (k - 1) % 4 not in quarters)
    steps = per_quarter * len(quarters)
    turn = np.arange(steps if whole else steps + 1) + start * per_quarter
    cos, sin = np.cos(np.pi / 2 * turn / per_quarter), np.sin(np.pi / 2 * turn / per_quarter)
    cos[turn % (2 * per_quarter) == per_quarter] = 0.0
    sin[turn % (2 * per_quarter) == 0] = 0.0
    front = np.column_stack([axes[0] * cos, axes[1] * sin])
    sides = np.column_stack([np.where(cos >= 0, room[0][1], room[0][0]) * cos,
                             np.where(sin >= 0, room[1][1], room[1][0]) * sin])
    sides /= np.maximum(np.abs(cos), np.abs(sin))[:, None]
    ligament = min(r - a for pair, a in zip(room, axes) for r in pair if r > 0)
    normal = np.column_stack([axes[1] * cos, axes[0] * sin])
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    # rings at equal distances from the front, then rings that grow to the centre and to the sides
    offset = np.cumsum(h * GROWTH ** np.arange(60))
    near = lambda limit: offset[offset < EVEN * limit]
    inner = [front - s * normal for s in near(small ** 2 / max(axes))]
    outer = [front + s * normal for s in near(min(small, ligament))]
    rings = [*_grown(inner[-1] if inner else front, 0 * front, h * GROWTH ** len(inner))[-2::-1], *inner[::-1], front]
    count_inside = len(rings) - 1
    rings += outer + _grown(outer[-1] if outer else front, sides, h * GROWTH ** len(outer))
    points = np.vstack([np.zeros((1, 2)), *rings])
    n = len(front)
    at = lambda i, j: 1 + i * n + j % n
    around = np.arange(steps)
    triangles = [np.column_stack([np.zeros(steps, dtype=int), at(0, around), at(0, around + 1)])]
    for i in range(len(rings) - 1):
        a, b, c, d = at(i, around), at(i + 1, around), at(i + 1, around + 1), at(i, around + 1)
        triangles += [np.column_stack([a, b, c]), np.column_stack([a, c, d])]
    return points, np.vstack(triangles), np.arange(1 + count_inside * n), 1 + count_inside * n + np.arange(n)


def _straight_plane(behind, ahead, below, above, h):
    """The same around a straight front along the second axis; ``behind`` is the crack's length."""
    x = np.concatenate([-graded(h, behind)[::-1], graded(h, ahead)[1:]])
    count = int(np.clip(np.ceil((below + above) / (2 * h) - 1e-9), 4, 24))
    y = np.linspace(-below, above, count + 1)
    nx, ny = len(x), len(y)
    points = np.column_stack([np.repeat(x, ny), np.tile(y, nx)])
    i, j = (v.ravel() for v in np.meshgrid(np.arange(nx - 1), np.arange(ny - 1), indexing="ij"))
    a, b, c, d = i * ny + j, (i + 1) * ny + j, (i + 1) * ny + j + 1, i * ny + j + 1
    triangles = np.vstack([np.column_stack([a, b, c]), np.column_stack([a, c, d])])
    first = int(np.flatnonzero(x == 0)[0]) * ny
    return points, triangles, np.arange(first), first + np.arange(ny)


def _plane_and_layers(crack, h):
    """``(plane mesh of the crack plane, positions along the normal, the crack plane's axes)``."""
    p, q = crack.plane_axes
    low, high, centre = (np.asarray(v, dtype=float) for v in (crack.lower, crack.upper, crack.centre))
    size = float((high - low).max())
    room = np.array([[centre[k] - low[k], high[k] - centre[k]] for k in (p, q, crack.axis)])
    room[room < ON_SIDE * size] = 0.0
    if crack.across is None:
        axes = dict(crack.semi_axes)
        points, triangles, inside, front = _ellipse_plane(room[:2], (axes[p], axes[q]), h)
    else:
        grow = q if crack.across == p else p                # the axis along which the crack would grow
        along, forward = room[(p, q).index(crack.across)], room[(p, q).index(grow)]
        behind, ahead = forward if crack.direction > 0 else forward[::-1]
        points, triangles, inside, front = _straight_plane(behind, ahead, *along, h)
        points = points * [crack.direction, 1.0]
        points = points if grow == p else points[:, ::-1]
    z = np.concatenate([-graded(h, room[2, 0])[::-1], graded(h, room[2, 1])[1:]])
    return (points, triangles, inside, front), z


def vertex_count(crack: BoxCrack, h: float, most: int) -> int:
    """How many vertices ``box_crack_mesh`` would make, without the copies along the crack and without making the
    tetrahedra. Above ``most`` it may be only a lower bound."""
    if crack.across is None and _per_quarter(min(v for _a, v in crack.semi_axes), h) > most:
        return _per_quarter(min(v for _a, v in crack.semi_axes), h)
    plane, z = _plane_and_layers(crack, h)
    return len(plane[0]) * len(z)


def box_crack_mesh(crack: BoxCrack, h: float):
    """``(galerkin.Mesh3D, front vertices)``: element size ``h`` (m) at the front."""
    from galerkin import Mesh3D
    (points, triangles, inside, front), z = _plane_and_layers(crack, h)
    p, q = crack.plane_axes
    low, high, centre = (np.asarray(v, dtype=float) for v in (crack.lower, crack.upper, crack.centre))
    size = float((high - low).max())
    middle, n = int(np.flatnonzero(z == 0)[0]), len(points)
    ordered = np.sort(triangles, axis=1)
    tets = []
    for k in range(len(z) - 1):                         # each prism in three, along its vertices' order in the plane
        a, b, c = (ordered + k * n).T
        d, e, f = (ordered + (k + 1) * n).T
        tets += [np.column_stack(t) for t in ((a, b, c, f), (a, b, e, f), (a, d, e, f))]
    tets = np.vstack(tets)
    inside = inside + middle * n
    copy = np.arange(n * len(z))
    copy[inside] = len(copy) + np.arange(len(inside))
    below = np.repeat(np.arange(len(z) - 1), 3 * len(ordered)) < middle
    tets[below] = copy[tets[below]]
    nodes = np.empty((n * len(z), 3))
    nodes[:, [p, q]] = np.tile(points, (len(z), 1)) + centre[[p, q]]
    nodes[:, crack.axis] = np.repeat(z, n) + centre[crack.axis]
    for side in (low, high):                                # a side's vertices lie on it exactly
        nodes = np.where(np.abs(nodes - side) <= ON_SIDE * size, side, nodes)
    nodes = np.vstack([nodes, nodes[inside]])
    return Mesh3D(nodes, tets, tagged_faces=_tags(Mesh3D(nodes, tets), low, high, inside, n * len(z))).check(), \
        front + middle * n


def _tags(mesh, low, high, inside, first_copy):
    faces = mesh.outward_boundary_faces()
    corners = mesh.nodes[faces]
    tag = np.full(len(faces), "", dtype=object)
    for axis, name in enumerate("xyz"):
        for value, end in ((low[axis], "0"), (high[axis], "1")):
            tag[(corners[:, :, axis] == value).all(axis=1)] = name + end
    crack = tag == ""
    lower = (faces >= first_copy).any(axis=1)
    tag[crack & lower], tag[crack & ~lower] = "crack_lower", "crack_upper"
    return {str(name): faces[tag == name] for name in sorted(set(tag))}


def first_layer(mesh, front) -> float:
    """m: how far the elements that touch the front reach from it, at most. ``front`` is in order along it."""
    front = np.asarray(front)
    corners = np.unique(mesh.tets[np.isin(mesh.tets, front).any(axis=1)])
    x, ends = mesh.nodes[corners], np.column_stack([front, np.roll(front, -1)])
    edges = np.sort(mesh.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2), axis=1)
    if not (edges == np.sort(ends[-1])).all(axis=1).any():      # an open front
        ends = ends[:-1]
    nearest = np.full(len(x), np.inf)
    for a, b in mesh.nodes[ends]:
        t = np.clip((x - a) @ (b - a) / ((b - a) @ (b - a)), 0.0, 1.0)
        nearest = np.minimum(nearest, np.linalg.norm(x - a - t[:, None] * (b - a), axis=1))
    return float(nearest.max())
