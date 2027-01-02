# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Whether a heated or cooled solid buckles before it reaches its temperature (internal; ``galerkin.kernels``).

``thin_parts`` looks for thin parts under compression, without a solve; ``thermal_buckling`` finds the factor of the temperature
change at which the solid first buckles, on ten-node tetrahedra whatever elements the caller solved with: linear ones are 4 to
100 times too stiff in the bending of a thin strip.
"""
from dataclasses import dataclass, replace
import math

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import ArpackError, LinearOperator, eigsh

from . import _anisotropic3d
from ._elimination import DEFINITE_COUPLINGS, node_factor_counts, of_components
from ._quadratic_bulk3d import QuadraticBulk
from ._tetra_materials import region_property
from .buckling3d import D14, N14, NoPositive, definite_factor, geometric_stiffness, largest_theta
from .core.solve import out_of_memory, splu
from .mesh3d import Mesh3D, sorted_triple
from .quadratic_mesh3d import TET10_EDGES, QuadraticMesh3D

__all__ = ["BucklingScreen", "BucklingTooLarge", "ThermalBuckling", "ThinPart", "highest_strain", "lowest_modulus",
           "thermal_buckling", "thin_parts"]

#: a strain of LEAST_COEFFICIENT (thickness / length)^2 buckles no part. A strip with pinned ends takes pi^2 / 12 = 0.82 and one
#: with clamped ends pi^2 / 3, where the length is the strip's; the margin is for a compression that is uneven
LEAST_COEFFICIENT = 0.5
CLAMPED_COEFFICIENT = math.pi**2 / 3
#: of a free expansion, what a part shortens by at most, over that of the whole body: its two ends each move with a neighbour
MOVED = 2.0
#: a step between two thin parts is a face that turns by less than this, here as the cosine of 30 degrees
TURN = math.cos(math.pi / 6)
#: a neighbour this many times softer does not bend with a layer: the layer's thickness ends there
SOFTER = 10.0
#: the wave numbers looked at, as multiples of the lowest one of a part
WAVES = 2.0 ** np.arange(0, 9, 0.5)
#: the outline of a closed wall is longer outside than inside by 2 pi thicknesses round a tube and 8 round a box: beyond this it
#: has a fin
OUTLINES = 10.0
#: a part is cut across at most this many times; one that would need twice as many counts as a strip
MOST_CUTS = 1000
#: the outlines of one cross section have the same length at every cut but for this
SAME = 1.05
#: a solid whose materials differ more than this in Young's modulus is not read as one cross section
ALIKE = 2.0
#: the strain at which a wall buckles, over (thickness / width)^2: held along both edges by its neighbours, and along one
CLOSED, OPEN = 3.6, 0.37
#: the start of a ray on its face: off the centroid, from which a ray in a structured mesh runs along faces and edges
RAY_START = np.array([0.31, 0.33, 0.36])
#: the largest system that is factored, in displacement unknowns and in the numbers a factorization by fronts holds at once, and the
#: largest made by cutting the elements of the given mesh
MOST_UNKNOWNS, MOST_NUMBERS, MOST_REFINED = 250_000, 90_000_000, 60_000
#: a factor is at most 1 + (h k)^4 (1 + FLAT (h / t)^2) times too high: h the length of the elements, k the wave number of the mode,
#: t the thickness. Measured on clamped plates and strips 2 to 0.05 mm thick and 100 mm long with 4 to 28 elements along them
#: (h / t to 750): the second term is at most 0.0068 (h / t)^2, where h k is below 0.7. A factor below 1 is taken as it is when this
#: is at most 1 + FINE, one above 1 when it is at most 1 + SURE
FLAT, FINE, SURE = 0.008, 0.2, 0.1
#: cutting every element in two leaves at most this much of the error: 0.42 to 0.54 on plates of 0.1 to 1 mm with 5 and 8 elements to
#: 100 mm. A new mesh of half the size leaves far less, but cut flat elements are as flat as before
LEFT_BY_A_CUT = 0.55
#: below this h k the factor lies at most twice the last change lower
CLOSE = 1.5
#: factors above this are not looked for, and the real one is above 1 where the elements are at most this much too stiff
HIGHEST = 50.0
#: the eight tetrahedra of a ten-node one: its corners, then the four about the line between the midpoints of edges 01 and 23
EIGHT = np.array([(0, 4, 6, 7), (4, 1, 5, 8), (6, 5, 2, 9), (7, 8, 9, 3), (4, 9, 6, 5), (4, 9, 5, 8), (4, 9, 8, 7), (4, 9, 7, 6)])
#: the vertices of the face opposite each vertex of a tetrahedron
OPPOSITE = np.array([(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)])


class BucklingTooLarge(ValueError):
    """The ten-node system is larger than what this check factors. ``coarse``: the given mesh fits, but it is too coarse for the
    answer and cut elements are too many."""

    def __init__(self, text, coarse):
        super().__init__(text)
        self.coarse = coarse


@dataclass(frozen=True)
class ThinPart:
    """A thin part under compression, or a layer of one between much softer ones. In metres: ``thickness``, that of a plate of one
    material that bends and stretches as the part does, ``length``, its largest extent, and ``element``, the length of the elements
    along it. ``strain`` is the mean compressive stress through the thickness over Young's modulus, and ``factor`` an estimate of the
    factor on the load at which the part buckles with clamped ends: as a strip, with the support of softer layers, or, where it has one
    cross section all along, such as a tube, a box or an angle, as a column of that section or by its walls. ``profile``: whether it
    is such an estimate."""

    thickness: float
    length: float
    element: float
    strain: float
    factor: float
    profile: bool = False

    def excess(self) -> float:
        """How much too high a factor can be for a mode that this part's compression can drive: none has a shorter wave than
        k = sqrt(12 strain) / thickness."""
        flat = self.element / self.thickness
        return _excess(flat * math.sqrt(12 * self.strain), flat)


def _excess(wave, flat):
    """The bound on a factor's relative error, from h k and h / t."""
    return wave**4 * (1 + FLAT * flat**2)


@dataclass(frozen=True)
class ThermalBuckling:
    """``factor``: of the temperature change from the stress-free temperature, at which the solid buckles with every other load as
    it is; infinite when it does not below ``HIGHEST``. ``at_most``: the mesh is so coarse that the real factor may be far lower.
    ``loads_alone``: the other loads buckle it without any temperature change; ``factor`` is then 0. ``where``: the point (3,) in
    metres that moves most. ``least``: the factor is at least this, by the bound on the error of the elements; given when it is
    not below 1."""

    factor: float
    loads_alone: bool
    at_most: bool
    where: np.ndarray | None
    unknowns: int
    least: float = 0.0


# ------------------------------------------------------------------------------------------------ thin parts under compression

def _neighbours(tets, count):
    """(T, 4) the tetrahedron across the face opposite each vertex, -1 on the exterior."""
    if count**3 < 2**63:
        key = np.empty((len(tets), 4), dtype=np.int64)
        for k, corners in enumerate(OPPOSITE):
            low, middle, high = sorted_triple(*tets[:, corners].T)
            key[:, k] = (low * count + middle) * count + high
        key = key.ravel()
    else:
        key = np.unique(np.sort(tets[:, OPPOSITE].reshape(-1, 3), axis=1), axis=0, return_inverse=True)[1].ravel()
    order = np.argsort(key)
    same = np.flatnonzero(key[order[1:]] == key[order[:-1]])
    out = np.full(len(key), -1, dtype=np.int64)
    first, second = order[same], order[same + 1]
    out[first], out[second] = second // 4, first // 4
    return out.reshape(-1, 4)


def _cross(a, b):
    """``np.cross`` of (R, 3) rows, without its checks."""
    return np.column_stack((a[:, 1]*b[:, 2] - a[:, 2]*b[:, 1], a[:, 2]*b[:, 0] - a[:, 0]*b[:, 2], a[:, 0]*b[:, 1] - a[:, 1]*b[:, 0]))


def _walk(nodes, tets, neighbours, cells, entry, start, direction, far, goes_on):
    """Rays from ``start`` (R, 3) along ``direction`` through the tetrahedra, from ``cells`` that they enter by the face opposite
    vertex ``entry``: ``(length, out, passes)``. A ray ends where it leaves the solid or where ``goes_on(rays, next cells)`` is
    false; ``out`` is the slot 4 cell + vertex of the face it ends at and ``length`` its length, infinite beyond ``far``.
    ``passes`` lists (rays, cells, from, to) of every step."""
    passed, done, ends, passes = np.zeros(len(cells)), np.full(len(cells), np.inf), np.full(len(cells), -1, dtype=np.int64), []
    ray, cell, entry = np.arange(len(cells)), np.asarray(cells), np.asarray(entry)
    for _step in range(len(tets)):
        if not ray.size:
            break
        x = nodes[tets[cell]]
        first, second, third = (x[:, k] - x[:, 0] for k in (1, 2, 3))
        sides = np.stack((_cross(second, third), _cross(third, first), _cross(first, second)), axis=1)
        whole = np.einsum("ri,ri->r", first, sides[:, 0])[:, None]
        at, slope = np.empty((len(ray), 4)), np.empty((len(ray), 4))                   # of the barycentric coordinates
        np.divide(np.einsum("rki,ri->rk", sides, start[ray] - x[:, 0]), whole, out=at[:, 1:])
        np.divide(np.einsum("rki,ri->rk", sides, direction[ray]), whole, out=slope[:, 1:])
        at[:, 0], slope[:, 0] = 1 - at[:, 1:].sum(axis=1), -slope[:, 1:].sum(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            leaves = np.where(slope < 0, -at / slope, np.inf)
        leaves[np.arange(len(ray)), entry] = np.inf
        out = np.argmin(leaves, axis=1)
        now = np.maximum(leaves[np.arange(len(ray)), out], passed[ray])
        now = np.where(np.isfinite(now), now, passed[ray])                     # along a face to rounding: the next cell decides
        passes.append((ray, cell, passed[ray], now))
        passed[ray] = now
        following = neighbours[cell, out]
        ended = following < 0
        ended[~ended] = ~goes_on(ray[~ended], following[~ended])
        done[ray[ended]], ends[ray[ended]] = now[ended], 4 * cell[ended] + out[ended]
        go = ~ended & (now <= far)
        entry = np.argmax(neighbours[following[go]] == cell[go, None], axis=1)
        ray, cell = ray[go], following[go]
    done[done > far] = np.inf
    return done, ends, passes


class _Layers:
    """The layers of a solid seen from ``slots``, its exterior faces and the faces of each material towards a much softer one,
    straight inwards: the arrays ``thickness`` (bending, see ``ThinPart``; infinite where the solid is not thin),
    ``stretch`` (N/m, Young's modulus through the thickness), ``area``, ``element``, and of the softer layers on the two sides
    ``modulus`` and ``depth`` (2, F); ``strains`` of a stress."""

    def __init__(self, nodes, tets, far, young):
        neighbours = _neighbours(tets, len(nodes))
        here = np.repeat(young[:, None], 4, axis=1)
        self.mixed = young.max() > SOFTER * young.min()
        outside = neighbours < 0
        between = ~outside & (young[neighbours] * SOFTER < here) if self.mixed else np.zeros_like(outside)
        cells, opposite = np.nonzero(outside | between)
        self.faces = tets[cells[:, None], OPPOSITE[opposite]]
        self.outside = self.faces[outside[cells, opposite]]
        p = nodes[self.faces]
        normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        size = np.linalg.norm(normal, axis=1)
        self.area, start = size / 2, np.einsum("k,fki->fi", RAY_START, p)
        self.element = np.max([np.linalg.norm(p[:, a] - p[:, b], axis=1) for a, b in ((0, 1), (1, 2), (0, 2))], axis=0)
        inwards = normal / size[:, None]
        inwards *= np.sign(np.einsum("fi,fi->f", nodes[tets[cells, opposite]] - start, inwards))[:, None]
        own = young[cells]
        far = far * (2 if young.max() > young.min() else 1)                       # a laminate bends as a plate thinner than itself
        length, ends, passes = _walk(nodes, tets, neighbours, cells, opposite, start, inwards, far,
                                     lambda ray, cell: young[cell] * SOFTER >= own[ray])
        found = np.isfinite(length) & (length > 0)
        count = len(cells)
        self.thickness, self.stretch, self.passes = np.full(count, np.inf), np.zeros(count), []
        self.modulus, self.depth = np.zeros((2, count)), np.zeros((2, count))
        if not found.any():
            return
        moments = np.zeros((count, 3))
        for ray, cell, low, high in passes:
            on = found[ray]
            ray, cell, low, high = ray[on], cell[on], low[on], high[on]
            self.passes.append((ray, cell, high - low))
            moments[ray] += young[cell][:, None] * np.stack((high - low, (high**2 - low**2) / 2, (high**3 - low**3) / 3), axis=1)
        whole, first, second = moments[found].T
        self.thickness[found] = np.sqrt(np.maximum(12 * (second - first**2 / whole) / whole, 0))
        self.stretch[found] = whole
        if not between.any():
            return
        # the softer layer outside every face between two materials, and by the face that a ray ends at, the one on its other side
        row = np.full(4 * len(tets), -1, dtype=np.int64)
        row[4 * cells + opposite] = np.arange(count)
        soft = np.flatnonzero(between[cells, opposite])
        across = neighbours[cells[soft], opposite[soft]]
        depth, _, passes = _walk(nodes, tets, neighbours, across, np.argmax(neighbours[across] == cells[soft, None], axis=1), start[soft],
                                 -inwards[soft], far, lambda ray, cell: young[cell] * SOFTER < own[soft[ray]])
        lowest = np.full(len(soft), np.inf)
        for ray, cell, _low, _high in passes:
            np.minimum.at(lowest, ray, young[cell])
        self.modulus[0, soft], self.depth[0, soft] = lowest, np.minimum(depth, far)
        other = np.where(found, row[ends], -1)
        self.modulus[1], self.depth[1] = (np.where(other >= 0, one[0, other], 0.0) for one in (self.modulus, self.depth))

    def strains(self, stress):
        """(F,) the largest compressive principal value of the mean of ``stress`` (T, 3, 3) through each layer, over the mean of
        Young's modulus: a part that only bends has none."""
        force = np.zeros((len(self.thickness), 3, 3))
        for ray, cell, length in self.passes:
            force[ray] += length[:, None, None] * stress[cell]
        found = np.isfinite(self.thickness)
        strain = np.zeros(len(found))
        strain[found] = np.maximum(-np.linalg.eigvalsh(force[found])[:, 0], 0) / self.stretch[found]
        return strain

    def critical(self, mine, wave):
        """The least compressive strain that buckles each of the faces ``mine`` with a wave number of at least ``wave``: the
        bending of the layer, and half of what the softer layers beside it hold against a wave on their surface (an elastic layer
        whose far side is free; the other half is left to what it holds there)."""
        bending = (self.thickness[mine] * wave)**2 / 12
        if not self.modulus[:, mine].any():
            return bending
        best = np.full(len(mine), np.inf)
        for k in (wave * step for step in WAVES):
            deep = (k * self.depth[:, mine])**3
            held = np.sum(self.modulus[:, mine] * deep / (6 + deep), axis=0) / (4 * k * self.stretch[mine])
            best = np.minimum(best, bending * (k / wave)**2 + held)
        return best


def lowest_modulus(mesh, youngs_modulus=None, elasticity_tensor=None):
    """(T,) Young's modulus, the lowest along x, y and z of a directional material."""
    if elasticity_tensor is None:
        return np.broadcast_to(region_property(mesh, youngs_modulus, "youngs_modulus", positive=True), mesh.num_tets)
    tensor = _anisotropic3d.tensor_table(mesh, elasticity_tensor)
    kinds, which = np.unique(tensor.reshape(len(tensor), -1), axis=0, return_inverse=True)
    lowest = np.array([1 / np.diag(np.linalg.inv(kind.reshape(6, 6)))[:3].max() for kind in kinds])
    return lowest[which.ravel()]


def _cut(tets, outside, above):
    """A plane through the solid: ``(pieces, loops, ends)``, how many pieces of the solid it cuts, for each exterior face it cuts the
    number of its outline, and the two mesh edges (S, 2, 2) between which the cut of that face runs. ``above``: (N,) whether each
    node is on the one side."""
    count = len(above)

    def joined(simplices, pairs):
        """The simplices that share a cut edge, numbered by group, and the cut edges of each as keys (-1: not cut)."""
        ends = simplices[:, pairs]
        keys = np.where(above[ends[:, :, 0]] != above[ends[:, :, 1]], ends.min(axis=2) * count + ends.max(axis=2), -1)
        row, column = np.nonzero(keys >= 0)
        edges, which = np.unique(keys[row, column], return_inverse=True)
        graph = coo_matrix((np.ones(len(row)), (row, len(simplices) + which.ravel())), shape=(len(simplices) + len(edges),) * 2)
        return np.unique(connected_components(graph, directed=False)[1][:len(simplices)], return_inverse=True)[1].ravel(), keys
    side = above[tets]
    crossed = tets[side.any(axis=1) & ~side.all(axis=1)]
    pieces = joined(crossed, np.array([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]))[0].max(initial=-1) + 1
    side = above[outside]
    faces = outside[side.any(axis=1) & ~side.all(axis=1)]
    loops, keys = joined(faces, np.array([(0, 1), (0, 2), (1, 2)]))
    two = np.sort(keys, axis=1)[:, 1:]                                          # a plane cuts two of the three edges of a face
    return pieces, loops, np.stack((two // count, two % count), axis=2)


def _profile(nodes, tets, outside, mine, thickness, known):
    """The least strain that buckles a part of one cross section with clamped ends: as a column, 4 pi^2 (r / L)^2 with the radius
    of gyration r, or its walls as plates as wide as the section, ``CLOSED`` (t / w)^2 in a tube or a box and ``OPEN`` (t / w)^2,
    for a wall with a free edge, in any other, where the two act together. 0 for a part without one.

    The solid is cut across the part, whose nodes are ``mine``, at every ``thickness`` along it. Every cut must be one piece with
    the same outlines: one, or two, one within the other, whose lengths differ by no more than those of a closed wall do. Legs
    side by side, a frame, a window and a tube with a fin thus leave it the strip it would be without the rest, which buckles
    first. ``known``: a dict that keeps the answers, since the faces within and without a tube are two parts."""
    centred = nodes[mine] - nodes[mine].mean(axis=0)
    along = np.linalg.eigh(centred.T @ centred)[1][:, 2]
    along = along * np.sign(along[np.argmax(np.abs(along))])
    place = nodes @ along
    key = (*np.round(along, 2), *np.round(np.array([place[mine].min(), place[mine].max(), thickness]) / thickness, 1))
    if key not in known:
        known[key] = _profile_strain(nodes, tets, outside, place, place[mine].min(), place[mine].max(), thickness)
    return known[key]


def _profile_strain(nodes, tets, outside, place, low, high, thickness):
    """``_profile`` between ``low`` and ``high`` of ``place`` (N,), the nodes' coordinate along the part."""
    whole = high - low
    count = max(3, math.ceil(whole / thickness))
    if count > 2 * MOST_CUTS:
        return 0.0
    count = min(count, MOST_CUTS)
    least, widest, outlines = math.inf, 0.0, []
    places = np.linspace(low + 1e-3 * whole, high - 1e-3 * whole, count)
    # the middle first: most parts that are no tube are told by it
    for at in np.roll(places, -(len(places) // 2)):
        pieces, loops, ends = _cut(tets, outside, place > at)
        if pieces != 1 or loops.max(initial=-1) not in (0, 1):
            return 0.0
        a, b = nodes[ends[:, :, 0]], nodes[ends[:, :, 1]]
        share = ((at - place[ends[:, :, 0]]) / (place[ends[:, :, 1]] - place[ends[:, :, 0]]))[:, :, None]
        points = a + share * (b - a)
        length = np.linalg.norm(points[:, 1] - points[:, 0], axis=1)
        middle = points.mean(axis=1)
        outline = np.sort(np.bincount(loops, length))
        outlines.append(outline)
        if len(outline) != len(outlines[0]) or np.any(np.max(outlines, axis=0) > SAME * np.min(outlines, axis=0)):
            return 0.0
        if len(outline) == 2 and outline[1] - outline[0] > OUTLINES * thickness:
            return 0.0
        middle = middle - np.average(middle, axis=0, weights=length)
        _, second, largest = np.linalg.eigvalsh((middle * length[:, None]).T @ middle / length.sum())
        least, widest = min(least, second), max(widest, largest)
    if not least > thickness**2:                                               # flat: a strip
        return 0.0
    column, wall = 4 * math.pi**2 * least / whole**2, thickness**2 / (8 * widest)
    if len(outlines[0]) == 2:
        return float(min(column, CLOSED * wall))
    return float(1 / (1 / column + 1 / (OPEN * wall)))                         # it turns as it bends: lower than either


def highest_strain(stress, young) -> float:
    """At least the largest compressive principal stress of any cell over its modulus: a row's sum (Gershgorin), which needs no
    eigenvalues."""
    xx, yy, zz = (stress[:, k, k] for k in range(3))
    xy, xz, yz = (np.abs(stress[:, a, b]) for a, b in ((0, 1), (0, 2), (1, 2)))
    return float(np.max(np.maximum(np.maximum(xy + xz - xx, xy + yz - yy), xz + yz - zz) / young, initial=0.0))


def _steps(nodes, layers, others, level):
    """(S, 2) pairs of nodes that the faces ``others``, those of no thin part, join where they are the face of a step between two
    thicknesses: faces that lie in one surface make one, and it is no wider than ``level``."""
    if not len(others):
        return np.empty((0, 2), dtype=np.int64)
    faces, count = layers.faces[others], len(nodes)
    p = nodes[faces]
    normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    edges = np.sort(faces[:, [(0, 1), (1, 2), (0, 2)]].reshape(-1, 2), axis=1)
    key = edges[:, 0] * count + edges[:, 1]
    order = np.argsort(key, kind="stable")
    same = np.flatnonzero(key[order[1:]] == key[order[:-1]])
    a, b = order[same] // 3, order[same + 1] // 3
    flat = np.abs(np.einsum("fi,fi->f", normal[a], normal[b])) > TURN
    graph = coo_matrix((np.ones(int(flat.sum())), (a[flat], b[flat])), shape=(len(faces),) * 2)
    patch = connected_components(graph, directed=False)[1]
    low, high = np.full((patch.max() + 1, 3), np.inf), np.full((patch.max() + 1, 3), -np.inf)
    for corner in range(3):
        np.minimum.at(low, patch, p[:, corner])
        np.maximum.at(high, patch, p[:, corner])
    narrow = (np.bincount(patch, layers.area[others]) <= level * np.linalg.norm(high - low, axis=1))[patch]
    return faces[narrow][:, [(0, 1), (0, 2)]].reshape(-1, 2)


class BucklingScreen:
    """Where a ``Mesh3D`` may buckle, for one stress after another and without a solve.

    From every exterior face the thickness is measured straight through the solid, so that a thin plate between thick blocks is
    found, and from every face of a material towards one at least ``SOFTER`` times softer, so that a foil on a pad is. Faces up to a
    thickness that hang together make a part, for each halving of the thickness, and so do those with a step between them. ``highest``: the largest compressive strain of
    the stresses to come (``highest_strain``); a part too thick to buckle at it is not looked for."""

    def __init__(self, mesh, highest, *, youngs_modulus=None, elasticity_tensor=None):
        self.nodes, self.tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets, dtype=np.int64)
        self.young = np.asarray(lowest_modulus(mesh, youngs_modulus, elasticity_tensor))
        self.levels, self.profiles = [], {}
        if not highest > 0:
            return
        far = float(np.linalg.norm(np.ptp(self.nodes, axis=0))) * math.sqrt(highest / LEAST_COEFFICIENT)
        layers = self.layers = _Layers(self.nodes, self.tets, far, self.young)
        self.size = float(np.linalg.norm(np.ptp(self.nodes, axis=0)))
        level, least = far, layers.thickness.min(initial=np.inf)
        while level >= least:
            mine = np.flatnonzero(layers.thickness <= level)
            ends = layers.faces[mine]
            graph = coo_matrix((np.ones(2 * len(mine)), (np.repeat(ends[:, 0], 2), ends[:, 1:].ravel())), shape=(len(self.nodes),) * 2)
            label = connected_components(graph, directed=False)[1]
            length = self._level(mine, label[ends[:, 0]])
            # a neck between two bars bends like a hinge, and the three buckle as one: thin parts on the two sides of a step
            steps = _steps(self.nodes, layers, np.flatnonzero(~(layers.thickness <= level)), level)
            if steps.size:
                row = np.concatenate((ends[:, 0], ends[:, 0], steps[:, 0]))
                graph = coo_matrix((np.ones(len(row)), (row, np.concatenate((ends[:, 1], ends[:, 2], steps[:, 1])))), shape=graph.shape)
                whole = connected_components(graph, directed=False)[1][ends[:, 0]]
                longest = np.zeros(len(self.nodes))
                np.maximum.at(longest, whole, length)
                self._level(mine, whole, longest)
            level /= 2

    def _level(self, mine, label, longest=None):
        """Add the parts of the faces ``mine``, those of one ``label`` being one, and give each face the length of its part.
        ``longest``: for each label a length; only parts longer than it are added."""
        layers, ends = self.layers, self.layers.faces[mine]
        part = np.unique(label, return_inverse=True)[1].ravel()
        low, high = np.full((part.max() + 1, 3), np.inf), np.full((part.max() + 1, 3), -np.inf)
        for corner in range(3):
            np.minimum.at(low, part, self.nodes[ends[:, corner]])
            np.maximum.at(high, part, self.nodes[ends[:, corner]])
        length = np.linalg.norm(high - low, axis=1)
        each = length[part]
        if longest is not None:
            more = each > SAME * longest[label]
            if not more.any():
                return each
            kept, part = np.unique(part[more], return_inverse=True)
            mine, part, length = mine[more], part.ravel(), length[kept]
        area = layers.area[mine]
        share = area / np.bincount(part, area)[part]
        # a face's share of the demand of its part, for each unit of its strain
        least_of, clamped_of = (share / layers.critical(mine, math.sqrt(12 * coefficient) / length[part])
                                for coefficient in (LEAST_COEFFICIENT, CLAMPED_COEFFICIENT))
        self.levels.append((mine, part, length, share, least_of, clamped_of))
        return each

    def bound(self, stress=None, expansion=None) -> float:
        """At least the inverse of the factor on ``stress`` (T, 3, 3) Pa at which the solid buckles, as far as the margin of
        ``LEAST_COEFFICIENT`` goes: below 1 it does not. ``expansion``: for the stress of any temperature whose free expansion is at
        most this strain. What long neighbours expand by may all go into a short part between them."""
        if not self.levels:
            return 0.0
        if stress is None:
            return max(float((np.bincount(part, least) * MOVED * expansion * self.size / length).max())
                       for _, part, length, _, least, _ in self.levels)
        strains = self.layers.strains(np.asarray(stress, dtype=float))
        return max(float(np.bincount(part, least * strains[mine]).max()) for mine, part, _, _, least, _ in self.levels)

    def parts(self, stress) -> list:
        """The thin parts that are under so much compression that they may buckle, the nearest to buckling first: those whose
        compressive strain is, as a mean over the area, at least what buckles them with a margin (``LEAST_COEFFICIENT``)."""
        if not self.levels:
            return []
        layers, strains, found = self.layers, self.layers.strains(np.asarray(stress, dtype=float)), []
        alike = ALIKE * float(self.young.min()) >= float(self.young.max())
        for mine, part, length, share, least, clamped in self.levels:
            strain = strains[mine]
            thickness, element, mean, demand = (np.bincount(part, value) for value in (
                share * layers.thickness[mine], share * layers.element[mine], share * strain, clamped * strain))
            for k in np.flatnonzero(np.bincount(part, least * strain) >= 1):
                here = mine[part == k]
                own = _profile(self.nodes, self.tets, layers.outside, np.unique(layers.faces[here]), float(layers.thickness[here].min()),
                               self.profiles) if alike else 0.0
                found.append(ThinPart(float(thickness[k]), float(length[k]), float(element[k]), float(mean[k]),
                                      max(1 / float(demand[k]), own / float(mean[k])), own > 0))
        return sorted(found, key=lambda one: one.factor)


def thin_parts(mesh, *, stress, youngs_modulus=None, elasticity_tensor=None) -> list:
    """``BucklingScreen.parts`` of one ``stress`` (T, 3, 3) Pa: an empty list for a solid that cannot buckle under it."""
    stress = np.asarray(stress, dtype=float)
    highest = highest_strain(stress, np.asarray(lowest_modulus(mesh, youngs_modulus, elasticity_tensor)))
    return BucklingScreen(mesh, highest, youngs_modulus=youngs_modulus, elasticity_tensor=elasticity_tensor).parts(stress)


# ------------------------------------------------------------------------------------------------ the factor

def _lifted(quadratic, fixed):
    """{dof: value} of the ten-node mesh from ``fixed``, {(vertex, component): value}: the midpoint of an edge is held where a whole
    exterior face beside it is."""
    linear = quadratic.linear_mesh
    value = np.full((quadratic.num_nodes, 3), np.nan)
    for (node, component), given in fixed.items():
        value[node, component] = given
    faces = quadratic.lift_faces(linear.boundary_faces())
    for component in range(3):
        held = faces[~np.isnan(value[faces[:, :3], component]).any(axis=1)]
        for k, (a, b) in enumerate(TET10_EDGES[:3]):
            value[held[:, 3 + k], component] = (value[held[:, a], component] + value[held[:, b], component]) / 2
    return value


def _refined(quadratic):
    """The ``Mesh3D`` of ``quadratic`` with every tetrahedron cut into eight; its vertices are the nodes of ``quadratic``."""
    linear = quadratic.linear_mesh
    return Mesh3D(quadratic.nodes, quadratic.tets[:, EIGHT].reshape(-1, 4), region_names=linear.region_names,
                  regions=None if linear.regions is None else np.repeat(linear.regions, 8))


def _check_size(quadratic, free, most):
    """``BucklingTooLarge`` before any matrix is made."""
    unknowns = 3 * quadratic.num_nodes
    if unknowns > most:
        raise BucklingTooLarge(f"{unknowns:,} unknowns with ten-node elements{' of half the size' * (most != MOST_UNKNOWNS)}; the "
                               f"limit is {most:,}", most != MOST_UNKNOWNS)
    if unknowns < 60_000:                                                      # a compact cube of this size is below the limit
        return
    nodes = np.unique(free // 3)
    number = np.full(quadratic.num_nodes, -1)
    number[nodes] = np.arange(len(nodes))
    cells = number[quadratic.tets]
    rows, columns = np.repeat(cells, 10, axis=1).ravel(), np.tile(cells, (1, 10)).ravel()
    both = (rows >= 0) & (columns >= 0)
    graph = coo_matrix((np.ones(int(both.sum())), (rows[both], columns[both])), shape=(len(nodes),) * 2).tocsc()
    held = node_factor_counts(graph, quadratic.nodes[nodes])
    if held is not None and held["numbers"] > MOST_NUMBERS:
        raise BucklingTooLarge(f"the factorization with ten-node elements holds {held['numbers']:,} numbers; the limit is "
                               f"{MOST_NUMBERS:,}", False)


def _stress(bulk, displacement, thermal_strain):
    """(T, Q, 3, 3) at the quadrature points of ``geometric_stiffness``."""
    gradient = np.einsum("qak,tkj->tqaj", D14, bulk.gradients)
    strain = np.einsum("tqaj,tai->tqij", gradient, displacement[bulk.mesh.tets])
    strain = (strain + strain.swapaxes(-1, -2)) / 2
    if bulk.tensor is not None:
        elastic = _anisotropic3d.components(strain)
        if thermal_strain is not None:
            elastic = elastic - np.einsum("qa,tak->tqk", N14, thermal_strain)
        return _anisotropic3d.stress_tensor(bulk.tensor[:, None], elastic)
    if thermal_strain is not None:
        strain = strain - np.einsum("qa,ta->tq", N14, thermal_strain)[:, :, None, None] * np.eye(3)
    trace = np.trace(strain, axis1=-2, axis2=-1)
    return bulk.lame[:, None, None, None] * trace[:, :, None, None] * np.eye(3) + 2 * bulk.shear[:, None, None, None] * strain


def _first(softening, stiffness, factor, elimination):
    """(theta, mode) of the largest theta of ``softening`` phi = theta ``stiffness`` phi; (0, None) when 1 / theta is above
    ``HIGHEST``. ``factor`` is that of ``stiffness``."""
    size = stiffness.shape[0]
    if size > 96:
        try:
            theta, mode = eigsh(softening, k=1, M=stiffness, Minv=LinearOperator(stiffness.shape, matvec=factor.solve, dtype=float),
                                which="LA", tol=1e-3, ncv=min(12, size), maxiter=20,
                                v0=np.random.default_rng(0).standard_normal(size))
            return (float(theta[0]), mode[:, 0]) if theta[0] * HIGHEST >= 1 else (0.0, None)
        except ArpackError:                                                     # no theta stands out: most often none is positive
            pass
    try:
        theta, modes = largest_theta(softening, stiffness, 1, HIGHEST, elimination)
    except NoPositive:
        return 0.0, None
    return float(theta[0]), modes[:, 0]


def _resolution(quadratic, mode):
    """The length of the elements times the wave number of a mode (N, 3), by the energy of its slopes."""
    bulk = quadratic.linear_mesh
    x = bulk.nodes[bulk.tets]
    edges = np.stack((x[:, 1] - x[:, 0], x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]), axis=1)
    length = np.linalg.norm(np.ptp(x, axis=1), axis=1)
    value = mode[bulk.tets]
    slope = np.linalg.solve(edges, value[:, 1:] - value[:, :1])
    volume = np.asarray(bulk.volumes())
    return math.sqrt(float(np.sum(volume * length**2 * np.sum(slope**2, axis=(1, 2)))
                           / np.sum(volume * np.mean(np.sum(mode[quadratic.tets]**2, axis=2), axis=1))))


def _once(linear, quadratic, value, temperature, load, material, expansion, most):
    """(``ThermalBuckling``, resolution of its mode) on one ten-node mesh."""
    free = np.flatnonzero(np.isnan(value.ravel()))
    _check_size(quadratic, free, most)
    bulk = QuadraticBulk(quadratic, **material)
    if bulk.tensor is None:
        alpha = region_property(linear, expansion, "linear_expansion_coefficient", positive=False)
    else:
        alpha = _anisotropic3d.expansion_table(linear, expansion)
    strain = bulk.thermal_strain(temperature, alpha)
    whole = bulk.stiffness.tocsr()
    stiffness = whole[free][:, free].tocsc()
    elimination = of_components(quadratic.nodes, free, DEFINITE_COUPLINGS, definite=True)

    def factored(matrix):
        # an entry that rounding makes exactly zero on one side only would leave a pattern that the fronts refuse, for SuperLU at
        # several times their time
        matrix = ((matrix + matrix.T) / 2).tocsc()
        found = elimination(splu, matrix)
        return definite_factor(matrix) if found is None else found
    factor = factored(stiffness)
    if factor is None:
        raise ValueError("the supported stiffness is not positive definite")

    def softening(force, start, thermal):
        u = start.copy()
        u[free] = factor.solve(force[free] - (whole[free] @ start if np.any(start) else 0))
        return -geometric_stiffness(quadratic, _stress(bulk, u.reshape(-1, 3), thermal))[free][:, free].tocsr()

    def result(theta, mode, alone=False):
        if mode is None:
            return ThermalBuckling(math.inf, False, False, None, 3 * quadratic.num_nodes), 0.0
        shape = np.zeros(3 * quadratic.num_nodes)
        shape[free] = mode
        shape = shape.reshape(-1, 3)
        where = quadratic.nodes[int(np.argmax(np.sum(shape**2, axis=1)))]
        return (ThermalBuckling(0.0 if alone else 1 / theta, alone, False, where, 3 * quadratic.num_nodes), _resolution(quadratic, shape))
    zero, given = np.zeros(3 * quadratic.num_nodes), np.nan_to_num(value.ravel())
    heat = softening(bulk.thermal_load(strain).ravel(), zero, strain)
    if not np.any(load) and not np.any(given):
        return result(*_first(heat, stiffness, factor, elimination))
    force = np.zeros((quadratic.num_nodes, 3))
    force[:len(load)] = load
    other = softening(force.ravel(), given, None)
    # Under both together the solid is stable exactly when the temperature's own factor is above 1 and the other loads alone do not
    # buckle it: K + K_sigma is definite on the whole way from no load to the loads if it is at its end.
    alone = (stiffness - other).tocsc()
    held = factored(alone)
    if held is None:
        if factored(alone - heat) is not None:                                 # the tension of a cooled solid holds it
            return result(0.0, None)
        return result(*_first(other, stiffness, factor, elimination), alone=True)
    return result(*_first(heat, alone, held, None))


def thermal_buckling(mesh, parts, *, temperature, stress_free_temperature, linear_expansion_coefficient, prescribed_displacement,
                     youngs_modulus=None, poisson_ratio=None, elasticity_tensor=None, force=None) -> ThermalBuckling:
    """The factor of ``temperature - stress_free_temperature`` at which a supported solid first buckles by linear theory, while
    its other loads stay as they are: K + K_sigma(other loads) + factor K_sigma(temperature) is then singular.

    ``mesh`` is a ``Mesh3D`` in metres, ``temperature`` (N,) K at its vertices and ``prescribed_displacement`` the solvers'
    {(vertex, component): m}. ``parts``: what ``thin_parts`` found in it, by which the mesh is judged. ``force``: (M, 3) N at the
    vertices, or at the nodes of ``QuadraticMesh3D(mesh)``. Ten-node elements give a factor that is too high on a coarse mesh, so
    where the mesh is too coarse, for the mode or for saying that none is below 1, it is found again with every tetrahedron cut
    into eight. ``BucklingTooLarge`` beyond ``MOST_UNKNOWNS`` or ``MOST_NUMBERS``, or ``MOST_REFINED`` for cut elements."""
    change = np.asarray(temperature, dtype=float) - float(stress_free_temperature)
    load = np.zeros((1, 3)) if force is None else np.asarray(force, dtype=float)
    material = ({"youngs_modulus": youngs_modulus, "poisson_ratio": poisson_ratio} if elasticity_tensor is None
                else {"elasticity_tensor": elasticity_tensor})
    fixed, most = prescribed_displacement, MOST_UNKNOWNS
    found, before, error = None, math.inf, 0.0
    flat = max((part.element / part.thickness for part in parts), default=0.0)
    excess = max((part.excess() for part in parts), default=0.0)
    while True:
        quadratic = QuadraticMesh3D(mesh)
        value = _lifted(quadratic, fixed)
        try:
            try:
                found, resolution = _once(mesh, quadratic, value, change, load, material, linear_expansion_coefficient, most)
            except SystemError as exc:
                if out_of_memory(exc):                                          # SuperLU's way to say so
                    raise MemoryError("the factorization found no memory") from exc
                raise
        except BucklingTooLarge:
            if found is not None and found.factor < 1:
                return replace(found, at_most=True)
            raise
        if found.loads_alone:
            return found
        if found.factor < 1:
            if max(_excess(resolution, flat), error) <= FINE:
                return found
        else:
            lowest = found.factor - 2 * (before - found.factor) if resolution < CLOSE else 0.0
            if excess <= SURE or min(found.factor, HIGHEST) >= 1 + excess or 1 <= lowest < HIGHEST:
                return replace(found, least=max(min(found.factor, HIGHEST) / (1 + excess), min(lowest, HIGHEST)))
        before, flat = found.factor, flat / 2
        excess, error = LEFT_BY_A_CUT * excess, LEFT_BY_A_CUT * max(_excess(resolution, 2 * flat), error)
        mesh = _refined(quadratic)
        most = MOST_REFINED
        change = np.concatenate((change, change[quadratic.edges].mean(axis=1)))
        fixed = {(int(n), int(c)): float(value[n, c]) for n, c in np.argwhere(~np.isnan(value))}
