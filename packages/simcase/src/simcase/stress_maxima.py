# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``I-STRESS-UNBOUNDED``: the largest stress of a 3D run stands at an edge where the exact stress has no upper limit.

Only the surroundings of the tetrahedron with the largest von Mises stress are looked at, so the search costs next to nothing
and no second solve is made. Around each mesh edge there the tetrahedra form sectors of material between two faces, with their
materials and with what the solve held at the nodes of those faces. Close to such an edge the displacement goes as r^L, with the
stress as r^(L - 1): ``exponent`` finds L from finite elements over the angle, for any elastic constants and any held
components, and whether a load or a thermal strain leaves a logarithm. ``results.mesh_check`` makes the same judgement from two
meshes (``listed_lines``). docs/packages/simcase/mesh_check.md holds the contract.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
import math

import numpy as np

from .diagnostics import guarded_check

CODE = "I-STRESS-UNBOUNDED"
#: the largest stress is at an edge within this many of its tetrahedron's longest edges
REACH = 1.5
#: an exponent from here on is left out: such a stress grows by less than 3 % with each halving of the elements
HIGHEST = 0.957
#: degrees: a mesh edge between faces that turn by less than this is inside one face of the part; more where nothing tells the curved ones
FLAT, CURVED = 1.0, 35.0
#: a stress below this share of the stiffness is rounding
ROUNDING = 1e-13
#: degrees: a re-entrant edge that turns by less is one of a polygon drawn for a curve
POLYGON = 30.0
#: the elements over the angle: at most so wide (degrees), and their order
WIDEST, ORDER = 90.0, 5


# ----------------------------------------------------------------------------- the field at an edge

@lru_cache(maxsize=1)
def _element():
    """Weights, values (Q, P + 1) and slopes of the Lagrange polynomials at Chebyshev points on [0, 1], at Gauss points."""
    nodes = (1 - np.cos(np.pi * np.arange(ORDER + 1) / ORDER)) / 2
    x, w = np.polynomial.legendre.leggauss(ORDER + 2)
    x, w = (x + 1) / 2, w / 2
    power = np.linalg.inv(np.vander(nodes, increasing=True))
    v = np.vander(x, ORDER + 1, increasing=True)
    slope = np.zeros_like(v)
    slope[:, 1:] = v[:, :-1] * np.arange(1, ORDER + 1)
    return w, v @ power, slope @ power


def tensor(youngs_modulus, poisson_ratio) -> np.ndarray:
    """(3, 3, 3, 3) of an isotropic material."""
    e, nu, d = float(youngs_modulus), float(poisson_ratio), np.eye(3)
    lam, mu = e * nu / ((1 + nu) * (1 - 2 * nu)), e / (2 * (1 + nu))
    return lam * np.einsum("ij,kl->ijkl", d, d) + mu * (np.einsum("ik,jl->ijkl", d, d) + np.einsum("il,jk->ijkl", d, d))


def exponent(sectors, frame, held=None, pulls=None):
    """``(L, logarithm)``: the smallest exponent in 0 < L < ``HIGHEST``, None without one, and whether the given loads leave a
    stress that grows as the logarithm of the distance.

    ``sectors``: [(start, end, C, s)] in rad, one after the other, with the elastic constants C (3, 3, 3, 3) and the stress s (3, 3)
    that a uniform temperature would set up in the held material. ``frame`` (3, 3): the directions of the angles 0 and 90 degrees and
    the edge's own. ``held``: the components held on the first and on the last face, None where material surrounds the edge.
    ``pulls``: the tractions on those two faces."""
    scale = max(float(np.abs(c).max()) for _a, _b, c, _s in sectors)
    parts = []
    for a, b, c, s in sectors:
        m = max(1, math.ceil((b - a) / math.radians(WIDEST) - 1e-6))
        parts += [(a + (b - a) * q / m, (b - a) / m, c / scale, s / scale) for q in range(m)]
    count = ORDER * len(parts) + (1 if held is not None else 0)
    size = 3 * count
    k0, tr, k2, load = np.zeros((size, size)), np.zeros((size, size)), np.zeros((size, size)), np.zeros(size)
    w, value, slope = _element()
    for e, (start, width, c, s) in enumerate(parts):
        theta = start + width * np.polynomial.legendre.leggauss(ORDER + 2)[0] / 2 + width / 2
        out = np.cos(theta)[:, None] * frame[0] + np.sin(theta)[:, None] * frame[1]
        round_ = -np.sin(theta)[:, None] * frame[0] + np.cos(theta)[:, None] * frame[1]
        q = {(p, r): np.einsum("ijkl,qj,ql->qik", c, x, y) for p, x in (("r", out), ("t", round_)) for r, y in (("r", out), ("t", round_))}
        ww, d = w * width, slope / width
        rows = (3 * ((ORDER * e + np.arange(ORDER + 1)) % count)[:, None] + np.arange(3)).ravel()
        put = np.ix_(rows, rows)
        form = lambda h, m, g: np.einsum("q,qa,qik,qb->aibk", ww, h, m, g).reshape(len(rows), -1)                # noqa: E731
        k0[put] += form(d, q["t", "t"], d)
        tr[put] += form(d, q["t", "r"], value)
        k2[put] += form(value, q["r", "r"], value)
        np.add.at(load, rows, (np.einsum("q,qa,qi->ai", ww, d, round_ @ s) - np.einsum("q,qa,qi->ai", ww, value, out @ s)).ravel())
    free = np.ones(size, dtype=bool)
    if held is not None:
        for end, components in zip((0, count - 1), held):
            free[[3 * end + i for i in components]] = False
        for end, pull in zip((0, count - 1), pulls or ((0, 0, 0),) * 2):
            load[3 * end:3 * end + 3] += np.asarray(pull, dtype=float) / scale
    k0, tr, k2, load = k0[np.ix_(free, free)], tr[np.ix_(free, free)], k2[np.ix_(free, free)], load[free]
    k1, n = tr - tr.T, len(load)
    inverse = np.linalg.inv(k2)
    roots = np.linalg.eigvals(np.block([[np.zeros((n, n)), np.eye(n)], [inverse @ k0, inverse @ k1]]))
    inside = roots.real[(roots.real > 0.02) & (roots.real < HIGHEST)]
    logarithm = False
    if np.linalg.norm(load) > 0:
        # a load that no field r g(theta) carries adds r log(r) g1(theta), with g1 such a field of its own; a turn g1 has no stress
        u, s, v = np.linalg.svd(k0 + k1 - k2)
        none = s <= 1e-6 * s[0]
        left, right = u[:, none], v[none].T
        rest = left.T @ load
        if np.linalg.norm(rest) > 1e-4 * np.linalg.norm(load):
            g = right @ np.linalg.lstsq(left.T @ (k1 - 2 * k2) @ right, rest, rcond=1e-8)[0]
            logarithm = bool(g @ (k0 + tr + tr.T + k2) @ g > 1e-4 * (g @ k2 @ g))
    return (float(inside.min()) if len(inside) else None), logarithm


# ----------------------------------------------------------------------------- the edges around the largest stress

@dataclass(frozen=True)
class Edge:
    """An edge without an upper limit: ``distance`` (m) from the middle of the tetrahedron with the largest stress, ``L`` (None
    for a logarithm alone), ``logarithm``, ``kind`` ("support", "material", "corner" or "load") and its two ends (m)."""
    distance: float
    exponent: float | None
    logarithm: bool
    kind: str
    ends: np.ndarray


_FACES = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])
_EDGES = np.array([[0, 1, 2, 3], [0, 2, 1, 3], [0, 3, 1, 2], [1, 2, 0, 3], [1, 3, 0, 2], [2, 3, 0, 1]])


def _cross(a, b) -> np.ndarray:
    """``numpy.cross`` of two vectors, without its cost for so few numbers."""
    (x, y, z), (u, v, w) = a.tolist(), b.tolist()
    return np.array([y * w - z * v, z * u - x * w, x * v - y * u])


class Body:
    """What the solve was given. ``stiffness``: the elastic constants of each region; ``strain``: the free strain (3, 3) of a
    uniform temperature, None without heat; ``held``: (N, 3) bool; ``pulls``: [(faces (F, 3), traction)]; ``surfaces``:
    (centre, radius, axis or None) of the cylinders and spheres, None where nothing tells the curved faces; ``cuts``:
    faces (F, 3) where the body goes on, whose edges are not judged."""

    def __init__(self, mesh, stiffness, strain, held, pulls=(), surfaces=(), cuts=()):
        self.x, self.tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets)
        self.regions = np.zeros(len(self.tets), dtype=int) if mesh.regions is None else np.asarray(mesh.regions)
        self.stiffness, self.held, self.pulls, self.surfaces = stiffness, held, pulls, surfaces
        self._known: dict = {}                                                            # (two nodes) -> ``_judge``
        self._faces: dict = {}                                                            # (three nodes) -> ``_face``
        self.cuts = {tuple(f) for faces in cuts for f in np.sort(np.asarray(faces), axis=1).tolist()}
        self.stress = [np.zeros((3, 3)) if strain is None else np.einsum("ijkl,kl->ij", c, e)
                       for c, e in zip(stiffness, strain or stiffness)]
        key = lambda c, s: (np.round(c / np.abs(c).max(), 9).tobytes(), float(np.abs(c).max()), s.tobytes())        # noqa: E731
        kinds = [key(c, s) for c, s in zip(self.stiffness, self.stress)]
        self.material = [kinds.index(k) for k in kinds]                                   # regions of equal material are one

    def edges(self, tet) -> list:
        """The ``Edge``s within ``REACH`` of the tetrahedron ``tet``, nearest first."""
        corners = self.x[self.tets[tet]]
        centre, size = corners.mean(axis=0), max(np.linalg.norm(a - b) for a in corners for b in corners)
        near = np.einsum("ni,ni->n", self.x - centre, self.x - centre) <= ((REACH + 1) * size) ** 2
        around = np.flatnonzero(near[self.tets].any(axis=1))
        tets, n = self.tets[around].astype(np.int64), len(self.x)
        material = np.array(self.material)[self.regions[around]]
        # the faces on the skin and between two materials, and their edges near enough
        faces = np.sort(tets[:, _FACES].reshape(-1, 3), axis=1)
        _, first, which, count = np.unique((faces[:, 0] * n + faces[:, 1]) * n + faces[:, 2], return_index=True, return_inverse=True,
                                           return_counts=True)
        owner, which = np.repeat(material, 4), which.ravel()
        differs = np.zeros(len(first), dtype=bool)
        differs[which[owner != owner[first][which]]] = True
        faces = faces[first][((count == 1) | differs) & near[faces[first]].any(axis=1)]
        pairs = np.unique(faces[:, [[0, 1], [0, 2], [1, 2]]].reshape(-1, 2), axis=0)
        p, d = self.x[pairs[:, 0]], self.x[pairs[:, 1]] - self.x[pairs[:, 0]]
        s = np.clip(np.einsum("ei,ei->e", centre - p, d) / np.einsum("ei,ei->e", d, d), 0.0, 1.0)
        distance = np.linalg.norm(centre - p - s[:, None] * d, axis=1)
        close = distance <= REACH * size
        rings = {e: (v, []) for e, v in zip(map(tuple, pairs[close].tolist()), distance[close].tolist())}
        border = set(map(tuple, faces.tolist()))
        for f in border & self.cuts:
            for e in ((f[0], f[1]), (f[0], f[2]), (f[1], f[2])):
                rings.pop(e, None)
        if not rings:
            return []
        ends = np.sort(tets[:, _EDGES[:, :2]], axis=2)
        hit = np.isin(ends[:, :, 0] * n + ends[:, :, 1], [i * n + j for i, j in rings])
        for k, e in np.argwhere(hit).tolist():
            rings[tuple(ends[k, e].tolist())][1].append((k, int(tets[k, _EDGES[e, 2]]), int(tets[k, _EDGES[e, 3]])))
        found = []
        for (i, j), (distance, ring) in rings.items():
            if (i, j) not in self._known:
                self._known[i, j] = self._judge(i, j, ring, material, border)
            judged = self._known[i, j]
            if judged is not None:
                found.append(Edge(distance, *judged, np.array([self.x[i], self.x[j]])))
        return sorted(found, key=lambda e: e.distance)

    def _face(self, f):
        """(the components held on a face, its traction, the number of its curved surface or -1)."""
        if f in self._faces:
            return self._faces[f]
        a, b, c = self.held[list(f)].tolist()
        held = tuple(i for i in range(3) if a[i] and b[i] and c[i])
        pull = np.zeros(3)
        for known, value in self._pulled():
            if f in known:
                pull = pull + value
        self._faces[f] = held, pull, self._round(f)
        return self._faces[f]

    def _pulled(self):
        if not hasattr(self, "_pulls"):
            self._pulls = [({tuple(f) for f in np.sort(np.asarray(faces), axis=1).tolist()}, np.asarray(v, dtype=float))
                           for faces, v in self.pulls]
        return self._pulls

    def _round(self, f) -> int:
        """The number of the cylinder or sphere that the three nodes of a face are on, or -1."""
        for k, (centre, radius, axis) in enumerate(self.surfaces or ()):
            d = self.x[list(f)] - centre
            if axis is not None:
                normal = _cross(d[1] - d[0], d[2] - d[0])
                if abs(normal[axis]) > 0.5 * np.linalg.norm(normal):
                    continue                                                              # a flat face inside the rim
                d[:, axis] = 0.0
            if np.abs(np.linalg.norm(d, axis=1) - radius).max() < 1e-6 * radius:
                return k
        return -1

    def _judge(self, i, j, ring, material, border):
        along = self.x[j] - self.x[i]
        along = along / np.linalg.norm(along)
        first = self.x[ring[0][1]] - self.x[i]
        first = first - (first @ along) * along
        first /= np.linalg.norm(first)
        frame = np.array([first, _cross(along, first), along])
        rim = list({v for _k, a, b in ring for v in (a, b)})
        away = (self.x[rim] - self.x[i]) @ frame[:2].T
        angle = {v: math.atan2(q, p) for v, (p, q) in zip(rim, away.tolist())}
        start = {}
        for k, a, b in ring:
            turn = (angle[b] - angle[a]) % (2 * math.pi)
            a, turn, b = (a, turn, b) if turn < math.pi else (b, 2 * math.pi - turn, a)
            start[a] = (turn, b, int(material[k]))
        heads = [a for a in start if a not in {b for _t, b, _m in start.values()}]
        face = lambda v: tuple(sorted((i, j, v)))                                         # noqa: E731
        worst = None
        for head in heads or [next((a for a in start if face(a) in border), None)]:
            if head is None:
                continue
            at, v, sectors, rims = angle[head], head, [], [head]
            while v in start:
                turn, w, m = start.pop(v)
                if sectors and sectors[-1][2] == m:
                    sectors[-1][1] = at + turn
                else:
                    if sectors:
                        rims.append(v)
                    sectors.append([at, at + turn, m])
                at, v = at + turn, w
            closed = v == head and not heads
            if closed and len(sectors) > 1 and sectors[0][2] == sectors[-1][2]:
                sectors[0][0] = sectors.pop()[0] - 2 * math.pi
            rims.append(v)
            judged = self._sectors(sectors, frame, closed, [self._face(face(r)) for r in rims])
            if judged is not None and (worst is None or (judged[0] or 1.0) < (worst[0] or 1.0)):
                worst = judged
        return worst

    def _sectors(self, sectors, frame, closed, rims):
        """(L, logarithm, kind) of one run of sectors, None where its stress has a limit."""
        total = math.degrees(sectors[-1][1] - sectors[0][0])
        ends = None if closed else (rims[0], rims[-1])
        several = len(sectors) > 1
        if closed:
            if not several:
                return None
            turned = abs(math.degrees(sectors[0][1] - sectors[0][0]) - 180)
            if len(sectors) == 2 and turned < self._flat(rims[:2]):
                return None
            kind = "material"
        else:
            same = ends[0][0] == ends[1][0]
            level = np.linalg.norm(ends[0][1] - ends[1][1]) <= 1e-9 * (np.linalg.norm(ends[0][1]) + np.linalg.norm(ends[1][1]))
            if not several and same and not ends[0][0] and total <= 180 and not (ends[0][1].any() or ends[1][1].any()):
                return None                                                               # a free convex edge
            if not several and same and abs(total - 180) < self._flat(ends):
                if level:
                    return None
                kind = "load"
            else:
                kind = "support" if not same else "material" if several else "corner" if total > 180 else "load"
                if kind == "corner" and level and total - 180 < POLYGON:
                    return None
        given = [(a, b, self.stiffness[m], self.stress[m]) for a, b, m in sectors]
        smallest, logarithm = exponent(given, frame, None if closed else tuple(e[0] for e in ends), None if closed else tuple(e[1] for e in ends))
        return None if smallest is None and not logarithm else (smallest, logarithm, kind)

    def _flat(self, rims):
        """Faces that turn by less than this (degrees) are one face of the part."""
        if rims[0][2] >= 0 and rims[0][2] == rims[-1][2]:
            return 180.0
        return CURVED if self.surfaces is None else FLAT


# ----------------------------------------------------------------------------- the note of a run

#: a stress within this share of the largest one counts as largest: between equal elements the mesh decides
NEAR = 0.9
#: and so many of them are looked at
MOST = 12
#: a stress that differs by less than this share around the largest one is the same everywhere
EVEN = 1e-3
_KINDS = {"support": "the border of a support or a joint", "material": "the border between two materials", "corner": "a re-entrant edge",
          "load": "the border of a load"}


def _by_region(mesh, value):
    return [value[r] if isinstance(value, dict) else value for r in mesh.region_names]


def _strain(alpha):
    a = np.asarray(alpha, dtype=float)
    if a.ndim == 0:
        return a * np.eye(3)
    xx, yy, zz, yz, xz, xy = a
    return np.array([[xx, xy / 2, xz / 2], [xy / 2, yy, yz / 2], [xz / 2, yz / 2, zz]])


def _full(c):
    at = np.array([[0, 5, 4], [5, 1, 3], [4, 3, 2]])
    return np.asarray(c, dtype=float)[at][:, :, at]


def body(doc, mesh, kwargs, load_mesh=None, joined=(), cuts=()) -> Body:
    """The ``Body`` of a solve on the tetrahedra ``mesh`` with the keyword arguments ``kwargs`` of galerkin's elastic solvers;
    ``load_mesh`` has the face tags of ``kwargs["traction"]``; ``joined``: nodes that a bolt or a link moves, held like a support."""
    from . import mesh_file
    if "elasticity_tensor" in kwargs:
        stiffness = [_full(c) for c in _by_region(mesh, kwargs["elasticity_tensor"])]
    else:
        stiffness = [tensor(e, nu) for e, nu in zip(*(_by_region(mesh, kwargs[k]) for k in ("youngs_modulus", "poisson_ratio")))]
    alpha = kwargs.get("linear_expansion_coefficient")
    held = np.zeros((int(mesh.num_nodes), 3), dtype=bool)
    pairs = np.array(list(kwargs["prescribed_displacement"]), dtype=np.int64).reshape(-1, 2)
    pairs = pairs[pairs[:, 0] < len(held)]
    held[pairs[:, 0], pairs[:, 1]] = True
    held[np.asarray(joined, dtype=np.int64)] = True
    tags = (load_mesh or mesh).tagged_faces
    pulls = [(tags[t], v) for t, v in (kwargs.get("traction") or {}).items() if t in tags and not callable(v) and np.shape(v) == (3,)]
    return Body(mesh, stiffness, None if alpha is None else [_strain(a) for a in _by_region(mesh, alpha)], held, pulls,
                None if mesh_file.is_file(doc.component) else _surfaces(doc.component), cuts)


def _surfaces(component) -> list:
    """(centre, radius, axis or None) in m of the cylinders and spheres."""
    m = lambda v: float(v) * 1e-12                                                        # noqa: E731
    return [(np.array([m(f.data["cx"]), m(f.data["cy"]), m(f.data["cz"]) if f.type == "sphere" else 0.0]), m(f.data["r"]),
             None if f.type == "sphere" else 2) for f in component.features if f.type in ("cylinder", "sphere")]


def find(given: Body, stress):
    """The ``Edge`` that the largest of the values ``stress`` of the tetrahedra stands at, or None."""
    stress = np.asarray(stress, dtype=float)
    largest = float(stress.max(initial=0.0))
    if not largest > ROUNDING * max(float(np.abs(c).max()) for c in given.stiffness) or not math.isfinite(largest):
        return None
    if stress.min() >= (1 - EVEN) * largest:
        return None
    top = np.flatnonzero(stress >= NEAR * largest)
    if len(top) > MOST:
        top = top[np.argpartition(-stress[top], MOST - 1)[:MOST]]
    for tet in top[np.argsort(-stress[top], kind="stable")]:
        found = given.edges(int(tet))
        if found and not _even(given, stress, int(tet)):
            return found[0]
    return None


def _even(given: Body, stress, tet) -> bool:
    """Whether the stress around a tetrahedron is the same everywhere: the edge beside it then carries no growing part."""
    corners = given.x[given.tets[tet]]
    size = max(np.linalg.norm(a - b) for a in corners for b in corners)
    near = np.linalg.norm(given.x - corners.mean(axis=0), axis=1) <= (REACH + 1) * size
    around = stress[near[given.tets].any(axis=1)]
    return bool(around.min() >= (1 - EVEN) * around.max())


def _unit(doc) -> tuple:
    """(the document's length unit in m, its name)."""
    from . import mesh_file
    if mesh_file.is_file(doc.component):
        from physmat import units
        name = mesh_file.of(doc).about["length_unit"]
        return float(Fraction(units.length_to_pm(1, name).picometres, 10 ** 12)), name
    return 1e-12 * float(doc.component.pm_per_unit), doc.component.length_unit


@guarded_check("Whether the largest stress has an upper limit")
def note(doc, mesh, kwargs, stress, load_mesh=None, joined=(), cuts=()) -> None:
    """``I-STRESS-UNBOUNDED`` of a run whose largest stress is that of ``stress``, one value for each tetrahedron of ``mesh``;
    nothing in a document with ``results.mesh_check``, which judges the same from two meshes."""
    if (doc.si.get("results") or {}).get("mesh_check") or any(d.code == CODE for d in doc.diagnostics):
        return
    edge = find(body(doc, mesh, kwargs, load_mesh, joined, cuts), stress)
    if edge is None:
        return
    from physmat.units import Diagnostic
    unit, name = _unit(doc)
    place = ", ".join(f"{v / unit:.4g}" for v in edge.ends.mean(axis=0))
    grows = ("slowly, as the logarithm of the element size" if edge.exponent is None else
             f"by about {100 * (2 ** (1 - edge.exponent) - 1):.2g} % with each halving of the elements there")
    doc.diagnostics.append(Diagnostic(CODE, f"physics.{next(iter(doc.si['physics']))}", (
        f"the largest stress stands at {_KINDS[edge.kind]}, near ({place}) {name}, where the exact stress has no "
        f"upper limit: it grows {grows}. It tells how small the elements are, not how strong the part is. Read the stress at a "
        "stated distance from that edge, the displacement or the reaction force, or give the edge its real rounding")))
