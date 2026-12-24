# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The lines of a 3D heat or elasticity document along which the exact stress or heat flux has no upper limit.

``listed_points`` in space: sharp edges, the borders of supports and loads, the edges and borders of material interfaces.
They are read from the document's own mesh, so one way serves every mesh route: around each mesh edge the tetrahedra form sectors
of material between boundary faces, with dihedral angles. Edges inside one cylinder or sphere face are not edges of the
part. Across a line the field is one of plane strain and one along the line (antiplane), and the exponent is the smaller of the
two: ``corner_exponents.elastic_exponent`` and, with shear moduli as conductivities, ``heat_exponent``. The exponent of a corner
where several lines meet is not computed. docs/packages/simcase/mesh_check.md holds the contract.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math

import numpy as np

from .listed_points import _ORDER, SAME_DIRECTION, Face, _chains, _heat_face, _judge, _merge

#: two mesh edges of one line turn by less than this (degrees)
SAME_LINE = 50.0
#: a dihedral angle (degrees) beside a curved face is read to this step, elsewhere to ``PLANE_STEP``
CURVED_STEP, PLANE_STEP = 1.0, 1e-4
_WORDS = {"the re-entrant corner": "the re-entrant edge", "the corner": "the edge",
          "the corner of the material interface": "the edge of the material interface",
          "the end of the material interface": "the border of the material interface",
          "the end of the support": "the border of the support", "the end of the load": "the border of the load",
          "the end of the prescribed temperature": "the border of the prescribed temperature"}


@dataclass(frozen=True)
class ListedLine:
    """``ends``: its two ends in m, the same point twice for a closed line; ``length`` in m; ``segments``: (S, 2, 3) its mesh
    edges. The rest as in ``ListedPoint``."""
    ends: tuple
    length: float
    place: str
    strength: str
    exponent: float | None
    logarithm: bool = False
    sectors: tuple = ()
    segments: np.ndarray = field(repr=False, default=None, compare=False)

    def distance(self, points) -> np.ndarray:
        """From each of the points (N, 3) to the line."""
        p = np.asarray(points, dtype=float).reshape(-1, 3)
        a, b = self.segments[:, 0], self.segments[:, 1]
        d = b - a
        out = np.full(len(p), np.inf)
        for i in range(0, len(p), 2000):
            q = p[i:i + 2000, None] - a[None]
            t = np.clip(np.einsum("nsi,si->ns", q, d) / np.einsum("si,si->s", d, d), 0, 1)
            out[i:i + 2000] = np.sqrt(((q - t[:, :, None] * d) ** 2).sum(axis=2).min(axis=1))
        return out

    def where(self, place) -> str:
        a, b = self.ends
        return f"the closed line through {place(a)}" if a == b else f"the line from {place(a)} to {place(b)}"

    def named(self, place) -> str:
        return f"{self.place}, {self.where(place)}"

    def summary(self) -> dict:
        return {"ends": {"values": [list(e) for e in self.ends], "unit": "m"}, "length": {"value": self.length, "unit": "m"},
                "place": self.place, "strength": self.strength,
                **({"exponent": self.exponent} if self.exponent is not None else {}),
                **({"logarithm": True} if self.logarithm else {})}


# ----------------------------------------------------------------------------- the faces of the mesh

_FACES = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])


class _Borders:
    """The faces of a mesh that bound the body or lie between two materials: ``faces`` (F, 3) sorted, ``outer`` (F,) bool."""

    def __init__(self, mesh, material):
        t, n = np.sort(np.asarray(mesh.tets, dtype=np.int64), axis=1), int(mesh.num_nodes)
        self.n = n
        f = t[:, _FACES].reshape(-1, 3)
        keys = (f[:, 0] * n + f[:, 1]) * n + f[:, 2]
        if n > 2_000_000:
            raise ValueError("the mesh has too many nodes to list its lines")
        order = np.argsort(keys, kind="stable")
        k, owner = keys[order], np.repeat(material, 4)[order]
        first = np.flatnonzero(np.r_[True, k[1:] != k[:-1]])
        count = np.diff(np.r_[first, len(k)])
        keep = count == 1
        pair = np.flatnonzero(count == 2)
        keep[pair] |= owner[first[pair]] != owner[first[pair] + 1]
        self.faces, self.outer, self.keys = f[order][first[keep]], count[keep] == 1, k[first[keep]]

    def rows(self, faces):
        """The rows of the given (G, 3) mesh faces, those that border anything."""
        f = np.sort(np.asarray(faces, dtype=np.int64).reshape(-1, 3), axis=1)
        keys = (f[:, 0] * self.n + f[:, 1]) * self.n + f[:, 2]
        found = np.minimum(np.searchsorted(self.keys, keys), max(len(self.keys) - 1, 0))
        return found[self.keys[found] == keys] if len(self.keys) else found[:0]


def _edges_of(cells, pairs, n):
    e = np.sort(cells[:, pairs], axis=2)
    return e[:, :, 0] * n + e[:, :, 1]


def _dihedral(p, i, j, a, b):
    """The angle (degrees) at the edge i-j between the directions to a and b, seen along the edge."""
    d = p[j] - p[i]
    d /= np.linalg.norm(d, axis=1)[:, None]
    u, v = p[a] - p[i], p[b] - p[i]
    u, v = (w - (w * d).sum(axis=1)[:, None] * d for w in (u, v))
    c = (u * v).sum(axis=1) / (np.linalg.norm(u, axis=1) * np.linalg.norm(v, axis=1))
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def _candidates(mesh, borders, material, condition, surface):
    """The mesh edges (their two nodes) that can be edges of the part: not flat, or with a change of condition or material, and
    not inside one curved face."""
    t, n, p = np.asarray(mesh.tets, dtype=np.int64), borders.n, np.asarray(mesh.nodes, dtype=float)
    fk = _edges_of(borders.faces, np.array([[0, 1], [0, 2], [1, 2]]), n)
    keys, inverse = np.unique(fk, return_inverse=True)
    inverse = np.asarray(inverse).ravel()
    row = np.repeat(np.arange(len(borders.faces)), 3)

    def ends(values):
        low, high = np.full(len(keys), np.iinfo(np.int64).max), np.full(len(keys), np.iinfo(np.int64).min)
        np.minimum.at(low, inverse, values[row])
        np.maximum.at(high, inverse, values[row])
        return low, high
    count = np.bincount(inverse, minlength=len(keys))
    s0, s1 = ends(surface)
    c0, c1 = ends(np.where(borders.outer, condition, -1))
    within = (count == 2) & (s0 == s1) & (s0 >= 0) & (c0 == c1)
    pairs = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
    others = np.array([[2, 3], [1, 3], [1, 2], [0, 3], [0, 2], [0, 1]])
    tk = _edges_of(t, pairs, n)
    at = np.minimum(np.searchsorted(keys, tk), len(keys) - 1)
    hit = keys[at] == tk
    tet, which = np.nonzero(hit)
    edge = at[tet, which]
    i, j = keys[edge] // n, keys[edge] % n
    a, b = t[tet, others[which, 0]], t[tet, others[which, 1]]
    angle = _dihedral(p, i, j, a, b)
    whole = np.bincount(edge, angle, len(keys))
    m0, m1 = np.full(len(keys), np.iinfo(np.int64).max), np.full(len(keys), -1)
    np.minimum.at(m0, edge, material[tet])
    np.maximum.at(m1, edge, material[tet])
    part = np.bincount(edge, angle * (material[tet] == m0[edge]), len(keys))
    straight = (np.abs(whole - 180) < SAME_DIRECTION) & (m0 == m1) & (count == 2) & (c0 == c1)
    between = (np.abs(whole - 360) < SAME_DIRECTION) & (np.abs(part - 180) < SAME_DIRECTION) & (count == 2) & (m0 != m1)
    keep = ~(within | straight | between)
    chosen = np.flatnonzero(keep)
    order = np.argsort(edge, kind="stable")
    order = order[keep[edge[order]]]
    start = np.searchsorted(edge[order], chosen)
    stop = np.searchsorted(edge[order], chosen, side="right")
    return keys[chosen], [(tet[order[u:v]], a[order[u:v]], b[order[u:v]]) for u, v in zip(start, stop)], s1[chosen] >= 0


# ----------------------------------------------------------------------------- the conditions

def _elastic_face(p, names, out, along) -> tuple:
    """(plane face, antiplane face) of a boundary face: ``out`` its direction away from the edge, ``along`` the edge's."""
    held = {p["supports"][k] for k in names if k in p["supports"]}
    if "fixed" in held:
        return Face("clamped"), Face("fixed", 0.0)
    given = [np.array([float(c) for c in p["traction"][k]]) for k in sorted(names) if k in (p.get("traction") or {})]
    size = 1e-9 * sum(np.linalg.norm(v) for v in given)
    shear, slide = (float(sum(v @ w for v in given)) if given else 0.0 for w in (out, along))
    shear, slide = (0.0 if abs(v) <= size else v for v in (shear, slide))
    load = (("flux", slide),) if slide else ()
    return Face("normal held" if "roller" in held else "free", shear, shear != 0.0), Face("free", load, bool(load))


def _direction(x, i, j, v, along, surface):
    """The direction of the face (i, j, v) away from its edge i-j, square to it: on a curved face that of its tangent plane, not
    of the flat triangle in the mesh."""
    out = x[v] - x[i]
    out = out - (out @ along) * along
    if surface is not None:
        normal = surface.offset((x[i] + x[j])[None] / 2)[0]
        tangent = np.cross(along, normal)
        if np.linalg.norm(tangent) > 0:
            out = tangent if tangent @ out > 0 else -tangent
    return out / np.linalg.norm(out)


def _one_way(sectors, names):
    """The sectors and the names of the two faces in one order, whichever way round the edge was walked."""
    if names is not None:
        return min((sectors, names), (sectors[::-1], names[::-1]), key=lambda q: repr((q[0], [sorted(n) for n in q[1]])))
    turned = [s[k:] + s[:k] for s in (sectors, sectors[::-1]) for k in range(len(s))]
    return min(turned, key=repr), None


def _worse(a, b):
    """The more singular of two results of ``_judge``."""
    if a is None or b is None:
        return b if a is None else a
    key = lambda q: (_ORDER[q[0]], q[1] if q[1] is not None else 1.0)                     # noqa: E731
    if "unknown" in (a[0], b[0]) and "strong" not in (a[0], b[0]):
        return a if a[0] == "unknown" else b
    return min(a, b, key=key)


def _sector_key(m, elastic):
    if elastic:
        return float(m["youngs_modulus"]), float(m["poisson_ratio"])
    k = m["thermal_conductivity"]
    return repr(k) if isinstance(k, dict) else float(k)


def listed_lines(doc, mesh, built, fieldname: str, select=None) -> list:
    """The ``ListedLine``s of a validated 3D document on its mesh for ``fieldname``, "stress" or "heat flux", strongest first.
    ``select(key)``: the (F, 3) faces of a boundary name on a mesh of no tetrahedral route (a cut grid of hexahedra)."""
    from .mesh3d_split import document_surfaces
    from .thermal3d import _region_materials
    from .thermal3d_natural import selection_faces
    elastic = fieldname == "stress"
    p = next(iter(doc.si["physics"].values()))
    table, records = _region_materials(doc, mesh), doc.si["materials"]
    keys = [_sector_key(records[table[r]], elastic) for r in mesh.region_names]
    unique = list(dict.fromkeys(keys))
    regions = np.zeros(len(mesh.tets), dtype=int) if mesh.regions is None else np.asarray(mesh.regions)
    material = np.array([unique.index(k) for k in keys], dtype=np.int64)[regions]
    borders = _Borders(mesh, material)

    names = [set() for _ in borders.faces]
    groups = ("supports", "traction") if elastic else ("prescribed_temperature", "inward_heat_flux", "convection",
                                                        "radiation", "natural_convection")
    for key in dict.fromkeys(k for g in groups for k in p.get(g) or {}):
        for r in borders.rows(selection_faces(doc, mesh, built, key) if select is None else select(key)):
            names[r].add(key)
    sets = {frozenset(): 0}
    condition = np.array([sets.setdefault(frozenset(s), len(sets)) for s in names], dtype=np.int64)
    named = list(sets)
    surface = np.full(len(borders.faces), -1, dtype=np.int64)
    surfaces = document_surfaces(doc.component, built)
    for i, s in enumerate(surfaces):
        surface[borders.rows(s.faces)] = i

    x = np.asarray(mesh.nodes, dtype=float)
    edges, around, curved = _candidates(mesh, borders, material, condition, surface)
    by_face = {int(k): i for i, k in enumerate(borders.keys)}
    found, memo = {}, {}
    n = borders.n

    def face_row(*nodes):
        i, j, k = sorted(nodes)
        return by_face.get((i * n + j) * n + k)
    for key, (tets, first, second), bent in zip(edges.tolist(), around, curved.tolist()):
        i, j = key // n, key % n
        along = (x[j] - x[i]) / np.linalg.norm(x[j] - x[i])
        nodes = np.unique(np.concatenate([first, second]))
        d = x[nodes] - x[i]
        d -= (d @ along)[:, None] * along
        e1 = d[0] / np.linalg.norm(d[0])
        e2 = np.cross(along, e1)
        angle = dict(zip(nodes.tolist(), (np.degrees(np.arctan2(d @ e2, d @ e1)) % 360).tolist()))
        rim = sorted(nodes.tolist(), key=angle.get)
        filled = {}                                  # the node a tetrahedron starts at -> its material
        for tet, a, b in zip(tets.tolist(), first.tolist(), second.tolist()):
            if (angle[b] - angle[a]) % 360 > 180:
                a, b = b, a
            filled[a] = int(material[tet])
        step = CURVED_STEP if bent else PLANE_STEP
        ends = [v for v in rim if face_row(i, j, v) is not None]
        if not ends:
            continue
        rows = [face_row(i, j, v) for v in ends]
        ways = [_direction(x, i, j, v, along, surfaces[surface[f]] if surface[f] >= 0 else None) for v, f in zip(ends, rows)]
        at = [math.degrees(math.atan2(w @ e2, w @ e1)) for w in ways]

        def sector(q, ends=ends, filled=filled, at=at, step=step):
            """From face q to the next: (angle, material key), None where the sector is empty."""
            gap = (at[(q + 1) % len(ends)] - at[q]) % 360 if len(ends) > 1 else 360.0
            inside = filled.get(ends[q])
            return (gap, None) if inside is None else (round(round(gap / step) * step, 6), unique[inside])

        def face(q, rows=rows, ways=ways):
            return (named[condition[rows[q]]] if borders.outer[rows[q]] else frozenset()), ways[q]
        worst = None
        for a, b, run in _chains(ends, sector, lambda q: False):
            sectors = _merge(run, a is None)
            faces = None if a is None else (face(a), face(b))
            sign = tuple(sectors), None if faces is None else tuple(f[0] for f in faces)
            loads = ()
            if elastic and faces is not None:
                ab = [_elastic_face(p, who, out, along) for who, out in faces]
                loads = tuple((f.kind, round(float(f.load or 0), 6)) if f.load is None or isinstance(f.load, float) else
                              (f.kind, f.load) for pair in ab for f in pair)
            if (sign, loads) not in memo:
                if elastic:
                    plane, anti = (None, None) if faces is None else zip(*ab)
                    one = _judge(sectors, *(plane or (None, None)), True, "strain")
                    shear = [(s, k[0] / (2 * (1 + k[1]))) for s, k in sectors]
                    two = _judge(_merge(shear, a is None), *(anti or (None, None)), False, None)
                    if two is not None:                        # its words are those of a temperature
                        two = (*two[:3], two[3].replace("prescribed temperature", "support"))
                    memo[sign, loads] = _worse(one, two)
                else:
                    heat = (None, None) if faces is None else tuple(_heat_face(p, who) for who, _out in faces)
                    memo[sign, loads] = _judge(sectors, *heat, False, None)
            judged = memo[sign, loads]
            if judged is not None:
                worst = (judged, sign) if worst is None or _worse(worst[0], judged) is judged and judged != worst[0] else worst
        if worst is not None:
            (strength, exponent, *rest), (sectors, who) = worst
            judged = (strength, None if exponent is None else round(exponent, 9), *rest)      # one line, whichever way it is walked
            found.setdefault((judged, _one_way(sectors, who)), []).append((i, j))
    out = []
    for ((strength, exponent, logarithm, place), (sectors, _names)), pairs in found.items():
        for line in _lines(x, pairs):
            seg = x[np.asarray(line)]
            count: dict = {}
            for a, b in line:
                count[a], count[b] = count.get(a, 0) + 1, count.get(b, 0) + 1
            tips = sorted(v for v, c in count.items() if c == 1)
            a, b = (tips[0], tips[-1]) if tips else (min(count), min(count))
            two = sorted((tuple(x[a].tolist()), tuple(x[b].tolist())))
            out.append(ListedLine(tuple(two), float(np.linalg.norm(seg[:, 1] - seg[:, 0], axis=1).sum()),
                                  _WORDS.get(place, place), strength, exponent, logarithm, sectors, seg))
    return sorted(out, key=lambda q: (_ORDER[q.strength], q.exponent if q.exponent is not None else 1.0, q.ends))


def _lines(x, pairs) -> list:
    """Mesh edges joined where two of them meet and turn by less than ``SAME_LINE``."""
    at: dict = {}
    for e, (i, j) in enumerate(pairs):
        at.setdefault(i, []).append(e)
        at.setdefault(j, []).append(e)
    parent = list(range(len(pairs)))

    def root(e):
        while parent[e] != e:
            parent[e] = parent[parent[e]]
            e = parent[e]
        return e
    least = math.cos(math.radians(180 - SAME_LINE))
    for v, es in at.items():
        away = [x[pairs[e][0] if pairs[e][1] == v else pairs[e][1]] - x[v] for e in es]
        away = [d / np.linalg.norm(d) for d in away]
        for q in range(len(es)):
            for r in range(q):
                if away[q] @ away[r] <= least:
                    parent[root(es[q])] = root(es[r])
    out: dict = {}
    for e, pair in enumerate(pairs):
        out.setdefault(root(e), []).append(pair)
    return list(out.values())
