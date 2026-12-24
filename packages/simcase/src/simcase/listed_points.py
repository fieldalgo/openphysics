# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The points of a 2D heat or elasticity document where the exact stress or heat flux has no upper limit.

They come from the document, not from a result: the corners of the finished region map (``geometry_engine.RegionComplex``),
the ends of a support or a load, the corners and ends of a material interface, and the tip of an edge crack. Around each vertex
the sectors of equal material are merged, and the exponent of the field follows from the angles, the materials and the
conditions of the faces (``corner_exponents``). The mesh check (``results.mesh_check``) uses the list to tell a peak that a
finer mesh settles from one that it does not; docs/packages/simcase/mesh_check.md holds the contract.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np

from .corner_exponents import Exponent, elastic_exponent, heat_exponent

#: a field r^L counts as unbounded from here on: 1 - L at least this
STRONG = 0.10
#: two directions closer than this (degrees) are one
SAME_DIRECTION = 0.1


@dataclass(frozen=True)
class ListedPoint:
    """``position`` in m. ``strength``: "strong" (1 - L >= ``STRONG``, or a known logarithm), "weak" (it grows, but slowly) or
    "unknown" (no certain exponent). ``exponent`` is L, None for a logarithm or where it is not certain. ``place`` names it.
    ``sectors``: the angles (degrees) and materials around it."""
    position: tuple
    place: str
    strength: str
    exponent: float | None
    logarithm: bool = False
    sectors: tuple = ()

    def distance(self, points):
        """From each of the points (N, 2)."""
        return np.sqrt(((np.asarray(points, dtype=float) - self.position) ** 2).sum(axis=-1))

    def where(self, place) -> str:
        return place(self.position)

    def named(self, place) -> str:
        return f"{self.place} {place(self.position)}"

    def summary(self) -> dict:
        return {"position": {"values": list(self.position), "unit": "m"}, "place": self.place, "strength": self.strength,
                **({"exponent": self.exponent} if self.exponent is not None else {}),
                **({"logarithm": True} if self.logarithm else {})}


_ORDER = {"strong": 0, "unknown": 1, "weak": 2}


# ----------------------------------------------------------------------------- the document's region map and data

def region_complex(doc):
    """The evaluated 2D region map of a document: its own for a version 1 block, that of the same flat block written as version
    1 otherwise (a rectangle document is one cell)."""
    from .geometry_document import from_flat, parse
    from .geometry_engine import evaluate
    if getattr(doc, "geometry_model", None) is not None:
        return doc.complex()
    flat = {k: v for k, v in doc.data["geometry"].items()}
    flat["shapes"] = [{k: v for k, v in s.items() if k != "element_size"} for s in flat.get("shapes") or []]
    if flat.get("background"):
        flat["background"] = {k: v for k, v in flat["background"].items() if k != "element_size"}
    return evaluate(parse({"openphysics": "0.3", "geometry": from_flat(flat)}))


def _names(rc, k) -> set:
    """The names a document can give data to that hold curve ``k``: its mesh tag and its boundary selections."""
    out = {name for name, (kind, chosen) in rc.selections.items() if kind == "boundary" and k.index in chosen}
    return out | ({k.tag} if k.tag else set())


@dataclass(frozen=True)
class Face:
    """One face of a corner: its kind in the words of ``corner_exponents`` (None: a held component that is neither along nor
    normal to it) and what loads it: ``shear`` for elasticity, ``heat`` for heat; ``free`` without a held value."""
    kind: str | None
    load: object = None
    loaded: bool = False


def _elastic_face(p, names, direction) -> Face:
    """``direction``: the angle (rad) of the face, away from the corner."""
    held = {c for name in names for c in p["prescribed_displacement"].get(name, {})}
    t = (math.cos(direction), math.sin(direction))
    if held == {"x", "y"}:
        return Face("clamped")
    given = [[float(c) for c in p["traction"][name]] for name in sorted(names) if (p.get("traction") or {}).get(name) is not None]
    shear = sum(v[0] * t[0] + v[1] * t[1] for v in given)
    if abs(shear) <= 1e-9 * sum(math.hypot(*v) for v in given):
        shear = 0.0
    if not held:
        return Face("free", shear, shear != 0.0)
    along = abs(t[0]) if held == {"x"} else abs(t[1])
    if along < math.sin(math.radians(SAME_DIRECTION)):
        return Face("normal held", shear, shear != 0.0)
    if along > math.cos(math.radians(SAME_DIRECTION)):
        return Face("tangential held")
    return Face(None)


def _heat_face(p, names) -> Face:
    fixed = [float((p.get("prescribed_temperature") or {})[n]) for n in names if n in (p.get("prescribed_temperature") or {})]
    if fixed:
        return Face("fixed", fixed[0])
    load = [("flux", float(p["inward_heat_flux"][n])) for n in sorted(names) if (p.get("inward_heat_flux") or {}).get(n)]
    for key, strength in (("convection", "heat_transfer_coefficient"), ("radiation", "emissivity"),
                          ("natural_convection", None)):
        for n in sorted(names):
            c = (p.get(key) or {}).get(n)
            if c and (strength is None or float(c[strength]) > 0):
                load.append((key, repr(sorted((a, str(b)) for a, b in c.items())), float(c["ambient_temperature"])))
    return Face("free", tuple(load), bool(load))


# ----------------------------------------------------------------------------- the corners

def _direction(rc, k, end, at) -> tuple:
    """(direction in degrees, 0 to 360, curvature to the left) of curve ``k`` as it leaves its end 0 (a) or 1 (b): the curvature
    orders two curves that touch there."""
    bend = 0.0
    if k.kind == "line":
        other = at[k.b if end == 0 else k.a]
        here = at[k.a if end == 0 else k.b]
        d = (other[0] - here[0], other[1] - here[1])
    else:
        here = at[k.a if end == 0 else k.b]
        c = [float(v) for v in k.params["center"]]
        r, s = (here[0] - c[0], here[1] - c[1]), 1 if end == 0 else -1
        d, bend = (-s * r[1], s * r[0]), s / math.hypot(*r)
    return round(math.degrees(math.atan2(d[1], d[0])), 7) % 360, bend


def _chains(ends, sector, broken):
    """The runs of meshed sectors around a vertex: [(first end or None, last end or None, [(angle, key)])], None for a ring
    that no face interrupts. ``sector(i)`` is (angle, key) of the one after end ``i``, key None for a hole; ``broken(i)``
    whether end ``i`` is a face inside the material."""
    n = len(ends)
    sectors = [sector(i) for i in range(n)]
    start = [i for i in range(n) if sectors[i][1] is not None and (sectors[i - 1][1] is None or broken(i))]
    if not start:
        return [(None, None, sectors)] if all(k is not None for _a, k in sectors) else []
    out = []
    for i in start:
        run, j = [], i
        while True:
            run.append(sectors[j])
            j = (j + 1) % n
            if sectors[j][1] is None or broken(j) or j == i:
                break
        out.append((i, j, run))
    return out


def _merge(run, closed):
    out = []
    for angle, key in run:
        if out and out[-1][1] == key:
            out[-1] = (out[-1][0] + angle, key)
        else:
            out.append((angle, key))
    if closed and len(out) > 1 and out[0][1] == out[-1][1]:
        angle, key = out.pop()
        out[0] = (out[0][0] + angle, key)
    return out


def _judge(sectors, first: Face | None, last: Face | None, elastic, plane):
    """(strength, exponent, logarithm, place) of one chain, or None where the field is bounded."""
    total = sum(a for a, _k in sectors)
    faces = None if first is None else (first.kind, last.kind)
    several = len({k for _a, k in sectors}) > 1
    straight = first is not None and abs(total - 180) < SAME_DIRECTION
    what = "support" if elastic else "prescribed temperature"
    if faces is None:
        place = "the corner of the material interface"
    elif several:
        place = "the end of the material interface"
    elif faces[0] != faces[1]:
        place = f"the end of the {what}"
    elif straight:
        place = "the end of the load"
    else:
        place = "the re-entrant corner" if total > 180 else "the corner"
    if not several and faces is None:
        return None
    if faces is not None and None in faces:
        return "unknown", None, False, place
    if any(isinstance(k, str) for _a, k in sectors) and several:
        return "unknown", None, False, place                                              # a property given by a table
    if not several and faces[0] == faces[1]:
        if straight:                                      # nothing but the load can change here
            step = first.load != last.load and (not elastic or abs(first.load + last.load) > 1e-9 * max(
                abs(first.load), abs(last.load))) if faces[0] in ("free", "normal held") else False
            return ("strong", None, True, place) if step and faces[0] == "free" else None
        if total <= 180 and faces[0] in ("free", "clamped", "fixed"):
            return None
    known = [(math.radians(a), (1.0, k[1]) if elastic and not several else 1.0 if not several else k) for a, k in sectors]
    found: Exponent = elastic_exponent(known, faces, plane) if elastic else heat_exponent(known, faces)
    if not found.certain:
        return "unknown", None, False, place
    if found.value is not None:
        return ("strong" if 1 - found.value >= STRONG else "weak"), found.value, False, place
    if not several and faces is not None and abs(total - 90) < SAME_DIRECTION and faces[0] != faces[1]:
        free = first if faces[0] == "free" else last if faces[1] == "free" else None
        other = last if free is first else first
        if free is not None and free.loaded and (
                (elastic and other.kind == "normal held") or (not elastic and _carries(free, other))):
            return "strong", None, True, place
    if not several and total > 180:
        return "weak", None, False, place
    return None


def _carries(free: Face, fixed: Face) -> bool:
    """Whether a flux leaves the free face at its end on the fixed one: not where the ambient has the fixed temperature."""
    return any(load[0] == "flux" or load[2] != fixed.load for load in free.load)


def listed_points(doc, field: str, rc=None) -> list:
    """The ``ListedPoint``s of a validated 2D document for ``field``, "stress" or "heat flux", strongest first."""
    p = next(iter(doc.si["physics"].values()))
    elastic = field == "stress"
    rc = region_complex(doc) if rc is None else rc
    at = [(float(x), float(y)) for x, y in rc.vertices]
    materials = doc.si.get("materials") or {}

    def key(cell):
        c = rc.cells[cell]
        m = materials[c.material] if c.material in materials else p
        if elastic:
            return float(m["youngs_modulus"]), float(m["poisson_ratio"])
        k = m["thermal_conductivity"]
        return repr(k) if isinstance(k, dict) else float(k)
    ends: dict = {}
    for k in rc.curves:
        if k.kind != "circle":
            for v, end in ((k.a, 0), (k.b, 1)):
                ends.setdefault(v, []).append((*_direction(rc, k, end, at), k, end))
    out = []
    for v, leaving in ends.items():
        found = [(d, k, end) for d, _bend, k, end in sorted(leaving, key=lambda e: e[:2])]
        n = len(found)
        gap = [360.0] if n == 1 else [(found[(i + 1) % n][0] - found[i][0]) % 360 for i in range(n)]

        def face(i, found=found):
            direction, k, _end = found[i]
            names = _names(rc, k)
            return _elastic_face(p, names, math.radians(direction)) if elastic else _heat_face(p, names)

        def sector(i, found=found, gap=gap):
            _d, k, end = found[i]
            cell = k.left if end == 0 else k.right
            return gap[i], None if rc.is_exterior(cell) else key(cell)

        def broken(i, found=found):
            _d, k, _end = found[i]
            if rc.is_exterior(k.left) or rc.is_exterior(k.right):
                return False
            return face(i).kind != "free"
        worst = None
        for first, last, run in _chains(found, sector, broken):
            sectors = _merge(run, first is None)
            if len(sectors) > 1 and min(a for a, _k in sectors) < SAME_DIRECTION:            # a material that ends in a cusp
                judged = ("unknown", None, False, "the point of contact")
            else:
                a, b = (None, None) if first is None else (face(first), face(last))
                judged = _judge(sectors, a, b, elastic, p.get("plane"))
            if judged is not None and (worst is None or (_ORDER[judged[0]], judged[1] or 1.0) < (_ORDER[worst[0][0]],
                                                                                                worst[0][1] or 1.0)):
                worst = judged, tuple((round(a, 6), k) for a, k in sectors)
        if worst is not None:
            (strength, exponent, logarithm, place), sectors = worst
            out.append(ListedPoint(tuple(c * 1e-12 for c in at[v]), place, strength, exponent, logarithm, sectors))
    if elastic and p.get("edge_crack"):
        from .mechanics import crack_geometry
        out.append(ListedPoint(tuple(float(c) for c in crack_geometry(doc)["tip"]), "the crack tip", "strong", 0.5))
    return sorted(out, key=lambda q: (_ORDER[q.strength], q.exponent if q.exponent is not None else 1.0, q.position))
