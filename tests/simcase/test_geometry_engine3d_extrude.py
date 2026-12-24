# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Stage 5, slice 2: extrudes of rect, trapezoid and polygon profiles through meshloom.

Pre-registered checks (fixed before measuring; never loosened):

- G1-P: seeded later-wins sets of at most 8 prisms (boxes, slab layers, and rect, trapezoid and
  polygon extrudes, non-convex polygons among them) on a half-millimetre grid with shared
  vertices, collinear overlaps, T-junctions, nesting and shared planes, at h = 0.25 mm, against
  an oracle independent of the engine: a point's region is the last prism whose profile (exact
  point in polygon) and z range contain it, and the exact region volumes come from a trapezoidal
  sweep of every slab between all vertex and intersection x values. (a) no tetrahedron whose exact
  centroid the oracle puts in another region; (b) region volumes within 1e-12 (relative) of the
  oracle's. Pull requests run 25 fixed seeds; ``OPENPHYSICS_GEOMETRY3D_FULL=1`` runs all 200
  (the CI job ``geometry3d-full``).
- G2 on those sets: every complex face under a provenance name lies on that part's exact surface
  (pm rationals; a sloped side is the vertical plane through its edge, inside the edge and its z
  range); every complex surface on a part's surface lists the part; every mesh face under a name
  lies on the part's surface (exactly for axis-aligned parts; within 1e-12 of the domain diagonal
  for sloped parts and the sloped edges of caps, since doubles cannot hold a sloped plane); the
  mesh faces under each name cover the complex faces that carry it (area within 1e-12); every
  exterior face is in exactly one tag.
- G3: V1 and V2 on every mesh.
- G6: one document per new refusal (a circle profile; two derived coordinates rounding to one
  double): code, path and names.
- A4: the part names of rect, trapezoid and polygon extrudes (``bottom`` and ``top`` of a rect or
  trapezoid profile become ``y0`` and ``y1``; the caps are ``<id>.bottom`` and ``<id>.top``).
- F (fuzz): 60 seeded T-junction sets of 2-3 polygon extrudes in pm (a vertex of one on the
  sloped edge of another, off the doubles; collinear sloped shared planes), each in a subprocess
  with a 120 s wall-clock limit. A set passes when it meshes with G1(a) = 0, G1(b) <= 1e-12 and
  V1/V2, or raises ``Mesh3DError`` whose cause is meshloom's ``RoundingError`` and that names
  provenance, or ends in the contract's below-tolerance refusal before the hand-off; any other
  exception or a timeout fails it. At least 30 of the 60 sets pass, and no set meshes with a
  tetrahedron in another region, a volume error above 1e-12 or a V1/V2 failure: such a mesh is
  invalid output and fails the test on its own.
- S1: the 25 pull-request seeds of slice 1's G1 and E1 give the complex and meshloom hand-off SHA-256
  recorded in ``geometry3d_slice1_digests.json`` (main's record, the same digest functions as
  ``test_geometry_engine3d_curved``): slice 1's output is unchanged.
"""

import json
import math
import os
import random
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import test_geometry_engine3d as s1  # noqa: E402
import test_geometry_engine3d_curved as curved  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402
from simcase.geometry_engine3d import Mesh3DError, build_mesh3d, evaluate3d  # noqa: E402

PM = 10 ** 12
FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
G1P_SEEDS = list(range(200)) if FULL else list(range(0, 200, 8))


def g1p_part(seeds, part):
    """The seeds of part k of n, "k/n": those with seed % n == k % n, so part 1 of 2 holds the odd
    seeds and part 2 of 2 the even ones. CI's main-only families geometry3d-full-g1p-prisms-1 and -2
    set OPENPHYSICS_GEOMETRY3D_G1P_PART to 1/2 and 2/2: together they run each of the 200 seeds once."""
    match = re.fullmatch(r"([1-9][0-9]*)/([1-9][0-9]*)", part)
    if not match or int(match.group(1)) > int(match.group(2)):
        raise ValueError(f"OPENPHYSICS_GEOMETRY3D_G1P_PART must be k/n with 1 <= k <= n, not {part!r}")
    k, n = int(match.group(1)), int(match.group(2))
    return [seed for seed in seeds if seed % n == k % n]


if FULL and os.environ.get("OPENPHYSICS_GEOMETRY3D_G1P_PART"):
    G1P_SEEDS = g1p_part(G1P_SEEDS, os.environ["OPENPHYSICS_GEOMETRY3D_G1P_PART"])
FUZZ_SEEDS = list(range(60))
FUZZ_FLOOR = 30
DIGESTS = Path(__file__).with_name("geometry3d_slice1_digests.json")
doc = s1.doc


# ----------------------------------------------------------------------------- the prism model

_TO_M = {"mm": Fraction(1, 1000), "pm": Fraction(1, PM)}
RECT_PARTS = ["y0", "right", "y1", "left"]          # A4: a rect or trapezoid's bottom and top are y0 and y1
BOX_PARTS = ["y0", "x1", "y1", "x0"]                # the side names of a box, edge by edge (counter-clockwise)


def _q(v) -> Fraction:
    return v if isinstance(v, Fraction) else Fraction(str(v))


class Prism:
    """One prism of the oracle, in exact metres (``poly``, ``z``) and in the metre doubles of
    rule H1 (``rpoly``, ``rz``): a counter-clockwise or clockwise profile with one part name per edge."""

    def __init__(self, name, region, material, poly, parts, z, *, kind, caps, unit):
        s = _TO_M[unit]
        self.name, self.region, self.material, self.kind = name, region, material, kind
        self.poly = [(_q(x) * s, _q(y) * s) for x, y in poly]
        self.rpoly = [(Fraction(float(x)), Fraction(float(y))) for x, y in self.poly]
        self.z = tuple(_q(v) * s for v in z)
        self.rz = tuple(Fraction(float(v)) for v in self.z)
        self.parts, self.caps = parts, caps

    def contains(self, p, rounded=True) -> bool:
        poly, (z0, z1) = (self.rpoly, self.rz) if rounded else (self.poly, self.z)
        return z0 <= p[2] <= z1 and _in_polygon(p[0], p[1], poly)


_NEAREST: dict = {}


def _nearest(poly):
    """The nearest doubles of a polygon's exact points, kept with the polygon. Rounding keeps order: where two
    doubles differ, the exact numbers differ the same way, so only equal doubles need the exact comparison."""
    if id(poly) not in _NEAREST:
        _NEAREST[id(poly)] = poly, [(float(x), float(y)) for x, y in poly]
    return _NEAREST[id(poly)][1]


def _in_polygon(x, y, poly) -> bool:
    inside = False
    n, near = len(poly), _nearest(poly)
    fx, fy = float(x), float(y)
    above = [q[1] > fy if q[1] != fy else p[1] > y for p, q in zip(poly, near)]
    for i in range(n):
        j = (i + 1) % n
        if above[i] == above[j]:
            continue
        if fx < min(near[i][0], near[j][0]):         # left of both ends, so left of the crossing
            inside = not inside
        elif fx <= max(near[i][0], near[j][0]):
            (x0, y0), (x1, y1) = poly[i], poly[j]
            if x < x0 + (y - y0) * (x1 - x0) / (y1 - y0):
                inside = not inside
    return inside


def _profile(prof):
    """(points, part names) of a rect, trapezoid or polygon profile, in the document's unit."""
    t = prof["type"]
    if t == "rect":
        x, y, w, h = (_q(prof[k]) for k in ("x", "y", "w", "h"))
        return [(x, y), (x + w, y), (x + w, y + h), (x, y + h)], RECT_PARTS
    if t == "trapezoid":
        cx, y, w, h = (_q(prof[k]) for k in ("cx", "y", "w", "h"))
        wt = _q(prof.get("w_top", prof["w"]))
        return [(cx - w / 2, y), (cx + w / 2, y), (cx + wt / 2, y + h), (cx - wt / 2, y + h)], RECT_PARTS
    pts = [(_q(x), _q(y)) for x, y in prof["points"]]
    return pts, prof.get("edges") or [f"e{i + 1}" for i in range(len(pts))]


def prisms_of(comp) -> list:
    """Every prism of a 3d component, in list order (a layers feature gives one per slab layer)."""
    unit, dom = comp["length_unit"], comp["domain"]
    out = []
    for f in comp["features"]:
        if f["type"] == "box":
            poly = [(f["xmin"], f["ymin"]), (f["xmax"], f["ymin"]), (f["xmax"], f["ymax"]), (f["xmin"], f["ymax"])]
            out.append(Prism(f["name"], f["name"], f["material"], poly, BOX_PARTS, (f["zmin"], f["zmax"]),
                             kind="box", caps=("z0", "z1"), unit=unit))
        elif f["type"] == "extrude":
            poly, parts = _profile(f["profile"])
            out.append(Prism(f["name"], f["name"], f["material"], poly, parts, (f["zmin"], f["zmax"]),
                             kind="extrude", caps=("bottom", "top"), unit=unit))
        else:
            z = _q(f["z0"])
            poly = [(dom["xmin"], dom["ymin"]), (dom["xmax"], dom["ymin"]), (dom["xmax"], dom["ymax"]),
                    (dom["xmin"], dom["ymax"])]
            for lay in f["layers"]:
                z1 = z + _q(lay["thickness"])
                region = lay["material"] if lay["material"] is not None else f"{f['name']}.{lay['name']}"
                out.append(Prism(f"{f['name']}.{lay['name']}", region, lay["material"], poly,
                                 ["domain.y0", "domain.x1", "domain.y1", "domain.x0"], (z, z1),
                                 kind="slab", caps=("bottom", "top"), unit=unit))
                z = z1
    return out


def oracle(prisms, background, p, rounded=True):
    for pr in reversed(prisms):
        if pr.contains(p, rounded):
            return pr.region, pr.material
    return "background", background


def _domain_m(comp):
    s = _TO_M[comp["length_unit"]]
    return {k: _q(v) * s for k, v in comp["domain"].items()}


def oracle_volumes(comp, prisms, background) -> dict:
    """Exact region volumes (m^3) of the non-void regions, by a trapezoidal sweep of every slab."""
    dom = _domain_m(comp)
    X0, X1, Y0, Y1, Z0, Z1 = (dom[k] for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"))
    levels = sorted({Z0, Z1} | {min(max(z, Z0), Z1) for p in prisms for z in p.z})
    box = [(X0, Y0), (X1, Y0), (X1, Y1), (X0, Y1)]
    out: dict = {}
    for za, zb in zip(levels, levels[1:]):
        zm = (za + zb) / 2
        active = [p for p in prisms if p.z[0] <= za and p.z[1] >= zb]
        edges = []
        for poly in [box] + [p.poly for p in active]:
            n = len(poly)
            for i in range(n):
                a, b = poly[i], poly[(i + 1) % n]
                if a[0] != b[0]:
                    edges.append((a, b) if a[0] < b[0] else (b, a))
        xs = {X0, X1} | {p[0] for e in edges for p in e}
        for i, (a, b) in enumerate(edges):
            for c, d in edges[i + 1:]:
                den = (b[0] - a[0]) * (d[1] - c[1]) - (b[1] - a[1]) * (d[0] - c[0])
                if den == 0:
                    continue
                t = ((c[0] - a[0]) * (d[1] - c[1]) - (c[1] - a[1]) * (d[0] - c[0])) / den
                u = ((c[0] - a[0]) * (b[1] - a[1]) - (c[1] - a[1]) * (b[0] - a[0])) / den
                if 0 <= t <= 1 and 0 <= u <= 1:
                    xs.add(a[0] + t * (b[0] - a[0]))
        xs = sorted(x for x in xs if X0 <= x <= X1)
        for xa, xb in zip(xs, xs[1:]):
            xm = (xa + xb) / 2

            def y_at(e, x):
                (x0, y0), (x1, y1) = e
                return y0 + (x - x0) * (y1 - y0) / (x1 - x0)

            span = sorted({(y_at(e, xm), y_at(e, xa), y_at(e, xb)) for e in edges if e[0][0] <= xa and e[1][0] >= xb})
            span = [s for s in span if Y0 <= s[0] <= Y1]
            for lo, hi in zip(span, span[1:]):
                region, material = oracle(prisms, background, ((xm), (lo[0] + hi[0]) / 2, zm), rounded=False)
                if material is None:
                    continue
                area = (xb - xa) * ((hi[1] - lo[1]) + (hi[2] - lo[2])) / 2
                out[region] = out.get(region, 0) + area * (zb - za)
    return {k: v for k, v in out.items() if v > 0}


def g1_metrics(result, comp, prisms, background):
    m = result.mesh
    wrong = 0
    ints, den = s1.dyadic(m.nodes)
    for t, row in enumerate(m.tets.tolist()):
        cen = [Fraction(sum(c), 4 * den) for c in zip(*(ints[v] for v in row))]
        region, material = oracle(prisms, background, cen)
        if material is None or region != m.region_names[m.regions[t]]:
            wrong += 1
    p = m.nodes[m.tets]
    vol = np.abs(np.einsum("ti,ti->t", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6
    mesh_volume = {n: float(vol[m.regions == i].sum()) for i, n in enumerate(m.region_names)}
    exact = oracle_volumes(comp, prisms, background)
    assert set(mesh_volume) == set(exact), (sorted(mesh_volume), sorted(exact))
    worst = max(abs(mesh_volume[n] - float(v)) / float(v) for n, v in exact.items())
    return wrong, worst


# ----------------------------------------------------------------------------- G2: provenance

def surfaces(comp, prisms) -> dict:
    """name -> surface, exact metres: ("axis", a, value, ((lo, hi), (lo, hi)), poly or None),
    ("side", P, Q, z0, z1)."""
    dom = _domain_m(comp)
    out = {}
    lo = [dom["xmin"], dom["ymin"], dom["zmin"]]
    hi = [dom["xmax"], dom["ymax"], dom["zmax"]]
    for a, axis in enumerate("xyz"):
        span = tuple((lo[o], hi[o]) for o in range(3) if o != a)
        out[f"domain.{axis}0"] = ("axis", a, lo[a], span, None)
        out[f"domain.{axis}1"] = ("axis", a, hi[a], span, None)
    for p in prisms:
        xs, ys = [q[0] for q in p.poly], [q[1] for q in p.poly]
        bbox = ((min(xs), max(xs)), (min(ys), max(ys)))
        for cap, z in zip(p.caps, p.z):
            out[f"{p.name}.{cap}"] = ("axis", 2, z, bbox, p.poly)
        if p.kind == "slab":                 # its sides lie on the domain's faces, between its z levels
            for a, axis in enumerate("xy"):
                other = (lo[1 - a], hi[1 - a])
                for e, v in (("0", lo[a]), ("1", hi[a])):
                    out[f"{p.name}.domain.{axis}{e}"] = ("axis", a, v, (other, p.z), None)
            continue
        n = len(p.poly)
        for i, part in enumerate(p.parts):
            out[f"{p.name}.{part}"] = ("side", p.poly[i], p.poly[(i + 1) % n], p.z[0], p.z[1])
    return out


def _on_segment(x, y, P, Q, tol=0):
    if tol == 0 and P != Q and not all(min(p, q) <= v <= max(p, q)      # outside its box, decided in doubles (_nearest)
                                       for v, p, q in ((float(x), float(P[0]), float(Q[0])),
                                                       (float(y), float(P[1]), float(Q[1])))):
        return False
    dx, dy = Q[0] - P[0], Q[1] - P[1]
    cross = dx * (y - P[1]) - dy * (x - P[0])
    dot = dx * (x - P[0]) + dy * (y - P[1])
    L2 = dx * dx + dy * dy
    if tol == 0:
        return cross == 0 and 0 <= dot <= L2
    L = math.sqrt(float(L2))
    return abs(float(cross)) <= tol * L and -tol * L <= float(dot) <= float(L2) + tol * L


def _in_or_on(x, y, poly, tol=0) -> bool:
    n = len(poly)
    if any(_on_segment(x, y, poly[i], poly[(i + 1) % n], tol) for i in range(n)):
        return True
    return _in_polygon(x, y, poly)


def _interior_point(loops):
    """A point strictly inside a horizontal face given by its loops of (x, y, ...) points (exact): the
    middle of the widest interval on the line half-way between its two lowest distinct heights."""
    ys = sorted({p[1] for lp in loops for p in lp})
    y = (ys[0] + ys[1]) / 2
    xs = []
    for lp in loops:
        for i in range(len(lp)):
            (x0, y0), (x1, y1) = lp[i][:2], lp[(i + 1) % len(lp)][:2]
            if (y0 > y) != (y1 > y):
                xs.append(x0 + (y - y0) * (x1 - x0) / (y1 - y0))
    xs.sort()
    xa, xb = max(zip(xs[::2], xs[1::2]), key=lambda iv: iv[1] - iv[0])
    return (xa + xb) / 2, y


def _on(surface, pts, tol=0, loops=None) -> bool:
    """The points lie on the surface. For a cap of a profile that need not be convex, ``loops`` (the
    face's own loops, exact) also puts a point strictly inside the face inside the profile: a face is
    whole fine cells of one membership, so one interior point decides."""
    if surface[0] == "axis":
        _, a, value, span, poly = surface
        others = [o for o in range(3) if o != a]
        for p in pts:
            if p[a] != value:
                return False
            if poly is None:
                if not all(lo <= p[o] <= hi for o, (lo, hi) in zip(others, span)):
                    return False
            elif not _in_or_on(p[0], p[1], poly, tol):
                return False
        if poly is not None and loops is not None and not _in_polygon(*_interior_point(loops), poly):
            return False
        return True
    _, P, Q, z0, z1 = surface
    return all(z0 <= p[2] <= z1 and _on_segment(p[0], p[1], P, Q, tol) for p in pts)


def _rounded(surface):
    R = lambda v: Fraction(float(v))  # noqa: E731
    if surface[0] == "axis":
        _, a, value, span, poly = surface
        return ("axis", a, R(value), tuple((R(lo), R(hi)) for lo, hi in span),
                None if poly is None else [(R(x), R(y)) for x, y in poly])
    _, P, Q, z0, z1 = surface
    return ("side", (R(P[0]), R(P[1])), (R(Q[0]), R(Q[1])), R(z0), R(z1))


def g2_violations(result, comp, prisms) -> int:
    S = surfaces(comp, prisms)
    dom = _domain_m(comp)
    diag = math.sqrt(sum(float(dom[f"{a}max"] - dom[f"{a}min"]) ** 2 for a in "xyz"))
    tol = 1e-12 * diag
    m = result.mesh
    nodes = [[Fraction(float(c)) for c in row] for row in m.nodes.tolist()]
    cx = result.complex
    meshed = set(result.face_of_facet)
    bad = 0
    # complex faces, exactly (pm rationals): every face under a name lies on its part's surface, and
    # every face on a part's surface lists the part (and only those parts)
    for face in cx.faces:
        if face.index not in meshed:
            continue
        loops = [[tuple(Fraction(c) / PM for c in p) for p in lp] for lp in face.loops]
        pts = [p for lp in loops for p in lp]
        on = {n for n, s in S.items() if _on(s, pts, loops=loops if face.axis == 2 else None)}
        bad += on != set(face.provenance)
    # mesh faces: on the rounded surface, exactly for axis-aligned parts, within tol for sloped edges
    for name, faces in result.provenance_faces.items():
        s = _rounded(S[name])
        sloped = s[0] == "side" or (s[4] is not None and any(
            a[0] != b[0] and a[1] != b[1] for a, b in zip(s[4], s[4][1:] + s[4][:1])))
        for f in faces.tolist():
            bad += not _on(s, [nodes[v] for v in f], tol if sloped else 0)
    for name, faces in result.provenance_faces.items():
        p = m.nodes[faces]
        area = float(np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum() / 2)
        exact = sum(float(Fraction(f.area) / (PM * PM)) for f in cx.faces if name in f.provenance and f.index in meshed)
        bad += abs(area - exact) > 1e-12 * exact
    tagged = [tuple(sorted(f)) for t in m.tagged_faces for f in m.tagged_faces[t].tolist()]
    bad += len(tagged) - len(set(tagged))
    exterior = {tuple(sorted(f)) for fi, i in enumerate(result.face_of_facet) if cx.faces[i].exterior
                for f in result.facet_faces[fi].tolist()}
    bad += len(exterior ^ set(tagged))
    return bad


# ----------------------------------------------------------------------------- G1-P: the sets

GRIDP = (4, 3, 2)                       # domain [0, 4] x [0, 3] x [0, 2] mm; profiles on a 0.5 mm grid


def _num(q: Fraction):
    return int(q) if q.denominator == 1 else float(q)


def _star(rng, pts):
    """The points in angular order around their mean (a simple, star-shaped polygon), or None."""
    pts = list(dict.fromkeys(pts))
    if len(pts) < 3:
        return None
    cx = sum(p[0] for p in pts) / len(pts)
    cy = sum(p[1] for p in pts) / len(pts)
    keyed = sorted(pts, key=lambda p: math.atan2(float(p[1] - cy), float(p[0] - cx)))
    angles = [math.atan2(float(p[1] - cy), float(p[0] - cx)) for p in keyed]
    if len(set(angles)) != len(angles) or (cx, cy) in keyed:
        return None
    n = len(keyed)
    for i in range(n):                   # no three consecutive points on one line
        a, b, c = keyed[i - 1], keyed[i], keyed[(i + 1) % n]
        if (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) == 0:
            return None
    return keyed


def g1p_case(seed):
    rng = random.Random(seed)
    half = lambda lo, hi: Fraction(rng.randint(2 * lo, 2 * hi), 2)  # noqa: E731
    features, corners = [], []
    if rng.random() < 0.25:
        layers = [{"name": f"L{j}", "thickness": rng.choice([1, 0.5]), "material": f"s{j}"}
                  for j in range(rng.randint(1, 2))]
        features.append({"name": "stack", "type": "layers", "z0": 0, "layers": layers})
    n = rng.randint(1, 8 - len(features))
    for i in range(n):
        name = f"f{i}"
        kind = rng.choice(["box", "rect", "trapezoid", "polygon", "polygon", "polygon"])
        zmin = rng.randint(-1 if rng.random() < 0.1 else 0, GRIDP[2] - 1)
        zmax = rng.randint(zmin + 1, GRIDP[2] + (1 if rng.random() < 0.1 else 0))
        material = None if rng.random() < 0.15 else f"m{i}"
        if kind == "box":
            x0, y0 = half(0, GRIDP[0] - 1), half(0, GRIDP[1] - 1)
            x1, y1 = x0 + half(1, 3), y0 + half(1, 2)
            f = {"type": "box", "xmin": _num(x0), "xmax": _num(x1), "ymin": _num(y0), "ymax": _num(y1)}
            poly = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
        elif kind == "rect":
            x, y, w, h = half(0, GRIDP[0] - 1), half(0, GRIDP[1] - 1), half(1, 3), half(1, 2)
            f = {"type": "extrude", "profile": {"type": "rect", "x": _num(x), "y": _num(y), "w": _num(w),
                                                "h": _num(h)}}
            poly = [(x, y), (x + w, y), (x + w, y + h), (x, y + h)]
        elif kind == "trapezoid":
            cx, y, w, wt, h = half(1, 3), half(0, 2), half(1, 3), half(1, 3), half(1, 2)
            f = {"type": "extrude", "profile": {"type": "trapezoid", "cx": _num(cx), "y": _num(y), "w": _num(w),
                                                "w_top": _num(wt), "h": _num(h)}}
            poly = [(cx - w / 2, y), (cx + w / 2, y), (cx + wt / 2, y + h), (cx - wt / 2, y + h)]
        else:
            poly = None
            for _ in range(50):
                pts = [(half(0, GRIDP[0]), half(0, GRIDP[1])) for _ in range(rng.randint(3, 6))]
                if corners and rng.random() < 0.5:              # share a vertex: a touch or a T-junction
                    pts[0] = rng.choice(corners)
                poly = _star(rng, pts)
                if poly is not None:
                    break
            if poly is None:
                poly = [(Fraction(0), Fraction(0)), (Fraction(1), Fraction(0)), (Fraction(0), Fraction(1))]
            prof = {"type": "polygon", "points": [[_num(x), _num(y)] for x, y in poly]}
            if rng.random() < 0.3:
                prof["edges"] = [f"s{j}" for j in range(len(poly))]
            f = {"type": "extrude", "profile": prof}
        f.update({"name": name, "material": material})
        if kind == "box":
            f.update({"zmin": zmin, "zmax": zmax})
        else:
            f.update({"zmin": zmin, "zmax": zmax})
        features.append(f)
        n_ = len(poly)
        corners += list(poly) + [((poly[j][0] + poly[(j + 1) % n_][0]) / 2, (poly[j][1] + poly[(j + 1) % n_][1]) / 2)
                                 for j in range(n_)]
    background = None if seed % 2 else "bg"
    return features, background


def g1p_doc(seed):
    features, background = g1p_case(seed)
    d = doc(features, domain=(0, GRIDP[0], 0, GRIDP[1], 0, GRIDP[2]), background=background, size="0.25 mm")
    return d, background


def _comp(d):
    return d["geometry"]["components"]["c"]


def _mesh_or_void(d):
    """The mesh, or None when every region is void (nothing to mesh; that refusal is asserted)."""
    try:
        return build_mesh3d(d)
    except GeometryError as err:
        if "has nothing to mesh" in str(err):
            return None
        raise


@pytest.mark.parametrize("seed", G1P_SEEDS)
def test_g1p_g2_g3_later_wins_prisms_against_the_oracle(seed):
    d, background = g1p_doc(seed)
    comp = _comp(d)
    prisms = prisms_of(comp)
    result = _mesh_or_void(d)
    if result is None:
        assert not oracle_volumes(comp, prisms, background), f"seed {seed}: refused, but the oracle has volume"
        return
    wrong, worst = g1_metrics(result, comp, prisms, background)
    assert wrong == 0, f"G1-P(a) seed {seed}: {wrong} tetrahedra in another region"
    assert worst <= 1e-12, f"G1-P(b) seed {seed}: relative volume error {worst:.3e}"
    assert g2_violations(result, comp, prisms) == 0, f"G2 seed {seed}"
    assert s1.v1_bad(result.mesh) == 0, f"G3 V1 seed {seed}"
    assert s1.check_v2(result)


def test_g1p_cases_have_every_profile_touches_t_junctions_and_voids():
    """The seeded sets exercise what G1-P is about (counted over all 200)."""
    kinds, shared, void, layers, edges = set(), 0, 0, 0, 0
    for seed in range(200):
        features, background = g1p_case(seed)
        for f in features:
            if f["type"] == "extrude":
                kinds.add(f["profile"]["type"])
                edges += "edges" in f["profile"]
            elif f["type"] == "layers":
                layers += 1
            void += f.get("material", "x") is None
        pts = [tuple(p) for f in features if f["type"] == "extrude" and f["profile"]["type"] == "polygon"
               for p in f["profile"]["points"]]
        shared += len(pts) != len(set(pts))
    assert kinds == {"rect", "trapezoid", "polygon"}
    assert shared >= 20 and void >= 20 and layers >= 20 and edges >= 20


# ----------------------------------------------------------------------------- A4: part names

def test_a4_extrude_part_names():
    feats = [
        {"name": "pad", "type": "extrude", "profile": {"type": "rect", "x": 1, "y": 1, "w": 2, "h": 1},
         "zmin": 0, "zmax": 1, "material": "Cu"},
        {"name": "tz", "type": "extrude", "profile": {"type": "trapezoid", "cx": 6, "y": 1, "w": 3, "w_top": 1,
                                                      "h": 2}, "zmin": 0.5, "zmax": 2, "material": "Cu"},
        {"name": "poly", "type": "extrude", "profile": {"type": "polygon", "points": [[1, 5], [4, 5], [2, 8]],
                                                        "edges": ["base", "slope", "back"]},
         "zmin": 1, "zmax": 2, "material": "Al"},
        {"name": "p2", "type": "extrude", "profile": {"type": "polygon", "points": [[6, 5], [9, 6], [8, 9], [7, 7]]},
         "zmin": 0, "zmax": 2.5, "material": "Al"},
    ]
    cx = evaluate3d(s1_model(doc(feats)))
    names = set().union(*(f.provenance for f in cx.faces))
    expected = {"pad.bottom", "pad.top", "pad.left", "pad.right", "pad.y0", "pad.y1",
                "tz.bottom", "tz.top", "tz.left", "tz.right", "tz.y0", "tz.y1",
                "poly.bottom", "poly.top", "poly.base", "poly.slope", "poly.back",
                "p2.bottom", "p2.top", "p2.e1", "p2.e2", "p2.e3", "p2.e4"}
    assert {n for n in names if not n.startswith("domain.")} == expected
    assert not any(n.endswith((".x0", ".x1")) for n in expected)


def s1_model(d):
    from simcase import parse_geometry
    return parse_geometry(d)


def test_extrude_parts_are_boundary_selectors():
    feats = [{"name": "tz", "type": "extrude", "profile": {"type": "trapezoid", "cx": 5, "y": 2, "w": 4, "w_top": 2,
                                                           "h": 4}, "zmin": 0, "zmax": 2.5, "material": "Cu"}]
    d = doc(feats, size="1 mm", component={"selections": {"slope": {"boundary": "tz.right"},
                                                           "cap": {"boundary": "tz.top"}}})
    result = build_mesh3d(d)
    kind, faces = result.selections["slope"]
    assert kind == "boundary" and len(faces) > 0
    n = result.mesh.nodes[faces].reshape(-1, 3)
    # the right side runs from (7, 2) to (6, 6) mm: x + y/4 = 7.5 mm on every node of it
    assert np.allclose(n[:, 0] + n[:, 1] / 4, 7.5e-3, rtol=0, atol=1e-15)
    kind, faces = result.selections["cap"]
    assert np.all(result.mesh.nodes[faces][..., 2] == 2.5e-3)


# ----------------------------------------------------------------------------- G6: refusals

def test_g6_a_circle_profile_is_refused_by_name():
    feats = [s1.BOX, {"name": "pad", "type": "extrude", "profile": {"type": "circle", "cx": 7, "cy": 7, "r": 1},
                      "zmin": 0, "zmax": 1, "material": "Cu"}]
    with pytest.raises(GeometryError) as err:
        build_mesh3d(doc(feats))
    assert err.value.code == "E-3D-COMBINATION"
    assert err.value.path == "geometry.components.c.features[1]"
    assert str(err.value) == ("extrude 'pad' is not taken yet in a 3d component (an extruded circle is a cylinder); "
                              "boxes, slab and footprint layers, rect, trapezoid and polygon extrudes, cylinders and spheres are")


def test_g6_derived_coordinates_rounding_to_one_double_are_refused_by_both_names():
    k = 5 * 10 ** 16                          # 50 km in pm: doubles are 7.3 pm apart there
    Y = k // 2
    feats = [{"name": "A", "type": "extrude", "profile": {"type": "rect", "x": 0, "y": 0, "w": 2 * k, "h": Y},
              "zmin": 0, "zmax": k, "material": "Cu"},
             # B's vertex at x = k - 3 pm (edges e2, e3) and its edge e3 crossing A's top edge (y = Y) at the
             # derived x = k - 1 pm: the first two values that round together (e1 crosses it at k + 1/2)
             {"name": "B", "type": "extrude", "profile": {"type": "polygon",
                                                          "points": [[k, Y - 1], [k + 1, Y + 1], [k - 3, Y + 2]]},
              "zmin": 0, "zmax": k, "material": "Al"}]
    d = doc(feats, unit="pm", domain=(0, 2 * k, 0, 2 * k, 0, k), background=None, size="10 km")
    with pytest.raises(GeometryError) as err:
        build_mesh3d(d)
    assert err.value.code == "E-3D-COMBINATION"
    assert err.value.path == "geometry.components.c.features[1]"
    assert str(err.value) == ("B.e2/B.e3 and B.e3 at A.y1 round to the same coordinate 50000.0 m "
                              "(x = 49999999999999997 pm and 49999999999999999 pm)")


# ----------------------------------------------------------------------------- F: T-junction fuzz

def fuzz_case(seed):
    """Two or three polygon extrudes in pm: B has a vertex on the interior of A's sloped edge PQ; C,
    when present, has an edge along a piece of PQ (a sloped shared plane)."""
    rng = random.Random(10_000 + seed)
    while True:
        ux, uy = rng.randint(1, 5), rng.randint(1, 5)
        if math.gcd(ux, uy) == 1:
            break
    ux, uy = ux * rng.choice([1, -1]), uy * rng.choice([1, -1])
    m = rng.randint(2, 5)
    g = rng.randint(10 ** 8, 3 * 10 ** 8) // max(abs(ux), abs(uy)) // m + rng.randint(1, 999)
    d = (ux * g, uy * g)
    span = (m * d[0], m * d[1])
    P = (2 * 10 ** 9 - span[0] // 2 + rng.randint(-10 ** 6, 10 ** 6),
         int(1.5 * 10 ** 9) - span[1] // 2 + rng.randint(-10 ** 6, 10 ** 6))
    Q = (P[0] + span[0], P[1] + span[1])
    left = (-uy, ux)                                   # the normal to the left of P -> Q
    off = lambda s: (left[0] * g * s, left[1] * g * s)  # noqa: E731
    mid = ((P[0] + Q[0]) // 2, (P[1] + Q[1]) // 2)
    a3 = off(rng.randint(2, 4))
    A = [P, Q, (mid[0] + a3[0], mid[1] + a3[1])]
    j = rng.randint(1, m - 1)
    T = (P[0] + j * d[0], P[1] + j * d[1])
    b = off(-rng.randint(2, 4))
    B = [T, (T[0] + b[0] - d[0], T[1] + b[1] - d[1]), (T[0] + b[0] + d[0], T[1] + b[1] + d[1])]
    polys = [("A", A), ("B", B)]
    if rng.random() < 0.6:
        j1 = rng.randint(0, m - 1)
        j2 = rng.randint(j1 + 1, m)
        c = off(-rng.randint(1, 3))
        S0, S1 = (P[0] + j1 * d[0], P[1] + j1 * d[1]), (P[0] + j2 * d[0], P[1] + j2 * d[1])
        polys.append(("C", [S0, S1, ((S0[0] + S1[0]) // 2 + c[0], (S0[1] + S1[1]) // 2 + c[1])]))
    feats = []
    for name, pts in polys:
        z0 = rng.choice([0, 0, 5 * 10 ** 8])
        z1 = rng.choice([15 * 10 ** 8, 2 * 10 ** 9])
        feats.append({"name": name, "type": "extrude", "profile": {"type": "polygon",
                                                                   "points": [list(p) for p in pts]},
                      "zmin": z0, "zmax": z1, "material": name.lower()})
    e = 10 ** 9
    return doc(feats, unit="pm", domain=(0, 4 * e, 0, 3 * e, 0, 2 * e), background="bg", size="0.25 mm")


FUZZ_LIMIT_S = 120                  # the wall-clock limit of one set's subprocess
BELOW_TOLERANCE = "below the mesher tolerance"


def fuzz_outcome(seed) -> dict:
    """One fuzz set, in this process: ``{"kind": "meshed" | "rounding" | "below_tolerance" | "invalid" | "fail",
    ...}``. ``invalid`` is a mesh that breaks G1(a), G1(b), V1 or V2; ``fail`` is any other exception."""
    d = fuzz_case(seed)
    comp = _comp(d)
    prisms = prisms_of(comp)
    try:
        result = build_mesh3d(d)
    except Mesh3DError as err:
        if isinstance(err.cause, meshloom.RoundingError) and err.provenance:
            return {"kind": "rounding", "text": str(err)}
        return {"kind": "fail", "text": f"Mesh3DError ({type(err.cause).__name__}): {err}"}
    except GeometryError as err:
        if err.code == "E-CONTRACT" and BELOW_TOLERANCE in str(err) and err.path == "geometry.components.c":
            return {"kind": "below_tolerance", "text": str(err)}
        return {"kind": "fail", "text": f"GeometryError {err.code}: {err}"}
    except Exception as err:  # noqa: BLE001 - every other exception is a failure to report
        return {"kind": "fail", "text": f"{type(err).__name__}: {err}"}
    wrong, worst = g1_metrics(result, comp, prisms, "bg")
    v1 = s1.v1_bad(result.mesh)
    try:
        s1.check_v2(result)
        v2 = True
    except AssertionError:
        v2 = False
    text = f"wrong {wrong}, volume {worst:.3e}, V1 {v1}, V2 {v2}"
    return {"kind": "meshed" if not (wrong or worst > 1e-12 or v1 or not v2) else "invalid", "text": text}


def _fuzz_in_subprocess(seed) -> dict:
    code = ("import json, sys; sys.path.insert(0, sys.argv[1]); import test_geometry_engine3d_extrude as t; "
            "print('FUZZ ' + json.dumps(t.fuzz_outcome(int(sys.argv[2]))))")
    try:
        run = subprocess.run([sys.executable, "-c", code, str(Path(__file__).parent), str(seed)],
                             capture_output=True, text=True, timeout=FUZZ_LIMIT_S)
    except subprocess.TimeoutExpired:
        return {"kind": "fail", "text": f"timeout after {FUZZ_LIMIT_S} s"}
    lines = [ln for ln in run.stdout.splitlines() if ln.startswith("FUZZ ")]
    if run.returncode != 0 or not lines:
        return {"kind": "fail", "text": f"exit {run.returncode}: {run.stderr[-400:]}"}
    return json.loads(lines[-1][5:])


def test_fuzz_t_junction_prisms_mesh_or_end_in_a_named_refusal():
    """Pre-registered: each set in a subprocess with a 120 s wall-clock limit; it passes when it meshes
    and keeps G1(a), G1(b), V1 and V2, or ends in a named RoundingError, or in the contract's
    below-tolerance refusal before the hand-off. Any other exception or a timeout fails the set. Floor:
    at least 30 of the 60 sets pass. A set that meshes but breaks G1(a), G1(b), V1 or V2 is invalid
    output, not a refusal: one such set fails the test whatever the floor."""
    with ThreadPoolExecutor(2) as pool:                    # two of the subprocesses at a time
        outcomes = dict(zip(FUZZ_SEEDS, pool.map(_fuzz_in_subprocess, FUZZ_SEEDS)))
    counts = {k: sum(o["kind"] == k for o in outcomes.values()) for k in ("meshed", "rounding", "below_tolerance",
                                                                             "invalid", "fail")}
    for seed, o in outcomes.items():
        print(f"fuzz seed {seed}: {o['kind']}: {o['text'][:300]}")
    print(f"T-junction fuzz: {counts} of {len(FUZZ_SEEDS)}")
    invalid = {s: o for s, o in outcomes.items() if o["kind"] == "invalid"}
    assert not invalid, (counts, invalid)
    passed = counts["meshed"] + counts["rounding"] + counts["below_tolerance"]
    assert passed >= FUZZ_FLOOR, (counts, {s: o for s, o in outcomes.items() if o["kind"] == "fail"})


# ----------------------------------------------------------------------------- regression guards for the page's numbers
#
# Guards, not evidence: each pins a number that the validation page states and that this code decides for a
# fixed input, before meshloom, at the value measured on 2026-12-01. The registered thresholds above stay the
# gates. Numbers that the mesher decides (sets meshed, tetrahedra, volume errors, meshloom's outcomes) are
# observations in the page, with meshloom's kernel version, the kernel's hash and the date.


def _below_tolerance_piece(d):
    """The piece (pm) named by the below-tolerance refusal before the hand-off, or None if it is not refused so."""
    from simcase.geometry_engine3d import _prepare
    try:
        _prepare(d)
    except GeometryError as err:
        if BELOW_TOLERANCE in str(err):
            return float(str(err).split(" is ", 1)[1].split(" pm across", 1)[0])
    return None


def _plan_piece(d):
    """The plan's smallest vertex-to-curve distance (pm), the "smallest piece" the page names."""
    return math.sqrt(_pinched_cell_plan(d)[1])


def _sig2(x):
    return float(f"{x:.2g}")


def test_guard_g1p_void_seeds():
    """Guard: the G1-P sets whose every region is void and that are refused "nothing to mesh" are seeds 15 and
    141 (over all 200; on pull requests, those of the 25 seeds run there, none)."""
    from simcase.geometry_engine3d import _prepare
    void = set()
    for seed in G1P_SEEDS:
        try:
            _prepare(g1p_doc(seed)[0])
        except GeometryError as err:
            if "has nothing to mesh" in str(err):
                void.add(seed)
    assert void == {15, 141} & set(G1P_SEEDS)


def test_guard_f_seeds_refused_below_the_tolerance_and_their_pieces():
    """Guard: of the 60 F sets, seeds 16, 41, 42, 46 and 55 are refused below the tolerance before the hand-off,
    with pieces from 0.097 to 0.30 pm (2 significant figures); seed 4's smallest piece is 8.4 um."""
    pieces = {seed: _below_tolerance_piece(fuzz_case(seed)) for seed in FUZZ_SEEDS}
    below = {seed: p for seed, p in pieces.items() if p is not None}
    assert set(below) == {16, 41, 42, 46, 55}
    assert (_sig2(min(below.values())), _sig2(max(below.values()))) == (0.097, 0.30)
    assert _sig2(_plan_piece(fuzz_case(4))) == 8.4e6


# ----------------------------------------------------------------------------- S1: slice 1 unchanged

@pytest.mark.parametrize("seed", list(range(0, 200, 8)))
def test_s1_slice1_complexes_and_hand_offs_are_unchanged(seed):
    """The 25 pull-request seeds of slice 1's G1: the complex and the meshloom hand-off SHA-256 recorded in
    ``geometry3d_slice1_digests.json`` (the digests of ``test_geometry_engine3d_curved``)."""
    from simcase.geometry_engine3d import _prepare
    recorded = json.loads(DIGESTS.read_text(encoding="utf-8"))
    cx, _, ho, _ = _prepare(s1.g1_doc(seed)[0])
    assert {"complex": curved.complex_digest(cx), "handoff": curved.handoff_digest(ho)} == recorded[str(seed)]


def test_s1_e1_hand_off_is_unchanged():
    from simcase.geometry_engine3d import _prepare
    recorded = json.loads(DIGESTS.read_text(encoding="utf-8"))
    assert curved.handoff_digest(_prepare(s1.e1(), through_meshloom=True)[2]) == recorded["e1"]["handoff"]


# ----------------------------------------------------------------------------- below-tolerance check on rational vertices

def test_the_below_tolerance_check_measures_derived_vertices_exactly():
    """fuzz seed 42 (the document of meshloom_reproducers/fuzz_seed42.json, built here from the generator so
    the test needs no data file): its plan has derived, non-integer vertices. The check measured them
    truncated to integers, so a curve could get length 0 (ZeroDivisionError); exact, it reaches the named
    refusal."""
    with pytest.raises(GeometryError) as err:
        build_mesh3d(fuzz_case(42))
    assert err.value.code == "E-CONTRACT" and err.value.path == "geometry.components.c"
    assert BELOW_TOLERANCE in str(err.value)


# ----------------------------------------------------------------------------- pinched cells: the best triangulation
#
# Coordinator decision 2026-11-29 (pinched cell, after the result). A pinched cell is triangulated by the
# triangulation, on its own vertices, whose smallest altitude (2 area / longest edge) is largest. The
# first registered bound (no triangle thinner than the plan's smallest vertex-to-curve distance) FAILED
# and cannot be met: even the optimum is thinner in G1-P 175 and fuzz 1, 24, 27, 53. Re-registered:
# (c) the engine's optimum equals an independent DP below (no engine code), and a brute-force
#     enumeration of all triangulations for cells of at most 10 vertices;
# (d) every pinched-cell triangle is at least MESHER_RELATIVE_TOLERANCE of the diagonal thick, or the
#     set ends in the below-tolerance refusal before the hand-off.

def _o(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def _alt2(a, b, c):
    """Squared smallest altitude of triangle abc (exact)."""
    s = _o(a, b, c)
    return Fraction(s * s) / max((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 for p, q in ((a, b), (b, c), (c, a)))


def _seg_meet(a, b, c, d):
    """Closed segments ab and cd share a point other than one common end point."""
    common = {a, b} & {c, d}
    if len(common) == 2:
        return True
    if common:
        o = common.pop()
        p, q = (a if b == o else b), (c if d == o else d)
        return _o(o, p, q) == 0 and (p[0] - o[0]) * (q[0] - o[0]) + (p[1] - o[1]) * (q[1] - o[1]) > 0

    def on(p, q, r):
        return _o(p, q, r) == 0 and min(p[0], q[0]) <= r[0] <= max(p[0], q[0]) and \
            min(p[1], q[1]) <= r[1] <= max(p[1], q[1])
    o1, o2, o3, o4 = _o(a, b, c), _o(a, b, d), _o(c, d, a), _o(c, d, b)
    return (o1 * o2 < 0 and o3 * o4 < 0) or on(a, b, c) or on(a, b, d) or on(c, d, a) or on(c, d, b)


def _inside(p, loops):
    x, y = p
    n_cross = 0
    for lp in loops:
        for i in range(len(lp)):
            (x0, y0), (x1, y1) = lp[i], lp[(i + 1) % len(lp)]
            left, right = (x - x0) * (y1 - y0), (y - y0) * (x1 - x0)      # x < the crossing, times y1 - y0
            if (y0 > y) != (y1 > y) and (left < right if y1 > y0 else left > right):
                n_cross += 1
    return n_cross % 2 == 1


def _area2(lp):
    return sum(lp[i][0] * lp[(i + 1) % len(lp)][1] - lp[(i + 1) % len(lp)][0] * lp[i][1] for i in range(len(lp)))


def _cell_polygons(loops):
    """The cell (outer counter-clockwise, holes clockwise) as weakly simple polygons: itself without a hole;
    with one hole, one polygon per valid bridge (every triangulation holds some hole-to-outer edge). The points
    come back as integers, multiplied by the third value: 6 times their common denominator, so that the middle of
    two points and the centroid of three are integers too."""
    scale = 6 * math.lcm(*(Fraction(c).denominator for lp in loops for p in lp for c in p))
    loops = [[tuple(int(Fraction(c) * scale) for c in p) for p in lp] for lp in loops]
    outer = loops[0] if _area2(loops[0]) > 0 else loops[0][::-1]
    holes = [h if _area2(h) < 0 else h[::-1] for h in loops[1:]]
    assert len(holes) <= 1, "these sets have pinched cells with at most one hole"
    rings = [outer] + holes
    edges = [(lp[i], lp[(i + 1) % len(lp)]) for lp in rings for i in range(len(lp))]
    if not holes:
        return [(outer, edges)], rings, scale
    out = []
    for hi, m in enumerate(holes[0]):
        for pi, q in enumerate(outer):
            if m != q and not any(_seg_meet(m, q, a, b) for a, b in edges) and \
                    _inside(((m[0] + q[0]) // 2, (m[1] + q[1]) // 2), rings):
                h = holes[0]
                out.append((outer[:pi + 1] + h[hi:] + h[:hi + 1] + outer[pi:pi + 1] + outer[pi + 1:],
                            edges + [(m, q)]))
    return out, rings, scale


def _chords(poly, edges, rings):
    n = len(poly)
    ok = set()
    for i in range(n):
        for j in range(i + 2, n):
            if (i, j) == (0, n - 1):
                continue
            a, b = poly[i], poly[j]
            if a != b and not any(_seg_meet(a, b, c, d) for c, d in edges) and \
                    _inside(((a[0] + b[0]) // 2, (a[1] + b[1]) // 2), rings):
                ok.add((i, j))
    return ok


def independent_optimum(loops):
    """The largest smallest squared altitude over all triangulations of the cell (DP, no engine code)."""
    best = None
    polys, rings, scale = _cell_polygons(loops)
    for poly, edges in polys:
        n = len(poly)
        ch = _chords(poly, edges, rings)
        side = lambda i, j: j - i == 1 or (i, j) == (0, n - 1) or (i, j) in ch  # noqa: E731
        f = {}
        for span in range(2, n):
            for i in range(n - span):
                j = i + span
                vals = [min([_alt2(poly[i], poly[k], poly[j])] + [f[s] for s in ((i, k), (k, j)) if s[1] - s[0] > 1])
                        for k in range(i + 1, j)
                        if _o(poly[i], poly[k], poly[j]) > 0 and side(i, k) and side(k, j)
                        and all(s[1] - s[0] == 1 or s in f for s in ((i, k), (k, j)))]
                if vals:
                    f[(i, j)] = max(vals)
        if (0, n - 1) in f and (best is None or f[(0, n - 1)] > best):
            best = f[(0, n - 1)]
    return None if best is None else best / scale ** 2


def brute_force_optimum(loops):
    """The same optimum by enumerating every triangulation of the cell on its own points: every set of
    counter-clockwise triangles on its distinct points, each inside the cell with no other point in or on
    it, pairwise without overlap, that covers the cell exactly (each boundary side once, each inner edge
    twice). The enumeration grows from the first uncovered side or open edge."""
    _, rings, scale = _cell_polygons(loops)
    pts = sorted({p for lp in rings for p in lp})
    sides = {frozenset((lp[i], lp[(i + 1) % len(lp)])) for lp in rings for i in range(len(lp))}
    edges = [tuple(e) for e in sides]
    cell2 = sum(_area2(lp) for lp in rings)

    def edge_ok(a, b):
        return frozenset((a, b)) in sides or (not any(_seg_meet(a, b, c, d) for c, d in edges)
                                               and _inside(((a[0] + b[0]) // 2, (a[1] + b[1]) // 2), rings))

    def strictly_in(p, t):
        a, b, c = t
        return _o(a, b, p) > 0 and _o(b, c, p) > 0 and _o(c, a, p) > 0

    def in_or_on(p, t):
        a, b, c = t
        return _o(a, b, p) >= 0 and _o(b, c, p) >= 0 and _o(c, a, p) >= 0

    cands = []
    for a, b, c in __import__("itertools").combinations(pts, 3):
        if _o(a, b, c) < 0:
            b, c = c, b
        t = (a, b, c)
        if _o(*t) == 0 or not all(edge_ok(p, q) for p, q in ((a, b), (b, c), (c, a))):
            continue
        g = ((a[0] + b[0] + c[0]) // 3, (a[1] + b[1] + c[1]) // 3)
        if not _inside(g, rings) or any(p not in t and in_or_on(p, t) for p in pts):
            continue
        cands.append(t)

    def overlap(t, u):
        if set(t) == set(u):
            return True
        for i in range(3):
            for k in range(3):
                a, b, c, d = t[i], t[(i + 1) % 3], u[k], u[(k + 1) % 3]
                if _o(a, b, c) * _o(a, b, d) < 0 and _o(c, d, a) * _o(c, d, b) < 0:
                    return True
        gu = tuple(sum(p[i] for p in u) / Fraction(3) for i in range(2))
        gt = tuple(sum(p[i] for p in t) / Fraction(3) for i in range(2))
        return strictly_in(gu, t) or strictly_in(gt, u)

    tri_edges = {t: [frozenset((t[i], t[(i + 1) % 3])) for i in range(3)] for t in cands}
    best, count = None, 0

    def grow(chosen, uses, area):
        nonlocal best, count
        need = [e for e in sides if uses.get(e, 0) == 0] + [e for e, n in uses.items() if n == 1 and e not in sides]
        if not need:
            assert area == cell2
            count += 1
            q = min(_alt2(*t) for t in chosen)
            best = q if best is None else max(best, q)
            return
        e = min(need, key=lambda f: sorted(f))
        for t in cands:
            if e in tri_edges[t] and all(not overlap(t, u) for u in chosen) and \
                    all(uses.get(f, 0) < (1 if f in sides else 2) for f in tri_edges[t]):
                nu = dict(uses)
                for f in tri_edges[t]:
                    nu[f] = nu.get(f, 0) + 1
                grow(chosen + [t], nu, area + _o(*t))

    grow([], {}, 0)
    assert count > 0
    return best / scale ** 2


def _pinched(d):
    """``[(cell loops, the engine's triangles)]`` for every pinched cell of the document's plan, and the
    squared diagonal (pm^2). Checks (c) and (d) read the same 260 sets, so each is evaluated once."""
    return _pinched_of(json.dumps(d))


@lru_cache(maxsize=None)
def _pinched_of(text):
    from simcase.geometry_engine3d import _cell_faces, _cell_loops, _evaluate, _pick, _plan_vertices, parse
    cx = _evaluate(_pick(parse(json.loads(text)), None), through_meshloom=False)
    rc = cx._plan
    V = _plan_vertices(rc)
    out = []
    for ci in range(len(rc.cells)):
        loops = _cell_loops(rc, V, ci)
        pts = [p for lp in loops for p in lp]
        if len(pts) != len(set(pts)):
            out.append((loops, [t for (t,) in _cell_faces(rc, V, ci)]))
    dom = cx.domain
    return out, sum((dom[f"{a}max"] - dom[f"{a}min"]) ** 2 for a in "xyz")


def _all_sets():
    return [("g1p", s, g1p_doc(s)[0]) for s in range(200)] + [("fuzz", s, fuzz_case(s)) for s in FUZZ_SEEDS]


def test_c_the_engine_s_pinched_cell_triangulation_is_the_optimum():
    """(c): over G1-P 200 and fuzz 60, every pinched cell's triangles have the smallest altitude the
    independent DP finds, exactly; for cells of at most 10 vertices, also the brute-force optimum."""
    cells = brute = 0
    ratios = []
    for source, seed, d in _all_sets():
        cases, _ = _pinched(d)
        for loops, tris in cases:
            cells += 1
            engine = min(_alt2(*(tuple(Fraction(c) for c in p) for p in t)) for t in tris)
            ind = independent_optimum(loops)
            assert engine == ind, (source, seed, math.sqrt(engine), math.sqrt(ind))
            if sum(len(lp) for lp in loops) <= 10:
                brute += 1
                assert brute_force_optimum(loops) == engine, (source, seed)
        if cases:
            _, plan = _pinched_cell_plan(d)
            ratios.append((source, seed, math.sqrt(min(min(_alt2(*(tuple(Fraction(c) for c in p) for p in t))
                                                            for t in tr) for _, tr in cases) / plan)))
    print(f"(c) {cells} pinched cells, {brute} also by brute force; optimum / plan per set: "
          + ", ".join(f"{s} {n} {r:.3f}" for s, n, r in ratios))
    assert cells > 0 and brute > 0
    # guards, not evidence (the page's T1 numbers, measured 2026-12-01): 42 cells, 3 by brute force, and the
    # optimum at 0.60 to 1.89 times the plan's smallest vertex-to-curve distance (2 decimals)
    assert (cells, brute) == (42, 3)
    assert (round(min(r for _, _, r in ratios), 2), round(max(r for _, _, r in ratios), 2)) == (0.60, 1.89)


def _pinched_cell_plan(d):
    """The plan's smallest vertex-to-curve distance, squared (pm^2), reported against the optimum."""
    from simcase.geometry_engine3d import _evaluate, _pick, _plan_vertices, parse
    cx = _evaluate(_pick(parse(d), None), through_meshloom=False)
    rc = cx._plan
    V = _plan_vertices(rc)
    plan = None
    for k in rc.curves:
        (ax, ay), (bx, by) = V[k.a], V[k.b]
        dx, dy = bx - ax, by - ay
        for v, (px, py) in enumerate(V):
            if v in (k.a, k.b):
                continue
            t = min(max(Fraction((px - ax) * dx + (py - ay) * dy, 1) / (dx * dx + dy * dy), Fraction(0)), Fraction(1))
            d2 = (ax + t * dx - px) ** 2 + (ay + t * dy - py) ** 2
            plan = d2 if plan is None else min(plan, d2)
    return None, plan


def test_d_pinched_cell_triangles_are_above_the_tolerance_or_the_set_is_refused():
    """(d): every pinched-cell triangle altitude is at least MESHER_RELATIVE_TOLERANCE of the diagonal; a
    set whose optimum is below that ends in the below-tolerance refusal before the hand-off."""
    from simcase.geometry_document import MESHER_RELATIVE_TOLERANCE
    from simcase.geometry_engine3d import _prepare
    below = []
    for source, seed, d in _all_sets():
        cases, diag2 = _pinched(d)
        if not cases:
            continue
        floor2 = Fraction(MESHER_RELATIVE_TOLERANCE) ** 2 * diag2
        thinnest = min(_alt2(*(tuple(Fraction(c) for c in p) for p in t)) for _, tris in cases for t in tris)
        if thinnest >= floor2:
            continue
        below.append((source, seed))
        with pytest.raises(GeometryError) as err:
            _prepare(d)
        assert err.value.code == "E-CONTRACT" and BELOW_TOLERANCE in str(err.value), (source, seed, str(err.value))
    print(f"(d) sets whose pinched-cell optimum is below the tolerance (refused before the hand-off): "
          f"{len(below)} {below}")


def test_fuzz_seed11_meshes():
    """Fuzz seed 11: its pinched background cell was clipped into a 0.33 pm triangle (refused as below the
    tolerance; the input's smallest piece is 13 um). It meshes and keeps G1(a), G1(b), V1 and V2."""
    assert fuzz_outcome(11)["kind"] == "meshed", fuzz_outcome(11)
    # guards for the two numbers above (2 significant figures): the thinnest triangle on the pinched cell's own
    # vertices, which a first-found ear could take, and the plan's smallest vertex-to-curve distance
    d = fuzz_case(11)
    (loops, _), = _pinched(d)[0]
    pts = sorted({tuple(Fraction(c) for c in p) for lp in loops for p in lp})
    thinnest = min(_alt2(a, b, c) for a, b, c in __import__("itertools").combinations(pts, 3) if _o(a, b, c))
    assert _sig2(math.sqrt(thinnest)) == 0.33 and _sig2(_plan_piece(d)) == 1.3e7


# ----------------------------------------------------------------------------- edge names like a cap
#
# 2026-11-29 (a correction following A4's own reason, a side must not be named like a cap): a
# polygon edge named "top" or "bottom" is refused at parse where the polygon is an extrude's profile or a
# feature of a footprint used by a layers feature (E-VALUE-FORM, at the edge); an edge named "z0" or "z1" stays
# the user's name on the face it names (it was renamed to the cap's, p.bottom / p.top); a 2D polygon outside an
# extrude or footprint keeps any edge name.

TRI = [[1, 1], [3, 1], [1, 2]]


def _poly_extrude(edges, name="p"):
    return {"name": name, "type": "extrude", "profile": {"type": "polygon", "points": TRI, "edges": edges},
            "zmin": 0, "zmax": 1, "material": "Cu"}


@pytest.mark.parametrize("cap, i", [("top", 0), ("bottom", 2)])
def test_an_extrude_profile_edge_named_like_a_cap_is_refused(cap, i):
    edges = ["a", "b", "c"]
    edges[i] = cap
    with pytest.raises(GeometryError) as err:
        s1_model(doc([_poly_extrude(edges)], domain=(0, 4, 0, 3, 0, 2)))
    e = err.value
    assert (e.code, e.path) == ("E-VALUE-FORM", f"geometry.components.c.features[0].profile.edges[{i}]")
    assert str(e) == f"extrude 'p': profile edge {i + 1} is named '{cap}', which is this extrude's cap name; " \
                     "choose another name"


def test_edges_named_z0_and_z1_name_the_faces_the_user_named():
    cx = evaluate3d(s1_model(doc([_poly_extrude(["z0", "z1", "x1"])], domain=(0, 4, 0, 3, 0, 2))))
    by = {}
    for f in cx.faces:
        for n in f.provenance:
            by.setdefault(n, []).append(f)
    (side,) = by["p.z0"]                               # the edge (1,1)-(3,1): the side y = 1
    assert side.axis == 1 and side.coord == PM // 1000
    (slope,) = by["p.z1"]                              # the edge (3,1)-(1,2): the sloped side
    assert slope.axis not in (0, 1, 2)
    assert all(f.axis == 2 for f in by["p.bottom"] + by["p.top"])     # the caps only


def test_a_selection_on_an_edge_named_z0_picks_the_face_the_user_named():
    d = doc([_poly_extrude(["z0", "z1", "x1"])], domain=(0, 4, 0, 3, 0, 2), size="0.5 mm",
            component={"selections": {"s": {"boundary": "p.z0"}}})
    result = build_mesh3d(d)
    kind, faces = result.selections["s"]
    assert kind == "boundary" and len(faces)
    assert np.all(result.mesh.nodes[faces][..., 1] == 1e-3)          # on y = 1 mm, not on a cap


def test_a_2d_polygon_keeps_any_edge_name():
    d = {"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": {
        "dimension": "2d", "length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 3},
        "background": {"material": "bg"},
        "features": [{"name": "p", "type": "polygon", "points": TRI, "edges": ["top", "bottom", "z0"],
                      "material": "Cu"}]}}}}
    from simcase import parse_geometry
    comp = parse_geometry(d).components["c"]
    assert comp.features[0].data["edges"] == ["top", "bottom", "z0"]


# ----------------------------------------------------------------------------- H1 names on the domain edge
#
# 2026-11-29: two rect extrudes whose close vertices lie on the domain's
# y0 edge were refused as "domain.y0 and domain.y0 round to the same coordinate ..." at the domain: one part
# twice, a part that does not hold the two values, and no feature. A vertex's coordinate is named by a curve
# through it whose own defining value is that coordinate (a line of constant x for an x value); only where no
# such curve passes (a derived vertex) by the curves that meet there.

_KM = 10 ** 15


def _west_east(y0, h):
    return [{"name": "west", "type": "extrude", "profile": {"type": "rect", "x": 0, "y": y0, "w": 9 * _KM + 1, "h": h},
             "zmin": 0, "zmax": _KM, "material": "Cu"},
            {"name": "east", "type": "extrude", "profile": {"type": "rect", "x": 9 * _KM + 2, "y": y0,
                                                             "w": 7 * 10 ** 12 - 2, "h": h},
             "zmin": 0, "zmax": _KM, "material": "Al"}]


@pytest.mark.parametrize("y0, h", [(0, _KM), (_KM // 4, _KM // 2)], ids=["on the domain edge", "off the edge"])
def test_h1_names_the_two_parts_that_hold_the_values(y0, h):
    feats = _west_east(y0, h)                       # east ends on the domain's x1 = 9007 km
    d = doc(feats, unit="pm", domain=(0, 9_007_000_000_000_000, 0, _KM, 0, _KM), background=None, size="1 km")
    with pytest.raises(GeometryError) as err:
        build_mesh3d(d)
    e = err.value
    assert (e.code, e.path) == ("E-3D-COMBINATION", "geometry.components.c.features[1]")
    assert str(e) == ("west.right and east.left round to the same coordinate 9000.000000000002 m "
                      "(x = 9000000000000001 pm and 9000000000000002 pm)")


# ----------------------------------------------------------------------------- the rounding words: every name holds its value
#
# Template (ii), 2026-11-29: "<a> and <b> round to the same coordinate <m> m (<axis> = <u> <unit> and <w> <unit>)".
# Gate: over G1-P, G1-L and E1 and the derived-vertex and domain-edge rows, every defining value the check names is
# held by the part named, checked exactly against the plan (a box or slab bound, a domain side, or a profile vertex
# with that coordinate whose curves are the ones named), and every refusal of this kind names two different parts
# and writes the two values as exact decimals of the pm integers in the component's unit.


def _name_holds(cx, comp, a, value, name):
    from simcase.geometry_engine3d import _plan_vertices
    axis = "xyz"[a]
    if name in (f"domain.{axis}0", f"domain.{axis}1"):
        return value == comp.domain[f"{axis}{'min' if name.endswith('0') else 'max'}"]
    for p in cx.prisms:
        if p.profiled and a < 2:
            continue
        for j, part in ((2 * a, f"{axis}0"), (2 * a + 1, f"{axis}1")):
            if p.part(part) == name and p.bounds[j] == value:
                return True
    base, _, at = name.partition(" at ")
    curves, left = base.split("/"), at.split("/") if at else []
    for v, by in zip(_plan_vertices(cx._plan), cx._vertex_names):
        if v[a] != value:
            continue
        if not at and len(curves) == 1 and name in by[a]:
            return True                                  # a curve of constant coordinate through the vertex
        held = by[None] - by[1 - a]
        if not by[a] and sorted(held or by[None]) == curves and sorted(by[None] & by[1 - a] if held else []) == left:
            return True                                  # the curves that meet there, the left-out ones after "at"
    return False


def _rounding_gate(d):
    """(named values checked, refusals of this kind) for one document; asserts the gate."""
    from simcase.geometry_engine3d import _evaluate, _exact_decimal, _metres, _pick, _rounding_names, parse
    comp = _pick(parse(d), "c")
    try:
        cx = _evaluate(comp, through_meshloom=False)
    except GeometryError as err:                       # E1, one layers feature: the meshloom route's complex
        assert "meshine.extrude route" in str(err)
        cx = _evaluate(comp, through_meshloom=True)
    checked, refusals = 0, []
    for a, axis in enumerate("xyz"):
        named = _rounding_names(cx, comp, a)
        for value, (_fid, name, _i) in named.items():
            assert _name_holds(cx, comp, a, value, name), (axis, value, name)
            checked += 1
        values = sorted(named)
        for u, w in zip(values, values[1:]):
            if _metres(u) == _metres(w):
                na, nb = named[u][1], named[w][1]
                assert na != nb, (na, nb)
                unit = comp.length_unit
                suffix = (f"({axis} = {_exact_decimal(Fraction(u) / comp.pm_per_unit)} {unit} and "
                          f"{_exact_decimal(Fraction(w) / comp.pm_per_unit)} {unit})")
                assert Fraction(suffix.split(" = ")[1].split(f" {unit}")[0]) * comp.pm_per_unit == u
                refusals.append(f"{na} and {nb} round to the same coordinate {_metres(u)!r} m {suffix}")
    return checked, refusals


def _derived_row_doc():
    k = 5 * 10 ** 16
    Y = k // 2
    feats = [{"name": "A", "type": "extrude", "profile": {"type": "rect", "x": 0, "y": 0, "w": 2 * k, "h": Y},
              "zmin": 0, "zmax": k, "material": "Cu"},
             {"name": "B", "type": "extrude", "profile": {"type": "polygon",
                                                          "points": [[k, Y - 1], [k + 1, Y + 1], [k - 3, Y + 2]]},
              "zmin": 0, "zmax": k, "material": "Al"}]
    return doc(feats, unit="pm", domain=(0, 2 * k, 0, 2 * k, 0, k), background=None, size="10 km")


def test_the_rounding_words_name_parts_that_hold_their_values():
    import test_geometry_engine3d_footprint as fp
    docs = [("g1p", s, g1p_doc(s)[0]) for s in G1P_SEEDS] + [("g1l", s, fp.g1l_doc(s)[0]) for s in fp.G1L_SEEDS]
    docs += [("e1", 0, s1.e1()), ("derived", 0, _derived_row_doc())]
    docs += [("edge", i, doc(_west_east(y0, h), unit="pm", domain=(0, 9_007_000_000_000_000, 0, _KM, 0, _KM),
                             background=None, size="1 km")) for i, (y0, h) in enumerate([(0, _KM), (_KM // 4, _KM // 2)])]
    checked, refusals = 0, {}
    for source, seed, d in docs:
        n, r = _rounding_gate(d)
        checked += n
        if r:
            refusals[(source, seed)] = r
            with pytest.raises(GeometryError) as err:
                build_mesh3d(d)
            assert str(err.value) == r[0]
    assert set(refusals) == {("derived", 0), ("edge", 0), ("edge", 1)}, refusals
    assert checked > 0
