# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The display shape of a 3d component whose cylinders or spheres are in a meshloom builder shape.

``display_complex3d`` builds the exact complex of boxes and slab layers; a component with cylinders
or spheres is meshed by a meshloom builder (``geometry_builders3d``), whose exact complex of sampled
surfaces is not built. ``display_shapes3d`` gives such a component a display shape instead: faces
whose name sets are the mesh's provenance names (so a face picked in the display gives the names of
the mesh triangles it stands for), drawn by a display rule of their own, separate from the mesh
(adopted design, decision 2026-11-28-openphysics-studio-3d-e2-display, section 4.3):

- l = domain diagonal / 200;
- straight-edged planar faces are exact (two triangles per rectangle);
- a cylinder side is two rings of the inscribed n-gon, n = min(256, max(48, ceil(2 pi r / l)));
  the disc a via's end cuts from a domain face is a fan of the same n-gon, and the annulus left
  around it a strip between the n-gon and the rectangle, every vertex on the exact plane;
- a sphere is an icosahedral geodesic grid of frequency f = min(64, max(8, ceil(1.05 r / l))),
  every vertex on the sphere (radial projection);
- sections are exact: a cylinder cut by z gives the n-gon, cut by x or y two lines at
  +-sqrt(r^2 - d^2); a sphere cut at distance d < r gives a circle of rho = sqrt(r^2 - d^2), drawn
  with n from the same rule at rho.

Coordinates are float64 pm (on a plane, the axis coordinate is the face's integer pm coordinate,
exact below 2^53 pm, about 9 km). Areas (m^2) and volumes (m^3) are the exact surfaces' and bodies',
not the drawn ones. Curved faces have the outside as ``minus`` and the inside as ``plus``.
"""

from __future__ import annotations

import math
import threading
from collections import OrderedDict
from dataclasses import dataclass, field
from decimal import ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction

import numpy as np

from .geometry_document import GeometryError, GeometryModel

PM = 10 ** 12
AXES = "xyz"
SEGMENTS = (48, 256)
FREQUENCY = (8, 64)
#: the most triangles the display of a general curved component draws at the full rule; above it the circles'
#: n is lowered under one cap, down to COARSE_FLOOR (D-11)
DISPLAY_TRIANGLES = 200_000
COARSE_FLOOR = 12
#: the most sides that nesting raises above the rule, summed over the circles of one planar face; a face above it
#: is refused. It counts sides and does not bound the drawing time (the facet triangulation's grows faster than
#: its points)
NESTED_SIDES = 16_000
NOTE = "Shape drawn for display; the mesh follows it to within its size"
_SIDES = (("x", 0), ("x", 1), ("y", 0), ("y", 1), ("z", 0), ("z", 1))


@dataclass(frozen=True, eq=False)
class DisplayFace:
    """One face of a display shape (see the module's words for the rule that draws it)."""

    index: int
    shape: str                      # "plane", "cylinder" or "sphere"
    axis: int | None                # a plane's axis (0, 1, 2), else None
    coord: int | None               # a plane's coordinate (pm), else None
    names: tuple                    # the mesh's provenance names of the triangles it stands for, sorted
    tag: str | None                 # an exterior face's mesh tag: x0 ... z1, else "void"; None inside
    exterior: bool
    minus: tuple                    # region names on the side of smaller coordinate (curved: outside)
    plus: tuple                     # (curved: inside)
    area: float                     # m^2, the exact face's
    segments: int                   # n of a ring, f of a sphere; 0 for a rectangle
    vertices: np.ndarray = field(repr=False)        # (V, 3) float64 pm
    triangles: np.ndarray = field(repr=False)       # (T, 3) int64
    edges: np.ndarray = field(repr=False)           # (E, 2, 3) float64 pm: the face's outline
    _cut: tuple = field(repr=False, default=())     # what a section needs (exact pm)
    _extent: tuple = field(repr=False, default=())  # (lo, hi) pm per axis


@dataclass(frozen=True)
class DisplayRegion:
    name: str
    material: object                # a name, None for void, or the missing marker (homogeneous body)
    void: bool
    volume: float                   # m^3, the exact body's
    faces: tuple                    # ids of the faces it is on a side of


@dataclass(frozen=True, eq=False)
class Display3D:
    """``display_shapes3d``'s result: the component, its builder shape, its domain (pm), the display
    length l (pm), the faces and regions, and ``section(axis, at_pm)``."""

    component: str
    shape: str                      # the meshloom builder: via_in_slab, sphere_in_box, sphere, nested_spheres
    domain: dict                    # pm integers, xmin ... zmax
    length: float                   # l = diagonal / 200, pm
    faces: tuple
    regions: tuple
    note: str = NOTE
    #: general curved components only (shape "general"): the exact volume each feature keeps, by feature
    #: index (-1 the background), as (a, b) for a + b pi pm^3 (Fractions); empty for the builder shapes
    feature_volumes: dict = field(default_factory=dict)
    #: None when drawn at the full rule; else N: over the triangle budget (``DISPLAY_TRIANGLES``) every circle is
    #: drawn with at most N sides (a nested pair's outer circle with at least what it needs); areas and volumes
    #: stay the exact ones
    coarsened: int | None = None

    def section(self, axis, at_pm: int) -> dict:
        """The outline where the plane ``axis = at_pm`` (``"x"``, ``"y"``, ``"z"`` or 0-2; pm) cuts the
        faces: ``{"segments": (S, 2, 3) float64 pm, "faces": (S,) face ids, "regions": the names of
        the non-void regions the plane meets}``. Raises ``GeometryError`` outside the domain."""
        a = AXES.index(axis) if isinstance(axis, str) else int(axis)
        lo, hi = self.domain[AXES[a] + "min"], self.domain[AXES[a] + "max"]
        if not lo <= at_pm <= hi:
            raise GeometryError(f"section {AXES[a]} = {at_pm} pm is outside the domain of {self.component!r} "
                                f"({lo} to {hi} pm)")
        segments, owner = [], []
        for f in self.faces:
            for seg in _section(f, a, at_pm, self.length):
                segments.append(seg)
                owner.append(f.index)
        void = {r.name for r in self.regions if r.void}
        # a region is met where the closed plane meets it in a set of positive area (the prism route's
        # answer): crossing its interior, holding one of its faces, or bounding it on an interface or the
        # domain boundary; a plane tangent to a cylinder or sphere meets it in a line or a point only
        met = {n for f in self.faces if _meets(f, a, at_pm) for n in f.minus + f.plus}
        return {"segments": np.array(segments, dtype=np.float64).reshape(-1, 2, 3),
                "faces": np.array(owner, dtype=np.int64),
                "regions": [r.name for r in self.regions if r.name in met and r.name not in void]}


def _meets(f: DisplayFace, a: int, at: int) -> bool:
    """Whether the plane ``a = at`` meets the regions beside face ``f`` in positive area, judged on ``f``: a
    planar face on the plane; a planar face across it, or ending on it along a straight edge (its region then
    goes on across the plane or is capped by a face on it); a cylinder piece on its closed z range (its ends
    are cut levels or caps) or strictly within r across x or y; a sphere strictly within r. A circle's or a
    curved surface's extreme on the plane is a tangent: a line or a point."""
    kind = f._cut[0]
    lo, hi = f._extent[a]
    if kind == "sphere":
        return lo < at < hi
    if kind == "cylinder":
        return lo <= at <= hi if a == 2 else lo < at < hi
    if f.axis == a:
        return f.coord == at
    if lo < at < hi:
        return True
    if at != lo and at != hi:
        return False
    ua, va = (i for i in range(3) if i != f.axis)
    k = 0 if ua == a else 1
    if kind == "poly":
        for lp in f._cut[3]:
            if lp[0] == "circle":
                continue
            pts = [(p[ua], p[va]) for p in lp]
            if any(p0[k] == at and p1[k] == at for p0, p1 in zip(pts, pts[1:] + pts[:1])):
                return True
        return False
    circle = f._cut[5]                                  # a rectangle or an annulus has its rectangle's sides
    return circle is None or circle[0] == "annulus"


# ----------------------------------------------------------------------------- the rule

def ring_segments(r: float, length: float) -> int:
    """n = min(256, max(48, ceil(2 pi r / l)))."""
    return min(SEGMENTS[1], max(SEGMENTS[0], math.ceil(2 * math.pi * r / length)))


def sphere_frequency(r: float, length: float) -> int:
    """f = min(64, max(8, ceil(1.05 r / l)))."""
    return min(FREQUENCY[1], max(FREQUENCY[0], math.ceil(1.05 * r / length)))


_UNIT_CIRCLES: dict = {}
_UNIT_LOCK = threading.Lock()


def _cos_sin_rounded(x: float) -> tuple[float, float]:
    """cos x and sin x of the double x, each correctly rounded: Taylor series in 60 decimal digits (|x| < 7, so
    the largest term is below 1e3 and 50 digits remain), then the one rounding to the nearest double."""
    with localcontext() as ctx:
        ctx.prec = 60
        d = Decimal(x)
        x2 = d * d
        c, s = Decimal(1), d
        term_c, term_s, k = Decimal(1), d, 1
        while True:
            term_c = -term_c * x2 / ((2 * k - 1) * (2 * k))
            term_s = -term_s * x2 / ((2 * k) * (2 * k + 1))
            c, s = c + term_c, s + term_s
            if abs(term_c) < Decimal("1e-58") and abs(term_s) < Decimal("1e-58"):
                break
            k += 1
        return float(c), float(s)


def _unit_circle(n: int) -> tuple[np.ndarray, np.ndarray]:
    """cos and sin of the angles 2 pi k / n (k < n) as the doubles 2 * math.pi * k / n, each correctly rounded,
    so that every platform draws the same n-gon to the last bit: the libm cos and sin of macOS and Windows (and
    of Linux, for 85 of the values at n 48 to 256) differ in the last bit, and one bit moves which diagonal the
    facet triangulation of a face's nearly cocircular ring points takes. Cached by n."""
    with _UNIT_LOCK:
        hit = _UNIT_CIRCLES.get(n)
    if hit is None:
        t = 2 * math.pi * np.arange(n) / n
        pairs = [_cos_sin_rounded(float(x)) for x in t]
        hit = (np.array([p[0] for p in pairs], dtype=np.float64), np.array([p[1] for p in pairs], dtype=np.float64))
        hit[0].flags.writeable = hit[1].flags.writeable = False
        with _UNIT_LOCK:
            _UNIT_CIRCLES[n] = hit
    return hit


def _ring(cu: float, cv: float, r: float, n: int) -> np.ndarray:
    """The inscribed n-gon's vertices (n, 2), angles 2 pi k / n from the +u direction."""
    cos, sin = _unit_circle(n)
    return np.stack([cu + r * cos, cv + r * sin], axis=1)


def _lift(uv: np.ndarray, axis: int, coord: float) -> np.ndarray:
    """2D points in a plane's (u, v) axes, u < v the other two, as 3D points on the plane."""
    ua, va = (i for i in range(3) if i != axis)
    out = np.empty((len(uv), 3), dtype=np.float64)
    out[:, axis] = float(coord)
    out[:, ua], out[:, va] = uv[:, 0], uv[:, 1]
    return out


def _loop_edges(points: np.ndarray) -> np.ndarray:
    return np.stack([points, np.roll(points, -1, axis=0)], axis=1)


def _rectangle(axis, coord, lo, hi):
    """lo, hi: (u0, v0), (u1, v1) pm."""
    uv = np.array([[lo[0], lo[1]], [hi[0], lo[1]], [hi[0], hi[1]], [lo[0], hi[1]]], dtype=np.float64)
    v = _lift(uv, axis, coord)
    return v, np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int64), _loop_edges(v)


def _disc(axis, coord, centre, r, n):
    ring = _ring(centre[0], centre[1], r, n)
    v = _lift(np.vstack([np.array([centre], dtype=np.float64), ring]), axis, coord)
    k = np.arange(n)
    tris = np.stack([np.zeros(n, dtype=np.int64), 1 + k, 1 + (k + 1) % n], axis=1)
    return v, tris, _loop_edges(v[1:])


def _annulus(axis, coord, lo, hi, centre, r, n):
    """The rectangle lo-hi less the inscribed n-gon: per sector [theta_k, theta_k+1] the convex piece
    between the chord and the rectangle (the n-gon vertices' radial projections on the rectangle and
    the corners between them), fanned from the n-gon vertex p_k."""
    cu, cv = centre
    ring = _ring(cu, cv, r, n)
    d = np.stack(_unit_circle(n), axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        tu = np.where(d[:, 0] > 0, (hi[0] - cu) / d[:, 0], np.where(d[:, 0] < 0, (lo[0] - cu) / d[:, 0], np.inf))
        tv = np.where(d[:, 1] > 0, (hi[1] - cv) / d[:, 1], np.where(d[:, 1] < 0, (lo[1] - cv) / d[:, 1], np.inf))
    reach = np.minimum(tu, tv)
    outer = np.stack([cu + reach * d[:, 0], cv + reach * d[:, 1]], axis=1)
    # snap each projection onto the side it reached, so it lies on the rectangle exactly
    outer[:, 0] = np.where(tu <= tv, np.where(d[:, 0] > 0, hi[0], lo[0]), outer[:, 0])
    outer[:, 1] = np.where(tv < tu, np.where(d[:, 1] > 0, hi[1], lo[1]), outer[:, 1])
    corners = [(hi[0], hi[1]), (lo[0], hi[1]), (lo[0], lo[1]), (hi[0], lo[1])]
    tol = 1e-9 * max(hi[0] - lo[0], hi[1] - lo[1])
    in_sector: dict = {}
    for cu_, cv_ in corners:
        ang = math.atan2(cv_ - cv, cu_ - cu) % (2 * math.pi)
        k = int(ang // (2 * math.pi / n)) % n
        near = min(np.hypot(outer[k, 0] - cu_, outer[k, 1] - cv_),
                   np.hypot(outer[(k + 1) % n, 0] - cu_, outer[(k + 1) % n, 1] - cv_))
        if near > tol:
            in_sector.setdefault(k, []).append((ang, (cu_, cv_)))
    points = [tuple(p) for p in ring] + [tuple(p) for p in outer]
    tris = []
    for k in range(n):
        j = (k + 1) % n
        chain = [n + k] + [len(points) + i for i in range(len(in_sector.get(k, [])))] + [n + j]
        points += [c for _, c in sorted(in_sector.get(k, []))]
        for a, b in zip(chain, chain[1:]):
            tris.append((k, a, b))
        tris.append((k, n + j, j))
    v = _lift(np.array(points, dtype=np.float64), axis, coord)
    rect = _lift(np.array([[lo[0], lo[1]], [hi[0], lo[1]], [hi[0], hi[1]], [lo[0], hi[1]]], dtype=np.float64),
                 axis, coord)
    return v, np.array(tris, dtype=np.int64), np.concatenate([_loop_edges(v[:n]), _loop_edges(rect)])


def _cylinder_side(cx, cy, r, z0, z1, n):
    ring = _ring(cx, cy, r, n)
    v = np.vstack([np.column_stack([ring, np.full(n, float(z0))]), np.column_stack([ring, np.full(n, float(z1))])])
    k = np.arange(n)
    j = (k + 1) % n
    tris = np.concatenate([np.stack([k, j, n + j], axis=1), np.stack([k, n + j, n + k], axis=1)]).astype(np.int64)
    return v, tris, np.concatenate([_loop_edges(v[:n]), _loop_edges(v[n:])])


def _icosahedron():
    phi = (1 + math.sqrt(5)) / 2
    pts = []
    for a in (-1, 1):
        for b in (-phi, phi):
            pts += [(0, a, b), (a, b, 0), (b, 0, a)]
    pts = np.array(sorted(pts), dtype=np.float64)
    faces = []
    for i in range(12):
        for j in range(i + 1, 12):
            for k in range(j + 1, 12):
                if all(abs(np.linalg.norm(pts[p] - pts[q]) - 2) < 1e-9 for p, q in ((i, j), (j, k), (i, k))):
                    if np.dot(np.cross(pts[j] - pts[i], pts[k] - pts[i]), pts[i] + pts[j] + pts[k]) < 0:
                        j_, k_ = k, j
                    else:
                        j_, k_ = j, k
                    faces.append((i, j_, k_))
    return pts, faces


def _sphere(centre, r, f):
    """The icosahedral geodesic grid of frequency f: 10 f^2 + 2 vertices, 20 f^2 triangles, each vertex
    c + r v / |v| for v the grid point on the icosahedron's face."""
    pts, faces = _icosahedron()
    index: dict = {}
    raw = []

    def vertex(face, i, j):
        a, b, c = face
        w = {a: f - i - j, b: i, c: j}
        key = tuple(sorted((p, q) for p, q in w.items() if q))
        if key not in index:
            index[key] = len(raw)
            raw.append(sum(q * pts[p] for p, q in key) / f)
        return index[key]
    tris = []
    for face in faces:
        for i in range(f):
            for j in range(f - i):
                tris.append((vertex(face, i, j), vertex(face, i + 1, j), vertex(face, i, j + 1)))
                if j < f - i - 1:
                    tris.append((vertex(face, i + 1, j), vertex(face, i + 1, j + 1), vertex(face, i, j + 1)))
    raw = np.array(raw, dtype=np.float64)
    v = np.asarray(centre, dtype=np.float64) + r * raw / np.linalg.norm(raw, axis=1)[:, None]
    return v, np.array(tris, dtype=np.int64), np.zeros((0, 2, 3), dtype=np.float64)


# ----------------------------------------------------------------------------- sections

def _section(face: DisplayFace, a: int, at: int, length: float) -> list:
    kind = face._cut[0]
    if kind == "sphere":
        _, c, r = face._cut
        d = at - c[a]
        if abs(d) >= r:
            return []
        rho = math.sqrt(r * r - d * d)
        ua, va = (i for i in range(3) if i != a)
        ring = _lift(_ring(c[ua], c[va], rho, ring_segments(rho, length)), a, at)
        return list(_loop_edges(ring))
    if kind == "cylinder":
        _, cx, cy, r, z0, z1, n = face._cut
        if a == 2:
            if not z0 <= at <= z1:
                return []
            ring = _ring(cx, cy, r, n)
            return list(_loop_edges(np.column_stack([ring, np.full(n, float(at))])))
        c, other = (cx, cy) if a == 0 else (cy, cx)
        d = at - c
        if abs(d) > r:
            return []
        half = math.sqrt(r * r - d * d)
        out = []
        for w in sorted({other - half, other + half}):
            p, q = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
            p[a] = q[a] = float(at)
            p[1 - a] = q[1 - a] = w
            p[2], q[2] = float(z0), float(z1)
            out.append([p, q])
        return out
    if kind == "poly":                                  # a planar face of the general route
        return _poly_section(face, a, at)
    # a plane: a rectangle, a disc or an annulus
    _, axis, coord, lo, hi, circle = face._cut
    if axis == a:
        return []
    ua, va = (i for i in range(3) if i != axis)
    along = va if ua == a else ua
    k_at, k_along = (0, 1) if ua == a else (1, 0)
    if not lo[k_at] <= at <= hi[k_at]:
        return []
    spans = [(float(lo[k_along]), float(hi[k_along]))]
    if circle is not None:
        kind_c, centre, r = circle
        d = at - centre[k_at]
        chord = None
        if abs(d) < r:
            half = math.sqrt(r * r - d * d)
            chord = (centre[k_along] - half, centre[k_along] + half)
        if kind_c == "disc":
            spans = [chord] if chord else []
        elif chord:
            spans = [(spans[0][0], chord[0]), (chord[1], spans[0][1])]
    out = []
    for s0, s1 in spans:
        p, q = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
        p[axis] = q[axis] = float(coord)
        p[a] = q[a] = float(at)
        p[along], q[along] = s0, s1
        out.append([p, q])
    return out


# ----------------------------------------------------------------------------- the faces of each shape

class _Faces:
    def __init__(self, comp, length):
        self.comp, self.length, self.faces = comp, length, []
        self.dom = comp.domain

    def add(self, shape, names, minus, plus, area, segments, mesh, cut, extent):
        exterior = not minus or not plus or any(self.void(n) for n in minus + plus)
        tag = None
        if exterior:
            tag = next((n.split(".", 1)[1] for n in sorted(names) if n.startswith("domain.")), "void")
        axis = cut[1] if cut[0] in ("plane", "poly") else None
        coord = cut[2] if cut[0] in ("plane", "poly") else None
        v, t, e = mesh
        self.faces.append(DisplayFace(len(self.faces), shape, axis, coord, tuple(sorted(names)), tag, exterior,
                                      tuple(minus), tuple(plus), area, segments, v, t, e, cut, extent))

    def void(self, region):
        return region in self.voids

    def box_extent(self):
        return tuple((self.dom[k + "min"], self.dom[k + "max"]) for k in AXES)

    def domain_sides(self, slab: str, circle=None, end_names=None):
        """The six domain faces (four with a circle cut from the z faces: their annulus and disc)."""
        dom, box = self.dom, self.box_extent()
        for k, (axis, end) in enumerate(_SIDES):
            a = AXES.index(axis)
            coord = dom[axis + ("max" if end else "min")]
            ua, va = (i for i in range(3) if i != a)
            lo = (dom[AXES[ua] + "min"], dom[AXES[va] + "min"])
            hi = (dom[AXES[ua] + "max"], dom[AXES[va] + "max"])
            area_m = (hi[0] - lo[0]) / PM * ((hi[1] - lo[1]) / PM)
            inside, outside = (slab,), ()
            minus, plus = (outside, inside) if end == 0 else (inside, outside)
            extent = tuple((coord, coord) if i == a else box[i] for i in range(3))
            name = f"domain.{axis}{end}"
            if axis == "z" and circle is not None:
                (cx, cy, r, via), n = circle, ring_segments(circle[2], self.length)
                rm = r / PM
                disc_area = math.pi * rm * rm
                self.add("plane", [name], minus, plus, area_m - disc_area, n,
                         _annulus(a, coord, lo, hi, (cx, cy), r, n),
                         ("plane", a, coord, lo, hi, ("annulus", (cx, cy), r)), extent)
                vminus, vplus = ((), (via,)) if end == 0 else ((via,), ())
                dext = ((cx - r, cx + r), (cy - r, cy + r), (coord, coord))
                self.add("plane", [name, end_names[end]], vminus, vplus, disc_area, n,
                         _disc(a, coord, (cx, cy), r, n), ("plane", a, coord, lo, hi, ("disc", (cx, cy), r)), dext)
            else:
                self.add("plane", [name], minus, plus, area_m, 0, _rectangle(a, coord, lo, hi),
                         ("plane", a, coord, lo, hi, None), extent)

    def sphere(self, feature, minus, plus):
        d = feature.data
        c, r = (d["cx"], d["cy"], d["cz"]), d["r"]
        f = sphere_frequency(r, self.length)
        rm = r / PM
        self.add("sphere", [f"{feature.id}.surface"], minus, plus, 4 * math.pi * rm * rm, f, _sphere(c, r, f),
                 ("sphere", c, r), tuple((c[i] - r, c[i] + r) for i in range(3)))


def _pick(model: GeometryModel, component: str | None):
    """The component, picked and refused in ``display_complex3d``'s words."""
    comps = model.components
    if component is None:
        three = [n for n, c in comps.items() if c.dimension == "3d"]
        if len(three) != 1:
            raise GeometryError(f"name a 3d component: the model has {len(three)} ({three}); components "
                                f"{sorted(comps)}", path="geometry.components")
        component = three[0]
    if component not in comps:
        raise GeometryError(f"geometry.components.{component}: no component {component!r}; the model has "
                            f"{sorted(comps)}", path=f"geometry.components.{component}")
    comp = comps[component]
    if comp.dimension != "3d":
        raise GeometryError(f"geometry.components.{component}: component {component!r} is {comp.dimension}; "
                            "display_shapes3d takes a 3d component (2d and axisymmetric components go through "
                            "simcase.evaluate_geometry)", path=f"geometry.components.{component}.dimension")
    return comp


def display_shapes3d(model: GeometryModel, component: str | None = None) -> Display3D:
    """The display shape of a ``3d`` component whose cylinders or spheres are in a meshloom builder shape
    (C4 ``via_in_slab``, C5 ``sphere_in_box``, C1 ``sphere``, C11 ``nested_spheres``; experimental).

    ``model`` is what ``simcase.parse_geometry`` returns; ``component`` is picked as
    ``display_complex3d`` picks it. A component with no cylinder or sphere is refused by name
    (``E-CONTRACT``): ``display_complex3d`` draws it; one whose cylinders and spheres no builder takes is drawn by
    the general route (``geometry_curved3d``). It runs the checks of ``geometry_curved3d.analyse`` (their refusals
    are build_mesh3d's own), not build_mesh3d's mesh checks (the mesher tolerance, rule H1 on cylinder ends,
    pieces too small to mesh; Studio's check reports those in its ``mesh`` part), so it can draw what
    ``build_mesh3d`` refuses. Beyond ``analyse`` it refuses exactly these:

    - in build_mesh3d's code, path and words: a component whose every cell is void; two prism values that round
      to one double; a nested pair closer than the mesher tolerance (build's first pre-mesh refusal);
    - its own, ``E-CONTRACT`` at the component: more than ``DISPLAY_TRIANGLES`` triangles with every circle at
      ``COARSE_FLOOR`` sides or the fewest its nesting needs; more than ``NESTED_SIDES`` sides raised by nesting
      on one planar face; meshloom not installed; meshloom's compiled kernel not available; a planar face
      that meshloom's facet triangulation refuses both in absolute and in local coordinates;
    - its own, ``E-CONTRACT`` at the cylinder whose circle has the most sides on the face (at the component for
      a face without a circle, which no document reaches today): a planar face that, drawn in doubles, has a
      triangle turned over (the geometry lies too far from the origin for its details). A triangle the floats'
      spacing collapses to zero area is drawn.

    Its words equal build_mesh3d's when build has no earlier reason (build reads the mesh block first). It raises
    nothing but ``GeometryError``. It meshes nothing and changes nothing ``build_mesh3d`` does or refuses."""
    from . import geometry_builders3d as builders

    comp = _pick(model, component)
    if not builders.has_curved(comp):
        raise GeometryError(f"component {comp.name!r} holds no cylinder or sphere: display_shapes3d draws cylinders "
                            "and spheres in meshloom's builder shapes; simcase.display_complex3d draws boxes and "
                            "slab layers", path=f"geometry.components.{comp.name}", code="E-CONTRACT")
    if builders.builder_shape(comp) is None:            # general cylinders and spheres (slice 5-display)
        return _general_shapes(comp)
    shape, curved = builders.recognise(comp)
    dom, feats = comp.domain, comp.features
    span = [(dom[k + "max"] - dom[k + "min"]) / PM for k in AXES]
    box_m3 = span[0] * span[1] * span[2]
    diag = math.sqrt(sum((dom[k + "max"] - dom[k + "min"]) ** 2 for k in AXES))
    length = diag / 200
    out = _Faces(comp, length)
    bg = comp.background.get("material")
    regions = []                                   # (name, material, volume m^3), features first
    if shape == "via_in_slab":
        f = feats[curved[0]]
        d = f.data
        rm, lm = d["r"] / PM, (d["zmax"] - d["zmin"]) / PM
        v = math.pi * rm * rm * lm
        regions = [(f.region, f.material, v), ("background", bg, box_m3 - v)]
        out.voids = {n for n, m, _ in regions if m is None}
        out.domain_sides("background", (d["cx"], d["cy"], d["r"], f.region), (f"{f.id}.bottom", f"{f.id}.top"))
        n = ring_segments(d["r"], length)
        out.add("cylinder", [f"{f.id}.side"], ("background",), (f.region,), 2 * math.pi * rm * lm, n,
                _cylinder_side(d["cx"], d["cy"], d["r"], d["zmin"], d["zmax"], n),
                ("cylinder", d["cx"], d["cy"], d["r"], d["zmin"], d["zmax"], n),
                ((d["cx"] - d["r"], d["cx"] + d["r"]), (d["cy"] - d["r"], d["cy"] + d["r"]), (d["zmin"], d["zmax"])))
    elif shape in ("sphere_in_box", "sphere"):
        f = feats[curved[0]]
        rm = f.data["r"] / PM
        v = 4 * math.pi / 3 * rm ** 3
        regions = [(f.region, f.material, v), ("background", bg, box_m3 - v)]
        out.voids = {n for n, m, _ in regions if m is None}
        if shape == "sphere_in_box":
            out.domain_sides("background")
        out.sphere(f, ("background",), (f.region,))
    else:                                           # nested: outermost first, later wins
        radii = [feats[i].data["r"] / PM for i in curved] + [0.0]
        for k, i in enumerate(curved):
            regions.append((feats[i].region, feats[i].material, 4 * math.pi / 3 * (radii[k] ** 3 - radii[k + 1] ** 3)))
        regions.append(("background", bg, box_m3 - 4 * math.pi / 3 * radii[0] ** 3))
        out.voids = {n for n, m, _ in regions if m is None}
        for k, i in enumerate(curved):
            outside = "background" if k == 0 else feats[curved[k - 1]].region
            out.sphere(feats[i], (outside,), (feats[i].region,))
    faces = tuple(out.faces)
    shown = []
    for name, material, volume in regions:
        on = tuple(f.index for f in faces if name in f.minus or name in f.plus)
        shown.append(DisplayRegion(name, material, material is None, volume, on))
    return Display3D(comp.name, shape, dict(dom), length, faces, tuple(shown))


# ----------------------------------------------------------------------------- general cylinders and spheres
#
# Stage 5, slice 5-display: a component with cylinders or spheres in no builder shape is drawn from its exact
# CurvedComplex3D (geometry_curved3d), one display face per complex face, in the complex's order (so the
# mesh's face ids, the complex's, are the display's), by the same rule: circles as the inscribed n-gon of
# ring_segments, spheres as the geodesic grid of sphere_frequency, every vertex on its exact surface. A planar
# face is its exact polygon (straight edges exact, circles as n-gons) triangulated by meshloom's
# constrained Delaunay triangulation of a facet.

_PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494459")


def _one_minus_cos(x: Decimal) -> Decimal:
    """1 - cos(x) = 2 sin^2(x / 2) for 0 < x <= pi / 3, by its Taylor series at 60 digits."""
    h = x / 2
    term, total, k = h, h, 1
    while abs(term) > Decimal(10) ** -70:
        term *= -h * h / ((2 * k) * (2 * k + 1))
        total += term
        k += 1
    return 2 * total * total


def nested_minimum(o, i, tolerance) -> tuple:
    """(n_min, gap) of a nested pair decided on the exact pm integers, or None when i is not strictly inside o:
    strict nesting is (r_o - r_i)^2 > dx^2 + dy^2. The pair cannot be drawn (``n_min`` None) exactly when its gap
    g = r_o - r_i - sqrt(dx^2 + dy^2) is below ``tolerance`` (the float compared exactly). Otherwise ``gap`` is an
    exact lower bound of g, (R^2 - D) / (R + isqrt(D) + 1) with R = r_o - r_i and D = dx^2 + dy^2 (the exact g
    when D is a square), positive for every nested pair; n_min is the smallest n whose sagitta
    r_o (1 - cos(pi / n)) is at most gap / 2, so the outer circle's inscribed n-gon clears the inner circle by at
    least g / 2. With g at build_mesh3d's mesher tolerance (3e-8 of the diagonal) n_min ~ pi sqrt(r_o / g) stays
    below about 12,900."""
    dx, dy = i.cx - o.cx, i.cy - o.cy
    D, R = dx * dx + dy * dy, o.r - i.r
    if R <= 0 or R * R <= D:
        return None
    root = math.isqrt(D)
    gap = Fraction(R - root) if root * root == D else Fraction(R * R - D, R + root + 1)
    t = R - Fraction(tolerance)                        # g < tolerance  <=>  R - tolerance < sqrt(D)
    if t <= 0 or t * t < D:
        return (None, gap)
    with localcontext() as ctx:
        ctx.prec = 60
        ctx.rounding = ROUND_FLOOR
        half = Decimal(gap.numerator) / Decimal(gap.denominator) / 2      # rounded down: still a lower bound
        r = Decimal(o.r)
        n = max(3, int(math.pi * math.sqrt(o.r / float(gap))) - 2)
        while r * _one_minus_cos(_PI / n) > half:
            n += 1
        while n > 3 and r * _one_minus_cos(_PI / (n - 1)) <= half:
            n -= 1
    return (n, gap)


def nested_segments(cyls, length, tolerance=0, why=None) -> tuple:
    """(n by circle, nested minimum by circle, undrawable pairs) of the general route's cylinder circles
    (cx, cy, r): the rule's n, raised to a nested pair's outer circle's ``nested_minimum``; the minimum (0 for a
    circle that holds no nested circle) wins over any lowering. Only pairs whose z ranges share a plane count.
    The undrawable pairs are those whose gap is below ``tolerance``. ``why``, a dict, receives by circle the
    pair that sets its minimum: (outer name, inner name, gap pm)."""
    why = {} if why is None else why
    rule = {(c.cx, c.cy, c.r): ring_segments(c.r, length) for c in cyls}
    minimum = dict.fromkeys(rule, 0)
    why.clear()
    undrawable = []
    for o in cyls:
        for i in cyls:
            if i is o or i.r >= o.r or max(o.z0, i.z0) > min(o.z1, i.z1):
                continue
            found = nested_minimum(o, i, tolerance)
            if found is None:
                continue
            n, gap = found
            if n is None:
                undrawable.append((o, i, gap))
                continue
            key = (o.cx, o.cy, o.r)
            if n > minimum[key]:
                minimum[key] = n
                why[key] = (o.f.name, i.f.name, gap)
    return {k: max(rule[k], minimum[k]) for k in rule}, minimum, undrawable


_FACE_CACHE: OrderedDict = OrderedDict()               # the drawn planar faces, least recently used first
FACE_CACHE_SIZE = 64
FACE_CACHE_BYTES = 64 * 2 ** 20                        # the cached arrays' bytes, at most
_FACE_LOCK = threading.Lock()                          # every read, write and eviction of the cache
FACE_CACHE_VERTICES = 256                              # faces with fewer loop vertices are cheap: not cached


def _polygon_face(axis, coord, loops, length, segments=None):
    """(vertices pm, triangles, edges) of a planar face whose loops are pm point lists and circles
    ("circle", cu, cv, r): the outer loop first, then holes. ``segments`` gives a circle's n by (cu, cv, r)
    (``nested_segments``); else the rule's.

    Cached by what the drawing depends on and nothing else: the plane (axis, coord), the exact loops in
    order and each circle's n. Region names, provenance, sides and areas are not drawn, so two faces equal
    in those keys draw the same; the cached arrays are read-only. One lock guards every read, write and eviction
    (Studio draws from a thread pool); the cache holds at most ``FACE_CACHE_SIZE`` faces and
    ``FACE_CACHE_BYTES`` of arrays, least recently used out first. Only faces of at least
    ``FACE_CACHE_VERTICES`` loop vertices are kept (the costly ones: a component has hundreds of small faces,
    which would push them out of the 64 entries)."""
    ns = tuple((segments or {}).get(lp[1:]) or ring_segments(lp[3], length) if lp[0] == "circle" else 0
               for lp in loops)
    key = (axis, coord, tuple(tuple(lp) if lp[0] == "circle" else tuple(tuple(p) for p in lp) for lp in loops), ns)
    with _FACE_LOCK:
        hit = _FACE_CACHE.get(key)
        if hit is not None:
            _FACE_CACHE.move_to_end(key)
            return hit
    out = _draw_polygon_face(axis, coord, loops, ns)    # drawn outside the lock
    if sum(ns) + sum(len(lp) for lp in loops if lp[0] != "circle") < FACE_CACHE_VERTICES:
        return out
    for arr in out[:3]:
        arr.setflags(write=False)
    size = sum(a.nbytes for a in out[:3])
    if size > FACE_CACHE_BYTES:
        return out
    with _FACE_LOCK:
        _FACE_CACHE[key] = out
        _FACE_CACHE.move_to_end(key)
        held = sum(sum(a.nbytes for a in e[:3]) for e in _FACE_CACHE.values())
        while len(_FACE_CACHE) > FACE_CACHE_SIZE or held > FACE_CACHE_BYTES:
            _, old = _FACE_CACHE.popitem(last=False)
            held -= sum(a.nbytes for a in old[:3])
    return out


def _clear_face_cache() -> None:
    """Empty the planar-face cache (tests)."""
    with _FACE_LOCK:
        _FACE_CACHE.clear()


class _Untriangulable(ValueError):
    """meshloom's facet triangulation refused a planar face in absolute and in local coordinates."""


class _Folded(ValueError):
    """A drawn planar face has a triangle of negative orientation on its drawn float vertices."""


_ORIENT_BOUND = (3.0 + 16.0 * 2.0 ** -53) * 2.0 ** -53     # Shewchuk's ccwerrboundA: |det| above it has its sign


def _negative_triangles(uv: np.ndarray, tris: np.ndarray) -> int:
    """How many triangles of ``tris`` turn clockwise on the 2D float points ``uv``, decided exactly: the float
    determinant where its error bound settles the sign, else the exact determinant of the same floats."""
    if len(tris) == 0:
        return 0
    a, b, c = uv[tris[:, 0]], uv[tris[:, 1]], uv[tris[:, 2]]
    left = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1])
    right = (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
    det = left - right
    sure = np.abs(det) > _ORIENT_BOUND * (np.abs(left) + np.abs(right))
    bad = int(np.count_nonzero(sure & (det < 0)))
    for k in np.flatnonzero(~sure):
        (ax, ay), (bx, by), (cx, cy) = ([Fraction(float(t)) for t in p] for p in (a[k], b[k], c[k]))
        bad += (bx - ax) * (cy - ay) - (by - ay) * (cx - ax) < 0
    return bad


def _draw_polygon_face(axis, coord, loops, ns):
    """(vertices pm, triangles, edges, the largest circle n) of a planar face: its loops' points and n-gons in
    float pm, triangulated by meshloom from those floats in m. Far from the origin the floats round to the
    coordinate's spacing (512 pm at 4e18 pm), which can make a near-wall n-gon cross the circle it holds; when
    the triangulation refuses the loops so, it is made again from the same points taken relative to an exact
    integer origin (the middle of the loops' extent) before they go to floats, which keeps the face's own scale.
    The vertices stay the absolute floats. A face refused both ways raises ``_Untriangulable``. The face is then
    checked as drawn: every triangle's orientation on the drawn float vertices, decided exactly; a face with a
    triangle of negative orientation (folded over, where the floats' spacing is coarser than its details) raises
    ``_Folded``."""
    from meshloom._core import triangulate_facet
    ua, va = (i for i in range(3) if i != axis)
    ext = _loops_extent(axis, coord, loops)
    ou, ov = ((ext[k][0] + ext[k][1]) // 2 for k in (ua, va))
    rings, local, n_used = [], [], 0
    for j, lp in enumerate(loops):
        if lp[0] == "circle":
            _, cu, cv, r = lp
            n = ns[j]
            n_used = max(n_used, n)
            ring, near = _ring(cu, cv, r, n), _ring(cu - ou, cv - ov, r, n)
        else:
            ring = np.array([(p[ua], p[va]) for p in lp], dtype=np.float64)
            near = np.array([(p[ua] - ou, p[va] - ov) for p in lp], dtype=np.float64)
        area2 = float(np.sum(near[:, 0] * np.roll(near[:, 1], -1) - np.roll(near[:, 0], -1) * near[:, 1]))
        if (area2 < 0) == (j == 0):                    # outer counter-clockwise, holes clockwise
            ring, near = ring[::-1], near[::-1]
        rings.append(ring)
        local.append(near)
    uv = np.vstack(rings)
    start = np.cumsum([0] + [len(r) for r in rings])
    parts = [np.arange(start[k], start[k + 1]) for k in range(len(rings))]
    try:
        tris, _ = triangulate_facet(np.column_stack([uv / PM, np.zeros(len(uv))]), parts)
    except ValueError:
        try:
            tris, _ = triangulate_facet(np.column_stack([np.vstack(local) / PM, np.zeros(len(uv))]), parts)
        except ValueError as e:
            raise _Untriangulable(str(e)) from None
    tris = np.asarray(tris, dtype=np.int64)
    if _negative_triangles(uv, tris):
        raise _Folded()
    v = _lift(uv, axis, coord)
    edges = np.concatenate([_loop_edges(v[start[k]:start[k + 1]]) for k in range(len(rings))])
    return v, tris, edges, n_used


def _poly_section(face, a, at):
    """The segments where the line ``a = at`` meets a planar face of the general route: the closed face, as
    the union of the chords of the two half-open even-odd rules over its straight edges (a vertex on the
    line counted above, then below: the chords just beside the line on either side, so an edge lying on the
    line is its own segment) and circles (exact chord ends; a tangent circle cuts nothing)."""
    _, axis, coord, loops = face._cut
    if axis == a:
        return []
    ua, va = (i for i in range(3) if i != axis)
    k_at = 0 if ua == a else 1
    along = va if ua == a else ua
    spans = []
    for above in (False, True):
        cross = []
        for lp in loops:
            if lp[0] == "circle":
                _, cu, cv, r = lp
                c_at, c_al = (cu, cv) if k_at == 0 else (cv, cu)
                d = at - c_at
                if abs(d) < r:
                    half = math.sqrt(r * r - d * d)
                    cross += [c_al - half, c_al + half]
                continue
            pts = [(p[ua], p[va]) for p in lp]
            for (p0, p1) in zip(pts, pts[1:] + pts[:1]):
                u0, u1 = p0[k_at], p1[k_at]
                if ((u0 >= at) != (u1 >= at)) if above else ((u0 > at) != (u1 > at)):
                    w0, w1 = p0[1 - k_at], p1[1 - k_at]
                    cross.append(w0 + (w1 - w0) * (at - u0) / (u1 - u0))
        cross.sort()
        spans += [(s0, s1) for s0, s1 in zip(cross[::2], cross[1::2]) if s1 > s0]
    merged = []
    for s0, s1 in sorted(spans):
        if merged and s0 <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], s1))
        else:
            merged.append((s0, s1))
    out = []
    for s0, s1 in merged:
        p, q = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
        p[axis] = q[axis] = float(coord)
        p[a] = q[a] = float(at)
        p[along], q[along] = float(s0), float(s1)
        out.append([p, q])
    return out


def _loop_counts(loops, segments, length):
    """(vertices, holes) of a planar face's loops with the circles' n from ``segments``."""
    v = sum((segments.get(lp[1:]) or ring_segments(lp[3], length)) if lp[0] == "circle" else len(lp) for lp in loops)
    return v, len(loops) - 1


def _estimate(plan, segments, length) -> int:
    """The triangles the display draws: a planar face V + 2H - 2 (its CDT adds no point), a cylinder piece 2n,
    a sphere 20 f^2."""
    total = 0
    for kind, data in plan:
        if kind == "plane":
            v, h = _loop_counts(data, segments, length)
            total += v + 2 * h - 2
        elif kind == "cylinder":
            total += 2 * segments[data]
        else:
            total += 20 * data ** 2
    return total


def _capped(rule: dict, nested: dict, cap: int | None) -> dict:
    return dict(rule) if cap is None else {k: max(min(rule[k], cap), nested[k]) for k in rule}


def _general_shapes(comp) -> Display3D:
    """The display shape of a general curved component (``geometry_curved3d``): its exact complex, drawn.

    Over the budget (``DISPLAY_TRIANGLES``) every circle's n is lowered under one cap N, the largest in
    [``COARSE_FLOOR``, 256] that brings the estimate within it (a nested pair's minimum still wins); still over at
    the floor, the component is refused (``E-CONTRACT``)."""
    from . import geometry_curved3d as curved
    A, cx = curved.analyse(comp, {"controls": [], "size": None, "element_count_limit": 0})
    # what cannot be drawn is refused in build_mesh3d's own words (it refuses both too): nothing to draw, and
    # two prism values that round to one double (their faces collapse); build's other mesh checks are not run
    # here (Studio's check reports them in its ``mesh`` part), so the display draws what they refuse
    if not cx._meshed:
        raise GeometryError(f"component {comp.name!r} has nothing to mesh: every cell is void (material null)",
                            path=f"geometry.components.{comp.name}")
    from . import geometry_engine3d as engine
    engine._check_rounding(A.cx0, comp)
    try:
        import meshloom
    except ModuleNotFoundError:
        raise GeometryError(f"component {comp.name!r}: drawing its planar faces needs meshloom, which is not "
                            "installed (build it from source: packages/meshloom of github.com/fieldalgo/openphysics)", path=f"geometry.components.{comp.name}",
                            code="E-CONTRACT") from None
    if not meshloom.kernel_available():                # planar faces need meshloom's facet triangulation
        raise GeometryError(f"component {comp.name!r}: drawing its planar faces needs meshloom's compiled kernel, "
                            "which is not available here (meshloom.kernel_available() is False)",
                            path=f"geometry.components.{comp.name}", code="E-CONTRACT")
    A = cx.analysis
    dom = comp.domain
    diag = math.sqrt(sum((dom[k + "max"] - dom[k + "min"]) ** 2 for k in AXES))
    length = diag / 200
    out = _Faces(comp, length)
    out.voids = {c.region for c in cx.cells if c.void}
    cyl = {c.i: c for c in A.cyls}
    sph = {s.i: s for s in A.sphs}
    plan = []                                          # (kind, data) per complex face, for the estimate
    for f in cx.faces:
        if f.kind == "cylinder":
            c = cyl[f.feature]
            plan.append(("cylinder", (c.cx, c.cy, c.r)))
        elif f.kind == "sphere":
            plan.append(("sphere", sphere_frequency(sph[f.sphere].r, length)))
        else:
            loops = []
            for lp in f.loops:
                if isinstance(lp, tuple):
                    d0 = A.columns[lp[1]][0]
                    loops.append(("circle", d0.cx, d0.cy, d0.r))
                else:
                    loops.append(lp)
            for k, _z in f.holes:
                d0 = A.columns[k][0]
                loops.append(("circle", d0.cx, d0.cy, d0.r))
            plan.append(("plane", loops))
    from .geometry_document import MESHER_RELATIVE_TOLERANCE
    why: dict = {}
    full, nested, undrawable = nested_segments(A.cyls, length, MESHER_RELATIVE_TOLERANCE * diag, why)
    if undrawable:                                     # a nested pair below the mesher tolerance: build refuses it,
        _build_refusal(A, comp)                        # so the display gives build's first refusal, in its words;
        full, nested, _ = nested_segments(A.cyls, length, 0, why)        # if none does, every nested pair has a
        # positive gap lower bound and is drawn at its n (the face bound and the budget below still apply)
    rule = {k: ring_segments(k[2], length) for k in full}
    for f, (kind, data) in zip(cx.faces, plan):     # the work bound: sides that nesting raised, per face
        # (a nested minimum is never lowered, so this is decided before the budget)
        if kind != "plane":
            continue
        raised = [lp[1:] for lp in data if lp[0] == "circle" and nested[lp[1:]] > rule[lp[1:]]]
        total = sum(full[k] for k in raised)
        if total > NESTED_SIDES:
            key = max(raised, key=lambda k: full[k])
            big, small, gap = why[key]
            raise GeometryError(f"component {comp.name!r}: face {', '.join(sorted(f.provenance))} has circles that "
                                f"nesting raises to {total} sides in all (the most: {big!r} at {full[key]} sides for "
                                f"{small!r} {_length(gap, comp)} from its wall); display_shapes3d draws at most "
                                f"{NESTED_SIDES} such sides on one face", path=f"geometry.components.{comp.name}",
                                code="E-CONTRACT")
    nseg, coarsened = full, None
    estimate = _estimate(plan, nseg, length)
    if estimate > DISPLAY_TRIANGLES:
        lo, hi = COARSE_FLOOR, SEGMENTS[1]
        if _estimate(plan, _capped(rule, nested, lo), length) > DISPLAY_TRIANGLES:
            est = _estimate(plan, _capped(rule, nested, lo), length)
            fewest = f"with every circle at {COARSE_FLOOR} sides"
            if any(nested[k] > COARSE_FLOOR for k in nested):
                key = max(nested, key=lambda k: nested[k])
                big, small, gap = why[key]
                fewest += (f" or at the fewest its nesting needs (the most: {big!r} at {nested[key]} sides, for "
                           f"{small!r} {_length(gap, comp)} from its wall)")
            raise GeometryError(f"component {comp.name!r}: the display would draw about {est} triangles {fewest} "
                                "(planar faces V + 2H - 2, cylinder pieces 2n, spheres 20 f^2); display_shapes3d "
                                f"draws at most {DISPLAY_TRIANGLES}", path=f"geometry.components.{comp.name}",
                                code="E-CONTRACT")
        while lo < hi:                                 # the largest cap within the budget
            mid = (lo + hi + 1) // 2
            if _estimate(plan, _capped(rule, nested, mid), length) <= DISPLAY_TRIANGLES:
                lo = mid
            else:
                hi = mid - 1
        nseg, coarsened = _capped(rule, nested, lo), lo
    for f, (kind, data) in zip(cx.faces, plan):
        minus = () if f.minus is None else (f.minus.region,)
        plus = () if f.plus is None else (f.plus.region,)
        area = (float(f.area[0]) + float(f.area[1]) * math.pi) / PM ** 2
        if kind == "cylinder":
            c = cyl[f.feature]
            n = nseg[data]
            za, zb = f.z
            out.add("cylinder", f.provenance, minus, plus, area, n, _cylinder_side(c.cx, c.cy, c.r, za, zb, n),
                    ("cylinder", c.cx, c.cy, c.r, za, zb, n),
                    ((c.cx - c.r, c.cx + c.r), (c.cy - c.r, c.cy + c.r), (za, zb)))
        elif kind == "sphere":
            s = sph[f.sphere]
            out.add("sphere", f.provenance, minus, plus, area, data, _sphere(s.c, s.r, data), ("sphere", s.c, s.r),
                    tuple((s.c[i] - s.r, s.c[i] + s.r) for i in range(3)))
        else:
            loops = data
            try:
                v, t, e, n = _polygon_face(f.axis, f.coord, loops, length, nseg)
            except _Untriangulable as err:
                raise GeometryError(f"component {comp.name!r}: face {', '.join(sorted(f.provenance))} cannot be "
                                    f"triangulated for display in absolute or in local coordinates ({err})",
                                    path=f"geometry.components.{comp.name}", code="E-CONTRACT") from None
            except _Folded:
                circles = [lp[1:] for lp in loops if lp[0] == "circle"]
                if not circles:                        # a face of straight edges only: beside a general cylinder
                    # only boxes, slab layers and rect extrudes are taken, so no document reaches this today
                    raise GeometryError(f"component {comp.name!r}: face {', '.join(sorted(f.provenance))} lies too "
                                        "far from the origin for its details in doubles and would be drawn folded. "
                                        "Move the geometry toward the origin or use a smaller length unit.",
                                        path=f"geometry.components.{comp.name}", code="E-CONTRACT") from None
                key = max(circles, key=lambda k: (nseg.get(k) or ring_segments(k[2], length), k[2]))
                c = next(c for c in A.cyls if (c.cx, c.cy, c.r) == key)
                raise GeometryError(f"component {comp.name!r}: cylinder {c.f.name!r} lies too far from the origin for "
                                    f"its details in doubles: face {', '.join(sorted(f.provenance))} would be drawn "
                                    "folded. Move the geometry toward the origin or use a smaller length unit.",
                                    path=f"geometry.components.{comp.name}.features[{c.i}]", code="E-CONTRACT") from None
            ext = _loops_extent(f.axis, f.coord, loops)
            out.add("plane", f.provenance, minus, plus, area, n, (v, t, e), ("poly", f.axis, f.coord, loops), ext)
    faces = tuple(out.faces)
    shown = []
    for c in cx.cells:
        a, b = cx.volumes.get(c.region, (0, 0))
        volume = float(a) / PM ** 3 + float(b) / PM ** 3 * math.pi
        on = tuple(f.index for f in faces if c.region in f.minus or c.region in f.plus)
        shown.append(DisplayRegion(c.region, c.material, c.void, volume, on))
    return Display3D(comp.name, "general", dict(dom), length, faces, tuple(shown),
                     feature_volumes=dict(cx.feature_volumes), coarsened=coarsened)


def _length(pm, comp) -> str:
    """A length in the component's unit, as the refusals write it."""
    from fractions import Fraction
    return f"{float(Fraction(pm) / comp.pm_per_unit):.6g} {comp.length_unit}"


def _build_refusal(A, comp) -> None:
    """build_mesh3d's pre-mesh checks in its order (geometry_curved3d.prepare): its first refusal, raised. Run only
    for a component the display cannot draw (a nested pair below the mesher tolerance), so the display then
    refuses in build's code, path and words. Build measures the gaps in floats; if none of its checks refuses,
    the pair is drawn at the n of its exact gap's lower bound."""
    from . import geometry_curved3d as curved
    from . import geometry_engine3d as engine
    engine._check_rounding(A.cx0, comp)
    curved._check_rounding(A)
    curved._check_clearance(A)
    engine._check_small_pieces(A.cx0, comp)


def _loops_extent(axis, coord, loops) -> tuple:
    """A planar face's exact extent (pm) per axis from its loops: points, and circles to c +- r."""
    ua, va = (i for i in range(3) if i != axis)
    lo, hi = [math.inf] * 3, [-math.inf] * 3
    for lp in loops:
        if lp[0] == "circle":
            _, cu, cv, r = lp
            for i, c in ((ua, cu), (va, cv)):
                lo[i], hi[i] = min(lo[i], c - r), max(hi[i], c + r)
        else:
            for p in lp:
                for i in (ua, va):
                    lo[i], hi[i] = min(lo[i], p[i]), max(hi[i], p[i])
    lo[axis] = hi[axis] = coord
    return tuple((lo[i], hi[i]) for i in range(3))
