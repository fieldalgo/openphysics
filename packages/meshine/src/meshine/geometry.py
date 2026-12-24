# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Planar domain description: named material regions bounded by polygons and circles.

A ``Domain`` is a set of regions that tile the area to be meshed. Each region
is a simple outer loop plus optional hole loops; a loop is either a polygon
(vertex list) or a ``Circle``. Regions may share edges and touch at
T-junctions — the domain resolves those into a single conforming set of
segments, which is what the mesher constrains.

Every geometric tolerance here is dimensionless and is scaled by the input's
own extent. meshine is never told what a length is: the same waveguide is 4.0
written in micrometres and 4e-6 written in metres, and an absolute tolerance
quietly means something different in each. See ``MERGE_EPS``, ``PARAM_EPS`` and
``SNAP_EPS``.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
import math

import numpy as np

Point2 = tuple[float, float]

#: Two points closer than ``MERGE_EPS`` times the diagonal of the input's bounding box
#: are the same point. Dimensionless on purpose: an absolute merge distance is a
#: statement about the unit the caller writes in. Measured, the absolute 1e-9 this
#: replaces was *half the domain* for a 220 nm device written in kilometres, so every
#: vertex collapsed onto one and the build died with "zero-length edge in input polygon".
MERGE_EPS = 1e-9

#: How far along a segment, as a fraction of that segment's own length, a point must sit
#: to count as strictly inside it. A separate constant from ``MERGE_EPS`` because a
#: position along a segment is dimensionless while a merge distance is a length: one
#: constant cannot carry both dimensions and still be right under a change of unit.
PARAM_EPS = 1e-9

#: An input edge shorter than ``SNAP_EPS`` times the diagonal is removed where ``build``
#: can do so without changing the topology: an end vertex that has exactly two segments,
#: with the same owners and the same curve, is dropped and the two become one segment.
#: That moves the boundary by less than the edge's length. The end where the boundary bends
#: less goes first, so a corner next to a collinear vertex stays, and a vertex whose removal
#: would change a boundary name (a corner of ``box_sides``) is kept. Polygon clipping leaves
#: such edges where a cut passes within a rounding error of a vertex: simcase's thermal
#: region example, with its heater circle moved to cross a side at 45 degrees, has one of
#: 1.4e-8 of the diagonal.
#: Refinement has to reach an edge's own scale, and there Qhull leaves points out of the
#: triangulation. Measured before this constant existed, the shortest edges that meshed
#: were 4.5e-8 of the diagonal next to a 90-degree corner, 7.1e-8 in the middle of a side,
#: and 1.4e-7 and 1.7e-7 at a 45-degree corner; edges of 4e-8 and shorter never finished in
#: any of the seven layouts tried. 3e-8 stays below every edge that meshed, so those meshes
#: do not change. An edge between 3e-8 and the limit of its layout ends with the
#: unresolved-point error of ``generate`` (measured from 3.5e-8 to 1.5e-7).
SNAP_EPS = 3e-8

#: ``Domain._register`` searches its grid only for coordinates within this many grid cells of
#: the origin, where dividing by the cell width moves a point by under 2**-13 of a cell.
_GRID_LIMIT = 2.0 ** 40


class MeshInputError(ValueError):
    """``Domain.build`` or ``generate`` refuses the domain's geometry; the message says where and
    why. A ``ValueError``, so a caller that catches ``ValueError`` still catches it. Argument
    checks (the numbers given to ``Circle``, ``rectangle``, ``Domain``, ``Domain.add_region`` and
    ``generate``) stay plain ``ValueError``, or ``TypeError`` for text."""


# -- argument checks ---------------------------------------------------------
#
# The rule of the public numbers across openphysics (``gmshio.geo``, galerkin): a number is a
# Python or NumPy integer or float. Text raises ``TypeError``; booleans, complex numbers,
# arrays, ``None``, NaN, infinities and values out of range raise ``ValueError`` naming the
# function, the argument and its range. meshine must not import gmshio (Gmsh is GPL and stays
# isolated), so these are meshine's own copies of ``gmshio.geo._number`` and its helpers.

def _is_real(value) -> bool:
    """A Python or NumPy integer or float, not a boolean."""
    return (not isinstance(value, (bool, np.bool_))
            and isinstance(value, (int, float, np.integer, np.floating)))


def _real(function: str, name: str, value, wanted: str, bounds: str, ok) -> float:
    """``value`` as a float when it is a Python or NumPy real number and ``ok(float)`` holds;
    every ``ok`` here is false for NaN."""
    if isinstance(value, (str, bytes)):
        raise TypeError(f"{function}: {name} must be {wanted}, not text; got {value!r}")
    message = (f"{function}: {name} must be {wanted}{bounds} given as a Python or NumPy "
               f"integer or float; got {value!r}")
    if not _is_real(value):
        raise ValueError(message)
    try:
        number = float(value)
    except OverflowError:                       # a Python int beyond the float range
        raise ValueError(message) from None
    if not ok(number):
        raise ValueError(message)
    return number


def _length(function: str, name: str, value, *, zero: bool = False) -> float:
    """A finite length, size or fraction above zero (at or above zero with ``zero=True``)."""
    if zero:
        return _real(function, name, value, "a finite non-negative real number",
                     f" (0 <= {name} < inf)", lambda x: 0.0 <= x < float("inf"))
    return _real(function, name, value, "a finite positive real number",
                 f" (0 < {name} < inf)", lambda x: 0.0 < x < float("inf"))


def _count(function: str, name: str, value, low: int) -> int:
    """A Python or NumPy integer, not a boolean, at or above ``low``."""
    if isinstance(value, (str, bytes)):
        raise TypeError(f"{function}: {name} must be an integer, not text; got {value!r}")
    if (isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer))
            or value < low):
        raise ValueError(f"{function}: {name} must be an integer ({name} >= {low}) given as a "
                         f"Python or NumPy integer; got {value!r}")
    return int(value)


def _coordinate(function: str, what: str, x) -> float:
    """One coordinate of ``what``: a finite Python or NumPy real number."""
    if isinstance(x, (str, bytes)):
        raise TypeError(f"{function}: {what} must be finite real numbers, not text; got {x!r}")
    message = (f"{function}: {what} must be finite real numbers given as Python or NumPy "
               f"integers or floats; got {x!r}")
    if not _is_real(x):
        raise ValueError(message)
    try:
        number = float(x)
    except OverflowError:                       # a Python int beyond the float range
        raise ValueError(message) from None
    if not np.isfinite(number):
        raise ValueError(message)
    return number


def _check_loop(function: str, region: str, loop) -> None:
    """Refuse a polygon loop whose coordinates are not finite real numbers.

    Only the numbers are checked here; a loop that is not an (n >= 3, 2) array is the
    domain's geometry and ``Domain.build`` refuses it with ``MeshInputError``, as before.
    """
    what = f"the coordinates of region {region!r}"
    if isinstance(loop, (str, bytes)):
        raise TypeError(f"{function}: {what} must be finite real numbers, not text; got {loop!r}")
    if isinstance(loop, np.ndarray) and loop.dtype.kind in "iuf":
        if loop.dtype.kind == "f" and not np.isfinite(loop).all():
            _coordinate(function, what, loop[~np.isfinite(loop)][0])
        return
    try:
        cells = np.asarray(loop, dtype=object)
    except (TypeError, ValueError):             # not a sequence, or a ragged one: build refuses it
        return
    if cells.ndim != 2 or cells.shape[1] != 2:
        return
    for x in cells.flat:
        _coordinate(function, what, x)


#: Working precision, in bits after the binary point, of the fixed-point integers that
#: ``_sin_cos`` and ``_distance`` compute with before their one correctly rounded step to a
#: double. Python integers are exact, and int / int rounds correctly, so the result is the
#: same on every platform; libm's sin, cos and hypot differ by an ulp between platforms.
_FIXED_BITS = 192


def _fixed_pi(bits: int) -> int:
    """pi * 2**bits, truncated, from Machin's formula in integers (32 guard bits)."""
    one = 1 << (bits + 32)

    def arctan_inverse(x: int) -> int:
        total, power, k, x2 = 0, one // x, 1, x * x
        while power:
            total += power // k if k % 4 == 1 else -(power // k)
            power //= x2
            k += 2
        return total

    return (16 * arctan_inverse(5) - 4 * arctan_inverse(239)) >> 32


_HALF_PI_FIXED = _fixed_pi(_FIXED_BITS + 1) // 4                # pi/2 * 2**_FIXED_BITS


def _to_double(value: int) -> float:
    """value * 2**-_FIXED_BITS rounded once, correctly, to the nearest double."""
    return value / (1 << _FIXED_BITS)


def _sin_cos(angle: float) -> tuple[float, float]:
    """(sin, cos) of a double, each correctly rounded, from integer arithmetic only: the same
    bits on every platform.

    The angle is reduced to r in [-pi/4, pi/4] by the nearest multiple q of pi/2, the Taylor
    series of sin r and cos r are summed in fixed point with 2**-192 units, and the quadrant
    is applied by exact sign changes and swaps. Error bound, in units of 2**-192: the angle
    and pi/2 are truncated (under 1 + |q|), r*r is truncated (1), each term is truncated
    (under 2, about 25 terms per series: they reach zero below degree 55, since
    (pi/4)**55 / 55! < 2**-192), and the series stops at the first term that truncates to
    zero, so the alternating tail is under 1. In all, under 60 + |q| units, below 2**-185 for
    |angle| < 100. One int / int then rounds the fixed-point value correctly; the result is
    the correctly rounded sine or cosine unless the exact value lies within that bound of a
    halfway point between two doubles. No floating-point operation is involved, so there is
    no fused multiply-add or extended precision to vary between platforms."""
    num, den = float(angle).as_integer_ratio()
    x = (num << _FIXED_BITS) // den if num >= 0 else -((-num << _FIXED_BITS) // den)
    q = (2 * x + _HALF_PI_FIXED) // (2 * _HALF_PI_FIXED)
    r = x - q * _HALF_PI_FIXED
    r2 = (r * r) >> _FIXED_BITS
    sine, term, k = 0, r, 1
    while term:
        sine += term
        term = -((term * r2) >> _FIXED_BITS) // ((k + 1) * (k + 2))
        k += 2
    cosine, term, k = 0, 1 << _FIXED_BITS, 0
    while term:
        cosine += term
        term = -((term * r2) >> _FIXED_BITS) // ((k + 1) * (k + 2))
        k += 2
    s, c = ((sine, cosine), (cosine, -sine), (-sine, -cosine), (-cosine, sine))[q % 4]
    return _to_double(s), _to_double(c)


def _distance(dx: float, dy: float) -> float:
    """sqrt(dx**2 + dy**2) correctly rounded, from exact integers (``math.isqrt``) and one
    correctly rounded division: the same on every platform, which libm's hypot is not."""
    (a, b), (c, d) = float(dx).as_integer_ratio(), float(dy).as_integer_ratio()
    den = b * b * d * d                                    # dx**2 + dy**2 = num / den
    num = a * a * d * d + c * c * b * b
    if num == 0:
        return 0.0
    # scale so that the integer square root carries at least 80 bits past its leading one
    shift = max(0, 2 * 80 - (num.bit_length() - den.bit_length()))
    shift += shift % 2
    scaled, rem = divmod(num << shift, den)
    root = math.isqrt(scaled)
    sticky = 0 if rem == 0 and root * root == scaled else 1   # an inexact root lies above root
    return (2 * root + sticky) / (1 << (shift // 2 + 1))


class Circle:
    """Circular loop. Starts as an ``n``-gon; every vertex the mesher later inserts
    on one of its segments is projected back onto the true circle.

    ``center`` is two finite real coordinates, ``radius`` a finite real number above zero and
    ``n`` an integer of at least 8, all Python or NumPy numbers. Text raises ``TypeError``;
    booleans, complex numbers, a non-integer ``n``, NaN, infinities and every other value
    outside these ranges raise ``ValueError`` naming the argument.
    """

    def __init__(self, center: Point2, radius: float, n: int = 32):
        self.radius = _length("Circle", "radius", radius)
        self.n = _count("Circle", "n", n, 8)
        self.center = _point("Circle", "center", center)

    def vertices(self) -> np.ndarray:
        """The ``n`` vertices at the angles 2 pi k / n of ``np.linspace``. Their sines and
        cosines are correctly rounded (``_sin_cos``), so every platform builds the same
        vertices, bit for bit."""
        th = np.linspace(0, 2 * np.pi, self.n, endpoint=False)
        unit = np.array([_sin_cos(float(t))[::-1] for t in th], dtype=float)
        # two separate NumPy ufuncs (multiply, then add): each correctly rounded, no fused
        # multiply-add, so these bits too are the same everywhere
        return self.center + self.radius * unit

    def project(self, p: np.ndarray) -> np.ndarray:
        """``p`` moved along the ray from the center onto the circle (the center itself goes
        to angle 0). The distance is correctly rounded (``_distance``) on every platform."""
        d = p - self.center
        r = _distance(float(d[0]), float(d[1]))
        if r == 0:
            return self.center + np.array([self.radius, 0.0])
        return self.center + d * (self.radius / r)


def _point(function: str, name: str, value) -> np.ndarray:
    """Two finite real coordinates as a float array of shape (2,)."""
    wanted = "two finite real coordinates"
    if isinstance(value, (str, bytes)):
        raise TypeError(f"{function}: {name} must be {wanted}, not text; got {value!r}")
    try:
        cells = np.asarray(value, dtype=object)
    except (TypeError, ValueError):
        cells = np.empty(0, dtype=object)
    if cells.shape != (2,):
        raise ValueError(f"{function}: {name} must be {wanted} (x, y); got {value!r}")
    return np.array([_coordinate(function, name, x) for x in cells])


@dataclass
class Region:
    name: str
    loops: list[list[int]]                  # vertex ids; loops[0] is the outer boundary
    size: float | None = None
    curves: list[Circle | None] = field(default_factory=list)


@dataclass
class Segment:
    a: int
    b: int
    curve: Circle | None
    owners: list[int]                       # region indices sharing this segment
    name: str | None = None                 # boundary name (outer segments only)

    @property
    def key(self) -> tuple[int, int]:
        return (min(self.a, self.b), max(self.a, self.b))


class Domain:
    def __init__(self, size: float = 0.1, *, merge_eps: float = MERGE_EPS,
                 param_eps: float = PARAM_EPS, snap_eps: float = SNAP_EPS):
        """``size``, the mesh size of a region without its own, is a finite real number
        above zero. ``merge_eps`` and ``snap_eps`` (fractions of the bounding-box diagonal)
        are finite and at or above zero, ``param_eps`` (a fraction of a segment) is finite
        and in [0, 0.5): at 0.5 or above, or NaN, no T-junction is split and ``generate``
        fails on the unsplit vertex; below zero, collinear points beyond a segment's ends
        are put into it. Zero means exact matching. Text raises ``TypeError``; booleans,
        complex numbers, NaN, infinities and every other value out of range raise
        ``ValueError`` naming the argument."""
        self.default_size = _length("Domain", "size", size)
        self.merge_eps = _length("Domain", "merge_eps", merge_eps, zero=True)
        self.param_eps = _real("Domain", "param_eps", param_eps, "a finite real number in [0, 0.5)",
                               " (0 <= param_eps < 0.5)", lambda x: 0.0 <= x < 0.5)
        self.snap_eps = _length("Domain", "snap_eps", snap_eps, zero=True)
        self.point_tol = 0.0                # a length; ``build`` derives it from the input
        self.points: list[np.ndarray] = []
        self._cells: dict | None = None     # ``_register``'s index; ``None``: scan ``points``
        self._cell = 0.0
        self.regions: list[Region] = []
        self._pending: list[tuple[str, list, float | None]] = []

    # -- building ------------------------------------------------------------

    def add_region(self, name: str, outer, holes: Sequence = (), size: float | None = None) -> "Domain":
        """Add a material region. ``outer`` and each hole are a vertex sequence or a ``Circle``.

        Vertex coordinates are finite Python or NumPy real numbers; ``size`` is ``None`` (the
        domain's ``size``) or a finite real number above zero. Text raises ``TypeError``;
        booleans, complex numbers, ``None`` coordinates, NaN, infinities and every other
        value out of range raise ``ValueError``. A loop with fewer than 3 vertices or not
        of 2 coordinates is the domain's geometry: ``build`` refuses it (``MeshInputError``).
        """
        loops = [outer, *holes]                 # once: ``holes`` may be a one-pass iterator
        if size is not None:
            _length("Domain.add_region", "size", size)
        for lp in loops:
            if not isinstance(lp, Circle):
                _check_loop("Domain.add_region", name, lp)
        self._pending.append((name, loops, size))
        return self

    @staticmethod
    def _loop_vertices(name: str, lp) -> np.ndarray:
        verts = lp.vertices() if isinstance(lp, Circle) else np.asarray(lp, dtype=float)
        if verts.ndim != 2 or verts.shape[1] != 2 or len(verts) < 3:
            raise MeshInputError(f"region {name!r}: a loop needs >= 3 vertices with 2 coordinates")
        return verts

    def extent(self) -> float:
        """Diagonal of the bounding box of every input vertex.

        The one length the caller supplies that every tolerance here is measured
        against. It is a property of the input, not of the unit it is written in.
        """
        lo = np.array([np.inf, np.inf])
        hi = np.array([-np.inf, -np.inf])
        for name, loops, _size in self._pending:
            for lp in loops:
                v = self._loop_vertices(name, lp)
                lo = np.minimum(lo, v.min(axis=0))
                hi = np.maximum(hi, v.max(axis=0))
        return float(np.hypot(*(hi - lo)))

    def _reset_points(self) -> None:
        """Empty ``points`` and start ``_register``'s index for the current ``point_tol``."""
        self.points = []
        self._cells = {}
        self._cell = 4.0 * self.point_tol

    def _register(self, p) -> int:
        """Index of the first point in ``points`` within ``point_tol`` of ``p`` on both axes;
        if there is none, ``p`` is appended and its index returned.

        The answer is that of a scan of ``points`` in order, which this replaces: the
        same comparison picks the same, lowest, index. The scan made building a domain
        O(V^2) in its vertices. ``_cells`` maps a cell of a square grid, ``4 * point_tol``
        wide, to the indices of its points in increasing order, and only the 3 x 3 cells
        around ``p`` are searched. A point that passes the comparison is less than
        ``point_tol * (1 + 2**-52)`` away on each axis, a quarter of a cell. Dividing a
        coordinate of magnitude at most ``2**40`` cells by the cell width is off by at
        most ``2**-13`` of a cell, so its cell is the same or a neighbour. Further from
        the origin than ``_GRID_LIMIT`` cells, the rest of the build scans. With a zero
        ``point_tol`` the comparison is equality, and the index is keyed by coordinates.
        """
        p = np.asarray(p, dtype=float)
        cells, tol = self._cells, self.point_tol
        if cells is not None:
            if tol == 0.0:
                key = (float(p[0]), float(p[1]))   # -0.0 and 0.0 are one key, as they compare
                i = cells.get(key)
                if i is None:
                    i = cells[key] = len(self.points)
                    self.points.append(p)
                return i
            cx, cy = p[0] / self._cell, p[1] / self._cell
            if abs(cx) <= _GRID_LIMIT and abs(cy) <= _GRID_LIMIT:
                ix, iy = math.floor(cx), math.floor(cy)
                best = -1
                for jx in (ix - 1, ix, ix + 1):
                    for jy in (iy - 1, iy, iy + 1):
                        for i in cells.get((jx, jy), ()):
                            if best >= 0 and i >= best:
                                break
                            q = self.points[i]
                            if abs(q[0] - p[0]) <= tol and abs(q[1] - p[1]) <= tol:
                                best = i
                                break
                if best >= 0:
                    return best
                cells.setdefault((ix, iy), []).append(len(self.points))
                self.points.append(p)
                return len(self.points) - 1
            self._cells = None
        for i, q in enumerate(self.points):
            if abs(q[0] - p[0]) <= tol and abs(q[1] - p[1]) <= tol:
                return i
        self.points.append(p)
        return len(self.points) - 1

    def build(self, boundary_names: Callable[[Point2], str] | str = "outer"
              ) -> tuple[np.ndarray, list[Segment], list[Region]]:
        """Resolve shared edges and T-junctions; return points, segments, regions."""
        if not self._pending:
            raise MeshInputError("no regions added")
        diag = self.extent()
        if not np.isfinite(diag) or diag <= 0.0:
            raise MeshInputError(
                "Domain.build: the input has no extent: the bounding box of every region "
                "vertex has a zero diagonal, so every vertex is the same point. A domain "
                "needs a finite extent before any tolerance here means anything.")
        self.point_tol = self.merge_eps * diag
        self._reset_points()
        self.regions = []
        raw_loops: list[list[tuple[list[int], Circle | None]]] = []
        for name, loops, size in self._pending:
            reg_loops = []
            for lp in loops:
                curve = lp if isinstance(lp, Circle) else None
                verts = self._loop_vertices(name, lp)
                reg_loops.append(([self._register(v) for v in verts], curve))
            raw_loops.append(reg_loops)
            self.regions.append(Region(name, [], size, []))

        pts = np.array(self.points)
        segs: dict[tuple[int, int], Segment] = {}
        for r, reg_loops in enumerate(raw_loops):
            region_name = self._pending[r][0]
            for ids, curve in reg_loops:
                chain: list[int] = []
                for k in range(len(ids)):
                    a, b = ids[k], ids[(k + 1) % len(ids)]
                    pieces = self._split(pts, a, b, region_name)
                    for s, t in pieces:
                        key = (min(s, t), max(s, t))
                        seg = segs.get(key)
                        if seg is None:
                            seg = Segment(s, t, curve, [])
                            segs[key] = seg
                        if r not in seg.owners:
                            seg.owners.append(r)
                        chain.append(s)
                self.regions[r].loops.append(chain)
                self.regions[r].curves.append(curve)

        def name(a: int, b: int) -> str:
            """The boundary name of an outer segment from vertex a to vertex b."""
            mid = 0.5 * (pts[a] + pts[b])
            return boundary_names if isinstance(boundary_names, str) else boundary_names(tuple(mid))
        pts = self._drop_short_edges(pts, segs, self.snap_eps * diag, name)

        for seg in segs.values():
            if len(seg.owners) == 1:
                seg.name = name(seg.a, seg.b)
            elif len(seg.owners) > 2:
                raise MeshInputError("a segment is shared by more than two regions; regions overlap")
        return pts, list(segs.values()), self.regions

    def _drop_short_edges(self, pts: np.ndarray, segs: dict[tuple[int, int], Segment],
                          tol: float, name: Callable[[int, int], str]) -> np.ndarray:
        """Remove each segment shorter than ``tol`` by dropping an end vertex that has
        exactly one other segment with the same owners and curve, unless the joined segment
        exists already or, on the outer boundary, ``name`` gives the three segments more
        than one name; see ``SNAP_EPS``. The end that lies closer to its joined segment is
        tried first. Points, segments and loops are renumbered only when a vertex is
        dropped."""
        at: dict[int, list[Segment]] = {}
        for s in segs.values():
            at.setdefault(s.a, []).append(s)
            at.setdefault(s.b, []).append(s)

        def bend(v: int) -> float:
            """How far dropping v moves the boundary: its distance to the joined segment."""
            if len(at[v]) != 2:
                return np.inf
            p, q = (t.a + t.b - v for t in at[v])
            d, w = pts[q] - pts[p], pts[v] - pts[p]
            length = float(np.hypot(*d))
            return abs(d[0] * w[1] - d[1] * w[0]) / length if length > 0 else np.inf

        drop = []
        for s in list(segs.values()):
            if s.key not in segs or np.linalg.norm(pts[s.a] - pts[s.b]) >= tol:
                continue
            for v in sorted((s.b, s.a), key=bend):
                pair = at[v]
                if (len(pair) != 2 or pair[0].curve is not pair[1].curve
                        or set(pair[0].owners) != set(pair[1].owners)):
                    continue
                p, q = (t.a + t.b - v for t in pair)
                if p == q or (min(p, q), max(p, q)) in segs:
                    continue
                if len(pair[0].owners) == 1 and len({name(p, q), *(name(t.a, t.b) for t in pair)}) > 1:
                    continue
                for t in pair:
                    del segs[t.key]
                    at[t.a + t.b - v].remove(t)
                joined = Segment(p, q, pair[0].curve, list(pair[0].owners))
                segs[joined.key] = joined
                at[p].append(joined)
                at[q].append(joined)
                at[v] = []
                drop.append(v)
                break
        if not drop:
            return pts
        keep = np.ones(len(pts), dtype=bool)
        keep[drop] = False
        new_id = np.cumsum(keep) - 1
        renumbered = list(segs.values())
        for s in renumbered:
            s.a, s.b = int(new_id[s.a]), int(new_id[s.b])
        segs.clear()
        segs.update((s.key, s) for s in renumbered)
        for reg in self.regions:
            reg.loops = [[int(new_id[i]) for i in lp if keep[i]] for lp in reg.loops]
        self.points = [p for p, k in zip(self.points, keep) if k]
        self._cells = None      # the indices moved: a later ``_register`` scans ``points``
        return pts[keep]

    def _split(self, pts, a: int, b: int, region: str = "?") -> list[tuple[int, int]]:
        pa, pb = pts[a], pts[b]
        d = pb - pa
        L2 = float(d @ d)
        if L2 == 0:
            raise MeshInputError(
                f"Domain.build: region {region!r} has a zero-length edge. Two consecutive "
                f"vertices fell within the merge distance {self.point_tol:g} "
                f"({self.merge_eps:g} of the {self.extent():g}-unit domain diagonal) and became "
                f"one point. Either the loop repeats a vertex, or the feature is finer than "
                f"{self.merge_eps:g} of the domain that contains it.")
        inside = []
        w = pts - pa
        cross = np.abs(d[0] * w[:, 1] - d[1] * w[:, 0]) / np.sqrt(L2)
        s = (w @ d) / L2
        # ``cross`` is a perpendicular distance and takes the length tolerance; ``s`` is a
        # position along the segment as a fraction of its own length and takes the
        # dimensionless one. Using one constant for both was wrong in one of the two.
        for i in np.nonzero((cross <= self.point_tol)
                            & (s > self.param_eps) & (s < 1 - self.param_eps))[0]:
            if i not in (a, b):
                inside.append((s[i], int(i)))
        chain = [a] + [i for _, i in sorted(inside)] + [b]
        return list(zip(chain[:-1], chain[1:]))


def box_sides(xmin: float, xmax: float, ymin: float, ymax: float, eps: float = MERGE_EPS
              ) -> Callable[[Point2], str]:
    """Boundary namer for a rectangular domain: left / right / bottom / top.

    ``eps`` is a fraction of the box's own diagonal, not a distance. The same box is
    6 x 4 written in micrometres and 6e-6 x 4e-6 written in metres; a fixed distance
    names every edge of the second one "outer" and the solver loses its boundaries.

    Every bound is a finite real number with ``xmin < xmax`` and ``ymin < ymax``, and the
    box's width, height and diagonal are finite. ``eps`` is a finite real number at or
    above zero, and ``eps`` times the diagonal is less than half the shorter side, so no
    point is within the tolerance of two opposite sides. Text raises ``TypeError``;
    booleans, complex numbers, arrays, ``None`` and every other value outside these
    ranges raise ``ValueError`` naming the argument. Bounds are compared as Python
    floats, like the vertices they name, so NumPy float32 bounds are not subtracted in
    float32.

    Deliberately a twin of ``gmshio.geo.box_sides``: gmshio must not import meshine
    (Gmsh is GPL and stays isolated), so the two are kept identical by hand.
    """
    def real(name, value, non_negative=False):
        wanted = "a finite non-negative real number" if non_negative else "a finite real number"
        bounds = f" (0 <= {name} < inf)" if non_negative else ""
        if isinstance(value, (str, bytes)):
            raise TypeError(f"box_sides: {name} must be {wanted}, not text; got {value!r}")
        message = (f"box_sides: {name} must be {wanted}{bounds} given as a Python or NumPy "
                   f"integer or float; got {value!r}")
        if (isinstance(value, (bool, np.bool_))
                or not isinstance(value, (int, float, np.integer, np.floating))):
            raise ValueError(message)
        try:
            number = float(value)
        except OverflowError:                   # a Python int beyond the float range
            raise ValueError(message) from None
        if not np.isfinite(number) or (non_negative and number < 0):
            raise ValueError(message)
        return number

    given = {"xmin": xmin, "xmax": xmax, "ymin": ymin, "ymax": ymax}
    x0, x1, y0, y1 = (real(name, value) for name, value in given.items())
    for lo, hi, a, b in (("xmin", "xmax", x0, x1), ("ymin", "ymax", y0, y1)):
        if not a < b:
            raise ValueError(f"box_sides: need {lo} < {hi}; got {lo}={given[lo]!r}, "
                             f"{hi}={given[hi]!r}")
    with np.errstate(over="ignore"):
        width, height = x1 - x0, y1 - y0
        diagonal = float(np.hypot(width, height))
    if not np.isfinite([width, height, diagonal]).all():
        raise ValueError(f"box_sides: the box is too large: its width, height and diagonal "
                         f"must be finite; got xmin={xmin!r}, xmax={xmax!r}, ymin={ymin!r}, "
                         f"ymax={ymax!r}")
    tol = real("eps", eps, non_negative=True) * diagonal
    half = min(width, height) / 2
    if not tol < half:
        raise ValueError(f"box_sides: eps is too large for this box: eps times the diagonal, "
                         f"{tol!r}, must be less than half the shorter side, {half!r}, or a "
                         f"point is within it of two opposite sides; got eps={eps!r}")

    def namer(mid: Point2) -> str:
        x, y = mid
        if abs(x - x0) <= tol:
            return "left"
        if abs(x - x1) <= tol:
            return "right"
        if abs(y - y0) <= tol:
            return "bottom"
        if abs(y - y1) <= tol:
            return "top"
        return "outer"
    return namer


def rectangle(xmin: float, ymin: float, xmax: float, ymax: float) -> list[Point2]:
    """The four corners of an axis-aligned rectangle, counter-clockwise from (xmin, ymin).

    Every bound is a finite Python or NumPy real number, with ``xmin != xmax`` and
    ``ymin != ymax`` so the rectangle has an area. Text raises ``TypeError``; booleans,
    complex numbers, NaN, infinities and ``None`` raise ``ValueError`` naming the bound.
    Swapped bounds are kept: they give the same rectangle traversed clockwise, which
    ``Domain`` meshes the same way. The corners are the values given.
    """
    given = {"xmin": xmin, "ymin": ymin, "xmax": xmax, "ymax": ymax}
    x0, y0, x1, y1 = (_real("rectangle", name, value, "a finite real number", "",
                            lambda x: abs(x) < float("inf")) for name, value in given.items())
    for lo, hi, a, b in (("xmin", "xmax", x0, x1), ("ymin", "ymax", y0, y1)):
        if a == b:
            raise ValueError(f"rectangle: need {lo} != {hi} for a rectangle with an area; got "
                             f"{lo}={given[lo]!r}, {hi}={given[hi]!r}")
    return [(xmin, ymin), (xmax, ymin), (xmax, ymax), (xmin, ymax)]


def points_in_loops(pts: np.ndarray, polys: Sequence[np.ndarray]) -> np.ndarray:
    """Even-odd test of points against a set of closed polygons (outer + holes).

    An edge from p to q flips a point's parity exactly when min(py, qy) <= y < max(py, qy)
    (one end above the point, the other not) and x < xs, with
    xs = (qx - px) * (y - py) / (qy - py) + px. Instead of evaluating every edge against
    every point, the points are sorted by y once and each edge visits only the contiguous
    run of points whose y lies in its half-open range; xs is the same floating-point
    expression, so the answer is that of the edge-by-edge scan, bit for bit.
    """
    pts = np.asarray(pts, dtype=float)
    inside = np.zeros(len(pts), dtype=bool)
    if not len(pts) or not len(polys):
        return inside
    polys = [np.asarray(poly, dtype=float) for poly in polys]
    px = np.concatenate([poly[:, 0] for poly in polys])
    py = np.concatenate([poly[:, 1] for poly in polys])
    qx = np.concatenate([np.roll(poly[:, 0], -1) for poly in polys])
    qy = np.concatenate([np.roll(poly[:, 1], -1) for poly in polys])
    x, y = pts[:, 0], pts[:, 1]
    order = np.argsort(y, kind="stable")
    ys = y[order]
    lo = np.searchsorted(ys, np.minimum(py, qy), side="left")
    hi = np.searchsorted(ys, np.maximum(py, qy), side="left")
    count = np.maximum(hi - lo, 0)
    total = int(count.sum())
    if total == 0:
        return inside
    edge = np.repeat(np.arange(len(px)), count)
    # position k of edge e's run is order[lo[e] + k]
    j = order[np.repeat(lo - np.cumsum(count) + count, count) + np.arange(total)]
    pxe, pye, qxe, qye = px[edge], py[edge], qx[edge], qy[edge]
    xs = (qxe - pxe) * (y[j] - pye) / (qye - pye) + pxe
    flips = np.bincount(j[x[j] < xs], minlength=len(pts))
    return (flips & 1).astype(bool)
