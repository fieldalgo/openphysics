# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form diffuse view factors between infinitely long (2D) surfaces, with convex cylinder obstacles.

``view_factor[i, j]`` is the fraction of the diffuse radiation leaving surface i that reaches surface j first
(dimensionless, in [0, 1]); ``perimeter[i]`` is the length of surface i per metre of depth. Reciprocity
``perimeter[i] view_factor[i, j] = perimeter[j] view_factor[j, i]`` holds, and every row of a closed enclosure
sums to 1.

Derivations (all exact):

- Line measure. Diffuse emission from a 2D surface is the invariant measure of lines, so
  ``L1 F12 = mu/2`` with mu the measure of lines meeting both surfaces unobstructed. For two flat or convex
  surfaces mu = (sum of crossed strings) - (sum of uncrossed strings) (Hottel); for two disjoint circles the
  strings are the crossed belt and the convex hull.
- Obstacle (a disc of radius a). Lines that miss the disc pass it on its left or on its right; for each side the
  strings are the shortest paths that keep the disc on that side (straight, or tangent-arc-tangent around it, or a
  full loop between two coincident end points when the vertex lies on the disc's side). The two sides add.
- A point on a surface sees a whole disc of radius a at distance d under the half angle asin(a/d), so the view
  factor from a surface element with unit normal n is a (n . (c - x))/|c - x|^2; it integrates in closed form
  along a line and around a circle.
- A concave arc's self factor is 1 - (taut lid string)/(arc length) when the lid bounds every line from the arc
  back to itself (arcs up to a half circle); the rest of the circle closes the enclosure.

Functions (keyword-only; lengths in m, angles in rad):

concentric_cylinders       inner and outer surface of an annulus (Howell C-63).
concentric_arc             an arc of the outer circle of angle ``arc_angle`` around a concentric cylinder; the rest
                           of the outer circle is the "opening" (C-64, C-65 at half circles).
eccentric_cylinder_arc     a cylinder inside a circle at centre distance ``offset``, to the arc between two angles
                           measured at the circle's centre from the direction of the cylinder (C-67).
parallel_cylinders         two parallel cylinders with surface ``gap`` (C-68, C-69).
cylinder_strip             a cylinder and a parallel strip (C-62) or, with ``offset=None``, the infinite plane.
parallel_strips            two parallel strips and the two openings joining their ends (C-1, C-2).
wedge                      two plates with a common edge and the opening across them (C-4, C-5).
strips_with_cylinder       two directly opposed equal strips with a cylinder between them (occlusion).
strips_with_cylinder_enclosure  the same with the cylinder inside the rectangle: all five surfaces.

Infinite lengths are not registry values (physmat takes finite numbers only), so the infinite plane is
``cylinder_strip(offset=None)``. All quantities SI; a str for a quantity raises TypeError.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from ._checks import pair, refuse_text

__all__ = ["ViewFactors", "PairViewFactor", "concentric_cylinders", "concentric_arc", "eccentric_cylinder_arc",
           "parallel_cylinders", "cylinder_strip", "parallel_strips", "wedge", "strips_with_cylinder",
           "strips_with_cylinder_enclosure"]

TWO_PI = 2.0 * math.pi


@dataclass
class ViewFactors:
    """The view factors among the surfaces of a 2D configuration (a closed enclosure unless noted)."""
    surfaces: tuple          # names of the surfaces, in the order of the rows
    perimeter: np.ndarray    # (n,) m per metre of depth
    view_factor: np.ndarray  # (n, n) dimensionless: row i is the fraction leaving surface i that reaches j


@dataclass
class PairViewFactor:
    """Two surfaces 1 and 2: ``view_factor = (F12, F21)``, ``perimeter = (L1, L2)`` per metre of depth."""
    perimeter: np.ndarray    # (2,) m per metre of depth (inf for an infinite plane)
    view_factor: np.ndarray  # (2,) dimensionless


# ---- checks -----------------------------------------------------------------------------------------------------

def _real(value, name, low=0.0, strict=True):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    v = float(a)
    if low is not None and (v <= low if strict else v < low):
        raise ValueError(f"{name} must be {'>' if strict else '>='} {low:g}")
    return v


def _pair(value, name, low=0.0, strict=True):
    return tuple(_real(v, name, low, strict) for v in pair(value, name))


# ---- geometry ---------------------------------------------------------------------------------------------------

def _dist(p, q):
    return math.hypot(q[0] - p[0], q[1] - p[1])


def _taut(x, y, sense, centre, radius, loop):
    """Shortest path from x to y keeping the disc on the left (sense +1) or right (-1) of the path.

    ``loop`` (only for x == y): the path must go once around the disc."""
    rx, ry = _dist(centre, x), _dist(centre, y)
    bx, by = math.acos(radius / rx), math.acos(radius / ry)
    tx, ty = math.sqrt(rx * rx - radius * radius), math.sqrt(ry * ry - radius * radius)
    if x == y:
        return tx + ty + radius * (TWO_PI - bx - by) if loop else 0.0
    thx = math.atan2(x[1] - centre[1], x[0] - centre[0])
    thy = math.atan2(y[1] - centre[1], y[0] - centre[0])
    turn = (sense * (thy - thx)) % TWO_PI
    if turn <= bx + by:
        return _dist(x, y)
    return tx + ty + radius * (turn - bx - by)


def _side(a, b, point):
    return (b[0] - a[0]) * (point[1] - a[1]) - (b[1] - a[1]) * (point[0] - a[0])


def _segments(p0, p1, q0, q1, disc=None):
    """L_P F_PQ for segments P = p0->p1 and Q = q0->q1 listed counterclockwise around a convex region (each faces
    the other), optionally with a disc (centre, radius) obstacle. Crossed strings p0-q0 and p1-q1."""
    if disc is None:
        return 0.5 * (_dist(p0, q0) + _dist(p1, q1) - _dist(p1, q0) - _dist(p0, q1))
    centre, radius = disc
    mp = (0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1]))
    mq = (0.5 * (q0[0] + q1[0]), 0.5 * (q0[1] + q1[1]))
    total = 0.0
    for sense in (1, -1):
        def ell(x, y):
            loop = x == y and sense * _side(mp, mq, x) > 0    # shared vertex on the disc's side of the lines
            return _taut(x, y, sense, centre, radius, loop)
        total += ell(p0, q0) + ell(p1, q1) - ell(p1, q0) - ell(p0, q1)
    return 0.5 * total


def _polygon(vertices, disc=None):
    """L_i F_ij among the sides of a convex polygon (counterclockwise vertices), side i = v_i -> v_(i+1)."""
    n = len(vertices)
    lf = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j:
                lf[i, j] = _segments(vertices[i], vertices[(i + 1) % n], vertices[j], vertices[(j + 1) % n], disc)
    return lf


def _segment_to_disc(p0, p1, centre, radius):
    """L F for a segment p0 -> p1 whose inward (left) side faces a disc it does not meet."""
    length = _dist(p0, p1)
    e = ((p1[0] - p0[0]) / length, (p1[1] - p0[1]) / length)
    n = (-e[1], e[0])
    rel = (centre[0] - p0[0], centre[1] - p0[1])
    h = n[0] * rel[0] + n[1] * rel[1]
    u = e[0] * rel[0] + e[1] * rel[1]
    return radius * (math.atan((length - u) / h) - math.atan(-u / h))


def _arc_self(gamma, r1, r2):
    """Self factor of an arc (angle gamma <= pi) of the circle r2 around a concentric cylinder r1."""
    psi = math.acos(r1 / r2)
    if gamma <= 2.0 * psi:
        lid = 2.0 * r2 * math.sin(0.5 * gamma)
    else:
        lid = 2.0 * math.sqrt(r2 * r2 - r1 * r1) + r1 * (gamma - 2.0 * psi)
    return 1.0 - lid / (gamma * r2)


# ---- configurations ---------------------------------------------------------------------------------------------

def concentric_cylinders(*, radius) -> ViewFactors:
    """Outside of a cylinder (radius[0]) and inside of a concentric cylinder (radius[1]): surfaces inner, outer."""
    refuse_text(radius=radius)
    r1, r2 = _pair(radius, "radius")
    if not r1 < r2:
        raise ValueError("radius must be (inner, outer) with inner < outer")
    ratio = r1 / r2
    f = np.array([[0.0, 1.0], [ratio, 1.0 - ratio]])
    return ViewFactors(("inner", "outer"), np.array([TWO_PI * r1, TWO_PI * r2]), f)


def concentric_arc(*, radius, arc_angle) -> ViewFactors:
    """A cylinder radius[0] and the arc of angle ``arc_angle`` (0 < arc_angle <= 2 pi) of the concentric circle
    radius[1]; the rest of that circle is the opening. Surfaces cylinder, arc, opening."""
    refuse_text(radius=radius, arc_angle=arc_angle)
    r1, r2 = _pair(radius, "radius")
    if not r1 < r2:
        raise ValueError("radius must be (cylinder, arc) with cylinder < arc")
    beta = _real(arc_angle, "arc_angle")
    if beta > TWO_PI:
        raise ValueError("arc_angle must be in (0, 2 pi]")
    gamma = TWO_PI - beta
    ratio = r1 / r2
    if beta <= math.pi:
        f_aa = _arc_self(beta, r1, r2)
        f_ao = 1.0 - ratio - f_aa
        f_oa = beta * f_ao / gamma
        f_oo = 1.0 - ratio - f_oa
    else:
        f_oo = _arc_self(gamma, r1, r2) if gamma > 0.0 else 0.0
        f_oa = 1.0 - ratio - f_oo
        f_ao = gamma * f_oa / beta
        f_aa = 1.0 - ratio - f_ao
    f = np.array([[0.0, beta / TWO_PI, gamma / TWO_PI],
                  [ratio, f_aa, f_ao],
                  [ratio, f_oa, f_oo]])
    return ViewFactors(("cylinder", "arc", "opening"), np.array([TWO_PI * r1, beta * r2, gamma * r2]), f)


def eccentric_cylinder_arc(*, radius, offset, arc_angle) -> PairViewFactor:
    """Cylinder radius[0] inside the circle radius[1] whose centre is ``offset`` (>= 0) from the cylinder's, to the
    arc between the angles arc_angle = (start, end), 0 <= start < end <= 2 pi, measured counterclockwise at the
    circle's centre from the direction towards the cylinder's centre. 1 = cylinder, 2 = arc."""
    refuse_text(radius=radius, offset=offset, arc_angle=arc_angle)
    rc, r = _pair(radius, "radius")
    e = _real(offset, "offset", strict=False)
    a1, a2 = _pair(arc_angle, "arc_angle", strict=False)
    if not e + rc < r:
        raise ValueError("the cylinder must lie inside the circle: offset + radius[0] < radius[1]")
    if not (a1 < a2 <= TWO_PI):
        raise ValueError("arc_angle must be (start, end) with 0 <= start < end <= 2 pi")
    ecc = e / r

    def phase(alpha):
        return alpha + math.atan2(ecc * math.sin(alpha), 1.0 - ecc * math.cos(alpha))

    f12 = (phase(a2) - phase(a1)) / TWO_PI
    lengths = np.array([TWO_PI * rc, r * (a2 - a1)])
    return PairViewFactor(lengths, np.array([f12, lengths[0] * f12 / lengths[1]]))


def parallel_cylinders(*, radius, gap) -> PairViewFactor:
    """Two parallel cylinders radius = (r1, r2) whose surfaces are ``gap`` (>= 0) apart. 1 -> 2 and 2 -> 1."""
    refuse_text(radius=radius, gap=gap)
    r1, r2 = _pair(radius, "radius")
    s = _real(gap, "gap", strict=False)
    d = r1 + r2 + s
    crossed = 2.0 * math.sqrt(max(d * d - (r1 + r2) ** 2, 0.0)) + (r1 + r2) * (math.pi + 2.0 * math.asin(min((r1 + r2) / d, 1.0)))
    phi = math.asin((r2 - r1) / d)
    hull = 2.0 * math.sqrt(d * d - (r2 - r1) ** 2) + r1 * (math.pi - 2.0 * phi) + r2 * (math.pi + 2.0 * phi)
    lf = 0.5 * (crossed - hull)
    lengths = np.array([TWO_PI * r1, TWO_PI * r2])
    return PairViewFactor(lengths, lf / lengths)


def cylinder_strip(*, radius, separation, offset=None) -> PairViewFactor:
    """A cylinder of ``radius`` and a strip in the plane at ``separation`` (> radius) from its axis, facing it,
    spanning offset = (x_lo, x_hi) along the plane from the foot of the perpendicular; ``offset=None`` is the
    infinite plane (F21 = 0, perimeter inf). 1 = cylinder, 2 = strip."""
    refuse_text(radius=radius, separation=separation, offset=offset)
    r = _real(radius, "radius")
    a = _real(separation, "separation")
    if not a > r:
        raise ValueError("separation must exceed radius: the plane must not meet the cylinder")
    if offset is None:
        return PairViewFactor(np.array([TWO_PI * r, math.inf]), np.array([0.5, 0.0]))
    lo, hi = _pair(offset, "offset", low=None)
    if not lo < hi:
        raise ValueError("offset must be (x_lo, x_hi) with x_lo < x_hi")
    f12 = (math.atan(hi / a) - math.atan(lo / a)) / TWO_PI
    lengths = np.array([TWO_PI * r, hi - lo])
    return PairViewFactor(lengths, np.array([f12, lengths[0] * f12 / lengths[1]]))


def parallel_strips(*, length, separation, offset) -> ViewFactors:
    """Strip 1 (width length[0], on y = 0, centred at x = 0) and strip 2 (length[1], on y = separation, centred at
    x = offset), facing each other; the openings join their left and their right ends.
    Surfaces strip_1, strip_2, opening_left, opening_right."""
    refuse_text(length=length, separation=separation, offset=offset)
    w1, w2 = _pair(length, "length")
    h = _real(separation, "separation")
    x = _real(offset, "offset", low=None)
    a1, b1, b2, a2 = (-0.5 * w1, 0.0), (0.5 * w1, 0.0), (x + 0.5 * w2, h), (x - 0.5 * w2, h)
    lf = _polygon([a1, b1, b2, a2])          # sides: strip_1, right, strip_2, left
    order = [0, 2, 3, 1]
    lf = lf[np.ix_(order, order)]
    lengths = np.array([w1, w2, _dist(a2, a1), _dist(b1, b2)])
    return ViewFactors(("strip_1", "strip_2", "opening_left", "opening_right"), lengths, lf / lengths[:, None])


def wedge(*, length, included_angle) -> ViewFactors:
    """Plate 1 (length[0]) and plate 2 (length[1]) with a common edge and the ``included_angle`` between them
    (0 < angle < pi), closed by the opening across their free edges. Surfaces plate_1, plate_2, opening."""
    refuse_text(length=length, included_angle=included_angle)
    a, b = _pair(length, "length")
    alpha = _real(included_angle, "included_angle")
    if not alpha < math.pi:
        raise ValueError("included_angle must be in (0, pi)")
    c = math.sqrt(max(a * a + b * b - 2.0 * a * b * math.cos(alpha), 0.0))
    lengths = np.array([a, b, c])
    lf = 0.5 * np.array([[0.0, a + b - c, a + c - b],
                         [a + b - c, 0.0, b + c - a],
                         [a + c - b, b + c - a, 0.0]])
    return ViewFactors(("plate_1", "plate_2", "opening"), lengths, lf / lengths[:, None])


def _strips_disc(length, separation, radius, position):
    refuse_text(length=length, separation=separation, radius=radius, position=position)
    w = _real(length, "length")
    h = _real(separation, "separation")
    a = _real(radius, "radius")
    x0, y0 = _pair(position, "position", low=None)
    if not abs(y0) + a < 0.5 * h:
        raise ValueError("the cylinder must lie between the strips' planes: |position[1]| + radius < separation/2")
    return w, h, a, (x0, y0)


def strips_with_cylinder(*, length, separation, radius, position) -> PairViewFactor:
    """Two directly opposed strips of width ``length`` on y = -separation/2 (1) and y = +separation/2 (2),
    centred at x = 0, with a cylinder of ``radius`` centred at ``position`` between their planes."""
    w, h, a, c = _strips_disc(length, separation, radius, position)
    corners = [(-0.5 * w, -0.5 * h), (0.5 * w, -0.5 * h), (0.5 * w, 0.5 * h), (-0.5 * w, 0.5 * h)]
    lf = _segments(corners[0], corners[1], corners[2], corners[3], (c, a))
    return PairViewFactor(np.array([w, w]), np.array([lf / w, lf / w]))


def strips_with_cylinder_enclosure(*, length, separation, radius, position) -> ViewFactors:
    """``strips_with_cylinder`` with the cylinder inside the rectangle (|position[0]| + radius < length/2): the
    enclosure bottom, top, cylinder, opening_left (x = -length/2), opening_right (x = +length/2)."""
    w, h, a, c = _strips_disc(length, separation, radius, position)
    if not abs(c[0]) + a < 0.5 * w:
        raise ValueError("the cylinder must lie inside the rectangle: |position[0]| + radius < length/2")
    corners = [(-0.5 * w, -0.5 * h), (0.5 * w, -0.5 * h), (0.5 * w, 0.5 * h), (-0.5 * w, 0.5 * h)]
    sides = _polygon(corners, (c, a))           # bottom, right, top, left
    disc = np.array([_segment_to_disc(corners[i], corners[(i + 1) % 4], c, a) for i in range(4)])
    order = [0, 2, 3, 1]
    lf = np.zeros((5, 5))
    lf[np.ix_([0, 1, 3, 4], [0, 1, 3, 4])] = sides[np.ix_(order, order)]
    lf[[0, 1, 3, 4], 2] = disc[order]
    lf[2, [0, 1, 3, 4]] = disc[order]
    lengths = np.array([w, w, TWO_PI * a, h, h])
    return ViewFactors(("bottom", "top", "cylinder", "opening_left", "opening_right"), lengths,
                       lf / lengths[:, None])
