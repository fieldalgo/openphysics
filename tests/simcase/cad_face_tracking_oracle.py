# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form faces of a straight-sided prism, independent of the Studio CAD code under test.

The acceptance corpus (``cad_face_tracking_cases.json``) states every expected face by its
area and centroid. This module recomputes those numbers from the plate parameters alone:
the shoelace formula for the cap area and centroid, and length x depth with the segment
midpoint for each side. It imports nothing from simcase or the CAD worker.
"""
from fractions import Fraction
import math


def rectangle(anchor, width, height, sx=1, sy=1):
    """Corners a, b, c, d of the rectangle whose authored side a->b runs along x."""
    ax, ay = (Fraction(v) for v in anchor)
    w, h = Fraction(width) * sx, Fraction(height) * sy
    return {"a": (ax, ay), "b": (ax + w, ay), "c": (ax + w, ay + h), "d": (ax, ay + h)}


#: authored lines of the plate: id -> (start point, end point)
LINES = {"bottom": ("a", "b"), "right": ("b", "c"), "top": ("c", "d"), "left": ("d", "a")}


def prism(points, lines, depth, splits=()):
    """Faces of the extrusion of the closed outline ``lines`` (ordered) along +z by ``depth``.

    ``lines`` is a list of (line id, start xy, end xy) in loop order. Each line in ``splits``
    is cut at its midpoint; half 0 is the half that touches the line's authored start.
    Returns {"start", "end", "side:<id>" or "half:<id>:<0|1>": (area, (cx, cy, cz))}
    and the volume, all as exact fractions.
    """
    depth = Fraction(depth)
    loop = [start for _, start, _ in lines]
    twice_area = cx = cy = Fraction(0)
    for (x0, y0), (x1, y1) in zip(loop, loop[1:] + loop[:1]):
        cross = x0 * y1 - x1 * y0
        twice_area += cross
        cx += (x0 + x1) * cross
        cy += (y0 + y1) * cross
    area = abs(twice_area) / 2
    centre = (cx / (3 * twice_area), cy / (3 * twice_area))
    faces = {"start": (area, (*centre, Fraction(0))), "end": (area, (*centre, depth))}
    for line, (x0, y0), (x1, y1) in lines:
        if line in splits:
            mx, my = (x0 + x1) / 2, (y0 + y1) / 2
            for half, (p, q) in enumerate((((x0, y0), (mx, my)), ((mx, my), (x1, y1)))):
                faces[f"half:{line}:{half}"] = side(p, q, depth)
        else:
            faces[f"side:{line}"] = side((x0, y0), (x1, y1), depth)
    return faces, area * depth


def side(p, q, depth):
    length = _sqrt((q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2)
    return length * depth, ((p[0] + q[0]) / 2, (p[1] + q[1]) / 2, depth / 2)


def _sqrt(value):
    """Square root of an axis-aligned length squared (a perfect square of a fraction)."""
    n, d = value.numerator, value.denominator
    rn, rd = math.isqrt(n), math.isqrt(d)
    if rn * rn != n or rd * rd != d:
        raise ValueError("the oracle handles axis-aligned (rational-length) sides only")
    return Fraction(rn, rd)


def plate(spec):
    """Faces and volume of a corpus plate spec (see the ``geometry`` blocks of the corpus)."""
    points = rectangle(spec["anchor"], spec["width"], spec["height"], *spec.get("direction", (1, 1)))
    reverse = spec.get("reversed", False)
    lines = []
    for line, (s, e) in LINES.items():
        lines.append((line, points[e], points[s]) if reverse else (line, points[s], points[e]))
    if reverse:
        lines.reverse()
    return prism(points, lines, spec["depth"], set(spec.get("splits", ())))
