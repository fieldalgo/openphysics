# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 200 unit cells without symmetry of the paired-mesh criteria (PM2 to PM4), as 2D features of a format 0.3 document.

This file was committed before any of its cells was meshed (2026-12-23). Neither ``SEED`` nor the rules change after a
result: a cell that cannot be meshed is recorded, not replaced.

The cell is the unit square (mm). Each of the 200 has one to four shapes in turn: circles and, for every third, also a
rectangle turned by 30 to 60 degrees. A shape that crosses a side is drawn either with its copies on the opposite side
("wrapped", the picture of a lattice) or alone ("cut": the other side meets another material there); a quarter are cut.
So that the drawing itself has no sliver, whatever meshes it: shapes and their copies stay ``GAP`` apart; a circle stays
``GAP`` away from a side or crosses it with its centre within 0.7 radius (an angle of at least 45 degrees), and its
boundary stays ``GAP`` away from the corners; the corners of a rectangle stay ``GAP`` away from the sides.
"""
from __future__ import annotations

import itertools

import numpy as np

SEED = 20261223
COUNT = 200
SIZES = (0.1, 0.05, 0.025)
GAP = 0.04
SHIFTS = tuple(itertools.product((-1, 0, 1), repeat=2))


def _outline(shape, count=48) -> np.ndarray:
    if shape["type"] == "circle":
        t = 2 * np.pi * np.arange(count) / count
        return np.column_stack([shape["cx"] + shape["r"] * np.cos(t), shape["cy"] + shape["r"] * np.sin(t)])
    p = np.array(shape["points"])
    s = np.linspace(0, 1, count // 4, endpoint=False)[:, None]
    return np.vstack([p[i] * (1 - s) + p[(i + 1) % 4] * s for i in range(4)])


def _contains(shape, points) -> np.ndarray:
    if shape["type"] == "circle":
        return np.hypot(points[:, 0] - shape["cx"], points[:, 1] - shape["cy"]) < shape["r"]
    p = np.array(shape["points"])
    inside = np.ones(len(points), dtype=bool)
    for a, b in zip(p, np.roll(p, -1, axis=0)):                                   # counter-clockwise
        inside &= (b - a)[0] * (points[:, 1] - a[1]) - (b - a)[1] * (points[:, 0] - a[0]) > 0
    return inside


def _moved(shape, dx, dy) -> dict:
    if shape["type"] == "circle":
        return {**shape, "cx": shape["cx"] + dx, "cy": shape["cy"] + dy}
    return {**shape, "points": [[x + dx, y + dy] for x, y in shape["points"]]}


def _clear_of_the_box(shape) -> bool:
    if shape["type"] == "circle":
        c, r = (shape["cx"], shape["cy"]), shape["r"]
        for v in (*c, 1 - c[0], 1 - c[1]):
            if not (v >= r + GAP or abs(v) <= 0.7 * r):
                return False
        return all(abs(np.hypot(c[0] - x, c[1] - y) - r) >= GAP for x in (0, 1) for y in (0, 1))
    p = np.array(shape["points"])
    corners = np.array([[0.0, 0], [1, 0], [0, 1], [1, 1]])
    outline = _outline(shape, 192)
    return bool((np.abs(p) >= GAP).all() and (np.abs(p - 1) >= GAP).all()
                and np.linalg.norm(outline[:, None] - corners[None], axis=2).min() >= GAP)


def _apart(a, b) -> bool:
    p, q = _outline(a), _outline(b)
    return not (_contains(a, q).any() or _contains(b, p).any()) and np.linalg.norm(p[:, None] - q[None], axis=2).min() >= GAP


def _shape(rng, rectangle) -> dict:
    x, y = (round(float(v), 3) for v in rng.uniform(0, 1, 2))
    if not rectangle:
        return {"type": "circle", "cx": x, "cy": y, "r": round(float(rng.uniform(0.08, 0.3)), 3)}
    a, b = rng.uniform(0.1, 0.4, 2)
    t = np.radians(rng.uniform(30, 60))
    turn = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    corners = np.array([[-a, -b], [a, -b], [a, b], [-a, b]]) / 2 @ turn.T + [x, y]
    return {"type": "polygon", "points": [[round(float(u), 3), round(float(v), 3)] for u, v in corners]}


def _touches(shape) -> bool:
    p = _outline(shape, 192)
    return bool(((p > 0) & (p < 1)).all(axis=1).any()) or bool(_contains(shape, np.array([[0.5, 0.5]])).any())


def cells() -> list:
    """``COUNT`` dicts: ``name``, ``size`` (the element size), ``cut`` and ``features`` (material m1, over a cell of m0)."""
    rng = np.random.default_rng(SEED)
    out = []
    while len(out) < COUNT:
        i = len(out)
        wanted, cut = 1 + i % 4, i % 8 in (2, 5)
        shapes, placed, tries = [], [], 0
        while len(shapes) < wanted and tries < 400:
            tries += 1
            shape = _shape(rng, i % 3 == 2 and len(shapes) == 0)
            images = [_moved(shape, dx, dy) for dx, dy in SHIFTS]
            if _clear_of_the_box(shape) and all(_apart(image, other) for image in images for other in placed) \
                    and all(_apart(shape, image) for image, shift in zip(images, SHIFTS) if shift != (0, 0)):
                shapes.append(shape)
                placed += images
        drawn = [image for shape in shapes for dx, dy in SHIFTS if (dx, dy) == (0, 0) or not cut
                 for image in [_moved(shape, dx, dy)] if _touches(image)]
        out.append({"name": f"cell {i}", "size": SIZES[(i // 4) % 3], "cut": cut,
                    "features": [{"name": f"f{k}", "material": "m1", **d} for k, d in enumerate(drawn)]})
    return out
