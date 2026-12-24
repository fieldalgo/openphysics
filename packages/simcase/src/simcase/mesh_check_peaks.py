# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The largest stress and heat flux in the mesh check of 2D and 3D documents (``results.mesh_check``): whether a finer mesh settles them.

The place decides, not the growth: at a point of ``listed_points`` the exact value has no upper limit, and the check never
proposes a finer mesh for it. That the peak also grows as the exponent of the point says is what ``W-PEAK-UNBOUNDED`` needs. A
peak anywhere else is judged by its change (docs/packages/simcase/mesh_check.md).
"""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np

UNBOUNDED_CODE = "W-PEAK-UNBOUNDED"
#: a peak is at a listed point within this many of its triangle's longest edges
REACH = 2.0
#: the least slope of growth that counts, and all that is asked of a logarithm
LEAST_SLOPE = 0.05
STRESS, FLUX = "largest von Mises stress", "largest heat flux"
#: on hexahedra, where the stress of a cell is given as its mean and at its corners
MEAN_STRESS, CORNER_STRESS = f"{STRESS} (cell means)", f"{STRESS} (cell corners)"
_SCALES = {**dict.fromkeys((STRESS, MEAN_STRESS, CORNER_STRESS), (("GPa", 1e9), ("MPa", 1e6), ("kPa", 1e3), ("Pa", 1.0))),
           FLUX: (("MW/m^2", 1e6), ("kW/m^2", 1e3), ("W/m^2", 1.0))}


def von_mises(stress, stress_zz) -> np.ndarray:
    """From [xx, yy, xy] and the out-of-plane stress."""
    x, y, xy = np.asarray(stress, dtype=float).T
    z = np.asarray(stress_zz, dtype=float)
    return np.sqrt(0.5 * ((x - y)**2 + (y - z)**2 + (z - x)**2) + 3 * xy**2)


def value_text(quantity, value) -> str:
    unit, scale = next(((u, s) for u, s in _SCALES[quantity] if abs(value) >= s), _SCALES[quantity][-1])
    return f"{value / scale:.4g} {unit}"


@dataclass(frozen=True)
class Peak:
    """The largest value on the coarser (1) and the finer (2) mesh. ``rule``: "unbounded", "at_point" (a listed point, not shown
    to grow), "elsewhere" (judged by ``change``) or "rounding". ``point`` is the listed point of the first two."""
    quantity: str
    values: tuple
    positions: tuple                    # m
    rule: str
    point: object = None
    slope: float | None = None
    edge: float = 0.0                   # m, the longest edge of the coarser mesh's triangle

    @property
    def change(self) -> float:
        a, b = self.values
        return abs(b - a) / b if b else 0.0

    def summary(self, own: int, limit: float) -> dict:
        unit = "W/m^2" if self.quantity == FLUX else "Pa"
        other = 1 - own
        out = {"value": {"value": self.values[own], "unit": unit},
               "position": {"values": list(self.positions[own]), "unit": "m"},
               "second_value": {"value": self.values[other], "unit": unit},
               "second_position": {"values": list(self.positions[other]), "unit": "m"}, "rule": self.rule}
        if self.rule != "rounding":
            out["change"] = self.change
        if self.rule == "elsewhere":
            out["settled"] = self.change <= limit
        if self.point is not None:
            out["point"] = self.point.summary()
        if self.slope is not None:
            out["slope"] = self.slope
        return out

    def statement(self, own: int, limit: float, percent, place) -> str:
        """``percent`` and ``place`` write a fraction and a position in the document's words."""
        q, value = self.quantity, value_text(self.quantity, self.values[own])
        rose = "rose" if self.values[1] >= self.values[0] else "fell"
        if self.rule == "rounding":
            return f"the {q}, {value}, is rounding"
        if self.rule == "elsewhere":
            where = f"the {q}, {value} at {place(self.positions[own])}, {rose} by {percent(self.change)} on the finer mesh"
            if self.change <= limit:
                return f"{where}: that speaks for it"
            what = "corner, support end or load end" if len(self.positions[own]) == 2 else "edge or border of a support or load"
            return (f"{where}: it has not settled, and its error may be twice this change. It is at no {what} of the document, so a "
                    "finer mesh there helps")
        name = q.partition(" (")[0].removeprefix("largest ").removeprefix("von Mises ")
        at = f"the {q}, {value}, is at {self.point.named(place)}"
        sharp = next((w for w in ("corner", "edge") if w in self.point.place), None)
        if self.rule == "unbounded":
            last = ("Use K_I and K_II in crack_tip" if self.point.place == "the crack tip" else
                    f"Give the {sharp} its real rounding, or read the {name} at a stated distance from it"
                    if sharp else f"Read the {name} at a stated distance from it")
            return (f"{at}, where the exact {name} has no upper limit. It rose by {percent(self.change)} on the finer mesh and will "
                    f"rise on every finer one. Do not refine the mesh for this number and do not quote it. {last}")
        if self.point.strength == "weak":
            return f"{at}, where the exact {name} has no upper limit but grows slowly; a finer mesh does not settle it"
        return (f"{at}, where the exact value can be unlimited; these two meshes do not show that it grows. A finer mesh does not "
                "settle it")


    def told(self, own: int, percent) -> str:
        """The sentence on the largest of the cell means, which stands beside that of the corners."""
        rose = "rose" if self.values[1] >= self.values[0] else "fell"
        return (f"the {self.quantity}, {value_text(self.quantity, self.values[own])}, {rose} by {percent(self.change)}; a mean leaves out "
                "how the stress varies inside a cell, so read the value at the corners")


def _facts(points, triangles):
    """The centroids and the longest edges of the triangles or tetrahedra."""
    p = np.asarray(points, dtype=float)[np.asarray(triangles)]
    n = p.shape[1]
    return p.mean(axis=1), np.sqrt(np.max([((p[:, i] - p[:, j])**2).sum(axis=1) for i in range(n) for j in range(i)], axis=0))


def _nearest(listed, centre, edge):
    near = [(float(q.distance(centre[None])[0]), q) for q in listed]
    near = [(d, q) for d, q in near if d <= REACH * edge]
    return min(near, key=lambda e: e[0])[1] if near else None


def judge(quantity, listed, coarse, fine, floor: float = 0.0) -> Peak:
    """The ``Peak`` of two meshes. ``coarse`` and ``fine``: (points, triangles, the value of each triangle); values up to
    ``floor`` are rounding. The finer peak's point decides where two points of a symmetric part share the largest value."""
    facts = [(*_facts(p, t), np.asarray(v, dtype=float)) for p, t, v in (coarse, fine)]
    top = [int(np.argmax(v)) for _c, _e, v in facts]
    values = tuple(float(v[i]) for (_c, _e, v), i in zip(facts, top))
    where = tuple(tuple(float(x) for x in c[i]) for (c, _e, _v), i in zip(facts, top))
    if max(values) <= floor:
        return Peak(quantity, values, where, "rounding")
    at = [_nearest(listed, c[i], e[i]) for (c, e, _v), i in zip(facts, top)]
    if at == [None, None]:
        return Peak(quantity, values, where, "elsewhere", edge=float(facts[0][1][top[0]]))
    point, slope = at[1] or at[0], None
    if at[1] is not None:
        centres, edges, v = facts[0]
        d = point.distance(centres)
        beside = np.flatnonzero(d <= REACH * edges)
        if at[0] is not None and len(beside):
            i = int(beside[np.argmax(v[beside])])
            d1, d2 = float(d[i]), float(point.distance(np.array([where[1]]))[0])
            if d2 < d1 and v[i] > 0:
                slope = math.log(values[1] / float(v[i])) / math.log(d1 / d2)
    return Peak(quantity, values, where, _rule(point, slope), point, slope)


def _rule(point, slope) -> str:
    """Whether a peak at a listed point was shown to grow."""
    if slope is None or point.strength != "strong":
        return "at_point"
    least = LEAST_SLOPE if point.exponent is None else max((1 - point.exponent) / 2, LEAST_SLOPE)
    return "unbounded" if slope >= least else "at_point"


def judge_corners(quantity, listed, coarse, fine, floor: float = 0.0) -> Peak:
    """``judge`` for values at the corners of the cells: ``coarse`` and ``fine``: (points, cells (H, 8), values (H, 8)), the finer
    mesh with every cell halved each way. A corner can lie on the line itself, so the growth is that of the largest value
    beside the line when the cells are halved, not that with the distance from it."""
    tops, facts = [], []
    for points, cells, values in (coarse, fine):
        cells, values = np.asarray(cells), np.asarray(values, dtype=float)
        _centres, edges = _facts(points, cells)
        cell, corner = np.unravel_index(int(np.argmax(values)), values.shape)
        facts.append((np.asarray(points, dtype=float), cells, edges, values))
        tops.append((float(values[cell, corner]), facts[-1][0][cells[cell, corner]], float(edges[cell])))
    peak = tuple(v for v, _p, _e in tops)
    where = tuple(tuple(p.tolist()) for _v, p, _e in tops)
    if max(peak) <= floor:
        return Peak(quantity, peak, where, "rounding")
    at = [_nearest(listed, p, e) for _v, p, e in tops]
    if at == [None, None]:
        return Peak(quantity, peak, where, "elsewhere", edge=tops[0][2])
    point, slope = at[1] or at[0], None
    if at[1] is not None:
        points, cells, edges, values = facts[0]
        used, inverse = np.unique(cells, return_inverse=True)
        beside = point.distance(points[used])[inverse.reshape(cells.shape)] <= REACH * edges[:, None]
        largest = float(values[beside].max(initial=0.0))
        if largest > 0:
            slope = math.log2(peak[1] / largest)
    return Peak(quantity, peak, where, _rule(point, slope), point, slope)
