# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Paired sides for ``generate(periodic=...)``: the input of a mesh whose opposite sides match.

Two sides are paired when one is the other moved by a translation. Before the first round each
side receives the vertices only the other one has, so the two carry the same vertices. After
that every split of a segment is a split of its twin too, in the same batch and at the moved
point (``refine.generate``), and smoothing moves no boundary vertex. The sides therefore match
at every stage, and at the end.

On a side parallel to an axis the moved point is the point itself with one coordinate replaced
by the other side's, so the coordinate along the side is the same double. On a slanted side it
is the point plus the translation, and matches to rounding.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from .geometry import MeshInputError, Region, Segment


class Shift(NamedTuple):
    """The translation from the first side of a pair to the second."""
    axis: int | None                        # the coordinate that changes; None: a slanted side
    value: float                            # its value on the second side
    vector: np.ndarray

    def __call__(self, p: np.ndarray) -> np.ndarray:
        if self.axis is None:
            return p + self.vector
        q = np.array(p, dtype=float)
        q[..., self.axis] = self.value
        return q


class Twin(NamedTuple):
    """A segment of the first side and its image on the second: ``first.a`` moves to ``second.a``."""
    first: Segment
    second: Segment
    shift: Shift


def check_pairs(periodic) -> list[tuple[str, str]]:
    """The pairs of side names of ``generate``'s ``periodic``, before the domain is built."""
    wanted = 'periodic must be None or a sequence of pairs of side names such as [("left", "right")]'
    if isinstance(periodic, (str, bytes)):
        raise TypeError(f"generate: {wanted}; got {periodic!r}")
    try:
        pairs = [p if isinstance(p, (str, bytes)) else tuple(p) for p in periodic]
    except TypeError:
        raise TypeError(f"generate: {wanted}; got {periodic!r}") from None
    seen: set[str] = set()
    for pair in pairs:
        if not isinstance(pair, tuple) or len(pair) != 2 or not all(isinstance(n, str) for n in pair):
            raise ValueError(f"generate: {wanted}; got the entry {pair!r}")
        for name in pair:
            if name in seen:
                raise ValueError(f"generate: periodic names the side {name!r} twice; a side has one partner")
            seen.add(name)
    return pairs


def _side(name: str, pts: np.ndarray, segs: list[Segment], tol: float) -> list[int]:
    """The vertices of the straight side ``name``, from one end to the other."""
    own = [s for s in segs if s.name == name]
    if not own:
        have = sorted({s.name for s in segs if s.name is not None})
        raise MeshInputError(f"generate: periodic names the side {name!r}, which the domain does not have; "
                             f"its boundary names are {have}")
    if any(s.curve is not None for s in own):
        raise MeshInputError(f"generate: the periodic side {name!r} is curved; only straight sides are paired")
    ids = np.unique([(s.a, s.b) for s in own])
    p = pts[ids]
    far = p[np.argmax(np.linalg.norm(p - p[0], axis=1))]        # an end of the side, if it is straight
    d = p[np.argmax(np.linalg.norm(p - far, axis=1))] - far
    length = float(np.hypot(*d))
    if np.max(np.abs(d[0] * (p - far)[:, 1] - d[1] * (p - far)[:, 0])) > tol * length:
        raise MeshInputError(f"generate: the periodic side {name!r} is not straight")
    order = [int(i) for i in ids[np.argsort((p - far) @ d, kind="stable")]]
    if {s.key for s in own} != {(min(a, b), max(a, b)) for a, b in zip(order, order[1:])}:
        raise MeshInputError(f"generate: the periodic side {name!r} is not one unbroken line; it has a gap")
    return order


def _refine_side(old: list[int], new: list[int], segs: list[Segment], regions: list[Region]) -> list[Segment]:
    """``segs`` with the side ``old`` cut at the vertices ``new`` adds to it, and the loops too."""
    at = {v: k for k, v in enumerate(new)}
    between = {}
    for a, b in zip(old, old[1:]):
        inner = new[at[a] + 1:at[b]]
        if inner:
            between[(a, b)], between[(b, a)] = inner, inner[::-1]
    if not between:
        return segs
    out = []
    for s in segs:
        chain = [s.a, *between.get((s.a, s.b), ()), s.b]
        out += [s] if len(chain) == 2 else [Segment(a, b, s.curve, list(s.owners), s.name)
                                             for a, b in zip(chain, chain[1:])]
    for r in regions:
        r.loops = [[w for k, u in enumerate(lp) for w in (u, *between.get((u, lp[(k + 1) % len(lp)]), ()))]
                   for lp in r.loops]
    return out


def pair_sides(pts: np.ndarray, segs: list[Segment], regions: list[Region], pairs: list[tuple[str, str]],
               tol: float) -> tuple[np.ndarray, list[Segment], dict[tuple[int, int], Twin]]:
    """(points, segments, {segment key: its ``Twin``}) with both sides of every pair carrying the
    same vertices. ``regions`` get the new vertices in their loops. ``tol`` is a length: two
    vertices closer than it along the side are one, and take the first side's position."""
    pts = pts.copy()
    for first, second in pairs:             # refuse every bad pair before anything is changed
        _shift(first, second, _side(first, pts, segs, tol), _side(second, pts, segs, tol), pts, tol)
    found = []
    for first, second in pairs:
        one, two = _side(first, pts, segs, tol), _side(second, pts, segs, tol)
        shift, back, two = _shift(first, second, one, two, pts, tol)
        d = pts[one[-1]] - pts[one[0]]
        d = d / np.hypot(*d)
        s1, s2 = ([float((pts[v] - pts[side[0]]) @ d) for v in side] for side in (one, two))
        new1, new2, i, j = [], [], 0, 0
        while i < len(one) or j < len(two):
            ends = i == len(one) - 1 and j == len(two) - 1
            if ends or (i < len(one) - 1 and j < len(two) - 1 and abs(s1[i] - s2[j]) <= tol):
                new1.append(one[i])
                new2.append(two[j])
                i, j = i + 1, j + 1
            elif j == len(two) - 1 or (i < len(one) - 1 and s1[i] < s2[j]):
                new1.append(one[i])
                new2.append(len(pts))
                pts = np.vstack([pts, shift(pts[one[i]])])
                i += 1
            else:
                new1.append(len(pts))
                new2.append(two[j])
                pts = np.vstack([pts, back(pts[two[j]])])
                j += 1
        if shift.axis is not None:
            pts[new1, shift.axis] = pts[one[0], shift.axis]
        pts[new2] = shift(pts[new1])
        segs = _refine_side(two, new2, _refine_side(one, new1, segs, regions), regions)
        found.append((new1, new2, shift))
    by_key = {s.key: s for s in segs}
    twins = {}
    for new1, new2, shift in found:
        for a, b, c, d in zip(new1, new1[1:], new2, new2[1:]):
            p, q = by_key[(min(a, b), max(a, b))], by_key[(min(c, d), max(c, d))]
            p.a, p.b, q.a, q.b = a, b, c, d         # so that p.a moves to q.a
            twins[p.key] = twins[q.key] = Twin(p, q, shift)
    return pts, segs, twins


def _shift(first: str, second: str, one: list[int], two: list[int], pts: np.ndarray, tol: float):
    """(the translation of side ``one`` to side ``two``, its inverse, ``two`` in ``one``'s direction)."""
    what = f"generate: the periodic sides {first!r} and {second!r}"
    d1, d2 = pts[one[-1]] - pts[one[0]], pts[two[-1]] - pts[two[0]]
    if d1 @ d2 < 0:
        two, d2 = two[::-1], -d2
    l1, l2 = float(np.hypot(*d1)), float(np.hypot(*d2))
    if abs(d1[0] * d2[1] - d1[1] * d2[0]) > tol * max(l1, l2):
        raise MeshInputError(f"{what} are not parallel")
    if abs(l1 - l2) > tol:
        raise MeshInputError(f"{what} have different lengths, {l1:.9g} and {l2:.9g}")
    t = pts[two[0]] - pts[one[0]]
    if abs(d1[0] * t[1] - d1[1] * t[0]) <= tol * l1:
        raise MeshInputError(f"{what} lie on one line; a side is paired with the opposite one")
    axis = next((k for k in (0, 1) if abs(d1[k]) <= tol and abs(t[1 - k]) <= tol), None)
    if axis is None:
        return Shift(None, 0.0, t), Shift(None, 0.0, -t), two
    return Shift(axis, float(pts[two[0], axis]), t), Shift(axis, float(pts[one[0], axis]), -t), two
