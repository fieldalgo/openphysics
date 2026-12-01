# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The distance grading of a ``3d`` component: ``mesh.controls`` ``near``, ``far`` and
``refinement_distance`` on a region selection (internal).

The size is ``near`` on the selection and grows linearly with the distance from it to ``far`` at
``refinement_distance`` and beyond, as in 2D (``geometry_engine.RegionComplex.size_function``). The
distance is the exact Euclidean distance to the selected cells, zero inside them. It is taken for
cells whose sides are axis-aligned (boxes, slab layers, rect extrudes, and what is left of them
after a later axis-aligned feature): such a cell is a union of blocks, and the distance to a block
is closed-form. A selected cell with a sloped side is refused by name.

Several gradings combine by minimum. meshloom takes the result as ``h_field`` and caps each
region's own size with it pointwise, so the size at a point is the smallest of its region's size
and every grading there.

The estimate's term (``excess``) is the integral over the meshed volume of
1 / min(s0, c f_g)^3 - 1 / s0^3, with s0 = min(h_r, 1.2 lfs) (lfs the smallest over the three axes
of the engine's line feature size), c ``FIELD_SIZE_FACTOR`` and f_g the grading's size with its
slope capped at ``FIELD_SLOPE_CAP`` (``capped``). Lengths are metres here (doubles); the engine's
exact pm values are converted once.
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

#: the estimate's model of the mesh under a grading: its size is ``FIELD_SIZE_FACTOR`` times the
#: grading's size with the slope capped at ``FIELD_SLOPE_CAP`` (``excess``, ``capped``). Fitted once,
#: jointly, on their own calibration set and frozen (studies/mesh3d_estimate_grading_calibration.py,
#: 2026-11-29)
FIELD_SIZE_FACTOR = 1.06
FIELD_SLOPE_CAP = 0.33
#: the steepest slope of a grading handed to the mesher on its fine side (``handed``). meshloom samples
#: the size field on an octree and splits a cell only while its edge exceeds the smallest of nine
#: samples, its eight corners and its centre (meshloom/_core.py: ``SIZE_CELL`` = 1 and the ``split``
#: line of ``_size_field``). A point of a cube is at most 0.559 of its edge from the nearest sample, so
#: with a slope of at most 1 a cell of edge l that holds a point of the selection has a sample reading
#: at most near + 0.559 l and is split whenever l > 2.27 near: the octree always reaches the selection.
#: A steeper ramp from a small selection can read ``far`` at all nine samples and be dropped
HANDED_SLOPE_CAP = 1.0
HANDED_SLOPE_NUMERATOR = 1              # the cap as an integer, for lengths in pm
#: the diagnostic of a grading that is handed over with a longer distance (``notes``)
NOTE = "I-MESH-GRADING-CAPPED"
#: the quadrature splits a block while an edge exceeds this many times the smallest size in it
QUADRATURE_CELL = 1.0
#: the cell limit of a quadrature that is given none (``excess``'s ``max_cells``)
QUADRATURE_MAX_CELLS = 2_000_000
#: the engine's cell limit is this many times the document's ``mesh.element_count_limit``: the largest
#: cells / estimate of the registered grading documents is 2.227 (2026-11-29), so a document under its
#: limit is integrated in full
QUADRATURE_CELLS_PER_LIMIT = 2.5
#: False (tests only) integrates in full where the count would stop as certainly over the limit
EARLY_STOP = True
#: points times blocks evaluated at once in the distance (bounds the temporary arrays)
_CHUNK = 2_000_000
_GAUSS = 0.5 / np.sqrt(3.0)


@dataclass(frozen=True)
class Grading:
    """One resolved grading: sizes and distance in metres, and the selection's blocks,
    an (B, 6) array of (x0, y0, z0, x1, y1, z1) in metres."""

    near: float
    far: float
    distance: float
    blocks: np.ndarray
    path: str
    #: the document's (near, far, refinement_distance) in pm, when the grading was read from one
    asked_pm: tuple | None = None

    @property
    def handed_pm(self) -> int | None:
        """The distance of the grading as the mesher is given it, in pm (``handed``): the
        document's, or (far - near) / ``HANDED_SLOPE_CAP`` when the ramp rises more steeply."""
        if self.asked_pm is None:
            return None
        near, far, distance = self.asked_pm
        return max(distance, -((near - far) // HANDED_SLOPE_NUMERATOR) if far > near else distance)


def resolve(cx, comp, entries: list) -> list:
    """The gradings of ``_mesh_options`` (lengths in pm) resolved on the complex ``cx``."""
    from . import geometry_engine3d as E
    from .geometry_document import GeometryError
    if not entries:
        return []
    V = E._plan_vertices(cx._plan)
    out = []
    for entry in entries:
        path = entry["path"]
        select = entry["select"]
        if isinstance(select, dict) and set(select) == {"region"}:
            name = select["region"]
            shown = f'"{name}"' if isinstance(name, str) else "its name"
            raise GeometryError(f'{path}: select {E.written(select)}: the {{"region": ...}} wrapper belongs to the '
                                f"component's selections block; here write the region's name ({shown}), or "
                                '{"feature": id}, {"material": m} or {"any": [...]}', path=path, code="E-CONTRACT")
        try:
            kind, chosen = cx.select(select)
        except GeometryError as exc:                    # the selector's words, with this control's index
            words = str(exc)
            theirs = f"mesh.controls: select {select!r}"     # the selector prints the value as Python does
            if words.startswith(theirs):
                words = f"{path}: select {E.written(select)}" + words[len(theirs):]
            elif words.startswith("mesh.controls: select "):
                words = path + words[len("mesh.controls"):]
            raise GeometryError(words, path=path, code=getattr(exc, "code", "E-CONTRACT")) from None
        if kind != "region":
            raise GeometryError(f"{path}: a distance grading on a boundary selection is not taken yet for 3d "
                                "components; select a region", path=path)
        if not chosen:
            select = entry["select"]
            if isinstance(select, str) and comp.selections.get(select, {}).get("optional", False):
                continue                # the document allows this selection to be empty: nothing to grade from
            raise GeometryError(f"{path}: select {E.written(select)} selects no region of component {comp.name!r}; a "
                                "distance grading needs a region to measure the distance from", path=path,
                                code="E-CONTRACT")
        by_slab: dict = {}
        for ci in sorted(chosen):
            by_slab.setdefault(cx.cells[ci].slab, {})[cx.cells[ci].fine] = cx.cells[ci]
        blocks = []
        for slab in sorted(by_slab):
            z0, z1 = cx.levels[slab], cx.levels[slab + 1]
            for x0, y0, x1, y1 in _outline_rectangles(cx._plan, V, by_slab[slab], path):
                blocks.append([E._metres(v) for v in (x0, y0, z0, x1, y1, z1)])
        out.append(Grading(E._metres(entry["near"]), E._metres(entry["far"]), E._metres(entry["distance"]),
                           np.array(blocks, dtype=np.float64).reshape(-1, 6), path,
                           (int(entry["near"]), int(entry["far"]), int(entry["distance"]))))
    return out


def notes(comp, gradings: list) -> list:
    """``I-MESH-GRADING-CAPPED``, one per grading that ``handed`` lengthens: what the document asks,
    and the ``refinement_distance`` it is meshed with, max(refinement_distance, far - near), in the
    component's length unit. The same document written with that distance gives the same mesh."""
    from fractions import Fraction
    from physmat.units import Diagnostic
    unit = str(comp.length_unit)

    def length(pm):
        return f"{float(Fraction(pm) / comp.pm_per_unit):.12g} {unit}"
    out = []
    for g in gradings:
        if g.asked_pm is None or g.handed_pm == g.asked_pm[2]:
            continue
        near, far, distance = g.asked_pm
        as_if = length(g.handed_pm)
        out.append(Diagnostic(NOTE, g.path, (
            f"{g.path}: the grading asks the size to go from {length(near)} to {length(far)} over "
            f"{length(distance)}, {(far - near) / distance:.3g} times faster than the distance; it is meshed as if "
            f"refinement_distance were {as_if}. A refinement_distance below {as_if} gives the same mesh")))
    return out


def _outline_rectangles(plan, V, group: dict, path: str) -> list:
    """The union of the plan cells ``group`` ({fine cell: its selected 3D cell}) of one slab, as
    rectangles (x0, y0, x1, y1) in pm: one per strip between consecutive outline x values and interval
    inside it. "Sloped" is decided here, on the outline of the selection in this slab: a curve of the
    plan inside the union (a sloped extrude at another height cuts the plan there) does not count. An
    outline edge that is not axis-aligned refuses the selection, naming the cell it bounds."""
    from .geometry_document import GeometryError
    horizontals, xs = [], set()
    for k in plan.curves:
        left, right = k.left in group, k.right in group
        if left == right:
            continue                    # inside the union, or outside it
        (xa, ya), (xb, yb) = V[k.a], V[k.b]
        if xa != xb and ya != yb:
            cell = group[k.left if left else k.right]
            raise GeometryError(f"{path}: a distance grading measures the distance to cells with axis-aligned "
                                f"sides; the selection holds {cell.provenance!r}, which has a sloped side",
                                path=path)
        xs.update((xa, xb))
        if ya == yb:
            horizontals.append((min(xa, xb), max(xa, xb), ya))
    xs = sorted(xs)
    out = []
    for xa, xb in zip(xs, xs[1:]):
        ys = sorted(y for lo, hi, y in horizontals if lo <= xa and xb <= hi)
        out.extend((xa, ya, xb, yb) for ya, yb in zip(ys[::2], ys[1::2]))
    return out


def distance(points: np.ndarray, blocks: np.ndarray) -> np.ndarray:
    """The Euclidean distance from each (x, y, z) point to the union of the blocks; 0 inside."""
    p = np.asarray(points, dtype=np.float64).reshape(-1, 3)
    out = np.full(len(p), np.inf)
    if not len(blocks):
        return out
    step = max(1, _CHUNK // len(blocks))
    lo, hi = blocks[None, :, :3], blocks[None, :, 3:]
    for i in range(0, len(p), step):
        q = p[i:i + step, None, :]
        gap = np.maximum(np.maximum(lo - q, q - hi), 0.0)
        out[i:i + step] = np.sqrt((gap * gap).sum(axis=2)).min(axis=1)
    return out


def size_at(points: np.ndarray, gradings: list) -> np.ndarray:
    """The smallest of the gradings' sizes at each point (metres)."""
    out = np.full(len(np.asarray(points).reshape(-1, 3)), np.inf)
    for g in gradings:
        d = distance(points, g.blocks)
        out = np.minimum(out, g.near + (g.far - g.near) * np.clip(d / g.distance, 0.0, 1.0))
    return out


def handed(gradings: list) -> list:
    """The gradings as the mesher is given them: a ramp that rises from the selection (far > near)
    more steeply than ``HANDED_SLOPE_CAP`` has its ``refinement_distance`` lengthened to
    (far - near) / ``HANDED_SLOPE_CAP``, so that the mesher's octree sees it wherever the selection
    sits. A slope of at most the cap is handed over unchanged, bit for bit, and so is a grading with
    near >= far, whose fine region is everywhere beyond its distance.

    For a grading read from a document the longer distance is formed in pm and converted once, as
    the document's own lengths are, so it is the very number a document that states that distance
    gives (``notes`` tells the user that distance; the two meshes are then bit-identical)."""
    from . import geometry_engine3d as E
    out = []
    for g in gradings:
        if g.asked_pm is not None:
            out.append(replace(g, distance=E._metres(g.handed_pm)) if g.handed_pm != g.asked_pm[2] else g)
            continue
        longest = (g.far - g.near) / HANDED_SLOPE_CAP
        out.append(replace(g, distance=longest) if longest > g.distance else g)
    return out


def size_function(gradings: list):
    """meshloom's ``h_field``: a function of an (n, 3) array of points in metres, or None. It is
    the size of the ``handed`` gradings."""
    if not gradings:
        return None
    frozen = tuple(handed(gradings))

    def h_field(points):
        return size_at(points, frozen)
    return h_field


def capped(gradings: list, cap: float | None = None) -> list:
    """The gradings as the estimate counts them: the mesher does not coarsen faster than about g per
    unit distance (g ``cap``, ``FIELD_SLOPE_CAP``), whatever a shorter distance asks, and the ramp is
    held at its fine end. With near <= far the fine end is the selection: ``refinement_distance``
    becomes max(refinement_distance, (far - near) / g). With near > far the fine end is at
    ``refinement_distance`` and beyond: ``near`` becomes min(near, far + g refinement_distance), so the
    counted size is min(near, far + g (D - d)) at a distance d < D and far beyond D. The mesher's
    own field is ``handed``'s, not this one."""
    g = FIELD_SLOPE_CAP if cap is None else float(cap)
    out = []
    for x in gradings:
        if x.near > x.far:
            reach = x.far + g * x.distance
            out.append(replace(x, near=reach) if reach < x.near else x)
        else:
            out.append(replace(x, distance=max(x.distance, abs(x.far - x.near) / g)))
    return out


class Excess(float):
    """``excess``'s value, a float, with how it was reached: ``cells`` the quadrature cells
    integrated (or held when the count stopped), ``most`` the largest number a level asked for (the
    cells finished before it, its own finished cells and the pieces of its cut), ``lower_bound`` True when the certified stop ended the count (the value is then a lower
    bound of the full one), ``capped`` True when the cell limit ended the refinement."""

    cells: int = 0
    most: int = 0
    lower_bound: bool = False
    capped: bool = False


def excess(cx, region_h: dict, gradings: list, factor: float | None = None, cap: float | None = None, *,
           max_cells: int | None = QUADRATURE_MAX_CELLS, certainly_over=None) -> float:
    """What the gradings add to the estimate's sum(V / s^3): the integral over the meshed volume of
    1 / min(s0, c f_g)^3 - 1 / s0^3 (dimensionless), s0 = min(h_r, 1.2 lfs), f_g ``size_at`` of the
    ``capped`` gradings and c ``factor`` (``FIELD_SIZE_FACTOR``). ``region_h`` maps each meshed region
    to its size in metres. The value is an ``Excess``.

    Each meshed grid block of the complex is cut in halves along every edge longer than
    ``QUADRATURE_CELL`` times a lower bound of c f_g in it (the smallest of its eight corners and its
    centre less the grading's steepest slope times the half diagonal), and dropped where that bound
    is at least the region's size (the integrand is zero there). Each remaining cell is integrated
    with the 2 x 2 x 2 Gauss rule. The rule and the order are fixed, so the value is reproducible.

    The work is bounded in two ways.

    ``max_cells``: no level is cut when the cells finished so far and the pieces of that cut would
    number more than this; its cells are then integrated as they are (a coarse count), so at most
    ``max_cells`` cells are ever integrated. The engine passes ``QUADRATURE_CELLS_PER_LIMIT`` times
    the document's ``mesh.element_count_limit``.

    ``certainly_over``: a function of a value of this integral that says whether the estimate it
    gives is over the document's limit. At every level each cell held, finished or not, has a lower
    bound of what it will add, V (1 / F^3 - 1 / S^3) where positive: F an UPPER bound of c f_g in
    the cell (its centre's value plus the steepest slope times the half diagonal, at most the
    largest size any grading reaches) and S a LOWER bound of s0 in it (the region's size and, for
    each axis, 1.2 times the centre's distance to its second-nearest crossing less half the cell's
    edge). Both bounds hold at every point of the cell, so they hold at every Gauss point of every
    cell it is later cut into, none of which is dropped: the sum of these bounds is at most the
    value the full count would return. When ``certainly_over`` of that sum is true the count stops
    and returns the sum, marked ``lower_bound``: the document is over its limit whatever the rest
    would add. Finished cells count with their bound too, not their integral, which is formed once,
    at the end, in one fixed order."""
    if not gradings:
        return Excess(0.0)
    gradings = capped(gradings, cap)
    c = FIELD_SIZE_FACTOR if factor is None else float(factor)
    slope = c * max(abs(g.far - g.near) / g.distance for g in gradings)
    floor = c * min(min(g.near, g.far) for g in gradings)
    ceiling = c * min(max(g.near, g.far) for g in gradings)
    blocks = _grid_blocks(cx, region_h)
    if not blocks:
        return Excess(0.0)
    lo = np.array([b[0] for b in blocks], dtype=np.float64)
    hi = np.array([b[1] for b in blocks], dtype=np.float64)
    owner = np.arange(len(blocks))
    h = np.array([b[2] for b in blocks], dtype=np.float64)
    corners = np.array([[i & 1, i >> 1 & 1, i >> 2 & 1] for i in range(8)], dtype=np.float64)
    done_lo, done_hi, done_owner = [], [], []
    count = most = 0
    certain = 0.0                       # the lower bounds of the finished cells
    was_capped = False
    while len(lo):
        edge = hi - lo
        samples = np.concatenate([(lo[:, None, :] + edge[:, None, :] * corners[None, :, :]).reshape(-1, 3),
                                  0.5 * (lo + hi)])
        f = c * size_at(samples, gradings)
        n = len(lo)
        smallest = np.minimum(f[:8 * n].reshape(n, 8).min(axis=1), f[8 * n:])
        half_diagonal = 0.5 * np.sqrt((edge * edge).sum(axis=1))
        bound = np.maximum(smallest - slope * half_diagonal, floor)
        keep = bound < h[owner]
        centre_f = f[8 * n:][keep]
        lo, hi, owner, edge, bound = lo[keep], hi[keep], owner[keep], edge[keep], bound[keep]
        half_diagonal = half_diagonal[keep]
        split = edge > QUADRATURE_CELL * bound[:, None]
        leaf = ~split.any(axis=1)
        pieces = int((1 << split[~leaf].sum(axis=1)).sum())
        most = max(most, count + int(leaf.sum()) + pieces)
        if max_cells is not None and count + int(leaf.sum()) + pieces > max_cells:
            leaf[:] = True
            was_capped = True
        if certainly_over is not None and len(lo):
            upper = np.minimum(centre_f + slope * half_diagonal, ceiling) * (1.0 + 1e-12)
            lower = _base_lower(blocks, owner, 0.5 * (lo + hi), 0.5 * edge, h) * (1.0 - 1e-12)
            with np.errstate(divide="ignore", invalid="ignore"):
                least = np.where(lower > upper, edge.prod(axis=1) * (1.0 / upper ** 3 - 1.0 / lower ** 3), 0.0)
            held = certain + float(least.sum())
            if certainly_over(held):
                out = Excess(held)
                out.cells, out.most, out.lower_bound = count + len(lo), most, True
                return out
            certain += float(least[leaf].sum())
        done_lo.append(lo[leaf]); done_hi.append(hi[leaf]); done_owner.append(owner[leaf])
        count += int(leaf.sum())
        lo, hi, owner, split = lo[~leaf], hi[~leaf], owner[~leaf], split[~leaf]
        for axis in range(3):                       # halve along each marked axis in turn
            cut = split[:, axis]
            mid = 0.5 * (lo[cut, axis] + hi[cut, axis])
            lo2, hi2 = lo[cut].copy(), hi[cut].copy()
            lo2[:, axis] = mid
            hi = hi.copy()
            hi[cut, axis] = mid
            lo, hi = np.concatenate([lo, lo2]), np.concatenate([hi, hi2])
            owner, split = np.concatenate([owner, owner[cut]]), np.concatenate([split, split[cut]])
    lo, hi, owner = np.concatenate(done_lo), np.concatenate(done_hi), np.concatenate(done_owner)
    if not len(lo):
        return Excess(0.0)
    order = np.argsort(owner, kind="stable")
    lo, hi, owner = lo[order], hi[order], owner[order]
    centre, half = 0.5 * (lo + hi), hi - lo
    volume = half.prod(axis=1)
    total = 0.0
    for sign in corners * 2.0 - 1.0:
        q = centre + sign * _GAUSS * half
        s0 = _base_size(blocks, owner, q, h)
        s = np.minimum(s0, c * size_at(q, gradings))
        total += float((volume * (1.0 / s ** 3 - 1.0 / s0 ** 3)).sum()) / 8.0
    out = Excess(total)
    out.cells, out.most, out.capped = count, most, was_capped
    return out


def _base_lower(blocks: list, owner: np.ndarray, centre: np.ndarray, half_edge: np.ndarray,
                h: np.ndarray) -> np.ndarray:
    """A lower bound of s0 = min(h_r, 1.2 lfs) over each cell (centre, half edges; any order of
    blocks): the distance to the second-nearest crossing along an axis changes by at most the
    distance moved along it, so it is at least its value at the centre less the half edge."""
    from .geometry_engine3d import LFS_SIZE_FACTOR
    out = h[owner].copy()
    order = np.argsort(owner, kind="stable")
    sorted_owner = owner[order]
    starts = np.flatnonzero(np.diff(sorted_owner, prepend=-1))
    ends = np.append(starts[1:], len(owner))
    for a0, a1 in zip(starts, ends):
        rows = order[a0:a1]
        crossings = blocks[int(sorted_owner[a0])][3]
        for axis in range(3):
            cross = crossings[axis]
            if cross is None or len(cross) < 2:
                continue
            gaps = np.abs(centre[rows, axis, None] - cross[None, :])
            second = np.partition(gaps, 1, axis=1)[:, 1]
            out[rows] = np.minimum(out[rows], LFS_SIZE_FACTOR * (second - half_edge[rows, axis]))
    return out


def _grid_blocks(cx, region_h: dict) -> list:
    """The meshed grid blocks of the complex: ``(lo, hi, h, crossings)`` in metres, ``crossings`` the
    sorted crossings of the block's run along each axis (``geometry_engine3d._grid_runs``)."""
    from . import geometry_engine3d as E
    coords = [[E._metres(v) for v in line] for line in (*E._grid_lines(cx), cx.levels)]
    found: dict = {}
    for a, ib, ic, _area, pos, m, e, line, cross in E._grid_runs(cx):
        b, c = [d for d in range(3) if d != a]
        for q in range(m, e):
            idx = [0, 0, 0]
            idx[a], idx[b], idx[c] = q, ib, ic
            entry = found.setdefault(tuple(idx), [line[q], [None, None, None]])
            entry[1][a] = np.array([E._metres(x) for x in cross], dtype=np.float64)
    out = []
    for idx in sorted(found):
        region, crossings = found[idx]
        out.append(([coords[d][idx[d]] for d in range(3)], [coords[d][idx[d] + 1] for d in range(3)],
                    float(region_h[region]), crossings))
    return out


def _base_size(blocks: list, owner: np.ndarray, points: np.ndarray, h: np.ndarray) -> np.ndarray:
    """s0 = min(h_r, 1.2 lfs) at points sorted by their block: lfs is the smallest over the axes of
    the distance to the second-nearest crossing of the block's run along that axis."""
    from .geometry_engine3d import LFS_SIZE_FACTOR
    out = h[owner].copy()
    starts = np.flatnonzero(np.diff(owner, prepend=-1))
    ends = np.append(starts[1:], len(owner))
    for a0, a1 in zip(starts, ends):
        crossings = blocks[int(owner[a0])][3]
        for axis in range(3):
            cross = crossings[axis]
            if cross is None or len(cross) < 2:
                continue
            gaps = np.abs(points[a0:a1, axis, None] - cross[None, :])
            second = np.partition(gaps, 1, axis=1)[:, 1]
            out[a0:a1] = np.minimum(out[a0:a1], LFS_SIZE_FACTOR * second)
    return out
