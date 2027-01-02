# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-EDGE-STRESS``: the lowest reserve factor, or the largest stress, of a static plate or shell is read at the middle of the triangles,
and at a side or a corner it is worse (package-private; ``mechanics_shell`` calls ``after_solve``).

Nothing is solved again and no answer changes. Along each side a parabola through the three rows of cells beside it is carried on to the
side, once through the triangles that have an edge along it and once through the means of the cells' two triangles. It is the ply stresses
(or the faces' stresses) that are carried on, and the criterion is then evaluated at the side. At a corner the growth over the last two
cells is carried on to a finer grid. How the numbers
below were set and judged: docs/packages/simcase/mechanics_shell.md."""
from __future__ import annotations

import dataclasses
import math
from types import SimpleNamespace
import warnings

import numpy as np
from physmat.units import Diagnostic

from .diagnostics import report_late
from .mechanics_mesh_check import rounding_floor, von_mises

CODE = "W-EDGE-STRESS"
SIDES = ("left", "right", "bottom", "top")
#: told from this many times the reported value (stress, or one over the reserve factor) on
TOLD = 1.06
#: a reserve factor that stays above this is not told: nothing is designed on it
AMPLE = 100.0
#: the parabola's weights at the side, from rows at 1/3, 4/3, 7/3 (triangles with an edge there) and 1/2, 3/2, 5/2 (cells) of a cell
NEAR, CELL = np.array([14.0, -7.0, 2.0]) / 9.0, np.array([15.0, -10.0, 3.0]) / 8.0
#: halvings of the cells for which a corner's growth is carried on, where the two sides hold different displacements and elsewhere
OPEN_STEPS, STEPS = 2, 1
#: the least growth at a corner of the first kind
OPEN_LEAST = 1.2
#: from this part of a side's value on such a corner is named beside it: on a finer grid it may pass it
RIVAL = 0.5
#: the turn of an outline (degrees) from which a vertex is a corner; a circle of eight sides turns by 45
CORNER = 50.0
#: cells around a point force that are left out
AROUND_FORCE = 2


def after_solve(doc, path, mesh, solved, inputs, p, failure, alternating, closed) -> None:
    """Add the warning to ``doc``. ``p``: the physics entry; ``failure``: its ``mechanics_laminate.Failure`` or None;
    ``alternating``: whether the diagonals of the grid's cells alternate; ``closed``: whether the surface closes along y."""
    nx, ny = (int(n) for n in doc.si["mesh"]["subdivision_count"])
    if min(nx, ny) < 3:                                 # no three rows of cells
        return
    if ("layers" in inputs and failure is None) or any(d.code == "W-POINT-STRESS" for d in doc.diagnostics):
        return
    if failure is not None:
        found = _of_plies(failure)
    elif _peak(solved) <= rounding_floor(mesh, inputs):
        return
    else:
        found = _of_faces(solved, float(inputs["thickness"]))
    if not 0.0 < found.most < math.inf:                 # no load reaches the criterion, or the temperatures alone fail a ply
        return
    there = [side for side in SIDES if len(mesh.boundary_edges.get(side, ()))]
    grid = _Grid(np.asarray(mesh.triangles), nx, ny, alternating, [side for side in there if not closed or side in SIDES[:2]],
                 inputs.get("force") or {})
    side = _at_sides(grid, found)
    corner, rival = _at_corners(grid, found, None if closed else _open_corners(p))
    (load, place, grows) = max(side, corner, key=lambda item: item[0])
    if not load > TOLD * found.most or (failure is not None and load <= 1.0 / AMPLE):
        return
    report_late(doc, Diagnostic(CODE, "mesh.subdivision_count", _words(
        mesh, failure is not None, found.most, load, place, grows, rival[1] if rival[0] > RIVAL * load else None)))


def _peak(solved) -> float:
    """The largest displacement (m) of a shell or deflection of a plate of one material."""
    if hasattr(solved, "frame"):
        return float(np.linalg.norm(np.asarray(solved.displacement), axis=1).max())
    return float(np.abs(np.asarray(solved.deflection)).max())


def first_damage(doc, result, at_vertices) -> None:
    """The same for the first damage of a ``mechanics.laminate_damage2d`` path, whose force is that at which the stress of a whole triangle
    reaches the strength. ``at_vertices``: ``(load factor, vertex)`` of ``galerkin.kernels.crack_band_path``, or None."""
    s = result.solved
    if at_vertices is None or not len(s.event_step) or not float(s.load_factor[0]) > TOLD * at_vertices[0]:
        return
    (level, vertex), last = at_vertices, float(s.load_factor[0])
    start, force = result.thermal_force, float(result.force[0])
    early = start + (force - start) * level / last      # the path is a line up to its first step
    where = "[" + ", ".join(f"{1e3 * v:.3g}" for v in np.asarray(result.mesh.nodes, dtype=float)[vertex]) + "] mm"
    text = (f"the first damage, at {force:.4g} N, is that of a whole triangle. At {where} the stress reaches the strength at about "
            f"{early:.3g} N, {100.0 * abs(1.0 - early / force):.0f} % less (estimated from the path's first step)")
    if _turns(result.mesh, vertex) > CORNER:
        text += (", or earlier still: this is a corner, and at many corners there is no limit to the stress. Do not take a strength from "
                 "there; round the corner or the end of the grip, or read the largest force")
    else:
        text += ". Use the lower force, or smaller elements there (mesh.controls)"
    report_late(doc, Diagnostic(CODE, "mesh.element_size", text))


def _turns(mesh, vertex) -> float:
    """The angle (degrees) by which the outline turns at a vertex, 0 inside."""
    triangles, nodes = np.asarray(mesh.triangles), np.asarray(mesh.nodes, dtype=float)
    around = triangles[(triangles == vertex).any(axis=1)]
    others, count = np.unique(around[around != vertex], return_counts=True)
    ends = others[count == 1]                           # an edge of one triangle only is on the outline
    if len(ends) != 2:
        return 0.0
    a, b = nodes[ends] - nodes[vertex]
    return 180.0 - math.degrees(math.acos(min(max(float(a @ b) / float(np.linalg.norm(a) * np.linalg.norm(b)), -1.0), 1.0)))


# ----------------------------------------------------------------------------- what is carried on

def _of_plies(failure):
    """``most`` and ``each`` (T,): one over the reserve factor; ``at(weigh)``: the same of ``weigh`` applied to the ply stresses."""
    from galerkin.laminate_failure import ply_failure
    stresses, strengths = failure.stresses, failure.strengths

    def load(factor):
        with np.errstate(divide="ignore"):
            return 1.0 / factor

    def at(weigh):
        cold, hot = weigh(stresses.mechanical_stress), weigh(stresses.thermal_stress)
        moved = dataclasses.replace(stresses, stress=cold + hot, mechanical_stress=cold, thermal_stress=hot)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")             # the run has told of strengths in the wrong unit
            factor = ply_failure(moved, strengths, criterion=failure.criterion).mechanical_reserve_factor
        return load(factor.reshape(len(factor), -1).min(axis=1))
    each = load(failure.factor)
    return SimpleNamespace(most=float(each.max()), each=each, at=at)


def _of_faces(solved, thickness):
    """The same for the larger von Mises stress of the two faces, from stresses in one set of axes."""
    bent = 6.0 * np.asarray(solved.moment_per_width) / thickness**2
    pulled = np.asarray(getattr(solved, "membrane_force_per_width", np.zeros_like(bent))) / thickness
    flat = np.stack([pulled + bent, pulled - bent], axis=1)
    tensor = np.zeros((*flat.shape[:2], 3, 3))
    tensor[..., 0, 0], tensor[..., 1, 1], tensor[..., 0, 1], tensor[..., 1, 0] = flat[..., 0], flat[..., 1], flat[..., 2], flat[..., 2]
    if hasattr(solved, "frame"):
        turn = np.asarray(solved.frame)
        tensor = np.einsum("tia,tfij,tjb->tfab", turn, tensor, turn, optimize=True)

    def at(weigh):
        s = weigh(tensor)
        mean = np.trace(s, axis1=-2, axis2=-1) / 3.0
        return np.sqrt(1.5 * np.maximum((s * s).sum((-2, -1)) - 3.0 * mean * mean, 0.0)).max(axis=1)
    each = von_mises(solved, thickness)
    return SimpleNamespace(most=float(each.max()), each=each, at=at)


# ----------------------------------------------------------------------------- where

class _Grid:
    """The document's grid: two triangles to a cell, cells row by row. In both patterns the first has the cell's lower edge and the
    second its upper one; the left and the right edge change places where the diagonals alternate. At the pole of a sphere, a left or
    right that is no side, a cell is one triangle, which stands for both."""

    def __init__(self, triangles, nx, ny, alternating, sides, force):
        self.nx, self.ny, self.sides = nx, ny, tuple(sides)
        poles = [side not in sides for side in SIDES[:2]] if len(triangles) < 2 * nx * ny else [False, False]
        row = np.arange(2 * nx)
        if poles[0]:
            row = np.maximum(row - 1, 0)
        if poles[1]:
            row = np.minimum(row, row.max() - 1)
        #: (ny, nx, 2) the triangles of each cell
        self.order = (np.arange(ny)[:, None] * (row.max() + 1) + row).reshape(ny, nx, 2)
        self.cells = triangles[self.order]
        odd = np.add.outer(np.arange(ny), np.arange(nx)) % 2 if alternating else np.zeros((ny, nx), dtype=int)
        self.place = {"left": 1 - odd, "right": odd, "bottom": np.zeros_like(odd), "top": np.ones_like(odd)}
        loaded = np.isin(self.cells, list(force)).any(axis=(2, 3))
        for _ in range(AROUND_FORCE if loaded.any() else 0):
            wide = np.pad(loaded, 1)
            loaded = np.any([wide[1 + j:ny + 1 + j, 1 + i:nx + 1 + i] for j in (-1, 0, 1) for i in (-1, 0, 1)], axis=0)
        self.loaded = loaded

    def corners(self, i, j):
        """The vertices of a cell: lower left, lower right, upper right, upper left."""
        first, second = self.cells[j, i]
        return first[0], first[1], second[1], second[2]

    def rows(self, side, values):
        """(cells along the side, cells across it, ...) from (ny, nx, ...), the first across it at the side."""
        v = values if side in ("left", "right") else values.swapaxes(0, 1)
        return v if side in ("left", "bottom") else v[:, ::-1]

    def beside(self, side):
        """Weighs (T, ...) values to those at the side, through the triangles with an edge there."""
        def weigh(values):
            v = values.reshape(len(values), -1)[self.order]
            v = np.take_along_axis(v, self.place[side][:, :, None, None], axis=2)[:, :, 0]
            return np.einsum("r,nrk->nk", NEAR, self.rows(side, v)[:, :3]).reshape(-1, *values.shape[1:])
        return weigh

    def through_cells(self, side):
        def weigh(values):
            v = values.reshape(len(values), -1)[self.order]
            return np.einsum("r,nrk->nk", CELL, self.rows(side, v)[:, :3].mean(axis=2)).reshape(-1, *values.shape[1:])
        return weigh


def _at_sides(grid, found):
    """(the largest value at a side, its place, None). In the last cell of a side it is the corner's: "beyond" in the place of None, since a
    parabola does not reach what a corner may hold."""
    near, through, place = 0.0, 0.0, None
    for side in grid.sides:
        kept = ~grid.rows(side, grid.loaded)[:, :3].any(axis=1)
        if not kept.any():
            continue
        one, two = (np.where(kept, found.at(weigh), 0.0) for weigh in (grid.beside(side), grid.through_cells(side)))
        if float(one.max()) > near or place is None:
            near, place = float(one.max()), (side, int(one.argmax()))
        through = max(through, float(two.max()))
    if place is None:
        return 0.0, None, None
    side, n = place
    i, j = {"left": (0, n), "right": (grid.nx - 1, n), "bottom": (n, 0), "top": (n, grid.ny - 1)}[side]
    a, b, c, d = grid.corners(i, j)
    across, along = {0: "left", grid.nx - 1: "right"}.get(i), {0: "bottom", grid.ny - 1: "top"}.get(j)
    if across in grid.sides and along in grid.sides:
        vertex = {("left", "bottom"): a, ("right", "bottom"): b, ("right", "top"): c, ("left", "top"): d}[across, along]
        return 0.5 * (near + through), (f"at the corner of {across} and {along}", (vertex, vertex)), "beyond"
    return 0.5 * (near + through), (f"at the side {side}", {"left": (a, d), "right": (b, c), "bottom": (a, b), "top": (d, c)}[side]), None


def _open_corners(p):
    """{(side, side)} the corners of two sides that hold different displacements, where the stress of most sections has no limit."""
    if "supports" in p:                                 # a plate: a clamped side beside a free one
        held = {side: p["supports"].get(side) for side in SIDES}
        return {(a, b) for a in SIDES[:2] for b in SIDES[2:] if {held[a], held[b]} == {"clamped", None}}
    sides = p.get("held") or {}
    held = {side: frozenset({"ux", "uy", "uz"} if "clamped" in sides.get(side, ()) else {"ux", "uy", "uz"} & set(sides.get(side, ())))
            for side in SIDES}
    return {(a, b) for a in SIDES[:2] for b in SIDES[2:] if held[a] != held[b]}


def _at_corners(grid, found, opened):
    """(the largest value that the growth towards a corner gives, its place, "halved"), and the same of the ``opened`` corners alone."""
    best = rival = 0.0, None, "halved"
    if opened is None:
        return best, rival
    each = found.each[grid.order].max(axis=2)
    for across, i in (("left", 0), ("right", grid.nx - 1)):
        for along, j in (("bottom", 0), ("top", grid.ny - 1)):
            k, m = (1 if i == 0 else i - 1), (1 if j == 0 else j - 1)
            if grid.loaded[[j, j, m, m], [i, k, i, k]].any():
                continue
            here, there = float(each[j, i]), float(max(each[j, k], each[m, i], each[m, k]))
            power = min(max(math.log(here / there, 3.0), 0.0), 1.0) if here > 0.0 and there > 0.0 else float(here > 0.0)
            free = (across, along) in opened
            load = here * 2.0 ** ((OPEN_STEPS if free else STEPS) * power)
            load = max(load, OPEN_LEAST * max(here, there)) if free else load
            if load > best[0] or free and load > rival[0]:
                vertex = grid.corners(i, j)[{(0, 0): 0, (1, 0): 1, (1, 1): 2, (0, 1): 3}[int(i > 0), int(j > 0)]]
                term = load, (f"at the corner of {across} and {along}", (vertex, vertex)), "halved"
                best, rival = max(best, term, key=lambda item: item[0]), max(rival, term if free else rival, key=lambda item: item[0])
    return best, rival


# ----------------------------------------------------------------------------- what is said

def _words(mesh, margin, most, load, place, grows, rival):
    where, ends = place
    point = np.asarray(mesh.nodes, dtype=float)[list(ends)].mean(axis=0)
    where += " near [" + ", ".join(f"{0.0 if abs(v) < 1e-12 else v:.3g}" for v in point) + "] m"
    if margin:
        now, then = f"{1.0 / most:.4g}", f"{1.0 / load:.3g}"
        what, change = "the lowest reserve factor", f"{100.0 * (1.0 - most / load):.0f} % lower"
        use = "Design on the lower number"
    else:
        now, then = f"{most:.4g} Pa", f"{load:.3g} Pa"
        what, change = "the largest von Mises stress", f"{100.0 * (load / most - 1.0):.0f} % higher"
        use = "Use the higher number"
    text = f"{what}, {now}, is read at the middle of the triangles. "
    if grows is None:
        text += (f"{where[0].upper()}{where[1:]} it is about {then}, {change} (estimated from this solve). {use}, or refine the mesh: the "
                 "difference falls in step with the size of the cells")
        return text + (f". {rival[0][0].upper()}{rival[0][1:]} the stress can grow with every finer mesh and become worse than that"
                       if rival else "")
    how = "when the cells are halved twice" if grows == "halved" else "or worse than that"
    return text + (f"{where[0].upper()}{where[1:]} it can get worse on finer meshes: roughly {then}, {change}, {how} (estimated from this "
                   "solve), and at many such corners there is no limit to it. Do not take a strength from that corner: give it its real "
                   "shape as a body, with mechanics.elasticity3d, or read the stress at a stated distance from it")
