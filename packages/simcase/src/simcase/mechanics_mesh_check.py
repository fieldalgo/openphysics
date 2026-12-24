# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``results.mesh_check`` of ``mechanics.plate2d`` and ``mechanics.shell3d``: the document solved on a second grid.

One mesh cannot show that a shell's displacement is wrong: with facets too coarse the false field can be as smooth as a
right one (docs/packages/galerkin/shell.md). Two meshes show it. The second grid has half the cells where it can, twice
the cells otherwise (``second_grid``); the results stay those of the document's own grid. The number reported is the largest
CHANGE of the displacement between the two, never an error: with half the cells it is mostly the error of the coarser
grid, so a small change speaks for the displacement on the document's grid. After a large one the document is solved on
twice the cells too, where its size allows, and the change of the largest displacement and of the size of the stresses
there decides (``decide``); a document that this finds too coarse is told a grid that is enough. The largest stress is not
judged, and a displacement that is rounding is not compared.
``mechanics_shell`` calls this module; docs/packages/simcase/mechanics_shell.md holds the contract.
"""

from __future__ import annotations

import copy
from dataclasses import dataclass, replace
import time

import numpy as np

KEY = "results.mesh_check"
CODE = "W-MESH-CHANGE"
#: a change above this fraction of the largest displacement warns (between the 3.1 % and 8.1 % of 60 measured pairs)
CHANGE_LIMIT = 0.05
#: with the half grid, a change up to this may still be mostly the coarser grid's; above it the grids are too coarse to judge
UNSURE_LIMIT = 0.15
#: a displacement below this fraction of what the loads would give (``rounding_floor``) is rounding
ROUNDING = 1e-10
#: against twice the cells, a change of the largest displacement or of the size of the stresses above this says that the
#: document's grid is too coarse, and the change between an advised grid and twice that
FINER_LIMIT, ENOUGH = 0.02, 0.01
#: the most triangles that ``decide`` solves with
MOST_TRIANGLES = 20_000
#: the size of the stresses is rounding below this part of E u/L (a shell that expands freely)
NO_STRESS = 1e-9
#: the fewest cells the half grid keeps along a side, and around a closed surface
FEWEST_CELLS, FEWEST_AROUND = 2, 4
#: seconds of a solve that takes longer than this (estimated) are not spent on the check
LONGEST = 600.0
#: the check seeks a grid that is enough only while it would take in all no more than this many seconds, or this many times
#: the document's own solve
SEARCH_SECONDS, SEARCH_SHARE = 2.0, 20.0
#: a solve of the check is announced from this many estimated seconds
ANNOUNCED = 5.0
#: seconds and MB of one solve, a (T / T0) ** b for T triangles, from runs with one thread on one Linux machine; the seconds
#: of any solve besides
SECONDS = {"isotropic_plate": (4.6, 20000, 1.3), "laminated_plate": (40.0, 20000, 2.0), "shell": (5.1, 8192, 1.2)}
ANY_SOLVE = 0.02
MEGABYTES = {"isotropic_plate": (265.0, 8192, 1.17), "laminated_plate": (835.0, 8192, 1.26), "shell": (2440.0, 8192, 1.2)}


def estimate(kind: str, triangles: int) -> tuple[float, float]:
    """``(seconds, MB)`` of one solve on a grid of ``triangles`` triangles; ``kind`` is a key of ``SECONDS``."""
    seconds, megabytes = (a * (triangles / t0) ** b for a, t0, b in (SECONDS[kind], MEGABYTES[kind]))
    return seconds + ANY_SOLVE, megabytes


#: A grid whose solve needs more than this is not advised.
MOST_MEGABYTES = 32_000.0
#: What a second solve can fail with; the document's own result, finished before it, is kept. SuperLU raises SystemError for some
#: allocations that fail.
FAILURES = (ValueError, MemoryError, RuntimeError, SystemError)
#: The kinds of ``RuntimeError`` that a fault in the program raises, and no solve.
FAULTS = (NotImplementedError, RecursionError)


def failure(exc) -> str:
    """Why a second solve failed, in one line: the first sentence of the statement of a check that was not made."""
    text = " ".join(str(exc).split())
    if isinstance(exc, (MemoryError, SystemError)):
        return "not enough memory" + (f" ({text})" if text else "")
    return text or type(exc).__name__


class Clock:
    """What further solves of a document would take on this machine: ``estimate`` times how much slower or faster than it the
    largest solve so far was. ``say(text)`` tells of a long one before it starts. ``refused``: the seconds of the first solve
    that was not made because it would take more than ``LONGEST``; ``failed``: why the first solve that failed did."""

    def __init__(self, kind, triangles, seconds, say):
        self.kind, self.say, self.refused, self.failed, self.spent = kind, say, None, None, 0.0
        self.known, self.pace = 0, 1.0
        self.allowed = max(SEARCH_SECONDS, SEARCH_SHARE * seconds)
        self.learn(triangles, seconds)

    def learn(self, triangles, seconds):
        if triangles > self.known:
            self.known, self.pace = triangles, seconds / estimate(self.kind, triangles)[0]

    def expected(self, cells) -> float:
        return self.pace * estimate(self.kind, 2 * cells[0] * cells[1])[0]

    def solve(self, cells, solve):
        """``solve(cells)``, or None when it would take too long or fails."""
        expected = self.expected(cells)
        if expected > LONGEST:
            self.refused = expected if self.refused is None else self.refused
            return None
        if expected >= ANNOUNCED:
            self.say(f"mesh check: solving again on {cells[0]} x {cells[1]} cells, {_about(expected)}")
        start = time.perf_counter()
        try:
            found = solve(cells)
        except FAULTS:
            raise
        except FAILURES as exc:
            self.failed = failure(exc) if self.failed is None else self.failed
            self.spent += time.perf_counter() - start
            return None
        seconds = time.perf_counter() - start
        self.spent += seconds
        self.learn(2 * cells[0] * cells[1], seconds)
        return found

    def search(self, cells, solve):
        """``solve(cells, ...)`` of the search for a grid that is enough, or None when the check would take more than it may."""
        return None if self.spent + self.expected(cells) > self.allowed else self.solve(cells, solve)

    def most(self, cells) -> float:
        """The seconds of all the solves ``decide`` can make for a grid of ``cells``."""
        nx, ny = cells
        if 8 * nx * ny > MOST_TRIANGLES:
            return 2 * self.expected((2 * nx, ny)) if 4 * nx * ny <= MOST_TRIANGLES else 0.0
        total, times = 0.0, 2
        while 2 * times**2 * nx * ny <= MOST_TRIANGLES:
            seconds = self.expected((times * nx, times * ny))
            if seconds > LONGEST or (times > 2 and self.spent + total + seconds > self.allowed):
                break
            total, times = total + seconds, 2 * times
        return total


# ----------------------------------------------------------------------------- the comparison

def _areas(points, triangles):
    p = points[triangles]
    a = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 6
    return np.bincount(triangles.ravel(), np.repeat(a, 3), len(points))


def _rigid(points, values, weights, at):
    """The rigid motion closest to ``values`` (weighted least squares), at the points and at ``at``. ``values`` (N, 3) take
    the six motions in space, (N,) the three of a plate's deflection."""
    centre = (weights[:, None] * points).sum(0) / weights.sum()
    size = np.sqrt((weights * ((points - centre) ** 2).sum(1)).sum() / weights.sum())

    def basis(x):
        y = (x - centre) / size
        if values.ndim == 1:
            return np.stack([np.ones(len(y)), y[:, 0], y[:, 1]], 1)[:, None, :]
        e = np.zeros((len(y), 3, 6))
        e[:, [0, 1, 2], [0, 1, 2]] = 1.0
        e[:, 0, 4], e[:, 0, 5] = y[:, 2], -y[:, 1]
        e[:, 1, 3], e[:, 1, 5] = -y[:, 2], y[:, 0]
        e[:, 2, 3], e[:, 2, 4] = y[:, 1], -y[:, 0]
        return e
    e, v = basis(points), values.reshape(len(points), -1)
    motion = np.linalg.solve(np.einsum("n,nai,naj->ij", weights, e, e), np.einsum("n,nai,na->i", weights, e, v))
    return tuple((basis(x) @ motion).reshape(len(x), *values.shape[1:]) for x in (points, at))


@dataclass(frozen=True)
class Change:
    """How two displacement fields differ. ``deformation``: after each field's closest rigid motion is taken out of it, the
    largest difference over the largest value of the finer; ``total``: the same with the rigid motions left in. ``largest`` is
    the larger of the two fields' largest values without their rigid motion, ``largest_total`` with it (m)."""
    deformation: float
    total: float
    largest: float
    largest_total: float


def displacement_change(coarse_points, coarse, fine_points, fine, fine_triangles) -> float:
    """``compare(...).deformation``."""
    return compare(coarse_points, coarse, fine_points, fine, fine_triangles).deformation


def compare(coarse_points, coarse, fine_points, fine, fine_triangles, *, same=None, weights=None) -> Change:
    """The ``Change`` between two displacement fields, on the vertices of the coarser mesh, which are vertices of the finer
    one too. A large rigid motion would hide the change of the deformation, a small one can make it look large, so both
    are given. Fields (N, 3), or (N,) for a plate's deflection; points (N, 3) or, for a plate, (N, 2). ``same``: the finer
    mesh's vertex of each coarser one, found by position where it is not given. ``weights``: of the finer vertices in the fit of the
    rigid motion, by default the area of ``fine_triangles`` around them."""
    from scipy.spatial import cKDTree
    a, b = (np.column_stack([p, np.zeros(len(p))]) if p.shape[1] == 2 else np.asarray(p, dtype=float)
            for p in (np.asarray(coarse_points, dtype=float), np.asarray(fine_points, dtype=float)))
    if same is None:
        distance, same = cKDTree(b).query(a)
        if distance.max() > 1e-9 * np.ptp(b, axis=0).max():
            raise ValueError("a vertex of the coarser mesh is no vertex of the finer one")
    fine, coarse = np.asarray(fine, dtype=float), np.asarray(coarse, dtype=float)
    rigid_fine, rigid_coarse = _rigid(b, fine, _areas(b, np.asarray(fine_triangles)) if weights is None else weights, a)
    size = lambda v: np.abs(v) if v.ndim == 1 else np.linalg.norm(v, axis=1)      # noqa: E731

    def change(u, v):
        largest, difference = float(size(v).max()), float(size(u - v[same]).max())
        return (difference / largest if largest else 0.0 if difference == 0.0 else float("inf")), \
            max(largest, float(size(u).max()))
    deformation, largest = change(coarse - rigid_coarse, fine - rigid_fine)
    total, largest_total = change(coarse, fine)
    return Change(deformation, total, largest, largest_total)


def rounding_floor(mesh, inputs: dict) -> float:
    """The displacement (m) below which a field is rounding: ``ROUNDING`` times what the loads would move the structure if
    nothing held it in its plane: thermal strain times size, and the summed load over E t, the stiffest answer it has."""
    points, triangles = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles)
    if points.shape[1] == 2:
        points = np.column_stack([points, np.zeros(len(points))])
    length = float(np.linalg.norm(np.ptp(points, axis=0)))
    area = float(_areas(points, triangles).sum())
    plies = inputs.get("layers") or []
    if plies:
        stiffness = sum(float(np.max(p.youngs_modulus)) * float(p.thickness) for p in plies)
        expansion = max(float(np.max(np.abs(p.linear_expansion_coefficient))) if p.linear_expansion_coefficient is not None
                        else 0.0 for p in plies)
    else:
        stiffness, expansion = inputs["youngs_modulus"] * inputs["thickness"], 0.0
    load = area * (abs(inputs.get("gauge_pressure", 0.0)) + float(np.linalg.norm(inputs.get("traction", 0.0))))
    load += sum(float(np.linalg.norm(f)) for f in (inputs.get("force") or {}).values())
    heat = expansion * length * (abs(inputs.get("temperature_change", 0.0)) + length * abs(inputs.get("temperature_gradient", 0.0)))
    return ROUNDING * (heat + load / stiffness)


def largest_von_mises(solved, thickness: float) -> float:
    """The largest von Mises stress (Pa) at the facet centroids on the two faces of an isotropic section, from N and M."""
    m = 6 * np.asarray(solved.moment_per_width) / thickness**2
    n = np.asarray(getattr(solved, "membrane_force_per_width", np.zeros_like(m))) / thickness
    s = np.concatenate([n + m, n - m])
    return float(np.sqrt((s[:, 0]**2 - s[:, 0] * s[:, 1] + s[:, 1]**2 + 3 * s[:, 2]**2).max()))


# ----------------------------------------------------------------------------- the decision on twice the cells

@dataclass(frozen=True)
class Finer:
    """What twice the cells changed, as fractions of the values there: the ``displacement``, the largest one, and the
    ``stress``, the root of the integral of the squared stresses N/h ± 6 M/h² of both faces. ``enough``: a grid whose own change
    is at most ``ENOUGH``, sought only when this one is ``too_coarse``; ``tried``: it was solved, and not extrapolated from coarser ones.
    ``solves``: how many solves it all took."""
    displacement: float
    stress: float
    enough: tuple | None
    solves: int
    tried: bool = True

    @property
    def too_coarse(self) -> bool:
        return max(self.displacement, self.stress) > FINER_LIMIT


def sizes(mesh, solved, inputs) -> np.ndarray:
    """The largest displacement (m) and the size of the stresses (Pa m) of a solve."""
    plies = inputs.get("layers") or []
    thickness = sum(float(p.thickness) for p in plies) if plies else float(inputs["thickness"])
    modulus = max(float(np.max(p.youngs_modulus)) for p in plies) if plies else float(inputs["youngs_modulus"])
    points, triangles = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles)
    if points.shape[1] == 2:
        points = np.column_stack([points, np.zeros(len(points))])
    corner = points[triangles]
    area = np.linalg.norm(np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]), axis=1) / 2
    bending = 6 * np.asarray(solved.moment_per_width) / thickness**2
    direct = np.asarray(getattr(solved, "membrane_force_per_width", np.zeros_like(bending))) / thickness
    square = sum(((direct + way * bending)**2) @ np.array([1.0, 1.0, 2.0]) for way in (1, -1))
    largest = float(np.abs(solved.deflection).max() if hasattr(solved, "deflection")
                    else np.linalg.norm(solved.displacement, axis=1).max())
    stress = float(np.sqrt(square @ area))
    if stress <= NO_STRESS * modulus * largest / np.ptp(points, axis=0).max() * np.sqrt(area.sum()):
        stress = 0.0
    return np.array([largest, stress])


def _relative(coarse, fine):
    """``coarse / fine - 1``, zero where the finer value is."""
    return np.where(fine > 0, coarse / np.where(fine > 0, fine, 1.0) - 1, 0.0)


def decide(cells, own, at, twice=None, search=None) -> Finer | None:
    """The ``Finer`` of a grid of ``cells`` with the ``sizes`` ``own``. ``at(cells) -> sizes`` solves on another grid; ``twice``: the
    sizes on twice the cells where they are known; None from ``at`` is a solve that would take too long or failed. Up to ``MOST_TRIANGLES`` on twice the cells they are taken together, up
    to twice as large a grid one side after the other, whose changes add up; a larger grid is not decided on (None). ``search``: ``at`` for
    the grids beyond, on which nothing is decided."""
    nx, ny = cells
    solves = 0
    if twice is None and 8 * nx * ny <= MOST_TRIANGLES:
        twice, solves = at((2 * nx, 2 * ny)), 1
        if twice is None:
            return None
    if twice is not None:
        change = np.abs(_relative(own, twice))
    elif 4 * nx * ny <= MOST_TRIANGLES:
        pair = at((2 * nx, ny)), at((nx, 2 * ny))
        if any(one is None for one in pair):
            return None
        change, solves = np.abs(sum(_relative(own, one) for one in pair)), 2
    else:
        return None
    if change.max() <= FINER_LIMIT:
        return Finer(*map(float, change), None, solves)
    # the first doubling that changes little when doubled again, or what the squared cell size gives beyond
    times, value, last = 2, twice, change
    while value is not None and 8 * times**2 * nx * ny <= MOST_TRIANGLES:
        finer = (search or at)((2 * times * nx, 2 * times * ny))
        if finer is None:
            break
        last, value, solves = np.abs(_relative(value, finer)), finer, solves + 1
        if last.max() <= ENOUGH:
            break
        times *= 2
    tried = bool(last.max() <= ENOUGH)
    if not tried:
        times = int(np.ceil(times / 2 * np.sqrt(last.max() / ENOUGH)))
    return Finer(*map(float, change), (times * nx, times * ny), solves, tried)


# ----------------------------------------------------------------------------- the second grid

@dataclass(frozen=True)
class SecondGrid:
    cells: tuple            # (nx, ny)
    half: bool
    reason: str             # why not half the cells ("" for the half grid)


def second_grid(counts, *, around: bool, on_vertices, triangle_limit: int) -> SecondGrid | str:
    """The second grid of a document of ``counts`` cells, or the reasons why there is none. ``around``: the surface closes on
    itself along y. ``on_vertices(cells)``: whether every point force lies on a vertex of a grid."""
    nx, ny = counts
    fewest = (FEWEST_CELLS, FEWEST_AROUND if around else FEWEST_CELLS)
    half = (nx // 2, ny // 2)
    if nx % 2 or ny % 2:
        reason = f"{nx} x {ny} cells cannot be halved (an odd count)"
    elif half[0] < fewest[0] or half[1] < fewest[1]:
        reason = f"half of {nx} x {ny} cells is too few"
    elif not on_vertices(half):
        reason = f"a point force is on no vertex of the {half[0]} x {half[1]} grid"
    else:
        return SecondGrid(half, True, "")
    if 8 * nx * ny > triangle_limit:
        return f"{reason}, and twice the cells is above the limit of {triangle_limit} triangles"
    return SecondGrid((2 * nx, 2 * ny), False, reason)


# ----------------------------------------------------------------------------- the report

@dataclass(frozen=True)
class MeshCheck:
    cells: tuple            # the document's grid
    second: SecondGrid
    change: Change
    floor: float            # displacements below it are rounding (m)
    stress_change: float | None
    linear_only: bool       # the document computes failure, which is not repeated
    kind: str               # a key of SECONDS
    triangle_limit: int
    seconds: float
    size_change: float = 0.0        # of the size of the stresses, over that of the finer grid
    finer: Finer | None = None
    refused: float | None = None    # the estimated seconds of a solve that was not made: twice the cells, or a finer grid
    failed: str | None = None       # why a solve on twice the cells, or a finer grid, failed

    @property
    def judged(self) -> float:
        """The change the limit is applied to: the larger of the two."""
        return max(self.change.deformation, self.change.total)

    @property
    def size_limit(self) -> float:
        """The limit of ``size_change``: the half grid's own error is about four times that of the document's."""
        return CHANGE_LIMIT if self.second.half else FINER_LIMIT

    @property
    def verdict(self) -> str:
        """``rounding`` (no displacement to compare), ``speaks_for_displacement``, ``not_shown`` or ``too_coarse``."""
        if self.change.largest <= max(self.floor, ROUNDING * self.change.largest_total):
            return "rounding"
        if self.judged <= CHANGE_LIMIT and self.size_change <= self.size_limit:
            return "speaks_for_displacement"
        if self.finer is not None:
            return "too_coarse" if self.finer.too_coarse else "speaks_for_displacement"
        return "not_shown" if self.judged <= UNSURE_LIMIT else "too_coarse"

    @property
    def large(self) -> bool:
        return self.verdict in ("not_shown", "too_coarse")

    def next_grid(self) -> dict:
        """The grid to try next with its estimated ``seconds`` and ``megabytes``, or the ``triangle_limit`` it exceeds."""
        nx, ny = (2 * n for n in self.cells) if self.finer is None else self.finer.enough
        if 2 * nx * ny > self.triangle_limit:
            return {"cells": [nx, ny], "triangle_limit": self.triangle_limit}
        seconds, megabytes = estimate(self.kind, 2 * nx * ny)
        return {"cells": [nx, ny], "seconds": seconds, "megabytes": megabytes,
                **({"tried": self.finer.tried} if self.finer is not None else {})}

    def next_step(self) -> str:
        step = self.next_grid()
        nx, ny = step["cells"]
        if "triangle_limit" in step:
            return (f"the next grid, {nx} x {ny} cells, is above the limit of {self.triangle_limit} triangles: solve a part of "
                    "the structure, or use galerkin directly")
        seconds, megabytes = step["seconds"], step["megabytes"]
        if megabytes > MOST_MEGABYTES:
            return (f"the next grid, {nx} x {ny} cells, would take about {_memory(megabytes)} for its solve: solve a part of the "
                    "structure, or give that part a finer grid of its own")
        return (f"next, try mesh.subdivision_count [{nx}, {ny}] (estimated {_seconds(seconds)} and {_memory(megabytes)} for its "
                "solve, one thread)"
                + ("" if step.get("tried", True) else ", an extrapolation: the search stopped before it solved a grid that is enough, so check again there"))

    def _stresses(self) -> str:
        if self.stress_change is None:
            return "stresses and reserve factors were not compared"
        return f"the largest von Mises stress changed by {_percent(self.stress_change)} and is not judged"

    def statement(self) -> str:
        """The sentence of the summary, the log and the warning."""
        grid = lambda c: f"{c[0]} x {c[1]}"            # noqa: E731
        coarse, fine = (grid(c) for c in sorted((self.cells, self.second.cells)))
        own = grid(self.cells)
        if self.verdict == "rounding":
            return (f"no displacement to compare between {coarse} and {fine} cells: the largest, {self.change.largest:.2g} m, is "
                    "rounding beside the loads; stresses and reserve factors were not compared")
        text = (f"between {coarse} and {fine} cells the displacement changed by {_percent(self.change.deformation)} of its largest "
                f"value after the closest rigid motion is taken out, and by {_percent(self.change.total)} with it left in "
                f"(the {_percent(CHANGE_LIMIT)} limit is for the larger), and the size of the stresses over the whole structure by "
                f"{_percent(self.size_change)} (limit {_percent(self.size_limit)})")
        if self.finer is not None:
            twice = grid(tuple(2 * n for n in self.cells))
            text += (f"; on {twice} cells the largest displacement differs by {_percent(self.finer.displacement)} and the size of the "
                     f"stresses by {_percent(self.finer.stress)}, which decides (the limit is "
                     f"{_percent(FINER_LIMIT)})")
            if self.finer.too_coarse:
                return text + f": the {own} grid is too coarse; {self._stresses()}; {self.next_step()}"
            return text + f": that speaks for the displacement on the {own} grid; {self._stresses()}"
        if self.verdict == "speaks_for_displacement":
            return (text + f": that speaks for the displacement on the {own} grid"
                    + ("" if self.second.half else ", whose own error is most of this change") + f"; {self._stresses()}")
        if self.refused is not None:
            text += (f" (twice the cells would decide, but take about {_seconds(self.refused)}, more than the "
                     f"{_seconds(LONGEST)} that this check spends on one solve)")
        elif self.failed is not None:
            text += f" (twice the cells would decide, but their solve failed: {self.failed.rstrip('.')})"
        text += f": the {own} grid is not shown to be right"
        if self.verdict == "too_coarse":
            return text + f", the grids are too coarse to judge; {self._stresses()}; refine and check again: {self.next_step()}"
        if self.second.half:
            return (text + f". The change is mostly the error of the {coarse} grid, so {own} may still be good enough; "
                    f"{self._stresses()}; {self.next_step()}")
        return text + f", and the change is mostly its own error; {self._stresses()}; {self.next_step()}"

    def summary(self) -> dict:
        out = {"checked": True, "cells": list(self.cells), "second_cells": list(self.second.cells),
               "second_grid": "half" if self.second.half else "twice"}
        if self.second.reason:
            out["reason"] = self.second.reason
        out["verdict"] = self.verdict
        if self.verdict != "rounding":
            out["displacement_change"] = self.change.deformation
            out["displacement_change_with_rigid_motion"] = self.change.total
            out["displacement_change_limit"] = CHANGE_LIMIT
            out["stress_size_change"], out["stress_size_change_limit"] = self.size_change, self.size_limit
            if self.stress_change is not None:
                out["von_mises_stress_change"] = self.stress_change
            if self.finer is not None:
                out["finer_grid"] = {"cells": [2 * n for n in self.cells], "largest_displacement_change": self.finer.displacement,
                                     "stress_size_change": self.finer.stress, "change_limit": FINER_LIMIT}
        out["statement"] = self.statement()
        if self.large:
            out["next_step"] = self.next_grid()
        if self.linear_only:
            out["scope"] = "the linear solve only; failure and the ply-discount study are not repeated"
        out["solve_seconds"] = round(self.seconds, 6)
        return out


def _percent(fraction) -> str:
    if 0 < fraction < 1e-5:
        return "under 0.001 %"
    return f"{float(f'{100 * fraction:.3g}'):g} %"


def _seconds(s) -> str:
    return "under 1 s" if s < 1 else f"{s:.0f} s" if s < 100 else f"{s / 60:.0f} min" if s < 6000 else f"{s / 3600:.0f} h"


def _about(s) -> str:
    return _seconds(s) if s < 1 else f"about {_seconds(s)}"


def _memory(mb) -> str:
    return "under 0.1 GB" if mb < 100 else f"{mb / 1000:.1f} GB"


@dataclass(frozen=True)
class NotCompared:
    """The entry of a document that asks for the check and whose second solve would take too long (``expected`` seconds) or
    ``failed``, and why."""
    cells: tuple
    second: SecondGrid
    expected: float | None
    failed: str | None = None

    large = True

    def statement(self) -> str:
        if self.expected is None:
            return f"the mesh was not checked: the solve on {self.second.cells[0]} x {self.second.cells[1]} cells failed: {self.failed}"
        advice = (": give an even mesh.subdivision_count, whose check solves half the cells, or solve that grid as a document of its own"
                  if not self.second.half else "")
        return (f"the mesh was not checked: solving on {self.second.cells[0]} x {self.second.cells[1]} cells would take about "
                f"{_seconds(self.expected)}, more than the {_seconds(LONGEST)} that this check spends on one solve{advice}")

    def summary(self) -> dict:
        return {"checked": False, "cells": list(self.cells), "second_cells": list(self.second.cells),
                "second_grid": "half" if self.second.half else "twice", "verdict": "not_compared",
                **({} if self.expected is None else {"estimated_seconds": round(self.expected, 1)}), "statement": self.statement(), "note": self.statement()}


NOT_CHECKED = {"checked": False, "note": "the mesh of this curved shell was not checked; add \"mesh_check\": true to results "
                                         "to solve it on a second grid and compare"}


def second_document(doc, cells):
    """The document on ``cells`` cells, without the check."""
    from .schema import Document
    tree = copy.deepcopy(doc.data)
    tree["mesh"]["subdivision_count"] = [int(n) for n in cells]
    tree["results"].pop("mesh_check")
    out = Document.from_dict(tree)
    out.validate()
    return out


def run(doc, mesh, solved, inputs, grid: SecondGrid, *, solve, displacement, kind, triangle_limit, linear_only, seconds,
        say=lambda text: None):
    """The ``MeshCheck`` of a solved document, or ``NotCompared``. ``solve(document) -> (mesh, engine result)`` and
    ``displacement(mesh, result)``, the vertices' displacements, are ``mechanics_shell``'s. ``seconds``: what the document's own
    solve took. ``say(text)`` is told of long solves before they start."""
    nx, ny = (int(n) for n in doc.si["mesh"]["subdivision_count"])
    clock = Clock(kind, 2 * nx * ny, seconds, say)
    found = clock.solve(grid.cells, lambda cells: solve(second_document(doc, cells)))
    if found is None:
        return NotCompared((nx, ny), grid, clock.refused, clock.failed)
    other_mesh, other = found
    pair = [(mesh, solved), (other_mesh, other)]
    (coarse_mesh, coarse), (fine_mesh, fine) = pair[::-1] if grid.half else pair
    change = compare(coarse_mesh.nodes, displacement(coarse_mesh, coarse), fine_mesh.nodes,
                     displacement(fine_mesh, fine), fine_mesh.triangles)
    stress = None
    if "layers" not in inputs:
        a, b = (largest_von_mises(s, inputs["thickness"]) for s in (coarse, fine))
        stress = abs(a - b) / b if b else 0.0
    own, second = sizes(mesh, solved, inputs), sizes(other_mesh, other, inputs)
    size = float(np.abs(_relative(*((second, own) if grid.half else (own, second))))[1])
    check = MeshCheck((nx, ny), grid, change, rounding_floor(mesh, inputs), stress, linear_only, kind, triangle_limit,
                      clock.spent, size)
    if not check.large:
        return check
    most = clock.most((nx, ny))
    if most >= ANNOUNCED:
        say(f"mesh check: the change is large; deciding on finer grids takes up to about {_seconds(most)} more")

    def measure(cells):
        return sizes(*solve(second_document(doc, cells)), inputs)
    finer = decide((nx, ny), own, lambda cells: clock.solve(cells, measure), None if grid.half else second,
                   lambda cells: clock.search(cells, measure))
    return replace(check, finer=finer, seconds=clock.spent, refused=clock.refused, failed=clock.failed)
