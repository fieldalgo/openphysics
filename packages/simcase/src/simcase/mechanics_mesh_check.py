# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``results.mesh_check`` of ``mechanics.plate2d`` and ``mechanics.shell3d``: the document solved on a second grid.

One mesh cannot show that a shell's displacement is wrong: with facets too coarse the false field can be as smooth as a
right one (docs/packages/galerkin/shell.md). Two meshes show it. The second grid has half the cells where it can, twice
the cells otherwise (``second_grid``); the results stay those of the document's own grid. The number reported is the largest
CHANGE of the displacement between the two, never an error: with half the cells it is mostly the error of the coarser
grid, so a small change speaks for the document's grid and a large one only says that it is not shown to be right.
``mechanics_shell`` calls this module; docs/packages/simcase/mechanics_shell.md holds the contract.
"""

from __future__ import annotations

import copy
from dataclasses import dataclass
import time

import numpy as np

KEY = "results.mesh_check"
CODE = "W-MESH-CHANGE"
#: a change above this fraction of the largest displacement warns (between the 3.1 % and 8.1 % of 60 measured pairs)
CHANGE_LIMIT = 0.05
#: the fewest cells the half grid keeps along a side, and around a closed surface
FEWEST_CELLS, FEWEST_AROUND = 2, 4
#: seconds and MB of one solve, a (T / T0) ** b for T triangles, from runs with one thread on one Linux machine
SECONDS = {"isotropic_plate": (10.3, 20000, 1.4), "laminated_plate": (11.0, 8192, 1.9), "shell": (65.0, 8192, 1.7)}
MEGABYTES = {"isotropic_plate": (265.0, 8192, 1.17), "laminated_plate": (835.0, 8192, 1.26), "shell": (2440.0, 8192, 1.2)}


def estimate(kind: str, triangles: int) -> tuple[float, float]:
    """``(seconds, MB)`` of one solve on a grid of ``triangles`` triangles; ``kind`` is a key of ``SECONDS``."""
    return tuple(a * (triangles / t0) ** b for a, t0, b in (SECONDS[kind], MEGABYTES[kind]))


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


def displacement_change(coarse_points, coarse, fine_points, fine, fine_triangles) -> float:
    """The largest difference of two displacement fields on the vertices of the coarser mesh, which are vertices of the finer
    one too, over the largest displacement of the finer. The rigid motion closest to the finer field is taken from both
    first, or a large one would hide the change of the deformation. Fields (N, 3), or (N,) for a plate's deflection;
    points (N, 3) or, for a plate, (N, 2)."""
    from scipy.spatial import cKDTree
    a, b = (np.column_stack([p, np.zeros(len(p))]) if p.shape[1] == 2 else np.asarray(p, dtype=float)
            for p in (np.asarray(coarse_points, dtype=float), np.asarray(fine_points, dtype=float)))
    distance, same = cKDTree(b).query(a)
    if distance.max() > 1e-9 * np.ptp(b, axis=0).max():
        raise ValueError("a vertex of the coarser mesh is no vertex of the finer one")
    fine, coarse = np.asarray(fine, dtype=float), np.asarray(coarse, dtype=float)
    rigid_fine, rigid_coarse = _rigid(b, fine, _areas(b, np.asarray(fine_triangles)), a)
    size = lambda v: np.abs(v) if v.ndim == 1 else np.linalg.norm(v, axis=1)      # noqa: E731
    largest = float(size(fine - rigid_fine).max())
    if largest == 0.0:
        return 0.0 if not np.any(coarse - rigid_coarse) else float("inf")
    return float(size((coarse - rigid_coarse) - (fine[same] - rigid_fine[same])).max()) / largest


def largest_von_mises(solved, thickness: float) -> float:
    """The largest von Mises stress (Pa) at the facet centroids on the two faces of an isotropic section, from N and M."""
    m = 6 * np.asarray(solved.moment_per_width) / thickness**2
    n = np.asarray(getattr(solved, "membrane_force_per_width", np.zeros_like(m))) / thickness
    s = np.concatenate([n + m, n - m])
    return float(np.sqrt((s[:, 0]**2 - s[:, 0] * s[:, 1] + s[:, 1]**2 + 3 * s[:, 2]**2).max()))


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
    displacement_change: float
    stress_change: float | None
    linear_only: bool
    kind: str               # a key of SECONDS
    triangle_limit: int
    seconds: float

    @property
    def large(self) -> bool:
        return not self.displacement_change <= CHANGE_LIMIT

    def next_grid(self) -> dict:
        """The grid to try next with its estimated ``seconds`` and ``megabytes``, or the ``triangle_limit`` it exceeds."""
        nx, ny = (2 * n for n in self.cells)
        if 2 * nx * ny > self.triangle_limit:
            return {"cells": [nx, ny], "triangle_limit": self.triangle_limit}
        seconds, megabytes = estimate(self.kind, 2 * nx * ny)
        return {"cells": [nx, ny], "seconds": seconds, "megabytes": megabytes}

    def next_step(self) -> str:
        step = self.next_grid()
        nx, ny = step["cells"]
        if "triangle_limit" in step:
            return (f"the next grid, {nx} x {ny} cells, is above the limit of {self.triangle_limit} triangles: solve a part of "
                    "the structure, or use galerkin directly")
        seconds, megabytes = step["seconds"], step["megabytes"]
        return (f"next, try mesh.subdivision_count [{nx}, {ny}] (estimated {_seconds(seconds)} and {_memory(megabytes)} for its "
                "solve, one thread)")

    def statement(self) -> str:
        """The sentence of the summary, the log and the warning."""
        grid = lambda c: f"{c[0]} x {c[1]}"            # noqa: E731
        coarse, fine = sorted((self.cells, self.second.cells))
        text = (f"the displacement changed by {100 * self.displacement_change:.3g} % of its largest value between {grid(coarse)} "
                f"and {grid(fine)} cells")
        own = grid(self.cells)
        if not self.large:
            return text + f"; that speaks for the {own} grid" + ("" if self.second.half else
                                                                    ", whose own error is most of this change")
        if self.second.half:
            return (text + f": the {own} grid is not shown to be right. The change is mostly the error of the {grid(coarse)} "
                    f"grid, so {own} may still be good enough; {self.next_step()}")
        return (text + f": the {own} grid is not shown to be right, and the change is mostly its own error; "
                f"{self.next_step()}")

    def summary(self) -> dict:
        out = {"checked": True, "cells": list(self.cells), "second_cells": list(self.second.cells),
               "second_grid": "half" if self.second.half else "twice"}
        if self.second.reason:
            out["reason"] = self.second.reason
        out["displacement_change"] = self.displacement_change
        out["displacement_change_limit"] = CHANGE_LIMIT
        if self.stress_change is not None:
            out["von_mises_stress_change"] = self.stress_change
        out["statement"] = self.statement()
        if self.large:
            out["next_step"] = self.next_grid()
        if self.linear_only:
            out["scope"] = "the linear solve only; failure and the ply-discount study are not repeated"
        out["solve_seconds"] = round(self.seconds, 6)
        return out


def _seconds(s) -> str:
    return "under 1 s" if s < 1 else f"{s:.0f} s" if s < 100 else f"{s / 60:.0f} min" if s < 6000 else f"{s / 3600:.0f} h"


def _memory(mb) -> str:
    return "under 0.1 GB" if mb < 100 else f"{mb / 1000:.1f} GB"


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


def run(doc, mesh, solved, inputs, grid: SecondGrid, *, solve, displacement, kind, triangle_limit, linear_only):
    """The ``MeshCheck`` of a solved document. ``solve(document) -> (mesh, engine result)`` and ``displacement(mesh, result)``,
    the vertices' displacements, are ``mechanics_shell``'s."""
    start = time.perf_counter()
    other_mesh, other = solve(second_document(doc, grid.cells))
    seconds = time.perf_counter() - start
    pair = [(mesh, solved), (other_mesh, other)]
    (coarse_mesh, coarse), (fine_mesh, fine) = pair[::-1] if grid.half else pair
    change = displacement_change(coarse_mesh.nodes, displacement(coarse_mesh, coarse), fine_mesh.nodes,
                                 displacement(fine_mesh, fine), fine_mesh.triangles)
    stress = None
    if "layers" not in inputs:
        a, b = (largest_von_mises(s, inputs["thickness"]) for s in (coarse, fine))
        stress = abs(a - b) / b if b else 0.0
    nx, ny = (int(n) for n in doc.si["mesh"]["subdivision_count"])
    return MeshCheck((nx, ny), grid, change, stress, linear_only, kind, triangle_limit, seconds)
