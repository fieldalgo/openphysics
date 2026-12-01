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

The estimate does not count the grading yet: ``E-MESH-COUNT`` after meshing is the check until it
does. Lengths are metres here (doubles); the engine's exact pm values are converted once.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

#: the keys of a distance grading, given together
KEYS = ("near", "far", "refinement_distance")
#: points times blocks evaluated at once in the distance (bounds the temporary arrays)
_CHUNK = 2_000_000


@dataclass(frozen=True)
class Grading:
    """One resolved grading: sizes and distance in metres, and the selection's blocks,
    an (B, 6) array of (x0, y0, z0, x1, y1, z1) in metres."""

    near: float
    far: float
    distance: float
    blocks: np.ndarray
    path: str


def resolve(cx, comp, entries: list) -> list:
    """The gradings of ``_mesh_options`` (lengths in pm) resolved on the complex ``cx``."""
    from . import geometry_engine3d as E
    from .geometry_document import GeometryError
    if not entries:
        return []
    V = E._plan_vertices(cx._plan)
    rectangles: dict = {}
    out = []
    for entry in entries:
        path = entry["path"]
        kind, chosen = cx.select(entry["select"])
        if kind != "region":
            raise GeometryError(f"{path}: a distance grading on a boundary selection is not taken yet for 3d "
                                "components; select a region", path=path)
        blocks = []
        for ci in sorted(chosen):
            cell = cx.cells[ci]
            if cell.fine not in rectangles:
                loops = E._cell_loops(cx._plan, V, cell.fine)
                rectangles[cell.fine] = E._rectangles(loops) if all(E._axis_aligned(lp) for lp in loops) else None
            if rectangles[cell.fine] is None:
                raise GeometryError(f"{path}: a distance grading measures the distance to cells with axis-aligned "
                                    f"sides; the selection holds {cell.provenance!r}, which has a sloped side",
                                    path=path)
            z0, z1 = cx.levels[cell.slab], cx.levels[cell.slab + 1]
            for rect in rectangles[cell.fine]:
                (x0, y0), (x1, y1) = rect[0], rect[2]
                blocks.append([E._metres(v) for v in (x0, y0, z0, x1, y1, z1)])
        out.append(Grading(E._metres(entry["near"]), E._metres(entry["far"]), E._metres(entry["distance"]),
                           np.array(blocks, dtype=np.float64).reshape(-1, 6), path))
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


def size_function(gradings: list):
    """meshloom's ``h_field``: a function of an (n, 3) array of points in metres, or None."""
    if not gradings:
        return None
    frozen = tuple(gradings)

    def h_field(points):
        return size_at(points, frozen)
    return h_field
