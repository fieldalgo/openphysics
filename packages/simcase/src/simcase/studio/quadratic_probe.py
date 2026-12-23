# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The values of ten-node displacements between the corners, for a run's probe.

A run keeps its fields at the corner nodes, which the surface, the sections and their CSV files are drawn from, linearly
between them. Second-order elements also have a value at the middle of each edge; without it a probe inside an element is off
by the element's curvature. The solve child writes those values beside the corners' (``save``), and ``value`` is the
element's own quadratic interpolation (galerkin's ``QuadraticMesh3D``: straight edges, so the barycentric coordinates of the
tetrahedron are those of the element). A first-order run has no such file and is linear.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

#: the edges of a tetrahedron, in the order of the ten-node element's nodes 4 to 9
EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
TETS = "edge_of_tetrahedron"


def _file(out: Path, name: str) -> Path:
    return Path(out) / f"{name}_at_edges.npy"


def save(out: Path, result, names) -> None:
    """The fields ``names`` of ``result`` (its nodes on the last but one axis) at the edge middles, when it has them."""
    mesh = getattr(result, "quadratic", None)
    if mesh is None:
        return
    corners = int(result.mesh.num_nodes)
    np.save(_file(out, TETS), np.asarray(mesh.tets)[:, 4:] - corners, allow_pickle=False)
    for name in names:
        np.save(_file(out, name), np.asarray(getattr(result, name))[..., corners:, :], allow_pickle=False)


def load(out: Path, names) -> dict:
    """What ``save`` wrote, ``{}`` for a first-order run."""
    return {name: np.load(_file(out, name), allow_pickle=False) for name in (TETS, *names)} if _file(out, TETS).exists() else {}


def value(found, corners: np.ndarray, edges: dict, name: str, entry=...) -> np.ndarray:
    """The field at the point ``found``: ``corners`` are its values at the tetrahedron's corner nodes; ``entry`` picks the
    mode of a field that has one."""
    b = np.asarray(found.barycentric)
    if not edges:
        return b @ corners
    middle = edges[name][entry][edges[TETS][found.tetrahedron]]
    return (b * (2 * b - 1)) @ corners + np.array([4 * b[i] * b[j] for i, j in EDGES]) @ middle
