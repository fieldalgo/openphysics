# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D topology optimization run (R12): what ``heat3d_runs`` adds for a ``mechanics.topology3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``). It has no temperature (``HEAT = False``) and no menu.

- Reading: the engine's reader, in the engine's words and path (``wave3d_common.read``).
- Supports and loads: ``check_on_mesh`` runs the engine's public ``check_topology3d`` on a kept mesh (fixed supports
  that leave a body free, a load on no free displacement, the size bound); nothing is solved.
- Solving: ``simcase.solve_topology3d`` on a server thread.
- Values: the compliance at the start (the uniform design) and at the end, the history of the compliance and of the
  volume fraction (one entry per update and the start), the largest design change of the last update, the update
  count and why the run stopped, the largest displacement of the final design, and the mesh.
- Fields: ``filtered_density`` (the physical density rho, 0 = void, 1 = solid; the default) and ``design_density``
  (the design variables x) per tetrahedron; ``displacement_magnitude`` (|u| of the final design, m) per node.
- The record (``mechanics-topology3d-run-v1``) keeps each field at the surface (the densities per surface triangle,
  |u| per surface node) with its range.
"""

from __future__ import annotations

import numpy as np

import simcase

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "mechanics.topology3d"
RECORD = "mechanics-topology3d-run-v1"
HEAT = False
ERROR_PATH = True
FIELDS = {"filtered_density": ("tetrahedra", "1", "filtered_density"),
          "design_density": ("tetrahedra", "1", "design_density"),
          "displacement_magnitude": ("nodes", "m", "displacement_magnitude_m")}
DEFAULT_FIELD = "filtered_density"
RECORD_FIELDS = tuple(FIELDS)
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: filtered_density, design_density or displacement_magnitude"
NO_TEMPERATURE = "a topology optimization run has no temperature"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

read = w.read
studio_words = w.studio_words


def check_on_mesh(doc: dict, mesh, refused) -> None:
    """The supports and loads on a kept mesh: the engine's ``check_topology3d``; nothing is solved."""
    w.check_with(simcase.check_topology3d, doc, mesh, refused)


def values(result, run, base: dict, mesh: dict) -> dict:
    c = np.asarray(result.compliance, dtype=np.float64)
    v = np.asarray(result.volume_fraction, dtype=np.float64)
    u = np.asarray(result.relative_update, dtype=np.float64)
    return {**base, "initial_compliance": w.quantity(c[0], "J"), "compliance": w.quantity(c[-1], "J"),
            "compliance_history": {"values": c.tolist(), "unit": "J"},
            "volume_fraction_history": v.tolist(), "final_volume_fraction": float(v[-1]),
            "last_relative_update": float(u[-1]) if len(u) else None,
            "iterations": int(result.iteration_count), "reason": str(result.reason),
            "maximum_displacement": w.quantity(result.maximum_displacement, "m"),
            "mesh": mesh}


def node_values(result, field: str) -> np.ndarray:
    if field == "displacement_magnitude":
        return np.linalg.norm(np.asarray(result.displacement, dtype=np.float64), axis=1)
    raise KeyError(field)


def tet_values(result, field: str) -> np.ndarray:
    if field == "filtered_density":
        return np.asarray(result.filtered_density, dtype=np.float64)
    if field == "design_density":
        return np.asarray(result.design_density, dtype=np.float64)
    raise KeyError(field)


def probe_values(result, mesh, found) -> dict:
    """The tetrahedron's densities and |u| at the point (P1 in the tetrahedron)."""
    k = found.tetrahedron
    corners = mesh.tets[k][:4]
    u = found.barycentric @ np.asarray(result.displacement, dtype=np.float64)[corners]
    return {"filtered_density": w.quantity(tet_values(result, "filtered_density")[k], "1"),
            "design_density": w.quantity(tet_values(result, "design_density")[k], "1"),
            "displacement": {"value": [float(x) for x in u], "unit": "m"},
            "displacement_magnitude": w.quantity(np.linalg.norm(u), "m")}


def record_ranges(fields: dict) -> dict:
    out = {}
    for name, v in fields.items():
        out.update(w.ranges(name, v, FIELDS[name][1]))
    return out


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
