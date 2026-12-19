# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D contact run (N1): what ``heat3d_runs`` adds for a ``mechanics.contact3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``); the shared parts are ``nonlinear3d_runs``.

- Solving: ``simcase.solve_contact3d`` on a server thread; Cancel discards the result. One solve at the
  given loads: no load steps (``step`` is refused, as by every kind without them).
- Values: the structure values, the force imbalance, the active-set iterations, the complementarity
  residual, the bodies, and per contact pair its slave, master, contact force, contact area, largest
  contact pressure and active and multiplier node counts.
- Fields: the structure fields and, per node, ``contact_pressure`` (Pa) and ``gap`` (m): the engine's
  values at the slave multiplier nodes of every pair (a node two pairs share takes the larger pressure
  and the smaller gap) and 0 at every other node. The record keeps ``displacement``,
  ``von_mises_stress`` and ``contact_pressure``.
"""

from __future__ import annotations

import numpy as np

from . import nonlinear3d_runs as common, stress3d_runs
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "mechanics.contact3d"
HEAT = False
ERROR_PATH = True
FIELDS = {**{k: v for k, v in stress3d_runs.FIELDS.items() if k != "temperature"},
          "contact_pressure": ("nodes", "Pa", "contact_pressure_Pa"),
          "gap": ("nodes", "m", "gap_m")}
DEFAULT_FIELD = "contact_pressure"
RECORD_FIELDS = ("displacement", "von_mises_stress", "contact_pressure")
NO_CSV = stress3d_runs.NO_CSV
UNKNOWN_FIELD = ("field: displacement, displacement_magnitude, displacement_x, displacement_y, displacement_z, "
                 "von_mises_stress, stress_xx, stress_yy, stress_zz, stress_xy, stress_yz, stress_xz, "
                 "contact_pressure or gap")
NO_TEMPERATURE = "a contact run has no temperature"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

read = common.read
check_on_mesh = common.checker("check_contact3d")
studio_words = common.studio_words
field_of = common.field_chooser(FIELDS, DEFAULT_FIELD, UNKNOWN_FIELD)


def contact_nodes(result) -> dict:
    """{``contact_pressure``, ``gap``, ``active``}: per node of the mesh; 0 away from the slave nodes."""
    c = result.contact_arrays()
    ids = np.asarray(c["contact_node_ids"], dtype=np.int64)
    n = len(result.mesh.nodes)
    pressure = np.zeros(n)
    np.maximum.at(pressure, ids, np.asarray(c["contact_pressure"], dtype=np.float64))
    gap = np.full(n, np.inf)
    np.minimum.at(gap, ids, np.asarray(c["gap"], dtype=np.float64))
    gap[~np.isfinite(gap)] = 0.0
    active = np.zeros(n, dtype=bool)
    active[ids[np.asarray(c["contact_active"]) != 0]] = True
    return {"contact_pressure": pressure, "gap": gap, "active": active}


def values(result, run, base: dict, mesh: dict) -> dict:
    summary_pairs = {}
    p = next(iter(result.doc.si["physics"].values()))
    for (pair, entry), c, pr in zip(p["contact"].items(), result.contact, result.pairs):
        pressure = np.asarray(c.contact_pressure, dtype=np.float64)
        item = {"slave": entry["slave"],
                "master": result.rigid[pair][2] if pair in result.rigid else entry["master"],
                "contact_force": common.vector(c.contact_force, "N"),
                "contact_area": common.scalar(c.contact_area, "m^2"),
                "maximum_contact_pressure": common.scalar(pressure.max(initial=0.0), "Pa"),
                "multiplier_nodes": int(len(c.nodes)), "active_nodes": int(len(c.active))}
        summary_pairs[pair] = item
    s = result.solid
    return {**base, **common.base_values(result, run),
            "contact": summary_pairs,
            "bodies": [sorted({result.mesh.region_names[r] for r in np.asarray(result.mesh.regions)[tets].tolist()})
                       for tets, _nodes in result.bodies],
            "force_imbalance": common.vector((s.applied_force + s.reaction_force + s.contact_force).sum(axis=0), "N"),
            "active_set_iterations": int(result.engine.iterations),
            "complementarity_residual": common.scalar(result.engine.complementarity_residual, "N m"),
            "mesh": mesh}


def node_values(result, field: str) -> np.ndarray:
    if field in ("contact_pressure", "gap"):
        return contact_nodes(result)[field]
    return common.node_displacement(result, field)


def tet_values(result, field: str) -> np.ndarray:
    return stress3d_runs.tet_values(result, field)


def probe_values(result, mesh, found) -> dict:
    out = {**common.probe_displacement(result, mesh, found), **common.probe_stress(result, found)}
    corners = mesh.tets[found.tetrahedron]
    nodes = contact_nodes(result)
    out["contact_pressure"] = common.scalar(found.barycentric @ nodes["contact_pressure"][corners], "Pa")
    return out


def record_ranges(surface: dict) -> dict:
    return {**common.record_ranges_stress(surface),
            **common.ranges({"contact_pressure": (surface["contact_pressure"], "Pa")})}
