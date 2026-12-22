# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D conjugate heat run: what ``heat3d_runs`` adds for a ``thermal.conjugate3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``). As for induction heating, the temperature is a field
like the others (``HEAT = False``: no study time and no thermal extremes view) that the record keeps the heat
page's way (``result.temperature`` per surface node); the flow speed is the record's other field; no menu.

- Reading: the engine's reader, in the engine's words and path (``wave3d_common.read``).
- Boundary names, the flow's corner and size bounds and the temperature unknowns: ``check_on_mesh`` runs the engine's
  public ``check_conjugate_heat3d`` on a kept mesh; nothing is solved.
- Solving: ``simcase.solve_conjugate_heat3d`` on a server thread.
- Values: the temperature range and mean of every region, the pressure drop, the outlet mixing-cup temperatures, the
  heat each solid gives the fluid, the energy balance, the largest cell Peclet number, the warnings and the mesh.
- Fields, at the kept mesh's vertices: ``temperature`` (K, the default) and ``velocity_magnitude`` (m/s, zero in the
  solids). The corner split of the flow adds vertices after the kept ones and leaves those unchanged, so the
  values of the kept vertices are the first ones.
"""

from __future__ import annotations

import numpy as np

import simcase

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "thermal.conjugate3d"
RECORD = "thermal-conjugate3d-run-v1"
HEAT = False
ERROR_PATH = True
FIELDS = {"temperature": ("nodes", "K", "temperature_K"),
          "velocity_magnitude": ("nodes", "m/s", "velocity_magnitude_m_s")}
DEFAULT_FIELD = "temperature"
RECORD_FIELDS = ("velocity_magnitude",)
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: temperature or velocity_magnitude"
NO_TEMPERATURE = "a conjugate heat run shows its temperature as a field (field: temperature)"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

read = w.read
studio_words = w.studio_words


def check_on_mesh(doc: dict, mesh, refused) -> None:
    """The boundary names and bounds on a kept mesh: the engine's ``check_conjugate_heat3d``; nothing is solved."""
    w.check_with(simcase.check_conjugate_heat3d, doc, mesh, refused)


def _kept(result) -> int:
    """The number of the kept mesh's vertices: the solve mesh's, less one per split corner tetrahedron."""
    return len(result.mesh.nodes) - int(result.prepared.split)


def values(result, run, base: dict, mesh: dict) -> dict:
    s = result.summary()
    temps = {r: {k: v for k, v in t.items()} for r, t in s["temperature_by_region"].items()}
    return {**base, "temperature_by_region": temps, "pressure_drop": s["pressure_drop"],
            "mixing_cup_temperature": s["mixing_cup_temperature"],
            "solid_to_fluid_heat_rate": s["solid_to_fluid_heat_rate"],
            "relative_energy_balance": s["energy_balance"]["relative_energy_balance"],
            "maximum_cell_peclet_number": s["maximum_cell_peclet_number"],
            "flow_model": s["flow_model"], "element_order": s["element_order"], "warnings": s["warnings"],
            "mesh": mesh}


def node_values(result, field: str) -> np.ndarray:
    n = _kept(result)
    if field == "temperature":
        return result.temperature[:n]
    if field == "velocity_magnitude":
        out = np.zeros(len(result.mesh.nodes))
        speed = np.linalg.norm(np.asarray(result.flow.velocity, dtype=np.float64)[:len(result.prepared.fluid_mesh.nodes)],
                               axis=1)
        out[result.flow_node_map()] = speed
        return out[:n]
    raise KeyError(field)


def tet_values(result, field: str) -> np.ndarray:
    raise KeyError(field)


def probe_values(result, mesh, found) -> dict:
    """The temperature and speed at the point (P1 of the vertex values in the tetrahedron)."""
    corners = mesh.tets[found.tetrahedron][:4]
    out = {}
    for name in FIELDS:
        value = float(found.barycentric @ node_values(result, name)[corners])
        out[name] = w.quantity(value, FIELDS[name][1])
    return out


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
