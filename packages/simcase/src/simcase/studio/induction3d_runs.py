# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D induction heating run (W1): what ``heat3d_runs`` adds for an ``em.induction_heating3d``
document.

The kind's answers module (``run_kinds.RunKind.answers``). Its temperature is the steady one the induced loss
gives, a field like the others (``HEAT = False``: no study time and no thermal extremes view; the temperature
range is in the values).

- Reading: the engine's reader, in the engine's words and path (``wave3d_common.read``). There is no public
  check on a mesh: a coil through the conductor or outside the mesh is refused at the solve, in the engine's
  words and path.
- Solving: ``simcase.solve_induction_heating3d`` on a server thread.
- Values, from the run's summary: the frequency; the induced power and the generated and outward heat rates;
  per coil its current, turns, resistance R, inductance L and reactance omega L (omega = 2 pi f); per region its
  induced power; the heat rate per prescribed-temperature boundary; the temperature range; and the mesh.
- Fields: ``temperature`` (K, per node, the default); per tetrahedron ``magnetic_flux_density_magnitude``
  (|B| = sqrt(|Re B|^2 + |Im B|^2), T), ``loss_density`` (W/m^3) and ``heat_flux_magnitude`` (W/m^2).
- The record (``em-induction-heating3d-run-v1``) keeps the temperature per surface node and the three
  tetrahedron fields per surface triangle, with their ranges.
"""

from __future__ import annotations

import math

import numpy as np

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "em.induction_heating3d"
RECORD = "em-induction-heating3d-run-v1"
HEAT = False
ERROR_PATH = True
#: field -> (where it lives, unit, CSV column)
FIELDS = {"temperature": ("nodes", "K", "temperature_K"),
          "magnetic_flux_density_magnitude": ("tetrahedra", "T", "magnetic_flux_density_magnitude_T"),
          "loss_density": ("tetrahedra", "W/m^3", "loss_density_W_per_m3"),
          "heat_flux_magnitude": ("tetrahedra", "W/m^2", "heat_flux_magnitude_W_per_m2")}
DEFAULT_FIELD = "temperature"
RECORD_FIELDS = ("magnetic_flux_density_magnitude", "loss_density", "heat_flux_magnitude")
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: temperature, magnetic_flux_density_magnitude, loss_density or heat_flux_magnitude"
NO_TEMPERATURE = "an induction heating run gives its temperature range in its values"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

read = w.read
studio_words = w.studio_words


def values(result, run, base: dict, mesh: dict) -> dict:
    s = result.summary()
    f = float(s["frequency"]["value"])
    coils = []
    for name, c in s["coils"].items():
        inductance = float(c["inductance"]["value"] if isinstance(c["inductance"], dict) else c["inductance"])
        coils.append({"coil": name, "turns": c["turns"], "current": c["current"], "resistance": c["resistance"],
                      "inductance": w.quantity(inductance, "H"),
                      "reactance": w.quantity(2 * math.pi * f * inductance, "Ohm")})
    t = np.asarray(result.temperature, dtype=np.float64)
    return {**base,
            "frequency": s["frequency"],
            "induced_power": s["balance"]["induced_power"],
            "generated_heat_rate": s["balance"]["generated_heat_rate"],
            "outward_heat_rate": s["balance"]["outward_heat_rate"],
            "coils": coils,
            "regions": {name: r["induced_power"] for name, r in s["regions"].items()},
            "heat_rate_by_boundary": {k: w.quantity(v, "W") for k, v in result.heat_rates_by_boundary().items()},
            "temperature_min": w.quantity(t.min(), "K"),
            "temperature_max": w.quantity(t.max(), "K"),
            "mesh": mesh}


def node_values(result, field: str) -> np.ndarray:
    if field == "temperature":
        return np.asarray(result.temperature, dtype=np.float64)
    raise KeyError(field)


def tet_values(result, field: str) -> np.ndarray:
    if field == "magnetic_flux_density_magnitude":
        return w.modulus(result.magnetic_flux_density())
    if field == "loss_density":
        return np.asarray(result.loss_density, dtype=np.float64)
    if field == "heat_flux_magnitude":
        return np.linalg.norm(np.asarray(result.thermal.heat_flux, dtype=np.float64), axis=1)
    raise KeyError(field)


def probe_values(result, mesh, found) -> dict:
    corners = mesh.tets[found.tetrahedron]
    t = float(found.barycentric @ np.asarray(result.temperature, dtype=np.float64)[corners])
    k = found.tetrahedron
    return {"temperature": w.quantity(t, "K"),
            "magnetic_flux_density_magnitude": w.quantity(tet_values(result, "magnetic_flux_density_magnitude")[k], "T"),
            "loss_density": w.quantity(result.loss_density[k], "W/m^3"),
            "heat_flux_magnitude": w.quantity(tet_values(result, "heat_flux_magnitude")[k], "W/m^2")}


def record_ranges(fields: dict) -> dict:
    out = {}
    for name, values in fields.items():
        out.update(w.ranges(name, values, FIELDS[name][1]))
    return out


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
