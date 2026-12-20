# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D eddy-current run (M2): what ``heat3d_runs`` adds for an ``em.eddy_current3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``). It has no temperature (``HEAT = False``) and no menu.
Complex values follow exp(-i omega t).

- Reading: the engine's reader, in the engine's words and path. A terminal off the flux walls or a coil through a
  conductor is refused at the solve, in the engine's words.
- Solving: ``simcase.solve_magnetic3d`` on a server thread.
- Values: the frequency; the impedance matrix Z = R - i omega L (re, im, |Z|), R and L; per port its current; the
  induced power and the power per region; the mesh.
- Fields per tetrahedron: ``magnetic_flux_density_magnitude`` (|B| = sqrt(|Re B|^2 + |Im B|^2), T, the default),
  ``current_density_magnitude`` (|J| = sqrt(sum |J_i|^2), A/m^2) and ``joule_power_density`` (the engine's
  time-averaged loss density, W/m^3).
- The record (``em-eddy-current3d-run-v1``) keeps every field per surface triangle, with its range.
"""

from __future__ import annotations

import numpy as np

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "em.eddy_current3d"
RECORD = "em-eddy-current3d-run-v1"
HEAT = False
ERROR_PATH = True
FIELDS = {"magnetic_flux_density_magnitude": ("tetrahedra", "T", "magnetic_flux_density_magnitude_T"),
          "current_density_magnitude": ("tetrahedra", "A/m^2", "current_density_magnitude_A_per_m2"),
          "joule_power_density": ("tetrahedra", "W/m^3", "joule_power_density_W_per_m3")}
DEFAULT_FIELD = "magnetic_flux_density_magnitude"
RECORD_FIELDS = tuple(FIELDS)
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: " + ", ".join(FIELDS)
NO_TEMPERATURE = "an eddy-current run has no temperature"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

read = w.read
studio_words = w.studio_words


def values(result, run, base: dict, mesh: dict) -> dict:
    s = result.summary()
    z = np.asarray(result.impedance(), dtype=complex)
    r, ell = result.resistance_inductance()
    names = list(s["ports"])
    return {**base, "frequency": s["frequency"],
            "ports": [{"port": n, **s["ports"][n]} for n in names],
            "impedance_matrix": [[{**w.complex_value(z[i, j], "Ohm"), "port_row": names[i], "port_column": names[j]}
                                  for j in range(len(names))] for i in range(len(names))],
            "resistance_matrix": {"values": np.asarray(r, dtype=float).tolist(), "unit": "Ohm"},
            "inductance_matrix": {"values": np.asarray(ell, dtype=float).tolist(), "unit": "H"},
            "induced_power": s["induced_power"], "region_power": s["region_power"], "mesh": mesh}


def node_values(result, field: str):            # every eddy-current field lives on the tetrahedra
    raise KeyError(field)


def tet_values(result, field: str) -> np.ndarray:
    if field == "magnetic_flux_density_magnitude":
        return w.modulus(result.magnetic_flux_density)
    if field == "current_density_magnitude":
        return w.modulus(result.current_density)
    if field == "joule_power_density":
        return np.asarray(result.loss_density, dtype=np.float64)
    raise KeyError(field)


def probe_values(result, mesh, found) -> dict:
    k = found.tetrahedron
    return {"magnetic_flux_density_magnitude": w.quantity(tet_values(result, "magnetic_flux_density_magnitude")[k], "T"),
            "current_density_magnitude": w.quantity(tet_values(result, "current_density_magnitude")[k], "A/m^2"),
            "joule_power_density": w.quantity(tet_values(result, "joule_power_density")[k], "W/m^3")}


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
