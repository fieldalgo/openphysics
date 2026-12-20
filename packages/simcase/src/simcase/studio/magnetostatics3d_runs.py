# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D magnetostatics run (M2): what ``heat3d_runs`` adds for an ``em.magnetostatics3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``). It has no temperature (``HEAT = False``) and no menu.

- Reading: the engine's reader, in the engine's words and path (``wave3d_common.read``). There is no public check on
  a mesh: a terminal off the flux walls or a coil through a conductor is refused at the solve, in the engine's words.
- Solving: ``simcase.solve_magnetic3d`` on a server thread.
- Values: per port (coil or conductor) its current and flux linkage; the inductance matrix of a linear document; the
  magnetic energy and coenergy; the Newton iterations and residuals of a nonlinear document; the mesh.
- Fields per tetrahedron (centroid values): ``magnetic_flux_density_magnitude`` (|B|, T, the default),
  ``magnetic_flux_density_x``/``_y``/``_z``, ``magnetic_field_magnitude`` (|H|, A/m), ``relative_permeability`` (the
  secant μr the solve ended at) and ``current_density_magnitude`` (|J| of the source, A/m^2).
- The record (``em-magnetostatics3d-run-v1``) keeps every field per surface triangle, with its range.
"""

from __future__ import annotations

import numpy as np

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "em.magnetostatics3d"
RECORD = "em-magnetostatics3d-run-v1"
HEAT = False
ERROR_PATH = True
_AXES = {"x": 0, "y": 1, "z": 2}
FIELDS = {"magnetic_flux_density_magnitude": ("tetrahedra", "T", "magnetic_flux_density_magnitude_T"),
          **{f"magnetic_flux_density_{a}": ("tetrahedra", "T", f"magnetic_flux_density_{a}_T") for a in _AXES},
          "magnetic_field_magnitude": ("tetrahedra", "A/m", "magnetic_field_magnitude_A_per_m"),
          "relative_permeability": ("tetrahedra", "1", "relative_permeability"),
          "current_density_magnitude": ("tetrahedra", "A/m^2", "current_density_magnitude_A_per_m2")}
DEFAULT_FIELD = "magnetic_flux_density_magnitude"
RECORD_FIELDS = tuple(FIELDS)
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: " + ", ".join(FIELDS)
NO_TEMPERATURE = "a magnetostatics run has no temperature"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

read = w.read
studio_words = w.studio_words


def ports_values(summary: dict) -> list:
    """Per port, in document order: its name, kind, current and the summary's own keys (flux linkage, R, L)."""
    return [{"port": name, **p} for name, p in summary["ports"].items()]


def values(result, run, base: dict, mesh: dict) -> dict:
    s = result.summary()
    L = result.inductance
    out = {**base, "ports": ports_values(s), "magnetic_energy": s["magnetic_energy"],
           "magnetic_coenergy": s.get("magnetic_coenergy"),       # a linear document has none (its energy is it)
           "inductance_matrix": None if L is None else {"values": np.asarray(L, dtype=float).tolist(), "unit": "H"}}
    if s.get("newton") is not None:
        out["newton"] = s["newton"]
    for key in ("nonlinear_regions", "magnet_regions"):
        if s.get(key):
            out[key] = s[key]
    out["mesh"] = mesh
    return out


def node_values(result, field: str):            # every magnetic field lives on the tetrahedra
    raise KeyError(field)


def tet_values(result, field: str) -> np.ndarray:
    if field == "magnetic_flux_density_magnitude":
        return w.modulus(result.magnetic_flux_density)
    if field.startswith("magnetic_flux_density_"):
        return np.asarray(result.magnetic_flux_density, dtype=np.float64)[:, _AXES[field[-1]]]
    if field == "magnetic_field_magnitude":
        return w.modulus(result.magnetic_field())
    if field == "relative_permeability":
        return np.asarray(result.relative_permeability(), dtype=np.float64)
    if field == "current_density_magnitude":
        return w.modulus(result.source_current_density)
    raise KeyError(field)


def probe_values(result, mesh, found) -> dict:
    k = found.tetrahedron
    b = np.asarray(result.magnetic_flux_density, dtype=np.float64)[k]
    return {"magnetic_flux_density": {"value": [float(v) for v in b], "unit": "T"},
            "magnetic_flux_density_magnitude": w.quantity(np.linalg.norm(b), "T"),
            "magnetic_field_magnitude": w.quantity(tet_values(result, "magnetic_field_magnitude")[k], "A/m"),
            "relative_permeability": w.quantity(tet_values(result, "relative_permeability")[k], "1")}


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
