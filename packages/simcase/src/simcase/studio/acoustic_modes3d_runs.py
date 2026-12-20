# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D acoustic modes run (W1): what ``heat3d_runs`` adds for an ``acoustics.modes3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``). It has no temperature (``HEAT = False``) and a
menu of modes (``MODES = True``): a field answer is of one mode (``mode``, 1 to the document's ``mode_count``;
mode 1 when none is named).

- Reading: the engine's reader, in the engine's words and path (``wave3d_common.read``).
- Mesh check: ``simcase.check_acoustics3d`` on a kept mesh (the size bound, the faces, the mode count against
  the free nodes).
- Solving: ``simcase.solve_acoustics3d`` on a server thread.
- Values: per mode its natural frequency (Hz); and the mesh.
- Fields, per node: ``acoustic_pressure`` (the mode's shape, Pa, as simcase scales it: the largest nodal |p| is
  1 Pa and the first node with |p| >= 0.1 Pa is positive), the default.
- The record (``acoustics-modes3d-run-v1``) keeps every mode's shape at the surface nodes (``mode_pressures``:
  modes x surface nodes, float32) and its range per mode.
"""

from __future__ import annotations

import numpy as np

import simcase

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "acoustics.modes3d"
RECORD = "acoustics-modes3d-run-v1"
HEAT = False
MODES = True
ERROR_PATH = True
FIELDS = {"acoustic_pressure": ("nodes", "Pa", "acoustic_pressure_Pa")}
DEFAULT_FIELD = "acoustic_pressure"
RECORD_FIELDS = ()
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: acoustic_pressure"
NO_TEMPERATURE = "an acoustic modes run has no temperature"
MODE_WORDS = "mode: 1 to {count}"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

read = w.read
studio_words = w.studio_words


def check_on_mesh(doc: dict, mesh, refused) -> None:
    w.check_with(simcase.check_acoustics3d, doc, mesh, refused)


class ModeView:
    """One mode of a result: the mesh, its number (1-based), its frequency (Hz) and its shape per node (Pa)."""

    def __init__(self, result, mode: int):
        self.mesh = result.mesh
        self.mode = mode
        self.frequency = float(np.asarray(result.frequency)[mode - 1])
        self.shape = np.asarray(result.acoustic_pressure, dtype=np.float64)[mode - 1]


def at_mode(result, value) -> ModeView:
    return ModeView(result, w.entry_of(len(np.asarray(result.frequency)), value, MODE_WORDS))


def node_values(view: ModeView, field: str) -> np.ndarray:
    if field == "acoustic_pressure":
        return view.shape
    raise KeyError(field)


def tet_values(view, field: str):          # every mode field lives on the nodes
    raise KeyError(field)


def values(result, run, base: dict, mesh: dict) -> dict:
    return {**base,
            "frequencies": [{"mode": j + 1, "frequency": w.quantity(f, "Hz")}
                            for j, f in enumerate(np.asarray(result.frequency, dtype=np.float64))],
            "mode_shape_scaling": "largest nodal |p| = 1 Pa; the first node with |p| >= 0.1 Pa is positive",
            "mesh": mesh}


def probe_values(view: ModeView, mesh, found) -> dict:
    corners = mesh.tets[found.tetrahedron]
    return {"mode": view.mode, "frequency": w.quantity(view.frequency, "Hz"),
            "acoustic_pressure": w.quantity(found.barycentric @ view.shape[corners], "Pa")}


def record_menu(result, kept, tri_tets) -> tuple[dict, dict]:
    used = np.asarray(kept.surface["surface_nodes"], dtype=np.int64)
    shapes = np.asarray(result.acoustic_pressure, dtype=np.float64)[:, used]
    return ({"mode_pressures": shapes.astype(np.float32)},
            {"acoustic_pressure_min": {"values": [float(v) for v in shapes.min(axis=1, initial=0.0)], "unit": "Pa"},
             "acoustic_pressure_max": {"values": [float(v) for v in shapes.max(axis=1, initial=0.0)], "unit": "Pa"}})


def header_lines(view: ModeView) -> list[str]:
    return [f"# mode: {view.mode} ({view.frequency!r} Hz)"]


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
