# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D piezoelectric modes run (M2): what ``heat3d_runs`` adds for a ``piezoelectric.modes3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``). It has no temperature (``HEAT = False``) and a menu of
modes (``MODES = True``): a field answer is of one mode (``mode``, 1 to the document's ``mode_count``; mode 1 when
none is named).

- Reading: the engine's reader, in the engine's words and path. Mesh check: ``simcase.check_piezoelectric_modes3d``.
- Solving: ``simcase.solve_piezoelectric_modes3d`` on a server thread.
- Values: per mode (the short-circuit solve) its resonant frequency (Hz), its relative residual, and from the
  pairing with the open-circuit solve the antiresonant frequency, k^2, the MAC and the pairing (as the summary
  words it); ``frequencies`` lists the resonant frequencies in the form of a natural frequency run, so the screen
  draws a mode as it draws a natural frequency's.
- Fields: the mode's mass-normalised displacement shape at the corner nodes (element order 2 holds its corner nodes
  first; the surface, cut and probe answer them, linear in each tetrahedron): ``mode_shape_magnitude`` (the
  default) and ``mode_shape_x``/``_y``/``_z``, unit "relative".
- The record (``piezoelectric-modes3d-run-v1``) keeps every mode's shape at the surface nodes (``mode_shapes``:
  modes x surface nodes x 3, float32) and its largest magnitude (``mode_shape_max``), as a natural frequency run.
"""

from __future__ import annotations

import numpy as np

import simcase

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "piezoelectric.modes3d"
RECORD = "piezoelectric-modes3d-run-v1"
HEAT = False
MODES = True
ERROR_PATH = True
UNIT = "relative"
_AXES = {"x": 0, "y": 1, "z": 2}
FIELDS = {"mode_shape_magnitude": ("nodes", UNIT, "mode_shape_magnitude"),
          **{f"mode_shape_{a}": ("nodes", UNIT, f"mode_shape_{a}") for a in _AXES}}
DEFAULT_FIELD = "mode_shape_magnitude"
RECORD_FIELDS = ()
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: mode_shape_magnitude, mode_shape_x, mode_shape_y or mode_shape_z"
NO_TEMPERATURE = "a piezoelectric modes run has no temperature"
MODE_WORDS = "mode: 1 to {count}"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

read = w.read
studio_words = w.studio_words


def check_on_mesh(doc: dict, mesh, refused) -> None:
    w.check_with(simcase.check_piezoelectric_modes3d, doc, mesh, refused)


def shapes(result) -> np.ndarray:
    """Every mode's mass-normalised shape at the corner nodes (modes x nodes x 3)."""
    n = int(np.asarray(result.mesh.nodes).shape[0])
    return np.asarray(result.short.mass_normalized_displacement, dtype=np.float64)[:, :n, :]


class ModeView:
    """One mode of a result: the mesh, its number (1-based), its resonant frequency and its shape at the corners."""

    def __init__(self, result, mode: int):
        self.mesh = result.mesh
        self.mode = mode
        self.frequency = float(np.asarray(result.resonant_frequency)[mode - 1])
        self.shape = shapes(result)[mode - 1]


def at_mode(result, value) -> ModeView:
    return ModeView(result, w.entry_of(len(np.asarray(result.resonant_frequency)), value, MODE_WORDS))


def values(result, run, base: dict, mesh: dict) -> dict:
    s = result.summary()
    fr = np.asarray(result.resonant_frequency, dtype=np.float64)
    res = np.asarray(result.short.relative_residual, dtype=np.float64)
    return {**base,
            "frequencies": [{"mode": i + 1, "frequency": w.quantity(fr[i], "Hz"), "relative_residual": float(res[i])}
                            for i in range(len(fr))],
            "modes": s["modes"], "pairing": s["pairing"], "maximum_relative_residual": s["maximum_relative_residual"],
            "mesh": mesh}


def node_values(view: ModeView, field: str) -> np.ndarray:
    if field == "mode_shape_magnitude":
        return np.linalg.norm(view.shape, axis=1)
    return np.ascontiguousarray(view.shape[:, _AXES[field.rsplit("_", 1)[1]]])


def tet_values(view, field: str):          # every mode field lives on the nodes
    raise KeyError(field)


def probe_values(view: ModeView, mesh, found) -> dict:
    corners = mesh.tets[found.tetrahedron][:4]
    u = found.barycentric @ view.shape[corners]
    return {"mode": view.mode, "frequency": w.quantity(view.frequency, "Hz"),
            "mode_shape": {"value": [float(v) for v in u], "unit": UNIT},
            "mode_shape_magnitude": w.quantity(np.linalg.norm(u), UNIT)}


def record_surface(result, kept):
    """Every mode's shape at the surface nodes, and its largest magnitude (the natural frequency record's keys)."""
    used = np.asarray(kept.surface["surface_nodes"], dtype=np.int64)
    s = shapes(result)[:, used, :].astype(np.float32)
    largest = np.linalg.norm(s.astype(np.float64), axis=2).max(axis=1, initial=0.0)
    return s, {"mode_shape_max": {"values": [float(v) for v in largest], "unit": UNIT}}


def header_lines(view: ModeView) -> list[str]:
    return [f"# mode: {view.mode} ({view.frequency!r} Hz)"]


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
