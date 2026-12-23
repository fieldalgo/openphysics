# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D natural frequency run (M1): what ``heat3d_runs`` adds for a ``mechanics.modes3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``). It has no temperature (``HEAT = False``) and
it has modes (``MODES = True``): a field answer (surface, cut, probe, CSV) is of one mode, chosen by
``mode`` (1 to the document's ``mode_count``; mode 1 when none is named). ``at_mode`` gives the view of
one mode the field functions read.

- Reading (``read``): the engine's reader, with Studio's words for a missing Young's modulus, Poisson
  ratio or mass density and a Poisson ratio outside (-1, 0.5); any other refusal (a mode count out of
  range, a load key) in the engine's words, with its path.
- Supports: ``check_on_mesh`` runs the engine's public ``check_modes3d`` on a kept mesh (the size bound,
  supports that leave a body free to move or turn, a mode count above the free components).
- Solving: ``simcase.solve_modes3d`` on a server thread; Cancel discards the result.
- Values: the run, component and document digest; ``frequencies`` (per mode: its number, the frequency
  in Hz and the relative residual), ``close_pairs`` and ``mass_total``; the mesh.
- Fields: the mass-normalised mode shape (``mode_shape``, a vector per node), its magnitude (the
  default) and its x, y and z components. A mass-normalised shape has no length: its unit is
  "relative" (its scale is the normalisation's, φᵀMφ = 1), never metres.
- Exports: ``frequencies.csv`` (mode, frequency_Hz, relative_residual) beside cut.csv, surface.csv (of
  one mode) and run.json. The record keeps the shape of every mode at the surface nodes
  (``mode_shapes``, modes x surface nodes x 3, float32) and its largest magnitude.
"""

from __future__ import annotations

import copy
import csv
import io
import re

import numpy as np

import simcase
from simcase import Document, DocumentError

from . import stress3d_runs
from .elasticity3d_runs import refuse_connections
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "mechanics.modes3d"
HEAT = False
MODES = True
UNIT = "relative"
_AXES = {"x": 0, "y": 1, "z": 2}
#: field -> (where it lives, unit, CSV column)
FIELDS = {"mode_shape": ("nodes", UNIT, None),
          "mode_shape_magnitude": ("nodes", UNIT, "mode_shape_magnitude"),
          **{f"mode_shape_{a}": ("nodes", UNIT, f"mode_shape_{a}") for a in _AXES}}
DEFAULT_FIELD = "mode_shape_magnitude"
RECORD_FIELDS = ()
NO_CSV = "field: {field} is a vector; export mode_shape_x, mode_shape_y and mode_shape_z"
UNKNOWN_FIELD = "field: mode_shape, mode_shape_magnitude, mode_shape_x, mode_shape_y or mode_shape_z"
NO_TEMPERATURE = "a natural frequency run has no temperature"
MODE_WORDS = "mode: 1 to {count}"
EXPORTS = ("frequencies.csv",)
NO_SUCH_EXPORT = "no such export: frequencies.csv, cut.csv, surface.csv or run.json"
PROPERTY_WORDS = {**stress3d_runs.PROPERTY_WORDS, "mass_density": "Mass density"}
_MODE = re.compile(r"[0-9]{1,4}", re.ASCII)

studio_words = stress3d_runs.studio_words


def _words(code, path, message) -> str:
    """Studio's words of an engine refusal: the thermal stress run's, and a missing mass density."""
    found = stress3d_runs._MATERIAL_KEY.fullmatch(path or "")
    if found and code == "E-PROPERTY-MISSING" and found.group(2) in PROPERTY_WORDS:
        return f"{PROPERTY_WORDS[found.group(2)]} is missing for {found.group(1)}."
    return stress3d_runs._words(code, path, message)


def _refusal(exc: DocumentError):
    errors = [d for d in getattr(exc, "diagnostics", None) or [] if getattr(d, "severity", None) == "error"]
    if len(errors) == 1:
        d = errors[0]
        return _words(d.code, d.path, d.message), d.code, d.path
    code, path = getattr(exc, "code", None), getattr(exc, "path", None)
    return _words(code, path, getattr(exc, "message", None) or str(exc)), code, path


def read(doc: dict, refused) -> None:
    """Read a ``mechanics.modes3d`` document as Run does: the engine's reader, Studio's words."""
    try:
        Document.from_dict(copy.deepcopy(doc))
    except DocumentError as exc:
        words, code, path = _refusal(exc)
        raise refused(400, words, code=code, path=path) from exc
    refuse_connections(doc, refused)


def check_on_mesh(doc: dict, mesh, refused) -> None:
    """The supports and the mode count on a kept mesh: the engine's ``check_modes3d``; nothing is solved."""
    try:
        simcase.check_modes3d(Document.from_dict(copy.deepcopy(doc)), mesh)
    except DocumentError as exc:
        words, code, path = _refusal(exc)
        raise refused(400, words, code=code, path=path) from exc


class ModeView:
    """One mode of a result, as the field functions read it: the mesh, the mode's shape (nodes x 3), its
    number (1-based) and frequency."""

    def __init__(self, result, mode: int):
        self.mesh = result.mesh
        self.mode = mode
        self.shape = np.asarray(result.mass_normalized_displacement, dtype=np.float64)[mode - 1]
        self.frequency = float(np.asarray(result.frequency)[mode - 1])


def mode_count(result) -> int:
    return int(len(np.asarray(result.frequency)))


def mode_of(result, value) -> int:
    """The 1-based mode a request names (a decimal integer, as text or a number; mode 1 when None)."""
    count = mode_count(result)
    if value is None:
        return 1
    text = str(value) if isinstance(value, (str, int)) and not isinstance(value, bool) else None
    if text is None or not _MODE.fullmatch(text) or not 1 <= int(text) <= count:
        raise ValueError(MODE_WORDS.format(count=count))
    return int(text)


def at_mode(result, value) -> ModeView:
    return ModeView(result, mode_of(result, value))


def values(result, run, base: dict, mesh: dict) -> dict:
    """The run's values: ``base``, the frequencies with their residuals, the close pairs and the mass,
    then ``mesh``; as JSON values."""
    f = np.asarray(result.frequency, dtype=np.float64)
    r = np.asarray(result.relative_residual, dtype=np.float64)
    return {**base,
            "frequencies": [{"mode": i + 1, "frequency": {"value": float(f[i]), "unit": "Hz"},
                             "relative_residual": float(r[i])} for i in range(len(f))],
            "close_pairs": result.close_pairs(),
            "mass_total": {"value": float(result.mass_total), "unit": "kg"},
            "mesh": mesh}


def node_values(view: ModeView, field: str) -> np.ndarray:
    if field == "mode_shape":
        return view.shape
    if field == "mode_shape_magnitude":
        return np.linalg.norm(view.shape, axis=1)
    return np.ascontiguousarray(view.shape[:, _AXES[field.rsplit("_", 1)[1]]])


def tet_values(view: ModeView, field: str) -> np.ndarray:      # every mode field lives on the nodes
    raise KeyError(field)


def probe_values(view: ModeView, mesh, found) -> dict:
    """The probe's values: the mode, its frequency, the shape (P1 in the tetrahedron) and its magnitude."""
    corners = mesh.tets[found.tetrahedron]
    u = found.barycentric @ view.shape[corners]
    return {"mode": view.mode, "frequency": {"value": view.frequency, "unit": "Hz"},
            "mode_shape": {"value": [float(v) for v in u], "unit": UNIT},
            "mode_shape_magnitude": {"value": float(np.linalg.norm(u)), "unit": UNIT}}


def record_surface(result, kept) -> dict:
    """The record's surface fields: every mode's shape at the surface nodes, and its largest magnitude."""
    used = np.asarray(kept.surface["surface_nodes"], dtype=np.int64)
    shapes = np.asarray(result.mass_normalized_displacement, dtype=np.float64)[:, used, :].astype(np.float32)
    largest = np.linalg.norm(shapes.astype(np.float64), axis=2).max(axis=1, initial=0.0)
    return shapes, {"mode_shape_max": {"values": [float(v) for v in largest], "unit": UNIT}}


def header_lines(view: ModeView) -> list[str]:
    """The CSV line that names the mode of a field export."""
    return [f"# mode: {view.mode} ({view.frequency!r} Hz)"]


def export(run, name: str, header) -> tuple[bytes, str, str]:
    """``frequencies.csv``: one row per mode; ``header(first)`` gives the export's first lines."""
    out = io.StringIO()
    for line in header("natural frequencies") + [
            "# frequency in Hz; relative_residual: the eigen solve's relative residual"]:
        out.write(line + "\n")
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["mode", "frequency_Hz", "relative_residual"])
    f = np.asarray(run.result.frequency, dtype=np.float64)
    r = np.asarray(run.result.relative_residual, dtype=np.float64)
    for i in range(len(f)):
        w.writerow([i + 1, repr(float(f[i])), repr(float(r[i]))])
    return out.getvalue().encode("utf-8"), "text/csv", f"{run.id}-frequencies.csv"


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
