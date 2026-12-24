# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D acoustic pressure run (W1): what ``heat3d_runs`` adds for an ``acoustics.pressure3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``). It has no temperature (``HEAT = False``) and a
menu of the document's frequencies (``MODES = True``): a field answer is of one frequency (``mode``, 1 to the
frequency count, in the document's order; the first when none is named).

- Reading: the engine's reader, in the engine's words and path (``wave3d_common.read``); a document with a plate, a
  screen or a bonded sheet is refused (``read``).
- Mesh check: ``simcase.check_acoustics3d`` on a kept mesh (the size bound, every condition's faces).
- Solving: ``simcase.solve_acoustics3d`` on a server thread; a resonance of the lossless cavity is refused at
  the solve, in the engine's words, at ``physics.<name>.frequency``.
- Values: per frequency the largest pressure amplitude |p|, where it is, and the largest sound pressure
  level; with ``narrow_ducts``, each narrow region's duct and its effective density and bulk modulus per frequency
  (``narrow_ducts``, the result's ``effective_fluids``); and the mesh.
- Fields, per node (the complex amplitude p, exp(-i omega t)): ``acoustic_pressure_magnitude`` (|p|, Pa, the
  default), ``acoustic_pressure_phase`` (arg p, degrees; no value where |p| is below 1e-6 of
  the frequency's largest) and ``sound_pressure_level`` (SPL =
  20 log10(|p| / (sqrt(2) * 20 uPa)) dB; NaN where |p| = 0, outside the colour range).
- The record (``acoustics-pressure3d-run-v1``) keeps the three fields of every frequency at the surface nodes
  (``frequency_fields``: frequencies x 3 x surface nodes, float32, in the order of ``FREQUENCY_FIELDS``) and
  their ranges per frequency.
"""

from __future__ import annotations

import numpy as np

import simcase

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "acoustics.pressure3d"
RECORD = "acoustics-pressure3d-run-v1"
HEAT = False
MODES = True
ERROR_PATH = True
FIELDS = {"acoustic_pressure_magnitude": ("nodes", "Pa", "acoustic_pressure_magnitude_Pa"),
          "acoustic_pressure_phase": ("nodes", "degrees", "acoustic_pressure_phase_degrees"),
          "sound_pressure_level": ("nodes", "dB", "sound_pressure_level_dB")}
FREQUENCY_FIELDS = tuple(FIELDS)
DEFAULT_FIELD = "acoustic_pressure_magnitude"
RECORD_FIELDS = ()
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: acoustic_pressure_magnitude, acoustic_pressure_phase or sound_pressure_level"
NO_TEMPERATURE = "an acoustic pressure run has no temperature"
MODE_WORDS = "frequency: 1 to {count}"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

#: what a 3D page would show wrong: the pressure jumps across these faces, and the page's surface holds each of their nodes once
THIN_LAYERS = {"perforated_plates": "a perforated plate", "acoustic_screens": "a screen", "bonded_sheets": "a bonded sheet"}
NO_THIN_LAYER = "{path}: Studio does not show the pressure on both sides of {what} yet. Run the document with simcase run."


def read(doc: dict, refused) -> None:
    """The engine's reading (``wave3d_common.read``), then the refusal of the layers this page cannot show."""
    w.read(doc, refused)
    for name, physics in doc["physics"].items():
        for key, what in THIN_LAYERS.items():
            if physics.get(key):
                path = f"physics.{name}.{key}"
                raise refused(400, NO_THIN_LAYER.format(path=path, what=what), code="E-CONTRACT", path=path)


studio_words = w.studio_words


def check_on_mesh(doc: dict, mesh, refused) -> None:
    w.check_with(simcase.check_acoustics3d, doc, mesh, refused)


class FrequencyView:
    """One frequency of a result: the mesh, its number (1-based), the frequency (Hz) and p per node (complex)."""

    def __init__(self, result, index: int):
        self.mesh = result.mesh
        self.mode = index
        self.frequency = float(np.asarray(result.frequency)[index - 1])
        self.pressure = np.asarray(result.acoustic_pressure)[index - 1]


def at_mode(result, value) -> FrequencyView:
    return FrequencyView(result, w.entry_of(len(np.asarray(result.frequency)), value, MODE_WORDS))


def node_values(view: FrequencyView, field: str) -> np.ndarray:
    if field == "acoustic_pressure_magnitude":
        return np.abs(view.pressure)
    if field == "acoustic_pressure_phase":
        return w.phase_degrees(view.pressure, scale=np.abs(view.pressure).max(initial=0.0))
    if field == "sound_pressure_level":
        return w.sound_pressure_level(np.abs(view.pressure))
    raise KeyError(field)


def tet_values(view, field: str):          # every pressure field lives on the nodes
    raise KeyError(field)


def values(result, run, base: dict, mesh: dict) -> dict:
    nodes = np.asarray(result.mesh.nodes)
    rows = []
    for j, f in enumerate(np.asarray(result.frequency, dtype=np.float64)):
        amplitude = np.abs(np.asarray(result.acoustic_pressure)[j])
        node = int(np.argmax(amplitude))
        rows.append({"index": j + 1, "frequency": w.quantity(f, "Hz"),
                     "maximum_acoustic_pressure_amplitude": w.quantity(amplitude[node], "Pa"),
                     "maximum_acoustic_pressure_node": node,
                     "maximum_acoustic_pressure_position_m": nodes[node].tolist(),
                     "maximum_sound_pressure_level": (w.quantity(w.sound_pressure_level(amplitude[node]), "dB")
                                                      if amplitude[node] > 0 else None)})
    out = {**base, "frequencies": rows}
    narrow = result.effective_fluids()
    if narrow:                       # only with narrow_ducts: a record without them is as before, byte for byte
        out["narrow_ducts"] = narrow
    out["mesh"] = mesh
    return out


def probe_values(view: FrequencyView, mesh, found) -> dict:
    """p at the point (P1 in the tetrahedron, complex), its modulus, phase and level."""
    corners = mesh.tets[found.tetrahedron]
    p = complex(found.barycentric @ view.pressure[corners])
    return {"frequency_index": view.mode, "frequency": w.quantity(view.frequency, "Hz"),
            "acoustic_pressure": w.complex_value(p, "Pa"),
            "sound_pressure_level": w.quantity(w.sound_pressure_level(abs(p)), "dB") if p != 0 else None}


def record_menu(result, kept, tri_tets) -> tuple[dict, dict]:
    """Every frequency's three fields at the surface nodes, and their ranges per frequency."""
    used = np.asarray(kept.surface["surface_nodes"], dtype=np.int64)
    count = len(np.asarray(result.frequency))
    arrays = np.asarray([[node_values(FrequencyView(result, j + 1), f)[used] for f in FREQUENCY_FIELDS]
                         for j in range(count)], dtype=np.float64)
    extra = {"frequency_field_names": list(FREQUENCY_FIELDS)}
    for k, name in enumerate(FREQUENCY_FIELDS):
        per = [w.ranges(name, arrays[j, k], FIELDS[name][1]) for j in range(count)]
        for end in ("min", "max"):
            extra[f"{name}_{end}"] = {"values": [None if r[f"{name}_{end}"] is None else r[f"{name}_{end}"]["value"]
                                                 for r in per], "unit": FIELDS[name][1]}
    return {"frequency_fields": arrays.astype(np.float32)}, extra


def header_lines(view: FrequencyView) -> list[str]:
    return [f"# frequency: {view.mode} ({view.frequency!r} Hz)"]


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
