# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D piezoelectric harmonic run (M2): what ``heat3d_runs`` adds for a ``piezoelectric.harmonic3d``
document.

The kind's answers module (``run_kinds.RunKind.answers``). It has no temperature (``HEAT = False``) and a menu of
the document's frequencies (``MODES = True``). Complex values follow exp(-i omega t).

- Reading: the engine's reader, in the engine's words and path. Mesh check: ``simcase.check_piezoelectric_harmonic3d``.
- Solving: ``simcase.solve_piezoelectric_harmonic3d`` on a server thread; a resonance is refused at the solve, in
  the engine's words, at ``physics.<name>.frequency``.
- Values per frequency: the largest displacement amplitude, and with one driven electrode the admittance Y and the
  impedance Z = 1/Y (re, im, |.|, phase in degrees); the mesh.
- Fields per corner node at a frequency (element order 2 holds its corner nodes first): ``displacement_magnitude``
  (|u| = sqrt(sum |u_i|^2), m, the default), ``electric_potential_magnitude`` (|phi|, V) and
  ``electric_potential_phase`` (arg phi, degrees; no value where |phi| is below 1e-6 of the frequency's largest).
- The record (``piezoelectric-harmonic3d-run-v1``) keeps the three fields of every frequency at the surface nodes
  (``frequency_fields``: frequencies x 3 x surface nodes, float32) and their ranges per frequency.
"""

from __future__ import annotations

import numpy as np

import simcase

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "piezoelectric.harmonic3d"
RECORD = "piezoelectric-harmonic3d-run-v1"
HEAT = False
MODES = True
ERROR_PATH = True
FIELDS = {"displacement_magnitude": ("nodes", "m", "displacement_magnitude_m"),
          "electric_potential_magnitude": ("nodes", "V", "electric_potential_magnitude_V"),
          "electric_potential_phase": ("nodes", "degrees", "electric_potential_phase_degrees")}
FREQUENCY_FIELDS = tuple(FIELDS)
DEFAULT_FIELD = "displacement_magnitude"
RECORD_FIELDS = ()
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: displacement_magnitude, electric_potential_magnitude or electric_potential_phase"
NO_TEMPERATURE = "a piezoelectric harmonic run has no temperature"
MODE_WORDS = "frequency: 1 to {count}"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

read = w.read
studio_words = w.studio_words


def check_on_mesh(doc: dict, mesh, refused) -> None:
    w.check_with(simcase.check_piezoelectric_harmonic3d, doc, mesh, refused)


class FrequencyView:
    """One frequency of a result: the mesh, its number (1-based), the frequency (Hz), u and phi at the corner nodes."""

    def __init__(self, result, index: int):
        n = int(np.asarray(result.mesh.nodes).shape[0])
        self.mesh = result.mesh
        self.mode = index
        self.frequency = float(np.asarray(result.frequency)[index - 1])
        self.displacement = np.asarray(result.response.displacement)[index - 1][:n]
        self.potential = np.asarray(result.response.electric_potential)[index - 1][:n]


def at_mode(result, value) -> FrequencyView:
    return FrequencyView(result, w.entry_of(len(np.asarray(result.frequency)), value, MODE_WORDS))


def node_values(view: FrequencyView, field: str) -> np.ndarray:
    if field == "displacement_magnitude":
        return w.modulus(view.displacement)
    if field == "electric_potential_magnitude":
        return np.abs(view.potential)
    if field == "electric_potential_phase":
        return w.phase_degrees(view.potential, scale=np.abs(view.potential).max(initial=0.0))
    raise KeyError(field)


def tet_values(view, field: str):          # every harmonic field lives on the nodes
    raise KeyError(field)


def values(result, run, base: dict, mesh: dict) -> dict:
    s = result.summary()
    f = np.asarray(result.frequency, dtype=np.float64)
    y = None if result.driven is None else np.asarray(result.admittance, dtype=complex)
    z = None if result.driven is None else np.asarray(result.impedance, dtype=complex)
    rows = []
    for j in range(len(f)):
        row = {"index": j + 1, "frequency": w.quantity(f[j], "Hz"),
               "maximum_displacement_amplitude": s["frequencies"][j]["maximum_displacement_amplitude"]}
        if y is not None:
            row["admittance"] = w.complex_value(y[j], "S")
            row["impedance"] = w.complex_value(z[j], "Ohm")
        rows.append(row)
    return {**base, "driven_electrode": result.driven, "frequencies": rows, "mesh": mesh}


def probe_values(view: FrequencyView, mesh, found) -> dict:
    corners = mesh.tets[found.tetrahedron][:4]
    u = found.barycentric @ view.displacement[corners]
    phi = complex(found.barycentric @ view.potential[corners])
    return {"frequency_index": view.mode, "frequency": w.quantity(view.frequency, "Hz"),
            "displacement_magnitude": w.quantity(w.modulus(u), "m"), "electric_potential": w.complex_value(phi, "V")}


def record_menu(result, kept, tri_tets) -> tuple[dict, dict]:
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
