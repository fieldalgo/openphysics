# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D driven guide run (W1): what ``heat3d_runs`` adds for an ``em.driven3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``). It has no temperature (``HEAT = False``) and a
menu of driven ports (``MODES = True``): a field answer is of the field driven at one port (``mode``, 1 to
the port count, in the document's port order; port 1 when none is named).

- Reading: the engine's reader, in the engine's words and path (``wave3d_common.read``).
- Mesh check: ``simcase.check_em_driven3d`` on a kept mesh (a face that selects nothing, the size bound).
- Solving: ``simcase.solve_em_driven3d`` on a server thread. The solver's port checks (a non-square planar
  rectangle in vacuum, inside the single-mode band) are refused at the solve, in the engine's words.
- Values: the frequency, the element order, the ports, the TE10 scattering matrix S[q, d] (the power wave at
  port q for unit incidence at port d) as re, im, |S|, 20 log10 |S| dB and the phase in degrees; per driven
  port d its lost power fraction 1 - sum_q |S[q, d]|^2 (a column of S); the largest reciprocity residual
  |S[q, d] - S[d, q]|; with a matched layer, how much came back from it (``layer_return``, an estimate); and the mesh.
- Fields, per tetrahedron (the solver's field at its centroid): ``electric_field_magnitude`` (|E| =
  sqrt(sum |E_i|^2), V/m, the default) and ``electric_field_phase_x``/``_y``/``_z`` (arg E_i, degrees; no value where |E_i| is below 1e-6 of the port's largest
  |E|).
- The record (``em-driven3d-run-v1``) keeps, per driven port, |E| and the three phases per surface triangle
  (``port_fields``: ports x 4 x surface triangles, float32, in the order of ``PORT_FIELDS``) and |E|'s range per
  port, so a run opened from a file draws every port.
"""

from __future__ import annotations

import io
import csv

import numpy as np

import simcase

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "em.driven3d"
RECORD = "em-driven3d-run-v1"
HEAT = False
MODES = True
ERROR_PATH = True
_AXES = {"x": 0, "y": 1, "z": 2}
#: field -> (where it lives, unit, CSV column)
FIELDS = {"electric_field_magnitude": ("tetrahedra", "V/m", "electric_field_magnitude_V_per_m"),
          **{f"electric_field_phase_{a}": ("tetrahedra", "degrees", f"electric_field_phase_{a}_degrees") for a in _AXES}}
PORT_FIELDS = tuple(FIELDS)
DEFAULT_FIELD = "electric_field_magnitude"
RECORD_FIELDS = ()
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: electric_field_magnitude, electric_field_phase_x, electric_field_phase_y or electric_field_phase_z"
NO_TEMPERATURE = "a driven guide run has no temperature"
NO_FIELDS = ("this run saved no fields (results.save_fields is false): the scattering matrix is in its values; set "
             "results.save_fields to true and run again to draw the field")
MODE_WORDS = "port: 1 to {count}"
EXPORTS = ("scattering.csv",)
NO_SUCH_EXPORT = "no such export: scattering.csv, cut.csv, surface.csv or run.json"

read = w.read
studio_words = w.studio_words


def check_on_mesh(doc: dict, mesh, refused) -> None:
    w.check_with(simcase.check_em_driven3d, doc, mesh, refused)


class PortView:
    """The field driven at one port, as the field functions read it: the mesh, the port's number (1-based) and
    name, and the field at the tetrahedron centroids (tetrahedra x 3, complex, V/m)."""

    def __init__(self, result, port: int):
        self.mesh = result.mesh
        self.mode = port
        self.port = result.ports[port - 1]
        #: None when the run saved no fields (its answers of a field are refused in words: NO_FIELDS)
        self.field = np.asarray(result.fields[port - 1].electric_field) if result.fields else None


def at_mode(result, value) -> PortView:
    return PortView(result, w.entry_of(len(result.ports), value, MODE_WORDS))


def check_field(view: PortView, name: str) -> None:
    """A field answer needs the saved fields."""
    if view.field is None:
        raise ValueError(NO_FIELDS)


def scattering_rows(s, ports) -> list:
    """S[q, d] per pair, port q (out) for unit incidence at port d (in)."""
    s = np.asarray(s)
    rows = []
    for q, out in enumerate(ports):
        for d, inc in enumerate(ports):
            z = complex(s[q, d])
            rows.append({"port_out": out, "port_in": inc, **w.complex_value(z, "1"),
                         "magnitude_db": float(20 * np.log10(abs(z))) if z != 0 else None})
    return rows


def lost_power_fractions(s) -> np.ndarray:
    """1 - sum_q |S[q, d]|^2 per driven port d: the power fed at port d that leaves through no port."""
    s = np.asarray(s)
    return 1.0 - np.sum(np.abs(s) ** 2, axis=0)


def values(result, run, base: dict, mesh: dict) -> dict:
    s = np.asarray(result.scattering_parameter)
    ports = list(result.ports)
    lost = lost_power_fractions(s)
    return {**base,
            "frequency": w.quantity(result.frequency, "Hz"),
            "element_order": int(result.element_order),
            "ports": ports,
            "scattering_parameter": scattering_rows(s, ports),
            "lost_power_fraction": [{"port": p, "value": float(lost[d])} for d, p in enumerate(ports)],
            "reciprocity_residual": float(np.max(np.abs(s - s.T))) if len(ports) else 0.0,
            "fields_saved": bool(result.fields),
            **({} if result.layer_return is None else {"layer_return": float(result.layer_return)}),
            "mesh": mesh}


def node_values(view, field: str):        # every driven field lives on the tetrahedra
    raise KeyError(field)


def tet_values(view: PortView, field: str) -> np.ndarray:
    if field == "electric_field_magnitude":
        return w.modulus(view.field)
    return w.phase_degrees(view.field[:, _AXES[field.rsplit("_", 1)[1]]], scale=w.modulus(view.field).max(initial=0.0))


def probe_values(view: PortView, mesh, found) -> dict:
    """The field of the tetrahedron that holds the point (constant in it): E as re/im, |E| and the phases."""
    if view.field is None:
        return {"port": view.port, "port_index": view.mode, "fields_saved": False}
    e = view.field[found.tetrahedron]
    return {"port": view.port, "port_index": view.mode,
            "electric_field": {"re": [float(v) for v in e.real], "im": [float(v) for v in e.imag], "unit": "V/m"},
            "electric_field_magnitude": w.quantity(w.modulus(e), "V/m"),
            "electric_field_phase": {"value": [None if np.isnan(v) else float(v) for v in
                                               w.phase_degrees(e, scale=w.modulus(view.field).max(initial=0.0))],
                                     "unit": "degrees"}}


def record_menu(result, kept, tri_tets) -> tuple[dict, dict]:
    """The record's per-port fields at the surface triangles, and |E|'s range per port."""
    if not result.fields:
        return {}, {"port_fields": None}
    per = []
    for d in range(len(result.ports)):
        view = PortView(result, d + 1)
        per.append([tet_values(view, f)[tri_tets] for f in PORT_FIELDS])
    arrays = np.asarray(per, dtype=np.float64)
    largest = arrays[:, 0, :].max(axis=1, initial=0.0)
    smallest = arrays[:, 0, :].min(axis=1, initial=0.0)
    return ({"port_fields": arrays.astype(np.float32)},
            {"port_field_names": list(PORT_FIELDS),
             "electric_field_magnitude_min": {"values": [float(v) for v in smallest], "unit": "V/m"},
             "electric_field_magnitude_max": {"values": [float(v) for v in largest], "unit": "V/m"}})


def header_lines(view: PortView) -> list[str]:
    return [f"# driven port: {view.mode} ({view.port})"]


def export(run, name: str, header) -> tuple[bytes, str, str]:
    """``scattering.csv``: one row per port pair, as ``simcase``'s scattering layout writes its columns."""
    out = io.StringIO()
    for line in header("TE10 scattering matrix S[port_out, port_in], time convention exp(-i omega t)"):
        out.write(line + "\n")
    wr = csv.writer(out, lineterminator="\n")
    wr.writerow(["frequency_hz", "port_out", "port_in", "magnitude", "phase_degrees", "re", "im"])
    s = np.asarray(run.result.scattering_parameter)
    ports = list(run.result.ports)
    for q, a in enumerate(ports):
        for d, b in enumerate(ports):
            z = complex(s[q, d])
            wr.writerow([repr(float(run.result.frequency)), a, b, repr(abs(z)), repr(float(np.degrees(np.angle(z)))),
                         repr(z.real), repr(z.imag)])
    return out.getvalue().encode("utf-8"), "text/csv", f"{run.id}-scattering.csv"


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
