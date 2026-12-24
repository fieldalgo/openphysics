# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The arrays that ``simcase.export`` writes of the 3D electromagnetic and acoustic results.

These results save, in ``metadata_json``, the unit, the location and the components of each array of ``fields.npz``, and all of them hold
``node_coordinates`` (m), ``tetrahedra`` and ``tetrahedron_regions``. So one reader serves them: an array at the nodes becomes point data
and one at the tetrahedra cell data, under its saved name.

- An array with one field per frequency or mode is written as ``<name>_frequency_<k>`` or ``<name>_mode_<k>``, k the index into the saved
  ``frequency``, whose values are in the ``conventions``.
- A complex array is written as two, ``..._real`` and ``..._imag``: VTK has no complex numbers.
- A transient array is written at one saved time.
- Values of ports, conductors, regions or whole times are no fields on the mesh and stay in ``fields.npz`` and ``summary.json``."""
from __future__ import annotations

import json

import numpy as np

from .results_common import TIME_CONVENTION

TRANSIENT = ("em-transient-eddy3d-p1-tet-v1", "em-transient-electroquasistatic3d-p1-v1")
LAYOUTS = ("acoustics-pressure3d-p1-node-tet-regions-v1", "acoustics-modes3d-p1-node-tet-regions-v1", "magnetic3d-p1-tet-regions-v1",
           "em-moving-conductor3d-p1-tet-v1", "induction3d-p1-node-tet-regions-v1", "em-electrostatics3d-p1-node-tet-regions-v1",
           "em-electroquasistatic3d-p1-v1", *TRANSIENT)
#: layouts of paths, and why they are not written
PATHS = {"tracing3d-charged-particles-v1": "the paths of particles", "tracing3d-drag-particles-v1": "the paths of particles",
         "tracing3d-rays-v1": "the paths of rays"}
#: saved location -> (at the nodes, the name of a leading index)
_LOCATIONS = {"nodes": (True, None), "tetrahedra": (False, None), "tetrahedron_centroids": (False, None),
              "frequencies_nodes": (True, "frequency"), "frequencies_tetrahedra": (False, "frequency"), "modes_nodes": (True, "mode"),
              "times_nodes": (True, "time"), "times_tetrahedra": (False, "time")}
REGIONS = "tetrahedron_regions"
#: what the two parts of a complex array are, beside the time convention
AMPLITUDE = "peak values: X(t) = Re(X) cos(omega t) + Im(X) sin(omega t), X = _real + i _imag"


def _summary(data) -> dict:
    if "metadata_json" not in data:
        raise ValueError("fields.npz has no metadata_json, so the units and locations of its arrays are not known; run its model.json again")
    return json.loads(str(data["metadata_json"]))


def _fields(data):
    """``(saved name, at the nodes, leading index, array)`` of every array that is a field on the mesh."""
    locations = _summary(data)["field_locations"]
    nodes, tetrahedra = len(data["node_coordinates"]), len(data["tetrahedra"])
    for name, location in locations.items():
        if name in ("node_coordinates", "tetrahedra", REGIONS) or location not in _LOCATIONS or name not in data:
            continue
        at_nodes, leading = _LOCATIONS[location]
        values = np.asarray(data[name])
        shape = values.shape[1:] if leading else values.shape
        if shape not in ((nodes if at_nodes else tetrahedra,), (nodes if at_nodes else tetrahedra, 3)):
            raise ValueError(f"{name}: expected one value or vector per {'node' if at_nodes else 'tetrahedron'}, got shape {values.shape}")
        yield name, at_nodes, leading, values


def mesh(data) -> tuple:
    """``(points, cells, static cell data)``."""
    tetrahedra, regions = np.asarray(data["tetrahedra"], dtype=np.int64), np.asarray(data[REGIONS])
    if regions.shape != (len(tetrahedra),) or regions.dtype.kind not in "iu" or np.any(regions < 0):
        raise ValueError(f"{REGIONS} must contain one non-negative integer per tetrahedron")
    return np.asarray(data["node_coordinates"], dtype=float), [("tetra", tetrahedra)], {REGIONS: [regions]}


def arrays_at(data, index=None) -> tuple:
    """``(point data, cell data)``, a transient array at the saved time ``index``."""
    point_data, cell_data = {}, {}
    for name, at_nodes, leading, values in _fields(data):
        if leading == "time":
            parts = {name: values[index]}
        elif leading:
            parts = {f"{name}_{leading}_{k}": part for k, part in enumerate(values)}
        else:
            parts = {name: values}
        for label, part in parts.items():
            split = {f"{label}_real": part.real, f"{label}_imag": part.imag} if np.iscomplexobj(part) else {label: part}
            for key, value in split.items():
                value = np.ascontiguousarray(value, dtype=float)
                if at_nodes:
                    point_data[key] = value
                else:
                    cell_data[key] = [value]
    return point_data, cell_data


def times(data) -> np.ndarray:
    out = np.asarray(data["time"], dtype=float)
    if out.ndim != 1 or not len(out):
        raise ValueError("time must be a non-empty 1D array")
    return out


def metadata(data, names) -> tuple:
    """``(units, conventions)`` of the exported ``names``: the saved units, the signs of signed quantities, the region names, the
    frequencies that ``_frequency_<k>`` and ``_mode_<k>`` index or the one frequency of the run, and what complex parts mean in time."""
    from physmat import units as registry
    summary, units, signs, complex_ = _summary(data), {}, {}, False
    saved = sorted(summary["field_units"], key=len, reverse=True)
    for name in names:
        if name == REGIONS:
            continue
        base = next(s for s in saved if name == s or name.startswith(s + "_"))
        units[name] = summary["field_units"][base]
        complex_ |= np.iscomplexobj(data[base])
        try:
            sign = registry.quantity(base).sign
        except (KeyError, ValueError):
            sign = None
        if sign:
            signs[name] = sign["en"]
    conventions = {"sign": signs, "region_names": list(summary["region_names"])}
    if "frequency" in data and np.ndim(data["frequency"]) == 1:
        conventions["frequency"] = {"unit": summary["field_units"]["frequency"], "values": [float(f) for f in data["frequency"]]}
    elif isinstance(summary.get("frequency"), dict):            # a run at one frequency holds it in its summary only
        conventions["frequency"] = {"unit": summary["frequency"]["unit"], "values": [float(summary["frequency"]["value"])]}
    if complex_:
        conventions["time_convention"] = TIME_CONVENTION
        conventions["amplitude"] = AMPLITUDE
        if "phase_convention" in summary:                      # what drives the phasor
            conventions["phase"] = summary["phase_convention"]
    return units, conventions
