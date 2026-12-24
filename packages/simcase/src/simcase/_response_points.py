# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``physics.<name>.response_points: {name: [x, y, z]}`` of the dynamic 3D structures: named places whose response is
read out. A point is a mesh node: any other place is refused with the nearest node, not moved there."""

from __future__ import annotations

import csv
import io
import math

import numpy as np

from .diagnostics import DocumentError

#: a response point must agree with a mesh node within this fraction of the mesh's largest extent
POINT_TOLERANCE = 1e-9
FILE_NAME = "response_points.csv"
_AXES = ("x", "y", "z")


def slots(pattern, type_name) -> list:
    """The rows of the key and the refusals of mesh numbers, for a physics entry's pattern."""
    return [{"pattern": f"{pattern}.response_points", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{pattern}.response_points.*", "kind": "quantity", "quantity": "position",
             "forms": ["SL", "TA"]},
            *[{"pattern": f"{pattern}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": mesh_numbers(type_name)}
              for key in ("response_nodes", "response_elements")]]


def mesh_numbers(type_name) -> str:
    return f"{type_name} takes response_points: {{name: [x, y, z]}}, not mesh numbers"


def validate(p, path) -> None:
    from .mechanics3d import _vector3
    from ._csv_names import check
    for point, position in (p.get("response_points") or {}).items():
        check(point, f"{path}.response_points.{point}")
        _vector3(position, f"{path}.response_points.{point}", "a response point")


def nodes(doc, mesh, elsewhere="") -> dict:
    """``{point name: node}`` in document order: the mesh node at each response point, within ``POINT_TOLERANCE`` of
    the mesh's largest extent. A point that is no node is refused with the nearest node's position, and with ``elsewhere``: what reads other places."""
    name, p = next(iter(doc.si["physics"].items()))
    coordinates = np.asarray(mesh.nodes, dtype=float)
    tolerance = POINT_TOLERANCE * float(np.ptp(coordinates, axis=0).max())
    out = {}
    for point, position in (p.get("response_points") or {}).items():
        distance = np.linalg.norm(coordinates - np.asarray(position, dtype=float), axis=1)
        k = int(distance.argmin())
        if distance[k] > tolerance:
            where = f"physics.{name}.response_points.{point}"
            near = ", ".join(f"{v:.9g}" for v in coordinates[k])
            raise DocumentError(
                f"{where}: no mesh node is at this point; the nearest is at [{near}] m, {distance[k]:.3g} m away. "
                f"Give a node's position: the corners of the geometry are nodes{elsewhere}", path=where, code="E-DOMAIN")
        out[point] = k
    return out


def place(doc, coordinates, point, node) -> dict:
    """The node, its position and its distance from the point asked, for the summary."""
    from . import results_common
    _name, p = next(iter(doc.si["physics"].items()))
    at = np.asarray(coordinates[node], dtype=float)
    distance = float(np.linalg.norm(at - np.asarray(p["response_points"][point], dtype=float)))
    return {"node": node, "position": results_common.tagged_array(at, "position"),
            "distance": results_common.value_object(distance, "position")}


def harmonic_summary(doc, coordinates, point, node, displacement) -> dict:
    """The place and, per frequency, |u| and the complex components of ``displacement`` (F, N, 3)."""
    from . import results_common
    u = np.asarray(displacement)[:, node]
    return {**place(doc, coordinates, point, node),
            "displacement_amplitude": results_common.tagged_array(np.sqrt((np.abs(u) ** 2).sum(axis=1)), "displacement"),
            "displacement": [results_common.complex_array(row, "displacement") for row in u]}


def _csv(header, rows) -> bytes:
    """Numbers are written with ``repr``: reading them back gives the same floats."""
    text = io.StringIO(newline="")
    writer = csv.writer(text, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    return text.getvalue().encode("utf-8")


def _phase(z) -> float:
    return math.degrees(math.atan2(z.imag + 0.0, z.real + 0.0))


def harmonic_csv(points, frequency, displacement) -> bytes:
    """One row per point and frequency: |u|, then the amplitude and the phase of each component. The time convention is
    exp(-i omega t): a positive phase lags the load."""
    header = ["point", "frequency_Hz", "displacement_amplitude_m",
              *[f"displacement_{a}_{what}" for a in _AXES for what in ("amplitude_m", "phase_deg")]]
    rows = []
    for point, node in points.items():
        for f, u in zip(frequency, displacement[:, node]):
            components = [v for z in u for v in (repr(float(abs(z))), repr(_phase(complex(z))))]
            rows.append([point, repr(float(f)), repr(float(np.sqrt((np.abs(u) ** 2).sum()))), *components])
    return _csv(header, rows)


def transient_csv(points, times, displacement, velocity, acceleration) -> bytes:
    """One row per point and study time: the displacement, velocity and acceleration components."""
    units = (("displacement", "m"), ("velocity", "m_per_s"), ("acceleration", "m_per_s2"))
    header = ["point", "time_s", *[f"{what}_{a}_{unit}" for what, unit in units for a in _AXES]]
    rows = [[point, repr(float(t)), *[repr(float(v)) for a in (displacement, velocity, acceleration) for v in a[j, node]]]
            for point, node in points.items() for j, t in enumerate(times)]
    return _csv(header, rows)
