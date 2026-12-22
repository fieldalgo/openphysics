# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's porous-media adapter (``physics2d_runs.ADAPTERS['porous2d']``): ``flow.darcy2d`` and
``flow.darcy_transient2d`` through the public simcase API (``Document``, ``porous2d_mesh``, ``solve_porous2d``), the
same mesh and solve as ``simcase.run``.

- Fields: the pore pressure at the vertices (Pa; for ``element_order`` 2 the vertex values of the P2 pressure, which
  the page interpolates linearly), and per triangle the Darcy flux |q| and its components (m/s).
- The vector field ``darcy_velocity``: per triangle (``p0``), as the engine gives it.
- Per boundary name with a condition: the outward volumetric flow rate per metre of depth (the summary's).
- The balance: the sum of the outward flow rates, less the fluid source when there is one, against the largest
  inflow; the engine's balance residual is a value.
- Values: the element order, the mesh, the pore pressure's range and the largest |q| (from the result's arrays), the
  fluid source rate and the balance residual (the summary's).
- ``check_extra``: the estimated triangle count (a rectangle's 2 nx ny exactly; a region document's 4 A / h²) and
  solve time (measured on the sheet-pile example with one thread), labelled as estimates.

A transient run's record (``flow.darcy_transient2d``) gives every instant (the shell's ``time`` and ``steps``): the
pore pressure and the flux at each instant (|q| and its components computed from the flux, ``of_vector``), each named
boundary's outward flow rate, and the values at the instant (the pressure's range, the largest |q|, the fluid source
rate, the fluid volume and the engine's fluid balance residual, the summary's or the arrays'); the history draws each
boundary's outward flow rate against time. It has no balance line: storage changes the fluid volume, and the engine's
residual is a value. The record keeps the fields of at most ``MAX_FIELD_INSTANTS`` instants (all of them when there are
no more; otherwise evenly spaced, the first and the last included); the history keeps every instant. ``bound``
refuses, after meshing and before the solve, a run whose record would still exceed the shell's size (vertices and
triangles times kept instants), at ``study.time.values``.
"""
from __future__ import annotations

import hashlib

import numpy as np

import simcase
from simcase import Document

from .physics2d_runs import b64

ID = "porous2d"
TITLE = "Porous media (Darcy flow)"
DARCY = "flow.darcy2d"
TRANSIENT = "flow.darcy_transient2d"
TYPES = (DARCY, TRANSIENT)
#: Studio's bound: the sheet pile at 0.15 m (101,387 triangles) solves in 14 s at P2 with one thread and its record
#: is about 6 MB, under the shell's 8 MB
MAX_TRIANGLES = 100_000
#: seconds per triangle to mesh and solve (one thread; fitted on the sheet pile at 0.5, 0.2 and 0.15 m)
SECONDS_PER_TRIANGLE = {1: 5e-5, 2: 1.4e-4}
#: a transient run's seconds per triangle and time step (one thread; the drained layer at 2 x 32 to 12 x 192, 400 steps)
SECONDS_PER_TRIANGLE_STEP = {1: 3e-6, 2: 1.5e-5}


def read(doc: dict) -> Document:
    d = Document.from_dict(doc)
    d.validate()
    return d


def mesh(document):
    return simcase.porous2d_mesh(document)


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def solve(document, meshed):
    return simcase.solve_porous2d(document, meshed)


def _entry(document):
    return next(iter(document.si["physics"].values()))


def estimated_triangles(document) -> int | None:
    m = document.si.get("mesh") or {}
    if m.get("subdivision_count"):
        nx, ny = (int(v) for v in m["subdivision_count"])
        return 2 * nx * ny
    size = m.get("element_size")
    if not size:
        return None
    geometry = document.si["geometry"]
    components = geometry.get("components")
    d = next(iter(components.values()))["domain"] if components else geometry["domain"]
    area = (float(d["xmax"]) - float(d["xmin"])) * (float(d["ymax"]) - float(d["ymin"]))   # SI: square metres
    return int(round(4 * area / float(size) ** 2))


def check_extra(document) -> dict:
    """The estimated triangle count and solve time (estimates, not refusals)."""
    estimated = estimated_triangles(document)
    if estimated is None:
        return {}
    entry = _entry(document)
    order = int(entry.get("element_order", 1))
    if entry["type"] == TRANSIENT:
        times = document.si["study"]["time"]
        steps = len(times["values"] if isinstance(times, dict) else times) - 1
        return {"estimated_triangles": estimated,
                "estimated_seconds": SECONDS_PER_TRIANGLE_STEP[order] * estimated * max(steps, 1)}
    return {"estimated_triangles": estimated, "estimated_seconds": SECONDS_PER_TRIANGLE[order] * estimated}


#: bytes per instant of a transient record, before base64: the pore pressure (float32 per vertex) and the flux (two
#: float32 per triangle); and of the mesh once: float64 coordinates and uint32 triangles
BYTES_PER_VERTEX, BYTES_PER_TRIANGLE = 4, 8
MESH_BYTES_PER_VERTEX, MESH_BYTES_PER_TRIANGLE = 16, 12
#: the value rows and boundary rows of one instant, as JSON (measured: about 600 bytes on the drained layer)
JSON_BYTES_PER_INSTANT = 800
RECORD_MARGIN = 1.02
#: the most instants whose fields a transient record keeps
MAX_FIELD_INSTANTS = 101


def kept_instants(count) -> list:
    """The instants whose fields the record keeps: all when there are at most MAX_FIELD_INSTANTS, otherwise evenly
    spaced indices, the first and the last included."""
    if count <= MAX_FIELD_INSTANTS:
        return list(range(count))
    return sorted({int(round(i * (count - 1) / (MAX_FIELD_INSTANTS - 1))) for i in range(MAX_FIELD_INSTANTS)})


def record_bytes(vertices, triangles_, instants) -> int:
    """The estimated size of a transient record: its arrays with base64 (4/3) and its rows per instant, with a margin
    (RECORD_MARGIN; the drained layer at 2 x 32, 8 x 128 and 12 x 192 measured within 0.05% of the estimate)."""
    raw = instants * (BYTES_PER_VERTEX * vertices + BYTES_PER_TRIANGLE * triangles_)
    raw += MESH_BYTES_PER_VERTEX * vertices + MESH_BYTES_PER_TRIANGLE * triangles_
    # the last instant again at the top level: the pressure, |q|, q_x, q_y and the flux
    raw += BYTES_PER_VERTEX * vertices + (3 * 4 + BYTES_PER_TRIANGLE) * triangles_
    return int((raw * 4 / 3 + JSON_BYTES_PER_INSTANT * instants) * RECORD_MARGIN)


def bound(document, meshed):
    """A transient run whose record would exceed the shell's size is refused before the solve."""
    if _entry(document)["type"] != TRANSIENT:
        return None
    from .physics2d_runs import RECORD_BYTES
    times = document.si["study"]["time"]               # in SI: the list of the study's times
    instants = len(kept_instants(len(times["values"] if isinstance(times, dict) else times)))
    size = record_bytes(len(meshed[0].nodes), len(meshed[0].triangles), instants)
    if size <= RECORD_BYTES:
        return None
    return {"detail": f"the record of {instants} instants on this mesh ({len(meshed[0].triangles)} triangles) would "
                      f"hold about {size / 1e6:.3g} MB; Studio keeps at most {RECORD_BYTES / 1e6:.3g} MB (fewer "
                      "study times or a coarser mesh; or run the document with simcase)",
            "code": "E-MESH-COUNT", "path": "study.time.values"}


def digests(result) -> dict:
    """{name: SHA-256} of every array of ``result.arrays()`` (C order, native float64 or int)."""
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.arrays().items())}


def flow_balance(summary) -> dict:
    """The sum of the outward flow rates (the summary's), with the fluid source when there is one, and the largest
    inflow."""
    rates = {t: v["value"] for t, v in summary["outward_volumetric_flow_rate_per_depth"].items()}
    total = float(sum(rates.values()))
    source = summary["fluid_source_rate_per_depth"]["value"]
    inflow = max([-v for v in rates.values()] + [0.0])
    net = total - source
    out = {"what": "flow", "sum": total, "largest_inflow": inflow, "ratio": net / inflow if inflow else None,
           "unit": "m^2/s"}
    if source:
        out.update({"source": source, "net": net})
    return out


def record(result) -> dict:
    if result.physics_type == TRANSIENT:
        return transient_record(result)
    a = result.arrays()
    s = result.summary()
    x = np.asarray(a["node_coordinates"], dtype=np.float64)
    tris = np.asarray(a["triangles"], dtype=np.int64)
    n = len(x)
    pressure = np.asarray(a["pore_pressure"], dtype=np.float64)[:n]
    q = np.asarray(a["darcy_velocity"], dtype=np.float64)
    size = np.hypot(q[:, 0], q[:, 1])
    q_scale = float(size.max()) if len(size) else 0.0
    order = int(s["element_order"])
    fields = [{"name": "pore_pressure", "title": "p", "unit": "Pa", "where": "nodes", "values": b64(pressure, "f4"),
               "scale": float(np.abs(pressure).max()) if len(pressure) else 0.0,
               **({"note": "the P2 pressure drawn from its vertex values"} if order == 2 else {})},
              {"name": "darcy_flux", "title": "|q|", "unit": "m/s", "where": "triangles", "values": b64(size, "f4"),
               "scale": q_scale},
              {"name": "darcy_flux_x", "title": "q_x", "unit": "m/s", "where": "triangles", "values": b64(q[:, 0], "f4"),
               "scale": q_scale},
              {"name": "darcy_flux_y", "title": "q_y", "unit": "m/s", "where": "triangles", "values": b64(q[:, 1], "f4"),
               "scale": q_scale}]
    rates = s["outward_volumetric_flow_rate_per_depth"]
    values = [["Engine", s["physics_type"], None],
              ["Mesh", f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles", None],
              ["Element order", f"P{order}", None],
              ["Pore pressure minimum", float(pressure.min()), "Pa"],
              ["Pore pressure maximum", float(pressure.max()), "Pa"],
              ["Largest Darcy flux |q|", q_scale, "m/s"],
              ["Fluid source rate per depth", s["fluid_source_rate_per_depth"]["value"], "m²/s"],
              ["Balance residual (engine)", s["balance_residual"]["value"], None]]
    return {"mesh": {"nodes": b64(x, "f8"), "node_count": int(n), "triangles": b64(tris, "u4"),
                     "triangle_count": int(len(tris)),
                     "boundary": {t: b64(np.asarray(e, dtype=int).reshape(-1, 2), "u4")
                                  for t, e in sorted(result.mesh.boundary_edges.items())},
                     "coordinates": ["x", "y"], "axisymmetric": False},
            "fields": fields, "default_field": "pore_pressure",
            "vector": {"name": "darcy_velocity", "title": "q", "unit": "m/s", "interpolation": "p0",
                       "components": ["x", "y"], "values": b64(q, "f4")},
            "values": values,
            "boundary": {"columns": [{"key": "flow_rate", "title": "outward flow rate per depth", "unit": "m^2/s"}],
                         "rows": [{"name": t, "flow_rate": v["value"]} for t, v in rates.items()], "depth": None,
                         "note": "Per metre of depth, outward positive; the boundaries without a condition are "
                                 "impermeable."},
            "balance": flow_balance(s),
            "warnings": [],
            "history": None}


def _mesh_record(result, a):
    x = np.asarray(a["node_coordinates"], dtype=np.float64)
    tris = np.asarray(a["triangles"], dtype=np.int64)
    return {"nodes": b64(x, "f8"), "node_count": int(len(x)), "triangles": b64(tris, "u4"),
            "triangle_count": int(len(tris)),
            "boundary": {t: b64(np.asarray(e, dtype=int).reshape(-1, 2), "u4")
                         for t, e in sorted(result.mesh.boundary_edges.items())},
            "coordinates": ["x", "y"], "axisymmetric": False}


def transient_values(s, k, pressure, q_size, order) -> list:
    """The value rows at instant k: the summary's per-instant numbers and the arrays' range."""
    return [["Engine", s["physics_type"], None],
            ["Mesh", f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles", None],
            ["Element order", f"P{order}", None],
            ["Time integration", f"{s['time_integration']}, {s['steps']} steps", None],
            ["Pore pressure minimum", float(pressure.min()), "Pa"],
            ["Pore pressure maximum", float(pressure.max()), "Pa"],
            ["Largest Darcy flux |q|", float(q_size.max()) if len(q_size) else 0.0, "m/s"],
            ["Fluid source rate per depth", s["fluid_source_rate_per_depth"]["values"][k], "m²/s"],
            ["Fluid volume per depth", s["fluid_volume_per_depth"]["values"][k], "m²"],
            ["Fluid balance residual (engine)", s["fluid_balance_residual"]["values"][k], None]]


def transient_record(result) -> dict:
    a = result.arrays()
    s = result.summary()
    n = len(a["node_coordinates"])
    times = np.asarray(a["time"], dtype=np.float64)
    pressure = np.asarray(a["pore_pressure"], dtype=np.float64)[:, :n]
    q = np.asarray(a["darcy_velocity"], dtype=np.float64)
    size = np.hypot(q[..., 0], q[..., 1])
    order = int(s["element_order"])
    rates = s["outward_volumetric_flow_rate_per_depth"]
    last = len(times) - 1
    p_scale = float(np.abs(pressure).max()) if pressure.size else 0.0
    q_scale = float(size.max()) if size.size else 0.0
    fields = [{"name": "pore_pressure", "title": "p", "unit": "Pa", "where": "nodes", "values": b64(pressure[last], "f4"),
               "scale": p_scale, **({"note": "the P2 pressure drawn from its vertex values"} if order == 2 else {})},
              {"name": "darcy_flux", "title": "|q|", "unit": "m/s", "where": "triangles", "of_vector": "magnitude",
               "values": b64(size[last], "f4"), "scale": q_scale},
              {"name": "darcy_flux_x", "title": "q_x", "unit": "m/s", "where": "triangles", "of_vector": "x",
               "values": b64(q[last, :, 0], "f4"), "scale": q_scale},
              {"name": "darcy_flux_y", "title": "q_y", "unit": "m/s", "where": "triangles", "of_vector": "y",
               "values": b64(q[last, :, 1], "f4"), "scale": q_scale}]
    kept = kept_instants(len(times))
    rows = [[{"name": t, "flow_rate": v["values"][k]} for t, v in rates.items()] for k in kept]
    values = [transient_values(s, k, pressure[k], size[k], order) for k in kept]
    note = (f"Instants shown: all {len(times)}" if len(kept) == len(times) else
            f"Instants shown: {len(kept)} of {len(times)}, evenly spaced (the history has every instant)")
    for v in values:
        v.append(["Instants", note, None])
    return {"mesh": _mesh_record(result, a),
            "fields": fields, "default_field": "pore_pressure",
            "vector": {"name": "darcy_velocity", "title": "q", "unit": "m/s", "interpolation": "p0",
                       "components": ["x", "y"], "values": b64(q[last], "f4")},
            "values": values[-1],
            "boundary": {"columns": [{"key": "flow_rate", "title": "outward flow rate per depth", "unit": "m^2/s"}],
                         "rows": rows[-1], "depth": None,
                         "note": "Per metre of depth, outward positive, at the shown instant; the boundaries without a "
                                 "condition are impermeable."},
            "balance": None,
            "warnings": [],
            "time": {"values": [float(times[k]) for k in kept], "unit": "s"},
            "steps": {"fields": {"pore_pressure": [b64(pressure[k], "f4") for k in kept]},
                      "vector": [b64(q[k], "f4") for k in kept],
                      "boundary_rows": rows, "values": values},
            "history": {"title": "Outward flow rate per depth of each named boundary", "unit": "m²/s",
                        "x": {"values": [float(t) for t in times], "unit": "s"},
                        "series": [{"name": t, "values": list(v["values"])} for t, v in rates.items()]}}
