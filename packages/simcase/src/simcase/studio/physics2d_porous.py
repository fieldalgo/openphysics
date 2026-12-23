# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's porous-media adapter (``physics2d_runs.ADAPTERS['porous2d']``): ``flow.darcy2d``,
``flow.darcy_transient2d`` and ``mechanics.poroelasticity2d`` through the public simcase API (``Document``, ``porous2d_mesh``, ``solve_porous2d``), the
same mesh and solve as ``simcase.run``.

- Fields: the pore pressure at the vertices (Pa; for ``element_order`` 2 the vertex values of the P2 pressure, which
  the page interpolates linearly), and per triangle the Darcy flux |q| and its components (m/s).
- The vector field ``darcy_velocity``: per triangle (``p0``), as the engine gives it.
- Per boundary name with a condition: the outward volumetric flow rate per metre of depth (the summary's).
- The balance: the sum of the outward flow rates, less the fluid source when there is one, against the largest
  inflow (against the source when no fluid comes in through a boundary); the engine's balance residual is a value.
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

A poroelastic run (``mechanics.poroelasticity2d``, Taylor–Hood: P2 displacement, P1 pressure) adds per instant the
displacement at the vertices (|u|, u_x, u_y), and per triangle the volumetric strain, the fluid content and the
effective stress (σ'xx, σ'yy, σ'xy); its boundary rows add the reaction force, the applied force and the mean
displacement of each boundary name (the summary's), and its history is the largest displacement against time.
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
BIOT = "mechanics.poroelasticity2d"
TYPES = (DARCY, TRANSIENT, BIOT)
#: Studio's bound: the sheet pile at 0.15 m (101,387 triangles) solves in 14 s at P2 with one thread and its record
#: is about 6 MB, under the shell's 8 MB
MAX_TRIANGLES = 100_000
#: seconds per triangle to mesh and solve (one thread; fitted on the sheet pile at 0.5, 0.2 and 0.15 m)
SECONDS_PER_TRIANGLE = {1: 5e-5, 2: 1.4e-4}
#: a run in time: seconds per time step, a part per step and a part per triangle and step (one thread; fitted
#: 2026-12-23 on the drained layer at 128 and 512 triangles, 400 steps, 0.83 and 1.22 s), after the first solve; the
#: element order scales the part per triangle as the steady solve does
SECONDS_PER_STEP, SECONDS_PER_TRIANGLE_STEP = 1.8e-3, {1: 2.5e-6, 2: 7e-6}
#: a poroelastic run's (Taylor–Hood) seconds per time step and per triangle and step, one thread (fitted 2026-12-23
#: on Terzaghi's column at 64 and 256 triangles, 208 steps, 1.74 and 3.78 s)
SECONDS_PER_STEP_BIOT, SECONDS_PER_TRIANGLE_STEP_BIOT = 5.1e-3, 5.1e-5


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
    if entry["type"] == BIOT:
        times = document.si["study"]["time"]
        steps = len(times["values"] if isinstance(times, dict) else times) - 1
        return {"estimated_triangles": estimated,
                "estimated_seconds": (SECONDS_PER_STEP_BIOT + SECONDS_PER_TRIANGLE_STEP_BIOT * estimated) * max(steps, 1)}
    if entry["type"] == TRANSIENT:
        times = document.si["study"]["time"]
        steps = len(times["values"] if isinstance(times, dict) else times) - 1
        return {"estimated_triangles": estimated,
                "estimated_seconds": SECONDS_PER_TRIANGLE[order] * estimated +
                (SECONDS_PER_STEP + SECONDS_PER_TRIANGLE_STEP[order] * estimated) * max(steps, 1)}
    return {"estimated_triangles": estimated, "estimated_seconds": SECONDS_PER_TRIANGLE[order] * estimated}


#: bytes per instant of a transient record, before base64: the pore pressure (float32 per vertex) and the flux (two
#: float32 per triangle); a poroelastic one also |u|, u_x, u_y per vertex and five float32 per triangle; and of the
#: mesh once: float64 coordinates and uint32 triangles
BYTES_PER_VERTEX, BYTES_PER_TRIANGLE = 4, 8
BIOT_BYTES_PER_VERTEX, BIOT_BYTES_PER_TRIANGLE = 16, 28
MESH_BYTES_PER_VERTEX, MESH_BYTES_PER_TRIANGLE = 16, 12
#: the value rows and boundary rows of one instant, as JSON (measured: about 600 bytes on the drained layer, 1,300 on
#: Terzaghi's column with its four names): a base and a share per boundary name (larger for a poroelastic row)
JSON_BYTES_PER_INSTANT, JSON_BYTES_PER_NAME, BIOT_JSON_BYTES_PER_NAME = 700, 100, 300
RECORD_MARGIN = 1.02
#: the most instants whose fields a transient record keeps
MAX_FIELD_INSTANTS = 101


def kept_instants(count) -> list:
    """The instants whose fields the record keeps: all when there are at most MAX_FIELD_INSTANTS, otherwise evenly
    spaced indices, the first and the last included."""
    if count <= MAX_FIELD_INSTANTS:
        return list(range(count))
    return sorted({int(round(i * (count - 1) / (MAX_FIELD_INSTANTS - 1))) for i in range(MAX_FIELD_INSTANTS)})


def record_bytes(vertices, triangles_, instants, kind=TRANSIENT, names=4) -> int:
    """The estimated size of a transient record: its arrays with base64 (4/3) and its rows per instant, with a margin
    (RECORD_MARGIN; the drained layer at 2 x 32, 8 x 128 and 12 x 192 measured within 0.05% of the estimate)."""
    per_vertex, per_triangle = ((BIOT_BYTES_PER_VERTEX, BIOT_BYTES_PER_TRIANGLE) if kind == BIOT
                                else (BYTES_PER_VERTEX, BYTES_PER_TRIANGLE))
    raw = instants * (per_vertex * vertices + per_triangle * triangles_)
    raw += MESH_BYTES_PER_VERTEX * vertices + MESH_BYTES_PER_TRIANGLE * triangles_
    # the last instant again at the top level, with |q|, q_x and q_y
    raw += per_vertex * vertices + (3 * 4 + per_triangle) * triangles_
    per_name = BIOT_JSON_BYTES_PER_NAME if kind == BIOT else JSON_BYTES_PER_NAME
    return int((raw * 4 / 3 + (JSON_BYTES_PER_INSTANT + per_name * names) * instants) * RECORD_MARGIN)


def row_names(document, meshed) -> int:
    """The number of boundary rows per instant: a poroelastic record has one per mesh boundary name; a Darcy record one
    per name with a condition."""
    if _entry(document)["type"] == BIOT:
        return len(meshed[0].boundary_edges)
    e = _entry(document)
    return len({t for k in ("prescribed_pore_pressure", "inward_volumetric_flux") for t in (e.get(k) or {})})


def bound(document, meshed):
    """A transient run whose record would exceed the shell's size is refused before the solve."""
    kind = _entry(document)["type"]
    if kind == DARCY:
        return None
    from .physics2d_runs import RECORD_BYTES
    times = document.si["study"]["time"]               # in SI: the list of the study's times
    instants = len(kept_instants(len(times["values"] if isinstance(times, dict) else times)))
    size = record_bytes(len(meshed[0].nodes), len(meshed[0].triangles), instants, kind, row_names(document, meshed))
    if size <= RECORD_BYTES:
        return None
    return {"detail": f"the record of {instants} instants on this mesh ({len(meshed[0].triangles)} triangles) would "
                      f"hold about {size / 1e6:.3g} MB; Studio keeps at most {RECORD_BYTES / 1e6:.3g} MB (fewer "
                      "study times or a coarser mesh); the document still runs in full from Python and the "
                      "command line",
            "code": "E-MESH-COUNT", "path": "study.time.values"}


def digests(result) -> dict:
    """{name: SHA-256} of every array of ``result.arrays()`` (C order, native float64 or int)."""
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.arrays().items())}


#: the field export's table (``physics2d_export``): {type: {array: (role, axis, components)}}
_MESH = {"node_coordinates": ("points", None, None), "triangles": ("cells", None, None),
         "triangle_regions": ("region", None, None), "edges": ("midpoints", None, None)}
EXPORT = {DARCY: {**_MESH, "pore_pressure": ("point", None, None), "darcy_velocity": ("cell", None, "vector")},
          TRANSIENT: {**_MESH, "time": ("axis", None, None), "pore_pressure": ("point", "time", None),
                      "darcy_velocity": ("cell", "time", "vector")},
          BIOT: {**_MESH, "time": ("axis", None, None), "pore_pressure": ("point", "time", None),
                 "darcy_velocity": ("cell", "time", "vector"), "displacement": ("point", "time", "vector"),
                 "effective_stress": ("cell", "time", "split"), "total_stress": ("cell", "time", "split"),
                 "volumetric_strain": ("cell", "time", None), "fluid_content": ("cell", "time", None)}}


def flow_balance(summary) -> dict:
    """The sum of the outward flow rates (the summary's), with the fluid source when there is one, and the largest
    inflow. The net (the sum less the source) is measured against the largest inflow; with a source and no inflow
    through a boundary (the fluid comes from inside), against the source (``ratio_of`` ``"source"``)."""
    rates = {t: v["value"] for t, v in summary["outward_volumetric_flow_rate_per_depth"].items()}
    total = float(sum(rates.values()))
    source = summary["fluid_source_rate_per_depth"]["value"]
    inflow = max([-v for v in rates.values()] + [0.0])
    net = total - source
    out = {"what": "flow", "sum": total, "largest_inflow": inflow, "ratio": net / inflow if inflow else None,
           "unit": "m^2/s"}
    if source:
        out.update({"source": source, "net": net})
        if not inflow:
            out.update({"ratio": net / abs(source), "ratio_of": "source"})
    return out


def record(result) -> dict:
    if result.physics_type in (TRANSIENT, BIOT):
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
    biot = s["physics_type"] == BIOT
    rows = [["Engine", s["physics_type"], None],
            ["Mesh", f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles", None],
            ["Element order", "P2 displacement, P1 pressure (Taylor–Hood)" if biot else f"P{order}", None],
            ["Time integration", f"{s['time_integration']}, {s['steps']} steps", None],
            ["Pore pressure minimum", float(pressure.min()), "Pa"],
            ["Pore pressure maximum", float(pressure.max()), "Pa"],
            ["Largest Darcy flux |q|", float(q_size.max()) if len(q_size) else 0.0, "m/s"],
            ["Fluid source rate per depth", s["fluid_source_rate_per_depth"]["values"][k], "m²/s"],
            ["Fluid volume per depth", s["fluid_volume_per_depth"]["values"][k], "m²"],
            ["Fluid balance residual (engine)", s["fluid_balance_residual"]["values"][k], None]]
    if biot:
        rows += [["Largest displacement |u|", s["maximum_displacement"]["values"][k], "m"],
                 ["Force balance residual (engine)", s["force_balance_residual"]["values"][k], None]]
    return rows


BIOT_COLUMNS = ({"key": "flow_rate", "title": "outward flow rate per depth", "unit": "m^2/s"},
                {"key": "reaction_x", "title": "reaction force x per depth", "unit": "N/m"},
                {"key": "reaction_y", "title": "reaction force y per depth", "unit": "N/m"},
                {"key": "applied_x", "title": "applied force x per depth", "unit": "N/m"},
                {"key": "applied_y", "title": "applied force y per depth", "unit": "N/m"},
                {"key": "mean_u_x", "title": "mean displacement x", "unit": "m"},
                {"key": "mean_u_y", "title": "mean displacement y", "unit": "m"})


def biot_rows(s, tags, k) -> list:
    """The boundary rows at instant k: each name's outward flow rate, reaction and applied forces and mean
    displacement (the summary's; None where the summary has none)."""
    def pair(key, tag):
        v = s[key].get(tag)
        return (None, None) if v is None else tuple(v["values"][k])
    out = []
    for tag in tags:
        flow = s["outward_volumetric_flow_rate_per_depth"].get(tag)
        (rx, ry), (ax, ay), (ux, uy) = (pair("reaction_force_per_depth", tag), pair("applied_force_per_depth", tag),
                                        pair("mean_displacement", tag))
        out.append({"name": tag, "flow_rate": None if flow is None else flow["values"][k], "reaction_x": rx,
                    "reaction_y": ry, "applied_x": ax, "applied_y": ay, "mean_u_x": ux, "mean_u_y": uy})
    return out


def transient_record(result) -> dict:
    a = result.arrays()
    s = result.summary()
    biot = result.physics_type == BIOT
    n = len(a["node_coordinates"])
    times = np.asarray(a["time"], dtype=np.float64)
    pressure = np.asarray(a["pore_pressure"], dtype=np.float64)[:, :n]
    q = np.asarray(a["darcy_velocity"], dtype=np.float64)
    size = np.hypot(q[..., 0], q[..., 1])
    order = 2 if biot else int(s["element_order"])
    rates = s["outward_volumetric_flow_rate_per_depth"]
    last = len(times) - 1
    p_scale = float(np.abs(pressure).max()) if pressure.size else 0.0
    q_scale = float(size.max()) if size.size else 0.0
    kept = kept_instants(len(times))
    fields = [{"name": "pore_pressure", "title": "p", "unit": "Pa", "where": "nodes", "values": b64(pressure[last], "f4"),
               "scale": p_scale, **({"note": "the P2 pressure drawn from its vertex values"}
                                     if order == 2 and not biot else {})},
              {"name": "darcy_flux", "title": "|q|", "unit": "m/s", "where": "triangles", "of_vector": "magnitude",
               "values": b64(size[last], "f4"), "scale": q_scale},
              {"name": "darcy_flux_x", "title": "q_x", "unit": "m/s", "where": "triangles", "of_vector": "x",
               "values": b64(q[last, :, 0], "f4"), "scale": q_scale},
              {"name": "darcy_flux_y", "title": "q_y", "unit": "m/s", "where": "triangles", "of_vector": "y",
               "values": b64(q[last, :, 1], "f4"), "scale": q_scale}]
    steps_fields = {"pore_pressure": [b64(pressure[k], "f4") for k in kept]}
    if biot:
        u = np.asarray(a["displacement"], dtype=np.float64)[:, :n]
        u_size = np.hypot(u[..., 0], u[..., 1])
        u_scale = float(u_size.max()) if u_size.size else 0.0
        stress = np.asarray(a["effective_stress"], dtype=np.float64)
        s_scale = float(np.abs(stress).max()) if stress.size else 0.0
        strain = np.asarray(a["volumetric_strain"], dtype=np.float64)
        content = np.asarray(a["fluid_content"], dtype=np.float64)
        extra = [("displacement", "|u|", "m", "nodes", u_size, u_scale, "the P2 displacement drawn from its vertex values"),
                 ("displacement_x", "u_x", "m", "nodes", u[..., 0], u_scale, None),
                 ("displacement_y", "u_y", "m", "nodes", u[..., 1], u_scale, None),
                 ("volumetric_strain", "ε_v", "", "triangles", strain, float(np.abs(strain).max()), None),
                 ("fluid_content", "ζ", "", "triangles", content, float(np.abs(content).max()), None),
                 ("effective_stress_xx", "σ'xx", "Pa", "triangles", stress[..., 0], s_scale, None),
                 ("effective_stress_yy", "σ'yy", "Pa", "triangles", stress[..., 1], s_scale, None),
                 ("effective_stress_xy", "σ'xy", "Pa", "triangles", stress[..., 2], s_scale, None)]
        for name, title, unit, where, data, scale, note in extra:
            fields.append({"name": name, "title": title, "unit": unit, "where": where, "values": b64(data[last], "f4"),
                           "scale": scale, **({"note": note} if note else {})})
            steps_fields[name] = [b64(data[k], "f4") for k in kept]
        tags = sorted(result.mesh.boundary_edges)
        rows = [biot_rows(s, tags, k) for k in kept]
        columns = list(BIOT_COLUMNS)
        history = {"title": "Largest displacement |u|", "unit": "m", "x": {"values": [float(t) for t in times], "unit": "s"},
                   "series": [{"name": "largest |u|", "values": list(s["maximum_displacement"]["values"])}]}
        note_text = ("Per metre of depth at the shown instant; flow outward positive, forces in N/m; the boundaries "
                     "without a condition are impermeable and traction-free.")
    else:
        rows = [[{"name": t, "flow_rate": v["values"][k]} for t, v in rates.items()] for k in kept]
        columns = [{"key": "flow_rate", "title": "outward flow rate per depth", "unit": "m^2/s"}]
        history = {"title": "Outward flow rate per depth of each named boundary", "unit": "m²/s",
                   "x": {"values": [float(t) for t in times], "unit": "s"},
                   "series": [{"name": t, "values": list(v["values"])} for t, v in rates.items()]}
        note_text = ("Per metre of depth, outward positive, at the shown instant; the boundaries without a condition "
                     "are impermeable.")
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
            "boundary": {"columns": columns, "rows": rows[-1], "depth": None, "note": note_text},
            "balance": None,
            "warnings": [],
            "time": {"values": [float(times[k]) for k in kept], "unit": "s", "of": len(times),
                     **({"note": f"fields, boundary rows and values kept at {len(kept)} of {len(times)} instants "
                                 "(evenly spaced); the Over time history has every instant"}
                        if len(kept) < len(times) else {})},
            "steps": {"fields": steps_fields, "vector": [b64(q[k], "f4") for k in kept],
                      "boundary_rows": rows, "values": values},
            "history": history}
