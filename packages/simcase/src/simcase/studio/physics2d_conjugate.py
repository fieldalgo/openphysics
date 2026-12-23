# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's conjugate heat adapter (``physics2d_runs.ADAPTERS['conjugate2d']``): ``thermal.conjugate2d``
through the public simcase API (``Document``, ``conjugate_heat2d_mesh``, ``solve_conjugate_heat2d``), the same
mesh and solves as ``simcase.run``.

The record is drawn on the solve's region mesh (after the kind's corner split):

- Fields at its vertices: the temperature (K; for ``element_order`` 2 the vertex values of the P2 temperature, which
  the page interpolates linearly), the speed |u| and the velocity components (m/s, from the flow's P2 velocity at
  the fluid's vertices, zero in the solids); per triangle the heat flux magnitude (W/m^2) and the cell Peclet
  number. The pressure lives on the fluid only and is not a colour field; the pressure drop is a value.
- The vector field ``velocity``: P2 on the region mesh, at its vertices and the midpoints of ``mesh.edges`` (the
  flow's values in the fluid, zero in the solids, where the no-slip interface already holds zero).
- Values: the flow model, the temperature's order and stabilization, the mesh, each region's temperature range and
  mean, the pressure drop, the outlet mixing-cup temperatures, the heat each solid gives the fluid, the relative
  energy balance and the largest cell Peclet number, every number the summary's own.
- Per boundary name: the heat entering through it, the enthalpy flowing out and the volumetric flow rate, per
  metre of depth; the balance is the energy balance (source + heat in by conduction - enthalpy out).
- Warnings: the kind's own (``W-CELL-PECLET-UNSTABILIZED``, ``W-CELL-PECLET-P1-SUPG``, ``W-BACKFLOW-TEMPERATURE``)
  with their paths.
- ``check_extra``: the estimated triangle count (4 A / h^2) and solve time (measured on the chip example, one
  thread), labelled as estimates; nothing is refused for them.
"""
from __future__ import annotations

import hashlib

import numpy as np

import simcase
from simcase import Document

from .physics2d_runs import b64

ID = "conjugate2d"
TITLE = "Conjugate heat (solid and fluid)"
TYPES = ("thermal.conjugate2d",)
#: Studio's bound: the chip example (3,684 triangles before its corner split) runs in about 4.4 s with one thread;
#: 15,886 triangles in 29 s (Navier–Stokes), so the bound runs in well under a minute and its record is under 2 MB
MAX_TRIANGLES = 20_000
INTERFACE = "interface"
#: the velocity fields' legend: a solid's 0 is not a fluid at rest
SOLID_NOTE = "the solids carry no flow: the map shows 0 there, which is not a fluid at rest"
#: the time to mesh and solve, SECONDS_FACTOR * triangles**SECONDS_POWER (one thread, Navier–Stokes; Stokes
#: STOKES_SHARE of it), fitted to the chip at 0.25, 0.15 and 0.12 mm (3,684 to 15,886 triangles): 4.4 s to 29 s
SECONDS_FACTOR, SECONDS_POWER, STOKES_SHARE = 1.65e-4, 1.25, 0.28


def read(doc: dict) -> Document:
    d = Document.from_dict(doc)
    d.validate()
    return d


def mesh(document):
    return simcase.conjugate_heat2d_mesh(document)


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def solve(document, meshed):
    return simcase.solve_conjugate_heat2d(document, meshed)


def _entry(document):
    return next(iter(document.si["physics"].values()))


def check_extra(document) -> dict:
    """The estimated triangle count and solve time (estimates, not refusals)."""
    component = next(iter(document.si["geometry"]["components"].values()))
    d = component["domain"]
    area = (float(d["xmax"]) - float(d["xmin"])) * (float(d["ymax"]) - float(d["ymin"]))     # SI: square metres
    size = (document.si.get("mesh") or {}).get("element_size")
    if not size:
        return {}
    estimated = int(round(4 * area / float(size) ** 2))
    model = (_entry(document).get("flow") or {}).get("model", "flow.navier_stokes2d")
    seconds = SECONDS_FACTOR * estimated ** SECONDS_POWER * (STOKES_SHARE if model == "flow.stokes2d" else 1.0)
    return {"estimated_triangles": estimated, "estimated_seconds": seconds}


def digests(result) -> dict:
    """{name: SHA-256} of every array of ``result.arrays()`` (C order, native float64 or int)."""
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.arrays().items())}


#: the field export's table (``physics2d_export``): the region mesh (heat) and the fluid mesh (flow)
EXPORT = {"thermal.conjugate2d": {
    "node_coordinates": ("points", None, None), "triangles": ("cells", None, None),
    "triangle_regions": ("region", None, None), "edges": ("midpoints", None, None),
    "temperature": ("point", None, None), "heat_flux": ("cell", None, "vector"),
    "cell_peclet_number": ("cell", None, None),
    "flow_triangles": ("flow_cells", None, None), "flow_node_to_node": ("flow_map", None, None),
    "flow_edges": ("flow_midpoints", None, None), "velocity": ("flow_point", None, "vector"),
    "pressure": ("flow_point", None, None)}}


def region_edges(triangles_) -> np.ndarray:
    """(E, 2) every edge of the triangles once, each (low, high), sorted."""
    t = np.asarray(triangles_, dtype=np.int64)
    e = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    return np.unique(e, axis=0)


def velocity_on_region_mesh(result, edges):
    """(n + E, 2) the flow's P2 velocity on the region mesh: its vertices, then the midpoints of ``edges``; zero
    where the fluid is not (the solids, and the interface, where the flow's no-slip value is zero too)."""
    n = len(result.mesh.nodes)
    flow = result.flow
    fn = len(flow.mesh.nodes)
    node = np.asarray(result.flow_node_map(), dtype=np.int64)
    velocity = np.asarray(flow.velocity, dtype=np.float64)
    out = np.zeros((n + len(edges), 2))
    out[node] = velocity[:fn]
    index = {(int(a), int(b)): i for i, (a, b) in enumerate(edges.tolist())}
    for k, (a, b) in enumerate(np.asarray(flow.edges, dtype=np.int64).tolist()):
        pa, pb = int(node[a]), int(node[b])
        out[n + index[(min(pa, pb), max(pa, pb))]] = velocity[fn + k]
    return out


def energy_balance(summary) -> dict:
    """The record's energy balance from the summary's: source + conductive in - enthalpy out, in W/m."""
    e = summary["energy_balance"]
    source, conductive, enthalpy = (e["source_per_depth"]["value"], e["conductive_in_per_depth"]["value"],
                                    e["enthalpy_outflow_per_depth"]["value"])
    return {"what": "energy", "source": source, "conductive_in": conductive, "enthalpy_outflow": enthalpy,
            "sum": source + conductive - enthalpy, "ratio": e["relative_energy_balance"], "unit": "W/m"}


COLUMNS = ({"key": "inward_heat_rate", "title": "heat entering per depth", "unit": "W/m",
            "summary": "inward_heat_rate_per_depth"},
           {"key": "enthalpy_outflow", "title": "enthalpy flowing out per depth", "unit": "W/m",
            "summary": "outward_enthalpy_flow_per_depth"},
           {"key": "flow_rate", "title": "outward flow rate per depth", "unit": "m^2/s",
            "summary": "volumetric_flow_rate_per_depth"})


def boundary_rows(result, summary) -> list:
    rows = []
    for tag in sorted(t for t in result.mesh.boundary_edges if t != INTERFACE):
        row = {"name": tag}
        for c in COLUMNS:
            v = summary[c["summary"]].get(tag)
            row[c["key"]] = None if v is None else v["value"]
        rows.append(row)
    return rows


def value_rows(summary) -> list:
    s = summary
    rows = [["Engine", s["physics_type"], None], ["Flow", s["flow_model"], None],
            ["Temperature", f"P{s['element_order']}, stabilization {s['stabilization']}", None],
            ["Mesh", f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles "
                     f"({s['split_corner_triangles']} corner triangles split)", None]]
    for r, t in s["temperature_by_region"].items():
        role = s["regions"][r]["role"]
        rows += [[f"Temperature minimum, {r} ({role})", t["minimum"]["value"], "K"],
                 [f"Temperature maximum, {r} ({role})", t["maximum"]["value"], "K"],
                 [f"Temperature mean, {r} ({role})", t["mean"]["value"], "K"]]
    rows.append(["Pressure drop", s["pressure_drop"]["value"], "Pa"])
    for tag, v in s["mixing_cup_temperature"].items():
        rows.append([f"Mixing-cup temperature, {tag}", v["value"], "K"])
    for r, v in s["solid_to_fluid_heat_rate_per_depth"].items():
        rows.append([f"Heat from {r} to the fluid per depth", v["value"], "W/m"])
    rows.append(["Relative energy balance", s["energy_balance"]["relative_energy_balance"], None])
    rows.append(["Largest cell Peclet number", s["maximum_cell_peclet_number"], None])
    return rows


def record(result) -> dict:
    s = result.summary()
    x = np.asarray(result.mesh.nodes, dtype=np.float64)
    tris = np.asarray(result.mesh.triangles, dtype=np.int64)
    n = len(x)
    edges = region_edges(tris)
    velocity = velocity_on_region_mesh(result, edges)
    nodal = velocity[:n]
    speed = np.hypot(nodal[:, 0], nodal[:, 1])
    temperature = np.asarray(result.temperature, dtype=np.float64)
    flux = np.asarray(result.heat.heat_flux, dtype=np.float64)
    flux_size = np.hypot(flux[:, 0], flux[:, 1])
    peclet = np.asarray(result.heat.peclet_number, dtype=np.float64)
    speed_scale = float(np.hypot(velocity[:, 0], velocity[:, 1]).max()) if len(velocity) else 0.0
    order_note = ("the P2 temperature drawn from its vertex values" if s["element_order"] == 2 else "")
    fields = [{"name": "temperature", "title": "T", "unit": "K", "where": "nodes", "values": b64(temperature, "f4"),
               "scale": float(np.abs(temperature).max()), **({"note": order_note} if order_note else {})},
              {"name": "speed", "title": "|u|", "unit": "m/s", "where": "nodes", "values": b64(speed, "f4"),
               "scale": speed_scale, "note": SOLID_NOTE},
              {"name": "velocity_x", "title": "u_x", "unit": "m/s", "where": "nodes", "values": b64(nodal[:, 0], "f4"),
               "scale": speed_scale, "note": SOLID_NOTE},
              {"name": "velocity_y", "title": "u_y", "unit": "m/s", "where": "nodes", "values": b64(nodal[:, 1], "f4"),
               "scale": speed_scale, "note": SOLID_NOTE},
              {"name": "heat_flux", "title": "|q|", "unit": "W/m²", "where": "triangles",
               "values": b64(flux_size, "f4"), "scale": float(flux_size.max()) if len(flux_size) else 0.0},
              {"name": "cell_peclet_number", "title": "Cell Peclet number", "unit": "", "where": "triangles",
               "values": b64(peclet, "f4"), "scale": float(peclet.max()) if len(peclet) else 0.0}]
    warnings = [{"code": d.code, "path": d.path, "message": d.message} for d in result.warnings]
    return {"mesh": {"nodes": b64(x, "f8"), "node_count": int(n), "triangles": b64(tris, "u4"),
                     "triangle_count": int(len(tris)), "edges": b64(edges, "u4"), "edge_count": int(len(edges)),
                     "boundary": {t: b64(np.asarray(e, dtype=int).reshape(-1, 2), "u4")
                                  for t, e in sorted(result.mesh.boundary_edges.items())},
                     "coordinates": ["x", "y"], "axisymmetric": False},
            "fields": fields, "default_field": "temperature",
            "vector": {"name": "velocity", "title": "u", "unit": "m/s", "interpolation": "p2", "components": ["x", "y"],
                       "values": b64(velocity, "f4")},
            "values": value_rows(s),
            "boundary": {"columns": [{k: c[k] for k in ("key", "title", "unit")} for c in COLUMNS],
                         "rows": boundary_rows(result, s), "depth": None,
                         "note": "Per metre of depth. The heat entering is that of the heat conditions (a prescribed "
                                 "temperature's reaction, a flux, convection); the enthalpy and the flow rate are "
                                 "the fluid's, outward positive."},
            "balance": energy_balance(s),
            "warnings": warnings,
            "history": None}
