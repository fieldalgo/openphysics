# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's porous-media adapter (``physics2d_runs.ADAPTERS['porous2d']``): ``flow.darcy2d`` through
the public simcase API (``Document``, ``porous2d_mesh``, ``solve_porous2d``), the same mesh and solve as
``simcase.run``.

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
TYPES = (DARCY,)
#: Studio's bound: the sheet pile at 0.15 m (101,387 triangles) solves in 14 s at P2 with one thread and its record
#: is about 6 MB, under the shell's 8 MB
MAX_TRIANGLES = 100_000
#: seconds per triangle to mesh and solve (one thread; fitted on the sheet pile at 0.5, 0.2 and 0.15 m)
SECONDS_PER_TRIANGLE = {1: 5e-5, 2: 1.4e-4}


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
    order = int(_entry(document).get("element_order", 1))
    return {"estimated_triangles": estimated, "estimated_seconds": SECONDS_PER_TRIANGLE[order] * estimated}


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
