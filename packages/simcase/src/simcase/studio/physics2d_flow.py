# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's flow adapter (``physics2d_runs.ADAPTERS['flow2d']``): ``flow.stokes2d`` and
``flow.navier_stokes2d`` through the public simcase API (``Document``, ``flow2d_mesh``, ``solve_flow2d``).

- Fields: the speed |u|, the velocity components (at the nodes, from the P2 velocity) and the pressure (P1, at the
  nodes); the vector field ``velocity`` at the nodes and the edge midpoints (P2), which the page's arrows and
  streamlines interpolate.
- Per boundary name: the outward volumetric flow rate (the summary's) and the force on the fluid through that
  boundary, ∫ σ n ds with σ = −p I + μ (∇u + ∇uᵀ) and n outward, from the P2 velocity and the P1 pressure on the
  edges (3-point Gauss): planar per metre of depth; axisymmetric its axial component over the revolution (2π r ds).
  It is approximate at a given mesh: for Stokes the record states how far the forces and the body force are from
  balance (``equilibrium``), and the page says so beside the table. (A force from the nodal residuals, with each
  corner shared, balances to rounding; it was not adopted because, where an inlet meets a wall, neither it nor the
  direct integral converges as the mesh is refined, and it was not closer to a fine-mesh value at every size.)
- Each field's physical scale (``scale``, so that a field that is zero in theory and holds round-off only is not
  drawn as a pattern): for the velocity fields the larger of the largest speed and
  the loads' speed f L² / μ and |t| L / μ (a fluid at rest has round-off speeds), μ U / L for the pressure (μ the
  largest viscosity, U the largest speed, L the domain's smallest extent); the page draws a field whose range is at
  most 1e-12 of it flat, as zero to round-off. The pressure's scale is the largest of μ U / L, |f| L and |t|.
- The mass balance: the sum of the outward flow rates against the largest inflow.
- The Navier–Stokes residual history (``newton_residuals``).
- ``check_extra``: an estimated Reynolds number ρ U L / μ (U the largest prescribed speed, L the smallest extent of
  the domain, ρ and μ the background material's), labelled as an estimate; nothing is refused for it. Also the
  estimated triangle count (4 A / h², A the domain's area, h the element size) and solve time (3.5e-5 T^1.25 s for
  Stokes, 8.5 times that for Navier–Stokes; measured on the shipped channel and cavity with one thread).
"""
from __future__ import annotations

import hashlib
import math

import numpy as np

import simcase
from simcase import Document, prescribed_velocity_vectors

from .physics2d_child import b64

ID = "flow2d"
TITLE = "Steady flow (Stokes, Navier–Stokes)"
TYPES = ("flow.stokes2d", "flow.navier_stokes2d")
MAX_TRIANGLES = 40_000
GAUSS = ((0.5 - math.sqrt(15) / 10, 5 / 18), (0.5, 8 / 18), (0.5 + math.sqrt(15) / 10, 5 / 18))


def read(doc: dict) -> Document:
    d = Document.from_dict(doc)
    d.validate()
    return d


def mesh(document):
    return simcase.flow2d_mesh(document)


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def solve(document, meshed):
    return simcase.solve_flow2d(document, meshed)


def _entry(document):
    return next(iter(document.si["physics"].values()))


def check_extra(document) -> dict:
    """The estimated Reynolds number (not a refusal)."""
    p = _entry(document)
    component = next(iter(document.si["geometry"]["components"].values()))
    background = (component.get("background") or {}).get("material")
    material = (document.si.get("materials") or {}).get(background) or {}
    speeds = [math.hypot(*u) for v in (p.get("prescribed_velocity") or {}).values() for u in prescribed_velocity_vectors(v)]
    d = component["domain"]
    extent = min(float(d["xmax"]) - float(d["xmin"]), float(d["ymax"]) - float(d["ymin"]))   # SI: metres
    area = (float(d["xmax"]) - float(d["xmin"])) * (float(d["ymax"]) - float(d["ymin"]))
    size = (document.si.get("mesh") or {}).get("element_size")
    out = {}
    if size:
        estimated = int(round(4 * area / float(size) ** 2))
        seconds = 3.5e-5 * estimated ** 1.25 * (8.5 if p["type"] == "flow.navier_stokes2d" else 1.0)
        out = {"estimated_triangles": estimated, "estimated_seconds": seconds}
    mu, rho = material.get("dynamic_viscosity"), material.get("mass_density")
    if mu is None or rho is None or not speeds:
        return {**out, "reynolds": None, "reynolds_note": "no estimate (the fluid gives no mass_density)"
                if rho is None else "no estimate"}
    return {**out, "reynolds": float(rho) * max(speeds) * extent / float(mu),
            "reynolds_note": "estimate ρ U L / μ of the background material: U the largest prescribed speed (the mean "
                             "of a developed flow), L the smallest extent of the domain"}


def _owner_and_midpoints(arrays):
    x, tris, edges = arrays["node_coordinates"], arrays["triangles"], arrays["edges"]
    n = len(x)
    mid = {tuple(sorted(e)): n + i for i, e in enumerate(edges.tolist())}
    owner = {}
    for t, tri in enumerate(tris.tolist()):
        for i, j in ((0, 1), (1, 2), (2, 0)):
            owner.setdefault(tuple(sorted((tri[i], tri[j]))), t)
    return mid, owner


def _materials(result, arrays):
    names = result.mesh.region_names
    regions = arrays["triangle_regions"]
    mu_of = result.solver_arguments["dynamic_viscosity"]
    rho_of = result.solver_arguments.get("mass_density") or {}
    mu = np.array([float(mu_of[names[r]]) for r in regions])
    rho = np.array([float(rho_of.get(names[r], 0.0)) if isinstance(rho_of, dict) else float(rho_of) for r in regions])
    body = result.solver_arguments.get("body_force_density")
    return mu, rho, np.zeros(2) if body is None else np.asarray(body, float)


def direct_forces(result):
    """``(forces, parts)``: forces {name: (Fx, Fy)} on the fluid through each boundary name, ∫ σ n ds on its P2 edges
    (3-point Gauss), planar per metre of depth, axisymmetric with 2π r ds; and parts {(name, vertex): (Fx, Fy)}, the
    same integral against the vertex's shape function over the name's edges at that vertex (the corner parts a nodal-residual force would share)."""
    a = result.arrays()
    x, tris = a["node_coordinates"], a["triangles"]
    u, p = a["velocity"], a["pressure"]
    mid, owner = _owner_and_midpoints(a)
    mu = _materials(result, a)[0]
    axisymmetric = result.axisymmetric
    forces, parts = {}, {}
    for tag, pairs in result.mesh.boundary_edges.items():
        total = np.zeros(2)
        for ia, ib in np.asarray(pairs, dtype=int).reshape(-1, 2).tolist():
            t = owner[tuple(sorted((ia, ib)))]
            tri = tris[t].tolist()
            pts = x[tri]
            jac = np.array([pts[1] - pts[0], pts[2] - pts[0]]).T
            inv = np.linalg.inv(jac)
            grad_l = np.array([-inv[0] - inv[1], inv[0], inv[1]])          # rows: ∇L1, ∇L2, ∇L3
            dofs = tri + [mid[tuple(sorted((tri[0], tri[1])))], mid[tuple(sorted((tri[1], tri[2])))],
                          mid[tuple(sorted((tri[2], tri[0])))]]
            third = [k for k in tri if k not in (ia, ib)][0]
            tangent = x[ib] - x[ia]
            length = float(np.hypot(*tangent))
            normal = np.array([tangent[1], -tangent[0]]) / length
            if normal @ (x[third] - x[ia]) > 0:
                normal = -normal
            for s, w in GAUSS:
                point = x[ia] + s * tangent
                lam = np.linalg.solve(np.vstack([np.ones(3), pts.T]), np.r_[1.0, point])
                grads = [(4 * lam[k] - 1) * grad_l[k] for k in range(3)]
                grads += [4 * (lam[j] * grad_l[i] + lam[i] * grad_l[j]) for i, j in ((0, 1), (1, 2), (2, 0))]
                gu = sum(np.outer(u[d], g) for d, g in zip(dofs, grads))      # gu[c, k] = ∂u_c/∂x_k
                pressure = float(lam @ p[tri])
                sigma = -pressure * np.eye(2) + mu[t] * (gu + gu.T)
                weight = w * length * (2 * math.pi * point[0] if axisymmetric else 1.0)
                traction = weight * (sigma @ normal)
                total += traction
                for vertex, la in ((ia, 1 - s), (ib, s)):
                    parts[(tag, vertex)] = parts.get((tag, vertex), np.zeros(2)) + traction * la * (2 * la - 1)
        forces[tag] = (float(total[0]), float(total[1]))
    return forces, {k: tuple(map(float, v)) for k, v in parts.items()}


def equilibrium(result, forces) -> dict | None:
    """Stokes: the sum of the boundary forces plus the body force over the fluid, against the largest boundary force
    (the direct integral does not balance exactly at a given mesh). None for Navier–Stokes: no balance is
    computed there, because the momentum flux through the boundaries would have to be added."""
    if result.physics_type == "flow.navier_stokes2d":
        return None
    a = result.arrays()
    body = _materials(result, a)[2]
    pts = a["node_coordinates"][a["triangles"]]
    area = 0.5 * np.abs((pts[:, 1, 0] - pts[:, 0, 0]) * (pts[:, 2, 1] - pts[:, 0, 1])
                        - (pts[:, 1, 1] - pts[:, 0, 1]) * (pts[:, 2, 0] - pts[:, 0, 0]))
    volume = float(np.sum(area * (2 * math.pi * pts[:, :, 0].mean(axis=1) if result.axisymmetric else 1.0)))
    total = np.sum(list(forces.values()), axis=0) + (np.array([0.0, body[1]]) if result.axisymmetric else body) * volume
    largest = max(abs(v) for pair in forces.values() for v in pair)
    return {"sum": [float(total[0]), float(total[1])], "ratio": float(np.abs(total).max() / largest) if largest else None}


def digests(result) -> dict:
    """{name: SHA-256} of every array of ``result.arrays()`` (C order, native float64 or int)."""
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.arrays().items())}


def record(result) -> dict:
    a = result.arrays()
    s = result.summary()
    x, tris, edges, vel, pres = (a["node_coordinates"], a["triangles"], a["edges"], a["velocity"], a["pressure"])
    n = len(x)
    axisymmetric = result.axisymmetric
    comps = ["r", "z"] if axisymmetric else ["x", "y"]
    nodal = np.asarray(vel[:n], float)
    # each field's physical scale: a field whose range is round-off is drawn flat against it
    speed = float(np.hypot(vel[:, 0], vel[:, 1]).max()) if len(vel) else 0.0
    extent = float(min(np.ptp(x[:, 0]), np.ptp(x[:, 1])))
    mu = max(float(v) for v in result.solver_arguments["dynamic_viscosity"].values())
    stress = mu * speed / extent if extent else 0.0
    # a fluid at rest (a body force balanced hydrostatically) has round-off speeds: the velocity's scale is also taken
    # from the loads, f L^2 / mu and |t| L / mu, which do not come from the solution
    body = result.solver_arguments.get("body_force_density")
    tractions = [np.hypot(*map(float, v)) for v in (result.solver_arguments.get("traction") or {}).values()
                 if not callable(v)]
    loads = max([float(np.hypot(*body)) * extent ** 2 if body is not None else 0.0]
                + [t * extent for t in tractions] + [0.0]) / mu if mu else 0.0
    speed_scale = max(speed, loads)
    # the pressure's scale likewise: viscous μ U / L, hydrostatic |f| L, and the tractions
    stress = max([stress, float(np.hypot(*body)) * extent if body is not None else 0.0] + tractions)
    fields = [{"name": "speed", "title": "|u|", "unit": "m/s", "where": "nodes",
               "values": b64(np.hypot(nodal[:, 0], nodal[:, 1]), "f4"), "scale": speed_scale},
              {"name": f"velocity_{comps[0]}", "title": f"u_{comps[0]}", "unit": "m/s", "where": "nodes",
               "values": b64(nodal[:, 0], "f4"), "scale": speed_scale},
              {"name": f"velocity_{comps[1]}", "title": f"u_{comps[1]}", "unit": "m/s", "where": "nodes",
               "values": b64(nodal[:, 1], "f4"), "scale": speed_scale},
              {"name": "pressure", "title": "p", "unit": "Pa", "where": "nodes", "values": b64(pres, "f4"),
               "note": f"pressure gauge: {s['pressure_gauge']}", "scale": stress}]
    rate_key = "volumetric_flow_rate" if axisymmetric else "volumetric_flow_rate_per_depth"
    rates = {t: v["value"] for t, v in s[rate_key].items()}
    rate_unit = "m^3/s" if axisymmetric else "m^2/s"
    forces = direct_forces(result)[0]
    if axisymmetric:
        forces = {k: (0.0, v[1]) for k, v in forces.items()}
    balance = equilibrium(result, forces)
    depth = None
    if not axisymmetric and "volumetric_flow_rate" in s:
        depth = next((s["volumetric_flow_rate"][t]["value"] / v for t, v in rates.items() if v), None)
    columns = [{"key": "flow_rate", "title": "outward flow rate" + ("" if axisymmetric else " per depth"),
                "unit": rate_unit}]
    if axisymmetric:
        columns.append({"key": "force_z", "title": "axial force on the fluid", "unit": "N"})
    else:
        columns += [{"key": "force_x", "title": "force on the fluid x, per depth", "unit": "N/m"},
                    {"key": "force_y", "title": "force on the fluid y, per depth", "unit": "N/m"}]
    rows = []
    for tag in sorted(result.mesh.boundary_edges):
        row = {"name": tag, "flow_rate": rates.get(tag)}
        fx, fy = forces[tag]
        if axisymmetric:
            row["force_z"] = fy
        else:
            row["force_x"], row["force_y"] = fx, fy
        rows.append(row)
    inflow = max([-v for v in rates.values()] + [0.0])
    total = float(sum(rates.values()))
    values = [["Engine", s["physics_type"], None], ["Coordinates", s["coordinate_system"], None],
              ["Mesh", f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles "
                       f"({s['split_corner_triangles']} corner triangles split)", None],
              ["Pressure minimum", s["minimum_pressure"]["value"], "Pa"],
              ["Pressure maximum", s["maximum_pressure"]["value"], "Pa"],
              ["Pressure gauge", s["pressure_gauge"], None]]
    if axisymmetric:
        values.append(["Viscous dissipation", s["viscous_dissipation"]["value"], "W"])
    else:
        values.append(["Viscous dissipation per depth", s["viscous_dissipation_per_depth"]["value"], "W/m"])
        if "viscous_dissipation" in s:
            values.append(["Viscous dissipation", s["viscous_dissipation"]["value"], "W"])
    if "iteration_count" in s:
        values.append(["Nonlinear steps", s["iteration_count"], None])
    for tag, flow in s["prescribed_flow"].items():
        values.append([f"Prescribed flow rate, {tag}", flow["requested"]["value"], rate_unit])
    if "duct_flow" in s:
        duct = s["duct_flow"]
        values.append([f"Reynolds number ({duct['shape']}, mean speed)", duct["reynolds_number"]["value"], None])
    values += [["Warning", d.message, None] for d in result.doc.diagnostics 
               if d.code in ("W-LAMINAR-LIMIT", "W-PRESCRIBED-FLOW", "W-PRESSURE-UNCERTAIN")]
    return {"mesh": {"nodes": b64(x, "f8"), "node_count": int(n), "triangles": b64(tris, "u4"),
                     "triangle_count": int(len(tris)), "edges": b64(edges, "u4"), "edge_count": int(len(edges)),
                     "boundary": {t: b64(np.asarray(e, dtype=int).reshape(-1, 2), "u4")
                                  for t, e in sorted(result.mesh.boundary_edges.items())},
                     "coordinates": comps, "axisymmetric": bool(axisymmetric)},
            "fields": fields, "default_field": "speed",
            "vector": {"name": "velocity", "title": "u", "unit": "m/s", "interpolation": "p2", "components": comps,
                       "values": b64(vel, "f4")},
            "values": values,
            "boundary": {"columns": columns, "rows": rows, "depth": depth, "equilibrium": balance,
                         "note": ("The forces are the stress integrated on each boundary's edges, which is approximate "
                                  "at a given mesh: " + (f"with the body force they balance to {balance['ratio']:.2g} "
                                                         "of the largest force." if balance and balance["ratio"] is not None
                                                         else "no balance is computed for Navier–Stokes, because the "
                                                              "momentum flux through the boundaries would have to be "
                                                              "added."))},
            "balance": {"sum": total, "largest_inflow": inflow, "ratio": total / inflow if inflow else None,
                        "unit": rate_unit},
            "history": ({"title": "Nonlinear residual (normalized)", "values": list(s["newton_residuals"]),
                         "log": True} if "newton_residuals" in s else None)}
