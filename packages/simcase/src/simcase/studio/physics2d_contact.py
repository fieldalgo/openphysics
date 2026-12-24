# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's contact adapter (``physics2d_runs.ADAPTERS['contact2d']``): ``mechanics.contact2d`` through
the public simcase API (``Document``, ``contact2d_mesh``, ``solve_contact2d_meshed``), the same mesh and solve as
``simcase.run``, on all four routes (frictionless or frictional, small or large sliding).

- Fields at the nodes, at each kept step: |u|, u_x and u_y (m); the displacement is also the record's ``deformation``
  (S10). At the last step only (S14), per triangle: the von Mises stress and σxx, σyy, σxy (Pa).
- The axis (S13): a load path's steps, ``path`` {points: [{index, load_factor, translations}], of}; a frictionless
  small-sliding run is one solve and has no axis.
- ``contact`` (S11, S12): each pair's slave nodes in surface order, chain after chain (the kind gives them sorted by
  node id; the adapter walks the slave's boundary edges), with their pressure, gap, tangential traction (with
  friction), state and pairing at each kept step, float64, as the kind's fields.
- Rows, at the shown step: one per contact pair from the summary's ``steps[k].contact`` only (force per metre of
  depth, contact width, largest pressure, active, stick, slip and unpaired nodes); one per prescribed boundary with
  the sum of the kind's nodal reaction forces on its nodes.
- The balance: the summary's ``balance`` (the last step's: applied, reaction and imbalance per depth).

``bound`` refuses, after meshing and before the solve, nodes × steps above MAX_NODE_STEPS and a record above the shell's
size. ``check_extra`` estimates the nodes (2 A / h²) and the time (a fit per node-step by route; estimates only), and
the page asks before a run estimated over 30 s.
"""
from __future__ import annotations

import hashlib
import re

import numpy as np

import simcase
from simcase import Document, DocumentError

from .physics2d_porous import kept_instants
from .physics2d_runs import b64

ID = "contact2d"
TITLE = "Contact (2D)"
CONTACT = "mechanics.contact2d"
TYPES = (CONTACT,)
#: the kind refuses more than 50,000 displacement unknowns (25,000 nodes); about two triangles per node
MAX_TRIANGLES = 50_000
#: Studio's bound on nodes × steps, measured on 9135e1ad0 (the sliding example, 8,353 nodes × 20 steps = 167,060, in
#: 33.5-39.2 s with one thread; 16,705 × 20 in 127.8 s); measured again on the fixed kind
MAX_NODE_STEPS = 200_000
#: seconds per node-step, by route, a fit of runs on one machine (frictionless 8,353 nodes 1.2 s; the large frictional
#: example 167,060 node-steps 36 s), times (nodes / 8,353) ** GROWTH for the routes along a load path (twice the nodes
#: took about 3.3 times as long); estimates only
SECONDS_PER_NODE_STEP = {"frictionless": 1.5e-4, "frictional": 2.2e-4, "large": 2.2e-4, "large_frictional": 2.2e-4}
REFERENCE_NODES, GROWTH = 8353, 0.72
#: bytes of a record before base64: the mesh once; per node and kept step u (3 fields) and the deformation (2); the
#: stresses once per triangle; the contact arrays (float64) per kept step; the rows per kept step
MESH_BYTES_PER_NODE, MESH_BYTES_PER_TRIANGLE, BYTES_PER_NODE_STEP, BYTES_PER_TRIANGLE = 17, 12, 20, 16
BYTES_PER_CONTACT_NODE_STEP, JSON_BYTES_PER_STEP, RECORD_MARGIN = 26, 5000, 1.05
FORCE_NOTE = ("Forces are per metre of depth (N/m: newtons per metre of depth), from the run's summary; a contact "
              "row's force is the force on the slave body. A boundary's reaction is the sum of the kind's nodal "
              "reaction forces on its nodes (a node on two boundaries counts in each).")
_UNSETTLED = re.compile(r"does not settle(?: at step (\d+))?")


def read(doc: dict) -> Document:
    d = Document.from_dict(doc)
    d.validate()
    return d


def mesh(document):
    return simcase.contact2d_mesh(document)


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def _entry(document):
    (name, entry), = document.si["physics"].items()
    return name, entry


def route(entry) -> str:
    friction = entry.get("friction_coefficient") is not None or any(
        c.get("friction_coefficient") is not None for c in (entry.get("contact") or {}).values())
    large = (entry.get("sliding") or "small") == "large"
    return ("large_frictional" if large else "frictional") if friction else ("large" if large else "frictionless")


def steps_of(entry) -> int:
    """The load path's rows (one for a frictionless small-sliding entry, which is one solve)."""
    if route(entry) == "frictionless":
        return 1
    path = entry.get("load_path") or {}
    factors = path.get("load_factor") if path.get("load_factor") is not None else entry.get("load_factors")
    if isinstance(factors, dict):            # a tagged array of bare numbers
        factors = factors.get("values")
    if factors is not None:
        return len(factors) if isinstance(factors, (list, tuple)) else 1
    translation = path.get("translation") or {}
    return len(next(iter(translation.values()))) if translation else 1


def record_bytes(nodes, triangles_, contact_nodes, steps) -> int:
    kept = len(kept_instants(steps))
    raw = (MESH_BYTES_PER_NODE * nodes + MESH_BYTES_PER_TRIANGLE * triangles_ + BYTES_PER_TRIANGLE * triangles_
           + (BYTES_PER_NODE_STEP * nodes + BYTES_PER_CONTACT_NODE_STEP * contact_nodes) * kept)
    return int((raw * 4 / 3 + JSON_BYTES_PER_STEP * steps) * RECORD_MARGIN)


def _ends(words) -> str:
    return f"{words}; the document still runs in full from Python and the command line"


def bound(document, meshed):
    """nodes × steps above MAX_NODE_STEPS, or a record above the shell's size, refused before the solve."""
    from .physics2d_runs import RECORD_BYTES
    name, e = _entry(document)
    m = meshed[0]
    nodes, steps = int(m.num_nodes), steps_of(e)
    if nodes * steps > MAX_NODE_STEPS:
        return {"detail": _ends(f"{nodes} nodes × {steps} steps = {nodes * steps:,} node-steps; Studio's 2D page solves "
                                f"at most {MAX_NODE_STEPS:,} (fewer load_path rows or a larger mesh.element_size)"),
                "code": "E-MESH-COUNT", "path": f"physics.{name}.load_path"}
    slave = sum(len(np.unique(np.asarray(m.boundary_edges.get(c["slave"], np.zeros((0, 2), int)))))
                for c in e["contact"].values())
    size = record_bytes(nodes, len(m.triangles), slave, steps)
    if size > RECORD_BYTES:
        return {"detail": _ends(f"the record of {len(kept_instants(steps))} kept steps on {nodes} nodes would hold "
                                f"about {size / 1e6:.3g} MB; Studio keeps at most {RECORD_BYTES / 1e6:.3g} MB (a larger "
                                "mesh.element_size)"),
                "code": "E-MESH-COUNT", "path": "mesh.element_size"}
    return None


def unsettled(document, message) -> dict | None:
    """The step a "does not settle" refusal names (1 the first row) and the last that settled; both None when the
    kind's words name no step (the engine does not always say which)."""
    found = _UNSETTLED.search(message)
    if found is None:
        return None
    _name, e = _entry(document)
    k = int(found.group(1)) if found.group(1) else None
    return {"step": k, "last": None if k is None else k - 1, "of": steps_of(e), "sliding": e.get("sliding") or "small"}


def solve(document, meshed):
    try:
        return simcase.solve_contact2d_meshed(document, meshed)
    except DocumentError as exc:
        u = unsettled(document, str(exc)) if getattr(exc, "code", None) == "E-DOMAIN" else None
        if u is not None:
            exc.studio = {"unsettled": u}
        raise


def estimated_nodes(document) -> int | None:
    size = (document.si.get("mesh") or {}).get("element_size")
    if not size:
        return None
    d = next(iter(document.si["geometry"]["components"].values()))["domain"]
    area = (float(d["xmax"]) - float(d["xmin"])) * (float(d["ymax"]) - float(d["ymin"]))     # SI: square metres
    return int(round(2 * area / float(size) ** 2))


def check_extra(document) -> dict:
    """The estimated nodes and solve time (estimates, not refusals)."""
    nodes = estimated_nodes(document)
    if nodes is None:
        return {}
    _name, e = _entry(document)
    r, steps = route(e), steps_of(e)
    growth = 1.0 if r == "frictionless" else (nodes / REFERENCE_NODES) ** GROWTH
    return {"estimated_nodes": nodes, "estimated_triangles": 2 * nodes,
            "estimated_seconds": SECONDS_PER_NODE_STEP[r] * nodes * steps * growth}


#: the field export's table (``physics2d_export``): the mesh, the displacement and the forces per node, the strain and
#: the stress per triangle (each component its own array), the contact nodes' and the prescribed displacements'
#: arrays as sets (their own CSV tables); on a load path, the arrays the kind gives per step at every step
_MESH = {"node_coordinates": ("points", None, None), "triangles": ("cells", None, None),
         "triangle_regions": ("region", None, None)}
_SETS = ("contact_node_ids", "contact_pair_index", "contact_paired", "contact_state", "contact_pressure", "gap",
         "tangential_traction", "slip_increment", "slip")


def _export_table(record) -> dict:
    path = isinstance(record.get("path"), dict)
    stepped = "time" if path else None
    return {**_MESH, **({"load_factor": ("axis", None, None)} if path else {}),
            "displacement": ("point", stepped, "vector"), "applied_force_per_depth": ("point", None, "vector"),
            "reaction_force_per_depth": ("point", stepped, "vector"),
            "contact_force_per_depth": ("point", stepped, "vector"),
            "strain": ("cell", None, "split"), "stress": ("cell", None, "split"), "von_mises_stress": ("cell", None, None),
            **{n: ("set", None if n in ("contact_node_ids", "contact_pair_index") else stepped, None) for n in _SETS},
            "prescribed_node_ids": ("set", None, None), "prescribed_components": ("set", None, None)}


EXPORT = {t: _export_table for t in TYPES}


def result_index(record, k) -> int:
    """The result's step index of the record's kept step ``k`` (its path point's number, counted from 1)."""
    return int(record["path"]["points"][k]["index"]) - 1


def digests(result) -> dict:
    """{name: SHA-256} of every field array of the run (C order, native dtype)."""
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.fields.items())}


def chains(edges, nodes, xy) -> list[list[int]]:
    """The slave surface's chains, each a list of positions in ``nodes`` (the kind's sorted slave nodes) in surface
    order: walked along the slave's boundary edges, from the chain end of least (x, y); a closed loop from its node of
    least (x, y). The chains in the order of their first node's (x, y)."""
    where = {int(v): i for i, v in enumerate(nodes)}
    near: dict[int, list[int]] = {int(v): [] for v in nodes}
    for a, b in np.asarray(edges, dtype=int).reshape(-1, 2):
        near[int(a)].append(int(b))
        near[int(b)].append(int(a))
    key = (lambda v: (float(xy[v, 0]), float(xy[v, 1]), v))
    left, out = set(near), []
    while left:
        ends = [v for v in left if len(near[v]) == 1]
        start = min(ends or left, key=key)
        chain, previous, v = [start], None, start
        left.discard(start)
        while True:
            step = [w for w in near[v] if w != previous and w in left]
            if not step:
                break
            previous, v = v, step[0]
            chain.append(v)
            left.discard(v)
        out.append(chain)
    out.sort(key=lambda c: key(c[0]))
    return [[where[v] for v in c] for c in out]


def _value(v):
    return None if v is None else v["value"]


def _vector(v):
    return None if v is None else [float(x) for x in v["values"]]


def _rows(step, entry, friction, reactions):
    rows = []
    for pair, block in step["contact"].items():
        f = _vector(block["force_per_depth"])
        row = {"name": pair, "role": "contact pair", "fx": f[0], "fy": f[1], "width": _value(block["contact_width"]),
               "pressure": _value(block["maximum_contact_pressure"]), "active": block["active_nodes"],
               "unpaired": block["unpaired_slave_nodes"]}
        if friction:
            row["stick"], row["slip"] = block["stick_nodes"], block["slip_nodes"]
        rows.append(row)
    for tag, (fx, fy) in reactions.items():
        rows.append({"name": tag, "role": "prescribed displacement", "fx": fx, "fy": fy})
    return rows


def _values(s, step, mesh_text):
    rows = [["Route", s["route"], None], ["Sliding", s["sliding"], None]]
    for pair, c in s["contact"].items():
        if "friction_coefficient" in c:
            rows.append([f"Friction coefficient of {pair}", c["friction_coefficient"]["value"], None])
    if "multipliers" in s:
        rows.append(["Multipliers", s["multipliers"], None])
    rows += [["Largest displacement", s["maximum_displacement"]["value"], "m"],
             ["Node of the largest displacement", s["maximum_displacement_node"], None],
             ["Complementarity residual", s["complementarity_residual"], None], ["Mesh", mesh_text, None]]
    if step is not None and "geometry_iterations" in step:
        rows += [["Geometry iterations at this step", step["geometry_iterations"], None],
                 ["Geometry change at this step", step["geometry_change"], None]]
    return rows


def record(result) -> dict:
    a = result.fields
    s = result.summary()
    name, entry = next(iter(result.doc.si["physics"].items()))
    mesh_ = result.mesh
    x = np.asarray(a["node_coordinates"], dtype=np.float64)
    tris = np.asarray(a["triangles"], dtype=np.int64)
    n = len(x)
    path_format = "load_factor" in a
    count = len(a["load_factor"]) if path_format else 1
    kept = kept_instants(count)
    friction = "tangential_traction" in a

    def per_step(key):
        v = np.asarray(a[key])
        return v if path_format else v[None, ...]

    u = per_step("displacement").astype(np.float64)
    norm = np.hypot(u[..., 0], u[..., 1])
    fields, steps_fields = [], {}
    for key, title, data in (("displacement_magnitude", "|u|", norm), ("displacement_x", "u_x", u[..., 0]),
                             ("displacement_y", "u_y", u[..., 1])):
        if not np.isfinite(data).all():
            raise ValueError(f"{key} has a value that is not finite")
        fields.append({"name": key, "title": title, "unit": "m", "where": "nodes", "values": b64(data[-1], "f4"),
                       "scale": float(np.abs(data).max()) if data.size else 0.0})
        if path_format:
            steps_fields[key] = [b64(data[k], "f4") for k in kept]
    stress = np.asarray(a["stress"], dtype=np.float64)
    for key, title, data in (("von_mises_stress", "σ_vM", np.asarray(a["von_mises_stress"], dtype=np.float64)),
                             ("stress_xx", "σxx", stress[:, 0]), ("stress_yy", "σyy", stress[:, 1]),
                             ("stress_xy", "σxy", stress[:, 2])):
        fields.append({"name": key, "title": title, "unit": "Pa", "where": "triangles", "values": b64(data, "f4"),
                       "scale": float(np.abs(data).max()) if data.size else 0.0,
                       **({"last_step_only": True} if path_format else {})})
    # the contact block: each pair's nodes in surface order (S11, S12)
    ids, owner = np.asarray(a["contact_node_ids"], dtype=np.int64), np.asarray(a["contact_pair_index"], dtype=np.int64)
    columns = {"pressure": ("contact_pressure", "f8"), "gap": ("gap", "f8"), "state": ("contact_state", "u1"),
               "paired": ("contact_paired", "u1"), **({"tangential": ("tangential_traction", "f8")} if friction else {})}
    stacked = {k: per_step(src) for k, (src, _dtype) in columns.items()}
    pairs, steps_contact = [], [[] for _ in kept]
    for i, (pair, c) in enumerate(entry["contact"].items()):
        at = np.flatnonzero(owner == i)
        chained = chains(mesh_.boundary_edges[c["slave"]], ids[at], x)
        order = at[np.concatenate([np.asarray(ch, dtype=np.int64) for ch in chained])]

        def values(k, order=order):
            return {key: b64(stacked[key][k][order], dtype) for key, (_src, dtype) in columns.items()}

        pairs.append({"name": pair, "friction": friction, "nodes": b64(ids[order], "u4"),
                      "chains": [len(ch) for ch in chained], "values": values(count - 1)})
        for j, k in enumerate(kept):
            steps_contact[j].append(values(k))
    # the boundary rows: the contact pairs (the summary's) and each prescribed boundary's reaction
    reaction = per_step("reaction_force_per_depth").astype(np.float64)

    def reactions(k):
        out = {}
        for tag in entry["prescribed_displacement"]:
            on = np.unique(np.asarray(mesh_.boundary[tag], dtype=np.int64))
            fx, fy = reaction[k][on].sum(axis=0)
            out[tag] = (float(fx), float(fy))
        return out

    col = [{"key": "role", "title": "kind", "unit": ""},
           {"key": "fx", "title": "force per depth, x", "unit": "N/m"},
           {"key": "fy", "title": "force per depth, y", "unit": "N/m"},
           {"key": "width", "title": "contact width", "unit": "m"},
           {"key": "pressure", "title": "largest contact pressure", "unit": "Pa"},
           {"key": "active", "title": "active nodes", "unit": ""}]
    if friction:
        col += [{"key": "stick", "title": "stick nodes", "unit": ""}, {"key": "slip", "title": "slip nodes", "unit": ""}]
    col.append({"key": "unpaired", "title": "unpaired slave nodes", "unit": ""})
    warned = {}
    for w in s.get("warnings") or []:
        pair = (w.get("path") or "").rsplit(".", 1)[-1]
        warned.setdefault(pair, []).append({"code": w["code"], "message": w["message"]})
    mesh_text = f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles" + (
        f", minimum angle {np.degrees(s['mesh']['minimum_triangle_angle']['value']):.4g}°"
        if "minimum_triangle_angle" in s["mesh"] else "")

    def rows_at(k):
        out = _rows(s["steps"][k], entry, friction, reactions(k))
        for r in out:
            if r["role"] == "contact pair" and r["name"] in warned:
                r["warnings"] = warned[r["name"]]
        return out

    b = s["balance"]
    balance = {"what": "force", "unit": "N/m", "applied": _vector(b["applied_force_per_depth"]),
               "reaction": _vector(b["reaction_force_per_depth"]), "imbalance": _vector(b["force_imbalance_per_depth"])}
    warnings = [{"code": w["code"], "path": w.get("path") or None, "message": w["message"]} for w in s.get("warnings") or []]
    warnings += [{"code": d["code"], "path": d.get("path") or None, "message": d["message"]}
                 for d in s.get("diagnostics") or [] if d.get("severity") in ("warning", "info")]
    # the kind's warnings are registered diagnostics as well: one row per warning, not one per list
    warnings = list({(w["code"], w["path"], w["message"]): w for w in warnings}.values())
    out = {"mesh": {"nodes": b64(x, "f8"), "node_count": int(n), "triangles": b64(tris, "u4"),
                    "triangle_count": int(len(tris)),
                    "boundary": {t: b64(np.asarray(e, dtype=int).reshape(-1, 2), "u4")
                                 for t, e in sorted(mesh_.boundary_edges.items())},
                    "coordinates": ["x", "y"], "axisymmetric": False},
           "fields": fields, "default_field": "displacement_magnitude", "vector": None,
           "deformation": {"title": "u", "unit": "m", "values": b64(u[-1].reshape(-1), "f4")},
           "contact": {"units": {"pressure": "Pa", "gap": "m"}, "pairs": pairs},
           "values": _values(s, s["steps"][-1], mesh_text),
           "boundary": {"columns": col, "rows": rows_at(count - 1), "depth": None, "note": FORCE_NOTE},
           "balance": balance, "history": None, "warnings": warnings}
    if not path_format:
        return out
    points = []
    for k in kept:
        st = s["steps"][k]
        points.append({"index": k + 1, "load_factor": st["load_factor"]["value"],
                       "translations": {q: _vector(t) for q, t in st["translation"].items()}})
    out.update({"path": {"points": points, "of": count,
                         **({"note": f"fields kept at {len(kept)} of {count} steps"} if len(kept) < count else {})},
                "steps": {"fields": steps_fields, "deformation": [b64(u[k].reshape(-1), "f4") for k in kept],
                          "contact": steps_contact, "boundary_rows": [rows_at(k) for k in kept],
                          "values": [_values(s, s["steps"][k], mesh_text) for k in kept],
                          "balance": [balance if k == count - 1 else None for k in kept]}})
    return out
