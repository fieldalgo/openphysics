# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's semiconductor adapter (``physics2d_runs.ADAPTERS['semiconductor2d']``):
``semiconductor.steady2d`` (steady drift–diffusion, Boltzmann statistics, a bias sweep) through the public simcase
API (``Document``, ``semiconductor2d_mesh``, ``solve_semiconductor2d``), the same tensor grid and sweep as
``simcase.run``.

The record's axis is the **sweep** (the shell's ``sweep`` in place of ``time``): point 0 is the equilibrium (every
contact at 0 V), point k the k-th bias point. Per point, at the grid's nodes:

- the electric potential ψ (V);
- the electron and hole densities n and p (m^-3), on a **log colour scale** with a floor of ``DENSITY_FLOOR``;
- the electron and hole quasi-Fermi potentials (V) and the net recombination rate R (m^-3 s^-1, generation
  negative).

The engine has no carriers in an insulator (its arrays hold NaN there), so those fields are **masked** at the
insulator nodes (``masks.insulator``; the array holds 0 there and the page draws grey). ψ has a value everywhere.

Per contact at the shown point, from the summary only (no current is computed here):
- its type, boundary and voltage;
- the inward current and its electron and hole parts;
- the rounding bound, and whether the current is under it (the summary's ``below_rounding``; the page then shows
  "below rounding", not the number).

A warning of the summary whose path names a contact is carried on that contact's row; the others are the record's
warnings. The balance at each point is the current imbalance against its bound. The history is the current–voltage
curve of every contact (x the swept contact's voltage, or the point number when several contacts sweep).

``bound`` refuses, after meshing and before the solve:
- a grid of more than ``MAX_NODES`` nodes;
- a sweep of more than ``MAX_NODE_STEPS`` node-steps (nodes × the continuation steps the engine takes at its bias
  step, counted from the equilibrium);
- a record that would exceed the shell's size.

A sweep that stops (``E-SOLVE-STOPPED``) is refused in the kind's words. The refusal also carries ``stopped``: the
point that failed and its voltages, the last point that converged and its voltages (from the point the kind's refusal
names), the contact that moved most and whether it is a gate.
"""
from __future__ import annotations

import hashlib
import json
import math
import re

import numpy as np

import simcase
from simcase import Document, DocumentError

from .physics2d_porous import kept_instants
from .physics2d_runs import b64

ID = "semiconductor2d"
TITLE = "Semiconductor (drift–diffusion)"
TYPES = ("semiconductor.steady2d",)
#: the shell's triangle bound: above the kind's own 50,000-node limit (about 100,000 triangles); the node and
#: node-step bounds below are the ones that bind
MAX_TRIANGLES = 110_000
#: Studio's bounds (provisional until measured on the quasi-Fermi solver; one thread, this machine): the pn diode at
#: 17,190 nodes and 33 steps (567,270 node-steps) took 98.4 s, at 8,421 nodes (277,893) 33.1 s; the MOS capacitor at
#: 5,661 nodes and 47 steps (266,067) 46.6 s
MAX_NODES = 20_000
MAX_NODE_STEPS = 400_000
#: the colour floor of the carrier densities (m^-3): 1e-6 cm^-3, below every density of the shipped examples
DENSITY_FLOOR = 1.0
#: seconds per continuation step, SECONDS_FACTOR * nodes**SECONDS_POWER (one thread; fitted on the pn diode at 2,211
#: to 17,190 nodes, then scaled by 1.35 on 2026-12-23 to the diode at 4,000 and 16,000 triangles, 8.7 and 43 s, and
#: the MOS capacitor, 51 s), an estimate only
SECONDS_FACTOR, SECONDS_POWER = 1.35 * 0.194 / 2211 ** 1.33, 1.33
INSULATOR_NOTE = "insulator: no carriers"
BELOW_MARK = "under the rounding bound: rounding noise, not leakage"
#: bytes of one point of the record before base64: six float32 fields per node; of the mesh once: float64
#: coordinates, uint32 triangles and one mask byte per node; the value rows, the balance and one row per contact per
#: point as JSON
BYTES_PER_NODE_POINT, MESH_BYTES_PER_NODE, MESH_BYTES_PER_TRIANGLE = 24, 17, 12
JSON_BYTES_PER_POINT, JSON_BYTES_PER_CONTACT = 900, 450
RECORD_MARGIN = 1.02
_POINT = re.compile(r"bias point (\d+) of (\d+)")

FIELDS = (("electric_potential", "ψ", "V", None),
          ("electron_concentration", "n", "m^-3", "log"),
          ("hole_concentration", "p", "m^-3", "log"),
          ("electron_quasi_fermi_potential", "φn", "V", None),
          ("hole_quasi_fermi_potential", "φp", "V", None),
          ("recombination_rate", "R", "m^-3 s^-1", None))
#: the fields without a value in an insulator
MASKED = frozenset(k for k, *_ in FIELDS) - {"electric_potential"}


def read(doc: dict) -> Document:
    d = Document.from_dict(doc)
    d.validate()
    return d


def mesh(document):
    return simcase.semiconductor2d_mesh(document)


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def _entry(document):
    (name, entry), = document.si["physics"].items()
    return name, entry


def voltage_table(document) -> dict:
    """{contact: [voltage at bias point 1..M]} in V (a single voltage is held at every point)."""
    _name, e = _entry(document)
    lists = {c: (list(v["voltage"]) if isinstance(v["voltage"], (list, tuple)) else None) for c, v in e["contacts"].items()}
    points = max([len(v) for v in lists.values() if v is not None] + [1])
    return {c: ([float(x) for x in v] if v is not None else [float(e["contacts"][c]["voltage"])] * points)
            for c, v in lists.items()}


def continuation_steps(document) -> int:
    """1 + the sum over the bias points of ceil(max over contacts |ΔV| / bias step), from the equilibrium (0 V)."""
    _name, e = _entry(document)
    step = float(e.get("bias_step", 0.05))
    table = voltage_table(document)
    points = len(next(iter(table.values())))
    total, last = 1, {c: 0.0 for c in table}
    for k in range(points):
        change = max(abs(table[c][k] - last[c]) for c in table)
        total += math.ceil(change / step - 1e-12) if change > 0 else 0
        last = {c: table[c][k] for c in table}
    return total


def record_bytes(nodes, triangles_, points, contacts, warnings=0) -> int:
    """The estimated size of a record: its arrays with base64 (4/3), its rows per point and ``warnings`` bytes of
    warnings, with a margin."""
    raw = BYTES_PER_NODE_POINT * nodes * (points + 1) + MESH_BYTES_PER_NODE * nodes + MESH_BYTES_PER_TRIANGLE * triangles_
    rows = (JSON_BYTES_PER_POINT + JSON_BYTES_PER_CONTACT * contacts) * points
    return int((raw * 4 / 3 + rows + warnings) * RECORD_MARGIN)


def warning_bytes(document) -> int:
    """The JSON bytes of a validated document's warnings, which the record carries with their messages (a warning
    the solve adds is not known before it)."""
    return sum(len(json.dumps({"code": d.code, "path": d.path, "message": d.message}, separators=(",", ":"))) + 1
               for d in document.diagnostics if d.severity == "warning")


def _ends(words) -> str:
    return (f"{words}; the document still runs in full from Python and the command line")


def bound(document, meshed):
    """The grid's nodes, the sweep's node-steps and the record's size, refused before the solve."""
    from .physics2d_runs import RECORD_BYTES
    name, _e = _entry(document)
    nodes = int(len(meshed[0].nodes))
    if nodes > MAX_NODES:
        return {"detail": _ends(f"the grid has {nodes} nodes; Studio's 2D page solves at most {MAX_NODES} (a larger "
                                "mesh.element_size or region element_size)"),
                "code": "E-MESH-COUNT", "path": "mesh.element_size"}
    steps = continuation_steps(document)
    if nodes * steps > MAX_NODE_STEPS:
        return {"detail": _ends(f"the sweep takes about {steps} continuation steps on {nodes} nodes ({nodes * steps} "
                                f"node-steps); Studio's 2D page solves at most {MAX_NODE_STEPS} (fewer bias points, a "
                                "larger bias step, or a coarser element_size)"),
                "code": "E-MESH-COUNT", "path": f"physics.{name}.contacts"}
    points = 1 + len(next(iter(voltage_table(document).values())))
    kept = len(kept_instants(points))
    size = record_bytes(nodes, len(meshed[0].triangles), kept, len(voltage_table(document)),
                        warning_bytes(document))
    if size > RECORD_BYTES:
        return {"detail": _ends(f"the record of {kept} points on {nodes} nodes would hold about {size / 1e6:.3g} MB; "
                                f"Studio keeps at most {RECORD_BYTES / 1e6:.3g} MB (fewer bias points or a coarser "
                                "element_size)"),
                "code": "E-MESH-COUNT", "path": f"physics.{name}.contacts"}
    return None


def stopped(document, message) -> dict | None:
    """The point the kind's refusal names (``bias point k of M``), its voltages and the last converged point's."""
    found = _POINT.search(message)
    if found is None:
        return None
    _name, e = _entry(document)
    k, points = int(found.group(1)), int(found.group(2))
    table = voltage_table(document)
    failed = {c: v[k - 1] for c, v in table.items()}
    last = {c: (v[k - 2] if k >= 2 else 0.0) for c, v in table.items()}
    moved = max(table, key=lambda c: abs(failed[c] - last[c]))
    return {"failed_index": k, "last_index": k - 1, "points": points, "failed": failed, "last": last,
            "contact": moved, "gate": e["contacts"][moved]["type"] == "gate"}


def solve(document, meshed):
    try:
        return simcase.solve_semiconductor2d(document, meshed)
    except DocumentError as exc:
        if getattr(exc, "code", None) == "E-SOLVE-STOPPED":
            st = stopped(document, str(exc))
            if st is not None:
                exc.studio = {"stopped": st}
        raise


def check_extra(document) -> dict:
    """The grid's triangles and an estimated solve time (estimates, not refusals)."""
    try:
        m, _g = simcase.semiconductor2d_mesh(document)
    except DocumentError:
        return {}
    nodes, steps = len(m.nodes), continuation_steps(document)
    return {"estimated_triangles": int(len(m.triangles)),
            "estimated_seconds": SECONDS_FACTOR * nodes ** SECONDS_POWER * steps,
            "nodes": int(nodes), "node_steps": int(nodes * steps)}


def digests(result) -> dict:
    """{name: SHA-256} of every array of ``result.arrays()`` (C order, native dtype)."""
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.arrays().items())}


#: the field export's table (``physics2d_export``): the fields per bias point, the semiconductor mask static
EXPORT = {"semiconductor.steady2d": {
    "node_coordinates": ("points", None, None), "triangles": ("cells", None, None),
    "triangle_regions": ("region", None, None), "semiconductor_nodes": ("point", None, None),
    **{k: ("point", "points", None) for k in ("electric_potential", "electron_concentration", "hole_concentration",
                                              "electron_quasi_fermi_potential", "hole_quasi_fermi_potential",
                                              "recombination_rate")}}}


def export_axis(summary, arrays) -> dict:
    """The field export's axis: the bias point (0 the equilibrium), with each contact's voltage at the point."""
    points = int(summary["points"])
    contacts = summary["contacts"]
    return {"name": "point", "unit": None, "values": np.arange(points, dtype=np.float64), "integer": True,
            "at": {k: {"voltages": {c: e["voltage"]["values"][k] for c, e in contacts.items()}, "voltage_unit": next(iter(contacts.values()))["voltage"].get("unit", "V")}
                   for k in range(points)}}


COLUMNS = ({"key": "type", "title": "type", "unit": ""},
           {"key": "boundary", "title": "boundary", "unit": ""},
           {"key": "voltage", "title": "voltage", "unit": "V"},
           {"key": "current", "title": "inward current", "below": "below_rounding", "scale": "rounding_bound"},
           {"key": "electron_current", "title": "electron part"},
           {"key": "hole_current", "title": "hole part"},
           {"key": "rounding_bound", "title": "rounding bound"},
           {"key": "under", "title": "under the rounding bound", "unit": ""})


def _contact_warnings(s, name):
    """{contact: [{code, message}]} of the summary's warnings whose path names a contact, and the others."""
    rows, others = {}, []
    prefix = f"physics.{name}.contacts."
    for d in s.get("diagnostics") or []:
        if d.get("severity") != "warning":
            continue
        path = d.get("path") or ""
        contact = path[len(prefix):].split(".")[0] if path.startswith(prefix) else None
        if contact in s["contacts"]:
            rows.setdefault(contact, []).append({"code": d["code"], "message": d["message"]})
        else:
            others.append({"code": d["code"], "path": path or None, "message": d["message"]})
    return rows, others


#: Boltzmann constant over the elementary charge (V/K)
K_OVER_Q = 1.380649e-23 / 1.602176634e-19


def scale_floors(s) -> dict:
    """The least scale of a field whose own values may be round-off: the thermal voltage kT/q for the quasi-Fermi
    potentials, n_i / (tau_n + tau_p) of the semiconductors for the recombination rate. A field's scale is the larger
    of this and its largest |value|, so a field at equilibrium (zero in theory) is drawn flat, as round-off."""
    inputs = s.get("resolved_inputs", {})            # flat: "physics.<name>.temperature", "materials.<m>.<key>"
    value = lambda k: float(inputs[k]["value"])
    temperature = next((value(k) for k in inputs if k.startswith("physics.") and k.endswith(".temperature")), 300.0)
    thermal = K_OVER_Q * temperature
    materials = {k.split(".")[1] for k in inputs if k.startswith("materials.")}
    rates = [value(f"materials.{m}.intrinsic_carrier_concentration")
             / (value(f"materials.{m}.electron_lifetime") + value(f"materials.{m}.hole_lifetime"))
             for m in sorted(materials)
             if all(f"materials.{m}.{k}" in inputs
                    for k in ("intrinsic_carrier_concentration", "electron_lifetime", "hole_lifetime"))]
    out = {"electron_quasi_fermi_potential": thermal, "hole_quasi_fermi_potential": thermal}
    if rates:
        out["recombination_rate"] = max(rates)
    return out


def record(result) -> dict:
    a = result.arrays()
    s = result.summary()
    name = s["physics_name"]
    per = "_per_depth" if f"current_imbalance_per_depth" in s else ""
    contacts = s["contacts"]
    unit = next(iter(contacts.values()))[f"inward_current{per}"]["unit"]
    points = int(s["points"])
    kept = kept_instants(points)
    x = np.asarray(a["node_coordinates"], dtype=np.float64)
    tris = np.asarray(a["triangles"], dtype=np.int64)
    semi = np.asarray(a["semiconductor_nodes"], dtype=bool)
    insulator = ~semi
    masks = {"insulator": {"nodes": b64(insulator.astype(np.uint8), "u1"), "note": INSULATOR_NOTE}} if insulator.any() else {}
    fields, steps_fields = [], {}
    floors = scale_floors(s)
    for key, title, funit, colour in FIELDS:
        data = np.array(a[key], dtype=np.float64)                  # (points, nodes)
        masked = key in MASKED and insulator.any()
        if masked:
            data[:, insulator] = 0.0
        if not np.isfinite(data).all():
            raise ValueError(f"{key} has a value that is not finite at a semiconductor node")
        largest = float(np.abs(data).max()) if data.size else 0.0
        spec = {"name": key, "title": title, "unit": funit, "where": "nodes", "values": b64(data[-1], "f4"),
                "scale": max(largest, floors.get(key, 0.0))}
        if colour == "log":
            spec.update({"colour": "log", "floor": DENSITY_FLOOR})
        if masked:
            spec["mask"] = "insulator"
        fields.append(spec)
        steps_fields[key] = [b64(data[k], "f4") for k in kept]
    row_warnings, warnings = _contact_warnings(s, name)

    def rows_at(k):
        out = []
        for c, e in contacts.items():
            below = bool(e["below_rounding"][k])
            row = {"name": c, "type": e["type"], "boundary": e["boundary"], "voltage": e["voltage"]["values"][k],
                   "current": e[f"inward_current{per}"]["values"][k],
                   "electron_current": e[f"inward_electron_current{per}"]["values"][k],
                   "hole_current": e[f"inward_hole_current{per}"]["values"][k],
                   "rounding_bound": e["rounding_bound"]["values"][k], "below_rounding": below,
                   "under": "yes" if below else "no"}
            if c in row_warnings:
                row["warnings"] = row_warnings[c]
            out.append(row)
        return out

    imbalance, ibound = s[f"current_imbalance{per}"], s["current_imbalance_bound"]

    def values_at(k):
        return [["Engine", f"{s['physics_type']} (drift–diffusion, {s['statistics']})", None],
                ["Mesh", f"tensor grid {s['mesh']['grid'][0]} x {s['mesh']['grid'][1]} cells, {s['mesh']['nodes']} "
                         f"nodes, {s['mesh']['triangles']} triangles", None],
                ["Points", f"the equilibrium and {points - 1} bias point(s)", None],
                ["Newton iterations at this point", s["iterations"][k], None],
                ["Electric potential maximum (every point)", s["maximum_electric_potential"]["value"], "V"],
                ["Electric potential minimum (every point)", s["minimum_electric_potential"]["value"], "V"],
                ["Currents", "per metre of depth" if per else "through the device's depth", None]]

    def balance_at(k):
        return {"what": "current", "imbalance": imbalance["values"][k], "bound": ibound["values"][k], "unit": unit}

    table = {c: [e["voltage"]["values"][k] for k in range(points)] for c, e in contacts.items()}
    swept = [c for c, v in table.items() if len(set(v)) > 1]
    if len(swept) == 1:
        xaxis = {"values": table[swept[0]], "unit": "V", "label": f"{swept[0]} voltage"}
    else:
        xaxis = {"values": list(range(points)), "unit": "", "label": "point"}
    history = {"form": "iv", "title": "Inward current of each contact", "unit": unit, "x": xaxis,
               "series": [{"name": c, "values": list(e[f"inward_current{per}"]["values"]),
                           "rounding": list(e["rounding_bound"]["values"]), "below": list(e["below_rounding"])}
                          for c, e in contacts.items()]}
    sweep = {"points": [{"index": k, "label": "equilibrium" if k == 0 else f"bias point {k}",
                         "voltages": {c: table[c][k] for c in contacts}} for k in kept], "of": points}
    if len(kept) < points:
        sweep["note"] = (f"fields kept at {len(kept)} of {points} points (evenly spaced); the currents and the values "
                         "have every point")
    columns = [dict(c, unit=c.get("unit", unit)) for c in COLUMNS]
    rows = [rows_at(k) for k in kept]
    values = [values_at(k) for k in kept]
    balances = [balance_at(k) for k in kept]
    return {"mesh": {"nodes": b64(x, "f8"), "node_count": int(len(x)), "triangles": b64(tris, "u4"),
                     "triangle_count": int(len(tris)),
                     "boundary": {t: b64(np.asarray(e, dtype=int).reshape(-1, 2), "u4")
                                  for t, e in sorted(result.mesh.boundary_edges.items())},
                     "coordinates": ["x", "y"], "axisymmetric": False},
            **({"masks": masks} if masks else {}),
            "fields": fields, "default_field": "electron_concentration",
            "vector": None,
            "values": values[-1],
            "boundary": {"columns": columns, "rows": rows[-1], "depth": None,
                         "note": (f"Inward currents in {unit}, at the shown point, from the run's summary; a current "
                                  "under its rounding bound is rounding noise, not leakage. Other boundaries are "
                                  "insulated.")},
            "balance": balances[-1],
            "warnings": warnings,
            "sweep": sweep,
            "steps": {"fields": steps_fields, "boundary_rows": rows, "values": values, "balance": balances},
            "history": history}
