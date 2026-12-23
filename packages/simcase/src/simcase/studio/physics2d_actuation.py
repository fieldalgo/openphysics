# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's electrostatic actuation adapter (``physics2d_runs.ADAPTERS['actuation2d']``):
``em.electrostatic_actuation2d``, with its natural frequencies.

- ``actuation``: the summary's ``stability`` and ``voltages`` and its ``vibration`` (or None), unchanged. The page puts
  the usable limit first and shows a missing number as a dash with its status.
- ``curve``: the voltage over the travel, a solid line where the solid is stable, with the usable limit, the voltage
  maximum and the requested voltages marked.
- Fields: per voltage that has a state |u|, u_x and u_y, and with ``mode_count`` the same of every mode; only the solid is
  painted. In the gap the displacement is the motion of the mesh, not a physical one: the record holds NaN there.
"""
from __future__ import annotations

import numpy as np

import simcase
from simcase import DocumentError
from simcase.em_axisymmetric import entry
from simcase.em_axisymmetric import mesh as region_mesh
from simcase.em_electrostatic_actuation2d import TYPE, VOLTAGE, voltages

from . import physics2d_solids as solids
from .physics2d_runs import RECORD_BYTES, b64

ID = "actuation2d"
TITLE = "Electrostatic actuation"
TYPES = (TYPE,)
#: a run that only looks for the limit takes under 5 minutes at this size (docs/packages/simcase/workspace.md)
MAX_TRIANGLES = 5_000
#: the share of a record's bytes its fields may take; the rest is the mesh, the curve and the tables
FIELD_SHARE = 0.85
read = solids.read
digests = solids.digests
PARTS = (("magnitude", "|u|"), ("x", "u_x"), ("y", "u_y"))


def mesh(document):
    """The mesh the run solves on; a document whose fields would not fit in a record is refused before the solve."""
    meshed = region_mesh(document)
    _name, p, path = entry(document)
    states, modes = len(voltages(p)), p.get("mode_count") or 0
    count, nodes = states * len(PARTS) * (1 + modes), len(meshed[0].nodes)
    size = count * nodes * 4 * 4 / 3               # float32 as base64
    if size > FIELD_SHARE * RECORD_BYTES:
        at = f"{path}.mode_count" if modes else f"{path}.{VOLTAGE}"
        raise DocumentError(f"{at}: {states} voltages with {modes} modes each on {nodes} mesh nodes give {count} fields, "
                            f"more than a Studio record of {RECORD_BYTES} bytes holds; ask for fewer voltages or modes, or run "
                            "the document with simcase", code="E-DOMAIN", path=at)
    return meshed


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def solve(document, meshed):
    return simcase.run(document, verbose=False)


def check_extra(document) -> dict:
    return solids.estimated_triangles(document)


def _edges(tris) -> np.ndarray:
    return np.sort(np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1)


def _mesh(result, solid) -> dict:
    """The record's mesh with its outline, the surface between solid and gap, and the triangles of the solid."""
    out = solids.mesh_record(result)
    tris = np.asarray(result.mesh.triangles)
    mine, other = ({tuple(e) for e in _edges(tris[s]).tolist()} for s in (solid, ~solid))
    out["boundary"]["electrode surface"] = b64(np.array(sorted(mine & other), dtype=int).reshape(-1, 2), "u4")
    out["parts"] = {"solid": b64(np.flatnonzero(solid), "u4")}
    return out


def _vector_fields(vector, inside, group, name, title, unit, note) -> list:
    """|v|, v_x and v_y of an (N, 2) nodal vector in the solid."""
    scale = float(np.max(np.linalg.norm(vector[inside], axis=1)))
    out = []
    for part, sign in PARTS:
        v = np.linalg.norm(vector, axis=1) if part == "magnitude" else vector[:, "xy".index(part)]
        out.append({"name": f"{name}_{part}@{group}", "quantity": f"{name}_{part}", "group": group, "part": "solid",
                    "title": title.format(sign), "unit": unit, "where": "nodes", "scale": scale, "note": note,
                    "values": b64(np.where(inside, v, np.nan), "f4")})
    return out


def _fields(result, arrays, inside) -> tuple:
    """(fields, groups, the default field): one group per requested voltage, the regions in none."""
    fields, groups, default = [], [], "region"
    rows = result.voltage_rows()
    for k, row in enumerate(rows):
        frequency, m = (None, None) if result.modes is None else result.frequency_row(row)
        groups.append({"title": f"{row['volts']:.6g} V", "available": row["index"] is not None,
                       "status": row["status"] if frequency is None or row["index"] is None or m is not None else frequency})
        if row["index"] is None:
            continue
        default = f"displacement_magnitude@{k}"
        fields += _vector_fields(result.displacement(row["index"]), inside, k, "displacement", "{}", "m",
                                 "Displacement of the solid, drawn on its original shape.")
        if m is None:
            continue
        for j, shape in enumerate(arrays["mode_shape"][m]):
            fields += _vector_fields(shape, inside, k, f"mode_{j + 1}", f"mode {j + 1}: {{}}", "(m/kg)^(1/2)",
                                     "A mode shape, scaled by the mass: its size and sign carry no meaning.")
    return fields, groups, default


def _curve(result) -> dict:
    c, limit = result.curve, result.usable_limit
    marks = []
    if result.curve.pull_in_index is not None:
        k = c.pull_in_index
        marks.append({"kind": "maximum", "x": float(c.travel[k]), "y": float(c.electric_potential[k])})
    if limit is not None:
        marks.append({"kind": "limit", "x": float(c.travel[c.stability_limit_index]), "y": float(limit)})
    for row in result.voltage_rows():
        i = row["index"]
        marks.append({"kind": "requested", "x": None if i is None else float(result.states.travel[i]), "y": row["volts"]})
    force = 0.0 - np.asarray(c.reaction_force_per_depth)
    return {"x": {"title": "travel", "unit": "", "values": np.asarray(c.travel).tolist()},
            "y": {"title": "voltage", "unit": "V", "values": np.asarray(c.electric_potential).tolist()},
            "solid": [bool(v) for v in c.stable],
            "columns": [{"title": "electric force x per depth", "unit": "N/m", "values": force[:, 0].tolist()},
                        {"title": "electric force y per depth", "unit": "N/m", "values": force[:, 1].tolist()},
                        {"title": "charge per depth", "unit": "C/m", "values": np.asarray(c.charge_per_depth).tolist()}],
            "marks": marks}


def record(result) -> dict:
    a, s = result.arrays(), result.summary()
    names = list(result.mesh.region_names)
    tris = np.asarray(result.mesh.triangles)
    solid = np.isin(np.asarray(result.mesh.regions), [i for i, n in enumerate(names) if s["regions"][n]["role"] == "solid"])
    inside = np.zeros(len(result.mesh.nodes), dtype=bool)
    inside[tris[solid]] = True
    fields, groups, default = _fields(result, a, inside)
    region = solids.region_field(result)
    region["labels"] = [f"{label}: {s['regions'][n]['role']}" for n, label in zip(names, region["labels"])]
    st = s["stability"]
    values = [["Mesh", f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles", None],
              ["Gap", s["gap"]["value"], "m"],
              ["Element layers in the gap", st["gap_element_layers"], None],
              ["Element layers in the solid", st["solid_element_layers"], None],
              ["Longest surface element over the gap", st["surface_element_edge_over_gap"], None],
              ["Limit of all motions of the mesh", st["limit_of_all_mesh_motions"]["electric_potential"]["value"], "V"],
              ["Surface elements near corners", st["surface_edges_near_corners"], None],
              ["Surface elements", st["surface_edge_count"], None],
              ["Travel at the end of the curve", st["curve_end"]["travel"], None],
              ["Voltage at the end of the curve", st["curve_end"]["electric_potential"]["value"], "V"]]
    return {"mesh": _mesh(result, solid), "fields": [*fields, region], "groups": groups, "default_field": default, "vector": None,
            "values": values, "boundary": None, "balance": None, "history": None, "curve": _curve(result),
            "actuation": {"stability": st, "voltages": s["voltages"], "vibration": s.get("vibration")}}
