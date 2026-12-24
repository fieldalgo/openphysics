# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's homogenization adapter (``physics2d_runs.ADAPTERS['homogenization2d']``):
``mechanics.homogenization2d`` and ``thermal.homogenization2d``.

- Fields: the regions of the full cell, then the microscopic fields of each unit case: the stress components for
  eps_xx = 1, eps_yy = 1 and gamma_xy = 1, or |heat flux| and the periodic temperature part for a gradient of 1 K/m
  along x and along y.
- ``tables``: the effective tensor, the summary's rows unchanged, with its component order.
"""
from __future__ import annotations

import numpy as np

import simcase

from . import physics2d_solids as solids
from .physics2d_child import b64

ID = "homogenization2d"
TITLE = "Effective properties of a periodic cell"
TYPES = ("mechanics.homogenization2d", "thermal.homogenization2d")
MAX_TRIANGLES = 40_000
read = solids.read
digests = solids.digests
CASES = {"xx": "ε_xx = 1", "yy": "ε_yy = 1", "xy": "γ_xy = 1"}


def mesh(document):
    return simcase.preview_mesh2d(document)


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def solve(document, meshed):
    return simcase.run(document, verbose=False)


def check_extra(document) -> dict:
    cell = next(iter(document.si["physics"].values()))["cell"]
    return solids.estimated_triangles(document, 4 if cell == "mirrored_quarter" else 1)


def record(result) -> dict:
    a, s = result.arrays(), result.summary()
    order = s["component_order"]
    fields = [solids.region_field(result)]
    if result.elastic:
        fields += [{"name": f"stress_{c}_for_{case}", "title": f"σ_{c} for {CASES[case]}", "unit": "Pa",
                    "where": "triangles", "values": b64(a["stress"][i, :, j], "f4")}
                   for i, case in enumerate(order) for j, c in enumerate(order)]
        key, title, unit = "elasticity_tensor", "Effective stiffness", "Pa"
        note = "Rows are stress components, columns strain components; the shear strain is γ_xy = 2 ε_xy."
        if s["plane"] == "strain":
            note += " Plane strain: ε_zz = 0."
        else:
            note += " Plane stress: σ_zz = 0."
    else:
        for i, axis in enumerate("xy"):
            fields += [{"name": f"heat_flux_for_{axis}", "title": f"|q| for 1 K/m along {axis}", "unit": "W/m^2",
                        "where": "triangles", "values": b64(np.linalg.norm(a["heat_flux"][i], axis=1), "f4")},
                       {"name": f"temperature_for_{axis}", "title": f"periodic part of T for 1 K/m along {axis}",
                        "unit": "K", "where": "nodes", "values": b64(a["temperature"][i], "f4")}]
        key, title, unit = "thermal_conductivity", "Effective conductivity", "W/(m K)"
        note = "The mean heat flux is minus this tensor times the mean temperature gradient."
    note += " An entry many orders of magnitude below the others is zero but for round-off or the mesh."
    table = {"title": title, "unit": unit, "columns": order, "note": note,
             "rows": [{"name": name, "values": row["values"]} for name, row in zip(order, s[key])]}
    size = s["cell_size"]["values"]
    values = [["Mesh of the full cell", f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles", None],
              ["Cell width", size[0], "m"], ["Cell height", size[1], "m"]]
    values += [[f"Area share of {name}", region["fraction"], None] for name, region in s["regions"].items()]
    sides = s.get("cell_sides", {"material_change_share": {}})
    values += [[f"Share of the sides normal to {axis} where the repeated cell changes material", share, None]
               for axis, share in sides["material_change_share"].items() if share > 0]
    values.append(["Largest |C − Cᵀ| over the largest |C|", s["relative_asymmetry"], None])
    return {"mesh": solids.mesh_record(result), "fields": fields, "default_field": "region", "vector": None,
            "tables": [table], "values": values, "boundary": None, "balance": None, "history": None}
