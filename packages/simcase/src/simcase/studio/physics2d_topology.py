# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's topology adapter (``physics2d_runs.ADAPTERS['topology2d']``): ``mechanics.topology2d``.

- Fields: the filtered (physical) density and the design density per triangle, drawn from 0 to 1, and |u| of the final
  design at the nodes.
- ``history``: the compliance per metre of depth of the uniform start (step 0) and of every update.
- ``values``: the summary's numbers, unchanged. The optimality residual comes with the summary's sentence on it.
"""
from __future__ import annotations

import numpy as np

import simcase

from . import physics2d_solids as solids
from .physics2d_runs import b64

ID = "topology2d"
TITLE = "Topology optimization (minimum compliance)"
TYPES = ("mechanics.topology2d",)
MAX_TRIANGLES = 40_000
read = solids.read
digests = solids.digests
REASONS = {"converged": "the last update changed the design little (converged)",
           "iteration_limit": "update limit reached, the design was still changing (iteration_limit)"}


def mesh(document):
    from simcase.em_axisymmetric import mesh as region_mesh
    return region_mesh(document)


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def solve(document, meshed):
    return simcase.run(document, verbose=False)


def check_extra(document) -> dict:
    return solids.estimated_triangles(document)


def record(result) -> dict:
    a, s = result.arrays(), result.summary()
    density = {"unit": "", "where": "triangles", "range": [0, 1], "ramp": "density"}
    fields = [{"name": "filtered_density", "title": "density", **density, "values": b64(a["filtered_density"], "f4"),
               "note": "The filtered density, which the stiffness uses: 1 is solid, 0 is empty."},
              {"name": "design_density", "title": "design density", **density, "values": b64(a["design_density"], "f4"),
               "note": "The design variables before the filter."},
              {"name": "displacement_magnitude", "title": "|u|", "unit": "m", "where": "nodes",
               "values": b64(np.linalg.norm(a["displacement"], axis=1), "f4"),
               "note": "The final design under its loads. Empty regions keep a very small stiffness and move with it."}]
    residual = s["optimality_residual"]
    last = s["last_relative_update"]
    values = [["Mesh", f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles", None],
              ["Stopped", REASONS[s['reason']], None],
              ["Updates", s["iteration_count"], None],
              ["Compliance per depth, start", s["initial_compliance_per_depth"]["value"], "J/m"],
              ["Compliance per depth, final", s["compliance_per_depth"]["value"], "J/m"]]
    if "compliance" in s:
        values += [["Compliance, start", s["initial_compliance"]["value"], "J"],
                   ["Compliance, final", s["compliance"]["value"], "J"]]
    values += [["Volume fraction, final", s["final_volume_fraction"], None],
               ["Largest design change of the last update", last, None],
               ["Optimality residual, final", residual["value"], None],
               ["Largest displacement", s["maximum_displacement"]["value"], "m"]]
    return solids.finish(
        {"mesh": solids.mesh_record(result), "fields": fields, "default_field": "filtered_density", "vector": None,
         "values": values, "values_note": f"Optimality residual: {residual['meaning']}", "boundary": None, "balance": None,
         "history": {"title": "Compliance per depth (J/m)", "values": a["compliance_per_depth"].tolist(), "log": False,
                     "start": 0}}, result)
