# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The steady cases of the two-mesh head registration: the development cases S1-S7 (which fixed the limit) and the
held-out cases H1-H6, as documents, and their references (the error of the head against a run refined three times).
test_richards2d_two_mesh_head.py runs the documents' resolution check; test_richards2d_two_mesh_references.py (slow)
recomputes the references stored in richards2d_two_mesh_references.json.
"""
import copy
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from richards2d_recheck_cases import soil  # noqa: E402
from simcase import Document, richards2d, run  # noqa: E402

SILT = {"type": "van_genuchten_mualem", "residual_water_content": 0.034, "saturated_water_content": 0.46,
        "van_genuchten_alpha": "1.6 1/m", "van_genuchten_exponent": 1.37,
        "saturated_hydraulic_conductivity": "0.06 m/day"}


def solve(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def rect(name, model, length, cells, entry, width=0.05):
    return {"openphysics": "0.3", "name": name, "geometry": {"length_unit": "m", "depth": None,
            "domain": {"xmin": 0, "xmax": width, "ymin": 0, "ymax": length}}, "materials": {},
            "physics": {"col": {"type": "flow.richards2d", "soil_model": dict(model), "gravity_direction": [0, -1],
                                "iteration_limit": 400, "resolution_check": True, **entry}},
            "mesh": {"subdivision_count": [1, cells]}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def region(name, features, background, materials, size, entry, domain):
    return {"openphysics": "0.3", "name": name, "geometry": {"version": 1, "components": {"b": {
            "dimension": "2d", "length_unit": "m", "depth": None, "domain": domain,
            "background": {"material": background}, "features": features}}},
            "materials": {m: {"soil_model": dict(v)} for m, v in materials.items()},
            "physics": {"b": {"type": "flow.richards2d", "gravity_direction": [0, -1], "iteration_limit": 400,
                              "resolution_check": True, **entry}},
            "mesh": {"element_size": f"{size!r} m"}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def layered(name, upper, lower, thickness, size, flux, upper_model=None, lower_model=None):
    return region(name, [{"name": "upper", "type": "rect", "x": 0, "y": 1 - thickness, "w": 0.1, "h": thickness,
                          "material": "upper"}], "lower",
                  {"upper": upper_model or soil(upper), "lower": lower_model or soil(lower)}, size,
                  {"prescribed_pressure_head": {"bottom": "0 m"}, "inward_volumetric_flux": {"top": flux}},
                  {"xmin": 0, "xmax": 0.1, "ymin": 0, "ymax": 1})


def _table(name, n):
    return {"prescribed_pressure_head": {"bottom": "0 m"}, "inward_volumetric_flux": {"top": name}}


DEVELOPMENT = {
    "S1": ([5, 10, 20, 40], lambda n: rect("S1", SILT, 1.0, n, _table("-1 mm/day", n))),
    "S2": ([5, 10, 20, 40], lambda n: rect("S2", soil("loam"), 2.0, n, _table("1 mm/day", n))),
    "S3": ([5, 10, 20, 40], lambda n: rect("S3", SILT, 1.0, n, _table("-0.3 mm/day", n))),
    "S4": ([0.2, 0.1, 0.05], lambda s: layered("S4", "loam", "siltloam", 0.4, s, "-0.5 mm/day")),
    "S5": ([0.2, 0.1, 0.05], lambda s: layered("S5", "sand", "clayloam", 0.3, s, "2 mm/day")),
    "S6": ([5, 10, 20, 40], lambda n: rect("S6", soil("loam"), 1.0, n, {
        "free_drainage": ["bottom"], "inward_volumetric_flux": {"top": "0.05 m/day"},
        "initial_pressure_head": "-1 m"})),
    "S7": ([0.2, 0.1, 0.05], lambda s: region("S7", [], "loam", {"loam": soil("loam")}, s, {
        "prescribed_pressure_head": {"left": "0.8 m"}, "seepage_face": ["right"],
        "initial_water_table": ["0 m", "0.5 m"]}, {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1})),
}

HELD_OUT = {
    "H1": layered("H1", "siltloam", "loam", 0.5, 0.1, "-0.5 mm/day"),
    "H2": region("H2", [], "loam", {"loam": soil("loam")}, 0.1, {
        "water_level_elevation": {"left": "0.8 m", "right": "0.2 m"}, "initial_water_table": ["0 m", "0.5 m"]},
        {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1}),
    "H3": rect("H3", soil("loam"), 1.0, 10, {"prescribed_pressure_head": {"bottom": "0 m"}}),
    "H4": rect("H4", soil("clayloam"), 2.0, 10, _table("-0.2 mm/day", 10)),
    "H5": layered("H5", "sand", "loam", 0.3, 0.1, "1 mm/day"),
    "H6": region("H6", [{"name": "lens", "type": "circle", "cx": 0.5, "cy": 0.5, "r": 0.2, "material": "lens"}],
                 "loam", {"loam": soil("loam"), "lens": soil("clayloam")}, 0.1,
                 {"prescribed_pressure_head": {"bottom": "0 m"}, "inward_volumetric_flux": {"top": "2 mm/day"}},
                 {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}),
}


def development_cases():
    return {f"{key} {m}": build(m) for key, (meshes, build) in DEVELOPMENT.items() for m in meshes}


def refine(data, times):
    data = copy.deepcopy(data)
    entry = next(iter(data["physics"].values()))
    entry.pop("resolution_check", None)
    if "subdivision_count" in data["mesh"]:
        data["mesh"]["subdivision_count"] = [k * times for k in data["mesh"]["subdivision_count"]]
    else:
        data["mesh"]["element_size"] = f"{float(data['mesh']['element_size'].split()[0]) / times!r} m"
    return data


def reference(data):
    """The head's error against the run refined three times, over that run's range at the coarse nodes (the scale
    floored as the check floors it), and the check's own change."""
    plain = copy.deepcopy(data)
    next(iter(plain["physics"].values())).pop("resolution_check", None)
    coarse, ref = solve(plain), solve(refine(plain, 8))
    nodes = np.asarray(coarse.mesh.nodes, float)
    h_ref = richards2d.values_at(ref.mesh, np.asarray(ref.solved.pressure_head, float), nodes)
    scale = max(float(h_ref.max() - h_ref.min()), richards2d.HEAD_UNIFORM_SHARE * float(np.max(np.abs(h_ref))))
    return {"error": float(np.max(np.abs(np.asarray(coarse.solved.pressure_head, float) - h_ref))) / scale}
