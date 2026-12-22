# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored PyNite references of galerkin.frame3d's loads inside members and nodal springs (gate X of the
loads/springs pre-registration).

Three cases, solved by PyNite (PyNiteFEA 3.3.0, MIT) with Euler-Bernoulli members:
- "space": the T1 space frame of generate_frame3d_references.py (its nodes, members, sections, releases and nodal
  loads), with three base nodes clamped and the fourth on six linear springs, and point forces, point moments and
  partial linearly varying loads inside members, in global axes;
- "portal": a portal with point forces and a linearly varying load given in members' local axes;
- "springs": a beam on two vertical springs with a point force inside it.
The helpers (sections, local-axis angles, digests) come from generate_frame3d_references.py beside this file. This
script imports PyNite, NumPy and the standard library and no openphysics package. Install the pinned environment
beside this file into its own virtual environment, then run from this directory:

    python -m pip install --require-hashes --only-binary :all: -r requirements.txt
    python generate_frame3d_loads_references.py OUTPUT.json [--product-commit SHA]

The output is a complete openphysics.reference-values/1 record.
"""
import argparse
import datetime
import hashlib
import importlib.metadata
import json
import platform
import time
from pathlib import Path

import numpy as np
from Pynite import FEModel3D

from generate_frame3d_references import (E, G, MEMBERS, MOMENTS, NODES, NU, SCHEMA, SECTIONS, FORCES, canonical,
                                         digest, generator_clean, rotation_angle)

CONSUMER = "tests/galerkin/test_crosscheck_pynite_frame3d_loads.py"
#: case -> nodes, members (start, end, section, orientation, releases), supports {node: "clamped"},
#: springs {node: {dof: k}}, nodal forces and moments, point loads {member: [(x, direction, value)]},
#: distributed loads {member: [(x1, x2, direction, w1, w2)]}
CASES = {
    "space": {
        "nodes": NODES, "members": MEMBERS, "supports": [0, 1, 2],
        "springs": {3: {"DX": 2e8, "DY": 2e8, "DZ": 5e8, "RX": 3e7, "RY": 3e7, "RZ": 3e7}},
        "forces": FORCES, "moments": MOMENTS,
        "point": {4: [(1.5, "FZ", -2e4), (2.5, "FX", 4e3)], 6: [(2.0, "FY", -6e3)], 1: [(1.2, "FX", 3e3)],
                  8: [(2.0, "MZ", 2.5e3), (2.0, "MX", -1e3)]},
        "dist": {4: [(0.5, 3.0, "FZ", -3e3, -6e3)], 6: [(0.0, 4.3, "FY", 2e3, 0.0)], 2: [(1.0, 3.0, "FX", 1e3, 1e3)]},
    },
    "portal": {
        "nodes": [[0, 0, 0], [0, 0, 4], [6, 0, 4.5], [6, 0, 0]],
        "members": [(0, 1, "i", [0.0, 1.0, 0.0], []), (1, 2, "i", [0.0, 1.0, 0.0], []),
                    (3, 2, "i", [0.0, 1.0, 0.0], [])],
        "supports": [0, 3], "springs": {}, "forces": {}, "moments": {},
        "point": {1: [(2.0, "Fz", -1.5e4), (4.5, "Fy", 2e3)], 0: [(3.0, "Fz", 4e3)]},
        "dist": {1: [(0.0, 6.0207972893961479, "Fz", -2e3, -8e3)], 2: [(1.0, 3.5, "Fx", -1e3, -3e3)]},
    },
    "springs": {
        "nodes": [[0, 0, 0], [5, 0, 0]], "members": [(0, 1, "rect", [0.0, 1.0, 0.0], [])],
        "supports": [], "springs": {0: {"DX": 1e9, "DY": 1e8, "DZ": 4e6, "RX": 1e7},
                                    1: {"DY": 1e8, "DZ": 6e6}},
        "forces": {}, "moments": {}, "point": {0: [(2.0, "FZ", -1e4), (3.5, "FY", 3e3)]},
        "dist": {0: [(1.0, 4.0, "FZ", -2e3, -5e3)]},
    },
}


def solve(case):
    c = CASES[case]
    model = FEModel3D()
    nodes = np.array(c["nodes"], float)
    for k, p in enumerate(nodes):
        model.add_node(f"N{k}", *map(float, p))
    model.add_material("steel", E, G, NU, 7850.0)
    for name, s in SECTIONS.items():
        model.add_section(name, s["A"], s["Iy"], s["Iz"], s["J"])
    angles = []
    for k, (i, j, sec, orient, rel) in enumerate(c["members"]):
        angle = rotation_angle(nodes[i], nodes[j], orient)
        angles.append(angle)
        model.add_member(f"M{k}", f"N{i}", f"N{j}", "steel", sec, rotation=angle)
        flags = {}
        for comp, end in rel:
            flags[{"rx": "Rx", "ry": "Ry", "rz": "Rz"}[comp] + ("i" if end == "start" else "j")] = True
        if flags:
            model.def_releases(f"M{k}", **flags)
    for k in c["supports"]:
        model.def_support(f"N{k}", True, True, True, True, True, True)
    for k, dofs in c["springs"].items():
        for dof, stiffness in dofs.items():
            model.def_support_spring(f"N{k}", dof, stiffness)
    for k, f in c["forces"].items():
        for d, v in zip(("FX", "FY", "FZ"), f):
            if v:
                model.add_node_load(f"N{k}", d, v)
    for k, m in c["moments"].items():
        for d, v in zip(("MX", "MY", "MZ"), m):
            if v:
                model.add_node_load(f"N{k}", d, v)
    for k, items in c["point"].items():
        for x, d, v in items:
            model.add_member_pt_load(f"M{k}", d, v, x)
    for k, items in c["dist"].items():
        for x1, x2, d, w1, w2 in items:
            model.add_member_dist_load(f"M{k}", d, w1, w2, x1, x2)
    model.analyze_linear(check_statics=True)
    disp = np.array([[getattr(model.nodes[f"N{k}"], d)["Combo 1"] for d in ("DX", "DY", "DZ", "RX", "RY", "RZ")]
                     for k in range(len(nodes))])
    ends = np.array([np.asarray(model.members[f"M{k}"].f("Combo 1"), float).reshape(12)
                     for k in range(len(c["members"]))])
    return disp, ends, angles


def build(product_commit):
    start = time.time()
    arrays, specs, settings = {}, [], {}

    def add(name, unit, a):
        a = np.ascontiguousarray(np.asarray(a, dtype="<f8"))
        assert np.all(np.isfinite(a)), name
        arrays[name] = a
        specs.append({"name": name, "unit": unit, "dtype": "<f8", "shape": list(a.shape), "data": a.ravel().tolist()})

    for case in CASES:
        disp, ends, angles = solve(case)
        add(f"{case}.displacement_rotation", "m, rad", disp)
        add(f"{case}.member_end_forces_local", "N, N m", ends)
        settings[case] = [round(a, 12) for a in angles]
    wall = time.time() - start

    def plain(c):
        return {"nodes_m": c["nodes"],
                "members": [{"start": i, "end": j, "section": s, "orientation": o, "released": r}
                            for i, j, s, o, r in c["members"]],
                "clamped": c["supports"], "springs": {str(k): v for k, v in c["springs"].items()},
                "force_N": {str(k): v for k, v in c["forces"].items()},
                "moment_N_m": {str(k): v for k, v in c["moments"].items()},
                "point_loads": {str(k): [list(t) for t in v] for k, v in c["point"].items()},
                "distributed_loads": {str(k): [list(t) for t in v] for k, v in c["dist"].items()}}

    inputs = {"cases": {k: plain(c) for k, c in CASES.items()}, "sections": SECTIONS, "youngs_modulus_Pa": E,
              "shear_modulus_Pa": G,
              "directions": "PyNite's: upper case FX..MZ global axes, lower case Fx..Mz the member's local axes; "
                            "point loads at x from the start node; distributed loads linear from w1 at x1 to w2 at x2",
              "springs": "def_support_spring(node, dof, k): linear springs on global DX..RZ",
              "member_end_forces": "PyNite Member3D.f(): local end forces (Fx, Fy, Fz, Mx, My, Mz) at i, then j, "
                                   "the forces the nodes apply to the member"}
    vsha = digest(arrays)
    gen = Path(__file__).resolve()
    gen_sha = hashlib.sha256(gen.read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")).hexdigest()
    version = importlib.metadata.version("PyNiteFEA")
    return {
        "schema": SCHEMA, "case": "pynite_frame3d_loads_references",
        "physics": "linear static 3D frames (Euler-Bernoulli bending, axial, Saint-Venant torsion) with point and "
                   "linearly varying loads inside members and linear support springs",
        "comparison": "same-discretization",
        "role": "independent frame solver reference for galerkin.frame3d's loads inside members and nodal springs "
                "(gate X): nodal displacements and rotations and local member end forces of three frames",
        "references": [{
            "tool": "pynite", "version": version, "build": f"PyPI wheel PyNiteFEA-{version}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "MIT", "source": "https://github.com/JWock82/Pynite",
            "install": {"kind": "pip",
                        "command": "python -m pip install --require-hashes --only-binary :all: -r requirements.txt",
                        "lock": "tests/galerkin/reference_values/pynite/requirements.txt"},
            "settings": {"analysis": "FEModel3D.analyze_linear(check_statics=True)",
                         "member rotation": "solved per member so PyNite's local y equals galerkin's",
                         "rotation_deg": settings},
            "discretization": {"kind": "one two-node member per frame member (PyNite's own load handling)"},
            "arrays": ["*"],
            "execution": "separate-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "no openphysics code imported; geometry, sections, springs and loads written "
                                     "here and in generate_frame3d_references.py"},
        }],
        "generator": {"path": "tests/galerkin/reference_values/pynite/generate_frame3d_loads_references.py",
                      "sha256": gen_sha,
                      "command": "python generate_frame3d_loads_references.py OUTPUT.json --product-commit SHA",
                      "product_commit": product_commit, "clean": generator_clean(gen)},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64", "backend/device": "cpu"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(wall, 2), "peak_rss_mb": None,
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time",
                                                   "peak memory", "threads"]},
        "inputs": inputs,
        "matched": ["geometry, local axes, sections (A, Iy, Iz, J), material, supports, springs, releases and loads"],
        "not_matched": ["PyNite's members are Euler-Bernoulli: the consumer makes galerkin's shear stiffness 1e9 times "
                        "larger instead"],
        "reference_self_check": ["PyNite statics check passed (check_statics=True) for every case"],
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows"],
        "values": specs, "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "no compile step; source: generator",
                         "cost.compute_s": "only the wall time was recorded; source: generator",
                         "cost.peak_rss_mb": "not measured; source: generator",
                         "cost.threads": "BLAS threads left at the default and not logged; source: generator"},
        "regeneration": [],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    parser.add_argument("--product-commit", default=None)
    args = parser.parse_args()
    record = build(args.product_commit)
    Path(args.output).write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(args.output, *record["reference_self_check"], sep="\n  ")


if __name__ == "__main__":
    main()
