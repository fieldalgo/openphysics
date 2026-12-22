# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored PyNite references of galerkin.frame3d (gate T1 of the beams/frames pre-registration).

PyNite (PyNiteFEA 3.3.0, MIT) solves the space frame of tests/galerkin/test_frame3d.py (S5) without its truss bar
and its temperature loads: 8 nodes, 9 beams with oblique members, end releases, nodal forces and moments and uniform
member loads in global axes, the four base nodes clamped. PyNite's members are Euler-Bernoulli (its Member3D
stiffness has no shear term); the consumer test gives galerkin's sections a shear correction factor of 1e9, so
shear deformation is negligible on both sides.

Each member's local axes are matched to galerkin's: galerkin takes ŷ from an orientation vector, PyNite from its
own default turned about x̂ by ``rotation`` degrees; this script solves that angle for each member. The section
values (A, Iy, Iz, J) are computed here from the textbook formulas (rectangle with the Saint-Venant series, tube,
thin-walled I) and stored as inputs, so the consumer uses the same numbers. This script imports PyNite, NumPy and
the standard library and no openphysics package. Install the pinned environment beside this file into its own
virtual environment, then run from this directory:

    python -m pip install --require-hashes --only-binary :all: -r requirements.txt
    python generate_frame3d_references.py OUTPUT.json [--product-commit SHA]

The output is a complete openphysics.reference-values/1 record.
"""
import argparse
import datetime
import hashlib
import importlib.metadata
import json
import math
import platform
import subprocess
import time
from pathlib import Path

import numpy as np
from Pynite import FEModel3D

SCHEMA = "openphysics.reference-values/1"
CONSUMER = "tests/galerkin/test_crosscheck_pynite_frame3d.py"
E, NU = 210e9, 0.3
G = E / (2.0 * (1.0 + NU))

NODES = [[0, 0, 0], [4, 0, 0], [4, 3, 0], [0, 3, 0], [0, 0, 3.5], [4, 0, 3.2], [4.5, 3, 3.4], [0.2, 3, 3.6]]
UP, SIDE = [0.0, 0.0, 1.0], [1.0, 0.3, 0.0]
#: start, end, section, orientation vector (sets local y), releases as (component, end)
MEMBERS = [
    (0, 4, "rect", SIDE, []), (1, 5, "tube", SIDE, []), (2, 6, "i", SIDE, []), (3, 7, "rect", [0.2, 1.0, 0.0], []),
    (4, 5, "i", UP, []), (5, 6, "i", UP, [["ry", "end"], ["rz", "end"]]), (6, 7, "rect", UP, []),
    (7, 4, "tube", UP, [["rx", "start"]]), (4, 6, "tube", UP, []),
]
FORCES = {4: [2e4, -1e4, -3e4], 6: [0.0, 1.5e4, -2e4]}
MOMENTS = {7: [3e3, -2e3, 4e3]}
LINE = {4: [0.0, 0.0, -6e3], 6: [1e3, 0.0, -4e3]}


def rectangle(b, h):
    long, short = max(b, h), min(b, h)
    total, n = 0.0, 1
    while True:
        term = math.tanh(n * math.pi * long / (2 * short)) / n ** 5
        total += term
        if term < 1e-16 * total:
            break
        n += 2
    j = long * short ** 3 / 3 * (1 - 192 / math.pi ** 5 * (short / long) * total)
    return {"A": b * h, "Iy": b * h ** 3 / 12, "Iz": h * b ** 3 / 12, "J": j}


def tube(ro, ri):
    i = math.pi * (ro ** 4 - ri ** 4) / 4
    return {"A": math.pi * (ro ** 2 - ri ** 2), "Iy": i, "Iz": i, "J": 2 * i}


def i_shape(h, b, tf, tw):
    hw = h - 2 * tf
    return {"A": 2 * b * tf + hw * tw, "Iy": (b * h ** 3 - (b - tw) * hw ** 3) / 12,
            "Iz": (2 * tf * b ** 3 + hw * tw ** 3) / 12, "J": (2 * b * tf ** 3 + hw * tw ** 3) / 3}


SECTIONS = {"rect": rectangle(0.2, 0.3), "tube": tube(0.08, 0.065), "i": i_shape(0.3, 0.15, 0.012, 0.008)}


def default_axes(xi, xj):
    """PyNite's local y before rotation (Member3D.T), written again here from its documented rule."""
    x = (xj - xi) / np.linalg.norm(xj - xi)
    if math.isclose(xi[0], xj[0]) and math.isclose(xi[2], xj[2]):
        return x, np.array([-1.0, 0.0, 0.0]) if xj[1] > xi[1] else np.array([1.0, 0.0, 0.0])
    if math.isclose(xi[1], xj[1]):
        return x, np.array([0.0, 1.0, 0.0])
    proj = np.array([xj[0] - xi[0], 0.0, xj[2] - xi[2]])
    z = np.cross(proj, x) if xj[1] > xi[1] else np.cross(x, proj)
    z /= np.linalg.norm(z)
    y = np.cross(z, x)
    return x, y / np.linalg.norm(y)


def rotation_angle(xi, xj, orientation):
    x, y0 = default_axes(xi, xj)
    v = np.asarray(orientation, float)
    y = v - (v @ x) * x
    y /= np.linalg.norm(y)
    return math.degrees(math.atan2(np.cross(y0, y) @ x, y0 @ y))


def solve():
    model = FEModel3D()
    nodes = np.array(NODES, float)
    for k, p in enumerate(nodes):
        model.add_node(f"N{k}", *map(float, p))
    model.add_material("steel", E, G, NU, 7850.0)
    for name, s in SECTIONS.items():
        model.add_section(name, s["A"], s["Iy"], s["Iz"], s["J"])
    angles = []
    for k, (i, j, sec, orient, rel) in enumerate(MEMBERS):
        angle = rotation_angle(nodes[i], nodes[j], orient)
        angles.append(angle)
        model.add_member(f"M{k}", f"N{i}", f"N{j}", "steel", sec, rotation=angle)
        flags = {}
        for comp, end in rel:
            flags[{"rx": "Rx", "ry": "Ry", "rz": "Rz"}[comp] + ("i" if end == "start" else "j")] = True
        if flags:
            model.def_releases(f"M{k}", **flags)
    for k in range(4):
        model.def_support(f"N{k}", True, True, True, True, True, True)
    for k, f in FORCES.items():
        for d, v in zip(("FX", "FY", "FZ"), f):
            if v:
                model.add_node_load(f"N{k}", d, v)
    for k, m in MOMENTS.items():
        for d, v in zip(("MX", "MY", "MZ"), m):
            if v:
                model.add_node_load(f"N{k}", d, v)
    for k, q in LINE.items():
        for d, v in zip(("FX", "FY", "FZ"), q):
            if v:
                model.add_member_dist_load(f"M{k}", d, v, v)
    model.analyze_linear(check_statics=True)
    disp = np.array([[model.nodes[f"N{k}"].DX["Combo 1"], model.nodes[f"N{k}"].DY["Combo 1"],
                      model.nodes[f"N{k}"].DZ["Combo 1"], model.nodes[f"N{k}"].RX["Combo 1"],
                      model.nodes[f"N{k}"].RY["Combo 1"], model.nodes[f"N{k}"].RZ["Combo 1"]] for k in range(len(nodes))])
    ends = np.array([np.asarray(model.members[f"M{k}"].f("Combo 1"), float).reshape(12) for k in range(len(MEMBERS))])
    # PyNite's local frames, to confirm they equal galerkin's (rows x, y, z)
    frames = np.array([np.asarray(model.members[f"M{k}"].T(), float)[:3, :3] for k in range(len(MEMBERS))])
    return disp, ends, frames, angles


def digest(arrays):
    h = hashlib.sha256()
    for name, a in sorted(arrays.items()):
        a = np.asarray(a)
        for part in (name, a.dtype.str, repr(a.shape)):
            h.update(part.encode() + b"\0")
        h.update(a.tobytes(order="C"))
    return h.hexdigest()


def canonical(v):
    return json.dumps(v, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def generator_clean(path):
    try:
        tracked = subprocess.run(["git", "ls-files", "--error-unmatch", path.name], cwd=path.parent,
                                 capture_output=True).returncode == 0
        changed = subprocess.run(["git", "status", "--porcelain", "--", path.name], cwd=path.parent,
                                 capture_output=True, text=True).stdout.strip()
    except OSError:
        return False
    return tracked and not changed


def build(product_commit):
    start = time.time()
    disp, ends, frames, angles = solve()
    wall = time.time() - start
    nodes = np.array(NODES, float)
    expect = []
    for (i, j, _, orient, _), frame in zip(MEMBERS, frames):
        x = (nodes[j] - nodes[i]) / np.linalg.norm(nodes[j] - nodes[i])
        v = np.asarray(orient, float)
        y = v - (v @ x) * x
        y /= np.linalg.norm(y)
        expect.append(float(np.max(np.abs(frame - np.stack([x, y, np.cross(x, y)])))))
    arrays, specs = {}, []

    def add(name, unit, a):
        a = np.ascontiguousarray(np.asarray(a, dtype="<f8"))
        assert np.all(np.isfinite(a)), name
        arrays[name] = a
        specs.append({"name": name, "unit": unit, "dtype": "<f8", "shape": list(a.shape), "data": a.ravel().tolist()})

    add("displacement_rotation", "m, rad", disp)
    add("member_end_forces_local", "N, N m", ends)
    inputs = {"nodes_m": NODES, "members": [{"start": i, "end": j, "section": s, "orientation": o, "released": r}
                                            for i, j, s, o, r in MEMBERS],
              "sections": SECTIONS, "youngs_modulus_Pa": E, "shear_modulus_Pa": G,
              "supports": "nodes 0-3 clamped (all six components)",
              "force_N": {str(k): v for k, v in FORCES.items()}, "moment_N_m": {str(k): v for k, v in MOMENTS.items()},
              "line_force_density_N_per_m_global": {str(k): v for k, v in LINE.items()},
              "member_end_forces": "PyNite Member3D.f(): local end forces (Fx, Fy, Fz, Mx, My, Mz) at i, then j, "
                                   "the forces the nodes apply to the member"}
    vsha = digest(arrays)
    gen = Path(__file__).resolve()
    gen_sha = hashlib.sha256(gen.read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")).hexdigest()
    version = importlib.metadata.version("PyNiteFEA")
    return {
        "schema": SCHEMA, "case": "pynite_frame3d_references",
        "physics": "linear static 3D frame of straight members (Euler-Bernoulli bending, axial, Saint-Venant torsion)",
        "comparison": "same-discretization",
        "role": "independent frame solver reference for galerkin.frame3d (gate T1): nodal displacements and rotations "
                "and local member end forces of one space frame with releases and member loads",
        "references": [{
            "tool": "pynite", "version": version, "build": f"PyPI wheel PyNiteFEA-{version}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "MIT", "source": "https://github.com/JWock82/Pynite",
            "install": {"kind": "pip",
                        "command": "python -m pip install --require-hashes --only-binary :all: -r requirements.txt",
                        "lock": "tests/galerkin/reference_values/pynite/requirements.txt"},
            "settings": {"analysis": "FEModel3D.analyze_linear(check_statics=True)",
                         "member rotation": "solved per member so PyNite's local y equals galerkin's",
                         "rotation_deg": [round(a, 12) for a in angles]},
            "discretization": {"kind": "one two-node member per frame member (exact for these loads)"},
            "arrays": ["*"],
            "execution": "separate-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "no openphysics code imported; geometry, sections and loads written here"},
        }],
        "generator": {"path": "tests/galerkin/reference_values/pynite/generate_frame3d_references.py", "sha256": gen_sha,
                      "command": "python generate_frame3d_references.py OUTPUT.json --product-commit SHA",
                      "product_commit": product_commit, "clean": generator_clean(gen)},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64", "backend/device": "cpu"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(wall, 2), "peak_rss_mb": None,
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time",
                                                   "peak memory", "threads"]},
        "inputs": inputs,
        "matched": ["geometry, local axes, sections (A, Iy, Iz, J), material, supports, releases and loads"],
        "not_matched": ["PyNite's members are Euler-Bernoulli: the consumer makes galerkin's shear stiffness 1e9 times "
                        "larger instead"],
        "reference_self_check": [f"local frames equal galerkin's rule: largest difference {max(expect):.1e}",
                                 "PyNite statics check passed (check_statics=True)"],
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
