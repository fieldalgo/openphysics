# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Linear buckling of CAD parts through the CAD route's mesher: measurements for a contract draft.

What this measures (no criterion is set here; the numbers feed the draft of a ``buckling`` study kind):

- the first load factors of plain parts meshed by the CAD worker and mesher, at orders 1 and 2 of
  galerkin.buckling3d.solve_linear_buckling_3d (order 2 straight-sided, as the engine takes it), against a closed form
  where there is one (the slender column and the tube, fixed at the base and pressed on the top, Euler's column with
  Timoshenko's shear correction) and against the finest second-order mesh otherwise (the plate with a hole, the bracket);
- the stress at the first factor, the largest element-mean von Mises stress of the prestress times the factor,
  and how it moves with the mesh size;
- time and peak memory of one solve (one process per solve, one thread) against the unknowns;
- what the engine does with a stocky part that does not buckle before its prestress reaches Young's modulus, and
  how close the first factors lie.

Steel, E 200 GPa, nu 0.3. Lengths in mm in the documents, m in the meshes. Each part is pressed by a pressure of 1 MPa,
so a load factor is the buckling pressure in MPa.

Usage: python studies/cad_buckling.py one SHAPE H_MM ORDER [COUNT]  (one solve, one JSON line)
       python studies/cad_buckling.py sweep OUT.jsonl SHAPE ORDER H_MM...  (one process per solve)
The CAD worker is found as Studio finds it (``OPENPHYSICS_CAD_WORKER``).
"""
import json
import math
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

E, NU, P = 2e11, 0.3, 1e6
ROOT = Path(__file__).resolve().parents[1]


def _docs():
    sys.path[:0] = [str(ROOT / "tests" / "simcase")]
    import cad_enclosure_docs as d
    return d


def _polygon(sid, pts, pre):
    """A closed polygon sketch on XY, every point fixed by coordinates."""
    points = [{"id": f"{pre}{i}", "xy": [x + 0.01, y - 0.01]} for i, (x, y) in enumerate(pts)]
    lines = [{"id": f"{pre}l{i}", "start": f"{pre}{i}", "end": f"{pre}{(i + 1) % len(pts)}"} for i in range(len(pts))]
    cons = []
    for i, (x, y) in enumerate(pts):
        cons += [{"id": f"{pre}x{i}", "kind": "coordinate", "point": f"{pre}{i}", "axis": "x", "value": x},
                 {"id": f"{pre}y{i}", "kind": "coordinate", "point": f"{pre}{i}", "axis": "y", "value": y}]
    return {"op": "sketch", "id": sid, "plane": "XY", "points": points, "lines": lines, "arcs": [], "circles": [],
            "constraints": cons}


#: the parts: (document commands, length along z in mm)
def shapes(name):
    d = _docs()
    if name == "column":                      # 10 x 10 x 200, slenderness L/r = 69 (fixed-free: effective 139)
        return d.doc([d.rect("s1", "XY", 0, 0, 10, 10, "A"), d.ext("e2", "s1", "body3", "new", 200)])
    if name == "tube":                        # outer radius 10, wall 1, length 200
        return d.doc([d.circle("s1", "XY", 0, 0, 10, "A"), d.ext("e2", "s1", "body3", "new", 200),
                      d.circle("s4", "XY", 0, 0, 9, "B"), d.ext("e5", "s4", "body3", "cut", 200)])
    if name == "plate":                       # 40 wide (x), 100 long (y, pressed), 2 thick (z), a hole of diameter 10 at its middle
        return d.doc([d.rect("s1", "XY", 0, 0, 40, 100, "A"), d.ext("e2", "s1", "body3", "new", 2),
                      d.circle("s4", "XY", 20, 50, 5, "B"), d.ext("e5", "s4", "body3", "cut", 2)])
    if name == "bracket":                     # an angle 30 x 30, walls 2 thick, 150 long
        return d.doc([_polygon("s1", [(0, 0), (30, 0), (30, 2), (2, 2), (2, 30), (0, 30)], "A"),
                      d.ext("e2", "s1", "body3", "new", 150)])
    if name == "stocky":                      # a cube 20 on a side
        return d.doc([d.rect("s1", "XY", 0, 0, 20, 20, "A"), d.ext("e2", "s1", "body3", "new", 20)])
    raise SystemExit(f"unknown shape {name}")


#: the pressed axis of each part (the base held at its smallest coordinate, the pressure on its largest)
AXIS = {"plate": 1}


def mesh(name, h):
    from simcase.studio import cad_mesh, cad_replay
    doc = cad_replay.upgrade(shapes(name))["document"]
    prepared, refusal = cad_mesh.prepare(doc, h)
    if refusal:
        raise SystemExit(f"refused: {refusal}")
    made = cad_mesh.build(prepared["solid"], doc, prepared["settings"])
    return np.asarray(made["nodes_m"], float), np.asarray(made["tetrahedra"], int)


def _boundary(tets):
    faces = np.concatenate([tets[:, [1, 2, 3]], tets[:, [0, 3, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 1]]])
    key = np.sort(faces, axis=1)
    _, first, count = np.unique(key, axis=0, return_index=True, return_counts=True)
    return faces[first[count == 1]]


def closed_form(name):
    """First load factor (MPa of the top pressure) of the fixed-free column, Euler with the shear correction
    P = P_E / (1 + P_E / (k G A)); None where there is none."""
    G = E / (2 * (1 + NU))
    if name == "column":
        a = 0.010
        A, I, k, L = a * a, a ** 4 / 12, 10 * (1 + NU) / (12 + 11 * NU), 0.200
    elif name == "tube":
        ro, ri = 0.010, 0.009
        A, I, L = math.pi * (ro ** 2 - ri ** 2), math.pi * (ro ** 4 - ri ** 4) / 4, 0.200
        m = ri / ro
        k = 6 * (1 + NU) * (1 + m * m) ** 2 / ((7 + 6 * NU) * (1 + m * m) ** 2 + (20 + 12 * NU) * m * m)
    else:
        return None
    pe = math.pi ** 2 * E * I / (4 * L ** 2)
    return pe / (1 + pe / (k * G * A)) / (P * A)


def one(name, h, order, count=4, sign=1):
    from galerkin.buckling3d import solve_linear_buckling_3d
    from galerkin.mesh3d import Mesh3D
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    began = time.perf_counter()
    nodes, tets = mesh(name, float(h))
    mesh_s = time.perf_counter() - began
    faces = _boundary(tets)
    axis = AXIS.get(name, 2)
    z = nodes[faces][:, :, axis]
    lo, hi = nodes[:, axis].min(), nodes[:, axis].max()
    at_base, at_top = np.all(np.abs(z - lo) < 1e-9, axis=1), np.all(np.abs(z - hi) < 1e-9, axis=1)
    m1 = Mesh3D(nodes, tets, tagged_faces={"base": faces[at_base], "top": faces[at_top], "rest": faces[~at_base & ~at_top]})
    m = m1 if int(order) == 1 else QuadraticMesh3D(m1)
    held_nodes = np.unique(np.asarray(m.tagged_faces["base"]))
    fixed = {(int(n), c): 0.0 for n in held_nodes for c in range(3)}
    row = dict(shape=name, h_mm=float(h), order=int(order), sign=float(sign), tetrahedra=len(tets), nodes=int(m.num_nodes),
               unknowns=3 * int(m.num_nodes) - len(fixed), mesh_s=round(mesh_s, 1))
    start = time.perf_counter()
    try:
        r = solve_linear_buckling_3d(m, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=fixed,
                                     traction={"top": tuple(-float(sign) * P * np.eye(3)[axis])}, mode_count=int(count))
        row.update(load_factor=[float(v) for v in r.load_factor], residual=float(np.max(r.relative_residual)))
        # the stress at the first factor (section 17.6): the largest element-mean von Mises stress of the prestress
        # times the factor; the prestress solved again, as the record will read it from the structural values
        from galerkin.buckling3d import prestress_state
        _, static = prestress_state(m, youngs_modulus=E, poisson_ratio=NU, prestress_displacement=fixed,
                                    traction={"top": tuple(-float(sign) * P * np.eye(3)[axis])}, body_force_density=None,
                                    temperature=None, stress_free_temperature=None, linear_expansion_coefficient=None)
        s = np.asarray(static.stress, dtype=float)
        dev = s - np.trace(s, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        von_mises = np.sqrt(1.5 * np.einsum("tij,tij->t", dev, dev))
        row.update(max_von_mises_pa=float(von_mises.max()), stress_at_factor_1_pa=float(von_mises.max()) * row["load_factor"][0])
    except (ValueError, MemoryError) as exc:
        row.update(refused=f"{type(exc).__name__}: {exc}"[:400])
    row.update(solve_s=round(time.perf_counter() - start, 1),
               peak_mb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024))
    reference = closed_form(name)
    if reference is not None:
        row["closed_form"] = reference
        if "load_factor" in row:
            row["error"] = row["load_factor"][0] / reference - 1
    print(json.dumps(row), flush=True)


def deadlive(h="5", order="2", g_weight="2000", *pressures):
    """The single factor on everything against a dead load that stays: the column at order 2 under its weight (density
    7850 kg/m^3 times ``g_weight`` m/s^2 along -z, exaggerated so that it matters) and a top pressure p. Single: the lowest
    lambda of (K + lambda (K_s(weight) + K_s(p))) phi = 0; dead and live: of (K + K_s(weight) + lambda K_s(p)) phi = 0, the
    live load's factor with the weight held at its value; weight alone: of (K + lambda K_s(weight)) phi = 0."""
    from galerkin import buckling3d as b
    from galerkin.mesh3d import Mesh3D
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    nodes, tets = mesh("column", float(h))
    faces = _boundary(tets)
    z = nodes[faces][:, :, 2]
    lo, hi = nodes[:, 2].min(), nodes[:, 2].max()
    at_base, at_top = np.all(np.abs(z - lo) < 1e-9, axis=1), np.all(np.abs(z - hi) < 1e-9, axis=1)
    m = Mesh3D(nodes, tets, tagged_faces={"base": faces[at_base], "top": faces[at_top], "rest": faces[~at_base & ~at_top]})
    if int(order) == 2:
        m = QuadraticMesh3D(m)
    held = {(int(n), c): 0.0 for n in np.unique(np.asarray(m.tagged_faces["base"])) for c in range(3)}
    fixed = np.array(sorted(3 * n + c for n, c in held))
    free = np.setdiff1d(np.arange(3 * m.num_nodes), fixed)
    common = dict(youngs_modulus=E, poisson_ratio=NU, prestress_displacement=held, temperature=None,
                  stress_free_temperature=None, linear_expansion_coefficient=None)
    K = b.elastic_stiffness(m, E, NU)[free][:, free]
    weight = (0.0, 0.0, -7850.0 * float(g_weight))
    sw, _ = b.prestress_state(m, traction=None, body_force_density=weight, **common)
    Kw = b.geometric_stiffness(m, sw)[free][:, free]

    def lowest(minus, stiff):
        theta, _ = b.largest_theta(minus, stiff, 1)
        return 1 / theta[0]
    row = dict(question="deadlive", h_mm=float(h), order=int(order), g_weight=float(g_weight), weight_alone=lowest(-Kw, K))
    for p in pressures:
        sp_, _ = b.prestress_state(m, traction={"top": (0.0, 0.0, -float(p))}, body_force_density=None, **common)
        Kp = b.geometric_stiffness(m, sp_)[free][:, free]
        single = lowest(-(Kw + Kp), K)
        try:
            live = lowest(-Kp, (K + Kw).tocsr())
        except Exception as exc:                                              # the weight alone buckles it
            live = f"{type(exc).__name__}: {exc}"[:120]
        print(json.dumps(dict(row, pressure_pa=float(p), single=single, dead_and_live=live)), flush=True)


def sweep(out, name, order, *sizes, sign=1):
    for h in sizes:
        try:
            done = subprocess.run([sys.executable, __file__, "one", name, str(h), str(order), "4", str(sign)],
                                  capture_output=True, text=True,
                                  timeout=2400)
        except subprocess.TimeoutExpired:
            done = subprocess.CompletedProcess([], 1, "", "stopped after 2,400 s")
        line = done.stdout.strip().splitlines()[-1] if done.stdout.strip() else json.dumps(
            dict(shape=name, h_mm=float(h), order=int(order), failed=done.stderr[-400:]))
        with open(out, "a") as f:
            f.write(line + "\n")
        print(line, flush=True)


if __name__ == "__main__":
    import os
    sys.path[:0] = [str(p) for p in sorted((ROOT / "packages").glob("*/src"))]
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    command, *rest = sys.argv[1:]
    {"one": one, "sweep": sweep, "deadlive": deadlive, "tension": lambda out, name, order, *sizes: sweep(out, name, order, *sizes, sign=-1)}[command](*rest)
