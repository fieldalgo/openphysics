# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The measurements behind the gates of the CAD contact corpus's CT4, CT5 and CT6 (tests/simcase/cad_contact_cases.json),
made with the independent contact code (tests/simcase/cad_contact_reference.py: scikit-fem, node to node on coincident
nodes, a primal-dual active set) before any code of the contact solve existed.

- ``ct4``: two stacked steel cantilevers (100 x 10 x 5 mm each, both clamped at x = 0, 10 N down at the top one's tip)
  in frictionless contact, order 2 on structured meshes, against beam theory (cad_contact_oracle.sliding_cantilevers):
  the tip deflection (the mean u_z over the top beam's tip face) and the slip of the faces at the free end; and the same
  beams bonded (one conforming mesh) for the factor of four.
- ``ct5``: CT5's fixture meshed by the CAD worker (a structural run with the pair separated gives the mesh, its contact
  nodes coincident and not shared) and solved by the independent code at orders 1 and 2, against Lame's compound
  cylinder (cad_contact_oracle.compound_cylinder): the mean contact pressure (force over the paired mesh area) and the
  mean radial displacement of the outer face. Plane strain by the symmetry ends makes Lame exact for this part, so the
  differences are the discretization's and the faceting's.
- ``ct6``: CT6's T, meshed by the worker the same way, at h 2 and 1 mm at order 1: the pressing share, the centre of
  the vertex forces, the largest gap.

``ct5`` and ``ct6`` need the CAD worker and the compiled mesher (OPENPHYSICS_CAD_WORKER), and read the runners'
helpers from tests/simcase. None of it is run by CI.

    python studies/cad_contact_gate_measurements.py ct4 20x2x1 40x4x2 80x4x2 40x8x4
    python studies/cad_contact_gate_measurements.py ct5 2.5 1.25
    python studies/cad_contact_gate_measurements.py ct6 2 1
"""
import base64
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
for p in ("tests/simcase", "tests/_support", "tests/galerkin"):
    sys.path.insert(0, str(ROOT / p))

import cad_contact_oracle as O
import cad_contact_reference as R
import cad_contact_values as V

STEEL = V.MATERIALS["steel"]
E, NU = STEEL["young_modulus"], STEEL["poisson_ratio"]
TOL = 1e-9


def ct4(levels):
    length, width, thick, force = 0.1, 0.01, 0.005, 10.0
    theory = O.sliding_cantilevers(length, width, thick, E, force)
    print(f"beam theory: tip {theory['tip_m']:.6e} m, slip {theory['slip_m']:.6e} m, bonded tip "
          f"{theory['bonded_tip_m']:.6e} m", flush=True)
    for nx, ny, nz in levels:
        xs, ys = np.linspace(0, length, nx + 1), np.linspace(0, width, ny + 1)
        t0 = time.time()
        lo = R.box_mesh(xs, ys, np.linspace(0, thick, nz + 1))
        hi = R.box_mesh(xs, ys, np.linspace(thick, 2 * thick, nz + 1))
        P = R.Problem(*R.merge([lo, hi]), [E, E], [NU, NU], 2)
        for k in (0, 1):
            P.fix(k, lambda x: np.abs(x[0]) < TOL, [0, 1, 2])
        P.force(1, lambda x: np.abs(x[0] - length) < TOL, [0, 0, -force])
        P.contact(0, 1, lambda x: np.abs(x[2] - thick) < TOL)
        r = R.solve(P)
        loc, u = P.basis.doflocs, r["u"]
        zd = np.arange(2, P.basis.N, 3)
        tip = -u[zd[(np.abs(loc[0, zd] - length) < TOL) & (loc[2, zd] > thick + TOL)]].mean()
        slip = np.mean([u[m[0]] - u[s[0]] for s, m, _ in r["pairs"] if abs(loc[0, s[0]] - length) < TOL])
        nodes, tets = R.box_mesh(xs, ys, np.linspace(0, 2 * thick, 2 * nz + 1))
        Q = R.Problem(nodes, tets, np.zeros(len(tets), int), [E], [NU], 2)
        Q.fix(0, lambda x: np.abs(x[0]) < TOL, [0, 1, 2])
        Q.force(0, lambda x: (np.abs(x[0] - length) < TOL) & (x[2] >= thick - TOL), [0, 0, -force])
        b = R.solve(Q)
        bl = Q.basis.doflocs
        bz = np.arange(2, Q.basis.N, 3)
        bonded = -b["u"][bz[(np.abs(bl[0, bz] - length) < TOL) & (bl[2, bz] > thick + TOL)]].mean()
        print(f"order 2, {nx} x {ny} x {nz} per beam: tip {tip:.6e} m ({tip / theory['tip_m'] - 1:+.4%}), slip "
              f"{slip:.6e} m ({abs(slip) / theory['slip_m'] - 1:+.4%}), contact force {r['lambda'].sum():.4f} N, pressing "
              f"{int(r['active'].sum())} of {len(r['pairs'])}; bonded tip {bonded:.6e} m "
              f"({bonded / theory['bonded_tip_m'] - 1:+.4%}), ratio {tip / bonded:.5f}; {time.time() - t0:.0f} s", flush=True)


def worker_mesh(fixture, h, conditions, materials):
    import test_cad_modes_runner as T
    from simcase.studio import cad_study
    doc = T.current(V.fixtures()[fixture])
    doc["materials"] = [dict(id=f"mat9{i}", name=f"m{i}", thermal_conductivity=10.0, **V.MATERIALS[m])
                        for i, m in enumerate(materials)]
    doc["bodies"] = [{"body": b, "material": f"mat9{i}"} for i, b in enumerate(("body3", doc_second(fixture)))]
    doc["interfaces"] = [{"bodies": ["body3", doc_second(fixture)], "state": "separated"}]
    doc["conditions"] = [{"id": f"bc9{i}", "kind": k, "faces": f, "unresolved": []} for i, (k, f) in enumerate(conditions)]
    doc["studies"] = [{"id": "study99", "name": "S", "kind": "structural"}]
    r = cad_study.run(doc, "study99", h, None, jobs=T.Jobs())
    assert r.get("ok"), r
    f = r["record"]["field"]
    nodes = T.arr(f["nodes_m"], "<f8", 3)
    tets = T.arr(f["tetrahedra"], "<u4", 4).astype(np.int64)
    regions = np.frombuffer(base64.b64decode(f["regions"]), dtype="<u4").astype(np.int64)
    return nodes, tets, np.where(regions == f["region_names"].index("body3"), 0, 1)


def doc_second(fixture):
    return "body6" if fixture == "core_in_tube" else "body7"


def ct5(sizes):
    a, b, length, pressure = 0.01, 0.02, 0.01, 1e7
    core = (V.MATERIALS["aluminium"]["young_modulus"], V.MATERIALS["aluminium"]["poisson_ratio"])
    tube = (E, NU)
    lame = O.compound_cylinder(a, b, core, tube, pressure)
    print(f"Lame: {lame}", flush=True)
    sym = [f"body3/revolve2/sketch1/{s}" for s in ("start", "end", "side/top", "side/bottom")] + \
          [f"body6/revolve5/sketch4/{s}" for s in ("start", "end", "side/e-top", "side/e-bottom")]
    rad = lambda q: np.hypot(q[0], q[2])
    for h in sizes:
        nodes, tets, body = worker_mesh("core_in_tube", h, [("symmetry", sym)], ["aluminium", "steel"])
        for order in (1, 2):
            t0 = time.time()
            P = R.Problem(nodes, tets, body, [core[0], tube[0]], [core[1], tube[1]], order)
            for k in (0, 1):
                P.fix(k, lambda q: np.abs(q[0]) < TOL, [0])
                P.fix(k, lambda q: np.abs(q[2]) < TOL, [2])
                P.fix(k, lambda q: np.abs(q[1]) < TOL, [1])
                P.fix(k, lambda q: np.abs(q[1] - length) < TOL, [1])
            P.pressure(1, lambda q: np.abs(rad(q) - b) < 1e-7, pressure)
            P.contact(0, 1, lambda q: np.abs(rad(q) - a) < 1e-7, tol=1e-10)
            area, _ = P._facet_geometry(P._select(0, lambda q: np.abs(rad(q) - a) < 1e-7))
            r = R.solve(P)
            loc, u = P.basis.doflocs, r["u"]
            xd = np.arange(0, P.basis.N, 3)
            rr = np.hypot(loc[0, xd], loc[2, xd])
            ur = (u[xd] * loc[0, xd] + u[xd + 2] * loc[2, xd]) / np.where(rr > 0, rr, 1)
            outer = ur[np.abs(rr - b) < 1e-7].mean()
            q = r["lambda"].sum() / area.sum()
            print(f"h {h} order {order}: {len(tets)} tetrahedra, pressing {int(r['active'].sum())} of {len(r['pairs'])}; "
                  f"paired area {area.sum() * 1e6:.4f} mm2 ({area.sum() / (math.pi / 2 * a * length) - 1:+.3%}); "
                  f"force / paired area {q:.6e} Pa ({q / lame['contact_pa'] - 1:+.3%}); u_r(b) {outer:.6e} m "
                  f"({outer / lame['u_outer_m'] - 1:+.3%}); {time.time() - t0:.1f} s", flush=True)


def ct6(sizes, eccentricity=6.0):
    inside = lambda q: ((np.abs(q[2] - 0.005) < TOL) & (q[0] >= 0.010 - TOL) & (q[0] <= 0.030 + TOL)
                        & (q[1] >= 0.005 - TOL) & (q[1] <= 0.015 + TOL))
    centre = 0.020 + eccentricity * 1e-3
    for h in sizes:
        # the T is held for meshing only; the mesh does not depend on the conditions
        nodes, tets, body = worker_mesh("tee_e6", h, [("fixed", ["body3/extrude2/sketch1/start",
                                                                 "body7/extrude13/sketch12/end"])], ["steel", "steel"])
        P = R.Problem(nodes, tets, body, [E, E], [NU, NU], 1)
        P.fix(0, lambda q: np.abs(q[2]) < TOL, [0, 1, 2])
        P.fix(1, lambda q: np.abs(q[2] - 0.020) < TOL, [0, 1])
        P.force(1, lambda q: ((np.abs(q[2] - 0.022) < TOL) & (np.abs(q[0] - centre) <= 0.002 + TOL)
                              & (np.abs(q[1] - 0.010) <= 0.002 + TOL)), [0, 0, -1000.0])
        P.contact(0, 1, inside)
        r = R.solve(P)
        facets = P._select(0, inside)
        area, _ = P._facet_geometry(facets)
        third = {}
        for j, f in enumerate(facets):
            for v in P.mesh.facets[:, f]:
                third[int(v)] = third.get(int(v), 0.0) + area[j] / 3
        vdof = {int(d): v for v, d in enumerate(P.basis.nodal_dofs[0])}
        forces = [(vdof[s[0]], lam) for (s, _, _), lam in zip(r["pairs"], r["lambda"]) if s[0] in vdof]
        x = P.mesh.p[0]
        total = sum(lam for _, lam in forces)
        print(f"h {h}: {len(tets)} tetrahedra, pressing {sum(lam > 0 for _, lam in forces)} of {len(forces)} vertices, "
              f"pressing area (vertex thirds) {sum(third[v] for v, lam in forces if lam > 0) * 1e6:.2f} of "
              f"{area.sum() * 1e6:.2f} mm2, total {total:.6f} N, centre {sum(lam * x[v] for v, lam in forces) / total * 1e3:.4f}"
              f" mm (load at {centre * 1e3:.1f}), largest gap {r['gap'].max() * 1e3:.6e} mm", flush=True)


if __name__ == "__main__":
    what, args = sys.argv[1], sys.argv[2:]
    if what == "ct4":
        ct4([tuple(int(v) for v in a.split("x")) for a in args])
    elif what == "ct5":
        ct5([float(a) for a in args])
    elif what == "ct6":
        ct6([float(a) for a in args])
    else:
        raise SystemExit("ct4, ct5 or ct6")
