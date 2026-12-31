# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Why MO1's convergence orders fell short on the mesher's sizes: three checks on the CAD natural frequency bar.

MO1 (tests/simcase/cad_modes_cases.json) is a 10 x 10 x 100 mm bar with nu 0 and its four sides held by symmetry,
held at its start (held-free) or at both ends (held-held), whose three lowest frequencies have closed forms. Its
first run gave orders under the registered gates (1.7 at order 1, 3.4 at order 2) between the mesher's sizes.
The verdicts below were fixed before the checks were run.

- ``a``: each of MO1's twelve runs (two end conditions, two element orders, three sizes) solved again by
  scikit-fem 12.0.2 on the record's own mesh (tetrahedra P1 or straight P2, the stiffness with an order 2 rule and
  the consistent mass with an order 4 rule). Verdict: frequencies within 1e-9 mean the solve is right.
- ``b``: the run's coarsest mesh (order 1 at h 10 mm, order 2 at h 20 mm) split uniformly, every tetrahedron into
  eight (``MeshTet.refined``), three times, and solved on every level by the engine
  (``simcase.solve_structural_modes3d``) and by scikit-fem. Verdict: orders at least the registered gates between
  levels 1 and 2 (the registered pair of three sizes) mean that the shortfall comes from the mesher's family.
- ``c``: the engine at the mesher's next finer pair (order 1 at h 2.5 and 1.25 mm, order 2 at h 5 and 2.5 mm),
  with the registered rounding floor (both errors above 100 times the run's relative_rounding).

The supports on a refined mesh are selected by coordinates: on a box every node of a side lies on its plane, and
every edge midpoint on a plane belongs to an edge in that plane. ``a`` and ``c`` run MO1's document through Studio's
operations and the CAD worker (tests/simcase/test_cad_modes_runner.py), so they need the pinned worker and the
compiled mesher (OPENPHYSICS_CAD_WORKER); ``b`` needs only the coarsest record, which it takes from the same route.

    python studies/cad_modes_convergence_causes.py            # a, b and c
    python studies/cad_modes_convergence_causes.py b --levels 2
"""
import argparse
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
for p in ("tests/simcase", "tests/_support", "tests/galerkin"):
    sys.path.insert(0, str(ROOT / p))

import test_cad_modes_runner as T

E, NU, RHO = 200e9, 0.0, 7850.0
CASE = T.CASES["MO1"]
REFERENCE = {"held-free": CASE["steps"][3]["reference_hz"], "held-held": CASE["steps"][6]["reference_hz"]}
SIZES = {1: (10, 5, 2.5), 2: (20, 10, 5)}
FINER = {1: (2.5, 1.25), 2: (5, 2.5)}
GATE = {1: 1.7, 2: 3.4}
TOL = 1e-9


def errors(frequencies, ends):
    return [abs(f - r) / r for f, r in zip(frequencies, REFERENCE[ends])]


def orders(coarse, fine, ratio):
    return [math.log(a / b) / math.log(ratio) for a, b in zip(coarse, fine)]


def fmt(values, spec=".3e"):
    return "[" + ", ".join(format(v, spec) for v in values) + "]"


def record(ends, order, h_mm):
    """MO1's document with ``ends`` run through Studio at ``order`` and ``h_mm``: the runner's Record."""
    model = T.Model(CASE["start"])
    model.set_material(CASE["steps"][0])
    model.set_condition(CASE["steps"][1])
    model.set_condition(CASE["steps"][2])
    if ends == "held-held":
        model.set_condition(CASE["steps"][5])
    reply, doc, _ = model.reply({"kind": "modes", "count": 3, "element_order": order}, h_mm)
    return T.Record(reply, doc)


def skfem_modes(mesh, order, ends, count=3):
    from scipy.sparse.linalg import eigsh
    from skfem import (
        Basis,
        BilinearForm,
        ElementTetP1,
        ElementTetP2,
        ElementVector,
        asm,
        condense,
    )
    from skfem.helpers import ddot, dot, sym_grad, trace

    element = ElementVector(ElementTetP2() if order == 2 else ElementTetP1())
    stiff, mass_basis = Basis(mesh, element, intorder=2), Basis(mesh, element, intorder=4)
    lam, mu = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))

    @BilinearForm
    def elasticity(u, v, w):
        eu, ev = sym_grad(u), sym_grad(v)
        return 2 * mu * ddot(eu, ev) + lam * trace(eu) * trace(ev)

    @BilinearForm
    def mass(u, v, w):
        return RHO * dot(u, v)

    k, m = asm(elasticity, stiff), asm(mass, mass_basis)
    lo, hi = mesh.p.min(axis=1), mesh.p.max(axis=1)
    held = []
    planes = [(a, v, [f"u^{a + 1}"]) for a in (0, 1) for v in (lo[a], hi[a])]
    planes += [(2, v, ["u^1", "u^2", "u^3"]) for v in [lo[2]] + ([hi[2]] if ends == "held-held" else [])]
    for axis, value, components in planes:
        dofs = stiff.get_dofs(facets=mesh.facets_satisfying(lambda x, a=axis, v=value: abs(x[a] - v) < TOL))
        held += [dofs.all(c) for c in components]
    kc, mc, _, _ = condense(k, m, D=np.unique(np.concatenate(held)))
    values = eigsh(kc, k=count, M=mc, sigma=0, which="LM", v0=np.linspace(1.0, 2.0, kc.shape[0]))[0]
    return sorted(float(np.sqrt(v) / (2 * np.pi)) for v in values)


def engine_modes(mesh, order, ends, count=3):
    from simcase import mesh3d_from_mesher, quadratic_mesh3d, solve_structural_modes3d

    galerkin_mesh = mesh3d_from_mesher({
        "nodes": np.ascontiguousarray(mesh.p.T), "tetrahedra": np.ascontiguousarray(mesh.t.T),
        "regions": np.zeros(mesh.t.shape[1], np.int64), "region_names": ["body3"], "boundary_faces": {}})
    target = quadratic_mesh3d(galerkin_mesh) if order == 2 else galerkin_mesh
    nodes = np.asarray(target.nodes, dtype=float)
    lo, hi = nodes.min(axis=0), nodes.max(axis=0)
    held = set()
    for axis in (0, 1):
        for value in (lo[axis], hi[axis]):
            held |= {(int(n), axis) for n in np.flatnonzero(abs(nodes[:, axis] - value) < TOL)}
    for value in [lo[2]] + ([hi[2]] if ends == "held-held" else []):
        held |= {(int(n), c) for n in np.flatnonzero(abs(nodes[:, 2] - value) < TOL) for c in range(3)}
    solution, _, warnings = solve_structural_modes3d(target, sorted(held), E, NU, RHO, count)
    return ([float(f) for f in solution.frequency], [float(r) for r in solution.relative_rounding_estimate],
            [w["code"] for w in warnings])


def mesh_of(rec):
    from skfem import MeshTet
    return MeshTet(np.ascontiguousarray(rec.nodes.T), np.ascontiguousarray(rec.tets.T))


def check_a():
    print("(a) each run solved again by scikit-fem on the record's mesh (verdict: within 1e-9)")
    worst = 0.0
    for ends in REFERENCE:
        for order, sizes in SIZES.items():
            for h in sizes:
                rec = record(ends, order, h)
                assert len(np.unique(rec.tets)) == len(rec.nodes)
                ref = skfem_modes(mesh_of(rec), order, ends)
                diff = max(abs(a - b) / b for a, b in zip(rec.f, ref))
                worst = max(worst, diff)
                print(f"  {ends} order {order} h {h}: {len(rec.tets)} tetrahedra, difference {diff:.2e}")
    print(f"  largest difference {worst:.2e}: {'met' if worst <= 1e-9 else 'NOT met'}")
    return worst <= 1e-9


def check_b(levels):
    print("(b) the coarsest mesh split uniformly (8 per tetrahedron), the engine and scikit-fem on every level")
    met = True
    for ends in REFERENCE:
        for order in SIZES:
            mesh = mesh_of(record(ends, order, SIZES[order][0]))
            errs = []
            for level in range(levels + 1):
                t0 = time.time()
                f, rounding, warns = engine_modes(mesh, order, ends)
                seconds = time.time() - t0
                diff = max(abs(a - b) / b for a, b in zip(f, skfem_modes(mesh, order, ends)))
                errs.append(errors(f, ends))
                print(f"  {ends} order {order} level {level}: {mesh.t.shape[1]} tetrahedra, errors {fmt(errs[-1])}, "
                      f"rounding max {max(rounding):.1e}, engine against scikit-fem {diff:.1e}, warnings {warns}, "
                      f"{seconds:.1f} s")
                if level < levels:
                    mesh = mesh.refined()
            pairs = [orders(errs[i], errs[i + 1], 2.0) for i in range(levels)]
            registered = pairs[1] if levels >= 2 else pairs[-1]
            ok = min(registered) >= GATE[order]
            met &= ok
            print("  orders " + ", ".join(f"{i}-{i + 1} {fmt(o, '.3f')}" for i, o in enumerate(pairs))
                  + f"; levels 1-2 against {GATE[order]}: {'met' if ok else 'NOT met'}")
    return met


def check_c():
    print("(c) the engine at the mesher's finer pair, with the registered rounding floor")
    for ends in REFERENCE:
        for order, (h1, h2) in FINER.items():
            r1, r2 = record(ends, order, h1), record(ends, order, h2)
            e1, e2 = errors(r1.f, ends), errors(r2.f, ends)
            above = all(e1[k] > 100 * r1.rounding[k] and e2[k] > 100 * r2.rounding[k] for k in range(3))
            o = orders(e1, e2, h1 / h2)
            print(f"  {ends} order {order}: h {h1} ({len(r1.tets)} tetrahedra) errors {fmt(e1)}, h {h2} "
                  f"({len(r2.tets)}) errors {fmt(e2)}; orders {fmt(o, '.3f')} against {GATE[order]}: "
                  f"{'met' if min(o) >= GATE[order] else 'NOT met'}; above the floor: {above}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("checks", nargs="*", help="any of a, b and c (default all three)")
    parser.add_argument("--levels", type=int, default=3, help="refinements in (b), at least 2 (default 3)")
    args = parser.parse_args()
    args.checks = args.checks or ["a", "b", "c"]
    if not set(args.checks) <= {"a", "b", "c"}:
        parser.error("checks are a, b and c")
    if "a" in args.checks:
        check_a()
    if "b" in args.checks:
        check_b(max(args.levels, 2))
    if "c" in args.checks:
        check_c()


if __name__ == "__main__":
    main()
