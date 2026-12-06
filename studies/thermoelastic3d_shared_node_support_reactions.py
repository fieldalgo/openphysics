# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D thermoelasticity: the reaction force per support when two supports hold the same (node, component).

``reaction_force_by_support`` of ``mechanics.thermoelastic3d`` reads each component over the supports
that hold it (``simcase.mechanics3d.support_forces``, since result format v3): a support that shares no
held (node, component) with another gets the nodal reaction summed over its nodes, and supports that
share pairs are split by the consistent boundary traction (per component, the P1 field t on their faces
whose boundary mass matrix gives the nodal reaction, M t = r, integrated over each support's faces; the
rule ``simcase.thermal3d.heat_rates_by_name`` uses for heat). Before v3 a shared pair counted under the
first support in document order. For each case this script reports

- "now": the product's value, run with the supports in each of the two key orders (it must not depend
  on them);
- "before v3": the earlier rule, with the support's key first and second (they differ by exactly the
  reaction of the shared pairs);
- "halved": the shared pairs' reaction halved between the supports (an order-free rule, for comparison
  only).

Every case loads the body by a uniform temperature rise alone (no body force, no traction), so the
supports' forces sum to zero. One material: E = 100 GPa, nu = 0.3, alpha = 10 ppm/K, k = 1 W/(m K);
400 K on z1 and no heat source give a uniform 400 K against a stress-free 300 K. The force scale
F0 = E alpha dT x 1 m^2 = 1e8 N; every error below is relative to F0.

Cases (a unit cube on the meshloom route unless said otherwise):

- P: the bottom face split in two coplanar halves by two box features (``pad`` x in [0, 0.5] and
  ``rest`` x in [0.5, 1], both z in [0, 0.5], of the same material), rollers on ``pad.z0``, ``rest.z0``
  (z), ``z1`` (z), ``x0`` (x) and ``y0`` (y). The stress is uniform, sigma_zz = -E alpha dT and the
  rest 0, which P1 elements represent exactly, so each half carries +F0 / 2 in z and ``z1`` -F0. The
  two halves share the nodes of the line x = 0.5, z = 0 in their z component.
- S: ``x0`` and ``z0`` fixed, the rest free. No closed form; by the mirror y -> 1 - y each support's
  F_y is 0, and by x <-> z, x0's F_x equals z0's F_z. The two share the edge x = z = 0 in all three
  components.
- D: the documentation's support pattern, ``z0`` fixed with ``x0`` and ``y0`` rollers. ``z0`` and ``x0``
  share the bottom edge of x0 in x, ``z0`` and ``y0`` that of y0 in y. No closed form.
- C1: no shared pair: rollers on ``x0`` and ``x1`` (x), ``y0`` (y), ``z0`` (z). sigma_xx = -E alpha dT:
  x0 +F0 and x1 -F0 in x, exactly.
- C2: no temperature rise (stress-free 400 K): every force 0.
- C3: P with ``z0`` as one roller: +F0 in z.

Run from the repository root in the pinned environment of docs/development.md:
``python studies/thermoelastic3d_shared_node_support_reactions.py`` (a few minutes on one core;
``--quick`` runs the two coarser sizes only; ``--json PATH`` writes the rows). It asserts nothing;
``tests/simcase/test_thermoelastic3d_shared_node_support_reactions.py`` holds the gates.

``--convergence`` (about 15 minutes) runs S and D at eleven sizes from 0.25 to 0.035 m and reports x0 Fx:
the product's value, the P1 stress integral -int sigma_xx dA over x0, z0's x force by strips in x (the
same traction split, so the strips sum to -x0 Fx), and up to 0.0625 m an independent scikit-fem P2
solution on the same tetrahedra (galerkin's ``crosscheck`` extra): its stress integral over x0, which
uses no split rule, and its nodal reaction with the x dofs x0 and z0 share counted under either support.
"""
import argparse
import json
import time

import numpy as np

E, NU, ALPHA, DT = 100e9, 0.3, 10e-6, 100.0
F0 = E * ALPHA * DT                                  # N, over 1 m^2
SIZES = (0.25, 0.125, 0.0625)


# ----------------------------------------------------------------------------- documents

def document(supports, h, *, features=(), rise=DT):
    """A unit cube of one material, uniform 400 K, stress-free at 400 K - ``rise``; ``supports`` in JSON order."""
    return {"openphysics": "0.3", "name": "shared support nodes",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
                "background": {"material": "solid"}, "features": list(features)}}},
            "materials": {"solid": {"thermal_conductivity": "1 W/(m K)", "youngs_modulus": f"{E!r} Pa",
                                    "poisson_ratio": NU, "linear_expansion_coefficient": f"{ALPHA!r} 1/K"}},
            "physics": {"stress": {"type": "mechanics.thermoelastic3d",
                                   "stress_free_temperature": f"{400.0 - rise!r} K",
                                   "prescribed_temperature": {"z1": "400 K"},
                                   "supports": dict(supports)}},
            "mesh": {"element_size": f"{h!r} m"}}


HALVES = [{"name": "pad", "type": "box", "xmin": 0, "xmax": 0.5, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 0.5,
           "material": "solid"},
          {"name": "rest", "type": "box", "xmin": 0.5, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 0.5,
           "material": "solid"}]

CASES = {
    # name: (supports in the written order, features, exact {support: [Fx, Fy, Fz] / F0} or None)
    "P": ([("pad.z0", "roller"), ("rest.z0", "roller"), ("z1", "roller"), ("x0", "roller"), ("y0", "roller")],
          HALVES, {"pad.z0": [0, 0, 0.5], "rest.z0": [0, 0, 0.5], "z1": [0, 0, -1], "x0": [0, 0, 0],
                   "y0": [0, 0, 0]}),
    "S": ([("x0", "fixed"), ("z0", "fixed")], (), None),
    "D": ([("z0", "fixed"), ("x0", "roller"), ("y0", "roller")], (), None),
}


# ----------------------------------------------------------------------------- reading one run

def faces_of(result, key):
    from simcase.thermal3d_natural import selection_faces
    if result.built is None:
        return selection_faces(result.doc, result.mesh, None, key)
    return selection_faces(result.doc, result.built.mesh, result.built, key)


def holds(result):
    """{support: (node, component) pairs it holds}, every pair, not only the ones it owns."""
    from simcase.mechanics3d import support_inputs
    _fixed, _owned, axes = support_inputs(result.doc, result.mesh, result.built)
    return {key: {(n, c) for n in np.unique(faces_of(result, key)).tolist() for c in comps}
            for key, comps in axes.items()}, axes


def splits(result):
    """The rules other than the product's: {"first": {key: F}, "second": {key: F}, "halved": {key: F}} (N).
    "first" gives every shared pair to each support that holds it, "second" to none of them: for two
    supports that share pairs, the earlier rule with the support's key first or second."""
    reaction = np.asarray(result.solid.reaction_force, dtype=float)
    held, _axes = holds(result)
    count = {}
    for pairs in held.values():
        for p in pairs:
            count[p] = count.get(p, 0) + 1
    out = {label: {k: np.zeros(3) for k in held} for label in ("first", "second", "halved")}
    for key, pairs in held.items():
        for n, c in pairs:
            out["first"][key][c] += reaction[n, c]
            out["halved"][key][c] += reaction[n, c] / count[(n, c)]
            if count[(n, c)] == 1:
                out["second"][key][c] += reaction[n, c]
    return out


def shared(result):
    """N: the reaction summed over the pairs at least two supports hold, per component."""
    reaction = np.asarray(result.solid.reaction_force, dtype=float)
    held, _axes = holds(result)
    count = {}
    for pairs in held.values():
        for p in pairs:
            count[p] = count.get(p, 0) + 1
    out = np.zeros(3)
    for (n, c), k in count.items():
        if k > 1:
            out[c] += reaction[n, c]
    return out, sum(1 for k in count.values() if k > 1)


def solve(supports, h, features=(), rise=DT):
    from simcase import Document, run
    t0 = time.perf_counter()
    result = run(Document.from_dict(json.loads(json.dumps(document(supports, h, features=features, rise=rise)))),
                 verbose=False)
    return result, time.perf_counter() - t0


def vec(v):
    return [float(x) for x in np.asarray(v) / F0]


def measure(name, h):
    supports, features, exact = CASES[name]
    written, written_time = solve(supports, h, features)
    swapped, _ = solve(list(reversed(supports)), h, features)
    assert np.array_equal(written.mesh.nodes, swapped.mesh.nodes), (name, h, "the two orders meshed differently")
    a, b = written.reaction_force_by_support(), swapped.reaction_force_by_support()
    rules = splits(written)
    edge, pairs = shared(written)
    row = {"case": name, "size": h, "tetrahedra": int(written.mesh.num_tets), "seconds": round(written_time, 2),
           "now": {k: vec(v) for k, v in a.items()},
           "order_free": bool(set(a) == set(b) and all(np.array_equal(a[k], b[k]) for k in a)),
           **{label: {k: vec(v) for k, v in rules[label].items()} for label in ("first", "second", "halved")},
           "total": vec(sum(a.values())), "shared": vec(edge), "shared_pairs": pairs}
    if exact is not None:
        for label in ("now", "first", "second", "halved"):
            row[f"error_{label}"] = {k: float(np.max(np.abs(np.array(row[label][k]) - exact[k]))) for k in exact}
    if name == "S":
        for label in ("now", "halved"):
            f = row[label]
            row[f"symmetry_{label}"] = {"x0.Fx - z0.Fz": f["x0"][0] - f["z0"][2],
                                        "max |Fy|": max(abs(f["x0"][1]), abs(f["z0"][1]))}
    return row


def controls(h=0.25):
    rows = []
    c1 = [("x0", "roller"), ("x1", "roller"), ("y0", "roller"), ("z0", "roller")]
    for order in (c1, list(reversed(c1))):
        r, _ = solve(order, h)
        f = {k: vec(v) for k, v in r.reaction_force_by_support().items()}
        rows.append({"case": "C1", "order": [k for k, _ in order], "forces": f,
                     "error": max(abs(f["x0"][0] - 1), abs(f["x1"][0] + 1), *(abs(x) for x in f["y0"]),
                                  *(abs(x) for x in f["z0"])),
                     "shared_pairs": shared(r)[1]})
    r, _ = solve(CASES["P"][0], h, HALVES, rise=0.0)
    f = {k: vec(v) for k, v in r.reaction_force_by_support().items()}
    rows.append({"case": "C2", "forces": f, "max_abs": max(abs(x) for v in f.values() for x in v)})
    c3 = [("z0", "roller"), ("z1", "roller"), ("x0", "roller"), ("y0", "roller")]
    r, _ = solve(c3, h, HALVES)
    f = {k: vec(v) for k, v in r.reaction_force_by_support().items()}
    rows.append({"case": "C3", "forces": f, "error": abs(f["z0"][2] - 1), "shared_pairs": shared(r)[1]})
    return rows


# ----------------------------------------------------------------------------- convergence of S and D

CONVERGENCE_SIZES = (0.25, 0.2, 0.16, 0.125, 0.1, 0.08, 0.0625, 0.05, 0.045, 0.04, 0.035)
REFERENCE_SIZES = (0.25, 0.2, 0.16, 0.125, 0.1, 0.08, 0.0625)      # scikit-fem P2: 105k unknowns at 0.0625
STRIPS = ((0.0, 0.125), (0.125, 0.5), (0.5, 0.875), (0.875, 1.0))


def stress_integral(result, faces):
    """-int sigma_xx dA over boundary ``faces`` (x0 Fx from the P1 stress, constant per tetrahedron; no split)."""
    tets = np.asarray(result.mesh.tets)
    stress = np.asarray(result.solid.stress).reshape(len(tets), 3, 3)
    owner = {}
    for e, t in enumerate(tets):
        for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            owner[tuple(sorted(t[list(f)].tolist()))] = e
    p = np.asarray(result.mesh.nodes, dtype=float)
    area = 0.5 * np.linalg.norm(np.cross(p[faces[:, 1]] - p[faces[:, 0]], p[faces[:, 2]] - p[faces[:, 0]]), axis=1)
    sxx = np.array([stress[owner[tuple(sorted(f.tolist()))], 0, 0] for f in faces])
    return -float(sxx @ area)


def reference_p2(result, name):
    """scikit-fem (the ``crosscheck`` extra of galerkin) P2 on the same tetrahedra: x0 Fx / F0 from the stress
    integral, and from the nodal reaction with the x dofs x0 and z0 share counted under x0 or under z0."""
    from skfem import (
        Basis,
        ElementTetP2,
        ElementVector,
        FacetBasis,
        Functional,
        LinearForm,
        MeshTet,
        asm,
        condense,
    )
    from skfem import solve as fem_solve
    from skfem.helpers import sym_grad, trace
    from skfem.models.elasticity import lame_parameters, linear_elasticity
    lam, mu = lame_parameters(E, NU)
    beta = (3 * lam + 2 * mu) * ALPHA * DT

    @LinearForm
    def thermal(v, w):
        return beta * trace(sym_grad(v))

    @Functional
    def sxx(w):
        eps = sym_grad(w["u"])
        return 2 * mu * eps[0, 0] + lam * trace(eps) - beta

    mesh = MeshTet(np.asarray(result.mesh.nodes, dtype=float).T.copy(), np.asarray(result.mesh.tets).T.copy())
    element = ElementVector(ElementTetP2())
    basis = Basis(mesh, element, intorder=4)
    stiffness, load = asm(linear_elasticity(lam, mu), basis), asm(thermal, basis)
    planes = {"x0": 0, "y0": 1, "z0": 2}
    facets = {k: mesh.facets_satisfying(lambda x, a=a: np.isclose(x[a], 0), boundaries_only=True)
              for k, a in planes.items()}
    held = {"x0": (0,), "y0": (1,), "z0": (0, 1, 2)} if name == "D" else {"x0": (0, 1, 2), "z0": (0, 1, 2)}
    dofs = {k: {c: np.unique(basis.get_dofs(facets[k]).all([f"u^{c + 1}"])) for c in comps}
            for k, comps in held.items()}
    fixed = np.unique(np.concatenate([d for k in dofs for d in dofs[k].values()]))
    u = fem_solve(*condense(stiffness, load, D=fixed))
    reaction = stiffness @ u - load
    x0, edge = dofs["x0"][0], np.intersect1d(dofs["x0"][0], dofs["z0"][0])
    face_basis = FacetBasis(mesh, element, facets=facets["x0"], intorder=4)
    return {"p2_stress": -asm(sxx, face_basis, u=face_basis.interpolate(u)) / F0,
            "p2_edge_to_x0": float(reaction[x0].sum()) / F0,
            "p2_edge_to_z0": float(reaction[np.setdiff1d(x0, edge)].sum()) / F0,
            "p2_unknowns": int(stiffness.shape[0])}


def convergence(name, h, reference):
    """x0 Fx / F0 of S or D: the product's value, the P1 stress integral, z0's x force by strips in x
    (the same traction split, so the strips sum to -x0 Fx), and with ``reference`` the scikit-fem P2 values."""
    from simcase.thermal3d import heat_rates_by_name
    result, seconds = solve(CASES[name][0], h)
    p = np.asarray(result.mesh.nodes, dtype=float)
    x0, z0 = faces_of(result, "x0").reshape(-1, 3), faces_of(result, "z0").reshape(-1, 3)
    centre = p[z0].mean(axis=1)[:, 0]
    pieces = {"x0": x0, **{f"z0 x in [{a}, {b}]": z0[(centre >= a) & (centre < b if b < 1 else centre <= b)]
                          for a, b in STRIPS}}
    split = heat_rates_by_name(p, pieces, {k: np.unique(v) for k, v in pieces.items()},
                               np.asarray(result.solid.reaction_force, dtype=float)[:, 0])
    row = {"case": name, "size": h, "nodes": len(p), "seconds": round(seconds, 2),
           "now": float(result.reaction_force_by_support()["x0"][0]) / F0,
           "p1_stress": stress_integral(result, x0) / F0,
           "strips": {k: float(v) / F0 for k, v in split.items() if k != "x0"}}
    if reference:
        row.update(reference_p2(result, name))
    return row


# ----------------------------------------------------------------------------- printing

def fmt(v):
    return "[" + ", ".join(f"{x:+.4f}" for x in v) + "]"


def print_case(rows):
    name = rows[0]["case"]
    print(f"\n{name}: supports {list(rows[0]['now'])} (forces / F0; F0 = {F0:.3g} N)")
    for r in rows:
        print(f"  h {r['size']} m, {r['tetrahedra']} tetrahedra, {r['shared_pairs']} shared pairs, "
              f"shared reaction {fmt(r['shared'])}, total {fmt(r['total'])}, order-free {r['order_free']} "
              f"({r['seconds']} s)")
        for k in r["now"]:
            line = (f"    {k:8s} now {fmt(r['now'][k])}  before v3: first {fmt(r['first'][k])}  "
                    f"second {fmt(r['second'][k])}  halved {fmt(r['halved'][k])}")
            if "error_now" in r:
                line += ("  errors n/f/s/h " + "/".join(f"{r[f'error_{x}'][k]:.1e}"
                                                         for x in ("now", "first", "second", "halved")))
            print(line)
        if "symmetry_now" in r:
            for x in ("now", "halved"):
                s = r[f"symmetry_{x}"]
                print(f"    symmetry {x:8s} x0.Fx - z0.Fz {s['x0.Fx - z0.Fz']:+.2e}, max |Fy| {s['max |Fy|']:.1e}")


def print_convergence(rows):
    print(f"\n{rows[0]['case']}: x0 Fx / F0 by size; z0's x force by strips in x (they sum to -x0 Fx)")
    for r in rows:
        line = (f"  h {r['size']:<6} {r['nodes']:6d} nodes  now {r['now']:.5f}  P1 stress {r['p1_stress']:.5f}  "
                "strips " + " ".join(f"{v:+.5f}" for v in r["strips"].values()))
        if "p2_stress" in r:
            line += (f"  | P2 stress {r['p2_stress']:.5f}, edge to x0 {r['p2_edge_to_x0']:.5f}, "
                     f"to z0 {r['p2_edge_to_z0']:.5f}")
        print(line)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--quick", action="store_true", help="the two coarser sizes only")
    parser.add_argument("--json", help="write the rows to this path")
    parser.add_argument("--convergence", action="store_true",
                        help="S and D over eleven sizes with the scikit-fem P2 reference (about 15 min)")
    args = parser.parse_args(argv)
    if args.convergence:
        out = {}
        for name in ("D", "S"):
            out[name] = [convergence(name, h, h in REFERENCE_SIZES) for h in CONVERGENCE_SIZES]
            print_convergence(out[name])
        if args.json:
            with open(args.json, "w", encoding="utf-8") as f:
                json.dump(out, f, indent=1)
        return
    sizes = SIZES[:2] if args.quick else SIZES
    out = {}
    for name in CASES:
        out[name] = [measure(name, h) for h in sizes]
        print_case(out[name])
    out["controls"] = controls()
    print("\nControls (h = 0.25 m):")
    for r in out["controls"]:
        print("  " + json.dumps(r))
    if args.json:
        with open(args.json, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
