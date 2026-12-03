# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D thermoelasticity: the reaction force per support when two supports hold the same (node, component).

``reaction_force_by_support`` of ``mechanics.thermoelastic3d`` sums the nodal reaction over the
(node, component) pairs each support owns, and a pair that two supports hold belongs to the first of
them in document order (``simcase.mechanics3d.support_inputs``). This script measures how much one
support's force depends on that order. For each case it reports

- "now": the product's value with the supports in each of the two key orders (they differ by exactly
  the reaction of the shared pairs);
- "split": order-free rules for comparison only, not what the run reports: the shared pairs' reaction
  halved between the supports, and the consistent boundary traction (per component, the P1 field t on
  the faces of the supports that hold that component, M t = r with the boundary mass matrix, integrated
  over each support's faces; the rule ``simcase.thermal3d.heat_rates_by_name`` uses for heat).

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
    """The order-free comparison rules: {"halved": {key: F}, "traction": {key: F}} (N, 3-vectors)."""
    from simcase.thermal3d import heat_rates_by_name
    reaction = np.asarray(result.solid.reaction_force, dtype=float)
    held, axes = holds(result)
    count = {}
    for pairs in held.values():
        for p in pairs:
            count[p] = count.get(p, 0) + 1
    halved = {k: np.zeros(3) for k in held}
    for key, pairs in held.items():
        for n, c in pairs:
            halved[key][c] += reaction[n, c] / count[(n, c)]
    traction = {k: np.zeros(3) for k in held}
    for c in range(3):
        keys = [k for k, comps in axes.items() if c in comps]
        if not keys:
            continue
        faces = {k: faces_of(result, k) for k in keys}
        nodes = {k: np.unique(faces[k]) for k in keys}
        for key, value in heat_rates_by_name(result.mesh.nodes, faces, nodes, reaction[:, c]).items():
            traction[key][c] = value
    return {"halved": halved, "traction": traction}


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
           "written": {k: vec(v) for k, v in a.items()}, "swapped": {k: vec(v) for k, v in b.items()},
           "halved": {k: vec(v) for k, v in rules["halved"].items()},
           "traction": {k: vec(v) for k, v in rules["traction"].items()},
           "total": vec(sum(a.values())), "shared": vec(edge), "shared_pairs": pairs,
           "order_difference": {k: float(np.max(np.abs(a[k] - b[k])) / F0) for k in a}}
    if exact is not None:
        for label in ("written", "swapped", "halved", "traction"):
            row[f"error_{label}"] = {k: float(np.max(np.abs(np.array(row[label][k]) - exact[k]))) for k in exact}
    if name == "S":
        for label in ("written", "swapped", "halved", "traction"):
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


# ----------------------------------------------------------------------------- printing

def fmt(v):
    return "[" + ", ".join(f"{x:+.4f}" for x in v) + "]"


def print_case(rows):
    name = rows[0]["case"]
    print(f"\n{name}: supports {list(rows[0]['written'])} (forces / F0; F0 = {F0:.3g} N)")
    for r in rows:
        print(f"  h {r['size']} m, {r['tetrahedra']} tetrahedra, {r['shared_pairs']} shared pairs, "
              f"shared reaction {fmt(r['shared'])}, total {fmt(r['total'])} ({r['seconds']} s)")
        for k in r["written"]:
            line = (f"    {k:8s} written {fmt(r['written'][k])}  swapped {fmt(r['swapped'][k])}  "
                    f"halved {fmt(r['halved'][k])}  traction {fmt(r['traction'][k])}")
            if "error_written" in r:
                line += ("  errors w/s/h/t " + "/".join(f"{r[f'error_{x}'][k]:.1e}"
                                                         for x in ("written", "swapped", "halved", "traction")))
            print(line)
        if "symmetry_written" in r:
            for x in ("written", "swapped", "halved", "traction"):
                s = r[f"symmetry_{x}"]
                print(f"    symmetry {x:8s} x0.Fx - z0.Fz {s['x0.Fx - z0.Fz']:+.2e}, max |Fy| {s['max |Fy|']:.1e}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--quick", action="store_true", help="the two coarser sizes only")
    parser.add_argument("--json", help="write the rows to this path")
    args = parser.parse_args(argv)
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
