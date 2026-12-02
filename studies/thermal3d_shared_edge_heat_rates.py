# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady heat: how the per-name heat rate depends on the order of two fixed faces that share an edge.

``Thermal3DRunResult.heat_rates_by_boundary`` sums the nodal reaction heat rate over the nodes of each
``prescribed_temperature`` name, in document order, and gives a node that two names fix to the first
of them. The sum over the names is the outward heat rate, whatever the order. One name's value is not:
it carries the whole reaction of the nodes it shares with a later name. This script measures that on

- S: a unit cube, k = 1 W/(m K), Q = 1 W/m^3, ``x0`` and ``z0`` at 300 K, the other faces insulated.
  By symmetry each face takes 0.5 W out (reaction -0.5 W). ``galerkin.box_mesh`` n = 4, 8, 16, the
  result's post-processing called with the two orders.
- K: the same cube as a public ``thermal.steady3d`` document (the meshloom route), in both JSON key
  orders, at element sizes 0.25, 0.125 and 0.0625 m: the document's key order, the order the run
  walks, ``summary()``, the saved ``summary.json`` read back, and (``--studio``) the values of
  Studio's 3D heat run and the rows its values table shows.
- A: the box 1 x 1 x 0.5 m (thin in z), otherwise as S: not symmetric, so an equal split of the shared
  nodes is not exact. The reference is the double sine series of the x-z problem with its inner sum in
  closed form (``box_series``): x0 -0.1352077035 W and z0 -0.3647922965 W. ``box_mesh`` n = 4 to 32,
  and as a ``thermal.steady3d`` document at the sizes of K (KA).
- L: an L-shaped body whose two fixed faces meet at a re-entrant edge (the solid's angle 270 deg):
  [0, 2]^3 m with the void box [1, 2] x [0, 2] x [1, 2], ``cut.x0`` and ``cut.z0`` at 300 K,
  Q = 1 W/m^3 (6 W). Symmetric in x <-> z, so each face takes 3 W.
- C1-C3, faces that share no node or a single fixed name: a 1D slab k A dT / L, a uniform temperature
  (zero heat rate) and one face taking the whole source.

Each table separates the total error (the sum over the names against the source) from the error of
each name. "Edge" is the sum of the reaction over the nodes both names fix; swapping the order moves
exactly that amount from one name to the other. "Split" is the order-independent diagnostic that
gives each name half of the shared nodes' reaction; "consistent" integrates the consistent boundary flux
over each name's own triangles (``consistent_rates``). Neither is what the product reports.

Run from the repository root in the pinned environment of docs/development.md:
``python studies/thermal3d_shared_edge_heat_rates.py`` (about a minute on one core; ``--quick`` runs
the coarser sizes only; ``--studio`` adds Studio's run route and needs the studio extra, meshloom's
kernel and Node; ``--json PATH`` writes the rows). It asserts nothing; ``tests/simcase/test_thermal3d_shared_edge_heat_rates.py`` holds the gates.
"""
import argparse
import copy
import json
import math
import os
import subprocess
import tempfile
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


# ----------------------------------------------------------------------------- documents

def cube_document(order, h, *, temperatures=None, source=1.0, size=(1.0, 1.0, 1.0), k=1.0):
    """A box domain of one material on the meshloom route; ``order`` is the JSON order of the fixed names."""
    temperatures = temperatures or {name: 300.0 for name in order}
    lx, ly, lz = size
    heat = {"type": "thermal.steady3d",
            "prescribed_temperature": {name: f"{temperatures[name]!r} K" for name in order}}
    if source:
        heat["heat_source_density"] = f"{source!r} W/m^3"
    return {"openphysics": "0.3", "name": "shared edge",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": lx, "ymin": 0, "ymax": ly, "zmin": 0, "zmax": lz},
                "background": {"material": "solid"}, "features": []}}},
            "materials": {"solid": {"thermal_conductivity": f"{k!r} W/(m K)"}},
            "physics": {"heat": heat},
            "mesh": {"element_size": f"{h!r} m"}}


def ell_document(order, h):
    """L: [0, 2]^3 m less the void box [1, 2] x [0, 2] x [1, 2]; the two faces of the re-entrant edge fixed."""
    data = cube_document(order, h, size=(2.0, 2.0, 2.0))
    data["name"] = "re-entrant edge"
    data["geometry"]["components"]["c"]["features"] = [
        {"name": "cut", "type": "box", "xmin": 1, "xmax": 2, "ymin": 0, "ymax": 2, "zmin": 1, "zmax": 2,
         "material": None}]
    return data


# ----------------------------------------------------------------------------- measurements

def shared_reaction(reaction, by_key, a, b):
    shared = np.intersect1d(np.asarray(by_key[a]), np.asarray(by_key[b]))
    return float(np.asarray(reaction)[shared].sum()), int(len(shared))


def consistent_rates(nodes, faces_by_key, reaction):
    """A candidate, not the product: the consistent boundary flux q_h (P1 on the fixed faces, the boundary
    mass matrix M q = r of the nodal reactions, solved once on all fixed faces together), integrated over
    each name's own triangles. Order-free; the names sum to the summed reaction because sum_i phi_i = 1."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    faces = np.concatenate([np.asarray(f, dtype=int).reshape(-1, 3) for f in faces_by_key.values()])
    ids, local = np.unique(faces, return_inverse=True)
    local = local.reshape(-1, 3)
    p = np.asarray(nodes)[faces]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    block = (np.ones((3, 3)) + np.eye(3)) / 12.0
    rows = np.repeat(local, 3, axis=1).ravel()
    cols = np.tile(local, (1, 3)).ravel()
    vals = (area[:, None, None] * block[None]).ravel()
    mass = coo_matrix((vals, (rows, cols)), shape=(len(ids), len(ids))).tocsc()
    q = spsolve(mass, np.asarray(reaction)[ids])
    out, start = {}, 0
    for key, f in faces_by_key.items():
        count = len(np.asarray(f).reshape(-1, 3))
        out[key] = float((area[start:start + count] / 3.0 * q[local[start:start + count]].sum(axis=1)).sum())
        start += count
    return out


def rows_for(label, size, order, rates, edge, n_shared, exact_each, exact_total, consistent=None):
    """One row per order: the names in walk order, their values, their errors, the total error."""
    total = sum(rates.values())
    a, b = order
    own = {name: rates[name] - (edge if name == a else 0.0) for name in order}
    split = {name: own[name] + 0.5 * edge for name in order}
    return {"case": label, "size": size, "order": list(order), "rates": rates, "total": total,
            "total_error": total - exact_total,
            "relative_total_error": abs(total - exact_total) / max(abs(exact_total), *map(abs, exact_each.values())),
            "face_error": {n: rates[n] - exact_each[n] for n in order},
            "relative_face_error": {n: abs(rates[n] - exact_each[n]) / abs(exact_each[n]) for n in order},
            "edge": edge, "shared_nodes": n_shared,
            "split": split, "split_error": {n: split[n] - exact_each[n] for n in order},
            "consistent": consistent,
            "consistent_error": None if consistent is None else {n: consistent[n] - exact_each[n] for n in order}}


def box_series(a, b, q=1.0, ly=1.0, terms=2_000_000):
    """W out of x0 and z0 of the box [0, a] x [0, ly] x [0, b], k = 1, Q = q, x0 and z0 held at one temperature,
    the other faces insulated: T depends on x and z only, T = sum c_mn sin(alpha_m x) sin(beta_n z) with
    alpha_m = (2m+1) pi / (2a), beta_n = (2n+1) pi / (2b); summing the inner series in closed form,
    Q_x0 = ly sum_n 2 q tanh(a beta_n) / (b beta_n^3) and Q_z0 the same with a, b swapped. The tails are
    below 1e-14 W at 2e6 terms; Q_x0 + Q_z0 = q a b ly."""
    n = np.arange(terms)
    beta, alpha = (2 * n + 1) * np.pi / (2 * b), (2 * n + 1) * np.pi / (2 * a)
    return (float(ly * np.sum(2 * q * np.tanh(a * beta) / (b * beta ** 3))),
            float(ly * np.sum(2 * q * np.tanh(b * alpha) / (a * alpha ** 3))))


def structured(ns=(4, 8, 16), lz=1.0, label="S box_mesh"):
    """S: the post-processing of the run result itself, called with the two orders on one solution."""
    from galerkin import box_mesh
    from galerkin.kernels import dirichlet_from_faces
    from galerkin.thermal3d import solve_steady_heat_3d
    from simcase.thermal3d import Thermal3DRunResult
    out = []
    qx, qz = box_series(1.0, lz)
    for n in ns:
        mesh = box_mesh(1.0, 1.0, lz, n, n, max(1, round(n * lz)))
        fixed = dirichlet_from_faces(mesh, {"x0": 300.0, "z0": 300.0})
        heat = solve_steady_heat_3d(mesh, thermal_conductivity=1.0, heat_source_density=1.0,
                                    prescribed_temperature=fixed)
        for order in (("x0", "z0"), ("z0", "x0")):
            by_key = {k: np.unique(mesh.boundary[k]) for k in order}
            rates = Thermal3DRunResult.heat_rates_by_boundary(SimpleNamespace(solution=heat, by_key=by_key))
            edge, n_shared = shared_reaction(heat.reaction_heat_rate, by_key, *order)
            consistent = consistent_rates(mesh.nodes, {k: mesh.tagged_faces[k] for k in order}, heat.reaction_heat_rate)
            out.append(rows_for(label, n, order, rates, edge, n_shared, {"x0": -qx, "z0": -qz}, -lz, consistent))
    return out


def through_the_kind(make, sizes, orders, exact_each, exact_total, label, tmp):
    """K and L: ``simcase.run`` on the JSON text of the document, its summary and the saved summary.json."""
    from simcase import Document, run
    out = []
    for h in sizes:
        for order in orders:
            text = json.dumps(make(order, h))
            path = Path(tmp) / "doc.json"
            path.write_text(text, encoding="utf-8")
            t0 = time.perf_counter()
            result = run(Document.load(path), verbose=False)
            seconds = time.perf_counter() - t0
            summary = result.summary()
            outdir = Path(tempfile.mkdtemp(dir=tmp)) / "out"
            saved = json.loads((result.save(outdir) / "summary.json").read_text(encoding="utf-8"))
            rates = result.heat_rates_by_boundary()
            edge, n_shared = shared_reaction(result.reaction_heat_rate, result.by_key, *order)
            from simcase.thermal3d_natural import selection_faces
            faces = {k: selection_faces(result.doc, result.mesh, result.built, k) for k in order}
            consistent = consistent_rates(result.mesh.nodes, faces, result.reaction_heat_rate)
            row = rows_for(label, h, order, rates, edge, n_shared, exact_each, exact_total, consistent)
            row.update({
                "route": result.route, "tetrahedra": int(result.mesh.num_tets), "seconds": round(seconds, 2),
                "json_order": list(json.loads(text)["physics"]["heat"]["prescribed_temperature"]),
                "walk_order": list(result.by_key),
                "summary_order": list(summary["reaction_heat_rate_by_boundary"]),
                "saved_order": list(saved["reaction_heat_rate_by_boundary"]),
                "saved_equals_summary": saved["reaction_heat_rate_by_boundary"]
                == summary["reaction_heat_rate_by_boundary"],
                "summary_equals_rates": all(summary["reaction_heat_rate_by_boundary"][k]["value"] == v
                                            for k, v in rates.items()),
                "outward_reaction_heat_rate": summary["outward_reaction_heat_rate"]["value"],
                "generated_heat_rate": summary["generated_heat_rate"]["value"]})
            out.append(row)
    return out


def controls(tmp):
    """C1-C3: no shared node, or one name; through the kind (meshloom route) and in both orders."""
    from simcase import Document, run
    out = []

    def measure(label, data):
        path = Path(tmp) / "control.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        result = run(Document.load(path), verbose=False)
        return result, result.summary()

    # C1: a slab 0.5 m thick (x), 2 m x 1.5 m, k = 3 W/(m K), 310 K on x0 and 300 K on x1: 180 W
    exact = 3.0 * (2.0 * 1.5) * 10.0 / 0.5
    for order in (("x0", "x1"), ("x1", "x0")):
        for h in (0.25, 0.125):
            data = cube_document(order, h, temperatures={"x0": 310.0, "x1": 300.0}, source=None,
                                 size=(0.5, 2.0, 1.5), k=3.0)
            result, summary = measure("C1", data)
            rates = result.heat_rates_by_boundary()
            edge, n_shared = shared_reaction(result.reaction_heat_rate, result.by_key, *order)
            out.append(rows_for("C1 slab k A dT/L", h, order, rates, edge, n_shared,
                                {"x0": exact, "x1": -exact}, 0.0))
    # C2: no source, x0 and z0 (sharing an edge) at 300 K: the temperature is 300 K and every rate is 0
    for order in (("x0", "z0"), ("z0", "x0")):
        result, summary = measure("C2", cube_document(order, 0.25, source=None))
        rates = result.heat_rates_by_boundary()
        out.append({"case": "C2 uniform temperature", "size": 0.25, "order": list(order), "rates": rates,
                    "total": sum(rates.values()),
                    "max_abs_reaction": float(np.max(np.abs(result.reaction_heat_rate))),
                    "max_abs_temperature_change": float(np.max(np.abs(result.temperature - 300.0)))})
    # C3: Q = 1 W/m^3 and z0 alone at 300 K: z0 takes the whole 1 W
    for h in (0.25, 0.125):
        result, summary = measure("C3", cube_document(("z0",), h))
        rates = result.heat_rates_by_boundary()
        out.append({"case": "C3 one face takes all", "size": h, "order": ["z0"], "rates": rates,
                    "total": rates["z0"], "total_error": rates["z0"] + 1.0,
                    "relative_total_error": abs(rates["z0"] + 1.0)})
    return out


# ----------------------------------------------------------------------------- Studio

def studio(h=0.25):
    """The cube in both orders through ``POST /api/model3d/run``: the values and the rows Studio shows."""
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    client = TestClient(app)
    out = []
    try:
        for order in (("x0", "z0"), ("z0", "x0")):
            reply = client.post("/api/model3d/run", json={"doc": cube_document(order, h)})
            reply.raise_for_status()
            run_id = reply.json()["run"]
            t0 = time.monotonic()
            while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
                if time.monotonic() - t0 > 300:
                    raise TimeoutError(status)
                time.sleep(0.05)
            if status["status"] != "done":
                raise RuntimeError(status)
            values = client.get(f"/api/model3d/runs/{run_id}/values").json()
            result = model3d_api.runs.get(run_id).result
            out.append({"order": list(order), "route": status["route"],
                        "values_order": list(values["heat_rate_by_selection"]),
                        "values": {k: v["value"] for k, v in values["heat_rate_by_selection"].items()},
                        "values_equal_kind": {k: v["value"] for k, v in values["heat_rate_by_selection"].items()}
                        == result.heat_rates_by_boundary(),
                        "rows": shown_rows(values)})
    finally:
        model3d_api.runs.shutdown()
        model3d_api.jobs.shutdown()
    return out


def shown_rows(values):
    """The heat-rate rows of Studio's values table (``valuesRows`` of workspace-model3d.mjs, run by Node)."""
    module = (ROOT / "packages/simcase/src/simcase/studio/static/workspace-model3d.mjs").as_uri()
    script = (f"import({json.dumps(module)}).then(M=>{{const v=JSON.parse(process.argv[1]);"
              "console.log(JSON.stringify(M.valuesRows(v,'m').filter(r=>r[0].startsWith('Heat rate'))));})")
    done = subprocess.run(["node", "-e", script, json.dumps(values)], capture_output=True, text=True,
                          encoding="utf-8", check=True)
    return json.loads(done.stdout)


# ----------------------------------------------------------------------------- report

def orders(values):
    """The observed order between consecutive sizes (each size half the one before)."""
    return [math.log2(abs(a) / abs(b)) for a, b in zip(values[:-1], values[1:])]


def worst(r, kind):
    """The larger relative error of the two names under an order-free split (``split`` or ``consistent``)."""
    return max(abs(r[f"{kind}_error"][n] / (r[kind][n] - r[f"{kind}_error"][n])) for n in r["order"])


def print_table(rows, title):
    print(f"\n{title}")
    print("| size | order | |first| | |second| | e(first) | e(second) | total error | edge | split e | consistent e |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        a, b = r["order"]
        print(f"| {r['size']} | {a}, {b} | {abs(r['rates'][a]):.5f} | {abs(r['rates'][b]):.5f} | "
              f"{r['relative_face_error'][a]:.2e} | {r['relative_face_error'][b]:.2e} | "
              f"{r['relative_total_error']:.1e} | {abs(r['edge']):.3e} ({r['shared_nodes']} nodes) | "
              f"{worst(r, 'split'):.2e} | {worst(r, 'consistent'):.2e} |")
    first = [r for r in rows if r["order"] == rows[0]["order"]]
    swapped = [r for r in rows if r["order"] != rows[0]["order"]]
    print("edge order between sizes:", ", ".join(f"{p:.2f}" for p in orders([r["edge"] for r in first])))
    between = all(r1["face_error"][n] * r2["face_error"][n] <= 0
                  for r1, r2 in zip(first, swapped) for n in r1["order"])
    print("each name's true value between its two orders' values, at every size:", between)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--studio", action="store_true", help="also run Studio's 3D heat run route (needs Node)")
    parser.add_argument("--json", type=Path, help="write every row to this file")
    parser.add_argument("--quick", action="store_true", help="the two coarser sizes only")
    args = parser.parse_args(argv)
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    report = {}
    with tempfile.TemporaryDirectory() as tmp:
        report["S"] = structured((4, 8) if args.quick else (4, 8, 16))
        print_table(report["S"], "S: galerkin.box_mesh, x0 and z0 at 300 K, Q = 1 W/m^3 (each face -0.5 W)")
        report["A"] = structured((4, 8) if args.quick else (4, 8, 16, 32), lz=0.5, label="A box_mesh 1 x 1 x 0.5")
        qx, qz = box_series(1.0, 0.5)
        print_table(report["A"], f"A: box 1 x 1 x 0.5 m (z), x0 and z0 at 300 K, Q = 1 W/m^3: series "
                                 f"x0 -{qx:.10f} W, z0 -{qz:.10f} W")
        sizes = (0.25, 0.125) if args.quick else (0.25, 0.125, 0.0625)
        report["K"] = through_the_kind(cube_document, sizes, (("x0", "z0"), ("z0", "x0")),
                                       {"x0": -0.5, "z0": -0.5}, -1.0, "K thermal.steady3d", tmp)
        print_table(report["K"], "K: the same cube as a thermal.steady3d document (meshloom route)")
        report["KA"] = through_the_kind(lambda order, h: cube_document(order, h, size=(1.0, 1.0, 0.5)), sizes,
                                        (("x0", "z0"), ("z0", "x0")), {"x0": -qx, "z0": -qz}, -0.5,
                                        "KA thermal.steady3d 1 x 1 x 0.5", tmp)
        print_table(report["KA"], "KA: box A as a thermal.steady3d document (meshloom route)")
        for r in report["K"] + report["KA"]:
            print(f"  h {r['size']} json {r['json_order']} walk {r['walk_order']} summary {r['summary_order']} "
                  f"saved {r['saved_order']} saved==summary {r['saved_equals_summary']} "
                  f"outward {r['outward_reaction_heat_rate']:.15g} W ({r['tetrahedra']} tetrahedra, {r['seconds']} s)")
        l_sizes = (0.5, 0.25) if args.quick else (0.5, 0.25, 0.125, 0.0625)
        report["L"] = through_the_kind(ell_document, l_sizes, (("cut.x0", "cut.z0"), ("cut.z0", "cut.x0")),
                                       {"cut.x0": -3.0, "cut.z0": -3.0}, -6.0, "L re-entrant edge", tmp)
        print_table(report["L"], "L: re-entrant edge, cut.x0 and cut.z0 at 300 K, 6 W (each face -3 W)")
        report["C"] = controls(tmp)
        print("\nC: controls")
        for r in report["C"]:
            print(" ", json.dumps(r, default=float))
    if args.studio:
        report["Studio"] = studio()
        print("\nStudio: POST /api/model3d/run at h = 0.25 m")
        for r in report["Studio"]:
            print(" ", json.dumps(r))
    if args.json:
        args.json.write_text(json.dumps(report, indent=1, default=float) + "\n", encoding="utf-8")
    return report


if __name__ == "__main__":
    main()
