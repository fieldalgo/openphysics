# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady heat: the heat rate per fixed-temperature name when two fixed faces share an edge.

``reaction_heat_rate_by_boundary`` (``heat_rates_by_boundary()``, Studio's *Heat rate through* rows) is
read by ``simcase.thermal3d.heat_rates_by_name`` since result format v2: a name that shares no node with
another gets the nodal reaction summed over its nodes, and names that share nodes are split by the
consistent boundary heat flux. Before v2 a node that two names fix counted under the first name in
document order, so one name's value depended on the key order. This script measures, on each case,

- "now": the product's value, in both key orders (it must not depend on them);
- "first-name": the rule before v2, with the name read first and read second;
- "split": the shared nodes' reaction halved between the two names (a simple order-free rule,
  for comparison only).

Cases:

- S: a unit cube, k = 1 W/(m K), Q = 1 W/m^3, ``x0`` and ``z0`` at 300 K, the other faces insulated.
  By symmetry each face takes 0.5 W out (reaction -0.5 W). ``galerkin.box_mesh`` n = 4, 8, 16.
- A: the box 1 x 1 x 0.5 m (thin in z), otherwise as S. Not symmetric, so the split is not exact. The
  reference is the double sine series of the x-z problem with its inner sum in closed form
  (``box_series``): x0 -0.1352077035 W and z0 -0.3647922965 W. ``box_mesh`` n = 4 to 32.
- K and KA: S and A as public ``thermal.steady3d`` documents (the meshloom route), in both JSON key
  orders, at element sizes 0.25, 0.125 and 0.0625 m: the document's key order, the order the run walks,
  ``summary()`` and the saved ``summary.json`` read back.
- L: an L-shaped body whose two fixed faces meet at a re-entrant edge (the body's angle 270 deg):
  [0, 2]^3 m less the void box [1, 2] x [0, 2] x [1, 2], ``cut.x0`` and ``cut.z0`` at 300 K,
  Q = 1 W/m^3 (6 W). Symmetric in x <-> z, so each face takes 3 W.
- C1-C3, faces that share no node or one fixed name: a 1D slab k A dT / L, a uniform temperature
  (no heat) and one face taking the whole source.
- ``--studio``: the cube in both orders through Studio's ``POST /api/model3d/run``: its values, the
  rule they name, and the rows its values table shows (Node).

Each table separates the total error (the sum over the names against the source) from each name's
error. "Edge" is the reaction summed over the nodes both names fix.

Run from the repository root in the pinned environment of docs/development.md:
``python studies/thermal3d_shared_edge_heat_rates.py`` (about a minute on one core; ``--quick`` runs
the coarser sizes only; ``--json PATH`` writes the rows). It asserts nothing;
``tests/simcase/test_thermal3d_shared_edge_heat_rates.py`` holds the gates.
"""
import argparse
import json
import math
import os
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


# ----------------------------------------------------------------------------- documents and references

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


# ----------------------------------------------------------------------------- the rules

def first_name(reaction, nodes_by_key):
    """The rule before result format v2: a node two names fix counts under the first."""
    out, seen = {}, set()
    for key, nodes in nodes_by_key.items():
        mine = [n for n in np.unique(nodes).tolist() if n not in seen]
        seen.update(mine)
        out[key] = float(np.asarray(reaction)[mine].sum())
    return out


def edge_of(reaction, nodes_by_key, a, b):
    shared = np.intersect1d(np.asarray(nodes_by_key[a]), np.asarray(nodes_by_key[b]))
    return float(np.asarray(reaction)[shared].sum()), int(len(shared))


def row(label, size, names, now, swapped, reaction, nodes_by_key, exact, exact_total):
    """One case at one size: the product in both orders, the first-name rule both ways, the split."""
    a, b = names
    edge, n_shared = edge_of(reaction, nodes_by_key, a, b)
    first = {**first_name(reaction, nodes_by_key),
             **{b: first_name(reaction, {b: nodes_by_key[b], a: nodes_by_key[a]})[b]}}       # each read first
    second = {a: first[a] - edge, b: first[b] - edge}                                       # each read second
    split = {n: second[n] + 0.5 * edge for n in names}
    rel = lambda v: {n: abs(v[n] - exact[n]) / abs(exact[n]) for n in names}                # noqa: E731
    scale = max(abs(exact_total), *map(abs, exact.values()))
    return {"case": label, "size": size, "names": list(names), "now": now, "order_free": now == swapped,
            "total_error": abs(sum(now.values()) - exact_total) / scale,
            "error_now": rel(now), "error_first": rel(first), "error_second": rel(second),
            "error_split": rel(split), "edge": edge, "shared_nodes": n_shared,
            "first_name_total_error": abs(sum(first_name(reaction, nodes_by_key).values()) - exact_total) / scale}


# ----------------------------------------------------------------------------- measurements

def structured(ns, lz, label):
    """S and A: ``galerkin.box_mesh`` and ``heat_rates_by_name`` on the solution."""
    from galerkin import box_mesh
    from galerkin.kernels import dirichlet_from_faces
    from galerkin.thermal3d import solve_steady_heat_3d
    from simcase.thermal3d import heat_rates_by_name
    qx, qz = box_series(1.0, lz)
    out = []
    for n in ns:
        mesh = box_mesh(1.0, 1.0, lz, n, n, max(1, round(n * lz)))
        heat = solve_steady_heat_3d(mesh, thermal_conductivity=1.0, heat_source_density=1.0,
                                    prescribed_temperature=dirichlet_from_faces(mesh, {"x0": 300.0, "z0": 300.0}))
        rates = {order: heat_rates_by_name(mesh.nodes, {k: mesh.tagged_faces[k] for k in order},
                                           {k: mesh.boundary[k] for k in order}, heat.reaction_heat_rate)
                 for order in (("x0", "z0"), ("z0", "x0"))}
        nodes = {k: np.unique(mesh.boundary[k]) for k in ("x0", "z0")}
        out.append(row(label, n, ("x0", "z0"), rates[("x0", "z0")], {**rates[("z0", "x0")]},
                       heat.reaction_heat_rate, nodes, {"x0": -qx, "z0": -qz}, -lz))
    return out


def through_the_kind(make, sizes, names, exact, exact_total, label, tmp):
    """K, KA and L: ``simcase.run`` on the JSON text of the document in both key orders, its summary and the
    saved summary.json."""
    from simcase import Document, run
    out = []
    for h in sizes:
        got = {}
        for order in (names, names[::-1]):
            text = json.dumps(make(order, h))
            path = Path(tmp) / "doc.json"
            path.write_text(text, encoding="utf-8")
            t0 = time.perf_counter()
            result = run(Document.load(path), verbose=False)
            seconds = time.perf_counter() - t0
            summary = result.summary()
            outdir = Path(tempfile.mkdtemp(dir=tmp)) / "out"
            saved = json.loads((result.save(outdir) / "summary.json").read_text(encoding="utf-8"))
            got[order] = (result, {
                "json_order": list(json.loads(text)["physics"]["heat"]["prescribed_temperature"]),
                "walk_order": list(result.by_key),
                "summary_order": list(summary["reaction_heat_rate_by_boundary"]),
                "saved_order": list(saved["reaction_heat_rate_by_boundary"]),
                "result_format": saved["result_format"],
                "saved_equals_summary": saved["reaction_heat_rate_by_boundary"]
                == summary["reaction_heat_rate_by_boundary"],
                "outward": summary["outward_reaction_heat_rate"]["value"],
                "tetrahedra": int(result.mesh.num_tets), "seconds": round(seconds, 2)})
        result, info = got[names]
        r = row(label, h, names, result.heat_rates_by_boundary(), got[names[::-1]][0].heat_rates_by_boundary(),
                result.reaction_heat_rate, {k: np.unique(v) for k, v in result.by_key.items()}, exact, exact_total)
        r.update(info)
        r["swapped"] = got[names[::-1]][1]
        out.append(r)
    return out


def controls(tmp):
    """C1-C3: no shared node, or one name; through the kind (meshloom route) and in both orders."""
    from simcase import Document, run
    out = []

    def measure(data):
        path = Path(tmp) / "control.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        return run(Document.load(path), verbose=False)

    exact = 3.0 * (2.0 * 1.5) * 10.0 / 0.5       # C1: k A dT / L = 180 W into x0, out of x1
    for order in (("x0", "x1"), ("x1", "x0")):
        for h in (0.25, 0.125):
            result = measure(cube_document(order, h, temperatures={"x0": 310.0, "x1": 300.0}, source=None,
                                           size=(0.5, 2.0, 1.5), k=3.0))
            rates = result.heat_rates_by_boundary()
            out.append({"case": "C1 slab k A dT/L", "size": h, "order": list(order), "rates": rates,
                        "error": {"x0": abs(rates["x0"] - exact) / exact, "x1": abs(rates["x1"] + exact) / exact},
                        "total": sum(rates.values()), "equals_nodal_sum": rates == first_name(
                            result.reaction_heat_rate, result.by_key)})
    for order in (("x0", "z0"), ("z0", "x0")):
        result = measure(cube_document(order, 0.25, source=None))
        rates = result.heat_rates_by_boundary()
        out.append({"case": "C2 uniform temperature", "size": 0.25, "order": list(order), "rates": rates,
                    "max_abs_reaction": float(np.max(np.abs(result.reaction_heat_rate))),
                    "max_abs_temperature_change": float(np.max(np.abs(result.temperature - 300.0)))})
    for h in (0.25, 0.125):
        rates = measure(cube_document(("z0",), h)).heat_rates_by_boundary()
        out.append({"case": "C3 one face takes all", "size": h, "rates": rates, "error": abs(rates["z0"] + 1.0)})
    return out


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
            out.append({"order": list(order), "route": status["route"], "rule": values.get("heat_rate_rule"),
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


def print_table(rows, title):
    a, b = rows[0]["names"]
    print(f"\n{title}")
    print(f"| size | now {a} | now {b} | order-free | e now ({a}; {b}) | e first-name read first | "
          "e first-name read second | e split | total error | edge |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        e = lambda key: f"{r[key][a]:.1e}; {r[key][b]:.1e}"                                 # noqa: E731
        print(f"| {r['size']} | {r['now'][a]:.6f} | {r['now'][b]:.6f} | {r['order_free']} | {e('error_now')} | "
              f"{e('error_first')} | {e('error_second')} | {e('error_split')} | {r['total_error']:.1e} | "
              f"{abs(r['edge']):.3e} ({r['shared_nodes']} nodes) |")
    if len(rows) > 1:
        for n in (a, b):
            print(f"order of e now ({n}):", ", ".join(f"{p:.2f}" for p in orders([r["error_now"][n] for r in rows])))
        print("order of the edge:", ", ".join(f"{p:.2f}" for p in orders([r["edge"] for r in rows])))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--studio", action="store_true", help="also run Studio's 3D heat run route (needs Node)")
    parser.add_argument("--json", type=Path, help="write every row to this file")
    parser.add_argument("--quick", action="store_true", help="the coarser sizes only")
    args = parser.parse_args(argv)
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    report = {}
    qx, qz = box_series(1.0, 0.5)
    sizes = (0.25, 0.125) if args.quick else (0.25, 0.125, 0.0625)
    with tempfile.TemporaryDirectory() as tmp:
        report["S"] = structured((4, 8) if args.quick else (4, 8, 16), 1.0, "S")
        print_table(report["S"], "S: unit cube, box_mesh, x0 and z0 at 300 K, Q = 1 W/m^3 (each face -0.5 W)")
        report["A"] = structured((4, 8) if args.quick else (4, 8, 16, 32), 0.5, "A")
        print_table(report["A"], f"A: box 1 x 1 x 0.5 m, box_mesh (series x0 -{qx:.10f} W, z0 -{qz:.10f} W)")
        report["K"] = through_the_kind(cube_document, sizes, ("x0", "z0"), {"x0": -0.5, "z0": -0.5}, -1.0,
                                       "K", tmp)
        print_table(report["K"], "K: S as a thermal.steady3d document (meshloom route)")
        report["KA"] = through_the_kind(lambda order, h: cube_document(order, h, size=(1.0, 1.0, 0.5)), sizes,
                                        ("x0", "z0"), {"x0": -qx, "z0": -qz}, -0.5, "KA", tmp)
        print_table(report["KA"], "KA: A as a thermal.steady3d document (meshloom route)")
        for r in report["K"] + report["KA"]:
            for order, info in (("as written", r), ("swapped", r["swapped"])):
                print(f"  {r['case']} h {r['size']} {order}: json {info['json_order']} walk {info['walk_order']} "
                      f"summary {info['summary_order']} saved {info['saved_order']} ({info['result_format']}) "
                      f"saved==summary {info['saved_equals_summary']} outward {info['outward']:.15g} W "
                      f"({info['tetrahedra']} tetrahedra, {info['seconds']} s)")
        l_sizes = (0.5, 0.25) if args.quick else (0.5, 0.25, 0.125, 0.0625)
        report["L"] = through_the_kind(ell_document, l_sizes, ("cut.x0", "cut.z0"),
                                       {"cut.x0": -3.0, "cut.z0": -3.0}, -6.0, "L", tmp)
        print_table(report["L"], "L: re-entrant edge, cut.x0 and cut.z0 at 300 K, 6 W (each face -3 W)")
        report["C"] = controls(tmp)
        print("\nC: controls")
        for r in report["C"]:
            print(" ", json.dumps(r))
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
