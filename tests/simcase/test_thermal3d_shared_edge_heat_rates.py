# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.steady3d``: the heat rate per ``prescribed_temperature`` name when two fixed names share nodes.

The run gives each fixed node's reaction heat rate to the first name in document order that fixes
it (``Thermal3DRunResult.heat_rates_by_boundary``). The sum over the names is the outward heat rate
in either order; one name's value carries the whole reaction of the nodes it shares with a later
name. ``studies/thermal3d_shared_edge_heat_rates.py`` measures it; the docs are
``docs/packages/simcase/thermal_steady3d.md#heat-rate-per-fixed-temperature-name``.

Checks, fixed on 2026-12-02 after that study's exploratory run (a regression record of the current
attribution, not a pre-registered accuracy gate):

- SE1, the unit cube, k = 1 W/(m K), Q = 1 W/m^3, ``x0`` and ``z0`` at 300 K (each face -0.5 W by
  symmetry), ``galerkin.box_mesh`` n = 4, 8, 16, the post-processing called in both orders:
  (a) the sum over the names is -1 W within 1e-12; (b) swapping the order moves exactly the reaction of
  the shared nodes (the edge) from one name to the other, within 1e-12 W; (c) the first name reads
  -(0.5 + 1/(6 n^2)) W and the second -(0.5 - 1/(6 n^2)) W within 1e-12 W (measured: 0.51042 and
  0.48958 W at n = 4); (d) each name's own nodes plus half the edge give -0.5 W within 1e-12 W, so
  on this symmetric mesh the whole per-name error is the attribution.
- SE2, the same cube as a public ``thermal.steady3d`` JSON document (meshloom route) in both key
  orders, h = 0.25 and 0.125 m: the JSON key order, the order the run walks, ``summary()`` and the
  saved ``summary.json`` are the same order; the saved values equal ``summary()``'s; the outward
  heat rate is 1 W within 1e-12 relative; swapping the order moves exactly the edge's reaction.
- SE3, Studio's ``POST /api/model3d/run`` on SE2's documents at h = 0.25 m: ``heat_rate_by_selection``
  has the document's key order and equals the run's ``heat_rates_by_boundary`` bit for bit.
  (The values table keeps that order: ``tests/simcase/studio_model3d_heat_rate_order.cjs``.)
- SE4, a re-entrant edge: [0, 2]^3 m less the void box [1, 2] x [0, 2] x [1, 2], ``cut.x0`` and
  ``cut.z0`` at 300 K, Q = 1 W/m^3 (6 W), h = 0.5 m: (a) and (b) of SE2.
- Controls with no shared node or one name, through the kind, h = 0.25 m: C1 a slab 0.5 m thick,
  2 m x 1.5 m, k = 3 W/(m K), 310 K on ``x0`` and 300 K on ``x1``: +180 W and -180 W (k A dT / L)
  within 1e-12 relative, in both orders; C2 no source, ``x0`` and ``z0`` at 300 K: every nodal
  reaction and temperature change within 1e-12 of 0, in both orders; C3 Q = 1 W/m^3 and ``z0`` alone:
  -1 W within 1e-12.
"""
import json
import time
from types import SimpleNamespace

import numpy as np
import pytest

TOL = 1e-12


def _meshloom():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")


def cube(order, h, *, temperatures=None, source=1.0, size=(1.0, 1.0, 1.0), k=1.0, features=()):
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
                "background": {"material": "solid"}, "features": list(features)}}},
            "materials": {"solid": {"thermal_conductivity": f"{k!r} W/(m K)"}},
            "physics": {"heat": heat},
            "mesh": {"element_size": f"{h!r} m"}}


CUT = {"name": "cut", "type": "box", "xmin": 1, "xmax": 2, "ymin": 0, "ymax": 2, "zmin": 1, "zmax": 2,
       "material": None}


def edge_reaction(reaction, by_key, a, b):
    shared = np.intersect1d(np.asarray(by_key[a]), np.asarray(by_key[b]))
    assert len(shared), "the two names share no node"
    return float(np.asarray(reaction)[shared].sum())


def run_text(data, tmp_path):
    """``simcase.run`` on the document as JSON text, as a user's file is read."""
    from simcase import Document, run
    path = tmp_path / f"doc-{time.perf_counter_ns()}.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    return run(Document.load(path), verbose=False)


# ----------------------------------------------------------------------------- SE1

@pytest.mark.parametrize("n", [4, 8, 16])
def test_se1_the_shared_edge_goes_to_the_first_name_and_the_total_is_kept(n):
    from galerkin import box_mesh
    from galerkin.kernels import dirichlet_from_faces
    from galerkin.thermal3d import solve_steady_heat_3d
    from simcase.thermal3d import Thermal3DRunResult
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=1.0, heat_source_density=1.0,
                                prescribed_temperature=dirichlet_from_faces(mesh, {"x0": 300.0, "z0": 300.0}))
    rates = {}
    for order in (("x0", "z0"), ("z0", "x0")):
        by_key = {key: np.unique(mesh.boundary[key]) for key in order}
        rates[order] = Thermal3DRunResult.heat_rates_by_boundary(SimpleNamespace(solution=heat, by_key=by_key))
        assert list(rates[order]) == list(order)
    by_key = {key: np.unique(mesh.boundary[key]) for key in ("x0", "z0")}
    edge = edge_reaction(heat.reaction_heat_rate, by_key, "x0", "z0")
    a, b = rates[("x0", "z0")], rates[("z0", "x0")]
    excess = 1.0 / (6 * n * n)
    print("SE1", json.dumps({"n": n, "x0_first": a, "z0_first": b, "edge": edge}))
    for r in (a, b):
        assert abs(sum(r.values()) + 1.0) <= TOL                                       # (a)
    assert abs((a["x0"] - b["x0"]) - edge) <= TOL and abs((a["z0"] - b["z0"]) + edge) <= TOL   # (b)
    assert abs(a["x0"] + 0.5 + excess) <= TOL and abs(a["z0"] + 0.5 - excess) <= TOL   # (c)
    assert abs(b["z0"] + 0.5 + excess) <= TOL and abs(b["x0"] + 0.5 - excess) <= TOL
    own = {"x0": b["x0"], "z0": a["z0"]}                     # (d) a name read second holds its own nodes only
    for name in ("x0", "z0"):
        assert abs(own[name] + 0.5 * edge + 0.5) <= TOL, (name, own[name], edge)


# ----------------------------------------------------------------------------- SE2, SE4

def _both_orders(make, names, h, tmp_path, exact_total):
    out = {}
    for order in (names, names[::-1]):
        data = make(order, h)
        result = run_text(data, tmp_path)
        summary = result.summary()
        saved = json.loads((result.save(tmp_path / f"out-{'-'.join(order)}-{h}") / "summary.json")
                           .read_text(encoding="utf-8"))
        assert list(data["physics"]["heat"]["prescribed_temperature"]) == list(order)
        assert list(result.by_key) == list(order)
        assert list(summary["reaction_heat_rate_by_boundary"]) == list(order)
        assert list(saved["reaction_heat_rate_by_boundary"]) == list(order)
        assert saved["reaction_heat_rate_by_boundary"] == summary["reaction_heat_rate_by_boundary"]
        rates = result.heat_rates_by_boundary()
        assert {k: v["value"] for k, v in summary["reaction_heat_rate_by_boundary"].items()} == rates
        outward = summary["outward_reaction_heat_rate"]["value"]
        assert abs(outward - exact_total) <= TOL * exact_total
        assert abs(-sum(rates.values()) - exact_total) <= TOL * exact_total
        out[order] = (result, rates)
    (ra, a), (rb, b) = out[names], out[names[::-1]]
    np.testing.assert_array_equal(ra.reaction_heat_rate, rb.reaction_heat_rate)   # one mesh, one solve
    first, second = names
    edge = edge_reaction(ra.reaction_heat_rate, ra.by_key, first, second)
    print("SE2/SE4", json.dumps({"h": h, "first": a, "swapped": b, "edge": edge}))
    assert abs((a[first] - b[first]) - edge) <= TOL * exact_total
    assert abs((a[second] - b[second]) + edge) <= TOL * exact_total
    return a, b, edge


@pytest.mark.parametrize("h", [0.25, 0.125])
def test_se2_the_public_document_keeps_its_key_order_through_summary_and_saved_file(h, tmp_path):
    _meshloom()
    _both_orders(cube, ("x0", "z0"), h, tmp_path, 1.0)


def test_se4_a_re_entrant_edge_moves_its_reaction_the_same_way(tmp_path):
    _meshloom()
    _both_orders(lambda order, h: cube(order, h, size=(2.0, 2.0, 2.0), features=[CUT]),
                 ("cut.x0", "cut.z0"), 0.5, tmp_path, 6.0)


# ----------------------------------------------------------------------------- SE3

def test_se3_studio_values_keep_the_document_order_and_the_kind_values():
    _meshloom()
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    client = TestClient(app)
    try:
        for order in (("x0", "z0"), ("z0", "x0")):
            reply = client.post("/api/model3d/run", json={"doc": cube(order, 0.25)})
            assert reply.status_code == 200, reply.text
            run_id = reply.json()["run"]
            t0 = time.monotonic()
            while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
                assert time.monotonic() - t0 < 300, status
                time.sleep(0.05)
            assert status["status"] == "done", status
            values = client.get(f"/api/model3d/runs/{run_id}/values").json()["heat_rate_by_selection"]
            assert list(values) == list(order)
            assert {k: v["value"] for k, v in values.items()} == \
                model3d_api.runs.get(run_id).result.heat_rates_by_boundary()
            assert all(v["unit"] == "W" for v in values.values())
    finally:
        model3d_api.runs.shutdown()
        model3d_api.jobs.shutdown()
        model3d_api.jobs.kept.clear()
        model3d_api.runs.runs.clear()


# ----------------------------------------------------------------------------- controls

@pytest.mark.parametrize("order", [("x0", "x1"), ("x1", "x0")])
def test_c1_a_slab_whose_fixed_faces_share_no_node_gives_k_a_dt_over_l(order, tmp_path):
    _meshloom()
    data = cube(order, 0.25, temperatures={"x0": 310.0, "x1": 300.0}, source=None, size=(0.5, 2.0, 1.5), k=3.0)
    result = run_text(data, tmp_path)
    assert not len(np.intersect1d(result.by_key["x0"], result.by_key["x1"]))
    exact = 3.0 * (2.0 * 1.5) * 10.0 / 0.5                       # 180 W into x0, out of x1
    rates = result.heat_rates_by_boundary()
    assert list(rates) == list(order)
    assert abs(rates["x0"] - exact) <= TOL * exact and abs(rates["x1"] + exact) <= TOL * exact, rates


@pytest.mark.parametrize("order", [("x0", "z0"), ("z0", "x0")])
def test_c2_a_uniform_temperature_has_no_heat_rate_in_either_order(order, tmp_path):
    _meshloom()
    result = run_text(cube(order, 0.25, source=None), tmp_path)
    assert float(np.max(np.abs(result.reaction_heat_rate))) <= TOL
    assert float(np.max(np.abs(result.temperature - 300.0))) <= TOL * 300.0
    assert all(abs(v) <= TOL for v in result.heat_rates_by_boundary().values())


def test_c3_one_fixed_face_takes_the_whole_source(tmp_path):
    _meshloom()
    rates = run_text(cube(("z0",), 0.25), tmp_path).heat_rates_by_boundary()
    assert list(rates) == ["z0"] and abs(rates["z0"] + 1.0) <= TOL, rates
