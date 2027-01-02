# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D heat: the heat rate per ``prescribed_temperature`` name when two fixed names share an edge.

``reaction_heat_rate_by_boundary`` (``heat_rates_by_boundary()``, Studio's *Heat rate through* rows) gives a
name that shares no node with another the sum of the nodal reaction over its nodes, and splits the names
that share nodes by the consistent boundary heat flux (``simcase.thermal3d.heat_rates_by_name``). Before
result format v2 a shared node counted under the first name in document order, so one name's value
depended on the key order (0.51042 and 0.48958 W instead of 0.5 W on the cube below at n = 4).
``studies/thermal3d_shared_edge_heat_rates.py`` measures both rules; the docs are
``docs/packages/simcase/thermal_steady3d.md#heat-rate-per-fixed-temperature-name``.

Criteria (a)-(g) were written on 2026-12-02, before the rule was put in the product and after the
study had measured it as a candidate (so they are not blind):

- (a) the sum over the names equals ``outward_reaction_heat_rate`` within 1e-12 relative;
- (b) swapping the keys gives the same values within 1e-14 relative (measured: bit for bit);
- (c) a name that shares no node with another equals the nodal sum within 1e-12 relative (it is that sum);
- (d) S, the unit cube, k = 1 W/(m K), Q = 1 W/m^3, ``x0`` and ``z0`` at 300 K, the other faces
  insulated, ``galerkin.box_mesh`` n = 4, 8, 16: each face -0.5 W within 1e-12 W;
- (e) A, the same on a 1 x 1 x 0.5 m box (thin in z), against the closed-form sine series
  (x0 -0.1352077035 W, z0 -0.3647922965 W), n = 8, 16, 32: each face's error at most 0.2 times the
  first-name rule's, and the observed order at least 1.8 between consecutive n;
- (f) L, a re-entrant edge: [0, 2]^3 m less the void box [1, 2] x [0, 2] x [1, 2], ``cut.x0`` and
  ``cut.z0`` at 300 K, Q = 1 W/m^3 (6 W), h = 0.125 m: each face within 1 % of 3 W (the first-name
  rule: 1.5e-1);
- (g) controls through the kind, h = 0.25 m: C1 a slab 0.5 m thick, 2 m x 1.5 m, k = 3 W/(m K), 310 K
  on ``x0`` and 300 K on ``x1``: +-180 W (k A dT / L) within 1e-12 relative in both orders; C2 no
  source, ``x0`` and ``z0`` at 300 K: every reaction and rate within 1e-12 of 0; C3 Q = 1 W/m^3 and
  ``z0`` alone: -1 W within 1e-12.

Also: the public JSON document keeps its key order through ``summary()``, the saved ``summary.json``
(result format v2) and Studio's values, which equal the run's and name the rule; on the extrude route
two shared tags split the same way.
"""
import json
import math
import time

import numpy as np
import pytest

TOL = 1e-12
SERIES_A = (0.13520770349945083, 0.36479229650053935)     # W out of x0 and z0 of box A (box_series below)


def _meshloom():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")


def cube(order, h, *, temperatures=None, source=1.0, size=(1.0, 1.0, 1.0), k=1.0, features=()):
    temperatures = temperatures or {name: 300.0 for name in order}
    lx, ly, lz = size
    heat = {"type": "thermal.steady3d", "check_resolution": False,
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


def run_text(data, tmp_path):
    """``simcase.run`` on the document as JSON text, as a user's file is read."""
    from simcase import Document, run
    path = tmp_path / f"doc-{time.perf_counter_ns()}.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    return run(Document.load(path), verbose=False)


def first_name(reaction, nodes_by_key):
    """The rule before result format v2: a node two names fix counts under the first."""
    out, seen = {}, set()
    for key, nodes in nodes_by_key.items():
        mine = [n for n in np.unique(nodes).tolist() if n not in seen]
        seen.update(mine)
        out[key] = float(np.asarray(reaction)[mine].sum())
    return out


def box(n, lz):
    """``box_mesh`` of [0, 1] x [0, 1] x [0, lz], Q = 1, x0 and z0 at 300 K: (mesh, solution)."""
    from galerkin import box_mesh
    from galerkin.kernels import dirichlet_from_faces
    from galerkin.thermal3d import solve_steady_heat_3d
    mesh = box_mesh(1.0, 1.0, lz, n, n, max(1, round(n * lz)))
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=1.0, heat_source_density=1.0,
                                prescribed_temperature=dirichlet_from_faces(mesh, {"x0": 300.0, "z0": 300.0}))
    return mesh, heat


def rates_of(mesh, heat, order):
    from simcase.thermal3d import heat_rates_by_name
    return heat_rates_by_name(mesh.nodes, {k: mesh.tagged_faces[k] for k in order},
                              {k: mesh.boundary[k] for k in order}, heat.reaction_heat_rate)


def box_series(a, b, terms=2_000_000):
    """W out of x0 and z0 of [0, a] x [0, 1] x [0, b], k = 1, Q = 1: the sine series with the inner sum in closed form."""
    n = np.arange(terms)
    beta, alpha = (2 * n + 1) * np.pi / (2 * b), (2 * n + 1) * np.pi / (2 * a)
    return (float(np.sum(2 * np.tanh(a * beta) / (b * beta ** 3))),
            float(np.sum(2 * np.tanh(b * alpha) / (a * alpha ** 3))))


# ----------------------------------------------------------------------------- (b), (d)

@pytest.mark.parametrize("n", [4, 8, 16])
def test_d_the_symmetric_cube_gives_each_face_half_in_either_order(n):
    mesh, heat = box(n, 1.0)
    a, b = rates_of(mesh, heat, ("x0", "z0")), rates_of(mesh, heat, ("z0", "x0"))
    before = first_name(heat.reaction_heat_rate, {k: mesh.boundary[k] for k in ("x0", "z0")})
    print("S", json.dumps({"n": n, "rates": a, "first_name_rule": before}))
    assert list(a) == ["x0", "z0"] and list(b) == ["z0", "x0"]
    assert a == b                                                               # (b), bit for bit
    for name in ("x0", "z0"):
        assert abs(a[name] + 0.5) <= TOL, (name, a[name])                       # (d)
    assert abs(sum(a.values()) + 1.0) <= TOL                                    # (a)
    assert abs(before["x0"] + 0.5 + 1.0 / (6 * n * n)) <= TOL                   # the rule it replaces, as measured


# ----------------------------------------------------------------------------- (e)

def test_e_the_thin_box_against_its_series():
    series = box_series(1.0, 0.5)
    assert max(abs(s - r) for s, r in zip(series, SERIES_A)) <= 1e-15 and abs(sum(series) - 0.5) <= 1e-13
    assert abs(sum(box_series(1.0, 1.0)) - 1.0) <= 1e-13 and abs(box_series(1.0, 1.0)[0] - 0.5) <= 1e-13
    exact = {"x0": -series[0], "z0": -series[1]}
    errors = {}
    for n in (8, 16, 32):
        mesh, heat = box(n, 0.5)
        now = rates_of(mesh, heat, ("x0", "z0"))
        assert now == rates_of(mesh, heat, ("z0", "x0"))
        assert abs(sum(now.values()) + 0.5) <= TOL * 0.5
        nodes = {k: mesh.boundary[k] for k in ("x0", "z0")}
        old = {**first_name(heat.reaction_heat_rate, nodes),
               **{k: v for k, v in first_name(heat.reaction_heat_rate, dict(reversed(nodes.items()))).items()
                  if k == "z0"}}                                                # each face read first
        errors[n] = {k: abs(now[k] - exact[k]) / abs(exact[k]) for k in exact}
        old_errors = {k: abs(old[k] - exact[k]) / abs(exact[k]) for k in exact}
        print("A", json.dumps({"n": n, "rates": now, "error": errors[n], "first_name_error": old_errors}))
        for k in exact:
            assert errors[n][k] <= 0.2 * old_errors[k], (n, k, errors[n][k], old_errors[k])
    for k in exact:
        orders = [math.log2(errors[8][k] / errors[16][k]), math.log2(errors[16][k] / errors[32][k])]
        print("A order", k, orders)
        assert min(orders) >= 1.8, (k, orders)


# ----------------------------------------------------------------------------- public document, (a)-(c)

def _both_orders(make, names, h, tmp_path, exact_total):
    out = {}
    for order in (names, names[::-1]):
        data = make(order, h)
        result = run_text(data, tmp_path)
        summary = result.summary()
        saved = json.loads((result.save(tmp_path / f"out-{'-'.join(order)}-{h}") / "summary.json")
                           .read_text(encoding="utf-8"))
        assert saved["result_format"] == "thermal.steady3d-result-v2"
        assert list(result.by_key) == list(order)
        assert list(summary["reaction_heat_rate_by_boundary"]) == list(order)
        assert list(saved["reaction_heat_rate_by_boundary"]) == list(order)
        assert saved["reaction_heat_rate_by_boundary"] == summary["reaction_heat_rate_by_boundary"]
        rates = result.heat_rates_by_boundary()
        assert {k: v["value"] for k, v in summary["reaction_heat_rate_by_boundary"].items()} == rates
        outward = summary["outward_reaction_heat_rate"]["value"]
        assert abs(outward - exact_total) <= TOL * exact_total
        assert abs(-sum(rates.values()) - outward) <= TOL * exact_total                  # (a)
        out[order] = rates
    a, b = out[names], out[names[::-1]]
    assert a == b                                                                       # (b)
    return a


@pytest.mark.parametrize("h", [0.25, 0.125])
def test_the_public_document_keeps_its_order_and_its_values_do_not_depend_on_it(h, tmp_path):
    _meshloom()
    rates = _both_orders(cube, ("x0", "z0"), h, tmp_path, 1.0)
    print("K", json.dumps({"h": h, "rates": rates}))


def test_f_a_re_entrant_edge_splits_within_one_percent(tmp_path):
    _meshloom()
    rates = _both_orders(lambda order, h: cube(order, h, size=(2.0, 2.0, 2.0), features=[CUT]),
                         ("cut.x0", "cut.z0"), 0.125, tmp_path, 6.0)
    print("L", json.dumps(rates))
    for name, value in rates.items():
        assert abs(value + 3.0) <= 1e-2 * 3.0, (name, value)


def test_the_extrude_route_splits_two_shared_tags_the_same_way(tmp_path):
    from simcase import Document, run
    data = {"openphysics": "0.3", "name": "one layer",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0,
                              "layers": [{"name": "a", "thickness": 1, "material": "solid"}]}]}}},
            "materials": {"solid": {"thermal_conductivity": "1 W/(m K)"}},
            "mesh": {"element_size": "0.25 m"}}
    out = {}
    for order in (("left", "z0"), ("z0", "left")):
        data["physics"] = {"heat": {"type": "thermal.steady3d", "heat_source_density": "1 W/m^3",
                                    "prescribed_temperature": {k: "300 K" for k in order}}}
        result = run(Document.from_dict(json.loads(json.dumps(data))), verbose=False)
        assert result.route == "extrude"
        assert len(np.intersect1d(result.by_key["left"], result.by_key["z0"]))
        out[order] = result.heat_rates_by_boundary()
        assert abs(sum(out[order].values()) + 1.0) <= TOL
    assert out[("left", "z0")] == out[("z0", "left")]
    print("extrude", json.dumps(out[("left", "z0")]))
    for value in out[("left", "z0")].values():
        assert abs(value + 0.5) <= 1e-2                    # by symmetry, on a mesh that is not symmetric


# ----------------------------------------------------------------------------- thermal.transient3d

def test_the_transient_kind_splits_the_edge_the_same_way_and_ends_at_the_steady_values():
    """thermal.transient3d's ``outward_heat_rate_by_boundary`` reads its fixed names by the same rule
    (result format v2): equal in both key orders, summing to the outward reaction at every time, and
    at 20 s (about 100 of the slowest decay times) equal to the steady run's rates, negated."""
    _meshloom()
    from simcase import Document, run
    times = [0.0] + np.geomspace(1e-3, 20.0, 40).tolist()
    times[-1] = 20.0
    rates, last = {}, None
    for order in (("x0", "z0"), ("z0", "x0")):
        data = cube(order, 0.25)
        data["materials"]["solid"]["volumetric_heat_capacity"] = "1 J/(m^3 K)"
        heat = data["physics"]["heat"]
        heat.pop("check_resolution")                                     # a steady key
        heat.update(type="thermal.transient3d", initial_temperature="300 K")
        data["study"] = {"type": "transient", "time": {"unit": "s", "values": times}}
        result = run(Document.from_dict(data), verbose=False)
        assert result.summary()["result_format"] == "thermal.transient3d-result-v2"
        out = result.outward_heat_rate_by_boundary()
        assert list(out) == list(order)
        reaction = np.asarray(result.solution.reaction_heat_rate)
        union = np.unique(np.concatenate([result.by_key[k] for k in order]))
        assert np.allclose(sum(out.values()), -reaction[:, union].sum(axis=1), rtol=TOL, atol=TOL)
        rates[order] = out
        last = result
    for k in ("x0", "z0"):
        assert np.array_equal(rates[("x0", "z0")][k], rates[("z0", "x0")][k]), k
    steady_doc = cube(("x0", "z0"), 0.25)
    steady = run(Document.from_dict(steady_doc), verbose=False)
    assert np.array_equal(steady.mesh.nodes, last.mesh.nodes)
    for k, v in steady.heat_rates_by_boundary().items():
        assert rates[("x0", "z0")][k][-1] == pytest.approx(-v, rel=1e-6), k


# ----------------------------------------------------------------------------- Studio

def test_studio_values_keep_the_document_order_and_name_the_rule():
    _meshloom()
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    client = TestClient(app)
    seen = {}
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
            values = client.get(f"/api/model3d/runs/{run_id}/values").json()
            rates = values["heat_rate_by_selection"]
            assert values["heat_rate_rule"] == "boundary-flux"
            assert list(rates) == list(order)
            assert {k: v["value"] for k, v in rates.items()} == \
                model3d_api.runs.get(run_id).result.heat_rates_by_boundary()
            seen[order] = {k: v["value"] for k, v in rates.items()}
    finally:
        model3d_api.runs.shutdown()
        model3d_api.jobs.shutdown()
        model3d_api.jobs.kept.clear()
        model3d_api.runs.runs.clear()
    assert seen[("x0", "z0")] == seen[("z0", "x0")]


# ----------------------------------------------------------------------------- (c), (g)

@pytest.mark.parametrize("order", [("x0", "x1"), ("x1", "x0")])
def test_g_c1_a_slab_whose_fixed_faces_share_no_node_gives_k_a_dt_over_l(order, tmp_path):
    _meshloom()
    data = cube(order, 0.25, temperatures={"x0": 310.0, "x1": 300.0}, source=None, size=(0.5, 2.0, 1.5), k=3.0)
    result = run_text(data, tmp_path)
    assert not len(np.intersect1d(result.by_key["x0"], result.by_key["x1"]))
    exact = 3.0 * (2.0 * 1.5) * 10.0 / 0.5                       # 180 W into x0, out of x1
    rates = result.heat_rates_by_boundary()
    assert list(rates) == list(order)
    assert rates == first_name(result.reaction_heat_rate, result.by_key)       # (c): the nodal sum itself
    assert abs(rates["x0"] - exact) <= TOL * exact and abs(rates["x1"] + exact) <= TOL * exact, rates


@pytest.mark.parametrize("order", [("x0", "z0"), ("z0", "x0")])
def test_g_c2_a_uniform_temperature_has_no_heat_rate_in_either_order(order, tmp_path):
    _meshloom()
    result = run_text(cube(order, 0.25, source=None), tmp_path)
    assert float(np.max(np.abs(result.reaction_heat_rate))) <= TOL
    assert float(np.max(np.abs(result.temperature - 300.0))) <= TOL * 300.0
    assert all(abs(v) <= TOL for v in result.heat_rates_by_boundary().values())


def test_g_c3_one_fixed_face_takes_the_whole_source(tmp_path):
    _meshloom()
    rates = run_text(cube(("z0",), 0.25), tmp_path).heat_rates_by_boundary()
    assert list(rates) == ["z0"] and abs(rates["z0"] + 1.0) <= TOL, rates
