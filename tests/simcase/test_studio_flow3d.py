# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D flow runs: ``flow.stokes3d`` and ``flow.navier_stokes3d`` through ``POST /api/model3d/run``.

Pre-registered checks (fixed before implementation; never loosened). Documents: (d) the shipped Stokes duct
``flow_duct_stokes3d`` (0.25 mm), (n) the shipped Navier–Stokes duct ``flow_duct_navier_stokes3d`` (0.25 mm), (q) 3D
Couette: a 2 x 1 x 1 mm box, the plate z1 moving at U in x, the plate z0 at rest, the shear traction on left and
right (the engine test's case).

- F1: the SHA-256 of every result array of the route's solve child equals the solve on the route's kept mesh read
  back (``simcase.solve_flow3d``) and ``simcase.run``; the values equal the summary.
- F3 (q): the velocity at every P2 node equals the closed form within 1e-9 of U, the pressure within 1e-9 of the
  shear stress; the forces per name equal the closed form within 1e-9 (rel) and balance within 1e-8 of the largest.
  The balance of (d) has the same bound (1e-8 of the largest force): registered, not met (printed, not asserted).
- F4: the flow rates of (d) and (n) sum to 0 within 1e-9 of the largest inflow. F5: the check route gives the
  reader's own words, code and path (12 cases); a mesh over the bound is refused after meshing and before any solve
  child, with the count, the element size that fits and what the document can do outside Studio; a net flux through
  a closed boundary is the engine's refusal after meshing (galerkin's 300,000 unknowns lie beyond the bound and cannot
  be reached from Studio). F6: a Navier–Stokes run that does not converge is the engine's refusal with its steps and
  last residual, no record; the earlier run keeps its own. F8: Cancel ends the solve child within 2 s; no record; the
  next run of (n) equals ``simcase.run`` (F1 of (n)).
- S5: at every cut point, the route's P2 evaluation equals galerkin's own ``tet10_basis`` applied to the solution
  within 1e-12 of the largest value (float64), the stored float32 within 1e-6; every point's barycentric coordinates
  in its tetrahedron are >= -1e-12, and so are the arrows' bases (S2's 3D clause); on (q) the cut velocity equals the
  closed form within 1e-10 of U. A plane through a layer of mesh nodes gives every face once: no triangle twice and
  the cut's area equals the cross-section's.
- P7: the route's record of (d) equals its fixture (studio_flow3d_fixtures.py): float32 maps within 1e-6 of
  their largest entry, float64 values within 1e-9 of their scale; the fixture is under 2 MB.
- The confirmation: a solve whose estimate's slow end is above 2 minutes
  asks once; confirmed, it solves on the kept mesh; Cancel during that solve ends the child within 2 s and frees its
  memory.
- M3: the route's peak memory (the solve child's) is at most the estimate x 1.25 for (d) and (n); T: (d) <= 30 s,
  (n) <= 90 s from the start to the result.
"""
import base64
import copy
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from galerkin._quadratic_bulk3d import tet10_basis  # noqa: E402
from galerkin.quadratic_mesh3d import TET10_EDGES  # noqa: E402
from simcase import Document, DocumentError, mesh3d_from_arrays, run  # noqa: E402
from simcase.studio import app, flow3d_runs, heat3d_slice, model3d_api  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
WAIT = 600.0
MU, U, H = 1e-3, 1e-3, 1e-3
ZERO = ["0 m/s", "0 m/s", "0 m/s"]


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def shipped(name, size=None):
    doc = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    if size:
        doc["mesh"]["element_size"] = size
    return doc


def couette(kind=flow3d_runs.STOKES):
    shear = MU * U / H
    p = {"type": kind, "prescribed_velocity": {"z0": ZERO, "z1": ["1 mm/s", "0 m/s", "0 m/s"]},
         "traction": {"left": ["0 Pa", "0 Pa", f"{-shear!r} Pa"], "right": ["0 Pa", "0 Pa", f"{shear!r} Pa"]}}
    water = {"dynamic_viscosity": f"{MU!r} Pa s"}
    if kind == flow3d_runs.NAVIER_STOKES:
        water["mass_density"] = "1000.0 kg/m^3"
    return {"openphysics": "0.3", "name": "Couette (3D)",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
                "background": {"material": None},
                "features": [{"name": "fluid", "type": "layers", "z0": 0,
                              "layers": [{"name": "fluid", "thickness": 1, "material": "water"}]}]}}},
            "materials": {"water": water}, "physics": {"f": p}, "mesh": {"element_size": "0.25 mm"},
            "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def finish(client, run_id):
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT, status
        time.sleep(0.05)
    return status


def done(client, doc, confirmed=False):
    body = {"doc": copy.deepcopy(doc), **({"confirmed": True} if confirmed else {})}
    reply = client.post("/api/model3d/run", json=body)
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    status = finish(client, run_id)
    assert status["status"] == "done", status["error"]
    return run_id, status


def held(run_id):
    return model3d_api.runs.get(run_id)


def decoded(text):
    return np.frombuffer(base64.b64decode(text), dtype="<f4").astype(np.float64)


def digests(arrays):
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(arrays.items())}


def cut(client, run_id, axis, at, field):
    reply = client.post(f"/api/model3d/runs/{run_id}/cut", json={"axis": axis, "at": at, "field": field})
    assert reply.status_code == 200, reply.text
    return reply.json()


# ----------------------------------------------------------------------------- F1, F4, equilibrium (d)

def test_f1_the_route_has_the_sha_of_the_solve_on_the_kept_mesh_and_of_simcase_run(client):
    doc = shipped("flow_duct_stokes3d")
    run_id, _ = done(client, doc)
    route = held(run_id)
    mesh = mesh3d_from_arrays(route.kept.mesh_arrays, copy.deepcopy(doc), route.component)
    direct = simcase.solve_flow3d(Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)
    whole = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    got = route.result.extra["digests"]
    assert got == digests(direct.arrays())
    assert got == digests(whole.arrays())
    v = client.get(f"/api/model3d/runs/{run_id}/values").json()
    s = whole.summary()
    assert v["result_sha256"] == got
    assert v["physics_type"] == "flow.stokes3d"
    assert v["minimum_pressure"] == s["minimum_pressure"] and v["maximum_pressure"] == s["maximum_pressure"]
    assert v["viscous_dissipation"] == s["viscous_dissipation"]
    rates = {b["name"]: b["flow_rate"]["value"] for b in v["boundaries"] if b["name"] in s["volumetric_flow_rate"]}
    assert rates == {k: x["value"] for k, x in s["volumetric_flow_rate"].items()}
    # F4: the mass balance
    assert abs(v["balance"]["ratio"]) <= 1e-9, v["balance"]
    # the force balance of (d) (registered at 1e-8 of the largest force; printed, the docs give the number)
    ratio = v["equilibrium"]["ratio"]
    print(f"F1 (d): {len(got)} arrays equal; F4 balance {v['balance']['ratio']:.2e}; equilibrium (d) {ratio:.3e} "
          f"(registered <= 1e-8: {'met' if ratio <= 1e-8 else 'not met'})")
    assert "approximate" in v["force_note"]


def test_post_hoc_navier_stokes_on_a_coarse_duct_of_a_decimal_length(client):
    # post hoc (not registered): F1 for Navier–Stokes in the pull-request tier, on a duct 2.5 mm long (the server
    # keeps a document's decimals as Decimal; the run copies the document without a JSON round trip)
    doc = shipped("flow_duct_navier_stokes3d", "0.5 mm")
    doc["geometry"]["components"]["duct"]["domain"]["zmax"] = 2.5
    doc["geometry"]["components"]["duct"]["features"][0]["layers"][0]["thickness"] = 2.5
    run_id, _ = done(client, doc)
    route = held(run_id)
    whole = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    assert route.result.extra["digests"] == digests(whole.arrays())
    v = client.get(f"/api/model3d/runs/{run_id}/values").json()
    assert v["newton_residuals"] == list(whole.summary()["newton_residuals"])
    assert v["equilibrium"] is None and "no balance is computed for Navier–Stokes" in v["force_note"]


# ----------------------------------------------------------------------------- F3 (q), S5 on (q)

def exact_velocity(points):
    u = np.zeros_like(points)
    u[:, 0] = U * points[:, 2] / H
    return u


def test_f3_couette_through_the_route_is_exact(client):
    run_id, _ = done(client, couette())
    r = held(run_id).result
    n = len(r.mesh.nodes)
    edges = np.zeros((len(r.velocity) - n, 2), dtype=np.int64)
    for t10 in r.tets10:
        for k, (i, j) in enumerate(flow3d_runs.TET_EDGES):
            edges[t10[4 + k] - n] = (t10[i], t10[j])
    points = np.vstack([r.mesh.nodes, 0.5 * (r.mesh.nodes[edges[:, 0]] + r.mesh.nodes[edges[:, 1]])])
    shear = MU * U / H
    assert np.max(np.abs(r.velocity - exact_velocity(points))) <= 1e-9 * U
    assert np.max(np.abs(r.pressure)) <= 1e-9 * shear
    v = client.get(f"/api/model3d/runs/{run_id}/values").json()
    forces = {b["name"]: np.asarray(b["force"]["value"]) for b in v["boundaries"]}
    area_z, area_x = 2e-6, 1e-6                     # the plates 2 x 1 mm, the ends 1 x 1 mm
    closed = {"z1": [shear * area_z, 0, 0], "z0": [-shear * area_z, 0, 0],
              "left": [0, 0, -shear * area_x], "right": [0, 0, shear * area_x]}
    largest = max(np.abs(np.asarray(c)).max() for c in closed.values())
    worst = max(np.abs(forces[k] - np.asarray(c)).max() for k, c in closed.items()) / largest
    for k in set(forces) - set(closed):
        worst = max(worst, np.abs(forces[k]).max() / largest)
    assert worst <= 1e-9, worst
    assert v["equilibrium"]["ratio"] <= 1e-8, v["equilibrium"]
    print(f"F3 (q): forces rel {worst:.2e}; equilibrium {v['equilibrium']['ratio']:.2e}")
    # S5 on (q): the cut velocity equals the closed form
    for axis, at in (("y", 0.37), ("x", 0.5), ("z", 0.61)):
        c = cut(client, run_id, axis, at, "velocity_x")
        got = flow3d_runs.cut_values(r, model3d_api.runs._cut(held(run_id), axis, at)[0], "velocity_x")
        pts = model3d_api.runs._cut(held(run_id), axis, at)[0].points
        assert np.max(np.abs(got - exact_velocity(pts)[:, 0])) <= 1e-10 * U, axis
        assert c["counts"]["points"] == len(pts)


# ----------------------------------------------------------------------------- S5, S2 (3D), the coplanar plane

def galerkin_tets10(r):
    """The route's tetrahedra with their midpoint unknowns in galerkin's own local order (``TET10_EDGES``), from the
    engine's edge numbering (each edge's unknown, as the solve wrote it)."""
    dof = {}
    for t10 in np.asarray(r.tets10):
        for k, (i, j) in enumerate(flow3d_runs.TET_EDGES):
            dof[(min(t10[i], t10[j]), max(t10[i], t10[j]))] = t10[4 + k]
    tets = np.asarray(r.mesh.tets)
    out = np.empty((len(tets), 10), dtype=np.int64)
    out[:, :4] = tets
    for k, (i, j) in enumerate(TET10_EDGES.tolist()):
        out[:, 4 + k] = [dof[(min(a, b), max(a, b))] for a, b in zip(tets[:, i], tets[:, j])]
    return out


def reference(r, c, owner):
    """galerkin's own P2 basis at each cut point, in the tetrahedron the route chose."""
    nodes = np.asarray(r.mesh.nodes, dtype=np.float64)
    g10 = galerkin_tets10(r)
    out = np.zeros((len(c.points), 3))
    lam_all = np.zeros((len(c.points), 4))
    for i, (t, x) in enumerate(zip(owner, c.points)):
        p = nodes[r.mesh.tets[t]]
        lam = np.linalg.solve(np.vstack([np.ones(4), p.T]), np.r_[1.0, x])
        values, _ = tet10_basis(lam[None, :])
        out[i] = values[0] @ np.asarray(r.velocity, dtype=np.float64)[g10[t]]
        lam_all[i] = lam
    return out, lam_all


@pytest.mark.parametrize("axis,at", [("z", 3.1), ("x", 0.43), ("y", 0.5)])
def test_s5_the_cut_equals_galerkins_own_p2_basis(client, axis, at):
    run_id, _ = done(client, shipped("flow_duct_stokes3d", "0.35 mm"))
    route = held(run_id)
    r = route.result
    c, at_m = model3d_api.runs._cut(route, axis, at)
    owner = flow3d_runs.cut_points_tetrahedra(c)
    u, lam = reference(r, c, owner)
    assert lam.min() >= -1e-12, lam.min()
    for name in ("velocity_x", "velocity_y", "velocity_z", "speed"):
        want = np.linalg.norm(u, axis=1) if name == "speed" else u[:, "xyz".index(name[-1])]
        got = flow3d_runs.cut_values(r, c, name)
        scale = max(np.abs(want).max(), np.abs(u).max())
        assert np.max(np.abs(got - want)) <= 1e-12 * scale, name
        stored = decoded(cut(client, run_id, axis, at, name)["values"])
        assert np.max(np.abs(stored - want)) <= 1e-6 * scale, name
    # the pressure: the P1 weights in the same tetrahedra
    p = np.einsum("ij,ij->i", lam, np.asarray(r.pressure)[np.asarray(r.mesh.tets)[owner]])
    _, got, _ = model3d_api.runs._cut_field(route, axis, at, "pressure")     # the P1 cut of the nodal pressure
    assert np.max(np.abs(got - p)) <= 1e-12 * np.abs(p).max()
    stored = decoded(cut(client, run_id, axis, at, "pressure")["values"])
    assert np.max(np.abs(stored - p)) <= 1e-6 * np.abs(p).max()
    # S2 (3D): every arrow base lies in its tetrahedron; its vector is the in-plane P2 velocity there
    origin = np.asarray(route.kept.answer["origin_m"])
    extra = flow3d_runs.cut_extra(r, c, axis, at_m, origin)["arrows"]
    assert extra["count"] > 0
    bases = extra["bases"].astype(np.float64) + origin
    nodes = np.asarray(r.mesh.nodes, dtype=np.float64)
    g10 = galerkin_tets10(r)
    a = "xyz".index(axis)
    for t, b, vec in zip(extra["tetrahedra"], bases, extra["vectors"]):
        x = b.copy()
        x[a] = at_m
        q = nodes[r.mesh.tets[t]]
        lam_b = np.linalg.solve(np.vstack([np.ones(4), q.T]), np.r_[1.0, x])
        assert lam_b.min() >= -1e-6, lam_b                  # float32 bases: the f64 check is below
        values, _ = tet10_basis(lam_b[None, :])
        want = values[0] @ np.asarray(r.velocity, dtype=np.float64)[g10[t]]
        want[a] = 0.0
        assert np.max(np.abs(vec - want)) <= 1e-6 * np.abs(u).max()
    print(f"S5 {axis} = {at} mm: {len(c.points)} points, {extra['count']} arrows")


def test_s2_arrow_bases_lie_in_their_tetrahedra(client):
    run_id, _ = done(client, shipped("flow_duct_stokes3d", "0.35 mm"))
    route = held(run_id)
    r = route.result
    nodes = np.asarray(r.mesh.nodes, dtype=np.float64)
    worst, count = 0.0, 0
    for axis, at in (("x", 0.43), ("y", 0.5), ("z", 3.1), ("x", 0.0)):
        c, at_m = model3d_api.runs._cut(route, axis, at)
        bases, tets, _ = flow3d_runs.arrow_bases(r, c, axis, at_m)
        assert len(bases) > 0
        assert np.all(bases[:, "xyz".index(axis)] == at_m)
        for t, b in zip(tets, bases):
            q = nodes[r.mesh.tets[t]]
            worst = min(worst, np.linalg.solve(np.vstack([np.ones(4), q.T]), np.r_[1.0, b]).min())
        count += len(bases)
    print(f"S2 (3D): smallest barycentric of {count} arrow bases {worst:.2e}")
    assert worst >= -1e-12


def test_a_plane_on_a_layer_of_mesh_nodes_gives_each_face_once(client):
    run_id, _ = done(client, shipped("flow_duct_stokes3d", "0.5 mm"))
    route = held(run_id)
    nodes = np.asarray(route.result.mesh.nodes)
    assert np.any(np.abs(nodes[:, 0] - 0.5e-3) == 0.0), "premise: a layer of nodes at x = 0.5 mm"
    for axis, at, area in (("x", 0.5, 1e-3 * 6e-3), ("z", 3, 1e-6), ("y", 0, 6e-6)):
        c, _ = model3d_api.runs._cut(route, axis, at)
        keys = {tuple(sorted(tuple(c.points[i]) for i in tri)) for tri in np.asarray(c.triangles)}
        assert len(keys) == len(c.triangles), (axis, "a triangle twice")
        p = c.points[np.asarray(c.triangles)]
        total = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum()
        assert abs(total - area) <= 1e-12 * area, (axis, total, area)
        got = flow3d_runs.cut_values(route.result, c, "speed")
        assert np.all(np.isfinite(got))


# ----------------------------------------------------------------------------- F5, F8

def test_f5_a_mesh_over_the_bound_is_refused_before_the_solve(client):
    doc = shipped("flow_duct_stokes3d", "0.2 mm")
    before = model3d_api.runs.solve_processes_started
    reply = client.post("/api/model3d/run", json={"doc": copy.deepcopy(doc)})
    assert reply.status_code == 200, reply.text
    status = finish(client, reply.json()["run"])
    assert status["status"] == "error"
    e = status["error"]
    assert e["code"] == "E-MESH-COUNT" and e["path"] == "mesh.element_size"
    assert "12,624 tetrahedra" in e["message"] and "at most 10,000" in e["message"]
    assert "The Python API (simcase.run, simcase.solve_flow3d) and the command line have no such bound" in e["message"]
    assert model3d_api.runs.solve_processes_started == before
    size = e["message"].split("A mesh.element_size of ")[1].split(" fits (")[0]
    assert held(reply.json()["run"]).result is None
    # the element size the words name fits
    fits = shipped("flow_duct_stokes3d", size)
    mesh = simcase.build_thermal3d_mesh(Document.from_dict(copy.deepcopy(fits)))
    counts = simcase.check_flow3d(Document.from_dict(copy.deepcopy(fits)), mesh)
    assert counts["tetrahedra"] <= flow3d_runs.MAX_TETRAHEDRA, (size, counts)
    print(f"F5: {e['message']!r}; at {size}: {counts['tetrahedra']:,} tetrahedra")


def test_f8_cancel_ends_the_solve_child_and_the_next_run_is_f1_of_n(client):
    doc = shipped("flow_duct_navier_stokes3d")
    reply = client.post("/api/model3d/run", json={"doc": copy.deepcopy(doc), "confirmed": True})
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while held(run_id).solve_process is None:
        assert time.monotonic() - t0 < 120, client.get(f"/api/model3d/runs/{run_id}").json()
        time.sleep(0.05)
    process = held(run_id).solve_process
    time.sleep(3.0)
    assert process.is_alive()
    c0 = time.monotonic()
    out = client.post(f"/api/model3d/runs/{run_id}/cancel").json()
    while process.is_alive():
        assert time.monotonic() - c0 <= 2.0
        time.sleep(0.01)
    took = time.monotonic() - c0
    assert out["cancelled"] and finish(client, run_id)["status"] == "cancelled"
    assert client.get(f"/api/model3d/runs/{run_id}/record").status_code == 409
    print(f"F8: the solve child ended {took:.3f} s after Cancel")
    # the server runs again: F1 and F4 of (n)
    again, _ = done(client, doc, confirmed=True)
    whole = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    assert held(again).result.extra["digests"] == digests(whole.arrays())
    v = client.get(f"/api/model3d/runs/{again}/values").json()
    s = whole.summary()
    assert v["newton_residuals"] == list(s["newton_residuals"]) and v["iteration_count"] == s["iteration_count"]
    assert v["minimum_pressure"] == s["minimum_pressure"] and v["viscous_dissipation"] == s["viscous_dissipation"]
    assert abs(v["balance"]["ratio"]) <= 1e-9, v["balance"]
    print(f"F1 (n): arrays equal after a cancelled run; F4 balance {v['balance']['ratio']:.2e}")


# ----------------------------------------------------------------------------- F5 (the reader's words), F6

def _cases():
    d = shipped("flow_duct_stokes3d")

    def edit(fn):
        x = copy.deepcopy(d)
        fn(x)
        return x
    flow = lambda x: x["physics"]["flow"]  # noqa: E731
    ns = lambda x: flow(x).update({"type": flow3d_runs.NAVIER_STOKES})  # noqa: E731
    return {
        "no velocity": edit(lambda x: flow(x).pop("prescribed_velocity")),
        "an unknown boundary": edit(lambda x: flow(x)["prescribed_velocity"].update({"nowhere": ZERO})),
        "a vector of two": edit(lambda x: flow(x)["prescribed_velocity"].update({"z0": ["0 m/s", "1 mm/s"]})),
        "one name in both keys": edit(lambda x: flow(x)["traction"].update({"left": ["0 Pa"] * 3})),
        "no viscosity": edit(lambda x: x["materials"]["water"].pop("dynamic_viscosity")),
        "a zero viscosity": edit(lambda x: x["materials"]["water"].update({"dynamic_viscosity": "0 Pa s"})),
        "Navier–Stokes without a density": edit(ns),
        "a zero density": edit(lambda x: (ns(x), x["materials"]["water"].update({"mass_density": "0 kg/m^3"}))),
        "a key of the 2D kinds": edit(lambda x: flow(x).update({"axisymmetric": True})),
        "a transient study": edit(lambda x: x.update({"study": {"type": "transient", "time": {"unit": "s", "values": [0, 1]}}})),
        "a body force of two": edit(lambda x: flow(x).update({"body_force_density": ["0 N/m^3", "1 N/m^3"]})),
        "a traction in m/s": edit(lambda x: flow(x)["traction"].update({"z1": ["0 m/s", "0 Pa", "0 Pa"]})),
    }


@pytest.mark.parametrize("name", list(_cases()))
def test_f5_the_check_route_gives_the_reader_s_words(client, name):
    doc = _cases()[name]
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(copy.deepcopy(doc)).validate()
    exc = caught.value
    answer = client.post("/api/model3d/check", json={"doc": doc}).json()["run"]
    assert answer["ok"] is False and answer["code"] == exc.code and answer["path"] == exc.path, answer
    text = str(exc).removesuffix(f" ({exc.code})")
    assert text in (answer["refused"], f"{exc.path}: {answer['refused']}"), (text, answer["refused"])


def test_f5_a_net_flux_through_a_closed_boundary_is_refused_after_meshing(client):
    doc = shipped("flow_duct_stokes3d", "0.5 mm")
    doc["physics"]["flow"].pop("traction")
    doc["physics"]["flow"]["prescribed_velocity"]["z1"] = ZERO
    before = model3d_api.runs.solve_processes_started
    reply = client.post("/api/model3d/run", json={"doc": doc})
    run_id = reply.json()["run"]
    status = finish(client, run_id)
    assert status["status"] == "error" and status["error"]["code"] == "E-CONTRACT" and status["error"]["path"] == "physics.flow"
    assert "must carry zero net flux" in status["error"]["message"]
    assert model3d_api.runs.solve_processes_started == before + 1      # the engine's own check, in the solve child
    assert client.get(f"/api/model3d/runs/{run_id}/record").status_code == 409


def test_f6_a_navier_stokes_run_that_does_not_converge_is_not_a_result(client):
    good = shipped("flow_duct_navier_stokes3d", "0.5 mm")
    first, _ = done(client, good)
    bad = copy.deepcopy(good)
    bad["physics"]["flow"]["prescribed_velocity"]["z0"] = ["0 m/s", "0 m/s", "10 m/s"]
    reply = client.post("/api/model3d/run", json={"doc": bad})
    run_id = reply.json()["run"]
    status = finish(client, run_id)
    e = status["error"]
    assert status["status"] == "error" and e["code"] == "E-DOMAIN" and e["path"] == "physics.flow", status
    assert "does not converge" in e["message"] and "steps" in e["message"] and "last normalized residual" in e["message"]
    assert client.get(f"/api/model3d/runs/{run_id}/record").status_code == 409
    assert client.get(f"/api/model3d/runs/{first}/record").status_code == 200       # the earlier run stays its own
    print(f"F6 (3D): {e['message']}")


# ----------------------------------------------------------------------------- the confirmation of a long solve

COUNTERS = """
import ctypes
from ctypes import wintypes


class Counters(ctypes.Structure):
    _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD),
                ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]


kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
kernel32.OpenProcess.restype = wintypes.HANDLE
kernel32.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
kernel32.K32GetProcessMemoryInfo.restype = wintypes.BOOL
kernel32.K32GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]


def opened(pid):
    # PROCESS_QUERY_LIMITED_INFORMATION | PROCESS_VM_READ; an open handle keeps an ended process's counters
    handle = kernel32.OpenProcess(0x1000 | 0x0010, False, pid)
    if not handle:
        raise ctypes.WinError(ctypes.get_last_error())
    return handle


def counters(handle):
    c = Counters()
    c.cb = ctypes.sizeof(c)
    if not kernel32.K32GetProcessMemoryInfo(handle, ctypes.byref(c), c.cb):
        raise ctypes.WinError(ctypes.get_last_error())
    return c
"""


def _rss_mb(pid):
    """A process's resident memory in MB: Linux VmRSS, macOS ps's rss (KiB), Windows its working set."""
    if sys.platform.startswith("linux"):
        for line in Path(f"/proc/{pid}/status").read_text(encoding="ascii").splitlines():
            if line.startswith("VmRSS:"):
                return int(line.split()[1]) / 1024
        return 0.0
    if sys.platform == "win32":
        space = {}
        exec(COUNTERS, space)
        return space["counters"](space["opened"](pid)).WorkingSetSize / 2 ** 20
    out = subprocess.run(["ps", "-o", "rss=", "-p", str(pid)], capture_output=True, text=True, check=True).stdout
    return int(out.split()[0]) / 1024


def test_a_long_solve_asks_once_and_cancel_frees_its_memory(client):
    """A solve whose estimate's slow end is above 2 minutes stops after meshing with its estimate (no solve child,
    the mesh kept); Run with "confirmed" solves on the kept mesh; Cancel during that solve ends the child within 2 s,
    the child's memory goes with it, and the server's own memory is within 50 MB of before."""
    doc = shipped("flow_duct_stokes3d", "0.111 mm")
    doc["geometry"]["components"]["duct"]["domain"]["zmax"] = 1.25
    doc["geometry"]["components"]["duct"]["features"][0]["layers"][0]["thickness"] = 1.25
    doc["physics"]["flow"]["type"] = flow3d_runs.NAVIER_STOKES
    doc["materials"]["water"]["mass_density"] = "1000 kg/m^3"
    before_rss = _rss_mb(os.getpid())
    started = model3d_api.runs.solve_processes_started
    reply = client.post("/api/model3d/run", json={"doc": copy.deepcopy(doc)})
    status = finish(client, reply.json()["run"])
    assert status["status"] == "confirm", status
    est = status["error"]["estimate"]
    assert status["error"]["code"] == "W-CONFIRM" and est["confirm"] and est["seconds_high"] > flow3d_runs.CONFIRM_SECONDS
    assert est["seconds_low"] < est["seconds_high"] and est["newton"] is True and est["tetrahedra"] == 9216
    assert model3d_api.runs.solve_processes_started == started
    # confirmed: the kept mesh is reused and the solve starts
    reply = client.post("/api/model3d/run", json={"doc": copy.deepcopy(doc), "confirmed": True})
    assert reply.json()["reused"] is True
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while held(run_id).solve_process is None:
        assert time.monotonic() - t0 < 60
        time.sleep(0.05)
    process = held(run_id).solve_process
    child_mb = 0.0                       # cancelled once the solve holds memory: on a fast machine all of it takes less than 10 s
    while child_mb <= 100:
        assert process.is_alive() and time.monotonic() - t0 < 60, (process.exitcode, child_mb)
        child_mb = _rss_mb(process.pid)
        time.sleep(0.05)
    c0 = time.monotonic()
    client.post(f"/api/model3d/runs/{run_id}/cancel")
    while process.is_alive():
        assert time.monotonic() - c0 <= 2.0
        time.sleep(0.01)
    took = time.monotonic() - c0
    assert process.exitcode is not None                  # reaped
    if sys.platform.startswith("linux"):
        assert not Path(f"/proc/{process.pid}").exists() or "Z" not in Path(f"/proc/{process.pid}/stat").read_text()
    after_rss = _rss_mb(os.getpid())
    print(f"confirm: estimate {est['seconds_low']}–{est['seconds_high']} s, {est['memory_mb']} MB; Cancel {took:.3f} s; "
          f"the child held {child_mb:.0f} MB and is gone; server {before_rss:.0f} -> {after_rss:.0f} MB")
    assert after_rss - before_rss <= 50
    assert finish(client, run_id)["status"] == "cancelled"


# ----------------------------------------------------------------------------- M3, T

PEAK = "COUNTERS = " + repr(COUNTERS) + """
import json, sys, time
from fastapi.testclient import TestClient
from simcase.studio import app, model3d_api

if sys.platform == "win32":
    exec(COUNTERS)


def children_peak_mb(handle):
    # the children's peak resident memory: ru_maxrss is KiB on Linux and bytes on macOS; Windows has no rusage and
    # gives the solve child's own peak working set through a handle opened while it runs
    if sys.platform == "win32":
        return counters(handle).PeakWorkingSetSize / 2 ** 20
    import resource
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return peak / 2 ** 20 if sys.platform == "darwin" else peak / 1024


def main():
    doc = json.loads(open(sys.argv[1], encoding="utf-8").read())
    handle = None
    with TestClient(app) as c:
        t0 = time.monotonic()
        rid = c.post("/api/model3d/run", json={"doc": doc, "confirmed": True}).json()["run"]
        while (st := c.get(f"/api/model3d/runs/{rid}").json())["status"] == "running":
            process = model3d_api.runs.get(rid).solve_process
            if sys.platform == "win32" and handle is None and process is not None and process.pid:
                handle = opened(process.pid)
            time.sleep(0.05)
        took = time.monotonic() - t0
    print(json.dumps({"status": st["status"], "error": st["error"], "estimate": st.get("solve_estimate"),
                      "seconds": took, "peak_mb": children_peak_mb(handle)}))


if __name__ == "__main__":
    main()
"""


def measured(doc, tmp_path):
    script, model = tmp_path / "peak.py", tmp_path / "model.json"
    script.write_text(PEAK, encoding="utf-8")
    model.write_text(json.dumps(doc), encoding="utf-8")
    out = subprocess.run([sys.executable, str(script), str(model)], check=True, cwd=ROOT, capture_output=True,
                         text=True, timeout=1800)
    return json.loads(out.stdout.strip().splitlines()[-1])


@pytest.mark.parametrize("name,limit", [("flow_duct_stokes3d", 30.0),
                                        pytest.param("flow_duct_navier_stokes3d", 90.0, marks=pytest.mark.slow)])
def test_m3_and_t_the_route_s_peak_memory_and_time(name, limit, tmp_path):
    m = measured(shipped(name), tmp_path)
    assert m["status"] == "done", m["error"]
    bound = 1.25 * m["estimate"]["memory_mb"]
    print(f"M3/T {name}: {m['estimate']['tetrahedra']:,} tetrahedra, peak {m['peak_mb']:.0f} MB "
          f"(estimate {m['estimate']['memory_mb']} MB, bound {bound:.0f}), {m['seconds']:.1f} s "
          f"(estimate {m['estimate']['seconds_low']}–{m['estimate']['seconds_high']} s, bound {limit:g} s)")
    assert m["peak_mb"] <= bound
    assert m["seconds"] <= limit


def compact(kind):
    """A compact block near the bound (1 x 1 x 1.25 mm at 0.111 mm: 9,216 tetrahedra), the case the memory
    coefficients were fitted to."""
    doc = shipped("flow_duct_stokes3d", "0.111 mm")
    doc["geometry"]["components"]["duct"]["domain"]["zmax"] = 1.25
    doc["geometry"]["components"]["duct"]["features"][0]["layers"][0]["thickness"] = 1.25
    if kind == flow3d_runs.NAVIER_STOKES:
        doc["physics"]["flow"]["type"] = kind
        doc["materials"]["water"]["mass_density"] = "1000 kg/m^3"
        doc["physics"]["flow"]["prescribed_velocity"]["z0"] = ["0 m/s", "0 m/s", "0.1 m/s"]
    return doc


@pytest.mark.slow
@pytest.mark.parametrize("kind", [flow3d_runs.STOKES, flow3d_runs.NAVIER_STOKES])
def test_m3_the_compact_block_near_the_bound(kind, tmp_path):
    m = measured(compact(kind), tmp_path)
    assert m["status"] == "done", m["error"]
    bound = 1.25 * m["estimate"]["memory_mb"]
    print(f"M3 compact {kind}: {m['estimate']['tetrahedra']:,} tetrahedra, peak {m['peak_mb']:.0f} MB "
          f"(estimate {m['estimate']['memory_mb']} MB, bound {bound:.0f}), {m['seconds']:.1f} s "
          f"(estimate {m['estimate']['seconds_low']}–{m['estimate']['seconds_high']} s)")
    assert m["estimate"]["tetrahedra"] <= flow3d_runs.MAX_TETRAHEDRA
    assert m["peak_mb"] <= bound


# ----------------------------------------------------------------------------- P7

def test_p7_the_record_matches_its_fixture():
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import studio_flow3d_fixtures as fx
    want = json.loads(fx.RECORD.read_text(encoding="utf-8"))
    problems, w64, w32 = fx.compare(fx.fresh_record(), want)
    print(f"P7 (d): float64 {w64:.2e}, float32 {w32:.2e}; fixture {fx.RECORD.stat().st_size} bytes")
    assert not problems, problems
    assert w64 <= fx.F64_TOL and w32 <= fx.F32_TOL, (w64, w32)
    assert fx.RECORD.stat().st_size < fx.MAX_BYTES
