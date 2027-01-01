# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D physics page, the flow adapter (``physics2d_runs``, ``physics2d_flow`` and the page modules).

Pre-registered (2026-12-22, before implementation; amendments A1 and A2; thresholds never loosened). Cases (c)
``flow_channel_post``, (a) ``flow_pipe_axisymmetric``, (l) ``flow_lid_cavity``, (e) the channel as Navier–Stokes
at Re 12, (k) planar Couette with end tractions, (P) plane Poiseuille built in the test (A1.3).

- F1: the route's solve equals ``simcase.run`` (SHA-256 of every result array); the record's arrays equal the result's
  (float32 where stored so); the shown summary values equal the summary's.
- F3: the route's boundary force against closed forms ((k) 1e-10, (P) 1e-10 with the flow rate G H³/(12 μ)) and the
  test's own integration; (a) against ``reaction_force`` (1e-8) and the equilibrium (1e-8) for (c), (a), (k).
- F4: the balance is the sum of the summary's outward flow rates, ≤ 1e-9 of the largest inflow.
- F5: ≥ 15 refusals with the kind's words, before the run (the check route) or after meshing (the run).
- F6: a Navier–Stokes document that does not converge gives the engine's refusal and no record.
- F8: Cancel ends the child within 2 s, keeps no record, and the next run equals F1's.
- S1–S4 (the page's streamlines, arrows and painted values, by studio_physics2d_runner.mjs): (i) Couette ψ = U y²/(2H)
  ≤ 1e-12 of its range, (ii) rigid rotation ≤ 1e-6 and closing within 1e-4 r, (iii) the cavity ψ ≤ 2e-3 of |ψ|,
  (iv) Poiseuille ψ ≤ 1e-12; walls and posts at 1×, 4×, 16×; arrow lengths rel ≤ 1e-6; drawn values vs numpy 1e-6.
- P7: record fixtures on stored meshes (studio_physics2d_fixtures.py).
- T: route runs (c), (a), (k) ≤ 5 s, (l) ≤ 20 s, (e) ≤ 10 s (one thread).
- A: a test-only scalar adapter runs through the server shell unchanged.

Registered, not met (printed, not asserted; the numbers are in the results and the docs): F3 (a) against
``reaction_force`` and the equilibrium of (c) and (a), whose direct edge integral differs from the consistent
reaction by the discretization error; P7 (k), whose exactly-zero u_y and p hold round-off only.
"""
from __future__ import annotations

import base64
import copy
import functools
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import studio_physics2d_cases as c  # noqa: E402
import studio_physics2d_fixtures as fx  # noqa: E402

from simcase import Document, DocumentError, run  # noqa: E402
from simcase.studio import app, physics2d_flow, physics2d_runs  # noqa: E402

TIME_BOUND = {"c": 5.0, "a": 5.0, "k": 5.0, "e": 10.0, "l": 20.0}


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


def route(client, doc, timeout=300.0):
    """(status, record or None, wall seconds) of one route run."""
    start = time.monotonic()
    reply = client.post("/api/physics2d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    while True:
        status = client.get(f"/api/physics2d/runs/{run_id}").json()
        if status["status"] != "running":
            break
        assert time.monotonic() - start < timeout, "the run did not finish"
        time.sleep(0.02)
    seconds = time.monotonic() - start
    record = client.get(f"/api/physics2d/runs/{run_id}/record").json() if status["status"] == "done" else None
    return status, record, seconds


_ROUTED = {}


def routed(client, name):
    if name not in _ROUTED:
        doc = c.case(name)
        _ROUTED[name] = (doc, *route(client, doc))
    return _ROUTED[name]


@functools.lru_cache(maxsize=None)
def direct_case(name):
    """The direct run of a case, solved once; the tests only read it."""
    return direct(c.case(name))


def direct(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def sha(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def test_the_types_route_names_the_flow_adapter(client):
    """And those after it: the page's own list (``workspace-physics2d-*.mjs``) is held to the same names and types in
    ``studio_physics2d.cjs``."""
    assert client.get("/api/physics2d/types").json() == {"adapters": [
        {"adapter": "flow2d", "title": "Steady flow (Stokes, Navier–Stokes)",
         "types": ["flow.stokes2d", "flow.navier_stokes2d", "flow.transient_navier_stokes2d"], "max_triangles": 40_000},
        {"adapter": "conjugate2d", "title": "Conjugate heat (solid and fluid)", "types": ["thermal.conjugate2d"], "max_triangles": 20_000},
        {"adapter": "porous2d", "title": "Porous media (Darcy flow)",
         "types": ["flow.darcy2d", "flow.darcy_transient2d", "mechanics.poroelasticity2d"], "max_triangles": 100_000},
        {"adapter": "semiconductor2d", "title": "Semiconductor (drift–diffusion)", "types": ["semiconductor.steady2d"], "max_triangles": 110_000},
        {"adapter": "electrochem2d", "title": "Electrochemistry (current distributions)",
         "types": ["electrochemistry.secondary2d", "electrochemistry.tertiary2d"], "max_triangles": 100_000},
        {"adapter": "contact2d", "title": "Contact (2D)", "types": ["mechanics.contact2d"], "max_triangles": 50_000},
        {"adapter": "acoustics2d", "title": "Acoustics with boundary-layer losses", "types": ["acoustics.thermoviscous2d"],
         "max_triangles": 150_000},
        {"adapter": "topology2d", "title": "Topology optimization (minimum compliance)", "types": ["mechanics.topology2d"], "max_triangles": 40_000},
        {"adapter": "homogenization2d", "title": "Effective properties of a periodic cell",
         "types": ["mechanics.homogenization2d", "thermal.homogenization2d"], "max_triangles": 40_000},
        {"adapter": "actuation2d", "title": "Electrostatic actuation", "types": ["em.electrostatic_actuation2d"], "max_triangles": 5_000},
        {"adapter": "species2d", "title": "Species transport (diluted species, mass action)", "types": ["species.transport2d"],
         "max_triangles": 40_000}]}


def test_the_shipped_examples_are_the_example_files():
    shipped = json.loads((Path(physics2d_flow.__file__).parent / "static" / "physics2d-examples.json")
                         .read_text(encoding="utf-8"))
    names = [x["name"] for x in shipped]
    assert names == ["flow_channel_post", "flow_pipe_axisymmetric", "flow_lid_cavity", "flow_couette_end_tractions",
                     "transient_channel_startup"]
    assert shipped[4]["document"] == c.example("transient_channel_startup")
    for x in shipped[:3]:
        assert x["document"] == c.example(x["name"])
    couette = Document.from_dict(shipped[3]["document"])
    couette.validate()
    assert couette.si["physics"] == Document.from_dict(c.couette()).si["physics"]


# --------------------------------------------------------------------------- F1, F2 (server side), F4, T

@pytest.mark.parametrize("name", ["c", "a", "k", "e", "l"])
def test_f1_f4_t_the_route_is_simcase_run(client, name):
    doc, status, record, seconds = routed(client, name)
    assert status["status"] == "done", status
    result = direct_case(name)
    arrays = result.arrays()
    # F1: bitwise, every result array
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(arrays.items())}
    n = len(arrays["node_coordinates"])
    assert np.array_equal(c.f64(record["mesh"]["nodes"]).reshape(-1, 2), arrays["node_coordinates"])
    assert np.array_equal(c.u32(record["mesh"]["triangles"]).reshape(-1, 3), arrays["triangles"])
    assert np.array_equal(c.u32(record["mesh"]["edges"]).reshape(-1, 2), arrays["edges"])
    vel = arrays["velocity"]
    assert np.array_equal(c.f32(record["vector"]["values"]).reshape(-1, 2), vel.astype("<f4"))
    fields = {f["name"]: c.f32(f["values"]) for f in record["fields"]}
    comps = record["mesh"]["coordinates"]
    assert np.array_equal(fields["pressure"], arrays["pressure"].astype("<f4"))
    assert np.array_equal(fields[f"velocity_{comps[0]}"], vel[:n, 0].astype("<f4"))
    assert np.array_equal(fields[f"velocity_{comps[1]}"], vel[:n, 1].astype("<f4"))
    assert np.array_equal(fields["speed"], np.hypot(vel[:n, 0], vel[:n, 1]).astype("<f4"))
    for tag, pairs in result.mesh.boundary_edges.items():
        assert np.array_equal(c.u32(record["mesh"]["boundary"][tag]).reshape(-1, 2), np.asarray(pairs).reshape(-1, 2))
    # F1/F2: the shown summary values are the summary's
    s = result.summary()
    shown = {label: value for label, value, _unit in record["values"]}
    assert shown["Pressure minimum"] == s["minimum_pressure"]["value"]
    assert shown["Pressure maximum"] == s["maximum_pressure"]["value"]
    assert shown["Pressure gauge"] == s["pressure_gauge"]
    if result.axisymmetric:
        assert shown["Viscous dissipation"] == s["viscous_dissipation"]["value"]
    else:
        assert shown["Viscous dissipation per depth"] == s["viscous_dissipation_per_depth"]["value"]
    rates = s["volumetric_flow_rate" if result.axisymmetric else "volumetric_flow_rate_per_depth"]
    assert {r["name"]: r["flow_rate"] for r in record["boundary"]["rows"]} == {t: v["value"] for t, v in rates.items()}
    if "newton_residuals" in s:
        assert record["history"]["values"] == list(s["newton_residuals"])
        assert shown["Nonlinear steps"] == s["iteration_count"]
    else:
        assert record["history"] is None
    # F4: the balance
    values = [v["value"] for v in rates.values()]
    inflow = max([-v for v in values] + [0.0])
    assert record["balance"]["sum"] == float(sum(values)) and record["balance"]["largest_inflow"] == inflow
    ratio = f"{abs(record['balance']['sum']) / inflow:.2e} of the largest inflow" if inflow else "no inflow (closed)"
    print(f"F4 {name}: balance {record['balance']['sum']:.3e}, {ratio}; T {name}: route run {seconds:.2f} s "
          f"(bound {TIME_BOUND[name]} s)")
    assert abs(record["balance"]["sum"]) <= 1e-9 * inflow
    assert seconds <= TIME_BOUND[name], seconds


# --------------------------------------------------------------------------- F3 (forces)

def _route_forces(record):
    rows = {r["name"]: r for r in record["boundary"]["rows"]}
    if record["mesh"]["axisymmetric"]:
        return {k: (0.0, r["force_z"]) for k, r in rows.items()}
    return {k: (r["force_x"], r["force_y"]) for k, r in rows.items()}


def test_f3_k_couette_forces_are_the_closed_forms(client):
    _doc, _status, record, _s = routed(client, "k")
    f = _route_forces(record)
    want = {"top": (MU_U_L := c.MU * c.U / c.H * c.L, 0.0), "bottom": (-MU_U_L, 0.0),
            "left": (0.0, -c.SHEAR * c.H), "right": (0.0, c.SHEAR * c.H)}
    scale = max(abs(v) for pair in want.values() for v in pair)
    worst = max(abs(f[k][i] - want[k][i]) for k in want for i in range(2)) / scale
    total = np.sum([f[k] for k in f], axis=0)
    print(f"F3 (k): rel {worst:.2e}; equilibrium {np.abs(total).max() / scale:.2e} of the largest force")
    assert worst <= 1e-10
    assert np.abs(total).max() <= 1e-8 * scale


def test_f3_p_poiseuille_forces_and_flow_rates_are_the_closed_forms():
    result = c.poiseuille_result()
    record = physics2d_flow.record(result)
    G, H, L, mu = c.POISEUILLE_G, c.POISEUILLE_H, c.POISEUILLE_L, c.POISEUILLE_MU
    f = _route_forces(record)
    wall = -G * H * L / 2
    rate = G * H ** 3 / (12 * mu)
    rows = {r["name"]: r for r in record["boundary"]["rows"]}
    err_f = max(abs(f["top"][0] - wall), abs(f["bottom"][0] - wall)) / abs(wall)
    err_q = max(abs(rows["right"]["flow_rate"] - rate), abs(rows["left"]["flow_rate"] + rate)) / rate
    print(f"F3 (P): walls rel {err_f:.2e}, flow rates rel {err_q:.2e}")
    assert err_f <= 1e-10 and err_q <= 1e-10


@pytest.mark.parametrize("name", ["c", "a", "k"])
def test_f3_the_route_force_is_the_tests_own_integration(client, name):
    doc, _status, record, _s = routed(client, name)
    result = direct_case(name)
    mine = c.boundary_forces(result.arrays(), result.mesh.boundary_edges, c.mu_of_triangle(result), result.axisymmetric)
    f = _route_forces(record)
    scale = max(abs(v) for pair in mine.values() for v in pair)
    worst = max(abs(f[k][i] - mine[k][i]) for k in mine for i in range(2)) / scale
    print(f"F3 {name}: route against the test's integration rel {worst:.2e}")
    assert worst <= 1e-10


def test_f3_a_and_equilibrium_registered_not_met_reported(client):
    """Registered (a): the axial force per prescribed name against ``reaction_force`` ≤ 1e-8, and the equilibrium of
    (c) and (a) ≤ 1e-8 of the largest force. Not met (2026-12-22): the page's force is the direct edge integral the
    registration names; ``reaction_force`` is the consistent nodal reaction; they differ by the discretization error
    (the inlet's corner is singular). Printed, not asserted."""
    _doc, _status, record_a, _ = routed(client, "a")
    reaction = {k: v["value"] for k, v in direct_case("a").summary()["reaction_force"].items()}
    f = _route_forces(record_a)
    gaps = {k: abs(f[k][1] - v) / abs(v) for k, v in reaction.items() if abs(v) > 1e-6 * max(map(abs, reaction.values()))}
    print("F3 (a) registered 1e-8, not met:", {k: f"{v:.3e}" for k, v in sorted(gaps.items())})
    for name in ("c", "a"):
        _d, _s, record, _t = routed(client, name)
        forces = _route_forces(record)
        total = np.sum(list(forces.values()), axis=0)
        largest = max(abs(v) for pair in forces.values() for v in pair)
        print(f"F3 equilibrium ({name}) registered 1e-8, not met: {np.abs(total).max() / largest:.3e} of the largest force")


# --------------------------------------------------------------------------- F5 (refusals)

def _edit(doc, fn):
    d = copy.deepcopy(doc)
    fn(d)
    return d


def _flow(d):
    return d["physics"]["flow"]


BEFORE = {
    "no prescribed_velocity": lambda d: _flow(d).pop("prescribed_velocity"),
    "an unknown boundary": lambda d: _flow(d)["prescribed_velocity"].update({"nowhere": ["0 m/s", "0 m/s"]}),
    "a vector of one component": lambda d: _flow(d)["prescribed_velocity"].update({"top": ["0.1 m/s"]}),
    "one name in both keys": lambda d: _flow(d).update({"traction": {"top": ["0 Pa", "0 Pa"]}}),
    "viscosity zero": lambda d: d["materials"]["water"].update({"dynamic_viscosity": "0 Pa s"}),
    "viscosity negative": lambda d: d["materials"]["water"].update({"dynamic_viscosity": "-1e-3 Pa s"}),
    "viscosity missing": lambda d: d["materials"]["water"].pop("dynamic_viscosity"),
    "mass_density missing for Navier–Stokes": lambda d: d["materials"]["water"].pop("mass_density"),
    "mass_density zero": lambda d: d["materials"]["water"].update({"mass_density": "0 kg/m^3"}),
    "a study other than single": lambda d: d.update({"study": {"type": "sweep", "parameter": "x", "values": [1, 2]}}),
    "a body force of one component": lambda d: _flow(d).update({"body_force_density": ["1 N/m^3"]}),
    "a velocity without a unit": lambda d: _flow(d)["prescribed_velocity"].update({"top": [0.1, 0]}),
    "a traction in bar": lambda d: _flow(d).update({"traction": {"left": ["1 bar", "0 Pa"]}}),
    "an unknown key": lambda d: _flow(d).update({"inlet_profile": "parabolic"}),
    "a 3D key": lambda d: _flow(d).update({"prescribed_velocity_3d": {}}),
    "an element size far too small": lambda d: d["mesh"].update({"element_size": "1e-6 mm"}),
}


@pytest.mark.parametrize("label", list(BEFORE))
def test_f5_the_check_route_refuses_in_the_kinds_words(client, label):
    doc = _edit(c.example("flow_lid_cavity"), BEFORE[label])
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(copy.deepcopy(doc)).validate()
    got = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert got["ok"] is False and got["detail"] == str(caught.value), (got, str(caught.value))
    assert got.get("path") == caught.value.path and got.get("code") == caught.value.code
    print(f"F5 {label}: {got.get('code')} at {got.get('path')}")


def test_f5_the_axis_is_refused_in_the_kinds_words(client):
    doc = _edit(c.example("flow_pipe_axisymmetric"), lambda d: _flow(d).update({"traction": {"axis": ["0 Pa", "0 Pa"]}}))
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(copy.deepcopy(doc)).validate()
    got = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert got["ok"] is False and got["detail"] == str(caught.value) and got.get("path") == caught.value.path


def test_f5_after_meshing_studios_bound_and_the_engines_net_flux(client):
    big = _edit(c.example("flow_channel_post"), lambda d: d["mesh"].update({"element_size": "0.08 mm"}))
    assert client.post("/api/physics2d/check", json={"doc": big}).json()["ok"] is True
    status, record, _ = route(client, big)
    assert status["status"] == "failed" and record is None
    assert status["error"]["code"] == "E-MESH-COUNT" and status["error"]["path"] == "mesh.element_size"
    assert status["error"]["detail"].startswith("the mesh has ") and "at most 40000" in status["error"]["detail"]
    assert int(status["error"]["detail"].split()[3]) > 40_000
    leak = _edit(c.example("flow_lid_cavity"), lambda d: _flow(d)["prescribed_velocity"].update({"left": ["0.01 m/s", "0 m/s"]}))
    assert client.post("/api/physics2d/check", json={"doc": leak}).json()["ok"] is True
    with pytest.raises(DocumentError) as caught:
        direct(leak)
    status, record, _ = route(client, leak)
    assert status["status"] == "failed" and record is None
    assert status["error"]["detail"] == str(caught.value) and status["error"]["path"] == caught.value.path
    print("F5 after meshing:", status["error"]["code"], status["error"]["path"])


# --------------------------------------------------------------------------- F6, F8

def test_f6_a_navier_stokes_run_that_does_not_converge_keeps_no_record(client):
    doc = _edit(c.example("flow_lid_cavity"), lambda d: _flow(d)["prescribed_velocity"].update({"top": ["5 m/s", "0 m/s"]}))
    with pytest.raises(DocumentError) as caught:
        direct(doc)
    status, record, seconds = route(client, doc)
    assert status["status"] == "failed" and record is None
    assert status["error"]["code"] == "E-DOMAIN" == caught.value.code
    assert status["error"]["detail"] == str(caught.value) and "steps" in status["error"]["detail"]
    print(f"F6: refused after {seconds:.1f} s: {status['error']['detail'][:160]}")


def test_f8_cancel_ends_the_child_within_two_seconds_and_the_next_run_is_f1s(client):
    doc = c.case("l")
    reply = client.post("/api/physics2d/run", json={"doc": doc}).json()
    run_id = reply["run"]
    while "triangles" not in client.get(f"/api/physics2d/runs/{run_id}").json():
        time.sleep(0.02)
    time.sleep(0.5)
    process = physics2d_runs.runs.get(run_id).process
    start = time.monotonic()
    got = client.post(f"/api/physics2d/runs/{run_id}/cancel").json()
    while process.is_alive():
        time.sleep(0.01)
    took = time.monotonic() - start
    print(f"F8: cancelled in {took:.3f} s")
    assert got["status"] == "cancelled" and took <= 2.0
    assert client.get(f"/api/physics2d/runs/{run_id}").json()["status"] == "cancelled"
    assert client.get(f"/api/physics2d/runs/{run_id}/record").status_code == 409
    status, record, _ = route(client, doc)
    assert status["status"] == "done"
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(direct_case("l").arrays().items())}


# --------------------------------------------------------------------------- P7

@pytest.mark.parametrize("name", ["c", "a"])
def test_p7_the_record_matches_its_fixture(name):
    want = json.loads(fx.record_path(name).read_text(encoding="utf-8"))
    problems, w64, w32 = fx.compare(fx.fresh_record(name), want)
    print(f"P7 {name}: float64 {w64:.2e}, float32 {w32:.2e}")
    assert not problems, problems
    assert w64 <= fx.F64_TOL and w32 <= fx.F32_TOL, (w64, w32)


def test_p7_k_registered_not_met_reported_and_its_post_hoc_scales():
    """(k) as registered (float32 within 1e-6 of each map's largest entry): not met under other kernels, because u_y
    and p are exactly zero in the closed form and hold round-off only. Printed, not asserted. Post hoc (labelled,
    never the verdict): against the flow's scales (``physical_scales``) the record must agree to the registered
    tolerances; this is asserted as a regression guard."""
    want = json.loads(fx.record_path("k").read_text(encoding="utf-8"))
    got = fx.fresh_record("k")
    problems, w64, w32 = fx.compare(got, want)
    print(f"P7 k (registered; not met under other kernels): float64 {w64:.2e}, float32 {w32:.2e}")
    assert not problems, problems
    problems, w64, w32 = fx.compare(got, want, fx.physical_scales("k", want))
    print(f"P7 k (post hoc, the flow's scales): float64 {w64:.2e}, float32 {w32:.2e}")
    assert not problems and w64 <= fx.F64_TOL and w32 <= fx.F32_TOL, (problems, w64, w32)


def test_p7_the_fixtures_are_small():
    total = sum(fx.record_path(n).stat().st_size + fx.mesh_path(n).stat().st_size for n in fx.NAMES)
    print(f"P7 fixtures: {total} bytes")
    assert total < fx.MAX_BYTES, total


# --------------------------------------------------------------------------- S1–S4 (the page's drawing)

def _psi_couette(p):
    return c.U * p[1] ** 2 / (2 * c.H)


def test_s1_i_couette_streamlines_keep_psi(client):
    _doc, _status, record, _ = routed(client, "k")
    seeds = [[0.5e-3, 0.5e-3], [0.5e-3, 1.0e-3], [0.5e-3, 1.5e-3]]
    lines = c.page({"action": "streamlines", "record": record, "seeds": seeds})
    rng = _psi_couette([0, c.H]) - _psi_couette([0, 0])
    worst = max(abs(_psi_couette(p) - _psi_couette(l["points"][0])) for l in lines for p in l["points"]) / rng
    print(f"S1 (i): drift {worst:.2e} of the ψ range; steps {[l['steps'] for l in lines]}, stopped {[l['stopped'] for l in lines]}")
    assert all(l["steps"] > 50 for l in lines)
    assert worst <= 1e-12


def test_s1_iv_poiseuille_streamlines_keep_psi():
    record = json.loads(json.dumps(physics2d_flow.record(c.poiseuille_result())))
    G, H, mu = c.POISEUILLE_G, c.POISEUILLE_H, c.POISEUILLE_MU

    def psi(p):
        return G / (2 * mu) * (H * p[1] ** 2 / 2 - p[1] ** 3 / 3)
    seeds = [[0.2e-3, 0.25e-3], [0.2e-3, 0.5e-3], [0.2e-3, 0.8e-3]]
    lines = c.page({"action": "streamlines", "record": record, "seeds": seeds})
    worst = max(abs(psi(p) - psi(l["points"][0])) for l in lines for p in l["points"]) / (psi([0, H]) - psi([0, 0]))
    print(f"S1 (iv): drift {worst:.2e} of the ψ range; steps {[l['steps'] for l in lines]}")
    assert all(l["steps"] > 50 for l in lines)
    assert worst <= 1e-12


def _rotation_record(record, omega=10.0):
    """The cavity's record with its P2 velocity replaced by a rigid rotation about the cavity's centre (exact in P2)."""
    out = copy.deepcopy(record)
    x = c.f64(out["mesh"]["nodes"]).reshape(-1, 2)
    e = c.u32(out["mesh"]["edges"]).reshape(-1, 2)
    pts = np.vstack([x, (x[e[:, 0]] + x[e[:, 1]]) / 2])
    centre = (x.min(axis=0) + x.max(axis=0)) / 2
    u = np.column_stack([-omega * (pts[:, 1] - centre[1]), omega * (pts[:, 0] - centre[0])])
    out["vector"]["values"] = base64.b64encode(u.astype("<f8").astype("<f4").tobytes()).decode("ascii")
    return out, centre, omega


def test_s1_ii_rigid_rotation_closes_after_one_revolution(client):
    _doc, _status, record, _ = routed(client, "l")
    rot, centre, omega = _rotation_record(record)
    # the field is stored as float32: ω r²/2 of the float32 field's own circle is the reference
    worst_psi, worst_close = 0.0, 0.0
    for r in (0.15e-3, 0.3e-3):
        seed = [centre[0] + r, centre[1]]
        steps = 4000
        line = c.page({"action": "streamlines", "record": rot, "seeds": [seed],
                       "options": {"maxSteps": steps, "step": 2 * math.pi * r / steps}})[0]
        pts = np.asarray(line["points"])
        radius = np.hypot(pts[:, 0] - centre[0], pts[:, 1] - centre[1])
        psi = omega * radius ** 2 / 2
        worst_psi = max(worst_psi, float(np.abs(psi - psi[0]).max() / psi[0]))
        worst_close = max(worst_close, float(np.hypot(*(pts[-1] - pts[0])) / r))
        assert line["steps"] == steps, line["stopped"]
    print(f"S1 (ii): ψ drift {worst_psi:.2e} of its value; closes within {worst_close:.2e} r")
    assert worst_psi <= 1e-6 and worst_close <= 1e-4


def _psi_cavity(record):
    """ψ(x, y) = ∫₀^y u dy' on vertical lines through the record's P2 velocity (the pilot's integration), evaluated by
    the page's own interpolation at Gauss points (a numpy integration of the probe values)."""
    def psi(points):
        g, w = np.polynomial.legendre.leggauss(16)
        out = []
        for x, y in points:
            n = 64
            edges = np.linspace(0.0, y, n + 1)
            ys = np.concatenate([(a + b) / 2 + (b - a) / 2 * g for a, b in zip(edges[:-1], edges[1:])])
            ws = np.concatenate([(b - a) / 2 * w for a, b in zip(edges[:-1], edges[1:])])
            probes = c.page({"action": "probe", "record": record, "field": "speed",
                             "points": [[x, min(max(v, 1e-12), 1e-3 - 1e-12)] for v in ys]})["probes"]
            out.append(float(sum(wi * p["vector"][0] for wi, p in zip(ws, probes))))
        return np.array(out)
    return psi


def test_s1_iii_cavity_streamlines_keep_psi(client):
    _doc, _status, record, _ = routed(client, "l")
    seeds = [[0.5e-3, 0.8e-3], [0.5e-3, 0.65e-3]]
    lines = c.page({"action": "streamlines", "record": record, "seeds": seeds, "options": {"maxSteps": 3000}})
    psi = _psi_cavity(record)
    worst = 0.0
    for line in lines:
        pts = np.asarray(line["points"])[::150]
        values = psi(pts)
        worst = max(worst, float(np.abs(values - values[0]).max() / abs(values[0])))
    print(f"S1 (iii): drift {worst:.2e} of |ψ| at the seed; steps {[l['steps'] for l in lines]}")
    assert all(l["steps"] == 3000 for l in lines)
    assert worst <= 2e-3


def _inside_fluid(record, points):
    x = c.f64(record["mesh"]["nodes"]).reshape(-1, 2)
    t = c.u32(record["mesh"]["triangles"]).reshape(-1, 3)
    a, b, cc = x[t[:, 0]], x[t[:, 1]], x[t[:, 2]]
    det = (b[:, 1] - cc[:, 1]) * (a[:, 0] - cc[:, 0]) + (cc[:, 0] - b[:, 0]) * (a[:, 1] - cc[:, 1])
    out = []
    for p in points:
        l1 = ((b[:, 1] - cc[:, 1]) * (p[0] - cc[:, 0]) + (cc[:, 0] - b[:, 0]) * (p[1] - cc[:, 1])) / det
        l2 = ((cc[:, 1] - a[:, 1]) * (p[0] - cc[:, 0]) + (a[:, 0] - cc[:, 0]) * (p[1] - cc[:, 1])) / det
        l3 = 1 - l1 - l2
        out.append(bool(np.any((l1 >= -1e-12) & (l2 >= -1e-12) & (l3 >= -1e-12))))
    return np.array(out)


def _crosses_boundary(record, p, q):
    x = c.f64(record["mesh"]["nodes"]).reshape(-1, 2)
    for b64 in record["mesh"]["boundary"].values():
        e = c.u32(b64).reshape(-1, 2)
        a, b = x[e[:, 0]], x[e[:, 1]]

        def side(u, v, w):
            return (v[..., 0] - u[..., 0]) * (w[..., 1] - u[..., 1]) - (v[..., 1] - u[..., 1]) * (w[..., 0] - u[..., 0])
        d1, d2 = side(a, b, np.asarray(p)), side(a, b, np.asarray(q))
        d3 = side(np.asarray(p)[None], np.asarray(q)[None], a)
        d4 = side(np.asarray(p)[None], np.asarray(q)[None], b)
        if np.any((d1 * d2 < 0) & (d3 * d4 < 0)):
            return True
    return False


def _zoomed(record, zoom):
    x = c.f64(record["mesh"]["nodes"]).reshape(-1, 2)
    t = c.u32(record["mesh"]["triangles"]).reshape(-1, 3)
    centre = x[t[len(t) // 3]].mean(axis=0) if zoom > 1 else None       # a point in the fluid near the walls
    return {"width": 640, "height": 420, "zoom": zoom, "center": None if centre is None else centre.tolist()}


@pytest.mark.parametrize("name", ["c", "l"])
def test_s2_s3_arrows_stay_in_the_fluid_and_scale_by_speed(client, name):
    _doc, _status, record, _ = routed(client, name)
    for zoom in (1, 4, 16):
        view = _zoomed(record, zoom)
        got = c.page({"action": "arrows", "record": record, "spacing": 28, **view})
        arrows = got["arrows"]
        assert arrows, zoom
        assert _inside_fluid(record, [a["world"] for a in arrows]).all()
        assert _inside_fluid(record, [a["tipWorld"] for a in arrows]).all()
        assert not any(_crosses_boundary(record, a["world"], a["tipWorld"]) for a in arrows)
        top = max(a["speed"] for a in arrows)
        lengths = np.array([math.hypot(a["tip"][0] - a["base"][0], a["tip"][1] - a["base"][1]) for a in arrows])
        want = 28 * np.array([a["speed"] for a in arrows]) / top
        assert np.abs(lengths - want).max() <= 1e-6 * 28
        assert abs(lengths.max() - 28) <= 1e-6 * 28
        bases = np.array([a["base"] for a in arrows])
        assert np.allclose((bases - 14) / 28, np.round((bases - 14) / 28), atol=1e-9)   # the same pixel grid at every zoom
        print(f"S2/S3 {name} at {zoom}x: {len(arrows)} arrows inside, lengths rel "
              f"{np.abs(lengths - want).max() / 28:.1e}")


@pytest.mark.parametrize("name", ["c", "l"])
def test_s2_streamlines_never_cross_a_wall_or_the_post(client, name):
    _doc, _status, record, _ = routed(client, name)
    seeds = {"c": [[0.5e-3, y * 1e-3] for y in (0.5, 1.2, 1.9, 2.1, 2.8, 3.5)],
             "l": [[0.5e-3, 0.95e-3], [0.1e-3, 0.5e-3], [0.9e-3, 0.2e-3]]}[name]
    lines = c.page({"action": "streamlines", "record": record, "seeds": seeds})
    for line in lines:
        pts = line["points"]
        assert _inside_fluid(record, pts).all()
        assert not any(_crosses_boundary(record, p, q) for p, q in zip(pts[:-1], pts[1:]))
    print(f"S2 {name}: {[(l['steps'], l['stopped']) for l in lines]}")


@pytest.mark.parametrize("name", ["c", "a", "l"])
def test_s4_the_painted_values_are_numpy_on_the_record(client, name):
    _doc, _status, record, _ = routed(client, name)
    x = c.f64(record["mesh"]["nodes"]).reshape(-1, 2)
    t = c.u32(record["mesh"]["triangles"]).reshape(-1, 3)
    for field in ("speed", "pressure"):
        got = c.page({"action": "drawn", "record": record, "field": field, "width": 160, "height": 110})
        v = c.f32(next(f for f in record["fields"] if f["name"] == field)["values"]).astype(float)
        assert got["min"] == float(v.min()) and got["max"] == float(v.max())
        values = np.array([np.nan if q is None else q for q in got["values"]]).reshape(110, 160)
        scale, centre = got["scale"], np.asarray(got["center"])
        rows, cols = np.nonzero(~np.isnan(values))
        pick = np.linspace(0, len(rows) - 1, 400).astype(int)
        worst = 0.0
        for i, j in zip(rows[pick], cols[pick]):
            p = centre + np.array([(j + 0.5 - 80) / scale, -(i + 0.5 - 55) / scale])
            a, b, cc = x[t[:, 0]], x[t[:, 1]], x[t[:, 2]]
            det = (b[:, 1] - cc[:, 1]) * (a[:, 0] - cc[:, 0]) + (cc[:, 0] - b[:, 0]) * (a[:, 1] - cc[:, 1])
            l1 = ((b[:, 1] - cc[:, 1]) * (p[0] - cc[:, 0]) + (cc[:, 0] - b[:, 0]) * (p[1] - cc[:, 1])) / det
            l2 = ((cc[:, 1] - a[:, 1]) * (p[0] - cc[:, 0]) + (a[:, 0] - cc[:, 0]) * (p[1] - cc[:, 1])) / det
            l3 = 1 - l1 - l2
            k = np.nonzero((l1 >= -1e-9) & (l2 >= -1e-9) & (l3 >= -1e-9))[0]
            want = [l1[q] * v[t[q, 0]] + l2[q] * v[t[q, 1]] + l3[q] * v[t[q, 2]] for q in k]
            worst = max(worst, min(abs(values[i, j] - w) for w in want) / max(abs(v).max(), 1e-300))
        print(f"S4 {name} {field}: {len(rows)} painted pixels, worst rel {worst:.1e}")
        assert worst <= 1e-6


def test_s4_the_arrow_directions_are_numpy_on_the_record(client):
    _doc, _status, record, _ = routed(client, "c")
    got = c.page({"action": "arrows", "record": record, "spacing": 28, "width": 640, "height": 420})
    probes = c.page({"action": "probe", "record": record, "field": "speed", "points": [a["world"] for a in got["arrows"]]})
    worst = 0.0
    for a, p in zip(got["arrows"], probes["probes"]):
        d = np.array([a["tip"][0] - a["base"][0], -(a["tip"][1] - a["base"][1])])
        u = np.asarray(p["vector"])
        worst = max(worst, float(np.abs(d / np.linalg.norm(d) - u / np.linalg.norm(u)).max()))
    print(f"S4 arrows: direction worst {worst:.1e}")
    assert worst <= 1e-6


# --------------------------------------------------------------------------- F2 (the shown numbers), K1 (units)

def test_f2_the_page_shows_the_records_numbers_to_six_digits(client):
    _doc, _status, record, _ = routed(client, "e")
    got = c.page({"action": "tables", "record": record})
    rows = {r[0]: r[1:] for r in got["boundary"]["rows"]}
    for r in record["boundary"]["rows"]:
        for i, col in enumerate(record["boundary"]["columns"]):
            v = r[col["key"]]
            assert rows[r["name"]][i] == "—" if v is None else float(rows[r["name"]][i]) == float(f"{v:.6g}")
    assert got["history"]["points"] == [[i + 1, v] for i, v in enumerate(record["history"]["values"])]
    assert got["history"]["log"] is True
    for name, lo, hi in got["bars"]:
        v = c.f32(next(f for f in record["fields"] if f["name"] == name)["values"])
        assert lo == float(v.min()) and hi == float(v.max())
    shown = dict(got["values"])
    for label, value, unit in record["values"]:
        if isinstance(value, float):
            number = shown[label].removesuffix(f" {unit}") if unit else shown[label]
            assert float(number) == float(f"{value:.6g}"), (label, shown[label], value)


def test_k1_every_unit_the_setters_accept_is_the_readers():
    from physmat.units import q
    units = c.page({"action": "units"})
    base = c.example("flow_lid_cavity")
    put = {"viscosity": lambda d, u: d["materials"]["water"].update({"dynamic_viscosity": f"1e-3 {u}"}),
           "density": lambda d, u: d["materials"]["water"].update({"mass_density": f"1 {u}"}),
           "velocity": lambda d, u: _flow(d)["prescribed_velocity"].update({"top": [f"0.1 {u}", f"0 {u}"]}),
           "stress": lambda d, u: _flow(d).update({"traction": {"left": [f"0 {u}", f"0 {u}"]}}) or
           _flow(d)["prescribed_velocity"].pop("left"),
           "body": lambda d, u: _flow(d).update({"body_force_density": [f"1 {u}", f"0 {u}"]}),
           "length": lambda d, u: d["mesh"].update({"element_size": f"{1e-4 / q(f'1 {u}', 'element_size'):.6g} {u}"})}
    for kind, spellings in units.items():
        for u in spellings:
            d = _edit(base, lambda x: put[kind](x, u))
            Document.from_dict(d).validate()


def test_k1_the_setters_refuse_in_named_words_and_change_nothing():
    doc = c.example("flow_lid_cavity")
    for ops, words in [([["setViscosity", "water", "1 cP"]], "cP is not a unit of the dynamic viscosity"),
                       ([["setViscosity", "water", "0 Pa s"]], "The dynamic viscosity must be above 0."),
                       ([["setDensity", "water", ""]], "Navier–Stokes reads each fluid's mass density"),
                       ([["setBoundary", "top", {"condition": "velocity", "value": ["1 m/s"]}]], "The velocity has two components."),
                       ([["setBoundary", "top", {"condition": "traction", "value": ["1 bar", "0 Pa"]}]], "bar is not a unit of the traction's first component"),
                       ([["setElementSize", "0.1"]], "Give the element size a unit"),
                       ([["setType", "flow.stokes3d"]], "The flow types are flow.stokes2d, flow.navier_stokes2d and flow.transient_navier_stokes2d."),
                       ([["moveBoundary", "left", -1]], "left is already first in prescribed_velocity."),
                       ([["setBodyForce", ["1 Pa/m", "0 N/m^3"]]], "Pa/m is not a unit of the body force's first component")]:
        got = c.page({"action": "edit", "doc": doc, "ops": ops})
        assert "error" in got and words in got["error"], (ops, got)
    moved = c.page({"action": "edit", "doc": doc, "ops": [["setBoundary", "top", {"condition": "traction", "value": ["0 Pa", "0 Pa"]}]]})["doc"]
    assert "top" not in _flow(moved)["prescribed_velocity"] and _flow(moved)["traction"] == {"top": ["0 Pa", "0 Pa"]}
    Document.from_dict(moved).validate()


def test_f5_each_refusal_path_names_a_tree_row():
    doc = c.example("flow_lid_cavity")
    paths = ["materials.water.dynamic_viscosity", "materials.water", "physics.flow.prescribed_velocity.top[0]",
             "physics.flow.traction.left", "physics.flow.body_force_density[1]", "mesh.element_size", "physics.flow",
             "physics.flow.type", "geometry.components.cavity", "study"]
    got = c.page({"action": "paths", "doc": doc, "paths": paths})
    assert got == ["materials.water", "materials.water", "boundaries.top", "boundaries.left", "body_force",
                   "element_size", "type", "type", "type", "type"]


def test_k5_sessions_round_trip_and_refuse_what_they_do_not_run(client):
    doc, _status, record, _ = routed(client, "k")
    text = c.page({"action": "session", "doc": doc, "runs": [record]})["text"]
    back = c.page({"action": "read", "text": text})
    assert back["document"] == doc and back["runs"] == [record]
    again = c.page({"action": "session", "doc": back["document"], "runs": back["runs"]})["text"]
    assert again == text
    tree = json.loads(text)
    assert tree["application"] == "physics2d" and tree["version"] == 1
    assert tree["document"]["physics"]["flow"]["traction"] == doc["physics"]["flow"]["traction"]
    newer = json.dumps({**tree, "version": 2})
    assert "newer than this Studio reads" in c.page({"action": "read", "text": newer})["error"]
    other = copy.deepcopy(record)
    other["kind"] = "flow.stokes3d"
    refused = c.page({"action": "session", "doc": doc, "runs": [other]})["error"]
    assert "holds a flow.stokes3d record, which this Studio does not run" in refused


# --------------------------------------------------------------------------- A (adapters)

def test_a_a_scalar_adapter_runs_through_the_server_shell_unchanged(client, monkeypatch):
    monkeypatch.setitem(physics2d_runs.ADAPTERS, "scalar-test", "physics2d_scalar_adapter")
    doc = {"openphysics": "0.3", "name": "scalar", "physics": {"s": {"type": "test.scalar2d", "a": 2.0, "cells": 6}}}
    assert client.get("/api/physics2d/types").json()["adapters"][-1]["adapter"] == "scalar-test"
    assert client.post("/api/physics2d/check", json={"doc": doc}).json() == {"ok": True, "adapter": "scalar-test", "cells": 6}
    bad = copy.deepcopy(doc)
    bad["physics"]["s"]["a"] = "two"
    got = client.post("/api/physics2d/check", json={"doc": bad}).json()
    assert got == {"ok": False, "detail": "physics.s.a: a is a number", "code": "E-VALUE-FORM", "path": "physics.s.a"}
    status, record, _ = route(client, doc)
    assert status["status"] == "done" and record["adapter"] == "scalar-test" and record["kind"] == "test.scalar2d"
    x = c.f64(record["mesh"]["nodes"]).reshape(-1, 2)
    assert np.array_equal(c.f32(record["fields"][0]["values"]), (2.0 * x[:, 0] ** 2 + x[:, 1]).astype("<f4"))
    assert [r["name"] for r in record["boundary"]["rows"]] == ["east", "north", "south", "west"]
    with pytest.raises(RuntimeError, match="arrows and streamlines need one"):
        c.page({"action": "arrows", "record": record, "width": 100, "height": 100, "spacing": 28})
    with pytest.raises(RuntimeError, match="arrows and streamlines need one"):
        c.page({"action": "streamlines", "record": record, "seeds": [[0.5, 0.5]]})
    slow = copy.deepcopy(doc)
    slow["physics"]["s"]["sleep"] = 30
    run_id = client.post("/api/physics2d/run", json={"doc": slow}).json()["run"]
    while "triangles" not in client.get(f"/api/physics2d/runs/{run_id}").json():
        time.sleep(0.02)
    start = time.monotonic()
    assert client.post(f"/api/physics2d/runs/{run_id}/cancel").json()["status"] == "cancelled"
    process = physics2d_runs.runs.get(run_id).process
    while process.is_alive():
        time.sleep(0.01)
    assert time.monotonic() - start <= 2.0


def test_a_progress_sender_reports_at_most_every_quarter_second_and_reads_only():
    """The progress callback of an adapter with PROGRESS: the first report at once, later ones at most every
    PROGRESS_SECONDS, each the message's four numbers."""
    sent, now = [], [0.0]

    class Conn:
        def send(self, message):
            sent.append(message)

    send = physics2d_runs.progress_sender(Conn(), 10, clock=lambda: now[0])
    for t, k in ((0.5, 1), (1.0, 2), (2.0, 3)):
        send(t, k)            # at 0 s, 0.15 s (too soon) and 0.3 s
        now[0] += 0.15
    now[0] += 0.2
    send(4.0, 5, 2)
    assert sent == [("progress", {"time": 0.5, "end_time": 10.0, "accepted_steps": 1, "rejected_steps": 0}),
                    ("progress", {"time": 2.0, "end_time": 10.0, "accepted_steps": 3, "rejected_steps": 0}),
                    ("progress", {"time": 4.0, "end_time": 10.0, "accepted_steps": 5, "rejected_steps": 2})]
    none = []
    physics2d_runs.progress_sender(type("C", (), {"send": lambda self, m: none.append(m)})(), None)(1, 1)
    assert none[0][1]["end_time"] is None


def test_a_a_run_in_time_reports_its_progress_while_it_runs_and_cancel_still_ends_it(client, monkeypatch):
    """An adapter with PROGRESS: the running run's status gives its progress (time reached of the end time, the
    accepted and rejected steps) and the elapsed time; the steps never go back; Cancel ends the child within 2 s and
    the cancelled status gives no progress; a finished run's status gives none either."""
    monkeypatch.setitem(physics2d_runs.ADAPTERS, "progress-test", "physics2d_progress_adapter")
    doc = {"openphysics": "0.3", "name": "progress",
           "physics": {"s": {"type": "test.progress2d", "a": 1.0, "cells": 4, "steps": 200, "sleep": 0.05, "end": 8.0}}}
    run_id = client.post("/api/physics2d/run", json={"doc": doc}).json()["run"]
    seen, deadline = [], time.monotonic() + 60
    while len(seen) < 4 and time.monotonic() < deadline:
        status = client.get(f"/api/physics2d/runs/{run_id}").json()
        assert status["status"] == "running"
        if "progress" in status:
            seen.append(status)
        time.sleep(0.3)
    assert len(seen) == 4
    for s in seen:
        p = s["progress"]
        assert set(p) == {"time", "end_time", "accepted_steps", "rejected_steps"} and p["end_time"] == 8.0
        assert 0 < p["time"] <= 8.0 and p["accepted_steps"] >= 1 and s["elapsed_seconds"] > 0
    steps = [s["progress"]["accepted_steps"] for s in seen]
    assert steps == sorted(steps) and steps[-1] > steps[0]
    start = time.monotonic()
    assert client.post(f"/api/physics2d/runs/{run_id}/cancel").json()["status"] == "cancelled"
    process = physics2d_runs.runs.get(run_id).process
    while process.is_alive():
        time.sleep(0.01)
    assert time.monotonic() - start <= 2.0
    assert "progress" not in client.get(f"/api/physics2d/runs/{run_id}").json()
    quick = copy.deepcopy(doc)
    quick["physics"]["s"].update(steps=3, sleep=0)
    status, record, _ = route(client, quick)
    assert status["status"] == "done" and "progress" not in status and record["adapter"] == "progress-test"


# --------------------------------------------------------------------------- post hoc (2026-12-22)

def test_post_hoc_the_nodal_residual_analysis_behind_the_direct_force(client):
    """Post hoc: the nodal-residual force with corners shared is exact on Couette and Poiseuille and balances
    to rounding, and the route's residual is the engine's consistent reaction where one name holds a degree of
    freedom; its convergence gate was not met (see the results), so the page keeps the direct integral. Asserted as
    the analysis' own guards; never a registered verdict."""
    from galerkin import stokes

    def balance(b):
        total = np.sum(list(b["force"].values()), axis=0) + np.asarray(b["body"])
        return float(np.abs(total).max() / max(abs(v) for pair in b["force"].values() for v in pair))
    b = c.a3_boundary_forces(direct(c.couette()))
    want = {"top": (c.MU * c.U / c.H * c.L, 0.0), "bottom": (-c.MU * c.U / c.H * c.L, 0.0),
            "left": (0.0, -c.SHEAR * c.H), "right": (0.0, c.SHEAR * c.H)}
    scale = max(abs(v) for pair in want.values() for v in pair)
    k_rel = max(abs(b["force"][k][i] - want[k][i]) for k in want for i in range(2)) / scale
    b = c.a3_boundary_forces(c.poiseuille_result())
    wall = -c.POISEUILLE_G * c.POISEUILLE_H * c.POISEUILLE_L / 2
    p_rel = max(abs(b["force"]["top"][0] - wall), abs(b["force"]["bottom"][0] - wall)) / abs(wall)
    sums, reactions = {}, {}
    for name in ("c", "a"):
        result = direct_case(name)
        sums[name] = balance(c.a3_boundary_forces(result))
        kwargs = dict(result.solver_arguments)
        kwargs.pop("mass_density", None)
        problem, _u, _p, _m, reaction = stokes._solve(result.mesh, **kwargs)
        a = result.arrays()
        mid, _o = physics2d_flow._owner_and_midpoints(a)
        names_of = {}
        for tag, pairs in result.mesh.boundary_edges.items():
            for ia, ib in np.asarray(pairs, int).reshape(-1, 2).tolist():
                for d in (ia, ib, mid[tuple(sorted((ia, ib)))]):
                    names_of.setdefault(d, set()).add(tag)
        held = set(problem.held)
        single = sorted(d for d, s in names_of.items() if len(s) == 1 and d in held)
        mine = c.a3_nodal_residuals(result, single)
        comps = [1] if result.axisymmetric else [0, 1]
        got = np.array([[mine[d][k] for k in comps] for d in single])
        want_r = np.array([[reaction[d + k * problem.n2] for k in comps] for d in single])
        reactions[name] = float(np.abs(got - want_r).max() / np.abs(want_r).max())
    print(f"Post hoc: (k) {k_rel:.1e}, (P) {p_rel:.1e}, equilibrium {sums}, residual = engine reaction {reactions}")
    assert k_rel <= 1e-10 and p_rel <= 1e-10
    assert all(v <= 1e-8 for v in sums.values()) and all(v <= 1e-10 for v in reactions.values())


@pytest.mark.parametrize("name", ["c", "a", "k", "e"])
def test_the_page_says_the_direct_forces_are_approximate_with_their_balance(client, name):
    doc, _status, record, _ = routed(client, name)
    b = record["boundary"]
    if name == "e":
        assert b["equilibrium"] is None and "momentum flux" in b["note"]
        return
    result = direct_case(name)
    mine = c.boundary_forces(result.arrays(), result.mesh.boundary_edges, c.mu_of_triangle(result), result.axisymmetric)
    largest = max(abs(v) for pair in mine.values() for v in pair)
    total = np.sum(list(mine.values()), axis=0)                   # no body force in these documents
    ratio = float(np.abs(total).max() / largest)
    print(f"force note {name}: balance {b['equilibrium']['ratio']:.3e} (the test's {ratio:.3e})")
    assert abs(b["equilibrium"]["ratio"] - ratio) <= 1e-6 * max(ratio, 1e-12) or (ratio < 1e-12 and b["equilibrium"]["ratio"] < 1e-12)
    assert b["note"].startswith("The forces are the stress integrated on each boundary's edges, which is approximate")
    assert f"{b['equilibrium']['ratio']:.2g}" in b["note"]


def test_a_field_that_is_round_off_is_drawn_flat_and_says_so(client):
    _doc, _status, record, _ = routed(client, "k")
    models = {m["name"]: m for m in c.page({"action": "models", "record": record})}
    assert models["velocity_y"]["flat"] and models["pressure"]["flat"]
    assert not models["speed"]["flat"] and not models["velocity_x"]["flat"]
    assert models["pressure"]["flatNote"].startswith("p is zero to round-off (|values| ≤ ")
    assert models["pressure"]["flatNote"].endswith("Pa, below 1e-12 of the flow's scale): drawn in one colour.")
    drawn = c.page({"action": "drawn", "record": record, "field": "pressure", "width": 160, "height": 110})
    assert drawn["flat"] and drawn["colours"] == 1 and drawn["painted"] > 1000
    assert c.page({"action": "drawn", "record": record, "field": "speed", "width": 160, "height": 110})["colours"] > 20
    spread = models["pressure"]["max"] - models["pressure"]["min"]
    for factor, flat in ((0.5, True), (2.0, False)):        # the threshold: range ≤ 1e-12 of the scale
        edited = copy.deepcopy(record)
        next(f for f in edited["fields"] if f["name"] == "pressure")["scale"] = spread / (factor * 1e-12)
        got = {m["name"]: m["flat"] for m in c.page({"action": "models", "record": edited})}
        assert got["pressure"] is flat, (factor, got)
    print(f"round-off fields: u_y and p flat ({models['pressure']['flatNote']})")


def test_post_hoc_the_residual_quadrature_is_exact_for_navier_stokes(client):
    """Post hoc: the collapsed 6 × 6 rule (degree 10) against 7 × 7 (degree 12) on the
    Navier–Stokes channel (e), whose convective integrand is P2 · P1 · P2 (degree 5): equal within 1e-13."""
    result = direct_case("e")
    six = c.a3_nodal_residuals(result)
    seven = c.a3_nodal_residuals(result, rule=c.triangle_rule(7))
    a = np.array(list(six.values()))
    b = np.array(list(seven.values()))
    rel = float(np.abs(a - b).max() / np.abs(b).max())
    print(f"residual quadrature (Navier–Stokes, 6 × 6 against 7 × 7): {rel:.1e}")
    assert rel <= 1e-13


def _box_with_gravity():
    box = c.couette()
    flow = box["physics"]["flow"]
    flow["prescribed_velocity"] = {k: ["0 mm/s", "0 mm/s"] for k in ("bottom", "top", "left", "right")}
    flow.pop("traction")
    flow["body_force_density"] = ["0 N/m^3", "-9810 N/m^3"]
    return box


def test_a_fluid_at_rest_has_flat_speeds_and_an_ordinary_hydrostatic_pressure(client):
    """Post hoc: in a closed box under gravity the speeds are round-off; the velocity's
    scale from the loads (f L² / μ) flattens them, and the hydrostatic pressure is drawn as a map."""
    status, record, _ = route(client, _box_with_gravity())
    assert status["status"] == "done"
    models = {m["name"]: m for m in c.page({"action": "models", "record": record})}
    assert all(models[n]["flat"] for n in ("speed", "velocity_x", "velocity_y")), models
    assert not models["pressure"]["flat"]
    drawn = c.page({"action": "drawn", "record": record, "field": "pressure", "width": 160, "height": 110})
    assert drawn["colours"] > 20
    print(f"fluid at rest: speed {models['speed']['flatNote']}; pressure {models['pressure']['min']:.4g} to "
          f"{models['pressure']['max']:.4g} Pa")


def test_a_record_of_zeros_draws_without_a_division_by_zero(client):
    _doc, _status, record, _ = routed(client, "k")
    zero = copy.deepcopy(record)
    for f in zero["fields"]:
        f["values"] = base64.b64encode(np.zeros(len(c.f32(f["values"])), "<f4").tobytes()).decode("ascii")
        f["scale"] = 0.0
    zero["vector"]["values"] = base64.b64encode(np.zeros(len(c.f32(zero["vector"]["values"])), "<f4").tobytes()).decode("ascii")
    models = c.page({"action": "models", "record": zero})
    assert all(m["flat"] for m in models), models
    for f in zero["fields"]:
        drawn = c.page({"action": "drawn", "record": zero, "field": f["name"], "width": 80, "height": 60})
        assert drawn["colours"] == 1 and all(v == 0 for v in drawn["values"] if v is not None)
    assert c.page({"action": "arrows", "record": zero, "width": 200, "height": 100, "spacing": 28})["arrows"] == []
    line = c.page({"action": "streamlines", "record": zero, "seeds": [[4e-3, 1e-3]]})[0]
    assert line["stopped"] == "stagnation" and line["steps"] == 0

