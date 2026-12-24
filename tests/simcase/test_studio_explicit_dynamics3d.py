# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D run of ``mechanics.explicit_dynamics3d`` (``studio/explicit3d_runs.py``).

- T1: the run's arrays equal ``simcase.run``'s bit for bit (time, interpolated, u, v, the contact force) on the two
  shipped examples and a document with a moving plane at mu = 0.3, a sphere and a velocity table; the CLI's
  ``fields.npz`` within 1e-9 of their scale; ``history.csv`` is the kind's bytes; the record's time axis equals one
  built from the direct result.
- T2: the cost before the run is ``explicit_dynamics3d_cost`` on the kept mesh (the check's answer and the run's
  status); a run above Studio's bound of 2e8 element-steps is refused before any solve child (the server's count of
  children), in words that give the count, a span and a size that would fit and the Python/CLI route; at the bound
  itself the run starts.
- T3: the record's time axis: every output time, at most 101 instants, the first and the last kept, the last
  instant at the top level; at a 64 KiB cap on the 25 mm bar with 301 outputs fewer are kept, evenly, with
  "M of S times kept"; the run maxima come from every output, not from a kept instant.
- T4: the answers at an output time equal the direct result at that index (the surface, the cut, the probe, the
  surface CSV); an interpolated output is marked; an index out of range is refused in the kind's words.
- T5: the warnings are shown if and only if the kind raised them: the shipped bar (the energy warning, with the
  contact-step-limit sentence of a contact run; post hoc, the bar at kappa = 2, since under the
  engine's contact step cap the shipped bar no longer warns), a soft pressed block at kappa = 0.05 (penetration), the sphere example
  (neither); a contact-free energy warning carries no sentence; an acknowledgement is kept.
- T6: Cancel ends the solve child within 2 s and keeps nothing; an impact that inverts an element is an error
  (E-SOLVE-STOPPED) that keeps nothing and names the time reached and the element; the held-run cap frees the
  oldest run first.
- T9: the kind's refusals in Studio's words, at their paths, before any solve child.
"""

import base64
import copy
import json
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
from simcase import Document, mechanics_explicit3d as kind, run  # noqa: E402
from simcase.studio import app, explicit3d_runs, heat3d_runs, model3d_api, run_kinds  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
WAIT = 900.0
ARRAYS = ("time", "interpolated", "displacement", "velocity", "contact_force")


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


# ----------------------------------------------------------------------------- documents

def shipped(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def layers(name, x, y, z, layer_list):
    return {"dimension": "3d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": x, "ymin": 0, "ymax": y,
                                                               "zmin": 0, "zmax": z},
            "background": {"material": None},
            "features": [{"name": name, "type": "layers", "z0": 0, "layers": layer_list}]}


def document(component, materials, physics, times, element_size):
    return {"openphysics": "0.3", "name": "explicit", "geometry": {"version": 1, "components": {"body": component}},
            "materials": materials, "physics": {"run": {"type": "mechanics.explicit_dynamics3d", **physics}},
            "study": {"type": "transient", "time": {"unit": "s", "values": list(times)}},
            "mesh": {"element_size": element_size}}


RUBBER = {"youngs_modulus": "1 MPa", "poisson_ratio": 0.3, "mass_density": "1000 kg/m^3"}


def free_bar(step=None):
    """A 200 x 20 x 20 mm steel bar moving at (1, 0.5, 0) m/s with a sine traction on its far end; with ``step``, a
    fixed step and output intervals that are not whole numbers of steps (interpolated outputs)."""
    physics = {"initial_velocity": {"steel": ["1 m/s", "0.5 m/s", "0 m/s"]},
               "traction": {"right": {"value": ["10000 Pa", "0 Pa", "0 Pa"],
                                      "factor": {"waveform": "sine", "amplitude": 1, "frequency": "20000 Hz"}}}}
    tree = document(layers("bar", 200, 20, 20, [{"name": "steel", "thickness": 20, "material": "steel"}]),
                    {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.0, "mass_density": "7800 kg/m^3"}},
                    physics, np.linspace(0.0, 1e-4, 21).tolist(), "10 mm")
    if step is not None:
        tree["physics"]["run"]["time_step"] = f"{step!r} s"
        tree["study"]["time"]["values"] = [0.0, 1.3e-5, 2e-5, 5.1e-5, 5.2e-5, 1e-4]
    return tree


def quiet_bar():
    """The free bar at rest under a 10 MPa traction at omega dt_est = 1.2, which the step does not resolve: a
    contact-free run with the energy warning."""
    tree = free_bar()
    tree["physics"]["run"].pop("initial_velocity")
    tree["physics"]["run"]["traction"]["right"]["value"][0] = "10000000 Pa"
    cost = kind.explicit_dynamics3d_cost(Document.from_dict(copy.deepcopy(tree)))
    tree["physics"]["run"]["traction"]["right"]["factor"]["frequency"] = f"{0.6 / (np.pi * cost['stable_time_step'])!r} Hz"
    return tree


def two_blocks():
    """Two Ogden blocks: block a moves into a plane at mu = 0.3 moved by a table and a sphere; block b is pushed by a
    prescribed-velocity table."""
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
            "background": {"material": None},
            "features": [{"name": "a", "type": "box", "xmin": 0, "xmax": 15, "ymin": 0, "ymax": 10, "zmin": 0,
                          "zmax": 10, "material": "soft"},
                         {"name": "b", "type": "box", "xmin": 25, "xmax": 40, "ymin": 0, "ymax": 10, "zmin": 0,
                          "zmax": 10, "material": "soft"}],
            "selections": {"a_right": {"boundary": "a.x1"}}}
    physics = {"model": {"type": "ogden", "terms": [{"weight": 1, "exponent": 1.3}, {"weight": 0.2, "exponent": 5},
                                                    {"weight": -0.05, "exponent": -2}]},
               "initial_velocity": {"a": ["2 m/s", "0.5 m/s", "0 m/s"], "b": ["0 m/s", "0 m/s", "0.5 m/s"]},
               "initial_displacement": {"a": ["0.1 mm", "0 mm", "0 mm"]},
               "prescribed_velocity": {"x1": {"x": {"waveform": "table", "time": {"unit": "s", "values": [0, 0.005]},
                                                    "values": {"unit": "m/s", "values": [0, -1]}}}},
               "contact": {"wall": {"boundary": "a_right", "friction_coefficient": 0.3,
                                    "rigid_plane": {"point": ["17 mm", "0 mm", "0 mm"], "normal": [-1, 0, 0]},
                                    "displacement": {"value": ["-1 mm", "0 mm", "0 mm"],
                                                     "factor": {"waveform": "table",
                                                                "time": {"unit": "s", "values": [0, 0.01]},
                                                                "values": {"values": [0, 1]}}}},
                           "ball": {"boundary": "a_right",
                                    "rigid_sphere": {"center": ["23 mm", "5 mm", "5 mm"], "radius": "5 mm"}}}}
    return document(comp, {"soft": {"youngs_modulus": "10 MPa", "poisson_ratio": 0.3, "mass_density": "1000 kg/m^3"}},
                    physics, np.linspace(0.0, 0.008, 17).tolist(), "5 mm")


def pressed_block(kappa=0.05):
    """A soft block pushed down at 0.5 m/s onto a plane under z0 at a low penalty factor."""
    physics = {"prescribed_velocity": {"z1": {"z": "-0.5 m/s"}},
               "contact": {"floor": {"boundary": "z0",
                                     "rigid_plane": {"point": ["0 mm", "0 mm", "-0.001 mm"], "normal": [0, 0, 1]}}},
               "contact_penalty_factor": kappa}
    return document(layers("block", 20, 20, 10, [{"name": "rubber", "thickness": 10, "material": "rubber"}]),
                    {"rubber": RUBBER}, physics, [k * 1e-4 for k in range(41)], "5 mm")


def inverting_impact():
    """A rubber block thrown at 30 m/s (about 0.95 c_d) against a wall: an element inverts."""
    physics = {"initial_velocity": {"rubber": ["-30 m/s", "0 m/s", "0 m/s"]},
               "contact": {"wall": {"boundary": "left",
                                    "rigid_plane": {"point": ["-0.001 mm", "0 mm", "0 mm"], "normal": [1, 0, 0]}}}}
    return document(layers("block", 20, 10, 10, [{"name": "rubber", "thickness": 10, "material": "rubber"}]),
                    {"rubber": {**RUBBER, "poisson_ratio": 0.0}}, physics, [k * 1e-4 for k in range(31)], "5 mm")


def stiff_bar():
    """The shipped bar at kappa = 2 with the contact step cap loosened to omega_c dt = 1.27: its energy error is 9.3e-2
    of the stored energy, above the level 1e-2, so it warns (post hoc: under the default cap it is 1.9e-3 and no longer
    warns since the level is 1e-2; the shipped bar at kappa = 1 is lower still)."""
    tree = shipped("explicit_bar_impact")
    tree["physics"]["impact"]["contact_penalty_factor"] = 2
    tree["physics"]["impact"]["contact_step_limit"] = 1.27
    return tree


def bar(outputs=None, size=None):
    """The shipped bar; with ``outputs``, that many output times over the same 0.6 ms."""
    tree = shipped("explicit_bar_impact")
    if outputs is not None:
        tree["study"]["time"]["values"] = [float(v) for v in np.linspace(0.0, 0.6, outputs)]
    if size is not None:
        tree["mesh"]["element_size"] = size
    return tree


# ----------------------------------------------------------------------------- the route

def finish(client, run_id):
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT, status
        time.sleep(0.05)
    return status


def started(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": copy.deepcopy(doc)})
    assert reply.status_code == 200, reply.text
    return reply.json()["run"]


def done(client, doc):
    run_id = started(client, doc)
    status = finish(client, run_id)
    assert status["status"] == "done", status["error"]
    return run_id


def held(run_id):
    return model3d_api.runs.get(run_id)


def decoded(text, shape=None):
    v = np.frombuffer(base64.b64decode(text), dtype="<f4").astype(np.float64)
    return v if shape is None else v.reshape(shape)


def direct(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def surface_nodes(run_id):
    return np.asarray(held(run_id).kept.surface["surface_nodes"])


_CACHE = {}


def solved_pair(client, name, make):
    """The route's run of a document and ``simcase.run``'s result of it (one solve each per test session)."""
    if name not in _CACHE or _CACHE[name][0] not in model3d_api.runs.runs:
        doc = make()
        _CACHE[name] = (done(client, doc), direct(doc), doc)
    return _CACHE[name]


# ----------------------------------------------------------------------------- T1

CASES = {"bar": lambda: shipped("explicit_bar_impact"), "sphere": lambda: shipped("explicit_sphere_indentation"),
         "two_blocks": two_blocks}


@pytest.mark.parametrize("name", list(CASES))
def test_t1_the_route_s_arrays_are_simcase_run_s_bit_for_bit(client, name, tmp_path):
    run_id, whole, doc = solved_pair(client, name, CASES[name])
    h = held(run_id).result
    mine = {"time": h.time, "interpolated": h.interpolated, "displacement": h.displacement, "velocity": h.velocity,
            "contact_force": h.contact_force}
    theirs = whole.arrays()
    for key in ARRAYS:
        if key == "contact_force" and not whole.has_contact:
            assert mine[key] is None
            continue
        assert mine[key].dtype == theirs[key].dtype and np.array_equal(mine[key], theirs[key]), (name, key)
    assert h.history_bytes == whole.history_csv().encode("utf-8")
    untimed = lambda d: {k: v for k, v in d.items() if k != "timing"}  # noqa: E731  (wall times differ by run)
    assert untimed(h.summary) == untimed(json.loads(json.dumps(whole.summary(), default=float)))
    # the CLI's fields.npz
    model = tmp_path / "model.json"
    model.write_text(json.dumps(doc), encoding="utf-8")
    out = tmp_path / "out"
    subprocess.run([sys.executable, "-m", "simcase", "run", str(model), "-o", str(out), "-q"], check=True, cwd=ROOT)
    with np.load(out / "fields.npz") as npz:
        for key in ("displacement", "velocity", *(("contact_force",) if whole.has_contact else ())):
            scale = float(np.abs(theirs[key]).max()) or 1.0
            assert float(np.abs(npz[key] - mine[key]).max()) <= 1e-9 * scale, (name, key)
        assert np.array_equal(npz["time"], h.time)
    assert (out / "history.csv").read_bytes() == h.history_bytes
    # the record's time axis equals one built from the direct result
    rec = client.get(f"/api/model3d/runs/{run_id}/record").json()
    nodes = surface_nodes(run_id)
    assert rec["time"] == {"values": [float(t) for t in theirs["time"]], "unit": "s"}
    for step in rec["steps"]:
        i = step["index"]
        assert step["time"] == float(theirs["time"][i]) and step["interpolated"] == bool(theirs["interpolated"][i])
        assert np.array_equal(decoded(step["displacement"], (-1, 3)),
                              theirs["displacement"][i][nodes].astype(np.float32).astype(np.float64))
        if whole.has_contact:
            assert np.array_equal(decoded(step["contact_force_magnitude"]), np.linalg.norm(
                theirs["contact_force"][i][nodes], axis=1).astype(np.float32).astype(np.float64))
    print(f"T1 {name}: {len(h.time)} outputs, {h.displacement.shape[1]} nodes equal; CLI within 1e-9; record "
          f"{rec['kept_instants']['words']}")


def test_t1_the_history_is_the_kind_s_csv(client):
    run_id, whole, _doc = solved_pair(client, "bar", CASES["bar"])
    reply = client.get(f"/api/model3d/runs/{run_id}/export/history.csv")
    assert reply.status_code == 200 and reply.content == whole.history_csv().encode("utf-8")
    v = client.get(f"/api/model3d/runs/{run_id}/values").json()
    header, rows = whole.history_rows()
    k = header.index("kinetic_energy_J")
    assert v["history"]["series"]["kinetic_energy"]["values"] == [float(r[k]) for r in rows]
    assert v["history"]["x"]["values"] == [float(t) for t in whole.time]
    gap = header.index("minimum_gap_m")
    assert v["history"]["series"]["minimum_gap"]["values"] == [None if r[gap] == "" else float(r[gap]) for r in rows]
    s = whole.summary()
    assert v["energy"]["ratio"] == s["energy"]["ratio"] and v["cost"] == json.loads(json.dumps(s["cost"]))


# ----------------------------------------------------------------------------- T2

def kept_mesh(client, doc):
    reply = client.post("/api/model3d/mesh", json={"doc": copy.deepcopy(doc)})
    assert reply.status_code == 200, reply.text
    job = reply.json()["job"]
    t0 = time.monotonic()
    while (s := client.get(f"/api/model3d/jobs/{job}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT
        time.sleep(0.05)
    assert s["status"] == "done", s


def the_mesh(doc):
    return simcase.build_thermal3d_mesh(Document.from_dict(copy.deepcopy(doc)))


def test_t2_the_cost_before_the_run_is_the_kind_s(client):
    doc = bar()
    expected = kind.explicit_dynamics3d_cost(Document.from_dict(copy.deepcopy(doc)), the_mesh(doc))
    before = client.post("/api/model3d/check", json={"doc": doc}).json()["run"]
    assert before == {"ok": True}                       # no kept mesh: Run gives the cost after its mesh step
    kept_mesh(client, doc)
    shown = client.post("/api/model3d/check", json={"doc": doc}).json()["run"]["solve_estimate"]
    for key in ("stable_time_step", "time_step", "automatic", "steps", "element_steps", "tetrahedra", "seconds",
                "words"):
        assert shown[key] == expected[key], key
    assert shown["bound"] == explicit3d_runs.MAX_ELEMENT_STEPS == 200_000_000
    assert shown["contact_step_cap"] == expected["contact_step_cap"] and shown["contact_step_limited"] is True
    run_id = done(client, doc)
    status = client.get(f"/api/model3d/runs/{run_id}").json()
    assert status["solve_estimate"] == shown
    print(f"T2: {expected['element_steps']:,} element-steps, {expected['words']}")


def over_the_bound():
    """The bar at 6.25 mm over 6 ms: above Studio's bound, under the kind's default limit."""
    tree = bar(size="6.25 mm")
    tree["study"]["time"]["values"] = [float(v) for v in np.linspace(0.0, 6.0, 31)]
    return tree


def test_t2_a_run_above_the_bound_is_refused_before_any_child(client):
    doc = over_the_bound()
    cost = kind.explicit_dynamics3d_cost(Document.from_dict(copy.deepcopy(doc)), the_mesh(doc))
    assert explicit3d_runs.MAX_ELEMENT_STEPS < cost["element_steps"] <= kind.DEFAULT_MAXIMUM_ELEMENT_STEPS
    before = model3d_api.runs.solve_processes_started
    run_id = started(client, doc)
    status = finish(client, run_id)
    e = status["error"]
    assert status["status"] == "error" and (e["code"], e["path"]) == ("E-EXPLICIT-COST", "study.time")
    assert f"{cost['element_steps']:,} element-steps" in e["message"] and "200,000,000" in e["message"]
    assert "simcase.run" in e["message"] and "command line" in e["message"] and "would fit" in e["message"]
    assert model3d_api.runs.solve_processes_started == before and held(run_id).result is None
    assert status["solve_estimate"]["element_steps"] == cost["element_steps"]
    # the span the words name fits
    span = float(e["message"].split("A run of ")[1].split(" s")[0])
    ratio = span / cost["span"]
    assert cost["element_steps"] * ratio <= explicit3d_runs.MAX_ELEMENT_STEPS * 1.01
    kept_mesh(client, doc)
    check = client.post("/api/model3d/check", json={"doc": doc}).json()["run"]
    assert check["ok"] is False and check["code"] == "E-EXPLICIT-COST" and check["refused"] == e["message"]
    print(f"T2: {e['message']}")


def test_t2_a_run_at_the_bound_starts(client, monkeypatch):
    doc = bar()
    cost = kind.explicit_dynamics3d_cost(Document.from_dict(copy.deepcopy(doc)), the_mesh(doc))
    monkeypatch.setattr(explicit3d_runs, "MAX_ELEMENT_STEPS", cost["element_steps"])
    before = model3d_api.runs.solve_processes_started
    done(client, doc)
    assert model3d_api.runs.solve_processes_started == before + 1
    monkeypatch.setattr(explicit3d_runs, "MAX_ELEMENT_STEPS", cost["element_steps"] - 1)
    status = finish(client, started(client, doc))
    assert status["status"] == "error" and status["error"]["code"] == "E-EXPLICIT-COST"
    assert model3d_api.runs.solve_processes_started == before + 1


# ----------------------------------------------------------------------------- T3

def test_t3_the_record_keeps_at_most_101_instants_with_the_first_and_the_last(client):
    run_id, whole, _doc = solved_pair(client, "bar301", lambda: bar(301))
    rec = client.get(f"/api/model3d/runs/{run_id}/record").json()
    assert rec["result"] == "mechanics-explicit-dynamics3d-run-v1" and len(rec["time"]["values"]) == 301
    index = [s["index"] for s in rec["steps"]]
    assert len(index) == 101 and index[0] == 0 and index[-1] == 300 and index == sorted(set(index))
    assert index == [int(round(v)) for v in np.linspace(0, 300, 101)]
    assert rec["kept_instants"] == {"kept": 101, "of": 301, "words": "101 of 301 times kept"}
    # the top level is the last instant
    nodes = surface_nodes(run_id)
    last = np.linalg.norm(whole.arrays()["displacement"][-1][nodes], axis=1).astype(np.float32)
    assert np.array_equal(decoded(rec["surface"]["displacement_magnitude"]), last.astype(np.float64))
    assert rec["surface"]["time_index"] == 300 and rec["steps"][-1]["displacement"] == rec["surface"]["displacement"]
    size = sum(len(s["displacement"]) + len(s.get("contact_force_magnitude", "")) for s in rec["steps"])
    assert size <= explicit3d_runs.RECORD_BYTES
    print(f"T3 default cap: {rec['kept_instants']['words']}, {size:,} encoded bytes")


def test_t3_at_a_64_kib_cap_fewer_are_kept_and_the_maxima_are_of_every_output(client, monkeypatch):
    run_id, whole, _doc = solved_pair(client, "bar301", lambda: bar(301))
    monkeypatch.setattr(explicit3d_runs, "RECORD_BYTES", 64 * 1024)
    rec = client.get(f"/api/model3d/runs/{run_id}/record").json()
    n = len(surface_nodes(run_id))
    per = 4 * -(-n * 12 // 3) + 4 * -(-n * 4 // 3)
    m = 64 * 1024 // per
    index = [s["index"] for s in rec["steps"]]
    assert len(index) == m < 101 and index == [int(round(v)) for v in np.linspace(0, 300, m)]
    assert rec["kept_instants"]["words"] == f"{m} of 301 times kept"
    size = sum(len(s["displacement"]) + len(s.get("contact_force_magnitude", "")) for s in rec["steps"])
    assert size <= 64 * 1024
    # the run maxima are of every output, not of a kept instant
    a = whole.arrays()
    every = float(np.linalg.norm(a["displacement"], axis=2).max())
    kept = float(np.linalg.norm(a["displacement"][index], axis=2).max())
    v = rec["values"]
    assert v["maximum_displacement"]["value"] == every
    assert v["maximum_velocity"]["value"] == float(np.linalg.norm(a["velocity"], axis=2).max())
    # the engine's judgement over every step (at least the largest over the outputs)
    assert v["energy"]["largest_balance_error"]["value"] == float(whole.solved.largest_energy_balance_error)
    assert v["energy"]["largest_balance_error"]["value"] >= float(np.abs(whole.solved.energy_balance_error).max())
    assert len(v["history"]["x"]["values"]) == 301
    print(f"T3 64 KiB cap: {m} of 301 kept ({size:,} bytes); largest |u| {every:.6e} m over every output, "
          f"{kept:.6e} m over the kept instants")


# ----------------------------------------------------------------------------- T4

def test_t4_the_answers_at_an_output_time_are_the_direct_result_s(client):
    run_id, whole, _doc = solved_pair(client, "bar", CASES["bar"])
    a = whole.arrays()
    nodes = surface_nodes(run_id)
    last = len(a["time"]) - 1
    for i in (0, 7, last):
        s = client.get(f"/api/model3d/runs/{run_id}/surface", params={"time": str(i), "field": "velocity_y"}).json()
        assert s["time_index"] == i and s["time"] == {"value": float(a["time"][i]), "unit": "s"}
        assert np.array_equal(decoded(s["values"]), a["velocity"][i][nodes, 1].astype(np.float32).astype(np.float64))
        assert np.array_equal(decoded(s["displacement"], (-1, 3)),
                              a["displacement"][i][nodes].astype(np.float32).astype(np.float64))
        c = client.post(f"/api/model3d/runs/{run_id}/cut", json={"axis": "x", "at": 500, "time": i,
                                                                  "field": "displacement_x"}).json()
        assert c["time_index"] == i
        p = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": [500, 25, 25], "time": i}).json()
        corners = whole.mesh.tets[p["tetrahedron"]]
        assert p["displacement"]["value"] == (np.asarray(p["barycentric"]) @ a["displacement"][i][corners]).tolist()
    csv = client.get(f"/api/model3d/runs/{run_id}/export/surface.csv",
                     params={"time": "7", "field": "displacement_z"}).text
    assert f"# output time: 7 of {last} (t = {float(a['time'][7])!r} s)" in csv
    series = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": [500, 25, 25], "time": "all"}).json()
    assert len(series["displacement"]["values"]) == last + 1
    probe = client.get(f"/api/model3d/runs/{run_id}/export/probe.csv", params={"point": "500,25,25"}).text
    assert len([line for line in probe.splitlines() if not line.startswith("#")]) == last + 2
    for bad in (str(last + 1), "-1", "1.5", "x", " 1"):
        reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"time": bad})
        assert reply.status_code == 400 and reply.json()["detail"] == f"time: the index of an output time, 0 to {last}"
    reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"step": "1"})
    assert reply.status_code == 400


def test_t4_an_interpolated_output_is_marked(client):
    cost = kind.explicit_dynamics3d_cost(Document.from_dict(copy.deepcopy(free_bar())))
    doc = free_bar(step=0.9 * cost["stable_time_step"])
    run_id = done(client, doc)
    flags = held(run_id).result.interpolated
    assert flags.any() and not flags.all()
    for i, flag in enumerate(flags.tolist()):
        s = client.get(f"/api/model3d/runs/{run_id}/surface", params={"time": str(i)}).json()
        assert s["interpolated"] is flag
    rec = client.get(f"/api/model3d/runs/{run_id}/record").json()
    assert [s["interpolated"] for s in rec["steps"]] == flags.tolist()
    assert rec["values"]["history"]["interpolated"] == flags.tolist()
    i = int(np.flatnonzero(flags)[0])
    csv = client.get(f"/api/model3d/runs/{run_id}/export/surface.csv", params={"time": str(i)}).text
    assert "interpolated between two steps" in csv
    print(f"T4: {int(flags.sum())} of {len(flags)} outputs interpolated, each marked")


# ----------------------------------------------------------------------------- T5

def warning_codes(client, run_id):
    return {w["code"]: w for w in client.get(f"/api/model3d/runs/{run_id}/values").json()["warnings"]}


def test_t5_the_warnings_are_shown_iff_the_kind_raised_them(client):
    for name, make, expected in (("stiff", stiff_bar, {"W-EXPLICIT-ENERGY-BALANCE"}),
                                 ("bar", CASES["bar"], set()),
                                 ("pressed", pressed_block, {"W-PENETRATION"}),
                                 ("sphere", CASES["sphere"], set()),
                                 ("quiet", quiet_bar, {"W-EXPLICIT-ENERGY-BALANCE"})):
        run_id, whole, _doc = solved_pair(client, name, make)
        raised = {d.code for d in whole.doc.diagnostics if d.code in explicit3d_runs.WARNINGS}
        shown = warning_codes(client, run_id)
        assert set(shown) == raised and raised >= expected, (name, raised)
        if "W-PENETRATION" not in expected:
            assert "W-PENETRATION" not in raised, name
        energy = shown.get("W-EXPLICIT-ENERGY-BALANCE")
        if energy is not None:
            assert (energy.get("hint") == explicit3d_runs.CAP_HINT) is whole.has_contact, name
        for d in whole.doc.diagnostics:
            if d.code in shown:
                assert shown[d.code]["message"] == d.message and shown[d.code]["path"] == d.path
        print(f"T5 {name}: {sorted(shown)}")


def test_t5_an_acknowledgement_is_kept(client):
    tree = pressed_block()
    tree["physics"]["run"]["accept"] = {"W-PENETRATION": "a soft contact is intended"}
    run_id = done(client, tree)
    assert warning_codes(client, run_id)["W-PENETRATION"]["acknowledged"] == "a soft contact is intended"


# ----------------------------------------------------------------------------- T6

def test_t6_cancel_ends_the_child_within_2_s_and_keeps_nothing(client):
    doc = bar(size="12.5 mm")
    run_id = started(client, doc)
    t0 = time.monotonic()
    while held(run_id).solve_process is None:
        assert time.monotonic() - t0 < 120, client.get(f"/api/model3d/runs/{run_id}").json()
        time.sleep(0.05)
    process = held(run_id).solve_process
    time.sleep(2.0)
    assert process.is_alive()
    c0 = time.monotonic()
    out = client.post(f"/api/model3d/runs/{run_id}/cancel").json()
    while process.is_alive():
        assert time.monotonic() - c0 <= 2.0
        time.sleep(0.01)
    took = time.monotonic() - c0
    assert out["cancelled"] and finish(client, run_id)["status"] == "cancelled"
    assert client.get(f"/api/model3d/runs/{run_id}/record").status_code == 409 and held(run_id).result is None
    print(f"T6: the solve child ended {took:.3f} s after Cancel")


def test_t6_an_inverting_impact_stops_and_keeps_nothing(client):
    status = finish(client, started(client, inverting_impact()))
    e = status["error"]
    assert status["status"] == "error" and (e["code"], e["path"]) == ("E-SOLVE-STOPPED", "physics.run")
    assert "the run stopped at t = " in e["message"] and "inverted" in e["message"]
    assert "No result is returned" in e["message"] and status["has_result"] is False
    print(f"T6: {e['message'][:200]}")


def test_t6_the_held_run_cap_frees_the_oldest(client, monkeypatch):
    first = done(client, bar())
    size = held(first).result.nbytes
    monkeypatch.setattr(heat3d_runs, "HELD_STEP_BYTES", size)
    second = done(client, free_bar())
    assert first not in model3d_api.runs.runs and second in model3d_api.runs.runs
    assert client.get(f"/api/model3d/runs/{first}").status_code == 404


# ----------------------------------------------------------------------------- T9

P = ["physics", "run"]


def edit(tree, path, value=None, delete=False):
    *head, last = path
    node = tree
    for key in head:
        node = node[key]
    if delete:
        del node[last]
    else:
        node[last] = value
    return tree


def nothing_moves():
    return edit(edit(free_bar(), P + ["initial_velocity"], delete=True), P + ["traction"], delete=True)


def twice():
    tree = free_bar()
    tree["physics"]["run"]["prescribed_displacement"] = {"left": {"x": "0 mm"}}
    tree["physics"]["run"]["prescribed_velocity"] = {"bottom": {"x": "0 m/s"}}
    return tree


def above_the_estimate():
    tree = free_bar()
    cost = kind.explicit_dynamics3d_cost(Document.from_dict(copy.deepcopy(tree)))
    tree["physics"]["run"]["time_step"] = f"{cost['stable_time_step'] * 1.01!r} s"
    return tree


def two_unknown_keys():
    tree = free_bar()
    tree["physics"]["run"]["bogus"] = 1
    tree["physics"]["run"]["other"] = 2
    return tree


def penetrating():
    tree = bar()
    tree["physics"]["impact"]["contact"]["wall"]["rigid_plane"]["point"] = ["1 mm", "0 mm", "0 mm"]
    return tree


REFUSALS = {
    "poisson_above_045": (lambda: edit(free_bar(), ["materials", "steel", "poisson_ratio"], 0.46), "E-DOMAIN",
                          "materials.steel.poisson_ratio", "at most 0.45"),
    "no_mass_density": (lambda: edit(free_bar(), ["materials", "steel", "mass_density"], delete=True),
                        "E-PROPERTY-MISSING", "materials.steel.mass_density", "Mass density is missing"),
    "nothing_moves": (nothing_moves, "E-CONTRACT", "physics.run", "nothing"),
    "initial_penetration": (penetrating, "E-CONTRACT", "physics.impact.contact.wall", "start inside the surface"),
    "step_above_the_estimate": (above_the_estimate, "E-DOMAIN", "physics.run.time_step", "stable-step estimate"),
    "prescribed_twice": (twice, "E-CONTRACT", "physics.run.prescribed_velocity.bottom", None),
    # several errors: the first, and how many more (the reader alone said "the document is refused")
    "two_errors": (two_unknown_keys, "E-KEY-UNKNOWN", "physics.run.bogus",
                   "(1 more error in the document; the first is shown)"),
}


@pytest.mark.parametrize("case", list(REFUSALS))
def test_t9_the_kind_s_refusals_in_studio_s_words_before_any_child(client, case):
    make, code, path, words = REFUSALS[case]
    doc = make()
    before = model3d_api.runs.solve_processes_started
    reply = client.post("/api/model3d/run", json={"doc": copy.deepcopy(doc)})
    if reply.status_code == 400:                       # the reader refuses before the mesh step
        e = {"message": reply.json()["detail"], "code": reply.json().get("code"), "path": reply.json().get("path")}
    else:
        status = finish(client, reply.json()["run"])
        assert status["status"] == "error", status
        e = status["error"]
    print(f"T9 {case}: {e['code']} at {e['path']}: {e['message'][:200]}")
    assert (e["code"], e["path"]) == (code, path)
    if words is not None:
        assert words in e["message"]
    assert model3d_api.runs.solve_processes_started == before


# ----------------------------------------------------------------------------- the table

def test_the_row_and_the_answers_module():
    row = run_kinds.RUN_KINDS["mechanics.explicit_dynamics3d"]
    assert row.answers is explicit3d_runs and row.child_solve and row.record == explicit3d_runs.RECORD
    assert explicit3d_runs.HEAT is False and explicit3d_runs.TIMES is True
    assert explicit3d_runs.kept_instants(2, 10) == [0, 1] and explicit3d_runs.kept_instants(1, 10) == [0]
    assert explicit3d_runs.kept_instants(5, 10, cap=10) == [0, 4]


def test_the_record_matches_its_fixture():
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import studio_explicit3d_fixtures as fx
    want = json.loads(fx.RECORD.read_text(encoding="utf-8"))
    problems, w64, w32 = fx.compare(fx.fresh_record(), want)
    print(f"fixture: float64 {w64:.2e}, float32 {w32:.2e}; {fx.RECORD.stat().st_size} bytes")
    assert not problems, problems
    assert w64 <= fx.F64_TOL and w32 <= fx.F32_TOL, (w64, w32)
    assert fx.RECORD.stat().st_size < fx.MAX_BYTES
