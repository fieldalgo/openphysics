# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's routes for a shell with large deflection: the record against ``simcase.run`` bit for bit, every way a path ends, and
that nothing of a cancelled or killed run stays (registration S1, S3, S4, S9)."""
import base64
import copy
import json
import os
import signal
import time
import warnings
from multiprocessing import connection

import numpy as np
import pytest
from fastapi.testclient import TestClient

import test_mechanics_shell_path as cases
from simcase import Document, DocumentError, run
from simcase.examples import EXAMPLES
from simcase.results_common import dumps_summary
from simcase.studio import shell_path, shell_runs
from simcase.studio.server import app

PLATE = cases.document((6, 6), ((0, 1000), (0, 1000)), youngs_modulus="70 GPa", poisson_ratio=0.3,
                       held={"left": ["ux", "uz"], "right": {"ux": "-1.5 mm", "uz": "0 mm"}, "bottom": ["uy", "uz"], "top": ["uz"]},
                       imperfection={"amplitude": "0.1 mm", "half_waves": {"x": 1, "y": 1}})
HOT = cases.document((4, 4), ((0, 200), (0, 200)), materials=cases.PLY, layers=cases.CROSS[:1] * 4, material_axis=[1, 0.2, 0],
                     temperature_change="10 K", traction=["0 Pa", "0 Pa", "10 Pa"], held=dict.fromkeys(cases.HELD, ["ux", "uy", "uz"]),
                     path={"control": "load", "load_factors": [0.5, 1]})
OUT_OF_STEPS = copy.deepcopy(PLATE)
OUT_OF_STEPS["physics"]["s"]["path"] = {"control": "arc_length", "arc_length": {"max_steps": 4}}
CASES = {"squeezed": PLATE, "peak": cases.pushed_arch(), "hot": HOT, "out of steps": OUT_OF_STEPS}


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as c:
        yield c


def post(client, url, body=None):
    return client.post(url, json=body if body is not None else {})


def finished(client, doc, during=None, seconds=120):
    started = post(client, "/api/shell/run", {"doc": doc}).json()
    until = time.monotonic() + seconds
    while time.monotonic() < until:
        status = client.get(f"/api/shell/runs/{started['run']}").json()
        if status["status"] != "running":
            return started["run"], status
        if during is not None:
            during(started["run"], status)
        time.sleep(0.02)
    raise AssertionError("the run did not end")


def record(client, run_id):
    return client.get(f"/api/shell/runs/{run_id}/record").json()


def direct(doc):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
        except DocumentError as stopped:
            return stopped.partial


def array(text, kind, *shape):
    return np.frombuffer(base64.b64decode(text), kind).reshape(shape)


def gone(run_id):
    return bool(connection.wait([shell_runs.runs.get(run_id).process.sentinel], 5))      # see simcase.studio.child_end


@pytest.mark.parametrize("name", CASES)
def test_the_record_holds_what_simcase_run_gives(client, name):
    doc = CASES[name]
    run_id, status = finished(client, doc)
    want, got = direct(doc), record(client, run_id)
    a, summary, n = want.arrays(), want.summary(), len(want.mesh.nodes)
    states, path = len(a["load_factor"]), got["path"]
    assert status["status"] == got["status"] == ("stopped" if name == "out of steps" else "done")
    assert path["stopped_by"] == ("max_steps" if name == "out of steps" else None) and got["document"] == doc
    for key, kind, shape in (("load_factor", "<f8", (states,)), ("negative_eigenvalue_count", "<i4", (states,)),
                             ("maximum_displacement", "<f8", (states,)), ("strain_energy", "<f8", (states,)),
                             ("support_force", "<f8", a["support_force"].shape), ("support_moment", "<f8", a["support_moment"].shape)):
        assert np.array_equal(array(path[key], kind, *shape), a[key]), key
    assert np.array_equal(array(path["displacement"], "<f8", states, n, 3), a["displacement"][:, :n])
    assert np.array_equal(array(got["mesh"]["nodes"], "<f8", n, 3), a["node_coordinates"])
    assert ("prescribed_value_work" in path) == ("prescribed_value_work" in a)
    kept = got["states"]["kept"]
    assert kept == list(range(states))
    for key, size in shell_path.TRIANGLE.items():
        assert np.array_equal(array(got["states"][key], "<f4", states, len(a["triangles"]), size), a[key].astype("f4")), key
    for key in shell_path.VALUES:
        assert got["values"].get(key) == json.loads(dumps_summary(
            {"v": summary.get(key)}))["v"], key
    assert {w["code"] for w in got["warnings"]} == {d.code for d in want.doc.diagnostics if d.severity == "warning"}
    assert (got["laminate_axis"] is not None) == (name == "hot")
    if name == "peak":
        assert "force_past_peak" in got["values"]
    if name == "hot":
        assert got["values"]["temperature_critical_points"] and got["values"]["highest_stable_load_factor"] is None


def test_stop_keeps_the_states_so_far_and_says_who_stopped(client):
    asked = []

    def stop(run_id, status):
        if status.get("progress", {}).get("state", 0) >= 3:
            for _ in range(2):                                              # pressed twice
                asked.append(post(client, f"/api/shell/runs/{run_id}/stop").json())
    run_id, status = finished(client, PLATE, stop)
    got, full = record(client, run_id), direct(PLATE)
    kept = got["path"]["state_count"]
    assert asked[0]["stopping"] and status["status"] == got["status"] == "stopped" and got["path"]["stopped_by"] == "user"
    assert 4 <= kept < len(full.solved.load_factor) and got["values"]["complete"] is False
    assert got["values"]["stopped"]["reason"].startswith(f"stopped by the user at state {kept - 1}, λ = ")
    n = got["mesh"]["node_count"]
    assert np.array_equal(array(got["path"]["displacement"], "<f8", kept, n, 3), full.solved.displacement[:kept, :n])
    # what is said of the kept part is what these states alone give
    lam = full.solved.load_factor[:kept]
    assert got["values"]["highest_stable_load_factor"]["value"] == lam.max()
    assert got["values"]["critical_points"] == [] and got["values"]["end_state"]["state"] == kept - 1
    after = post(client, f"/api/shell/runs/{run_id}/stop").json()             # after the end it changes nothing
    assert after["status"] == "stopped" and record(client, run_id) == got and gone(run_id)


def test_a_stopped_prefix_speaks_only_of_itself(client):
    """The arch stopped before its force peaks says nothing of a peak."""
    def stop(run_id, status):
        if status.get("progress", {}).get("state", 0) >= 2:
            post(client, f"/api/shell/runs/{run_id}/stop")
    slow = cases.pushed_arch([k / 200 for k in range(1, 201)])
    slow["mesh"]["subdivision_count"] = [4, 16]
    run_id, _ = finished(client, slow, stop)
    got = record(client, run_id)
    lam = array(got["path"]["load_factor"], "<f8", -1)
    assert got["path"]["stopped_by"] == "user" and lam[-1] < 0.55
    assert "force_past_peak" not in got["values"] and not got.get("warnings")


def test_a_stop_during_the_last_state_comes_too_late(client):
    doc = cases.pushed_arch([1e-3], 0.2)
    doc["mesh"]["subdivision_count"] = [8, 48]
    run_id, status = finished(client, doc, lambda r, s: post(client, f"/api/shell/runs/{r}/stop"))
    got = record(client, run_id)
    assert status["status"] == "done" and got["stop_came_too_late"] and got["path"]["stopped_by"] is None and got["values"]["complete"]


def test_studio_s_own_time_keeps_the_states_and_its_hard_limit_nothing(monkeypatch):
    runs = shell_runs.ShellRuns(seconds=0.0)
    run_id = runs.start(PLATE)["run"]
    while runs.status(run_id)["status"] == "running":
        time.sleep(0.02)
    got = runs.record(run_id)
    assert got["path"]["stopped_by"] == "time" and got["path"]["state_count"] == 2
    assert got["values"]["stopped"]["reason"].startswith("stopped by Studio after 0 s at state 1, λ = ")
    runs = shell_runs.ShellRuns(hard_seconds=0.3)
    run_id = runs.start(PLATE)["run"]
    while runs.status(run_id)["status"] == "running":
        time.sleep(0.02)
    status = runs.status(run_id)
    assert status["status"] == "failed" and "Nothing of the path is kept" in status["error"]["detail"]
    with pytest.raises(shell_runs.Refused):
        runs.record(run_id)
    assert connection.wait([runs.get(run_id).process.sentinel], 5)


@pytest.mark.skipif(os.name != "posix", reason="the test ends the process with a POSIX signal")
def test_a_process_that_the_system_kills_is_told_and_leaves_nothing(client):
    def kill(run_id, status):
        if "progress" in status:
            os.kill(shell_runs.runs.get(run_id).process.pid, signal.SIGKILL)
    run_id, status = finished(client, PLATE, kill)
    assert status["status"] == "failed" and "lack of memory" in status["error"]["detail"]
    assert client.get(f"/api/shell/runs/{run_id}/record").status_code == 409 and gone(run_id)


def test_cancel_keeps_nothing_and_frees_the_place(client):
    started = post(client, "/api/shell/run", {"doc": PLATE}).json()["run"]
    assert post(client, "/api/shell/run", {"doc": PLATE}).status_code == 429
    answer = post(client, f"/api/shell/runs/{started}/cancel").json()
    assert answer["status"] == "cancelled" and not answer["alive"] and gone(started)
    assert client.get(f"/api/shell/runs/{started}/record").status_code == 409
    assert post(client, f"/api/shell/runs/{started}/stop").json()["status"] == "cancelled"
    assert post(client, "/api/shell/runs/shell-none/cancel").status_code == 404
    small = cases.pushed_arch([1])
    assert finished(client, small)[1]["status"] == "done"


def test_the_check_says_what_a_state_costs_before_the_run(client):
    answer = post(client, "/api/shell/check", {"doc": EXAMPLES["shell_roof_snap_through"]}).json()
    assert answer["ok"] and answer["estimated_seconds"] is None and answer["path"]["states_in_time"] > 200
    large = copy.deepcopy(EXAMPLES["shell_roof_snap_through"])
    large["mesh"]["subdivision_count"] = [64, 64]
    path = post(client, "/api/shell/check", {"doc": large}).json()["path"]
    assert 25 < path["states_in_time"] < 45 and 2e9 < path["memory"] < 3e9 and path["seconds"] == 600
    large["mesh"]["subdivision_count"] = [65, 64]
    refused = post(client, "/api/shell/check", {"doc": large}).json()
    assert not refused["ok"] and refused["path"] == "mesh.subdivision_count"
    static = post(client, "/api/shell/check", {"doc": EXAMPLES["shell_cross_ply_panel"]}).json()
    assert static["estimated_seconds"] > 0 and "path" not in static


def test_a_record_that_is_too_large_keeps_every_state_it_must_or_is_refused():
    result = direct(cases.pushed_arch())
    every, full = shell_path.state_bytes(len(result.mesh.nodes), len(result.mesh.triangles))
    count = len(result.solved.load_factor)
    must = shell_path.always_kept(result, [])
    peak = result.summary()["force_past_peak"]["state"]
    assert {0, count - 1, peak} <= set(must) and len(must) < count
    fixed = 200_000 + count * every + 60 * (len(result.mesh.nodes) + len(result.mesh.triangles))
    body = shell_path.record_body(result, record_bytes=fixed + (len(must) + 2) * full)
    assert set(must) <= set(body["states"]["kept"]) and len(body["states"]["kept"]) == len(must) + 2
    assert body["path"]["state_count"] == count
    with pytest.raises(shell_runs.Refused, match="states must be kept in full"):
        shell_path.record_body(result, record_bytes=fixed + (len(must) - 1) * full)
    assert 200 * sum(shell_path.state_bytes(65 * 65, 8192)) < shell_path.RECORD_BYTES
