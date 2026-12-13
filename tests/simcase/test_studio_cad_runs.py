# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CAD study runs as jobs (cad_document_v10.md section 10, draft): ``POST /api/model3d/cad/runs``,
``GET /api/model3d/cad/runs/<run>`` and ``POST .../cancel``.

A run starts after the refusals of section 9 up to step 6 (answered at once), meshes, solves in a
child that reports its phase and its progress through a transient grid, and keeps the record; a run
without a study is the version 6 steady heat run. Cancel ends the child at once and keeps nothing
(CAD_RUN_CANCELLED); a run over the time limit ends the same way (CAD_RUN_TIMEOUT); the compute slot
is free again afterwards.

The tests need OPENPHYSICS_CAD_WORKER and the compiled mesher; without them they are skipped, not
passed.
"""
import os
import shutil
import time

import pytest

from test_studio_cad_study import POTENTIALS, START, document

URL = "/api/model3d/cad/runs"


@pytest.fixture
def client():
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    from fastapi.testclient import TestClient
    from simcase.studio import app, cad_mesh, model3d_api
    cad_mesh._cache.clear()
    model3d_api._cad_runs.clear()
    return TestClient(app)


def wait(client, run, seconds=120, until=("done", "refused", "cancelled")):
    seen = []
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        reply = client.get(f"{URL}/{run}").json()
        seen.append(reply)
        if reply["status"] in until:
            return reply, seen
        time.sleep(0.05)
    raise AssertionError(seen[-1])


def test_an_electric_run_answers_its_record(client):
    reply = client.post(URL, json={"doc": document("plate", POTENTIALS, dict(kind="electric")), "study": "study99",
                                   "h_mm": 2}).json()
    assert reply["ok"] and reply["run"].startswith("cad-"), reply
    final, _ = wait(client, reply["run"])
    assert final["status"] == "done", final
    assert final["record"]["result"] == "cad-electric-v1"
    assert final["record"]["values"]["conditions"]["bc91"]["a"] == pytest.approx(25.0, rel=1e-9)


def test_a_transient_run_reports_its_intervals(client):
    fixed = [dict(id="bc95", kind="fixed_temperature", kelvin=400, faces=[START])]
    study = dict(kind="transient_heat", initial_kelvin=300, time=dict(end_s=1.0, steps=40, save_every=10))
    reply = client.post(URL, json={"doc": document("plate", fixed, study), "study": "study99", "h_mm": 1}).json()
    final, seen = wait(client, reply["run"])
    assert final["status"] == "done", final
    running = [s for s in seen if s["status"] == "running"]
    assert all(s["intervals"] == 40 and s["phase"] in ("mesh", "heat") for s in running)
    assert final["record"]["field"]["saved_s"] == [0.0, 0.25, 0.5, 0.75, 1.0]


def test_a_run_without_a_study_is_the_steady_heat_run(client):
    fixed = [dict(id="bc95", kind="fixed_temperature", kelvin=400, faces=[START])]
    reply = client.post(URL, json={"doc": document("plate", fixed, dict(kind="electric")), "h_mm": 2}).json()
    final, _ = wait(client, reply["run"])
    assert final["status"] == "done" and final["record"]["result"] == "cad-steady-heat-v3", final
    assert final["record"]["document"]["version"] == 10 and final["record"]["document"]["studies"]


def test_a_refusal_before_meshing_is_answered_at_once(client):
    reply = client.post(URL, json={"doc": document("plate", POTENTIALS, dict(kind="electric")), "study": "study7",
                                   "h_mm": 2}).json()
    assert reply["code"] == "CAD_ID_UNKNOWN" and reply["path"] == "/study"
    assert client.get(f"{URL}/cad-000000000000").json()["code"] == "CAD_ID_UNKNOWN"


def test_cancel_ends_the_run_and_frees_the_slot(client):
    fixed = [dict(id="bc95", kind="fixed_temperature", kelvin=400, faces=[START])]
    study = dict(kind="transient_heat", initial_kelvin=300, time=dict(end_s=1.0, steps=199, save_every=199))
    reply = client.post(URL, json={"doc": document("plate", fixed, study), "study": "study99", "h_mm": 0.5}).json()
    run = reply["run"]
    wait(client, run, until=("running",))
    busy = client.post(URL, json={"doc": document("plate", POTENTIALS, dict(kind="electric")), "study": "study99",
                                  "h_mm": 2}).json()
    assert busy["code"] == "CAD_HEAT_BUSY"
    cancelled = client.post(f"{URL}/{run}/cancel").json()
    assert cancelled["status"] == "cancelled" and cancelled["code"] == "CAD_RUN_CANCELLED"
    from simcase.studio import model3d_api
    end = time.monotonic() + 30
    while model3d_api.jobs.child_running() and time.monotonic() < end:
        time.sleep(0.05)
    assert not model3d_api.jobs.child_running()
    again = client.post(URL, json={"doc": document("plate", POTENTIALS, dict(kind="electric")), "study": "study99",
                                   "h_mm": 2}).json()
    assert again["ok"], again
    assert wait(client, again["run"])[0]["status"] == "done"


def test_a_run_over_the_time_limit_ends(client, monkeypatch):
    from simcase.studio import cad_runs
    monkeypatch.setattr(cad_runs, "TIME_LIMIT_S", 0.0)
    reply = client.post(URL, json={"doc": document("plate", POTENTIALS, dict(kind="electric")), "study": "study99",
                                   "h_mm": 2}).json()
    final, _ = wait(client, reply["run"])
    assert final["status"] == "refused" and final["code"] == "CAD_RUN_TIMEOUT", final

