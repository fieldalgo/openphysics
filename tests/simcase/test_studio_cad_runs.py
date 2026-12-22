# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CAD study runs as jobs (cad_document_v10.md section 10, draft): ``POST /api/model3d/cad/runs``,
``GET /api/model3d/cad/runs/<run>`` and ``POST .../cancel``.

A run starts after the refusals of section 9 up to step 6 (answered at once), meshes, solves in a
child that reports its phase and its progress through a transient grid, and keeps the record; a run
without a study is the version 6 steady heat run. Cancel ends the child at once and keeps nothing
(CAD_RUN_CANCELLED); a run over the time limit ends the same way (CAD_RUN_TIMEOUT); the compute slot
is free again afterwards.

The tests need the CAD worker and the compiled mesher; without them they are skipped, not
passed.
"""
import time

import pytest
import cad_worker


from test_studio_cad_study import POTENTIALS, START, document

URL = "/api/model3d/cad/runs"


@pytest.fixture
def client():
    worker = cad_worker.worker_path()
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
    assert final["record"]["result"] == "cad-electric-v2"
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
    assert final["status"] == "done" and final["record"]["result"] == "cad-steady-heat-v4", final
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



def test_only_the_last_two_finished_runs_are_kept():
    """cad_stage7d2.md section 6: the server keeps the records of the last two finished runs (MAX_FINISHED);
    when a third finishes, the oldest is dropped and its id answers CAD_ID_UNKNOWN. Studio reads a finished
    run once, so nothing it reads is lost."""
    from simcase.studio import cad_runs

    assert cad_runs.MAX_FINISHED == 2

    class Slots:
        def child_running(self):
            return False

    runs = cad_runs.CadRuns(Slots())
    made = []
    for k in range(3):
        run = cad_runs.Run(f"cad-{k:012d}", None)
        runs.runs[run.id] = run
        runs._finish(run, {"ok": True, "record": {"result": "cad-electric-v2", "run": run.id}})
        made.append(run.id)
        kept = [r for r in runs.runs.values() if r.status != "running"]
        assert len(kept) == min(k + 1, 2), [r.id for r in kept]
    assert list(runs.runs) == made[1:]
    assert runs.status(made[0])["code"] == "CAD_ID_UNKNOWN"
    assert runs.status(made[2])["record"]["run"] == made[2]
    # a run still going is never dropped, however many have finished
    going = cad_runs.Run("cad-going0000000", None)
    runs.runs[going.id] = going
    runs._trim()
    assert going.id in runs.runs and len(runs.runs) == 3


def test_a_third_finished_run_drops_the_oldest_on_the_server(client):
    """The same on the route: three electric runs one after another; the first one's id is then unknown, the
    last two still answer their records."""
    ids = []
    for _ in range(3):
        reply = client.post(URL, json={"doc": document("plate", POTENTIALS, dict(kind="electric")), "study": "study99",
                                       "h_mm": 2}).json()
        assert reply["ok"], reply
        final, _ = wait(client, reply["run"])
        assert final["status"] == "done", final
        ids.append(reply["run"])
    assert client.get(f"{URL}/{ids[0]}").json()["code"] == "CAD_ID_UNKNOWN"
    for run in ids[1:]:
        assert client.get(f"{URL}/{run}").json()["record"]["run"] == run


@pytest.mark.parametrize("study, code, path", [
    (dict(kind="heat"), "CAD_SCHEMA", "/studies/0/kind"),
    (dict(), "CAD_SCHEMA", "/studies/0/kind"),
    (dict(kind=["structural"]), "CAD_SCHEMA", "/studies/0/kind"),
    (dict(kind="structural", mesh=[1]), "CAD_SCHEMA", "/studies/0/mesh"),
    (dict(kind="thermo_structural", reference_kelvin=300.0, heat="study77"), "CAD_ID_UNKNOWN", "/studies/0/heat"),
])
def test_a_study_the_reader_refuses_is_refused_by_a_run_and_its_estimate(client, study, code, path):
    """The answer is the document reader's, as a replay gives it, not a server error."""
    doc = document("plate", POTENTIALS, dict(kind="electric"))
    doc["version"], doc["studies"] = 15, [dict(id="study99", name="Study", **study)]
    replayed = client.post("/api/model3d/cad/replay", json={"doc": doc}).json()
    assert (replayed["ok"], replayed["code"], replayed["path"]) == (False, code, path)
    for route in (URL, "/api/model3d/cad/estimate"):
        reply = client.post(route, json={"doc": doc, "study": "study99", "h_mm": 1})
        assert reply.status_code == 200, (route, reply.text)
        assert reply.json() == replayed, route


def test_an_error_in_a_study_the_reader_accepts_is_not_hidden(monkeypatch):
    from simcase.studio import cad_parts, cad_study

    def broken(*args):
        raise KeyError("a defect of ours")
    monkeypatch.setattr(cad_parts, "resolved", broken)
    with pytest.raises(KeyError, match="a defect of ours"):
        cad_study.check(document("plate", POTENTIALS, dict(kind="electric")), "study99", 1)
