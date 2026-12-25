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
import sys
import threading
import time

import pytest
import cad_worker


from test_studio_cad_structure import AXIAL, RIGHT, document as structure_document
from test_studio_cad_study import POTENTIALS, START, document

URL = "/api/model3d/cad/runs"
FIXED = [dict(id="bc95", kind="fixed_temperature", kelvin=400, faces=[START])]
PULL = [dict(id="bc84", kind="force", fx=1000.0, fy=0, fz=0, faces=[RIGHT])]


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


CANCELLED_BEFORE_A_SLOT = {
    "steady heat": lambda: {"doc": document("plate", FIXED, dict(kind="electric"))},        # no study: steady heat
    "electric": lambda: {"doc": document("plate", POTENTIALS, dict(kind="electric")), "study": "study99"},
    "structural": lambda: {"doc": structure_document(AXIAL + PULL, dict(kind="structural")), "study": "study99"},
}


@pytest.mark.parametrize("step", ["mesh", "solve"])
@pytest.mark.parametrize("kind", CANCELLED_BEFORE_A_SLOT)
def test_a_cancelled_run_takes_no_slot_from_the_run_started_after_it(client, monkeypatch, kind, step):
    """The first run's thread is held just before it takes the compute slot for its mesh or its solve; cancelled
    there it counts as ended, so a second run starts. Let go, the first takes no slot, and the second finishes."""
    from simcase.studio import cad_mesh, model3d_api
    jobs, held, go = model3d_api.jobs, threading.Event(), threading.Event()
    first, asked, claim, release, mesh_key = [], [], jobs.claim_slot, jobs.release_slot, cad_mesh.mesh_key

    def hold(at):
        """Holds the first run's thread once, at the step tested."""
        me = threading.current_thread()
        if at == step and me.name.startswith("cad-run-") and not first:
            first.append(me)
            held.set()
            assert go.wait(60)

    def before_the_mesh(*args):
        out = mesh_key(*args)
        hold("mesh")
        return out

    def after_the_mesh(owner):
        release(owner)
        hold("solve")

    def claimed(owner):
        got = claim(owner)
        if go.is_set() and first == [threading.current_thread()]:
            asked.append(got)
        return got

    monkeypatch.setattr(cad_mesh, "mesh_key", before_the_mesh)
    monkeypatch.setattr(jobs, "release_slot", after_the_mesh)
    monkeypatch.setattr(jobs, "claim_slot", claimed)
    body = {**CANCELLED_BEFORE_A_SLOT[kind](), "h_mm": 2}
    run = client.post(URL, json=body).json()["run"]
    try:
        assert held.wait(60)
        assert client.post(f"{URL}/{run}/cancel").json()["code"] == "CAD_RUN_CANCELLED"
    finally:
        go.set()
    first[0].join(60)
    assert not first[0].is_alive() and asked == []              # it never asked the server for the slot
    again = client.post(URL, json=body).json()
    assert again["ok"], again
    final = wait(client, again["run"])[0]
    assert final["status"] == "done", final


def test_a_run_started_while_a_cancelled_one_is_ending_is_not_refused(client, monkeypatch):
    """The same, as a user meets it: the second run is started before the first one's thread goes on, and reaches
    the slot after it. It was refused CAD_MESH_BUSY."""
    from simcase.studio import cad_mesh
    threads, reached, mesh_key = [], [threading.Event(), threading.Event()], cad_mesh.mesh_key
    go = [threading.Event(), threading.Event()]

    def before_the_mesh(*args):
        out = mesh_key(*args)
        me = threading.current_thread()
        if me.name.startswith("cad-run-") and me not in threads:
            threads.append(me)
            k = len(threads) - 1
            reached[k].set()
            assert go[k].wait(60)
        return out

    meshing, run_process = threading.Event(), cad_mesh.cad_replay.run_process

    def the_first_ones_mesh(*args, **more):
        if threads and threading.current_thread() is threads[0]:
            meshing.set()                                          # it took the slot: the second run asks now
            go[1].set()
            threads[1].join(30)
        return run_process(*args, **more)

    monkeypatch.setattr(cad_mesh, "mesh_key", before_the_mesh)
    monkeypatch.setattr(cad_mesh.cad_replay, "run_process", the_first_ones_mesh)
    body = {**CANCELLED_BEFORE_A_SLOT["electric"](), "h_mm": 2}
    try:
        run = client.post(URL, json=body).json()["run"]
        assert reached[0].wait(60)
        assert client.post(f"{URL}/{run}/cancel").json()["code"] == "CAD_RUN_CANCELLED"
        second = client.post(URL, json=body).json()
        assert second["ok"], second
        assert reached[1].wait(60)
        go[0].set()
        threads[0].join(60)
    finally:
        for event in go:
            event.set()
    final = wait(client, second["run"])[0]
    assert final["status"] == "done", final
    assert not meshing.is_set()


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
    from simcase.studio import cad_parts, cad_replay, cad_study

    def broken(*args):
        raise KeyError("a defect of ours")
    monkeypatch.setattr(cad_parts, "resolved", broken)
    # the reader accepts the study (as the worker does for this document); without a worker installed the real
    # replay refuses with CAD_WORKER, and the check would rightly return that refusal instead
    monkeypatch.setattr(cad_replay, "replay", lambda doc: {"ok": True})
    with pytest.raises(KeyError, match="a defect of ours"):
        cad_study.check(document("plate", POTENTIALS, dict(kind="electric")), "study99", 1)


#: a run without a study (steady heat), a structure at order 1 and 2, and a sweep of the structure's force
CANCELLED_WHILE_IT_RUNS = {
    "steady heat": lambda: {"doc": document("plate", FIXED, dict(kind="electric"))},
    "structural": lambda: {"doc": structure_document(AXIAL + PULL, dict(kind="structural")), "study": "study99"},
    "structural, order 2": lambda: {"doc": dict(structure_document(AXIAL + PULL, dict(kind="structural", element_order=2)), version=16),
                                    "study": "study99"},
    "sweep of steady heat": lambda: {"doc": swept(document("plate", FIXED, dict(kind="electric"))), "study": "study98"},
    "sweep of a structure": lambda: {"doc": swept(structure_document(AXIAL + PULL, dict(kind="structural")), study="study99"),
                                     "study": "study98"},
}


def swept(doc, **base):
    """``doc`` with a sweep of its first material's conductivity; without ``study`` its points are steady heat runs."""
    doc = dict(doc, version=max(12, doc["version"]))
    sweep = dict(id="study98", name="S", kind="sweep", **base,
                 parameter=dict(kind="material", material=doc["materials"][0]["id"], key="thermal_conductivity"), values=[10.0, 20.0])
    return dict(doc, studies=doc["studies"] + [sweep])


@pytest.mark.parametrize("module", ["cad_mesh", "solve"])
@pytest.mark.parametrize("kind", CANCELLED_WHILE_IT_RUNS)
def test_cancel_ends_the_runs_process_and_the_next_run_starts(client, monkeypatch, kind, module):
    """The mesher, and a steady heat solve, went on to their end (up to 180 s) after a cancel, and every run asked for
    meanwhile was refused CAD_HEAT_BUSY. The process is held at its first step here, so only a kill ends it."""
    from simcase.studio import cad_replay
    module = {"cad_mesh": "cad_mesh", "solve": "cad_heat" if "steady heat" in kind else "cad_runs"}[module]
    held, popen, other = [], cad_replay.subprocess.Popen, cad_replay.subprocess.Popen(
        [sys.executable, "-c", "import time; time.sleep(600)"])

    def start(args, **more):
        if isinstance(args, list) and args[1:] == ["-m", f"simcase.studio.{module}"] and not held:
            held.append(popen([sys.executable, "-c", "import time; time.sleep(600)"], **more))
            return held[0]
        return popen(args, **more)
    monkeypatch.setattr(cad_replay.subprocess, "Popen", start)
    body = {**CANCELLED_WHILE_IT_RUNS[kind](), "h_mm": 2}
    try:
        reply = client.post(URL, json=body).json()
        assert reply["ok"], reply
        end = time.monotonic() + 60
        while not held and time.monotonic() < end:
            time.sleep(0.02)
        assert held, client.get(f"{URL}/{reply['run']}").json()
        assert client.post(URL, json=body).json()["code"] == "CAD_HEAT_BUSY"
        begun = time.monotonic()
        client.post(f"{URL}/{reply['run']}/cancel")
        assert held[0].poll() is not None and time.monotonic() - begun < 5
        assert client.get(f"{URL}/{reply['run']}").json()["code"] == "CAD_RUN_CANCELLED"
        again = client.post(URL, json=body).json()          # at once
        assert again["ok"], again
        assert other.poll() is None                          # a process the run did not start is left alone
        final = wait(client, again["run"])[0]
        assert final["status"] == "done", final
    finally:
        for process in held + [other]:
            process.kill()
            process.wait()


def test_the_time_limit_stops_the_count_before_meshing(client, monkeypatch):
    """The count runs in the server, where no process limit ends it: a run went on counting past its 900 s."""
    from simcase.studio import cad_mesh, cad_near, cad_runs
    doc = document("plate", FIXED, dict(kind="electric"))
    doc["conditions"] = doc["conditions"] + [dict(id="bc96", kind="mesh_size", size=0.6, faces=[START], unresolved=[])]
    asked, some = [], cad_near.Field.at

    def late(self, x, lists):
        asked.append(len(x))
        monkeypatch.setattr(cad_runs, "TIME_LIMIT_S", 0.0)              # the limit passes while the first cube is measured
        return some(self, x, lists)
    monkeypatch.setattr(cad_near.Field, "at", late)
    final, _ = wait(client, client.post(URL, json={"doc": doc, "h_mm": 2}).json()["run"])
    assert final["status"] == "refused" and final["code"] == "CAD_RUN_TIMEOUT", final
    assert len(asked) == 1 and not cad_mesh._cache
    # the same run with its time counts on and is done
    monkeypatch.undo()
    final, _ = wait(client, client.post(URL, json={"doc": doc, "h_mm": 2}).json()["run"])
    assert final["status"] == "done", final


def test_cancel_stops_the_count_before_meshing(client, monkeypatch):
    """The count of a model with sized faces runs in the server; it went on to its end after a cancel."""
    from simcase.studio import cad_mesh, cad_near, model3d_api
    doc = document("plate", FIXED, dict(kind="electric"))
    doc["conditions"] = doc["conditions"] + [dict(id="bc96", kind="mesh_size", size=0.5, faces=[START], unresolved=[])]
    counting, go, asked, some = threading.Event(), threading.Event(), [], cad_near.Field.at

    def held(self, x, lists):
        asked.append(len(x))
        counting.set()
        assert go.wait(60)
        return some(self, x, lists)
    monkeypatch.setattr(cad_near.Field, "at", held)
    run = client.post(URL, json={"doc": doc, "h_mm": 2}).json()["run"]
    try:
        assert counting.wait(60), client.get(f"{URL}/{run}").json()
        assert client.post(f"{URL}/{run}/cancel").json()["code"] == "CAD_RUN_CANCELLED"
    finally:
        go.set()
    assert model3d_api.cad_run_jobs().runs[run].ended.wait(30)
    assert len(asked) == 1 and not cad_mesh._cache
