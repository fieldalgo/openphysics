# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio server's kept 3D meshes, keyed by (component name, reuse key), driven directly
(``mesh3d_jobs.Mesh3DJobs`` and ``heat3d_runs.Heat3DRuns``, no HTTP).

Pre-registered checks (fixed before implementation; never loosened):

- MC8: two documents from card 1 ("Via in a layer stack (3D heat)", component ``stack3d``) with
  t_ox "10 um" (A) and "5 um" (B), as two Studio tabs hold them: mesh A, mesh B, then Run A starts
  0 mesh child processes (A's kept mesh is reused), and Run B then starts 0 as well.
- MC9: five distinct (name, key) meshes, two names: mesh M1 to M4, Mesh M1 again (reused), mesh
  M5: the least recently used (M2) is dropped, the kept set holds 4, and Mesh of M1, M3, M4 and M5
  starts 0 child processes while Mesh of M2 starts 1.
- MC10: the result of a job whose mesh is no longer kept answers 410; ``kept_for`` of a document
  whose (name, key) is not kept answers None.
"""
import copy
import json
import time

import pytest

import model3d_fixtures as F

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from simcase.studio import heat3d_runs, mesh3d_jobs  # noqa: E402

meshloom = pytest.importorskip("meshloom")
needs_kernel = pytest.mark.skipif(not meshloom.kernel_available(), reason="meshloom's compiled kernel is not built")
#: a bound on any wait here, so a broken job fails the test instead of hanging the suite
WAIT = 120.0
CARD1 = F.STATIC / "model3d-layer-stack-3d.json"


@pytest.fixture
def runs():
    meshes = mesh3d_jobs.Mesh3DJobs()
    store = heat3d_runs.Heat3DRuns(meshes)
    yield store
    store.shutdown()
    meshes.shutdown()


def card1(t_ox):
    doc = json.loads(CARD1.read_text(encoding="utf-8"))
    doc["geometry"]["parameters"]["t_ox"] = {"value": t_ox}
    return doc


def e1(size):
    doc = copy.deepcopy(F.e1())
    doc["mesh"]["element_size"] = size
    return doc


def wait(status, until, limit=WAIT):
    t0 = time.monotonic()
    while True:
        answer = status()
        if until(answer):
            return answer
        assert time.monotonic() - t0 < limit, answer
        time.sleep(0.05)


def mesh(meshes, doc):
    """Mesh ``doc``; (the reply, the number of child processes it started)."""
    before = meshes.processes_started
    reply = meshes.start(doc, None)
    status = wait(lambda: meshes.status(reply["job"]), lambda s: s["status"] != "running")
    assert status["status"] == "done", status
    return reply, meshes.processes_started - before


def run(runs, doc):
    before = runs.meshes.processes_started
    reply = runs.start(doc)
    status = wait(lambda: runs.status(reply["run"]), lambda s: s["status"] != "running")
    assert status["status"] == "done", status
    return reply, runs.meshes.processes_started - before


@needs_kernel
def test_mc8_two_tabs_of_card_1_keep_both_meshes(runs):
    a, b = card1("10 um"), card1("5 um")
    assert list(a["geometry"]["components"]) == list(b["geometry"]["components"]) == ["stack3d"]
    assert mesh3d_jobs.reuse_key(a) != mesh3d_jobs.reuse_key(b)
    assert mesh(runs.meshes, a)[1] == 1
    assert mesh(runs.meshes, b)[1] == 1
    reply, started = run(runs, a)
    print(f"MC8 run A: {started} mesh child processes, reused {reply['reused']}")
    assert started == 0 and reply["reused"] is True and reply["mesh_job"] is None
    reply, started = run(runs, b)
    print(f"MC8 run B: {started} mesh child processes, reused {reply['reused']}")
    assert started == 0 and reply["reused"] is True and reply["mesh_job"] is None


@needs_kernel
def test_mc9_the_least_recently_used_of_five_is_dropped(runs):
    meshes = runs.meshes
    docs = {"M1": card1("10 um"), "M2": card1("5 um"), "M3": e1("0.8 mm"), "M4": e1("0.7 mm"), "M5": card1("8 um")}
    keys = {(next(iter(d["geometry"]["components"])), mesh3d_jobs.reuse_key(d)) for d in docs.values()}
    assert len(keys) == 5 and {name for name, _ in keys} == {"stack3d", "c"}
    jobs = {}
    for name in ("M1", "M2", "M3", "M4"):
        reply, started = mesh(meshes, docs[name])
        assert started == 1 and reply["reused"] is False
        jobs[name] = reply["job"]
    reply, started = mesh(meshes, docs["M1"])                 # M1 is now the most recently used
    assert started == 0 and reply["reused"] is True
    assert mesh(meshes, docs["M5"])[1] == 1
    assert len(meshes.kept) == mesh3d_jobs.MAX_KEPT == 4
    assert meshes.kept_for(docs["M2"], "stack3d") is None    # MC10
    with pytest.raises(mesh3d_jobs.Refused) as refused:       # MC10
        meshes.result(jobs["M2"])
    assert refused.value.status == 410
    counts = {}
    for name in ("M1", "M3", "M4", "M5", "M2"):
        reply, counts[name] = mesh(meshes, docs[name])
        assert reply["reused"] is (name != "M2")
    print("MC9 child processes on Mesh again:", counts)
    assert counts == {"M1": 0, "M3": 0, "M4": 0, "M5": 0, "M2": 1}
