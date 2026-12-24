# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's field export routes (``GET /api/physics2d/runs/{id}/export/vtu`` and ``/export/csv``) and the
snapshot of a run's arrays they read (``physics2d_runs``: written by the child before ``done``).

- E8: a route's body is the export function's bytes on the run's snapshot, and the snapshot's arrays are the run's
  (their SHA-256 are the record's ``result_sha256``).
- E6: the snapshot goes with its run: a fifth finished run prunes the first's, a cancelled run keeps none, a run whose
  record is refused keeps none; an export reading a snapshot holds it until it is done; the directory is this
  server's own (its prefix and process id).
- E7 at the routes: an unknown run (404, reason unknown), a running one (409, status), time_index and table refused in
  the export's words at their paths, a run whose arrays were not kept (size, arrays).
"""
from __future__ import annotations

import json
import os
import time
import zipfile
from io import BytesIO
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

from simcase.studio import app, physics2d_export as X, physics2d_runs

ROOT = Path(__file__).resolve().parents[2]
STATIC = ROOT / "packages" / "simcase" / "src" / "simcase" / "studio" / "static"


def flow_example(title_start):
    for ex in json.loads((STATIC / "physics2d-examples.json").read_text(encoding="utf-8")):
        if ex["title"].startswith(title_start):
            return ex["document"]
    raise LookupError(title_start)


def couette():
    return flow_example("Planar Couette")


def startup(steps=4):
    doc = flow_example("Start-up of channel flow")
    doc["study"]["time"]["values"] = doc["study"]["time"]["values"][:steps + 1]
    return doc


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


def start(client, doc):
    reply = client.post("/api/physics2d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    return reply.json()["run"]


def finish(client, run_id, timeout=120.0):
    t0 = time.monotonic()
    while True:
        status = client.get(f"/api/physics2d/runs/{run_id}").json()
        if status["status"] != "running":
            return status
        assert time.monotonic() - t0 < timeout, "the run did not finish"
        time.sleep(0.02)


def done(client, doc):
    run_id = start(client, doc)
    status = finish(client, run_id)
    assert status["status"] == "done", status
    return run_id, client.get(f"/api/physics2d/runs/{run_id}/record").json()


def run_of(run_id):
    return physics2d_runs.runs.runs[run_id]


def test_e8_the_routes_answer_the_export_functions_bytes_on_the_runs_own_arrays(client):
    run_id, record = done(client, startup())
    run = run_of(run_id)
    path = Path(run.snapshot_path)
    assert path.is_file() and path.parent.name.startswith(f"{X.PREFIX}{os.getpid()}-")
    assert run.snapshot["path"] == str(path) and run.snapshot["bytes"] == path.stat().st_size
    with np.load(path, allow_pickle=False) as npz:                  # the arrays the record's digests name
        assert {k: X.digest(npz[k]) for k in record["result_sha256"]} == record["result_sha256"]
    base = f"/api/physics2d/runs/{run_id}/export"
    for url, call in ((f"{base}/vtu?time_index=2", lambda: X.vtu(run.snapshot, record, 2)),
                      (f"{base}/vtu", lambda: X.vtu(run.snapshot, record)),
                      (f"{base}/csv?table=nodes&time_index=0", lambda: X.csv(run.snapshot, record, "nodes", 0)),
                      (f"{base}/csv?table=domain", lambda: X.csv(run.snapshot, record, "domain"))):
        reply = client.get(url)
        assert reply.status_code == 200, (url, reply.text)
        name, media, data = call()
        assert reply.content == data and reply.headers["content-type"].startswith(media)
        assert reply.headers["content-disposition"] == f'attachment; filename="{name}"'
        assert client.get(url).content == data                       # the same run twice: the same bytes
    series = zipfile.ZipFile(BytesIO(client.get(f"{base}/vtu").content)).namelist()
    assert series == [f"fields_{k}.vtu" for k in range(5)] + ["fields.pvd"]


def test_e7_the_routes_refuse_in_the_exports_words_code_reason_and_path(client):
    run_id, record = done(client, couette())
    base = f"/api/physics2d/runs/{run_id}/export"
    cases = [(f"{base}/vtu?time_index=abc", 400, "time_index", "/time_index"),
             (f"{base}/vtu?time_index=0", 400, "time_index", "/time_index"),        # a steady run: -1 or nothing
             (f"{base}/csv?table=edges", 400, "table", "/table"),
             ("/api/physics2d/runs/p2d-000000000000/export/vtu", 404, "unknown", None)]
    for url, status, reason, path in cases:
        reply = client.get(url)
        body = reply.json()
        assert (reply.status_code, body["code"], body["reason"], body["path"]) == (status, "E-EXPORT", reason, path), body
    assert client.get(f"{base}/vtu?time_index=-1").status_code == 200
    run = run_of(run_id)
    kept = run.snapshot
    try:          # a run whose child kept no file (its arrays over the cap): the child's own refusal
        run.snapshot = {"refused": X._size_refusal(300_000_000)}
        body = client.get(f"{base}/vtu").json()
        assert (body["code"], body["reason"]) == ("E-EXPORT", "size") and "export them from Python" in body["detail"]
        run.snapshot, path = None, run.snapshot_path
        run.snapshot_path = None          # a done run without arrays
        reply = client.get(f"{base}/csv?table=nodes")
        assert (reply.status_code, reply.json()["reason"], reply.json()["detail"]) == (409, "arrays", physics2d_runs.NO_ARRAYS)
        run.snapshot_path = path
    finally:
        run.snapshot = kept


def test_e7_a_running_run_has_nothing_to_export_and_a_cancelled_one_keeps_no_file(client):
    run_id = start(client, startup(steps=100))
    t0 = time.monotonic()
    while client.get(f"/api/physics2d/runs/{run_id}").json().get("triangles") is None:
        assert time.monotonic() - t0 < 60
        time.sleep(0.05)
    reply = client.get(f"/api/physics2d/runs/{run_id}/export/vtu")
    assert (reply.status_code, reply.json()["reason"]) == (409, "status")
    assert reply.json()["detail"] == f"run {run_id} is running; it has no result to export"
    path = Path(run_of(run_id).snapshot_path)
    assert client.post(f"/api/physics2d/runs/{run_id}/cancel").json()["status"] == "cancelled"
    finish(client, run_id)
    assert run_of(run_id).snapshot_path is None
    assert not path.exists() and not path.with_name(path.name + ".part").exists()


def test_e6_a_fifth_finished_run_prunes_the_first_runs_snapshot(client):
    # the shell keeps MAX_DONE finished runs and prunes when a run starts: after five, the next start drops the first
    ids = [done(client, couette())[0] for _ in range(physics2d_runs.MAX_DONE + 1)]
    paths = [Path(run_of(i).snapshot_path) for i in ids]
    assert all(p.is_file() for p in paths)
    done(client, couette())
    assert ids[0] not in physics2d_runs.runs.runs and not paths[0].exists()
    assert all(p.is_file() for p in paths[2:])


def test_e6_a_refused_record_keeps_no_snapshot(client, monkeypatch):
    monkeypatch.setattr(physics2d_runs, "RECORD_BYTES", 10)
    run_id = start(client, couette())
    status = finish(client, run_id)
    assert status["status"] == "failed" and "Studio keeps at most 10" in status["error"]["detail"]
    run = run_of(run_id)
    assert run.snapshot_path is None
    assert not (Path(physics2d_runs.runs.directory) / f"{run_id}.npz").exists()


def test_e6_a_snapshot_being_exported_is_deleted_once_its_export_is_done(client):
    run_id, record = done(client, couette())
    run = run_of(run_id)
    path = Path(run.snapshot_path)
    seen = {}

    def writer(snapshot, rec):
        with physics2d_runs.runs.lock:            # pruned while the export reads it
            physics2d_runs.runs._forget(run)
        seen["during"] = path.exists()
        return X.vtu(snapshot, rec)

    name, media, data = physics2d_runs.runs.export(run_id, writer)
    assert seen["during"] and data and not path.exists() and run.snapshot_path is None


def test_e7_a_type_the_export_does_not_cover_yet_says_so(client, monkeypatch):
    from simcase.studio import physics2d_electrochem
    monkeypatch.setattr(physics2d_electrochem, "EXPORT", {})       # a type without a table
    examples = json.loads((STATIC / "physics2d-electrochem-examples.json").read_text(encoding="utf-8"))
    run_id, record = done(client, examples[0]["document"])
    reply = client.get(f"/api/physics2d/runs/{run_id}/export/vtu")
    body = reply.json()
    assert (reply.status_code, body["code"], body["reason"]) == (409, "E-EXPORT", "type")
    assert body["detail"] == physics2d_runs.NO_TABLE.format(kind=record["kind"])
    assert run_of(run_id).snapshot_path is None             # a type without a table keeps no arrays


def test_e6_the_arrays_failing_to_be_kept_never_fails_the_run(client, monkeypatch, tmp_path):
    """The child's snapshot is the export's, not the run's: an error writing it leaves the run done and its export
    refused with reason arrays (here: a result without arrays())."""
    class Bare:
        def summary(self):
            return {}

    sent = []

    class Conn:
        def send(self, msg):
            sent.append(msg)

        def close(self):
            pass

    import simcase.studio.physics2d_flow as flow
    monkeypatch.setattr(flow, "record", lambda result: {"mesh": {}, "fields": []})
    monkeypatch.setattr(flow, "digests", lambda result: {})
    monkeypatch.setattr(flow, "solve", lambda document, meshed: Bare())
    physics2d_runs.child(flow.__name__, couette(), Conn(), str(tmp_path / "x.npz"))
    kind, body = sent[-1]
    assert kind == "done" and body["snapshot"]["refused"]["reason"] == "arrays"
    assert "AttributeError" in body["snapshot"]["refused"]["detail"] and not list(tmp_path.iterdir())
