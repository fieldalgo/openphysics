# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The byte cap on the held results of the stepped 3D run kinds (``heat3d_runs.HELD_STEP_BYTES``).

Registered with the Studio finite-strain plasticity run (amendment 1, M1; the coordinator put the cap on every
stepped kind): the finished runs of the kinds with a history per load factor (``STEPS = True``) hold at most
``HELD_STEP_BYTES`` together. The oldest are freed first and the newest is always kept. A freed run answers as a
pruned one ("no such 3D heat run"), so the page keeps its record and asks for a recompute.

- M1: with the cap between one run's bytes and two runs' bytes, a second plasticity run frees the first: its status
  and surface answer 404 "no such 3D heat run"; the second answers. Its held bytes count every array of the result
  (more than the displacement history alone).
- M1b: under the default cap both runs stay held.
"""
import json
import time
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase.studio import app, heat3d_runs, model3d_api  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "plasticity_bar_cycle.json"
WAIT = 600.0


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def bar(last):
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    data["physics"]["cycle"]["load_factors"] = {"values": [0.25, 0.5, 0.75, last]}
    return data


def finished(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT, status
        time.sleep(0.05)
    assert status["status"] == "done", status
    return run_id


def test_m1_a_second_stepped_run_over_the_cap_frees_the_first(client, monkeypatch):
    first = finished(client, bar(1.0))
    held = model3d_api.runs.runs[first]
    size = held.nbytes
    history = np.asarray(held.result.solid.displacement_history).nbytes
    assert size > history > 0
    monkeypatch.setattr(heat3d_runs, "HELD_STEP_BYTES", size + size // 2)
    second = finished(client, bar(0.9))
    for path in (f"/api/model3d/runs/{first}", f"/api/model3d/runs/{first}/surface"):
        gone = client.get(path)
        assert gone.status_code == 404 and gone.json()["detail"] == "no such 3D heat run", gone.text
    assert client.get(f"/api/model3d/runs/{second}/surface", params={"step": 2}).status_code == 200


def test_m1b_under_the_default_cap_both_runs_stay(client):
    first, second = finished(client, bar(1.0)), finished(client, bar(0.9))
    assert heat3d_runs.HELD_STEP_BYTES == 512 * 2 ** 20
    for run_id in (first, second):
        assert client.get(f"/api/model3d/runs/{run_id}/surface").status_code == 200
