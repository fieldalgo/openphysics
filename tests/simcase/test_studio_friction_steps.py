# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""O1 of the Studio finite-strain plasticity run (registered 2026-12-22, approved): the frictional contact run's
``values.steps[k].reaction_force_by_support``, the reaction of each support and prescribed name at load factor k,
for the load-path curve. Additive; the existing friction tests are unmodified.

- O1: every step's reactions equal the result's own split of that factor's reaction force
  (``result._by_name(result.history[k].reaction_force)``), bit for bit after the JSON round trip, and the last
  step's equal ``reaction_force_by_support()``; every other key of every step is unchanged (the result's summary).
"""
import json
import time

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase.studio import app, contact_friction3d_runs, model3d_api  # noqa: E402

import test_mechanics_contact3d as mc  # noqa: E402

WAIT = 600.0


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def test_o1_each_step_carries_its_reactions_by_name(client):
    doc = mc.block(friction_coefficient=0.5, load_factors={"values": mc.PATH})
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT
        time.sleep(0.05)
    assert status["status"] == "done", status
    values = json.loads(client.get(f"/api/model3d/runs/{run_id}/values").text)
    result = model3d_api.runs.runs[run_id].result
    steps = values["steps"]
    assert len(steps) == len(result.history) > 1
    summary = result.summary()["steps"]
    for k, step in enumerate(steps):
        want = {key: [float(x) for x in np.asarray(f, dtype=np.float64)]
                for key, f in result._by_name(np.asarray(result.history[k].reaction_force)).items()}
        assert {key: v["value"] for key, v in step["reaction_force_by_support"].items()} == want, k
        assert all(v["unit"] == "N" for v in step["reaction_force_by_support"].values())
        rest = {key: v for key, v in step.items() if key not in ("step", "reaction_force_by_support")}
        assert rest == contact_friction3d_runs._studio(json.loads(json.dumps(summary[k]))), k
    last = {key: [float(x) for x in f] for key, f in result.reaction_force_by_support().items()}
    assert {key: v["value"] for key, v in steps[-1]["reaction_force_by_support"].items()} == last
