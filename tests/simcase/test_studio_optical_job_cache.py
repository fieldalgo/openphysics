# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An optical job's status and result say Cache-Control: no-store, as the thermal, multiphysics and 3D replies do.

GET /api/jobs/{job} and /result for an optical job carried no Cache-Control (a result is hundreds of kB and
belongs to one run on one server); the other job routes already answer no-store. Now every answer of the
two routes does: the status, the result, and their 404 and 409 refusals.
"""
import time

import pytest


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    return TestClient(server.app)


def test_status_result_and_refusals_are_no_store(client):
    doc = client.get("/api/examples/soi_strip").json(); doc["study"] = {"type": "single"}
    job = client.post("/api/run", json={"doc": doc}).json()["job"]
    running = client.get(f"/api/jobs/{job}/result")
    assert running.status_code in (200, 409) and running.headers.get("cache-control") == "no-store"
    t0 = time.time()
    while client.get(f"/api/jobs/{job}").json()["status"] not in ("done", "error"):
        assert time.time() - t0 < 120
        time.sleep(0.2)
    status, result = client.get(f"/api/jobs/{job}"), client.get(f"/api/jobs/{job}/result")
    assert status.status_code == 200 and status.headers.get("cache-control") == "no-store"
    assert result.status_code == 200 and result.headers.get("cache-control") == "no-store"
    for url in ("/api/jobs/nope", "/api/jobs/nope/result"):
        r = client.get(url)
        assert r.status_code == 404 and r.headers.get("cache-control") == "no-store"
