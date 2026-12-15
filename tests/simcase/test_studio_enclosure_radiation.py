# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's heat routes and ``enclosure_radiation`` (radiation exchange between surfaces).

Registered before the implementation (S1): Studio's screens have no payload for the exchange yet, so the
server routes refuse a nonempty ``enclosure_radiation`` by name, before any job starts, as they first
refused radiation and natural convection. The 2D region routes answer ``invalid_document`` with the path
``physics.<n>.enclosure_radiation``; the 3D run route answers 400 ``E-CONTRACT`` at that path, and the
builder's check reports the same refusal under Run. The other Studio heat tests are unchanged.
"""
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase.studio import app, model3d_api  # noqa: E402
from test_enclosure_radiation_documents import cavity, strips, transient2d  # noqa: E402

WORDS = ("physics.h.enclosure_radiation: Studio has no payload for radiation exchange between surfaces yet; "
         "run the document with simcase")


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


@pytest.mark.parametrize("doc_fn, route", [(strips, "/api/thermal/"), (transient2d, "/api/thermal/transient/")])
@pytest.mark.parametrize("action", ["validate", "run"])
def test_s1_the_2d_region_routes_refuse_enclosure_radiation_by_name(client, doc_fn, route, action):
    reply = client.post(route + action, json={"doc": doc_fn(), "client_revision": 3, "request_seq": 5})
    body = reply.json()
    print("R3", route + action, reply.status_code, body)
    error = body["error"]
    assert error["code"] == "invalid_document"
    assert error["path"] == "physics.h.enclosure_radiation"
    assert error["message"] == WORDS


def test_s1_the_3d_run_route_refuses_enclosure_radiation_by_name(client):
    reply = client.post("/api/model3d/run", json={"doc": cavity()})
    print("R3 /api/model3d/run", reply.status_code, reply.json())
    assert reply.status_code == 400
    assert reply.json() == {"detail": WORDS, "code": "E-CONTRACT", "path": "physics.h.enclosure_radiation"}
    assert not model3d_api.runs.runs                 # no run started


def test_s1_the_3d_check_reports_the_run_refusal(client):
    reply = client.post("/api/model3d/check", json={"doc": cavity()})
    assert reply.status_code == 200
    run = reply.json()["run"]
    print("R3 /api/model3d/check run", run)
    assert run == {"ok": False, "refused": WORDS, "code": "E-CONTRACT", "path": "physics.h.enclosure_radiation"}
