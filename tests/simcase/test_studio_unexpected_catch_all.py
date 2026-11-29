# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An exception no route handles gets Studio's own JSON 500 inside the security guard, and a short log.

An exception that escaped a route reached Starlette's outermost handler. That handler answers a plain-text
"Internal Server Error" outside StudioGuard, so the 500 carried no Content-Security-Policy, nosniff or
no-store, and uvicorn logged the whole traceback. One RecursionError made a 220 kB log entry. Now a
middleware inside the guard answers
``{"detail": UNEXPECTED, "code": "unexpected"}`` with the guard's headers and no-store. It logs one ERROR
record: the method, the route's path pattern and the exception's type name (not its message), with the
innermost ``TRACEBACK_FRAMES`` frames.
"""
import json
import logging
import sys

import pytest

SECRET = "secret /home/someone/doc.json"
BODY_TEXT = "BODY-TEXT-MARKER"


def _boom():
    raise RuntimeError(SECRET)


def _deep(n):
    if n == 0:
        raise ValueError(SECRET)
    return _deep(n - 1)


@pytest.fixture(scope="module")
def app():
    pytest.importorskip("fastapi")
    from starlette.routing import Route
    from simcase.studio import server

    async def boom(request):
        _boom()

    async def deep(request):
        await request.body()
        _deep(3000)
    added = [Route("/api/test-only/boom/{item}", boom, methods=["GET"]),
             Route("/api/test-only/deep", deep, methods=["POST"])]
    server.app.router.routes[0:0] = added
    yield server.app
    for r in added:
        server.app.router.routes.remove(r)


@pytest.fixture
def client(app):
    from fastapi.testclient import TestClient
    return TestClient(app, raise_server_exceptions=False)


def test_an_unhandled_exception_answers_json_inside_the_guard(client, caplog):
    from simcase.studio.bodies import UNEXPECTED
    with caplog.at_level(logging.DEBUG):
        r = client.get("/api/test-only/boom/abc")
    assert r.status_code == 500
    assert r.headers["content-type"] == "application/json"
    assert r.json() == {"detail": UNEXPECTED, "code": "unexpected"}
    assert "secret" not in r.text and "/home" not in r.text and "RuntimeError" not in r.text
    assert r.headers.get("cache-control") == "no-store"
    assert "content-security-policy" in r.headers and r.headers.get("x-content-type-options") == "nosniff"
    records = [x for x in caplog.records if x.levelno >= logging.ERROR]
    assert len(records) == 1
    text = records[0].getMessage()
    assert "GET /api/test-only/boom/{item}" in text and "RuntimeError" in text
    assert "secret" not in text and "abc" not in text and records[0].exc_info is None


def test_a_deep_traceback_logs_a_bounded_record(client, caplog):
    from simcase.studio import server
    old = sys.getrecursionlimit()
    sys.setrecursionlimit(6000)                 # so the exception is raised 3000 frames down
    try:
        with caplog.at_level(logging.DEBUG):
            r = client.post("/api/test-only/deep", content=json.dumps({"x": BODY_TEXT}),
                            headers={"content-type": "application/json"})
    finally:
        sys.setrecursionlimit(old)
    assert r.status_code == 500 and r.json()["code"] == "unexpected"
    records = [x for x in caplog.records if x.levelno >= logging.ERROR]
    assert len(records) == 1
    text = records[0].getMessage()
    assert len(text.encode()) < 8 * 1024, len(text.encode())
    assert "POST /api/test-only/deep" in text and "ValueError" in text and "_deep" in text
    assert f"(innermost {server.TRACEBACK_FRAMES} of " in text and int(text.split(" of ")[1].split()[0]) > 3000
    assert BODY_TEXT not in text and "secret" not in text


def test_routes_with_their_own_handling_are_unchanged(client):
    r = client.get("/api/jobs/nope")
    assert r.status_code == 404 and r.json() == {"detail": "no such job"}
    r = client.post("/api/validate", json={"doc": {"openphysics": "0.3"}})
    assert r.status_code == 200 and r.json().get("ok") is False
