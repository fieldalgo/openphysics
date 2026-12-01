# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D routes that read a JSON body take it under Studio's body cap, as the other Studio routes do.

Every ``POST /api/model3d/*`` route that reads a body (display, section, check, selection,
mesh/estimate, mesh, run, a run's cut and probe) answers a body above ``OPTICAL_BODY_BYTES`` with
413 "Studio request bodies are limited to 1048576 bytes." before the route reads it, and a body of
exactly that size reaches the route (which answers it in its own words). The largest body the page
and the tests send to any of them is 1,825 bytes (a check of card 1). The two cancel routes read no
body and are not capped.
"""
import json

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase.studio import app  # noqa: E402
from simcase.studio.security import OPTICAL_BODY_BYTES  # noqa: E402

ROUTES = ("/api/model3d/display", "/api/model3d/section", "/api/model3d/check", "/api/model3d/selection",
          "/api/model3d/mesh/estimate", "/api/model3d/mesh", "/api/model3d/run",
          "/api/model3d/runs/h3d-0123456789ab/cut", "/api/model3d/runs/h3d-0123456789ab/probe")
CAPPED = f"Studio request bodies are limited to {OPTICAL_BODY_BYTES} bytes."


@pytest.fixture(scope="module")
def client():
    return TestClient(app)


def body_of(size: int) -> bytes:
    """A JSON object of exactly ``size`` bytes: {"doc": "xxx..."}."""
    head = b'{"doc": "'
    return head + b"x" * (size - len(head) - 2) + b'"}'


@pytest.mark.parametrize("route", ROUTES)
def test_a_body_above_the_cap_is_refused_before_the_route(client, route):
    reply = client.post(route, content=body_of(OPTICAL_BODY_BYTES + 1), headers={"content-type": "application/json"})
    assert reply.status_code == 413 and json.loads(reply.text)["detail"] == CAPPED


@pytest.mark.parametrize("route", ROUTES)
def test_a_body_at_the_cap_reaches_the_route(client, route):
    body = body_of(OPTICAL_BODY_BYTES)
    assert len(body) == OPTICAL_BODY_BYTES and json.loads(body)
    reply = client.post(route, content=body, headers={"content-type": "application/json"})
    assert reply.status_code != 413, reply.text[:200]


@pytest.mark.parametrize("route", ROUTES)
def test_a_body_not_declared_json_is_refused(client, route):
    reply = client.post(route, content=b'{"doc": {}}', headers={"content-type": "text/plain"})
    assert reply.status_code == 415
