# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The heat and Joule routes refuse JSON nested beyond the reader's bound first, in the reader's words.

Their request reader parses the body with ``reader.parse``, which refuses nesting deeper than
``MAX_DEPTH`` before any recursion past it. The refusal was worded "malformed finite UTF-8 JSON", the
words of a text that is not JSON. It is now ``invalid_json`` "the JSON nesting is too deep", and it comes
before the envelope check, before ``json_value`` (which recurses once per level) and before any document
is read.
"""
import json
from pathlib import Path

import pytest

from simcase import reader

ROOT = Path(__file__).resolve().parents[2]
ROUTES = ["/api/thermal/validate", "/api/thermal/run", "/api/thermal/transient/validate",
          "/api/thermal/transient/run", "/api/joule/validate", "/api/joule/run"]
EXAMPLE = {"thermal": "thermal_regions.json", "transient": "transient_thermal_uniform.json", "joule": "joule_rectangle.json"}


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    return TestClient(server.app, raise_server_exceptions=False)


def body(route, depth):
    """An envelope whose doc holds an unknown key "zz" nested so that the whole body is ``depth`` deep."""
    name = "transient" if "transient" in route else "joule" if "joule" in route else "thermal"
    doc = json.loads((ROOT / "examples/simcase" / EXAMPLE[name]).read_text(encoding="utf-8"))
    text = json.dumps({"doc": {**doc, "zz": "__Z__"}, "client_revision": 1, "request_seq": 1})
    return text.replace('"__Z__"', "[" * (depth - 2) + "]" * (depth - 2)).encode()


@pytest.fixture
def nothing_past_the_parse(monkeypatch):
    from simcase import Document
    from simcase.studio import thermal_api

    def fail(*_args, **_kwargs):
        raise AssertionError("read past the depth refusal")
    monkeypatch.setattr(thermal_api, "json_value", fail)
    monkeypatch.setattr(Document, "from_dict", fail)


@pytest.mark.parametrize("depth", [65, 1000, 100_000])
@pytest.mark.parametrize("route", ROUTES)
def test_beyond_the_limit_is_refused_first_in_the_reader_s_words(client, nothing_past_the_parse, route, depth):
    reply = client.post(route, content=body(route, depth), headers={"Content-Type": "application/json"})
    assert reply.status_code == 400, (route, reply.text[:300])
    payload = reply.json()
    assert payload["ok"] is False
    assert payload["error"] == {"code": "invalid_json", "message": "the JSON nesting is too deep"}


@pytest.mark.parametrize("route", ROUTES)
def test_at_the_limit_the_body_is_read(client, route):
    reply = client.post(route, content=body(route, reader.MAX_DEPTH), headers={"Content-Type": "application/json"})
    assert reply.status_code != 500
    error = reply.json().get("error") or {}
    assert error.get("code") != "invalid_json", (route, reply.text[:300])
