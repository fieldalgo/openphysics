# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio takes at most MAX_SHAPES shapes in a flat geometry block (no ``version``).

Resolving a flat block subtracts the union of every later shape from each shape (``geometry.resolve_regions``),
so its cost grows with the square of the shape count. Many small disjoint squares in the soi_strip document,
measured by the rule fixed before measuring (the largest power of two from 64 at which /api/validate and
/api/mesh each answered in 10 s or less): /api/mesh took 3.2 s at 256, 12.2 s at 512, 34.8 s at 1024, 148 s
at 2048 and over 600 s at 4096 and at 9640 (the most that fit the 1 MiB body). The limit is 256. Studio's
document body reader refuses a larger flat block, by the raw list's length, before any document is read or any
shape resolved. The heat and Joule routes keep their own region bound of 64 shapes. Python and the CLI are not
bounded.
"""
import copy
import json
import math
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
LIMIT = 256
WORDS = "{n} shapes in a flat geometry block; Studio takes at most 256."


def soi(n):
    """examples/simcase/soi_strip.json with its core plus n - 1 disjoint 0.02 um squares (n shapes in all)."""
    d = json.loads((ROOT / "examples/simcase/soi_strip.json").read_text(encoding="utf-8"))
    d["study"] = {"type": "single"}
    dom = d["geometry"]["domain"]
    extra = n - len(d["geometry"]["shapes"])
    cols = math.ceil(math.sqrt(max(extra, 1)))
    rows = math.ceil(max(extra, 1) / cols)
    px, py = (dom["xmax"] - dom["xmin"]) / cols, (dom["ymax"] - dom["ymin"]) / rows
    d["geometry"]["shapes"] += [{"name": f"s{i}", "type": "rect", "x": round(dom["xmin"] + px * (i % cols + 0.5) - 0.01, 3),
                                 "y": round(dom["ymin"] + py * (i // cols + 0.5) - 0.01, 3), "w": 0.02, "h": 0.02,
                                 "material": "physmat:SiO2"} for i in range(extra)]
    assert len(d["geometry"]["shapes"]) == n
    return d


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    return TestClient(server.app, raise_server_exceptions=False)


@pytest.fixture
def resolutions(monkeypatch):
    from simcase import geometry
    calls = []
    real = geometry.resolve_regions
    monkeypatch.setattr(geometry, "resolve_regions", lambda doc: calls.append(len(doc.shapes)) or real(doc))
    return calls


def test_the_constant():
    from simcase.studio import limits
    assert limits.MAX_SHAPES == LIMIT


@pytest.mark.parametrize("route", ["/api/validate", "/api/mesh", "/api/run"])
def test_over_the_limit_is_refused_before_any_shape_is_resolved(client, resolutions, route):
    reply = client.post(route, json={"doc": soi(LIMIT + 1)})
    assert reply.status_code == 400, (route, reply.text[:300])
    body = reply.json()
    assert body["detail"] == WORDS.format(n=LIMIT + 1)
    assert [{k: d[k] for k in ("code", "severity", "path", "message")} for d in body["diagnostics"]] == [
        {"code": "E-DOMAIN", "severity": "error", "path": "geometry.shapes", "message": WORDS.format(n=LIMIT + 1)}]
    assert resolutions == []


@pytest.mark.parametrize("route", ["/api/validate", "/api/mesh"])
def test_at_the_limit_is_answered(client, route):
    reply = client.post(route, json={"doc": soi(LIMIT)})
    assert reply.status_code == 200, (route, reply.text[:300])
    assert "Studio takes at most" not in reply.text


def test_only_a_flat_block_is_counted():
    from simcase.studio import limits
    d = soi(LIMIT + 1)
    assert limits.shape_count_refusal(d) == ("geometry.shapes", WORDS.format(n=LIMIT + 1))
    for name, change in (("a version", lambda g: g.__setitem__("version", 1)),
                         ("shapes an object", lambda g: g.__setitem__("shapes", {"a": g["shapes"][0]})),
                         ("shapes a string", lambda g: g.__setitem__("shapes", "x" * 300)),
                         ("no shapes", lambda g: g.pop("shapes"))):
        e = copy.deepcopy(d)
        change(e["geometry"])
        assert limits.shape_count_refusal(e) is None, name
    assert limits.shape_count_refusal({"geometry": [1] * 300}) is None
    assert limits.shape_count_refusal([]) is None


def test_bodies_of_another_shape_answer_as_without_the_check(client, monkeypatch):
    from simcase.studio import limits
    bodies = []
    for change in (lambda g: g.__setitem__("version", 1), lambda g: g.__setitem__("shapes", {"a": 1}),
                   lambda g: g.pop("shapes")):
        e = soi(LIMIT + 1)
        change(e["geometry"])
        bodies.append(e)
    with_check = [client.post("/api/validate", json={"doc": e}) for e in bodies]
    monkeypatch.setattr(limits, "shape_count_refusal", lambda tree: None)
    without = [client.post("/api/validate", json={"doc": e}) for e in bodies]
    for a, b in zip(with_check, without):
        assert (a.status_code, a.content) == (b.status_code, b.content)


def test_the_heat_routes_keep_their_own_bound():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    client = TestClient(server.app, raise_server_exceptions=False)
    d = json.loads((ROOT / "examples/simcase/thermal_regions.json").read_text(encoding="utf-8"))
    first = d["geometry"]["shapes"][0]
    d["geometry"]["shapes"] += [dict(first, name=f"s{i}") for i in range(LIMIT + 1 - len(d["geometry"]["shapes"]))]
    reply = client.post("/api/thermal/validate", json={"doc": d, "client_revision": 1, "request_seq": 1})
    assert reply.status_code == 413 and reply.json()["error"]["code"] == "geometry_limit_exceeded"
