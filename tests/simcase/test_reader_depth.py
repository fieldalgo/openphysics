# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The document reader refuses JSON nested deeper than it reads, on every route.

``json.loads`` reads a body nested 1000 deep, and the reader's clean-up pass (``_clean``) then
recursed once per level and hit the interpreter's limit: Studio answered 500, on the 2D routes in plain
text. The reader now refuses nesting deeper than ``MAX_DEPTH`` with its existing words, E-JSON "the JSON
nesting is too deep", before any recursion beyond it. The deepest JSON file in the repository (examples,
static documents, session fixtures, goldens, test data and docs) is 12 levels, so the limit has a margin
of five, and it is far below the interpreter's recursion limit (1000).
"""
import json
from pathlib import Path

import pytest

import simcase
from simcase import reader

ROOT = Path(__file__).resolve().parents[2]
#: the installed package's Studio documents (the installed suite copies tests, not package sources)
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"


def nested(depth):
    """A JSON value of exactly ``depth`` nested arrays."""
    return "[" * depth + "]" * depth


def test_the_limit_is_one_constant_with_its_margin():
    assert reader.MAX_DEPTH == 64
    deepest = 0
    skip = {".git", "node_modules", "target", "build", "dist"}
    # the files of the checkout or of the installed suite's copy (tests, examples, docs, fixtures), and the
    # installed package's own Studio documents, which the installed suite does not copy
    paths = [p for p in ROOT.rglob("*.json") if not skip & set(p.relative_to(ROOT).parts)]
    paths += sorted(STATIC.rglob("*.json"))
    assert any(p.name == "multiphysics-template.json" for p in paths)
    for path in paths:
        try:
            tree = json.loads(path.read_text(encoding="utf-8-sig"))
        except (ValueError, UnicodeDecodeError):
            continue
        stack = [(tree, 1)]
        while stack:
            node, d = stack.pop()
            if isinstance(node, (dict, list)):
                deepest = max(deepest, d)
                stack.extend((v, d + 1) for v in (node.values() if isinstance(node, dict) else node))
    assert 0 < deepest <= 12 and reader.MAX_DEPTH >= 5 * deepest


@pytest.mark.parametrize("depth", [1, 2, 63, 64])
def test_nesting_up_to_the_limit_is_read(depth):
    tree, found = reader.parse(nested(depth))
    assert found == [] and tree is not None


@pytest.mark.parametrize("depth", [65, 66, 1000, 5000, 100_000])
def test_nesting_beyond_the_limit_is_refused_in_the_reader_s_words(depth):
    tree, found = reader.parse(nested(depth))
    assert tree is None and [(d.code, d.path, d.message) for d in found] == [("E-JSON", "", "the JSON nesting is too deep")]


def test_the_depth_counts_objects_and_arrays_alike():
    text = '{"a": ' * 32 + nested(32) + "}" * 32           # 64 levels
    assert reader.parse(text)[1] == []
    assert [d.message for d in reader.parse('{"a": ' + text + "}")[1]] == ["the JSON nesting is too deep"]


ROUTES_2D = ["/api/validate", "/api/mesh", "/api/run", "/api/multiphysics/validate", "/api/geometry-lab/evaluate"]


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    return TestClient(server.app, raise_server_exceptions=False)


def body(doc, depth, **extra):
    """An envelope whose doc holds an unknown key "zz" nested so that the whole body is ``depth`` deep."""
    text = json.dumps({"doc": {**doc, "zz": "__Z__"}, **extra})
    return text.replace('"__Z__"', nested(depth - 2)).encode()


@pytest.mark.parametrize("route", ROUTES_2D + ["/api/model3d/check"])
def test_every_route_refuses_beyond_the_limit_with_json_and_reads_the_limit(client, route):
    if route == "/api/multiphysics/validate":
        doc = client.get("/api/multiphysics/template").json(); doc = doc.get("doc", doc); extra = {}
    elif route in ("/api/geometry-lab/evaluate", "/api/model3d/check"):
        doc = json.loads((STATIC / "model3d-layer-stack-3d.json").read_text()); extra = {"component": "stack3d"}
    else:
        doc = client.get("/api/examples/soi_strip").json(); doc["study"] = {"type": "single"}; extra = {}
    post = lambda depth: client.post(route, content=body(doc, depth, **extra), headers={"Content-Type": "application/json"})
    over = post(65)
    assert over.status_code == 400, (route, over.status_code, over.text[:200])
    payload = over.json()                               # JSON, not plain text
    assert "the JSON nesting is too deep" in json.dumps(payload)
    # at the limit the body is read: the same answer as a shallow one (the unknown key "zz" refused by name)
    at, shallow = post(64), post(3)
    assert at.status_code == shallow.status_code != 500
    at.json()


def test_the_material_preview_refuses_beyond_the_limit_in_its_422_form(client):
    """It read its body with reader.parse too, and answered 500 in plain text."""
    def post(depth):
        text = '{"name": "physmat:Si", "x": ' + nested(depth - 1) + "}"
        return client.post("/api/materials/preview", content=text.encode(), headers={"Content-Type": "application/json"})
    over = post(65)
    assert over.status_code == 422
    assert over.json()["detail"][0]["type"] == "json_invalid"
    assert "the JSON nesting is too deep" in over.json()["detail"][0]["msg"]
    at = post(64)                                       # read: the preview ignores a key it does not use
    assert at.status_code == 200 and at.json()["name"] == "physmat:Si"
