# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A mesh control's select with a key that is no selector key is refused as an unknown key.

A control's select is read as a region first, then as a boundary, and the region reader's words are
the answer. The region reader answered every key it does not take with "'<key>' selects boundaries,
not regions", so ``{"region": "via"}`` or a misspelt key was told it named a boundary. The region
reader now says that only for the boundary keys (``provenance``, ``of``, ``between``) and answers any
other key "unknown selector key '<key>'", the words the boundary reader and the selections reader
already use, in 2D and 3D. The boundary keys keep their answer in 2D
(``test_geometry_selector_shapes.test_any_and_between_are_refused_by_name``), and in 3D a boundary
key is still read as a boundary.
"""
import copy
import json
from pathlib import Path

import pytest

import simcase
from simcase.geometry_document import GeometryError

CARD3D = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
UNKNOWN = [{"region": "via"}, {"nonsense": "via"}, {"inside": "via"}]


def _refusal_3d(select) -> str:
    doc = json.loads(CARD3D.read_text(encoding="utf-8"))
    doc["mesh"]["controls"] = [{"select": select, "element_size": "1 um"}]
    with pytest.raises(GeometryError) as e:
        simcase.estimate_mesh3d(doc)
    return str(e.value)


@pytest.mark.parametrize("select", UNKNOWN)
def test_3d_an_unknown_key_is_named_unknown(select):
    key = next(iter(select))
    words = _refusal_3d(select)
    assert f"unknown selector key {key!r}" in words, words
    assert "selects boundaries" not in words, words


@pytest.mark.parametrize("select", [{"provenance": "via.top"}, {"of": "via"}])
def test_3d_a_boundary_key_is_read_as_a_boundary(select):
    # a pin (it passes before the change too): a boundary key reaches the boundary reader, whose
    # selection a size does not take yet; it is never called unknown
    words = _refusal_3d(select)
    assert "a size on a boundary selection is not taken yet" in words, words
    assert "unknown selector key" not in words, words


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    return TestClient(server.app, raise_server_exceptions=False)


@pytest.fixture(scope="module")
def template(client):
    t = client.get("/api/multiphysics/template").json()
    return t.get("doc", t)


@pytest.mark.parametrize("select", UNKNOWN)
def test_2d_an_unknown_key_is_named_unknown(client, template, select):
    doc = copy.deepcopy(template)
    doc["mesh"]["controls"][0]["select"] = select
    reply = client.post("/api/multiphysics/validate", json={"doc": doc})
    assert reply.status_code == 200, reply.text[:200]
    found = [d["message"] for d in reply.json()["diagnostics"] if d["severity"] == "error"]
    key = next(iter(select))
    assert any(f"unknown selector key {key!r}" in m for m in found), found
    assert not any("selects boundaries" in m for m in found), found
