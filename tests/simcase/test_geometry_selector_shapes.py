# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A mesh control's select of the wrong shape is refused in the reader's words, not with a Python error.

The region and boundary resolvers read an object selector as ``(k, v), = expr.items()``: {} or two keys
raised ValueError and ``{"between": [x]}`` ValueError, and /api/multiphysics/validate answered 500. They
now refuse with the selections reader's words, "a selector expression is a string or an object with one
key", and name what "between" takes; "any" keeps its own refusal (``any_members``). The control's select is
quoted in those words as the document writes it (its JSON text), never as a Python repr.
"""
import copy

import pytest

WORDS = "a selector expression is a string or an object with one key"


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


def messages(client, template, select):
    doc = copy.deepcopy(template)
    doc["mesh"]["controls"][0]["select"] = select
    reply = client.post("/api/multiphysics/validate", json={"doc": doc})
    assert reply.status_code == 200, (select, reply.status_code, reply.text[:200])
    body = reply.json()
    assert body["ok"] is False
    return [d["message"] for d in body["diagnostics"] if d["severity"] == "error"]


@pytest.mark.parametrize("select", [{}, {"material": "x", "feature": "y"}])
def test_a_selector_of_the_wrong_shape_is_refused_in_the_reader_s_words(client, template, select):
    found = messages(client, template, select)
    assert any(WORDS in m for m in found), found


@pytest.mark.parametrize("select", [["core"], 3, True, None])
def test_a_selector_that_is_not_an_object_keeps_its_refusal(client, template, select):
    assert messages(client, template, select) == ["a selection is a name or a selector object"]


ANY_LIST = 'under "any" expected a list of selections, got '


@pytest.mark.parametrize("select,words", [({"any": 3}, ANY_LIST + "3"),
                                          ({"any": "core"}, ANY_LIST + '"core"'),
                                          ({"any": [{}]}, WORDS),
                                          ({"between": ["core"]}, "'between' selects boundaries, not regions"),
                                          ({"between": 3}, "'between' selects boundaries, not regions")])
def test_any_and_between_are_refused_by_name(client, template, select, words):
    # a mesh control's select is read as a region first: "between" names a boundary, and the region
    # reader's words are the answer (the boundary reader now refuses its shape too, not with a Python error)
    found = messages(client, template, select)
    assert any(words in m for m in found), found


def test_the_boundary_reader_names_the_shape_of_between():
    from simcase import GeometryError, geometry_engine
    with pytest.raises(GeometryError) as e:
        geometry_engine._resolve_boundary(None, None, {"between": ["core"]}, "where", ())
    assert str(e.value) == 'where: "between" takes two selectors'
    with pytest.raises(GeometryError) as e:
        geometry_engine._resolve_boundary(None, None, {}, "where", ())
    assert str(e.value) == f"where: {WORDS}"


def test_a_selector_of_the_right_shape_reads_as_before(client, template):
    doc = copy.deepcopy(template)
    reply = client.post("/api/multiphysics/validate", json={"doc": doc})
    assert reply.status_code == 200 and reply.json()["ok"] is True


@pytest.mark.parametrize("select,shown", [({}, "{}"), ({"material": "x", "feature": True}, '{"material": "x", "feature": true}'),
                                          ({"between": [None]}, '{"between": [null]}')])
def test_the_control_s_select_is_quoted_as_the_document_writes_it(client, template, select, shown):
    # the reply's path names the entry (mesh.controls[i].select); its message starts with the select
    # as the document writes it, once (it was "mesh.controls[0]: mesh.controls: select ...")
    found = messages(client, template, select)
    assert any(m.startswith(f"select {shown}: ") for m in found), found
    assert not any("mesh.controls" in m for m in found), found
