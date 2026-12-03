# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The geometry reader refuses a list or an object where a component's dimension or a feature's type is a name.

``dimension`` and a feature's ``type`` were looked up in a set (``x in {...}``), which raises TypeError for
a list or an object: Studio answered 500 on /api/geometry-lab/evaluate and the 3D model routes. They now
take the reader's own refusals for a wrong value, at their paths. A type that is not a string is shown as
the document writes it (its JSON text: true, not True), never as a Python repr.
"""
import copy
import json
from pathlib import Path

import pytest

import simcase
from simcase import GeometryError, parse_geometry

#: the installed package's Studio documents (the installed suite copies tests, not package sources)
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"
CARD = json.loads((STATIC / "model3d-layer-stack-3d.json").read_text(encoding="utf-8"))
COMP = ["geometry", "components", "stack3d"]


def with_value(path, value):
    d = copy.deepcopy(CARD)
    cur = d
    for k in path[:-1]:
        cur = cur[k]
    cur[path[-1]] = value
    return d


@pytest.mark.parametrize("value", [[], ["3d"], {}, {"a": 1}, 3, True, None])
def test_a_dimension_that_is_not_a_name_is_refused_at_its_path(value):
    with pytest.raises(GeometryError) as e:
        parse_geometry(with_value(COMP + ["dimension"], value))
    assert e.value.code == "E-VALUE-FORM" and e.value.path == "geometry.components.stack3d.dimension"
    assert str(e.value) == "geometry.components.stack3d.dimension: expected '2d', 'axisymmetric' or '3d'"


@pytest.mark.parametrize("value,shown", [([], "[]"), (["box"], '["box"]'), ({}, "{}"), ({"box": 1}, '{"box": 1}'),
                                         ({"box": True, "x": None}, '{"box": true, "x": null}'), (3, "3"), (True, "true"),
                                         (1.5, "1.5")])
def test_a_feature_type_that_is_not_a_name_is_refused_at_its_path(value, shown):
    with pytest.raises(GeometryError) as e:
        parse_geometry(with_value(COMP + ["features", 1, "type"], value))
    assert str(e.value).startswith(f"geometry.components.stack3d.features[1].type: {shown} is not a 3d feature; expected one of ")


def test_names_are_read_as_before():
    parse_geometry(CARD)
    with pytest.raises(GeometryError) as e:
        parse_geometry(with_value(COMP + ["features", 1, "type"], "cone"))
    assert str(e.value).startswith("geometry.components.stack3d.features[1].type: 'cone' is not a 3d feature")


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    return TestClient(server.app, raise_server_exceptions=False)


@pytest.mark.parametrize("route", ["/api/geometry-lab/evaluate", "/api/model3d/display", "/api/model3d/check"])
@pytest.mark.parametrize("path,value", [(COMP + ["features", 1, "type"], []), (COMP + ["features", 0, "type"], {}), (COMP + ["dimension"], {})])
def test_the_routes_answer_the_refusal_not_500(client, route, path, value):
    reply = client.post(route, json={"doc": with_value(path, value), "component": "stack3d"})
    assert reply.status_code != 500, reply.text[:200]
    body = reply.json()
    assert body.get("ok") is False and ".type: " in body["refused"] or ".dimension: expected" in body["refused"], body
    if path[-1] == "type":                                                   # the value as JSON, not a repr
        assert f".type: {json.dumps(value)} is not a 3d feature" in body["refused"], body
