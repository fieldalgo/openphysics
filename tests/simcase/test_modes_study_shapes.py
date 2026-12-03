# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An em.modes2d document whose study has no type, or a study of the wrong JSON type, is refused by name.

``_study`` read ``study["type"]``: a study {} or one without its type raised KeyError, and Studio's
/api/validate and /api/mesh answered 500. A study without a type now takes the refusal of a wrong type,
'study.type: em.modes2d takes "single" or "sweep"'. A study that is not an object ([], "x", 3) was
already refused by the reader, and still is.
"""
import copy

import pytest

SINGLE_OR_SWEEP = 'study.type: em.modes2d takes "single" or "sweep"'


def strings(reply):
    """Every string in a JSON reply (its messages, decoded)."""
    out, stack = [], [reply.json()]
    while stack:
        n = stack.pop()
        if isinstance(n, str):
            out.append(n)
        elif isinstance(n, dict):
            stack.extend(n.values())
        elif isinstance(n, list):
            stack.extend(n)
    return out


def says(reply, words):
    return any(words in s for s in strings(reply))


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    return TestClient(server.app, raise_server_exceptions=False)


@pytest.fixture(scope="module")
def strip(client):
    doc = client.get("/api/examples/soi_strip").json()
    doc["study"] = {"type": "single"}
    return doc


@pytest.mark.parametrize("study", [{}, {"tracking": {}}])
@pytest.mark.parametrize("route", ["/api/validate", "/api/mesh"])
def test_a_study_without_a_type_is_refused_by_name(client, strip, study, route):
    doc = copy.deepcopy(strip); doc["study"] = study
    reply = client.post(route, json={"doc": doc})
    assert reply.status_code in (200, 400), (reply.status_code, reply.text[:200])
    assert says(reply, SINGLE_OR_SWEEP), reply.text[:200]


@pytest.mark.parametrize("study", [[], "x", 3, None, True, {"values": [1]}])
@pytest.mark.parametrize("route", ["/api/validate", "/api/mesh"])
def test_a_study_of_the_wrong_json_type_keeps_its_refusal(client, strip, study, route):
    doc = copy.deepcopy(strip); doc["study"] = study
    reply = client.post(route, json={"doc": doc})
    assert reply.status_code in (200, 400) and says(reply, "study"), (reply.status_code, reply.text[:200])


@pytest.mark.parametrize("route", ["/api/validate", "/api/mesh"])
def test_a_study_of_another_type_and_a_missing_study_read_as_before(client, strip, route):
    doc = copy.deepcopy(strip); doc["study"] = {"type": "transient"}
    assert says(client.post(route, json={"doc": doc}), SINGLE_OR_SWEEP)
    doc = copy.deepcopy(strip); del doc["study"]
    assert client.post(route, json={"doc": doc}).status_code != 500
