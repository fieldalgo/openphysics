# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's GET /api/evidence: the words and numbers of ``simcase evidence``, for the types of a result.

The page side is ``studio_evidence.cjs``."""
import json

import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient  # noqa: E402

import simcase  # noqa: E402
from simcase import examples  # noqa: E402
from simcase.result_evidence import evidence, render_text  # noqa: E402

NAMES = ["electric_strip3d", "thermal_chip_stack3d", "joule_strip3d", "thermoelastic_bimetal3d", "elastic_arm3d",
         "multiphysics_joule_thermoelastic_bar3d"]


@pytest.fixture(scope="module")
def client():
    from simcase.studio import app
    return TestClient(app)


def _ask(client, document, language, shape="tetrahedra"):
    params = [("entry", f"{name}:{entry['type']}") for name, entry in document["physics"].items()]
    params += [("coupling", ":".join(c[end].partition(".")[0] for end in ("from", "to")))
               for c in document.get("couplings", {}).values()]
    params += [("shape", shape)] if shape else []
    reply = client.get("/api/evidence", params=[*params, ("language", language)])
    assert reply.status_code == 200 and reply.headers["cache-control"] == "no-store"
    return reply.json()


@pytest.mark.parametrize("language", ["en", "ko"])
@pytest.mark.parametrize("name", NAMES)
def test_the_answer_is_the_command_s(client, tmp_path, name, language):
    document = examples.document(name)
    (tmp_path / "m.json").write_text(json.dumps(document), encoding="utf-8")
    found = evidence(tmp_path / "m.json", language=language)
    text = render_text(found, checks=True).splitlines()
    answer = _ask(client, document, language)
    groups = [*found["physics"], *([found["chain"]] if found["chain"] else [])]
    assert len(answer["groups"]) == len(groups)
    for shown, one in zip(answer["groups"], groups):
        assert shown["has_evidence"] and shown["count"] == sum(len(t["rows"]) for t in one["checks"])
        assert [t["url"] for t in shown["checks"]] == [t["url"] for t in one["checks"]]
        assert sum(len(t["rows"]) for t in shown["checks"]) == shown["count"]
        assert all(f"      - {row}" in text for t in shown["checks"] for row in t["rows"])
        for key in ("not_met", "recorded_as_failed"):
            assert [p["url"] for p in shown[key]] == [p["url"] for p in one[key]]
            assert all(f"    - {p['text']}" in text for p in shown[key])
    behind = [about for about in found["engine"] if about["not_met"]]
    assert [(e["url"], e["not_met"] is not None) for e in answer["engine"]] == [(a["url"], a["concerns_this_run"]) for a in behind]
    assert all(f"    - {p['text']}" in text for e in answer["engine"] for p in e["not_met"] or [])
    assert [p["url"] for p in answer["read"]] == [p["url"] for p in found["read"]]
    short = render_text(found).splitlines()
    assert all(any(line.startswith(f"  - {words}") for line in short) for words in answer["summary"][:4])
    assert len(answer["summary"]) == 5 and answer["summary"][4] == short[1]


@pytest.mark.parametrize(("shape", "shown"), [("tetrahedra", False), ("hexahedra", True), (None, True)])
def test_the_criteria_of_hexahedra(client, shape, shown):
    answer = _ask(client, examples.document("elastic_arm3d"), "en", shape)
    (hexahedra,) = [e for e in answer["engine"] if e["name"] == "hexahedra"]
    assert hexahedra["not_met_count"] == 13 and (hexahedra["not_met"] is not None) is shown


def test_another_type_has_none(client):
    answer = _ask(client, examples.document("thermal_chip_warmup3d"), "en")
    assert [g["has_evidence"] for g in answer["groups"]] == [False] and not answer["engine"]
    assert "no evidence data yet" in answer["summary"][2]


ENTRIES, PAIR = "give 1 to 32 entries, each as entry=<name>:<type>", "a coupling is a pair of entries, from and to; {} is not"
REFUSED = {
    "": ENTRIES, "entry=x": ENTRIES, "entry=:joule.steady3d": ENTRIES, "entry=a:": ENTRIES,
    "&".join(f"entry=p{i}:x" for i in range(33)): ENTRIES,
    "entry=a:b&entry=a:c": "two entries have one name; give each physics its own",
    "entry=a:b&" + "&".join(["coupling=a:a"] * 129): "at most 128 couplings",
    "entry=a:b&coupling=banana": PAIR.format("['banana']"), "entry=a:b&coupling=a:c": PAIR.format("['a', 'c']"),
    "entry=a:b&coupling=a:a:a": PAIR.format("['a', 'a', 'a']"),
    "entry=a:b&language=fr": "language 'fr' is not one of en, ko",
    "entry=a:b&shape=prism": "shape 'prism' is not tetrahedra or hexahedra",
}


@pytest.mark.parametrize("query", REFUSED)
def test_a_request_it_cannot_read_is_refused_in_words_before_anything_is_asked(client, monkeypatch, query):
    from simcase.studio import evidence_api

    def never(*_a, **_k):
        raise AssertionError("asked for a request that is wrong")
    monkeypatch.setattr(evidence_api, "evidence_of_types", never)
    reply = client.get(f"/api/evidence?{query}")
    assert (reply.status_code, reply.json()) == (400, {"detail": REFUSED[query]})


@pytest.mark.parametrize("failure", [ValueError, json.JSONDecodeError, KeyError, simcase.DocumentError])
def test_a_failure_of_a_sound_request_says_nothing_of_itself(client, monkeypatch, caplog, failure):
    from simcase.studio import bodies, evidence_api
    secret = "/home/someone/site-packages/simcase/evidence_data/index.json"

    def fails(*_a, **_k):
        raise failure(secret, "{", 0) if failure is json.JSONDecodeError else failure(secret)
    monkeypatch.setattr(evidence_api, "evidence_of_types", fails)
    with caplog.at_level("WARNING", logger="simcase.studio"):
        reply = client.get("/api/evidence?entry=a:joule.steady3d")
    assert (reply.status_code, reply.json()) == (500, {"detail": bodies.UNEXPECTED})
    assert secret not in reply.text and secret in caplog.text


def test_the_route_s_choices_are_the_command_s():
    from simcase import result_evidence
    from simcase.studio import evidence_api
    assert evidence_api.LANGUAGES == result_evidence.LANGUAGES
    for shape in evidence_api.SHAPES:
        simcase.evidence_of_types({"a": "joule.steady3d"}, shape=shape)


def test_one_public_name_is_added():
    from simcase.result_evidence import evidence_of_types
    assert simcase.__all__.count("evidence_of_types") == 1 and simcase.evidence_of_types is evidence_of_types
