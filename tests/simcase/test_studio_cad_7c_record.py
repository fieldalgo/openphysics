# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The run record's optional ``unconfirmed_contacts`` (docs/packages/simcase/cad_stage7c.md section 1.6): the
warning's pairs, written right after ``versions`` when a run starts with unconfirmed pairs, absent otherwise."""
from simcase.studio import cad_runs

PAIRS = [dict(contact="~inst4:body3|inst5:body3", status="ambiguous", state="bonded")]


def test_pairs_are_the_warnings_list():
    assert cad_runs.unconfirmed_pairs(PAIRS)
    assert cad_runs.unconfirmed_pairs([dict(contact="~a|b", status="inert", state="none")])
    for bad in ([], {}, [dict(PAIRS[0], state="glued")], [dict(PAIRS[0], status="kept")],
                [dict(PAIRS[0], extra=1)], [dict(PAIRS[0], contact="a|b")], [dict(PAIRS[0], contact=3)]):
        assert not cad_runs.unconfirmed_pairs(bad), bad


def test_the_key_follows_versions_and_nothing_else_changes():
    record = dict(result="cad-steady-heat-v4", run="r", document={}, settings={}, mesh_key="k", mesh={},
                  versions=dict(cad_protocol=10), values={}, maps="not kept", measured={})
    out = cad_runs.noted(dict(ok=True, record=record), PAIRS)["record"]
    assert list(out) == ["result", "run", "document", "settings", "mesh_key", "mesh", "versions",
                         "unconfirmed_contacts", "values", "maps", "measured"]
    assert out["unconfirmed_contacts"] == PAIRS
    assert {k: v for k, v in out.items() if k != "unconfirmed_contacts"} == record


def test_no_pairs_or_no_record_leaves_the_answer():
    answer = dict(ok=True, record=dict(result="x", versions={}))
    assert cad_runs.noted(answer, None) is answer and cad_runs.noted(answer, []) is answer
    refused = dict(ok=False, code="CAD_HEAT")
    assert cad_runs.noted(refused, PAIRS) is refused


def test_a_malformed_request_is_refused_before_the_run():
    runs = cad_runs.CadRuns(jobs=None)
    out = runs.start({"format": "openphysics-cad"}, unconfirmed_contacts=[dict(contact="x")])
    assert out["ok"] is False and out["code"] == "CAD_SCHEMA", out


def test_both_run_routes_take_the_key():
    from fastapi.testclient import TestClient
    from simcase.studio import app
    client = TestClient(app)
    doc = {"format": "openphysics-cad", "version": 13, "name": "x", "unit": "mm"}
    for route in ("/api/model3d/cad/runs", "/api/model3d/cad/heat"):
        bad = client.post(route, json={"doc": doc, "unconfirmed_contacts": [{"contact": "x"}]}).json()
        assert bad["ok"] is False and bad["code"] == "CAD_SCHEMA" and "unconfirmed_contacts" in bad["refused"], (route, bad)
    # a well-formed list passes the envelope: the synchronous run refuses the document itself next
    good = client.post("/api/model3d/cad/heat", json={"doc": doc, "unconfirmed_contacts": PAIRS}).json()
    assert good["ok"] is False and "unconfirmed_contacts" not in (good.get("refused") or ""), good
