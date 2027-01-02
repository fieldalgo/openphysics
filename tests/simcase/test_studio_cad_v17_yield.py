# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The material property ``yield_strength`` of CAD document version 17 (cad_document_v17.md section 17.6).

Each reader case of cad_v17_yield.json is read by the worker's ``--upgrade`` and by Studio's reader
(drivers/cad_document_driver.cjs): a valid one comes back as written from both, keys in the writers' order; a refused
one gives the fixture's code and JSON pointer in both, and the same message parameters. A structural study, which does
not read the property, gives the same record with and without it, apart from the document the record holds (the
record of a structural run holds no times). Editing is
tested in studio_cad_v17_yield.cjs.

These tests need the CAD worker and Node.js; without them they are skipped, not passed.
"""
import copy
import json
import shutil
import subprocess
from pathlib import Path

import pytest
import cad_worker

import simcase
from simcase.studio import cad_replay

HERE = Path(__file__).parent
CASES = json.loads((HERE / "cad_v17_yield.json").read_text(encoding="utf-8"))
DRIVER = HERE / "drivers" / "cad_document_driver.cjs"
STATIC = Path(simcase.__file__).parent / "studio" / "static"
NODE_ENV = cad_worker.node_env(OPENPHYSICS_STUDIO_STATIC=str(STATIC))


def document(case):
    """A case's document: the fixture's base with the case's materials and studies, and its version where given."""
    doc = copy.deepcopy(CASES["base"])
    doc["materials"] = copy.deepcopy(case["materials"])
    doc["studies"] = copy.deepcopy(case["studies"])
    if "version" in case:
        doc["version"] = case["version"]
    return doc


def ordered(value):
    """A JSON value with object keys kept in order, for a comparison that includes the key order."""
    if isinstance(value, dict):
        return [(k, ordered(v)) for k, v in value.items()]
    if isinstance(value, list):
        return [ordered(v) for v in value]
    return value


@pytest.fixture(scope="module")
def tools():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    if not shutil.which("node"):
        pytest.skip("Node.js runs Studio's reader")


def studio(doc):
    job = subprocess.run(["node", str(DRIVER), "read"], input=json.dumps(doc), capture_output=True, text=True,
                         timeout=60, cwd=HERE.parents[1], env=NODE_ENV)
    assert job.returncode == 0, job.stderr
    return json.loads(job.stdout)


def test_the_fixture_is_well_formed():
    assert isinstance(CASES["about"], str) and CASES["about"]
    assert CASES["base"]["version"] == cad_replay.DOCUMENT_VERSION == 17
    names = [c["name"] for c in CASES["reader"]]
    assert len(set(names)) == len(names)
    for case in CASES["reader"]:
        if case["expect"] is not None:
            assert list(case["expect"]) == ["code", "path"], case["name"]
            assert case["expect"]["code"] in ("CAD_SCHEMA", "CAD_RANGE"), case["name"]
    codes = {(c["expect"]["code"], c["expect"]["path"]) for c in CASES["reader"] if c["expect"]}
    assert {("CAD_SCHEMA", "/materials/0/yield_strength"), ("CAD_RANGE", "/materials/0/yield_strength"),
            ("CAD_SCHEMA", "/studies/1/parameter/key")} <= codes


@pytest.mark.parametrize("case", CASES["reader"], ids=lambda c: c["name"])
def test_the_worker_and_studio_read_the_case_alike(tools, case):
    doc = document(case)
    worker, mine = cad_replay.upgrade(doc), studio(doc)
    if case["expect"] is None:
        assert worker["ok"], worker
        assert "error" not in mine, mine
        assert ordered(worker["document"]) == ordered(mine) == ordered(doc)
        return
    assert worker["ok"] is False and "error" in mine, (worker, mine)
    expect, error = case["expect"], mine["error"]
    assert (worker["code"], worker.get("path")) == (error["code"], error["path"]) == (expect["code"], expect["path"])
    assert worker.get("params") == error.get("params"), (worker, error)


def test_a_structural_record_is_the_same_with_and_without_a_yield_strength(tools):
    """Section 17.6: only a buckling study reads the property; no kind lists unused material properties."""
    from simcase.studio import cad_study
    from test_studio_cad_order2_limits import Jobs

    def run(doc):
        checked = cad_study.check(doc, "study7", 4.0, None)
        assert "refusal" not in checked, checked
        meshed = cad_study.mesh_run(checked, Jobs())
        assert "refusal" not in meshed, meshed
        solved = cad_study.solve(meshed["volume"], meshed["inputs"])
        assert solved.get("ok") is not False and "refused" not in solved, solved
        record = cad_study.record("0" * 32, doc, checked["study"], meshed["built"], solved,
                                  checked["prepared"]["solid"], meshed["meshes"])
        return json.loads(json.dumps(record))

    plain = document(dict(materials=CASES["base"]["materials"],
                          studies=[dict(id="study7", name="Load", kind="structural")]))
    plain["conditions"] = [c for c in plain["conditions"] if c["kind"] in ("fixed", "pressure")]
    given = copy.deepcopy(plain)
    given["materials"][0]["yield_strength"] = 355e6
    a, b = run(plain), run(given)
    assert b["document"]["materials"][0]["yield_strength"] == 355e6
    assert b["document"] == given and a["document"] == plain
    assert {k: v for k, v in a.items() if k != "document"} == {k: v for k, v in b.items() if k != "document"}
    assert "yield_strength" not in json.dumps({k: v for k, v in b.items() if k != "document"})
