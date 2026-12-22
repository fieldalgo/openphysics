# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD worker and Studio's reader read a study's ``element_order`` alike (cad_document_v16.md section 15.1).

Each reader case of cad_v16_element_order.json is read by the worker's ``--upgrade`` and by Studio's reader
(drivers/cad_document_driver.cjs): a valid one comes back as written from both, keys in the writers' order and
a written 1 kept; a refused one gives the fixture's code and JSON pointer in both. Every run case is a document
both readers accept; its run-time answer (``CAD_ELEMENT_ORDER``, section 15.3) belongs to the run. The Python
side reads no study grammar: the worker validates. Editing is tested in studio_cad_v16_element_order.cjs.

The reader tests need the CAD worker and Node.js; without them they are skipped, not passed.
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
CASES = json.loads((HERE / "cad_v16_element_order.json").read_text(encoding="utf-8"))
DRIVER = HERE / "drivers" / "cad_document_driver.cjs"
STATIC = Path(simcase.__file__).parent / "studio" / "static"
NODE_ENV = cad_worker.node_env(OPENPHYSICS_STUDIO_STATIC=str(STATIC))
REASONS = {"heat_study": ["study"], "tables": ["bodies", "properties"], "meshes": []}


def document(case):
    """A case's document: the fixture's base with the case's studies, its version and materials where given."""
    doc = copy.deepcopy(CASES["base"])
    doc["studies"] = copy.deepcopy(case["studies"])
    for key in ("version", "materials"):
        if key in case:
            doc[key] = copy.deepcopy(case[key])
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
    assert CASES["base"]["version"] == 16 and CASES["base"]["studies"] == []
    names = [c["name"] for c in CASES["reader"] + CASES["run"]]
    assert len(set(names)) == len(names)
    for case in CASES["reader"]:
        if case["expect"] is not None:
            assert list(case["expect"]) == ["code", "path"], case["name"]
            assert case["expect"]["code"] in ("CAD_SCHEMA", "CAD_RANGE"), case["name"]
            assert case["expect"]["path"].endswith("/element_order"), case["name"]
    reasons = []
    for case in CASES["run"]:
        expect = case["expect"]
        if expect is None:
            continue
        assert list(expect) == ["code", "path", "params"] and expect["code"] == "CAD_ELEMENT_ORDER", case["name"]
        params = expect["params"]
        assert list(params) == ["reason", "element_order", *REASONS[params["reason"]]], case["name"]
        assert params["element_order"] == 2
        reasons.append(params["reason"])
    assert set(reasons) == set(REASONS)
    assert any(c["expect"] is None for c in CASES["run"])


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
    error = mine["error"]
    assert (worker["code"], worker.get("path")) == (error["code"], error["path"]) == (case["expect"]["code"],
                                                                                       case["expect"]["path"])
    assert worker.get("params") == error["params"], (worker, error)


@pytest.mark.parametrize("case", CASES["run"], ids=lambda c: c["name"])
def test_both_readers_accept_each_run_case(tools, case):
    doc = document(case)
    worker, mine = cad_replay.upgrade(doc), studio(doc)
    assert worker["ok"], worker
    assert "error" not in mine, mine
    assert ordered(worker["document"]) == ordered(mine) == ordered(doc)


def test_readers_take_element_order_from_one_version():
    """Studio's reader and the worker's take ``element_order`` from the same version, each from one constant
    (section 11): moving the key to a later version changes these two lines and the fixture's versions."""
    import re

    schema = (STATIC / "workspace-cad-schema.mjs").read_text(encoding="utf-8")
    worker = (Path(__file__).parents[2] / "tools" / "studio_cad" / "document.rs").read_text(encoding="utf-8")
    js = re.findall(r"export const CAD_ELEMENT_ORDER_SINCE=(\d+);", schema)
    rs = re.findall(r"const ELEMENT_ORDER_SINCE: u64 = (\d+);", worker)
    assert js == rs == ["16"]
    assert "grammar>=CAD_ELEMENT_ORDER_SINCE&&CAD_ELEMENT_ORDER_KINDS" in schema
    assert "grammar >= ELEMENT_ORDER_SINCE && ELEMENT_ORDER_KINDS" in worker
