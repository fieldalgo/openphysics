# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD worker and Studio's reader read the version 16 clean-up and region features alike
(cad_document_v16.md sections 5 to 7, 9 and 11).

Each document of cad_v16_features.json is read by the worker's ``--upgrade`` and by Studio's reader
(drivers/cad_document_driver.cjs): a valid one comes back as written from both, keys in the writers' order;
a refused one gives the fixture's code, JSON pointer and params in both. A command written with its keys out
of order comes back from the worker in the contract's order, as Studio's addFeature writes it
(studio_cad_v16_features.cjs). The Python side reads no command grammar: the worker validates; it counts the
bodies of a part definition, an enclosure's and a cavity's among them.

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
from simcase.studio import cad_assembly, cad_replay

HERE = Path(__file__).parent
CASES = json.loads((HERE / "cad_v16_features.json").read_text(encoding="utf-8"))
DRIVER = HERE / "drivers" / "cad_document_driver.cjs"
STATIC = Path(simcase.__file__).parent / "studio" / "static"
NODE_ENV = cad_worker.node_env(OPENPHYSICS_STUDIO_STATIC=str(STATIC))


def document(case):
    """A case's document: a number among the commands is a base command (as studio_cad_v16_features.cjs)."""
    commands = [copy.deepcopy(CASES["base_commands"][x] if isinstance(x, int) else x) for x in case["commands"]]
    if case.get("assembly"):
        return {"format": "openphysics-cad", "version": 16, "kind": "assembly", "name": "Regions in a part", "unit": "mm",
                "next_id": 20, "parts": [{"id": "part1", "name": "Plates", "next_id": 20, "files": [], "workplanes": [],
                                          "commands": commands}],
                "instances": [{"id": "i1", "part": "part1"}], "constraints": [], "materials": [], "bodies": [],
                "interfaces": [], "conditions": [], "studies": []}
    doc = {"format": "openphysics-cad", "version": 16, "name": "Clean-up and regions", "unit": "mm", "next_id": 20,
           "files": [], "workplanes": [], "commands": commands, "materials": [], "bodies": [], "interfaces": [],
           "conditions": [], "studies": []}
    doc.update(copy.deepcopy(case.get("top", {})))
    return doc


def as_read(doc):
    """A document as the readers give it back: of the current version (cad_document_v17.md section 1 changes only the
    version of a version 16 one)."""
    return {**doc, "version": cad_replay.DOCUMENT_VERSION} if doc.get("version") == 16 else doc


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


@pytest.mark.parametrize("case", CASES["cases"], ids=lambda c: c["name"])
def test_the_worker_and_studio_read_the_case_alike(tools, case):
    doc = document(case)
    worker, mine = cad_replay.upgrade(doc), studio(doc)
    if case["expect"] is None:
        assert worker["ok"], worker
        assert "error" not in mine, mine
        assert ordered(worker["document"]) == ordered(mine) == ordered(as_read(doc))
        return
    assert worker["ok"] is False and "error" in mine, (worker, mine)
    expect, error = case["expect"], mine["error"]
    assert (worker["code"], worker.get("path")) == (error["code"], error["path"]) == (expect["code"], expect["path"])
    assert worker.get("params") == error["params"], (worker, error)
    if "params" in expect:
        assert worker["params"] == expect["params"]


@pytest.mark.parametrize("entry", CASES["writer"], ids=lambda w: w["command"]["op"] + "-" + str(len(w["keys"])))
def test_the_worker_writes_each_command_in_the_contract_order(tools, entry):
    doc = document({"commands": [0, 1, 2, 3, entry["command"]]})
    out = cad_replay.upgrade(doc)
    assert out["ok"], out
    made = out["document"]["commands"][4]
    assert list(made) == entry["keys"]
    if "margin" in entry:
        assert list(made["margin"]) == entry["margin"]


def test_a_part_definition_counts_its_enclosures_and_cavities():
    commands = [{"op": "extrude", "operation": "new"}, {"op": "enclosure"}, {"op": "cavity"}, {"op": "repair"},
                {"op": "defeature"}, {"op": "boolean", "tools": ["body3"]}]
    assert cad_assembly.part_bodies({"id": "p", "commands": commands}) == 2  # 3 made, 1 consumed
