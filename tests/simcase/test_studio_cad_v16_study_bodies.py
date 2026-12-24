# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD worker and Studio's reader read a study's ``bodies`` alike (cad_document_v16.md section 18.1).

A structural or thermo_structural study may list the bodies its elastic solve takes, after the study's other keys,
its ``element_order`` and ``element_shape``, and before its mesh settings and coupling; it is read back as written.
The readers refuse, all with ``CAD_SCHEMA``: at ``/studies/<i>/bodies`` the key on another study kind or in a version
15 document (an unknown key), a value that is not a list, an empty list, or the key out of its place; at
``/studies/<i>/bodies/<j>`` an entry that is not a string, that repeats an earlier one, or that names no body of the
model. In an assembly an entry is a qualified body, ``<instance>:<body>``. Each document is read by the worker's
``--upgrade`` and by Studio's reader (drivers/cad_document_driver.cjs), which give the same answer. The part document
is the one of cad_v16_element_order.json (one body, ``body3``); the assembly is data/cad_assembly_pair.json (two
instances of one part).

The tests need the CAD worker and Node.js; without them they are skipped, not passed.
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
BASE = json.loads((HERE / "cad_v16_element_order.json").read_text(encoding="utf-8"))["base"]
PAIR = json.loads((HERE / "data" / "cad_assembly_pair.json").read_text(encoding="utf-8"))
DRIVER = HERE / "drivers" / "cad_document_driver.cjs"
STATIC = Path(simcase.__file__).parent / "studio" / "static"
NODE_ENV = cad_worker.node_env(OPENPHYSICS_STUDIO_STATIC=str(STATIC))
PLATE = {"id": "study15", "name": "Plate", "kind": "structural"}
WARM = {"id": "study16", "name": "Warm plate", "kind": "thermo_structural", "reference_kelvin": 293.15}


@pytest.fixture(scope="module")
def tools():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    if not shutil.which("node"):
        pytest.skip("Node.js runs Studio's reader")


def document(study, version=16):
    doc = copy.deepcopy(BASE)
    doc["version"] = version
    doc["studies"] = [study]
    return doc


def assembly(study):
    doc = copy.deepcopy(PAIR)
    doc["version"] = 16
    doc["studies"] = [study]
    return doc


def ordered(value):
    """A JSON value with object keys kept in order, for a comparison that includes the key order."""
    if isinstance(value, dict):
        return [(k, ordered(v)) for k, v in value.items()]
    if isinstance(value, list):
        return [ordered(v) for v in value]
    return value


def answers(doc):
    """The worker's and Studio's answer: the document read, or (code, path)."""
    worker = cad_replay.upgrade(doc)
    job = subprocess.run(["node", str(DRIVER), "read"], input=json.dumps(doc), capture_output=True, text=True,
                         timeout=60, cwd=HERE.parents[1], env=NODE_ENV)
    assert job.returncode == 0, job.stderr
    mine = json.loads(job.stdout)
    if worker["ok"]:
        assert "error" not in mine, mine
        assert ordered(worker["document"]) == ordered(mine)
        return worker["document"]
    assert "error" in mine, (worker, mine)
    assert (worker["code"], worker.get("path")) == (mine["error"]["code"], mine["error"]["path"])
    return worker["code"], worker.get("path")


@pytest.mark.parametrize("study", [
    {**PLATE, "bodies": ["body3"]},
    {**PLATE, "element_order": 2, "bodies": ["body3"], "mesh": {"h_mm": 2.0}},
    {**WARM, "element_order": 2, "element_shape": "curved", "bodies": ["body3"], "mesh": {"h_mm": 2.0}},
], ids=["alone", "after element_order", "after element_shape, before mesh"])
def test_a_list_of_bodies_is_read_back_as_written(tools, study):
    read = answers(document(study))
    assert ordered(read["studies"][0]) == ordered(study)


@pytest.mark.parametrize("value", [[], "body3", None, {"body3": True}], ids=["empty", "string", "null", "object"])
def test_a_value_that_is_not_a_list_of_bodies_is_refused_at_the_key(tools, value):
    assert answers(document({**PLATE, "bodies": value})) == ("CAD_SCHEMA", "/studies/0/bodies")


@pytest.mark.parametrize("bodies, j", [
    ([3], 0),
    (["body3", None], 1),
    (["body3", "body3"], 1),
    (["body9"], 0),
    (["body3", "inst1:body3"], 1),
], ids=["number", "null", "repeated", "unknown", "qualified in a part"])
def test_an_entry_is_refused_at_its_place(tools, bodies, j):
    assert answers(document({**PLATE, "bodies": bodies})) == ("CAD_SCHEMA", f"/studies/0/bodies/{j}")


@pytest.mark.parametrize("study", [
    {**PLATE, "bodies": ["body3"], "element_order": 2},
    {**PLATE, "element_order": 2, "mesh": {"h_mm": 2.0}, "bodies": ["body3"]},
], ids=["before element_order", "after the mesh settings"])
def test_the_key_out_of_its_place_is_refused(tools, study):
    assert answers(document(study)) == ("CAD_SCHEMA", "/studies/0/bodies")


def test_the_key_before_a_study_key_is_refused(tools):
    study = {"id": "study16", "name": "Warm plate", "kind": "thermo_structural", "bodies": ["body3"],
             "reference_kelvin": 293.15}
    assert answers(document(study)) == ("CAD_SCHEMA", "/studies/0/bodies")


def test_a_study_of_another_kind_does_not_know_the_key(tools):
    study = {"id": "study17", "name": "Field", "kind": "electric", "bodies": ["body3"]}
    assert answers(document(study)) == ("CAD_SCHEMA", "/studies/0/bodies")


def test_a_version_15_document_does_not_know_the_key(tools):
    assert answers(document({**PLATE, "bodies": ["body3"]}, version=15)) == ("CAD_SCHEMA", "/studies/0/bodies")


def test_an_assembly_names_instance_bodies(tools):
    study = {**PLATE, "bodies": ["inst2:body3"]}
    read = answers(assembly(study))
    assert read["studies"][0]["bodies"] == ["inst2:body3"]


@pytest.mark.parametrize("entry", ["body3", "partdef1:body3", "inst3:body3", "inst1:body9"])
def test_an_assembly_entry_that_is_no_instance_body_is_refused(tools, entry):
    assert answers(assembly({**PLATE, "bodies": [entry]})) == ("CAD_SCHEMA", "/studies/0/bodies/0")
