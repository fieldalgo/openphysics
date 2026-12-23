# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD worker and Studio's reader read a study's ``element_shape`` alike (cad_document_v16.md section 17.1).

``"element_shape": "curved"`` is taken on a structural or thermo_structural study right after an
``"element_order": 2`` and read back as written. The key on a study without ``element_order`` 2, out of its
place, or with any other value is refused with ``CAD_SCHEMA`` at ``/studies/<i>/element_shape``; in a version 15
document it is an unknown key. Each document is read by the worker's ``--upgrade`` and by Studio's reader
(drivers/cad_document_driver.cjs), which give the same answer. The base document is the one of
cad_v16_element_order.json.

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


@pytest.mark.parametrize("study, mesh", [(PLATE, {}), (WARM, {"mesh": {"h_mm": 2.0}})])
def test_curved_is_read_right_after_element_order_2(tools, study, mesh):
    written = {**study, "element_order": 2, "element_shape": "curved", **mesh}
    read = answers(document(written))
    assert ordered(read["studies"][0]) == ordered(written)


@pytest.mark.parametrize("keys", [
    {},
    {"element_order": 1},
], ids=["no element_order", "element_order 1"])
def test_without_element_order_2_the_key_is_refused(tools, keys):
    study = {**PLATE, **keys, "element_shape": "curved"}
    assert answers(document(study)) == ("CAD_SCHEMA", "/studies/0/element_shape")


def test_before_element_order_the_key_is_refused(tools):
    study = {**PLATE, "element_shape": "curved", "element_order": 2}
    assert answers(document(study)) == ("CAD_SCHEMA", "/studies/0/element_shape")


def test_after_the_mesh_settings_the_key_is_refused(tools):
    study = {**PLATE, "element_order": 2, "mesh": {"h_mm": 2.0}, "element_shape": "curved"}
    assert answers(document(study)) == ("CAD_SCHEMA", "/studies/0/element_shape")


@pytest.mark.parametrize("value", ["straight", "Curved", "", True, None, ["curved"]])
def test_another_value_is_refused_at_the_key(tools, value):
    study = {**PLATE, "element_order": 2, "element_shape": value}
    assert answers(document(study)) == ("CAD_SCHEMA", "/studies/0/element_shape")


def test_a_bad_element_order_is_named_first(tools):
    study = {**PLATE, "element_order": 3, "element_shape": "curved"}
    assert answers(document(study)) == ("CAD_RANGE", "/studies/0/element_order")


def test_a_study_of_another_kind_does_not_know_the_key(tools):
    study = {"id": "study17", "name": "Field", "kind": "electric", "element_shape": "curved"}
    assert answers(document(study)) == ("CAD_SCHEMA", "/studies/0/element_shape")


def test_a_version_15_document_does_not_know_the_key(tools):
    study = {**PLATE, "element_order": 2, "element_shape": "curved"}
    code, path = answers(document(study, version=15))
    assert code == "CAD_SCHEMA" and path.startswith("/studies/0/element_")
