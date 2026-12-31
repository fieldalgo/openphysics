# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A version 16 document holds up to 512 commands and 512 body entries; versions up to 15 keep 128
(cad_document_v16.md section 7).

Each document is read by the worker's ``--upgrade`` and by Studio's reader (drivers/cad_document_driver.cjs),
and both give the same answer: the longest list read as written (an older version upgraded to 16), one entry
more refused with ``CAD_SCHEMA`` at the list. Body entries name bodies the document does not make, so a list within the limit is refused
further on, at its first entry's ``body`` (``CAD_ID_UNKNOWN``): the list's length passed.

The tests need the CAD worker and Node.js; without them they are skipped, not passed.
"""
import json
import shutil
import subprocess
from pathlib import Path

import pytest
import cad_worker

import simcase
from simcase.studio import cad_replay

HERE = Path(__file__).parent
DRIVER = HERE / "drivers" / "cad_document_driver.cjs"
STATIC = Path(simcase.__file__).parent / "studio" / "static"
NODE_ENV = cad_worker.node_env(OPENPHYSICS_STUDIO_STATIC=str(STATIC))


@pytest.fixture(scope="module")
def tools():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    if not shutil.which("node"):
        pytest.skip("Node.js runs Studio's reader")


def document(version, commands, bodies):
    """A part document of `commands` empty sketches and `bodies` body entries."""
    sketch = {"plane": "XY", "points": [], "lines": [], "arcs": [], "circles": [], "constraints": []}
    return {"format": "openphysics-cad", "version": version, "name": "Long lists", "unit": "mm", "next_id": 100000,
            "files": [], "workplanes": [],
            "commands": [{"op": "sketch", "id": f"sketch{i + 1}", **sketch} for i in range(commands)],
            "materials": [], "bodies": [{"body": f"body{i + 1}"} for i in range(bodies)], "interfaces": [],
            "conditions": [], "studies": []}


def answers(doc):
    """(code, path) from the worker and from Studio; (None, None) for a document read as written."""
    worker = cad_replay.upgrade(doc)
    job = subprocess.run(["node", str(DRIVER), "read"], input=json.dumps(doc), capture_output=True, text=True,
                         timeout=60, cwd=HERE.parents[1], env=NODE_ENV)
    assert job.returncode == 0, job.stderr
    mine = json.loads(job.stdout)
    if worker["ok"]:
        assert "error" not in mine, mine
        assert worker["document"] == mine == {**doc, "version": cad_replay.DOCUMENT_VERSION}  # an older version comes back upgraded
        return None, None
    assert "error" in mine, (worker, mine)
    assert (worker["code"], worker.get("path")) == (mine["error"]["code"], mine["error"]["path"])
    return worker["code"], worker.get("path")


@pytest.mark.parametrize(("version", "limit"), [(16, 512), (15, 128)])
def test_commands_up_to_the_version_limit_are_read(tools, version, limit):
    assert answers(document(version, limit, 0)) == (None, None)
    assert answers(document(version, limit + 1, 0)) == ("CAD_SCHEMA", "/commands")


@pytest.mark.parametrize(("version", "limit"), [(16, 512), (15, 128)])
def test_body_entries_up_to_the_version_limit_pass_the_length_check(tools, version, limit):
    assert answers(document(version, 1, limit)) == ("CAD_ID_UNKNOWN", "/bodies/0/body")
    assert answers(document(version, 1, limit + 1)) == ("CAD_SCHEMA", "/bodies")


def test_an_assembly_part_definition_holds_512_commands(tools):
    part = document(16, 512, 0)
    doc = {"format": "openphysics-cad", "version": 16, "kind": "assembly", "name": "Long part", "unit": "mm",
           "next_id": 100000, "parts": [{"id": "part1", "name": "Sketches", "next_id": 100000, "files": [],
                                         "workplanes": [], "commands": part["commands"]}],
           "instances": [{"id": "i1", "part": "part1"}], "constraints": [], "materials": [], "bodies": [],
           "interfaces": [], "conditions": [], "studies": []}
    assert answers(doc) == (None, None)
    doc["parts"][0]["commands"].append({**part["commands"][0], "id": "sketch999"})
    assert answers(doc) == ("CAD_SCHEMA", "/parts/0/commands")
