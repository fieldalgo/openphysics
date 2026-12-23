# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An import's `accept` (cad_document_v16.md section 4.9): `"kernel_check"` is read and written back in the
writers' order, after `surfaces` and before `name`; any other value is refused with ``CAD_SCHEMA`` at
`/commands/<i>/accept`; in a version 15 document the key is unknown. The worker's ``--upgrade`` and Studio's
reader (drivers/cad_document_driver.cjs) give the same answers.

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
DRIVER = HERE / "drivers" / "cad_document_driver.cjs"
STATIC = Path(simcase.__file__).parent / "studio" / "static"
NODE_ENV = cad_worker.node_env(OPENPHYSICS_STUDIO_STATIC=str(STATIC))
TEXT = "ISO-10303-21;\nEND-ISO-10303-21;\n"


@pytest.fixture(scope="module")
def tools():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    if not shutil.which("node"):
        pytest.skip("Node.js runs Studio's reader")


def document(version, **keys):
    """A document of one import, its optional keys `keys` written in the order given."""
    import hashlib
    data = TEXT.encode()
    command = {"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": 7, "occurrence": [], **keys}
    return {"format": "openphysics-cad", "version": version, "name": "Accept", "unit": "mm", "next_id": 10,
            "files": [{"id": "file1", "name": "part.step", "sha256": hashlib.sha256(data).hexdigest(),
                       "bytes": len(data), "text": TEXT}],
            "workplanes": [], "commands": [command], "materials": [], "bodies": [], "interfaces": [],
            "conditions": [], "studies": []}


def answers(doc):
    """The worker's and Studio's answer: the document read, or (code, path)."""
    worker = cad_replay.upgrade(doc)
    job = subprocess.run(["node", str(DRIVER), "read"], input=json.dumps(doc), capture_output=True, text=True,
                         timeout=60, cwd=HERE.parents[1], env=NODE_ENV)
    assert job.returncode == 0, job.stderr
    mine = json.loads(job.stdout)
    if worker["ok"]:
        assert "error" not in mine, mine
        assert worker["document"] == mine
        return worker["document"]
    assert "error" in mine, (worker, mine)
    assert (worker["code"], worker.get("path")) == (mine["error"]["code"], mine["error"]["path"])
    return worker["code"], worker.get("path")


def test_accept_is_read_and_written_after_surfaces(tools):
    doc = document(16, name="Housing", accept="kernel_check", surfaces="analytic")
    read = answers(doc)
    assert list(read["commands"][0]) == ["op", "id", "file", "body", "item", "occurrence", "surfaces", "accept", "name"]
    assert read["commands"][0]["accept"] == "kernel_check"


@pytest.mark.parametrize("value", ["kernel", "", True, None, ["kernel_check"]])
def test_another_value_is_refused_at_the_key(tools, value):
    assert answers(document(16, accept=value)) == ("CAD_SCHEMA", "/commands/0/accept")


def test_a_version_15_document_does_not_know_the_key(tools):
    code, path = answers(document(15, accept="kernel_check"))
    assert code == "CAD_SCHEMA" and path.startswith("/commands/0")
