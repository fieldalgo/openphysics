# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An assembly's limits leave its part definitions' file texts out as a part document's leave its own
(cad_document_v7.md sections 3 and 10, cad_document_v13.md section 1).

The 128 KiB a document may hold is counted without the ``text`` of any file entry: in an assembly, those of every
part definition. The 10 MiB of file text holds for the whole document: every part definition's files together. The
server's time limit of a request grows by 3 s per MiB of all of them.

Before this, every reader stripped only a document's top-level ``files``, which an assembly does not have. So an
assembly whose part definition imported a STEP file of more than about 128 KiB was refused ``CAD_SIZE``: Studio's
reader, the worker's reader and the server all refused it. Its time limit also counted no file text.

Each document is read by the worker's ``--upgrade`` and by Studio's reader (drivers/cad_document_driver.cjs), which
must give the same answer. The tests need the CAD worker and Node.js; without them they are skipped, not passed.
"""
import copy
import hashlib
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
TEXT = (HERE / "data" / "cad_step" / "assembly_pair.step").read_text(encoding="utf-8")
MIB = 1024 * 1024


@pytest.fixture(scope="module")
def tools():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    if not shutil.which("node"):
        pytest.skip("Node.js runs Studio's reader")


def padded(size):
    """The STEP text of assembly_pair.step with a comment making it ``size`` more bytes long."""
    return TEXT + "/* " + "x" * size + " */\n"


def file_entry(text):
    data = text.encode("utf-8")
    return {"id": "file1", "name": "assembly_pair.step", "sha256": hashlib.sha256(data).hexdigest(),
            "bytes": len(data), "text": text}


def part(part_id, text):
    return {"id": part_id, "name": "box", "next_id": 4, "files": [file_entry(text)], "workplanes": [],
            "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": 168,
                          "occurrence": [0, 0]}]}


def assembly(*texts, version=16):
    """One instance of each of the part definitions, each reading the box of assembly_pair.step from its own file."""
    parts = [part(f"partdef{4 * k + 1}", text) for k, text in enumerate(texts)]
    return {"format": "openphysics-cad", "version": version, "kind": "assembly", "name": "Pair", "unit": "mm",
            "next_id": 100, "parts": parts,
            "instances": [{"id": f"inst{60 + k}", "part": p["id"]} for k, p in enumerate(parts)],
            "constraints": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


def ordered(value):
    if isinstance(value, dict):
        return [(k, ordered(v)) for k, v in value.items()]
    if isinstance(value, list):
        return [ordered(v) for v in value]
    return value


def answers(doc):
    """The worker's and Studio's answer: the document read, or (code, path)."""
    worker = cad_replay.upgrade(doc)
    job = subprocess.run(["node", str(DRIVER), "read"], input=json.dumps(doc), capture_output=True, text=True,
                         timeout=120, cwd=HERE.parents[1], env=NODE_ENV)
    assert job.returncode == 0, job.stderr
    mine = json.loads(job.stdout)
    if worker["ok"]:
        assert "error" not in mine, mine
        assert ordered(worker["document"]) == ordered(mine)
        return worker["document"]
    assert "error" in mine, (worker, mine)
    # a refusal of the whole document has no path: the server leaves the key out, Studio gives ""
    assert (worker["code"], worker.get("path")) == (mine["error"]["code"], mine["error"]["path"] or None)
    return worker["code"], worker.get("path")


@pytest.mark.parametrize("version", [13, 16])
def test_a_part_definition_s_file_of_200_kib_is_not_counted_in_the_128_kib(tools, version):
    doc = assembly(padded(200 * 1024), version=version)
    read = answers(doc)
    assert read["parts"][0]["files"][0]["bytes"] == len(padded(200 * 1024).encode("utf-8"))


def test_the_document_without_any_text_still_holds_at_most_128_kib(tools):
    doc = assembly(TEXT)
    doc["parts"][0]["name"] = "box"
    doc["name"] = "x" * 200
    # a document too large without its texts: 1200 materials of 80-character names
    doc["materials"] = [{"id": f"mat{200 + k}", "name": "y" * 80, "thermal_conductivity": 1.0} for k in range(1200)]
    assert answers(doc) == ("CAD_SIZE", None)


def test_10_mib_holds_for_all_part_definitions_together(tools):
    doc = assembly(padded(6 * MIB), padded(6 * MIB))
    assert answers(doc) == ("CAD_IMPORT", "/files")
    doc = assembly(padded(4 * MIB), padded(4 * MIB))
    read = answers(doc)
    assert len(read["parts"]) == 2


def test_the_time_limit_counts_every_part_definition_s_text():
    doc = assembly(padded(2 * MIB), padded(2 * MIB))
    text = sum(p["files"][0]["bytes"] for p in doc["parts"])
    assert cad_replay.time_limit(doc) == pytest.approx(cad_replay.request_limit(text))
    assert cad_replay.plc_time_limit(doc) == pytest.approx(cad_replay.PLC_TIME_BASE_S + 3 * text / MIB)
