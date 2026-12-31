# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD worker and Studio's reader read the keys of a STEP assembly read as an assembly document alike
(cad_document_v16.md section 4.2): an assembly's own ``files``, an import's ``unplaced`` and an instance's ``source``.

An assembly of version 16 may hold ``files`` of its own after ``next_id``. A part definition's import may name one of
them, and its file text then counts once over the document. An import with an ``occurrence`` may carry
``"unplaced": true``. An instance may carry ``"source": {"file", "occurrence"}`` before its placement. All three are
read back as written. The readers refuse:
- ``CAD_SCHEMA`` at ``/commands/<i>/unplaced`` under the part definition, for a value other than ``true`` or the key
  on an import with an empty occurrence;
- ``CAD_SCHEMA`` at ``/parts/<k>/files/<j>/id``, for a part definition's file with the ID of an assembly file;
- ``CAD_SCHEMA`` at ``/instances/<i>/source``, for a source that is not a file and 1 to 32 integers from 0;
- ``CAD_ID_UNKNOWN`` at ``/instances/<i>/source/file``, for a file the assembly does not have;
- in a version 15 document, each key as unknown (``CAD_SCHEMA`` at its path).

An assembly file named by two part definitions counts once in the 10 MiB of file text.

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


@pytest.fixture(scope="module")
def tools():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    if not shutil.which("node"):
        pytest.skip("Node.js runs Studio's reader")


def file_entry(file_id, text=TEXT):
    data = text.encode("utf-8")
    return {"id": file_id, "name": "assembly_pair.step", "sha256": hashlib.sha256(data).hexdigest(),
            "bytes": len(data), "text": text}


def assembly(version=16):
    """Two instances of one part definition that reads the box of assembly_pair.step once, unplaced, from the
    assembly's own file; keys in the writers' order."""
    imp = {"op": "import", "id": "import2", "file": "file9", "body": "body3", "item": 168, "occurrence": [0, 0],
           "unplaced": True}
    return {"format": "openphysics-cad", "version": version, "kind": "assembly", "name": "Pair", "unit": "mm",
            "next_id": 20, "files": [file_entry("file9")],
            "parts": [{"id": "partdef1", "name": "box", "next_id": 4, "files": [], "workplanes": [],
                       "commands": [imp]}],
            "instances": [{"id": "inst5", "name": "left", "part": "partdef1",
                           "source": {"file": "file9", "occurrence": [0, 0]}},
                          {"id": "inst6", "name": "right", "part": "partdef1",
                           "source": {"file": "file9", "occurrence": [0, 1]},
                           "placement": {"translation": [-40, 50, 10], "rotation": {"axis": [0, 0, 1], "angle": 90}}}],
            "constraints": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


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


def test_the_three_keys_are_read_back_as_written(tools):
    doc = assembly()
    read = answers(doc)
    assert ordered(read) == ordered(as_read(doc))


def test_unplaced_is_written_last_after_name_and_appearance(tools):
    """Both readers take an import with every optional key in the writers' order: surfaces, accept, name,
    appearance, then unplaced (section 4.2.3), and give it back in that order."""
    doc = assembly()
    imp = doc["parts"][0]["commands"][0]
    del imp["unplaced"]
    imp.update(surfaces="analytic", accept="kernel_check", name="box", appearance={"color": [0.5, 0.25, 1.0]},
               unplaced=True)
    read = answers(doc)
    assert list(read["parts"][0]["commands"][0]) == ["op", "id", "file", "body", "item", "occurrence", "surfaces",
                                                      "accept", "name", "appearance", "unplaced"]
    # given before name and appearance, the worker writes it last
    moved = copy.deepcopy(doc)
    m = moved["parts"][0]["commands"][0]
    moved["parts"][0]["commands"][0] = {k: m[k] for k in ["op", "id", "file", "body", "item", "occurrence", "unplaced",
                                                          "surfaces", "accept", "name", "appearance"]}
    out = cad_replay.upgrade(moved)
    assert out["ok"], out
    assert list(out["document"]["parts"][0]["commands"][0])[-1] == "unplaced"


def test_the_writers_put_an_assembly_s_files_after_next_id(tools):
    doc = assembly()
    # given out of place, the worker writes the key after next_id
    moved = {k: v for k, v in doc.items() if k != "files"}
    moved["files"] = doc["files"]
    read = cad_replay.upgrade(moved)
    assert read["ok"], read
    assert list(read["document"]) == list(doc)


@pytest.mark.parametrize("value,occurrence", [(False, [0, 0]), ("true", [0, 0]), (1, [0, 0]), (True, [])],
                         ids=["false", "a string", "a number", "no occurrence"])
def test_an_unplaced_that_is_not_true_on_an_occurrence_is_refused(tools, value, occurrence):
    doc = assembly()
    imp = doc["parts"][0]["commands"][0]
    imp["unplaced"], imp["occurrence"] = value, occurrence
    assert answers(doc) == ("CAD_SCHEMA", "/parts/0/commands/0/unplaced")


def test_an_unplaced_import_in_a_part_document_is_read(tools):
    part = {"format": "openphysics-cad", "version": 16, "name": "box", "unit": "mm", "next_id": 4,
            "files": [file_entry("file1")], "workplanes": [],
            "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": 168,
                          "occurrence": [0, 1], "unplaced": True}],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
    read = answers(part)
    assert read["commands"][0]["unplaced"] is True


def test_a_part_file_with_the_id_of_an_assembly_file_is_refused(tools):
    doc = assembly()
    doc["parts"][0]["files"] = [file_entry("file9")]
    assert answers(doc) == ("CAD_SCHEMA", "/parts/0/files/0/id")


def test_an_import_naming_no_file_of_its_part_or_the_assembly_is_refused(tools):
    doc = assembly()
    doc["parts"][0]["commands"][0]["file"] = "file8"
    assert answers(doc) == ("CAD_ID_UNKNOWN", "/parts/0/commands/0/file")


def test_an_assembly_file_shares_the_assembly_s_ids(tools):
    doc = assembly()
    doc["instances"][1]["id"] = "file9"
    doc["instances"][1]["source"] = {"file": "file9", "occurrence": [0, 1]}
    code, path = answers(doc)
    assert code == "CAD_ID_DUPLICATE"


@pytest.mark.parametrize("source", [
    {"file": "file9", "occurrence": []},
    {"file": "file9", "occurrence": list(range(33))},
    {"file": "file9", "occurrence": [-1]},
    {"file": "file9", "occurrence": [1.5]},
    {"file": "file9"},
    {"file": "file9", "occurrence": [0], "item": 168},
    {"file": 9, "occurrence": [0]},
    "file9",
], ids=["empty", "33 deep", "negative", "fraction", "no occurrence", "an extra key", "a numeric file", "a string"])
def test_a_source_that_is_not_a_file_and_an_occurrence_is_refused(tools, source):
    doc = assembly()
    doc["instances"][0]["source"] = source
    assert answers(doc) == ("CAD_SCHEMA", "/instances/0/source")


def test_a_source_naming_a_file_the_assembly_lacks_is_refused(tools):
    doc = assembly()
    doc["instances"][0]["source"] = {"file": "file8", "occurrence": [0, 0]}
    assert answers(doc) == ("CAD_ID_UNKNOWN", "/instances/0/source/file")


@pytest.mark.parametrize("key", ["files", "unplaced", "source"])
def test_each_key_is_unknown_in_version_15(tools, key):
    doc = assembly(version=15)
    path = {"files": "/files", "unplaced": "/parts/0/commands/0/unplaced", "source": "/instances/0/source"}[key]
    # the other two keys left out, so that the refusal is this key's
    if key != "files":
        doc["parts"][0]["files"] = doc.pop("files")
    if key != "unplaced":
        del doc["parts"][0]["commands"][0]["unplaced"]
    if key != "source":
        for x in doc["instances"]:
            del x["source"]
    assert answers(doc) == ("CAD_SCHEMA", path)


def test_the_10_mib_counts_each_file_once_over_the_assembly(tools):
    # two part definitions each holding 6 MiB of their own: 12 MiB in all, refused at /files
    big = TEXT + "/* " + "x" * (6 * 1024 * 1024) + " */\n"
    doc = assembly()
    del doc["files"]
    second = copy.deepcopy(doc["parts"][0])
    second["id"] = "partdef7"
    doc["parts"][0]["files"] = [file_entry("file1", big)]
    second["files"] = [file_entry("file1", big)]
    doc["parts"][0]["commands"][0]["file"] = second["commands"][0]["file"] = "file1"
    doc["parts"].append(second)
    for x in doc["instances"]:
        del x["source"]
    code, path = answers(doc)
    assert (code, path) == ("CAD_IMPORT", "/files")
    # the same text held once, in the assembly's files, is within the limit
    doc = assembly()
    doc["files"] = [file_entry("file9", big)]
    second = copy.deepcopy(doc["parts"][0])
    second["id"] = "partdef7"
    doc["parts"].append(second)
    read = answers(doc)
    assert len(read["files"]) == 1
