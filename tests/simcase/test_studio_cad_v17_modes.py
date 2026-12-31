# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD worker and Studio's reader read a ``modes`` study alike (cad_document_v17.md sections 1 and 2).

Each reader case of cad_v17_modes.json is read by the worker's ``--upgrade`` and by Studio's reader
(drivers/cad_document_driver.cjs): a valid one comes back as written from both, keys in the writers' order; a refused
one gives the fixture's code and JSON pointer in both, and the same message. A version 16 document upgrades to version
17 by its version only, in Studio, the worker and the oracle, and its mesh key is the one it had. Each valid case is
also replayed, on the part and on an assembly: the worker builds its solids from a second, typed reading of the document,
which ``--upgrade`` does not reach. The Python side reads no study grammar: the worker validates. Editing is tested in studio_cad_v17_modes.cjs.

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
CASES = json.loads((HERE / "cad_v17_modes.json").read_text(encoding="utf-8"))
DRIVER = HERE / "drivers" / "cad_document_driver.cjs"
STATIC = Path(simcase.__file__).parent / "studio" / "static"
NODE_ENV = cad_worker.node_env(OPENPHYSICS_STUDIO_STATIC=str(STATIC))


def document(case):
    """A case's document: the fixture's base with the case's studies, and its version where given."""
    doc = copy.deepcopy(CASES["base"])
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
    assert CASES["base"]["version"] == cad_replay.DOCUMENT_VERSION == 17 and CASES["base"]["studies"] == []
    names = [c["name"] for c in CASES["reader"]]
    assert len(set(names)) == len(names)
    for case in CASES["reader"]:
        if case["expect"] is not None:
            assert list(case["expect"]) == ["code", "path"], case["name"]
            assert case["expect"]["code"] in ("CAD_SCHEMA", "CAD_RANGE"), case["name"]
    # every refusal of section 2 has a case: the count's four, the kind on version 16, the keys of other kinds
    paths = {c["expect"]["path"].rsplit("/", 1)[-1] for c in CASES["reader"] if c["expect"]}
    assert {"count", "kind", "element_shape", "acceleration_m_s2", "heat", "coupling", "reference_kelvin"} <= paths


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


VALID = [c for c in CASES["reader"] if c["expect"] is None]


@pytest.mark.parametrize("case", VALID, ids=lambda c: c["name"])
def test_a_valid_case_is_replayed_as_without_its_studies(tools, case):
    """Studies change no shape: the reply has the bodies, with their faces, of the same document without them."""
    doc = document(case)
    out, bare = cad_replay.replay(doc), cad_replay.replay({**doc, "studies": []})
    assert bare["ok"], bare
    assert out["ok"], out
    assert out["bodies"] == bare["bodies"]


@pytest.mark.parametrize("keys", [{}, {"element_order": 2, "bodies": ["inst2:body3"], "mesh": {"h_mm": 2.0}}],
                         ids=["count alone", "every key"])
def test_an_assembly_with_a_modes_study_is_replayed(tools, keys):
    doc = json.loads((HERE / "data" / "cad_assembly_pair.json").read_text(encoding="utf-8"))
    doc = dict(cad_replay.upgrade(doc)["document"], studies=[])
    study = dict(id="study91", name="Frequencies", kind="modes", count=6, **keys)
    out, bare = cad_replay.replay({**doc, "studies": [study]}), cad_replay.replay(doc)
    assert bare["ok"], bare
    assert out["ok"], out
    assert out["bodies"] == bare["bodies"]


def test_a_version_16_document_upgrades_by_its_version_only(tools):
    """Section 1: checked against the version 16 grammar first, then only `version` becomes 17, alike in Studio, the
    worker and the oracle; the input is unchanged, and a version 17 document upgrades to itself."""
    from cad_parametric_oracle import upgrade_v16
    v16 = document(dict(studies=[dict(id="study6", name="Load", kind="structural", element_order=2, mesh=dict(h_mm=2.0))],
                        version=16))
    before = json.dumps(v16)
    mine, worker = studio(v16), cad_replay.upgrade(v16)
    assert worker["ok"], worker
    assert ordered(worker["document"]) == ordered(mine) == ordered(upgrade_v16(v16)) == ordered({**v16, "version": 17})
    assert json.dumps(v16) == before, "the input is left unchanged"
    assert ordered(cad_replay.upgrade(mine)["document"]) == ordered(mine)
    # a version 16 file is checked by its own grammar: a modes study in it is refused at its kind
    bad = {**v16, "studies": [dict(id="study7", name="Frequencies", kind="modes", count=6)]}
    assert (cad_replay.upgrade(bad)["code"], cad_replay.upgrade(bad)["path"]) == ("CAD_SCHEMA", "/studies/0/kind")


def test_an_upgraded_document_keeps_its_mesh_key(tools):
    """Section 1: the mesh of a version 16 document and of its version 17 upgrade is one mesh, by one key."""
    from simcase.studio import cad_mesh
    v16 = document(dict(studies=[], version=16))
    keys = []
    for doc in (v16, {**v16, "version": 17}):
        solid = cad_replay.replay(doc, for_mesh=True, h_mm=4.0)
        assert solid["ok"], solid
        settings = dict(h_mm=4.0, quality=cad_mesh.DEFAULT_QUALITY, alpha=cad_mesh.DEFAULT_ALPHA) \
            if hasattr(cad_mesh, "DEFAULT_QUALITY") else dict(h_mm=4.0)
        keys.append(cad_mesh.mesh_key(dict(solid=solid, settings=settings, doc=doc))[0])
    assert keys[0] == keys[1]
