# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD worker reads a ``buckling`` study (cad_document_v17.md section 17.2).

Each reader case of cad_v17_buckling.json is read by the worker's ``--upgrade``: a valid one comes back as written, keys
in the writers' order; a refused one gives the fixture's code and JSON pointer. Each valid case is also replayed, on the
part and on an assembly: the worker builds its solids from a second, typed reading of the document, which ``--upgrade``
does not reach. The Python side reads no study grammar: the worker validates. Studio's reader is held to the same
fixture where it reads the kind.

These tests need the CAD worker; without it they are skipped, not passed.
"""
import copy
import json
from pathlib import Path

import pytest
import cad_worker

from simcase.studio import cad_replay

HERE = Path(__file__).parent
CASES = json.loads((HERE / "cad_v17_buckling.json").read_text(encoding="utf-8"))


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
def worker():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")


def test_the_fixture_is_well_formed():
    assert isinstance(CASES["about"], str) and CASES["about"]
    assert CASES["base"]["version"] == cad_replay.DOCUMENT_VERSION == 17 and CASES["base"]["studies"] == []
    names = [c["name"] for c in CASES["reader"]]
    assert len(set(names)) == len(names)
    for case in CASES["reader"]:
        if case["expect"] is not None:
            assert list(case["expect"]) == ["code", "path"], case["name"]
            assert case["expect"]["code"] in ("CAD_SCHEMA", "CAD_RANGE"), case["name"]
    # every refusal of section 17.2 has a case: the count's, the kind on version 16, the keys of other kinds
    paths = {c["expect"]["path"].split("/")[3] for c in CASES["reader"] if c["expect"]}
    assert {"count", "kind", "element_shape", "heat", "coupling", "reference_kelvin"} <= paths


@pytest.mark.parametrize("case", CASES["reader"], ids=lambda c: c["name"])
def test_the_worker_reads_the_case_as_the_fixture_says(worker, case):
    doc = document(case)
    out = cad_replay.upgrade(doc)
    if case["expect"] is None:
        assert out["ok"], out
        assert ordered(out["document"]) == ordered(doc)
        return
    assert out["ok"] is False, out
    assert (out["code"], out.get("path")) == (case["expect"]["code"], case["expect"]["path"]), out


VALID = [c for c in CASES["reader"] if c["expect"] is None]


@pytest.mark.parametrize("case", VALID, ids=lambda c: c["name"])
def test_a_valid_case_is_replayed_as_without_its_studies(worker, case):
    """Studies change no shape: the reply has the bodies, with their faces, of the same document without them."""
    doc = document(case)
    out, bare = cad_replay.replay(doc), cad_replay.replay({**doc, "studies": []})
    assert bare["ok"], bare
    assert out["ok"], out
    assert out["bodies"] == bare["bodies"]


@pytest.mark.parametrize("keys", [{}, {"element_order": 2, "bodies": ["inst2:body3"],
                                       "acceleration_m_s2": [0.0, 0.0, -9.80665], "mesh": {"h_mm": 2.0}}],
                         ids=["count alone", "every key"])
def test_an_assembly_with_a_buckling_study_is_replayed(worker, keys):
    doc = json.loads((HERE / "data" / "cad_assembly_pair.json").read_text(encoding="utf-8"))
    doc = dict(cad_replay.upgrade(doc)["document"], studies=[])
    study = dict(id="study91", name="Buckling", kind="buckling", count=4, **keys)
    out, bare = cad_replay.replay({**doc, "studies": [study]}), cad_replay.replay(doc)
    assert bare["ok"], bare
    assert out["ok"], out
    assert out["bodies"] == bare["bodies"]


def test_a_version_16_file_keeps_its_own_grammar(worker):
    """Section 17.2: the kind is unknown to a version 16 reader, so a version 16 file with it is refused at its kind."""
    v16 = document(dict(studies=[dict(id="study9", name="Buckling", kind="buckling", count=4)], version=16))
    out = cad_replay.upgrade(v16)
    assert (out["ok"], out["code"], out["path"]) == (False, "CAD_SCHEMA", "/studies/0/kind")
