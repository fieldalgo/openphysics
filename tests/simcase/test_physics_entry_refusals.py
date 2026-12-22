# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A ``physics`` object without an entry, and an entry without a ``type``, are refused by name.

No kind claims such a document, so it went to the registry's fallback kind (``em.modes2d``). An
empty ``physics`` was refused there in the words of the one-physics rule ("this document declares
0 physics (); solving more than one ..."), or by that kind's reading of the geometry. An entry
without ``type`` had every key reported as unknown, or, with no key, was refused for whatever
``em.modes2d`` missed first in the rest of the document, or raised a bare ``KeyError`` from that
kind's validation. Neither ever read. Both are now refused before a kind is chosen: the empty
object as the absent one is, the entry at its ``type`` with the types this release reads.
"""
import copy
import json
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError, examples, registry

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
NEEDS_PHYSICS = ("E-KEY-MISSING", "physics", "the document needs physics")
TYPES = ", ".join(f'"{t}"' for t in sorted(registry.physics_types()))


def needs_type(entry: str):
    return ("E-KEY-MISSING", f"physics.{entry}.type",
            f"physics.{entry} needs type, one of the physics types this release reads: {TYPES}.")


def documents() -> dict:
    found = {name: copy.deepcopy(tree) for name, tree in examples.EXAMPLES.items()}
    found["card"] = json.loads(CARD.read_text(encoding="utf-8"))
    return found


def first_error(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    first = [d for d in caught.value.diagnostics if d.severity == "error"][0]
    return first.code, first.path, first.message


def errors(tree) -> list:
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    return [(d.code, d.path, d.message) for d in caught.value.diagnostics if d.severity == "error"]


def without_study(tree) -> dict:
    tree = copy.deepcopy(tree)
    tree.pop("study", None)
    return tree


@pytest.mark.parametrize("name", documents())
def test_an_empty_physics_object_is_refused_as_an_absent_one(name):
    for tree in (documents()[name], without_study(documents()[name])):
        absent = copy.deepcopy(tree)
        del absent["physics"]
        assert NEEDS_PHYSICS in errors(absent)                           # unchanged, among what else the walk finds
        tree["physics"] = {}
        assert errors(tree) == [NEEDS_PHYSICS]                           # nothing is read past it


@pytest.mark.parametrize("name", documents())
def test_an_entry_without_type_is_refused_at_its_type(name):
    for tree in (documents()[name], without_study(documents()[name])):
        entry = next(iter(tree["physics"]))
        bare = copy.deepcopy(tree)
        bare["physics"] = {"x": {}}                                       # no key at all
        assert first_error(bare) == needs_type("x")
        del tree["physics"][entry]["type"]                                # the kind's keys, without its type
        assert first_error(tree) == needs_type(entry)


@pytest.mark.parametrize("name", documents())
def test_a_second_entry_without_type_is_refused_at_its_type(name):
    tree = documents()[name]
    tree["physics"]["second"] = {}
    assert first_error(tree) == needs_type("second")


@pytest.mark.parametrize("name", documents())
@pytest.mark.parametrize("value, path", [(None, "physics"), ([], "physics"), ("x", "physics"), (3, "physics"),
                                         ({"a": 3}, "physics.a"), ({"a": None}, "physics.a")])
def test_a_physics_that_is_not_an_object_of_objects_is_refused_in_words(name, value, path):
    """A geometry form that only some types read is refused after this, not by a crash on the missing entry."""
    tree = documents()[name]
    tree["physics"] = value
    assert ("E-VALUE-FORM", path, "expected an object") in errors(tree)


def test_the_first_entry_at_fault_is_the_one_named():
    tree = documents()["soi_strip"]
    tree["physics"] = {"a": {"type": "no.such.type"}, "b": {}}
    code, path, message = first_error(tree)
    assert (code, path) == ("E-VALUE-FORM", "physics.a.type") and message.startswith('"no.such.type" is not one of')
    tree["physics"] = {"b": {}, "a": {"type": "no.such.type"}}
    assert first_error(tree) == needs_type("b")


def test_a_type_that_is_not_a_name_keeps_its_refusal():
    """Unchanged: a ``type`` that is present and is no type this release reads."""
    for value, shown in ((5, "5"), (None, "None"), (["em.modes2d"], "['em.modes2d']"), ("em.modes3d", '"em.modes3d"')):
        tree = documents()["soi_strip"]
        tree["physics"]["em1"]["type"] = value
        assert first_error(tree) == ("E-VALUE-FORM", "physics.em1.type",
                                     f"{shown} is not one of the physics types this release reads: {TYPES}.")


def test_every_example_still_reads():
    for name, tree in documents().items():
        assert Document.from_dict(tree).canonical_json(), name


def test_the_fallback_kind_is_still_the_registrys():
    """The registry is not changed: a document no kind claims is still the fallback kind's there."""
    assert registry.kind_of({"physics": {}}).name == registry.kind_of({"physics": {"x": {}}}).name == "em.modes2d"
    assert registry.kind_of(documents()["thermal_regions"]).name != "em.modes2d"


def test_studio_validate_answers_the_refusal():
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app
    client = TestClient(app, raise_server_exceptions=False)
    tree = without_study(documents()["soi_strip"])
    tree["physics"] = {"x": {}}
    reply = client.post("/api/validate", json={"doc": tree})
    assert reply.status_code == 200 and reply.json()["ok"] is False
    code, path, message = needs_type("x")
    assert [(d["code"], d["path"], d["message"]) for d in reply.json()["diagnostics"] if d["severity"] == "error"] == [
        (code, path, message)]
