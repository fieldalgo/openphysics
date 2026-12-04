# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``PhysicsKind.geometry_3d`` may be a callable that the reader asks per document.

The reader compiles a ``3d`` component to the flat box form unless the document's kind meshes ``3d``
components itself. A kind says so with a bool, or with a callable that receives the document tree being
read: the callable's answer decides, and an error it raises is not turned into False.
"""

import copy
import dataclasses

import pytest

from simcase import Document, examples, registry
from simcase.geometry_document import from_flat
from simcase.resolve import resolve_tree


def _v1_cavity():
    doc = copy.deepcopy(examples.EXAMPLES["cavity_box"])
    doc["geometry"] = from_flat(doc["geometry"])
    return doc


def _with(monkeypatch, flag):
    kind = registry.kind_of_type("em.cavity3d")
    monkeypatch.setitem(registry._KINDS, kind.name, dataclasses.replace(kind, geometry_3d=flag))


def test_a_callable_receives_the_tree_being_read_and_decides(monkeypatch):
    seen = []

    def reads(tree):
        seen.append(copy.deepcopy(tree))
        return False

    _with(monkeypatch, reads)
    data = _v1_cavity()
    doc = Document.from_dict(copy.deepcopy(data))
    assert seen and all(tree["geometry"] == data["geometry"] and tree["physics"] == data["physics"] for tree in seen)
    assert doc.geometry_flat is not None                       # False: compiled to the flat form, as today

    _with(monkeypatch, lambda tree: True)
    assert resolve_tree(copy.deepcopy(data)).geometry_flat is None     # True: the 3d component is kept


def test_an_error_raised_by_the_callable_is_not_swallowed(monkeypatch):
    def broken(tree):
        raise RuntimeError("a broken geometry_3d predicate")

    _with(monkeypatch, broken)
    with pytest.raises(RuntimeError, match="a broken geometry_3d predicate"):
        Document.from_dict(_v1_cavity())


def test_a_kind_without_the_attribute_reads_as_false():
    from simcase.resolve import _reads_3d

    class Bare:
        pass

    assert _reads_3d(Bare(), {}) is False
    assert _reads_3d(registry.kind_of_type("em.cavity3d"), {}) is False         # no 3d component in the tree
    assert Document.from_dict(_v1_cavity()).geometry_flat is not None          # subdivision_count: compiled
