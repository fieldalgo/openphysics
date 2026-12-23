# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A document edited after it was read is judged as edited (the faster writer of ``reader.dumps`` must not change
it): ``Document.data`` is a public, mutable tree, and ``validate`` and ``run`` see its present state.

(i) a nested value of ``doc.data`` edited after ``from_dict`` and before ``run``: the result and the diagnostics are
those of a freshly read edited document; (ii) ``doc.data`` edited from a progress callback during a run: the result
and the saved ``model.json`` are those of the document at entry; (iii) edited after ``validate()``, then
``validate()`` again: the new state is judged; (iv) one document run twice with an edit between."""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def portal():
    return json.loads((EXAMPLES / "frame_portal_lateral_load.json").read_text(encoding="utf-8"))


def digest(result):
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in result.arrays().items()}


def edited():
    d = portal()
    d["physics"]["frame"]["nodal_loads"][0]["force"][0] = "25 kN"
    return d


def test_i_an_edit_before_run_is_the_edited_document():
    doc = Document.from_dict(portal())
    doc.data["physics"]["frame"]["nodal_loads"][0]["force"][0] = "25 kN"
    fresh = Document.from_dict(edited())
    a, b = simcase.run(doc, verbose=False), simcase.run(fresh, verbose=False)
    assert digest(a) == digest(b)
    assert [(x.code, x.path, x.message) for x in doc.diagnostics] == [(x.code, x.path, x.message)
                                                                         for x in fresh.diagnostics]
    assert digest(a) != digest(simcase.run(Document.from_dict(portal()), verbose=False))
    assert doc.si == fresh.si                     # the public document now holds the edited values, as read fresh


def test_i_an_edit_that_breaks_the_document_is_refused_as_fresh():
    doc = Document.from_dict(portal())
    doc.data["physics"]["frame"]["nodal_loads"][0]["force"][0] = "25 m"
    bad = portal()
    bad["physics"]["frame"]["nodal_loads"][0]["force"][0] = "25 m"
    with pytest.raises(DocumentError) as late:
        simcase.run(doc, verbose=False)
    with pytest.raises(DocumentError) as fresh:
        Document.from_dict(bad)
    assert str(late.value) == str(fresh.value)


def test_ii_an_edit_during_a_run_does_not_reach_it(tmp_path, monkeypatch):
    """The frame kind sends no events, so the edit comes from inside the solve (the engine call), the latest point a
    caller's code can run during it."""
    import simcase.mechanics_frame as mf
    doc = Document.from_dict(portal())
    engine = mf._engine

    def editing(function):
        solve = engine(function)

        def inner(*args, **kwargs):
            doc.data["physics"]["frame"]["nodal_loads"][0]["force"][0] = "99 kN"
            return solve(*args, **kwargs)
        return inner
    monkeypatch.setattr(mf, "_engine", editing)
    result = simcase.run(doc, verbose=False)
    monkeypatch.setattr(mf, "_engine", engine)
    at_entry = simcase.run(Document.from_dict(portal()), verbose=False)
    assert digest(result) == digest(at_entry)
    out = result.save(tmp_path / "run")
    assert json.loads((Path(out) / "model.json").read_text(encoding="utf-8")) == portal()


def test_iii_an_edit_after_validate_is_judged_by_the_next_validate():
    doc = Document.from_dict(portal())
    doc.validate()
    doc.data["geometry"]["frame"]["members"]["top"]["section"] = "nothing"
    with pytest.raises(DocumentError, match="'nothing' is not a section of this frame"):
        doc.validate()


def test_iv_one_document_run_twice_with_an_edit_between():
    doc = Document.from_dict(portal())
    first = simcase.run(doc, verbose=False)
    doc.data["physics"]["frame"]["nodal_loads"][0]["force"][0] = "25 kN"
    second = simcase.run(doc, verbose=False)
    assert doc.si == Document.from_dict(edited()).si
    assert digest(first) == digest(simcase.run(Document.from_dict(portal()), verbose=False))
    assert digest(second) == digest(simcase.run(Document.from_dict(edited()), verbose=False))
    assert digest(first) != digest(second)


def test_a_copy_of_the_tree_keeps_its_own_state():
    doc = Document.from_dict(portal())
    data = copy.deepcopy(doc.data)
    doc.validate()
    assert doc.data == data
