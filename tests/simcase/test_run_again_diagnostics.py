# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A document that is run again holds the diagnostics of a fresh run: no note of the earlier run stays or doubles.

Every example document of every physics kind goes through ``simcase.run`` with its kind's runner replaced by one that
appends a note as the runners do, on the document itself or on a copy (``result.doc``). Some kinds run for real, first with
data that give a warning and then with data that do not.
"""
import copy
import json
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import pytest

import simcase
from physmat.units import Diagnostic
from simcase import Document, runner
from simcase.diagnostics import DiagnosticList
from simcase.registry import kind_of

EXAMPLES = sorted((Path(__file__).resolve().parents[2] / "examples" / "simcase").glob("*.json"))


def one_per_type():
    found = {}
    for path in EXAMPLES:
        data = json.loads(path.read_text(encoding="utf-8"))
        if data.get("openphysics") != "0.3" or not isinstance(data.get("physics"), dict):
            continue
        types = tuple(sorted(str(p.get("type")) for p in data["physics"].values()))
        found.setdefault(types, path)
    return found


KINDS = one_per_type()


def listed(doc):
    return [(d.code, d.path, d.message, d.acknowledged) for d in doc.diagnostics]


@pytest.mark.parametrize("on_a_copy", [False, True])
@pytest.mark.parametrize("types", KINDS, ids=lambda t: "+".join(t))
def test_a_note_of_the_run_before_goes_in_every_kind(types, on_a_copy, monkeypatch):
    doc = Document.load(KINDS[types])
    note = [Diagnostic("W-ENERGY-BALANCE", "mesh.element_size", "coarse")]

    def solve(doc, verbose=True, **_):
        doc = doc.copy() if on_a_copy else doc
        doc.diagnostics.extend(note)
        return SimpleNamespace(doc=doc, summary=dict)
    monkeypatch.setattr(runner, "kind_of", lambda data: replace(kind_of(data), run=solve))
    monkeypatch.setattr("simcase.derived.attach", lambda result, requests: None)
    first = simcase.run(doc, verbose=False).doc
    before = listed(first)
    assert ("W-ENERGY-BALANCE", "mesh.element_size", "coarse", None) in before
    again = simcase.run(first, verbose=False).doc
    assert listed(first) == before                                              # the earlier result keeps its own
    assert listed(again) == before                                       # once, not twice
    note.clear()
    silent = simcase.run(again, verbose=False).doc
    assert isinstance(silent.diagnostics, DiagnosticList)
    assert listed(silent) == listed(simcase.run(Document.load(KINDS[types]), verbose=False).doc)


def test_the_kinds_are_all_here():
    assert len(KINDS) >= 45


def hot(data):
    data["physics"]["convection"]["prescribed_temperature"]["left"] = "400 K"                      # far from Boussinesq


def open_end(data):
    del data["physics"]["flow"]["traction"]                                      # the outlet's zero traction is a default then


def thin(data):
    for material in data["materials"].values():
        for key in ("absorption_coefficient", "scattering_coefficient"):
            if key in material:
                material[key] = "1 1/m"


@pytest.mark.parametrize("name, size, edit, code", [
    ("buoyant_cavity", "10 mm", hot, "W-NON-BOUSSINESQ"),
    ("flow_channel_post", "1 mm", open_end, "I-DEFAULT-BOUNDARY"),
    ("participating_fibrous_insulation", "2 mm", thin, "W-RADIATION-THIN"),
])
def test_a_real_run_with_changed_data_lists_what_a_fresh_run_does(name, size, edit, code):
    plain = json.loads(next(p for p in EXAMPLES if p.stem == name).read_text(encoding="utf-8"))
    plain["mesh"]["element_size"] = size
    edited = copy.deepcopy(plain)
    edit(edited)
    doc = simcase.run(Document.from_dict(edited), verbose=False).doc
    assert code in [d.code for d in doc.diagnostics]
    doc.data.clear()
    doc.data.update(copy.deepcopy(plain))
    again, fresh = simcase.run(doc, verbose=False).doc, simcase.run(Document.from_dict(plain), verbose=False).doc
    assert listed(again) == listed(fresh) and code not in [d.code for d in again.diagnostics]
