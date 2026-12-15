# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The views of one multiphysics document share the region complex of the geometry block they read.

Each view of a multiphysics document is resolved and validated on its own, from the same geometry
block. A view that evaluated the region complex kept it to itself, so every view whose kind reads the
complex evaluated the block again. The views now share one cache (``Resolution.geometry_complexes``,
geometry block as canonical JSON -> evaluated complex):

(a) one multiphysics document evaluates its geometry block once, whichever views read it;
(b) a different geometry block gets its own complex, and a region hand-off whose model is not its
    document's does not use the cache;
(c) outside a multiphysics document there is no cache (each document keeps its own complex, as before);
(d) a shared complex is the same object in every view, as ``Document.copy()`` and the views'
    micrometre frames already share it: what a view's meshing sets on it (``to_domain``'s hand-off) is
    set again by the next ``to_domain`` before it is read, so a view never reads another view's.
"""
import copy

from simcase import Document, geometry_engine, resolve

from multiphysics_fixtures import heated_slab


def counting(monkeypatch):
    calls = []
    real = geometry_engine.evaluate_component
    monkeypatch.setattr(geometry_engine, "evaluate_component",
                        lambda comp, *a, **k: calls.append(comp.name) or real(comp, *a, **k))
    return calls


def test_the_views_share_one_evaluation(monkeypatch):
    calls = counting(monkeypatch)
    doc = Document.from_dict(heated_slab())          # reading validates every view
    complexes = [view.complex() for view in doc.views.values()]
    assert len(complexes) == 2 and complexes[0] is complexes[1]
    assert len(calls) == 1


def test_a_different_geometry_block_gets_its_own_complex(monkeypatch):
    tree = heated_slab()
    shared = {}
    first = resolve.resolve_tree(copy.deepcopy(tree), geometry_complexes=shared).document()
    other_tree = copy.deepcopy(tree)
    comp = next(iter(other_tree["geometry"]["components"].values()))
    comp["domain"]["xmax"] = comp["domain"]["xmax"] * 2
    second = resolve.resolve_tree(other_tree, geometry_complexes=shared).document()
    calls = counting(monkeypatch)
    assert first.complex() is not second.complex()
    assert len(calls) == 2 and len(shared) == 2


def test_a_handoff_with_another_model_does_not_use_the_cache():
    tree = heated_slab()
    shared = {}
    doc = resolve.resolve_tree(copy.deepcopy(tree), geometry_complexes=shared).document()
    doc.complex()
    from simcase.thermal_regions import RegionHandOff
    h = RegionHandOff({"name": "h", "geometry": doc.data["geometry"]})
    h.source = doc
    h.geometry_model = copy.deepcopy(doc.geometry_model)        # equal, but not the document's model
    assert h._shared_complexes() == (None, None)
    assert h.complex() is not doc.complex()


def test_there_is_no_cache_outside_a_multiphysics_document():
    single = next(iter(Document.from_dict(heated_slab()).views.values())).data
    doc = Document.from_dict(copy.deepcopy(single))
    assert doc._resolution.geometry_complexes is None
    assert doc._shared_complexes() == (None, None)
    again = Document.from_dict(copy.deepcopy(single))
    assert doc.complex() is not again.complex()
