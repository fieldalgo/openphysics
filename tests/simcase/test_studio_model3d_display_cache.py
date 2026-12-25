# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Studio's 3D display cache and the coarsened drawing (review of #487, finding 11, Studio side).

Every section request rebuilt the whole display (model3d_api.section_view called display_shapes3d or
display_complex3d again); 400 vias took 24 s per section. Studio now keeps the last 8 built displays, keyed
by the SHA-256 of the canonical document JSON (sorted keys, numbers as written), the component name and the
kind of display (the prism complex or the shapes), so a section request cuts the display the display request
built. Errors are not cached.

When the display lowers its circles to stay within its triangle budget (``Display3D.coarsened``, the slice 2
owner's D-11), the answer carries ``coarsened`` and the page's note says so in one sentence.

Gates (pre-registered 2026-11-29, before measuring):
- after one display request, a section request of the same document performs 0 display builds;
- the section answer is byte-identical to the uncached one on card 1, card 2 and two general documents;
- the cache key holds everything the display depends on: a document that differs in one value builds again;
- ``coarsened`` is 32 with the sentence for 400 vias (via_doc(20)) and None, without it, for 100 vias and
  for card 1 and card 2.
"""

import copy
import json
import sys
from pathlib import Path

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent))
from fastapi.testclient import TestClient  # noqa: E402

import simcase  # noqa: E402
from simcase.studio import app, mesh3d_jobs, model3d_api  # noqa: E402

STATIC = Path(simcase.__file__).parent / "studio" / "static"
CARD1 = json.loads((STATIC / "model3d-layer-stack-3d.json").read_text(encoding="utf-8"))
CARD2 = json.loads((STATIC / "model3d-via-slab-3d.json").read_text(encoding="utf-8"))
SENTENCE = ("Drawn with at most {n} sides per circle to stay within the 3D view's budget of 200,000 triangles; "
            "areas and volumes are the exact ones.")


def _general(n):
    import test_geometry_display3d_fixes as F
    return F.via_doc(n)


def _scope():
    import test_geometry_curved3d as T
    return T.s1.doc(T.SCOPE["several cylinders"], domain=(0, T.GRID[0], 0, T.GRID[1], 0, T.GRID[2]),
                    background="bg", size="0.25 mm")


DOCS = {"card 1": lambda: CARD1, "card 2": lambda: CARD2, "several cylinders": _scope, "100 vias": lambda: _general(10)}


@pytest.fixture()
def client():
    model3d_api.clear_display_cache()
    with TestClient(app) as c:
        yield c
    model3d_api.clear_display_cache()


def _component(doc):
    (name,) = [k for k, v in doc["geometry"]["components"].items() if v["dimension"] == "3d"]
    return name


def _counting(monkeypatch):
    calls = []
    for module, fn in ((mesh3d_jobs, "display_shapes3d"), (model3d_api, "display_complex3d")):
        real = getattr(module, fn)

        def counted(*a, _real=real, _fn=fn, **k):
            calls.append(_fn)
            return _real(*a, **k)
        monkeypatch.setattr(module, fn, counted)
    return calls


def _section(client, doc, axis="z", at=None):
    comp = doc["geometry"]["components"][_component(doc)]
    if at is None:
        lo, hi = comp["domain"]["zmin"], comp["domain"]["zmax"]
        at = (lo + hi) / 2 if isinstance(lo, (int, float)) and isinstance(hi, (int, float)) else lo + 1
    return client.post("/api/model3d/section", json={"doc": doc, "component": _component(doc), "axis": axis, "at": at})


@pytest.mark.parametrize("name", list(DOCS))
def test_a_section_after_a_display_builds_nothing(client, monkeypatch, name):
    doc = DOCS[name]()
    calls = _counting(monkeypatch)
    shown = client.post("/api/model3d/display", json={"doc": doc, "component": _component(doc)}).json()
    assert shown["ok"] is True, shown
    built = len(calls)
    assert built == 1, calls
    cut = _section(client, doc)
    assert cut.json()["ok"] is True, cut.json()
    assert len(calls) == built, f"the section built the display again: {calls}"


@pytest.mark.parametrize("name", list(DOCS))
def test_the_cached_section_is_byte_identical_to_the_uncached_one(client, name):
    doc = DOCS[name]()
    client.post("/api/model3d/display", json={"doc": doc, "component": _component(doc)})
    cached = _section(client, doc).content
    model3d_api.clear_display_cache()
    uncached = _section(client, doc).content
    assert cached == uncached


def test_a_document_that_differs_in_one_value_builds_again(client, monkeypatch):
    calls = _counting(monkeypatch)
    doc = _scope()
    other = copy.deepcopy(doc)
    other["geometry"]["components"]["c"]["features"][0]["r"] = 0.45
    for d in (doc, other, doc):
        assert client.post("/api/model3d/display", json={"doc": d, "component": "c"}).json()["ok"] is True
    assert len(calls) == 2, calls


def test_coarsened_drawings_say_so_in_one_sentence(client):
    big = _general(20)
    shown = client.post("/api/model3d/display", json={"doc": big, "component": _component(big)}).json()
    assert shown["coarsened"] == 32
    assert shown["display_note"].endswith(SENTENCE.format(n=32))
    for name in DOCS:
        doc = DOCS[name]()
        answer = client.post("/api/model3d/display", json={"doc": doc, "component": _component(doc)}).json()
        assert answer.get("coarsened") is None, name
        assert "sides per circle" not in (answer.get("display_note") or ""), name


# ----------------------------------------------------------------------------- an all-void component

ALL_VOID = {"openphysics": "0.3", "materials": {},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 3, "zmin": 0, "zmax": 2},
                "background": {"material": None},
                "features": [{"name": "blk", "type": "box", "xmin": 0.5, "xmax": 1.5, "ymin": 0.5, "ymax": 1.5,
                              "zmin": 0, "zmax": 1, "material": None},
                             {"name": "via", "type": "cylinder", "cx": 2.5, "cy": 1.5, "r": 0.5, "zmin": 0.5,
                              "zmax": 1.5, "material": None}]}}}}
VOID_WORDS = "component 'c' has nothing to mesh: every cell is void (material null)"


@pytest.mark.parametrize("endpoint", ["/api/model3d/display", "/api/model3d/check"])
def test_an_all_void_general_component_is_refused_in_the_engine_s_words(client, endpoint):
    """Studio's display and check answered HTTP 500 ("need at least one array to concatenate") for an
    all-void component with a general cylinder; they now pass on display_shapes3d's refusal (review D-14),
    which is build_mesh3d's code, path and words."""
    reply = client.post(endpoint, json={"doc": ALL_VOID, "component": "c"})
    assert reply.status_code == 200, reply.text
    answer = reply.json()
    assert answer["ok"] is False and answer["refused"] == VOID_WORDS, answer
    if endpoint.endswith("check"):
        assert (answer["code"], answer["path"]) == ("E-CONTRACT", "geometry.components.c")
