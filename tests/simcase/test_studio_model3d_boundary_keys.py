# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D builder's check answers, for each ``prescribed_temperature`` key, the display faces the key
resolves to on the document's own route (``boundary_keys``), so the page never decides alone which
faces a written name covers.

- meshloom: ``Complex3D.select(key)`` on ``simcase.display_complex3d``. The run builds its complex with
  the same construction (``_evaluate`` of the same prisms; the flag that differs only refuses a lone
  layers feature, which takes the extrude route), and meshing does not split complex faces: the solver
  maps each mesh facet back to a complex face index (``face_of_facet``) and resolves the key on that
  complex. So the faces answered are the faces the run fixes; ``test_meshloom_display_is_the_run``
  asserts it on card 1 and on a document with a void neighbour.
- extrude: the route's tags only (z0, z1 and the footprint's sides left, right, bottom, top), mapped
  onto the display complex's domain tags by one server map; ``"on": "display"`` says the faces are the
  display's. ``test_extrude_sides_are_the_mesh_sides`` checks the map against meshine.extrude's mesh.
- builder: the display faces whose names include the key (a tag x0-z1 or a part name ``<id>.side``,
  ``.bottom``, ``.top``, ``.surface``; a bare id names its parts), ``"on": "display"``.
A key that names regions, or no face, answers ``refused``.
"""
import json
from pathlib import Path

import numpy as np
import pytest

import simcase

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase.studio import app  # noqa: E402

STATIC = Path(simcase.__file__).parent / "studio" / "static"


@pytest.fixture(scope="module")
def client():
    return TestClient(app)


def card(name="model3d-layer-stack-3d.json"):
    doc = json.loads((STATIC / name).read_text(encoding="utf-8"))
    if name == "model3d-layer-stack-3d.json":
        doc["mesh"].pop("controls", None)  # card 1 without its via mesh control: its geometry at this file's sizes
    return doc


def answer(client, doc):
    reply = client.post("/api/model3d/check", json={"doc": doc})
    assert reply.status_code == 200
    out = reply.json()
    assert out["ok"] is True, out
    return out


def keys_of(out):
    return {k["key"]: k for k in out["boundary_keys"]}


def with_keys(doc, keys):
    doc["physics"]["heat"]["prescribed_temperature"] = {k: "300 K" for k in keys}
    return doc


def lone_layers():
    doc = card()
    comp = doc["geometry"]["components"]["stack3d"]
    comp["features"] = [f for f in comp["features"] if f["type"] == "layers"]
    doc["physics"]["heat"].pop("heat_source_density", None)
    return doc


def void_via():
    doc = card()
    comp = doc["geometry"]["components"]["stack3d"]
    next(f for f in comp["features"] if f["name"] == "via")["material"] = None
    doc["physics"]["heat"]["heat_source_density"] = {"Si (top)": "1e12 W/m^3"}
    return doc


def test_meshloom_keys_in_document_order(client):
    doc = card()
    doc["geometry"]["components"]["stack3d"]["selections"] = {
        "lid": {"boundary": "stack.top.top"}, "two": {"boundary": {"any": ["z0", "stack.sub.domain.x0"]}}}
    out = answer(client, with_keys(doc, ["z0", "stack.top.top", "x0", "lid", "two"]))
    by = keys_of(out)
    assert [k["key"] for k in out["boundary_keys"]] == ["z0", "stack.top.top", "x0", "lid", "two"]
    faces = {f["id"]: f for f in out["display"]["faces"]}
    assert by["z0"]["faces"] == [f for f in faces if faces[f]["tag"] == "z0"] == [0]
    assert by["stack.top.top"]["faces"] == [5]
    assert by["x0"]["faces"] == sorted(f for f in faces if faces[f]["tag"] == "x0")
    sel = {s["name"]: s["entries"] for s in out["selections"]}
    assert by["lid"]["faces"] == sel["lid"] == [5]
    assert by["two"]["faces"] == sel["two"] == [0, 6]
    assert all("refused" not in k and "on" not in k for k in out["boundary_keys"])


def test_refusals(client):
    out = answer(client, with_keys(card(), ["z0", "Si", "nothing.here"]))
    by = keys_of(out)
    assert by["Si"]["faces"] == [] and by["Si"]["refused"] == "Si names regions, not faces"
    assert by["nothing.here"]["faces"] == [] and by["nothing.here"]["refused"]


@pytest.mark.parametrize("make", [card, void_via], ids=["card1", "void-via"])
def test_meshloom_display_is_the_run(client, make):
    doc = make()
    keys = ["z0", "z1", "x0", "stack.top.top", "stack.sub.domain.x0", "via.z1"]
    out = answer(client, with_keys(doc, keys))
    built = simcase.build_thermal3d_mesh(doc)
    cx = built.complex
    display = simcase.display_complex3d(simcase.parse_geometry(doc), "stack3d")
    assert len(cx.faces) == len(display.faces) == len(out["display"]["faces"])
    assert [sorted(f.provenance) for f in cx.faces] == [sorted(f.provenance) for f in display.faces]
    by = keys_of(out)
    for key in keys:
        kind, run_faces = cx.select(key)
        assert kind == "boundary"
        assert by[key]["faces"] == sorted(run_faces), key
        # the mesh facets the run fixes are exactly those of these complex faces
        facets = {fi for fi, f in enumerate(built.face_of_facet) if f in run_faces}
        assert facets and {built.face_of_facet[fi] for fi in facets} == set(by[key]["faces"])


def test_extrude_sides_are_the_mesh_sides(client):
    doc = lone_layers()
    out = answer(client, with_keys(doc, ["z0", "left", "right", "bottom", "top", "z1", "x0"]))
    assert out["mesh"]["estimate"]["route"] == "extrude"
    by = keys_of(out)
    faces = {f["id"]: f for f in out["display"]["faces"]}
    side = {"left": "x0", "right": "x1", "bottom": "y0", "top": "y1", "z0": "z0", "z1": "z1"}
    for key, tag in side.items():
        assert by[key]["faces"] == sorted(f for f in faces if faces[f]["tag"] == tag) and by[key]["on"] == "display", key
    assert by["x0"]["faces"] == [] and "no tag of that name on the extrude route" in by["x0"]["refused"]
    # the map against meshine.extrude's own mesh: each side's tagged nodes lie on that domain plane
    mesh = simcase.build_thermal3d_mesh(doc)
    nodes = np.asarray(mesh.nodes)
    lo, hi = nodes.min(axis=0), nodes.max(axis=0)
    plane = {"left": (0, lo[0]), "right": (0, hi[0]), "bottom": (1, lo[1]), "top": (1, hi[1]), "z0": (2, lo[2]), "z1": (2, hi[2])}
    for key, (axis, at) in plane.items():
        tagged = np.asarray(mesh.boundary[key], dtype=int)
        assert len(tagged) and np.allclose(nodes[tagged, axis], at), key


def test_builder_part_names(client):
    doc = card("model3d-via-slab-3d.json")
    out = answer(client, with_keys(doc, ["z0", "z1", "x0", "via.top", "via"]))
    by = keys_of(out)
    faces = {f["id"]: f for f in out["display"]["faces"]}
    assert by["z0"]["faces"] == sorted(f for f in faces if "domain.z0" in faces[f]["names"]) == [4, 5]
    assert by["via.top"]["faces"] == [7]
    assert by["via"]["faces"] == sorted(f for f in faces if any(n.startswith("via.") for n in faces[f]["names"]))
    assert all(k["on"] == "display" for k in out["boundary_keys"])
    # named selections on a route that takes none answer no entries
    doc["geometry"]["components"]["c"]["selections"] = {"lid": {"boundary": "z1"}}
    sel = answer(client, doc)["selections"]
    assert sel == [{"name": "lid", "kind": "boundary", "entries": None, "refused": "the builder route takes no selections"}]
