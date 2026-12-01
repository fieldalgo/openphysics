# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D routes refuse a ``3d`` component of more than 256 pieces, before any geometric work.

Pieces are counted from the raw document: a box 1, each layer of a ``layers`` feature 1, an extrude
of an n-point polygon n - 2 and of a rect or trapezoid 2; cylinders and spheres are not counted.
Pre-registered (fixed before measuring): a component of exactly 256 pieces answers, one of 257 is
refused, for one polygon, many extrudes, boxes, and layers counted per layer; the refusal is coded
E-DOMAIN at ``geometry.components.<name>.features`` with the counts formatted from the constant;
check, display, section and selection answer it as they answer other refusals, and mesh/estimate,
mesh and run refuse it in their own forms, all before the document is evaluated. The tests gate on
counts only, never on time: the documents at the limit are overlapping copies, which answer fast.
"""
import math

import pytest

from simcase.studio import limits

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

import simcase.studio.mesh3d_jobs as mesh3d_jobs  # noqa: E402
import simcase.studio.model3d_api as model3d_api  # noqa: E402
from simcase.studio import app  # noqa: E402


@pytest.fixture(scope="module")
def client():
    return TestClient(app)


def doc3d(features, name="c"):
    return {"openphysics": "0.3", "materials": {"m": {}, "air": {}}, "mesh": {"element_size": "1 um"},
            "geometry": {"version": 1, "components": {name: {
                "dimension": "3d", "length_unit": "um",
                "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 100, "zmin": 0, "zmax": 5},
                "background": {"material": "air"}, "features": features}}}}


def box(i):
    return {"name": f"b{i}", "type": "box", "xmin": 10, "xmax": 60, "ymin": 10, "ymax": 60, "zmin": 1, "zmax": 3,
            "material": "m"}


def star(n):
    return [[round(50 + (30 if k % 2 else 45) * math.cos(2 * math.pi * k / n), 6),
             round(50 + (30 if k % 2 else 45) * math.sin(2 * math.pi * k / n), 6)] for k in range(n)]


def polygon(name, n):
    return {"name": name, "type": "extrude", "zmin": 1, "zmax": 3, "material": "m",
            "profile": {"type": "polygon", "points": star(n)}}


def layers(name, count):
    return {"name": name, "type": "layers", "z0": 0,
            "layers": [{"name": f"l{j}", "thickness": 0.1, "material": "m"} for j in range(count)]}


#: (features at exactly the limit, features one piece above it)
FAMILIES = {
    "one polygon": ([polygon("e", 258)], [polygon("e", 259)]),
    "many extrudes": ([polygon(f"e{i}", 18) for i in range(16)],
                      [polygon(f"e{i}", 18) for i in range(15)] + [polygon("e15", 19)]),
    "boxes": ([box(i) for i in range(256)], [box(i) for i in range(257)]),
    "layers per layer": ([layers(f"s{i}", 32) for i in range(8)], [layers(f"s{i}", 32) for i in range(8)] + [box(0)]),
}


def test_the_count():
    rect = {"type": "extrude", "profile": {"type": "rect", "x": 0, "y": 0, "w": 1, "h": 1}}
    trapezoid = {"type": "extrude", "profile": {"type": "trapezoid", "cx": 0, "y": 0, "w": 2, "h": 1, "w_top": 1}}
    comp = {"features": [box(0), layers("s", 3), rect, trapezoid, polygon("p", 7),
                         {"type": "cylinder"}, {"type": "sphere"}]}
    assert limits.component_pieces(comp) == 1 + 3 + 2 + 2 + 5
    assert limits.MAX_PIECES_PER_COMPONENT == 256
    for family, (at, above) in FAMILIES.items():
        assert limits.component_pieces({"features": at}) == 256, family
        assert limits.component_pieces({"features": above}) == 257, family


def test_the_words_and_path():
    found = limits.piece_count_refusal(doc3d([box(i) for i in range(300)]))
    assert found == ("geometry.components.c.features",
                     "component 'c': 300 pieces (boxes, slab layers, and extrude profile points minus 2 each); "
                     "Studio's 3D view takes at most 256 per component.")
    odd = limits.piece_count_refusal(doc3d([box(i) for i in range(257)], name='a "b"'))
    assert odd[0] == 'geometry.components["a \\"b\\""].features' and odd[1].startswith('component "a \\"b\\"": 257 pieces')
    # a 2d component and a tree of another shape are not counted
    flat = doc3d([box(i) for i in range(300)])
    flat["geometry"]["components"]["c"]["dimension"] = "2d"
    assert limits.piece_count_refusal(flat) is None
    assert limits.piece_count_refusal({"geometry": {"version": "1"}}) is None


def _no_geometry(monkeypatch):
    """Fail the test if a route reads or evaluates the document after the bound."""
    def boom(*a, **k):
        raise AssertionError("evaluated a document above the limit")
    monkeypatch.setattr(model3d_api, "parse_geometry", boom)
    monkeypatch.setattr(mesh3d_jobs, "estimate_mesh3d", boom)


@pytest.mark.parametrize("family", list(FAMILIES))
def test_one_piece_above_the_limit_is_refused_by_every_route(client, family, monkeypatch):
    _no_geometry(monkeypatch)
    doc = doc3d(FAMILIES[family][1])
    words = ("component 'c': 257 pieces (boxes, slab layers, and extrude profile points minus 2 each); "
             "Studio's 3D view takes at most 256 per component.")
    coded = {"ok": False, "refused": words, "code": "E-DOMAIN", "path": "geometry.components.c.features",
             "feature_index": None}
    assert client.post("/api/model3d/check", json={"doc": doc, "component": "c"}).json() == coded
    assert client.post("/api/model3d/display", json={"doc": doc}).json() == {"ok": False, "refused": words}
    assert client.post("/api/model3d/section", json={"doc": doc, "axis": "z", "at": 2}).json() == {
        "ok": False, "refused": words}
    assert client.post("/api/model3d/selection", json={"doc": doc, "component": "c", "face": 0, "name": "s"}).json() \
        == coded
    assert client.post("/api/model3d/mesh/estimate", json={"doc": doc}).json() == {
        "ok": False, "refused": words, "code": "E-DOMAIN"}
    mesh = client.post("/api/model3d/mesh", json={"doc": doc})
    assert mesh.status_code == 400 and mesh.json()["detail"] == words and mesh.json()["code"] == "E-DOMAIN"
    run_doc = dict(doc, physics={"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}})
    run = client.post("/api/model3d/run", json={"doc": run_doc})
    assert run.status_code == 400 and run.json()["detail"] == words and run.json()["code"] == "E-DOMAIN"


@pytest.mark.parametrize("family", list(FAMILIES))
def test_exactly_the_limit_answers(client, family):
    doc = doc3d(FAMILIES[family][0])
    route = "/api/model3d/display" if family == "one polygon" else "/api/model3d/check"
    view = client.post(route, json={"doc": doc, "component": "c"}).json()
    assert view["ok"] is True, view.get("refused")


@pytest.mark.parametrize("version", [1.0, True], ids=["1.0", "true"])
def test_a_version_the_parser_takes_as_1_is_bounded_too(client, version, monkeypatch):
    # the parser takes a block whose version equals 1 (geometry.version != 1 refuses), so 1.0 and true are
    # version 1 to it; the bound counts whenever the parser would read the block
    doc = doc3d([box(i) for i in range(300)])
    doc["geometry"]["version"] = version
    assert limits.piece_count_refusal(doc)[0] == "geometry.components.c.features"
    _no_geometry(monkeypatch)
    words = ("component 'c': 300 pieces (boxes, slab layers, and extrude profile points minus 2 each); "
             "Studio's 3D view takes at most 256 per component.")
    coded = {"ok": False, "refused": words, "code": "E-DOMAIN", "path": "geometry.components.c.features",
             "feature_index": None}
    assert client.post("/api/model3d/check", json={"doc": doc, "component": "c"}).json() == coded
    assert client.post("/api/model3d/display", json={"doc": doc}).json() == {"ok": False, "refused": words}
    assert client.post("/api/model3d/section", json={"doc": doc, "axis": "z", "at": 2}).json() == {
        "ok": False, "refused": words}
    assert client.post("/api/model3d/selection", json={"doc": doc, "component": "c", "face": 0, "name": "s"}).json() \
        == coded
    assert client.post("/api/model3d/mesh/estimate", json={"doc": doc}).json() == {
        "ok": False, "refused": words, "code": "E-DOMAIN"}
    mesh = client.post("/api/model3d/mesh", json={"doc": doc})
    assert mesh.status_code == 400 and mesh.json()["detail"] == words and mesh.json()["code"] == "E-DOMAIN"
    run_doc = dict(doc, physics={"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}})
    run = client.post("/api/model3d/run", json={"doc": run_doc})
    assert run.status_code == 400 and run.json()["detail"] == words and run.json()["code"] == "E-DOMAIN"


def test_the_bound_reads_the_version_as_the_parser_does():
    from simcase.geometry_document import GeometryError, parse
    for version, read in ((1, True), (1.0, True), (True, True), ("1", False), (2, False), (None, False)):
        doc = doc3d([box(0)])
        doc["geometry"]["version"] = version
        try:
            parse(doc)
            taken = True
        except GeometryError as exc:
            taken = exc.path != "geometry.version"
        assert taken is read, version
        big = doc3d([box(i) for i in range(257)])
        big["geometry"]["version"] = version
        assert (limits.piece_count_refusal(big) is not None) is read, version
