# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A 3d component meshed through meshloom, when meshloom is not installed (it is no simcase dependency).

``build_mesh3d``, ``estimate_mesh3d`` and the 3D run kinds raised a bare ``ModuleNotFoundError`` on all three
meshloom routes (a builder shape, general cylinders and spheres, boxes); only the display refused by name.
They now refuse by name, as the display does: ``E-CONTRACT`` at the component.

Gates (registered 2026-12-07, before the fix), meshloom made unimportable in the process:
- G1: for a builder via (C4), a general void sphere and a box, ``build_mesh3d`` and ``run`` refuse with
  ``E-CONTRACT`` at ``geometry.components.c`` in the words below; ``estimate_mesh3d`` too on the builder and
  general routes (they sample with meshloom); on the box route it still counts (it samples nothing);
  Studio's check and view answer 200, never 500, and the check's mesh part carries the same refusal;
- G2: with meshloom installed nothing changes (the existing builder, general and box tests).
"""

import copy
import sys

import pytest

import simcase
from simcase import Document, DocumentError, run
from simcase.geometry_document import GeometryError
from simcase.geometry_engine3d import build_mesh3d

WORDS = ("component 'c': meshing it needs meshloom, which is not installed "
         "(build it from source: packages/meshloom of github.com/fieldalgo/openphysics)")
VIA = {"name": "f0", "type": "cylinder", "cx": 3, "cy": 3, "r": 0.5, "zmin": 0, "zmax": 5, "material": "cu"}
SPHERE = {"name": "f0", "type": "sphere", "cx": 3, "cy": 3, "cz": 2, "r": 0.5, "material": None}
BOX = {"name": "b", "type": "box", "xmin": 1, "xmax": 3, "ymin": 1, "ymax": 3, "zmin": 1, "zmax": 3, "material": "cu"}


def doc(feature):
    return {"openphysics": "0.3",
            "materials": {"air": {"thermal_conductivity": "0.03 W/(m K)"},
                          "cu": {"thermal_conductivity": "400 W/(m K)"}},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 5},
                "background": {"material": "air"}, "features": [copy.deepcopy(feature)]}}},
            "physics": {"heat": {"type": "thermal.steady3d",
                                 "prescribed_temperature": {"z0": "300 K", "z1": "301 K"}}},
            "mesh": {"element_size": "0.8 mm"}}


DOCS = {"builder via": (VIA, "builder", True), "general void sphere": (SPHERE, "meshloom", True),
        "box": (BOX, "meshloom", False)}


@pytest.fixture
def no_meshloom(monkeypatch):
    monkeypatch.setitem(sys.modules, "meshloom", None)          # import meshloom -> ModuleNotFoundError


def _named(err):
    assert (err.code, err.path, str(err).split(" (E-")[0]) == ("E-CONTRACT", "geometry.components.c", WORDS)


@pytest.mark.parametrize("name", list(DOCS))
def test_build_and_run_refuse_by_name(no_meshloom, name):
    feature, route, _ = DOCS[name]
    assert simcase.mesh3d_route(doc(feature)) == route
    with pytest.raises(GeometryError) as err:
        build_mesh3d(doc(feature))
    _named(err.value)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc(feature)), verbose=False)
    _named(err.value)


@pytest.mark.parametrize("name", list(DOCS))
def test_the_estimate_refuses_by_name_where_it_samples(no_meshloom, name):
    feature, _, samples = DOCS[name]
    if not samples:
        assert simcase.estimate_mesh3d(doc(feature)).tetrahedra > 0
        return
    with pytest.raises(GeometryError) as err:
        simcase.estimate_mesh3d(doc(feature))
    _named(err.value)


@pytest.mark.parametrize("name", list(DOCS))
def test_studio_s_check_and_view_answer(no_meshloom, name):
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    feature, _, samples = DOCS[name]
    model3d_api.clear_display_cache()
    with TestClient(app, raise_server_exceptions=False) as client:
        check = client.post("/api/model3d/check", json={"doc": doc(feature), "component": "c"})
        view = client.post("/api/model3d/display", json={"doc": doc(feature), "component": "c"})
    assert check.status_code == view.status_code == 200, (check.text, view.text)
    body = check.json()
    if not body["ok"]:                          # the display's own refusal (general shapes draw through meshloom)
        assert body["code"] == "E-CONTRACT" and "needs meshloom, which is not installed" in body["refused"]
        assert view.json()["ok"] is False
        return
    mesh = body["mesh"]
    if samples:
        assert (mesh["ok"], mesh["code"], mesh["path"], mesh["refused"]) == (
            False, "E-CONTRACT", "geometry.components.c", WORDS)
    else:
        assert mesh["ok"] is True and mesh["estimate"]["tetrahedra"] > 0
