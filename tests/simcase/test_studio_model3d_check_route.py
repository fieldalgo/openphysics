# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D check answers the mesh route the run takes, whether or not the mesh estimate is refused.

``simcase.thermal3d_mesh_route`` is the route ``simcase.build_thermal3d_mesh`` meshes a 3d component
on (``extrude`` for a lone slab ``layers`` feature, ``builder`` for cylinders and spheres in meshloom's
builder shapes, else ``meshloom``). ``/api/model3d/check`` answers it as ``route`` on every answer of a
formed component, also when the estimate refuses the mesh size; the page groups and edits fixed
temperatures by that route only.
"""
import json

import pytest

import simcase
from simcase import thermal3d_mesh_route

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase.studio import app  # noqa: E402

STATIC = __import__("pathlib").Path(simcase.__file__).parent / "studio" / "static"


@pytest.fixture(scope="module")
def client():
    return TestClient(app)


def card(name):
    return json.loads((STATIC / name).read_text(encoding="utf-8"))


def lone_layers(size="0.1 mm"):
    """A lone slab layers component (the extrude route) with fixed temperatures on three of its sides."""
    layers = [{"name": n, "thickness": t, "material": "m"} for n, t in (("a", 1), ("b", 1))]
    return {"openphysics": "0.3", "materials": {"m": {"thermal_conductivity": "1 W/(m K)"}},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 2},
                "background": {"material": "m"},
                "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": layers}]}}},
            "mesh": {"element_size": size},
            "physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {
                "z0": "300 K", "left": "300 K", "top": "300 K", "z1": "310 K"}}}}


CASES = {      # (document, the route)
    "card 1": (lambda: card("model3d-layer-stack-3d.json"), "meshloom"),
    "card 2": (lambda: card("model3d-via-slab-3d.json"), "builder"),
    "lone layers": (lone_layers, "extrude"),
}


@pytest.mark.parametrize("case", list(CASES))
def test_the_check_answers_the_runs_route(client, case):
    make, route = CASES[case]
    doc = make()
    assert thermal3d_mesh_route(doc) == route
    view = client.post("/api/model3d/check", json={"doc": doc}).json()
    assert view["ok"] is True and view["route"] == route
    assert view["mesh"]["ok"] is True and view["mesh"]["estimate"]["route"] == route


def test_the_route_is_answered_when_the_estimate_is_refused(client):
    # 0.5 um elements in a 1 x 1 x 2 mm stack: the estimate refuses the size; the route is still known
    view = client.post("/api/model3d/check", json={"doc": lone_layers("0.5 um")}).json()
    assert view["ok"] is True and view["mesh"]["ok"] is False
    assert view["route"] == "extrude"


def test_the_route_is_the_one_build_thermal3d_mesh_takes():
    from simcase.geometry_engine3d import Mesh3DResult
    doc = lone_layers("0.25 mm")
    assert thermal3d_mesh_route(doc) == "extrude" and not isinstance(simcase.build_thermal3d_mesh(doc), Mesh3DResult)
