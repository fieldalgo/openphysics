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


# ---- general cylinders and spheres (not in a builder shape) are meshed on the meshloom route ----

def card2(**via):
    """Card 2 (a copper via through a 1 m slab, the builder shape via_in_slab) with its via changed."""
    doc = card("model3d-via-slab-3d.json")
    doc["geometry"]["components"]["c"]["features"][0].update(via)
    return doc


def sphere_beside_a_box():
    """A sphere and a box in card 2's slab: no builder shape holds a sphere beside a box."""
    doc = card("model3d-via-slab-3d.json")
    doc["geometry"]["components"]["c"]["features"] = [
        {"name": "blk", "type": "box", "xmin": -0.9, "xmax": -0.5, "ymin": -0.9, "ymax": -0.5, "zmin": 0, "zmax": 1,
         "material": "copper"},
        {"name": "ball", "type": "sphere", "cx": 0.3, "cy": 0.2, "cz": 0.5, "r": 0.25, "material": "copper"}]
    return doc


ROUTES = {      # (document, the route the run meshes it on)
    "a cylinder short of the slab's top": (lambda: card2(zmax=0.6), "meshloom"),
    "a sphere beside a box": (sphere_beside_a_box, "meshloom"),
    "the via wholly outside the domain": (lambda: card2(cx=1.5, cy=0), "meshloom"),
    "card 2 (a builder shape)": (lambda: card("model3d-via-slab-3d.json"), "builder"),
    "card 1 (prisms)": (lambda: card("model3d-layer-stack-3d.json"), "meshloom"),
    "lone layers": (lambda: lone_layers_z(), "extrude"),
}


def lone_layers_z():
    """The lone layers document with fixed temperatures on z0 and z1 only (faces that do not touch)."""
    doc = lone_layers()
    doc["physics"]["heat"]["prescribed_temperature"] = {"z0": "300 K", "z1": "310 K"}
    return doc


@pytest.mark.parametrize("case", list(ROUTES))
def test_the_route_is_the_estimates_and_the_runs(client, case):
    """One route for a document: the function the check asks, the mesh estimate and the run agree, for
    general cylinders and spheres (the meshloom route) as for builder shapes, prisms and lone layers."""
    make, route = ROUTES[case]
    doc = make()
    assert thermal3d_mesh_route(doc) == route
    assert simcase.estimate_mesh3d(doc).route == route
    assert simcase.run(simcase.Document.from_dict(make()), verbose=False).route == route
    answer = client.post("/api/model3d/check", json={"doc": make()}).json()
    if answer["ok"]:
        assert answer["route"] == route
        # every fixed-temperature key is resolved to faces, as the run resolves it
        keys = answer["boundary_keys"]
        assert [k["key"] for k in keys] == list(doc["physics"]["heat"]["prescribed_temperature"])
        assert all(k["faces"] and "refused" not in k for k in keys), keys
    else:      # a shape the 3D view does not draw yet is refused by name, not answered with another route
        assert answer["code"] == "E-3D-COMBINATION" and route == "meshloom", answer


@pytest.mark.parametrize("case", list(ROUTES))
def test_the_check_answers_whether_the_component_takes_selections(client, case):
    """``selections_taken``: false exactly where the run refuses a selection (a component with a cylinder or a
    sphere, a builder shape or not), from the rule the run's refusal uses (geometry_builders3d.takes_selections)."""
    from simcase.geometry_builders3d import takes_selections
    make, _route = ROUTES[case]
    doc = make()
    comp = next(c for c in simcase.parse_geometry(doc).components.values() if c.dimension == "3d")
    answer = client.post("/api/model3d/check", json={"doc": doc}).json()
    if not answer["ok"]:
        pytest.skip("the 3D view does not draw this shape on this tree")
    assert answer["selections_taken"] is takes_selections(comp) is simcase.thermal3d_takes_selections(doc)
    assert answer["selections_taken"] is (case in ("card 1 (prisms)", "lone layers"))
    if not answer["selections_taken"]:          # the run refuses a selection there, in its own words
        named = make()
        next(c for c in named["geometry"]["components"].values() if c.get("dimension") == "3d")["selections"] = {
            "lid": {"boundary": "z1"}}
        with pytest.raises(simcase.DocumentError, match="not taken yet with a sampled surface"):
            simcase.run(simcase.Document.from_dict(named), verbose=False)


def test_the_document_the_page_writes_for_a_general_cylinder_runs(client):
    """Fixed temperature 1 (z0) given a second face, the domain's x0 side, on a general cylinder: the page writes
    one key per face (tests/simcase/studio_model3d_y6b.cjs: {z0, x0}, no selection), which the run takes on the
    meshloom route and solves as the same document written by hand with its keys in another order; the selection
    the meshloom rule would have written (fixed_temperature_1 = {any: [z0, x0]}) is refused by the run."""
    import numpy as np
    written = card2(zmax=0.6)
    written["physics"]["heat"]["prescribed_temperature"] = {"z0": "300 K", "x0": "300 K"}
    written["physics"]["heat"]["heat_source_density"] = {"via": "1e4 W/m^3"}      # a field worth comparing
    assert client.post("/api/model3d/check", json={"doc": written}).json()["run"] == {"ok": True}
    got = simcase.run(simcase.Document.from_dict(written), verbose=False)
    assert got.route == "meshloom"
    by_hand = card2(zmax=0.6)
    by_hand["physics"]["heat"]["prescribed_temperature"] = {"x0": "300 K", "z0": "300 K"}
    by_hand["physics"]["heat"]["heat_source_density"] = {"via": "1e4 W/m^3"}
    again = simcase.run(simcase.Document.from_dict(by_hand), verbose=False)
    assert np.array_equal(np.asarray(got.temperature), np.asarray(again.temperature))
    assert np.array_equal(np.asarray(got.mesh.nodes), np.asarray(again.mesh.nodes))
    selection = card2(zmax=0.6)
    selection["geometry"]["components"]["c"]["selections"] = {"fixed_temperature_1": {"boundary": {"any": ["z0", "x0"]}}}
    selection["physics"]["heat"]["prescribed_temperature"] = {"fixed_temperature_1": "300 K"}
    with pytest.raises(simcase.DocumentError, match="not taken yet with a sampled surface"):
        simcase.run(simcase.Document.from_dict(selection), verbose=False)
