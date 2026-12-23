# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A 3D model's check says before Run that its mesh step cannot run here: meshloom, the compiled 3D mesher, is no
simcase dependency, and without it the layer stack card used to pass the check and fail only after Run.

The check's ``mesh`` carries the refusal in the engine's own words (``need_meshloom``, as the run and ``simcase
validate`` give them) on every route but extrude, which meshes without meshloom; the view stays, on the via card
too. A meshloom installed without its compiled kernel is said in Studio's words (MESHER_NO_KERNEL). A meshloom
installed with its kernel leaves both checks as they were.
"""
import json
import sys
from pathlib import Path

import pytest


def card(name):
    import simcase
    return json.loads((Path(simcase.__file__).parent / "studio" / "static" / name).read_text(encoding="utf-8"))


def check(doc):
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app).post("/api/model3d/check", json={"doc": doc}).json()


@pytest.fixture
def no_meshloom(monkeypatch):
    # None in sys.modules makes `import meshloom` raise ModuleNotFoundError, as in an environment without it
    monkeypatch.setitem(sys.modules, "meshloom", None)


@pytest.fixture
def no_kernel(monkeypatch):
    meshloom = pytest.importorskip("meshloom")
    monkeypatch.setattr(meshloom, "kernel_available", lambda: False)


WORDS = "needs meshloom, which is not installed (build it from source: packages/meshloom of github.com/fieldalgo/openphysics)"


def test_without_meshloom_prisms_say_so_in_the_check_s_mesh(no_meshloom):
    import simcase
    doc = card("model3d-layer-stack-3d.json")
    assert simcase.mesh3d_route(doc) != "extrude"
    answer = check(doc)
    assert answer["ok"] is True
    assert answer["mesh"]["ok"] is False and answer["mesh"]["code"] == "E-CONTRACT"
    assert WORDS in answer["mesh"]["refused"] and answer["mesh"]["refused"].startswith("component ")
    assert answer["mesh"]["path"].startswith("geometry.components.")


def layers():
    """A lone ``layers`` feature on a void background: the extrude route, which meshes without meshloom."""
    return {"openphysics": "0.3",
            "materials": {"cu": {"thermal_conductivity": "400 W/(m K)"}, "ox": {"thermal_conductivity": "1.4 W/(m K)"}},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 5},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                    {"name": "a", "thickness": 2, "material": "cu"}, {"name": "b", "thickness": 3, "material": "ox"}]}]}}},
            "physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K", "z1": "301 K"}}},
            "mesh": {"element_size": "2 mm"}}


def test_without_meshloom_a_model_that_runs_without_it_passes_the_check(no_meshloom):
    import simcase
    assert simcase.mesh3d_route(layers()) == "extrude"
    simcase.run(simcase.Document.from_dict(layers()), verbose=False)
    answer = check(layers())
    assert answer["ok"] is True and answer["mesh"]["ok"] is True, answer.get("mesh")


def test_without_meshloom_a_builder_shape_keeps_its_view_and_refuses_its_mesh(no_meshloom):
    answer = check(card("model3d-via-slab-3d.json"))
    assert answer["ok"] is True and answer["regions"], answer
    assert answer["mesh"]["ok"] is False and answer["mesh"]["code"] == "E-CONTRACT" and WORDS in answer["mesh"]["refused"]


def test_a_meshloom_without_its_kernel_is_said_too(no_kernel):
    from simcase.studio.model3d_api import MESHER_NO_KERNEL
    answer = check(card("model3d-layer-stack-3d.json"))
    assert (answer["mesh"]["ok"], answer["mesh"]["refused"]) == (False, MESHER_NO_KERNEL)
    answer = check(card("model3d-via-slab-3d.json"))
    assert (answer["mesh"]["ok"], answer["mesh"]["refused"]) == (False, MESHER_NO_KERNEL)


def test_with_meshloom_and_its_kernel_both_cards_pass_the_check():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("the compiled meshloom kernel is unavailable")
    for name in ("model3d-layer-stack-3d.json", "model3d-via-slab-3d.json"):
        answer = check(card(name))
        assert answer["ok"] is True and answer["mesh"]["ok"] is True, (name, answer.get("mesh"))
