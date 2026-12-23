# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A 3D model's check says before Run that its mesh step cannot run here: meshloom, the compiled 3D mesher, is no
simcase dependency, and without it (or without its compiled kernel) the two 3D cards used to pass the check and
fail only after Run.

The layer stack card is prisms, whose display and estimate need no meshloom: the check's ``mesh`` carries the
refusal. The via card's cylinder is a meshloom builder shape, drawn through meshloom: the whole check is refused in
the same words. A meshloom that is installed with its kernel leaves both checks as they were.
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


def test_without_meshloom_prisms_say_so_in_the_check_s_mesh(no_meshloom):
    from simcase.studio.model3d_api import MESHER_MISSING
    answer = check(card("model3d-layer-stack-3d.json"))
    assert answer["ok"] is True
    assert answer["mesh"]["ok"] is False
    assert (answer["mesh"]["refused"], answer["mesh"]["code"]) == (MESHER_MISSING, "E-CONTRACT")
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


def test_without_meshloom_a_builder_shape_refuses_the_check_in_the_same_words(no_meshloom):
    from simcase.studio.model3d_api import MESHER_MISSING
    answer = check(card("model3d-via-slab-3d.json"))
    assert answer["ok"] is False
    assert (answer["refused"], answer["code"]) == (MESHER_MISSING, "E-CONTRACT")


def test_a_meshloom_without_its_kernel_is_said_too(no_kernel):
    from simcase.studio.model3d_api import MESHER_NO_KERNEL
    answer = check(card("model3d-layer-stack-3d.json"))
    assert (answer["mesh"]["ok"], answer["mesh"]["refused"]) == (False, MESHER_NO_KERNEL)
    answer = check(card("model3d-via-slab-3d.json"))
    assert (answer["ok"], answer["refused"]) == (False, MESHER_NO_KERNEL)


def test_with_meshloom_and_its_kernel_both_cards_pass_the_check():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("the compiled meshloom kernel is unavailable")
    for name in ("model3d-layer-stack-3d.json", "model3d-via-slab-3d.json"):
        answer = check(card(name))
        assert answer["ok"] is True and answer["mesh"]["ok"] is True, (name, answer.get("mesh"))
