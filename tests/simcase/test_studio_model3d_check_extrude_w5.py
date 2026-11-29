# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""W5 for ``extrude`` features (slice E1 of the Studio 3D builder): the check's refusals.

Pre-registered (fixed before measuring; never loosened): one document per stem an extrude is party
to (``model3d_extrude_fixtures`` R1-R7): an extruded circle (the staging stem), footprint layers
beside an extrude, a polygon extrude beside a cylinder and a trapezoid extrude beside a sphere,
``circle_segments`` on an extrude's side, two values of extrude parts that round to one double, and
a piece below the mesher tolerance. The check answers the engine's own refusal of the same document,
computed here at test time (``simcase.estimate_mesh3d``): its words as written, its code, its path
and ``features[i]`` where the path names one: 100 %. A refusal while forming answers ``ok: false``;
a refusal before meshing comes in ``mesh`` with the shape formed. The words are not pinned here
(later engine slices change some); only what does not depend on them is: the code, and which feature
or block the path names, which is what the tree marks.
"""
import pytest

import model3d_extrude_fixtures as X
import simcase

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase.studio import app  # noqa: E402


@pytest.fixture(scope="module")
def client():
    return TestClient(app)


# (document, refused while forming?, code, what the path names, features[i] the tree marks or None)
W5_EXTRUDE = {
    "R1 extruded circle": (X.r1, True, "E-3D-COMBINATION", "geometry.components.c.features[1]", 1),
    "R2 footprint layers beside an extrude": (X.r2, True, "E-3D-COMBINATION", "geometry.components.c.features[1]", 1),
    "R3 polygon extrude beside a cylinder": (X.r3, True, "E-3D-COMBINATION", "geometry.components.c.features[0]", 0),
    "R4 trapezoid extrude beside a sphere": (X.r4, True, "E-3D-COMBINATION", "geometry.components.c.features[0]", 0),
    "R5 circle_segments on an extrude's side": (X.r5, False, "E-3D-COMBINATION", "mesh.controls[0]", None),
    "R6 two values round to one double": (X.r6, False, "E-3D-COMBINATION", "geometry.components.c.features[1]", 1),
    "R7 below the mesher tolerance": (X.r7, False, "E-CONTRACT", "geometry.components.c", None),
}


@pytest.mark.parametrize("case", list(W5_EXTRUDE))
def test_w5_extrude_the_check_answers_the_engine_s_refusal(client, case):
    make, forming, code, path, index = W5_EXTRUDE[case]
    with pytest.raises(simcase.GeometryError) as err:
        simcase.estimate_mesh3d(make(), "c")
    engine = err.value
    assert (engine.code, engine.path) == (code, path)
    answer = client.post("/api/model3d/check", json={"doc": make(), "component": "c"}).json()
    refusal = {"ok": False, "refused": str(engine), "code": code, "path": path, "feature_index": index}
    if forming:
        assert {k: answer.get(k) for k in refusal} == refusal
        assert "mesh" not in answer and "run" not in answer
    else:
        assert answer["ok"] is True and answer["display"]["faces"], "the shape forms: the view is not greyed"
        assert {k: answer["mesh"].get(k) for k in refusal} == refusal


def test_w5_extrude_marks_the_extrude_where_the_engine_names_it():
    """Which feature each refusal names: the extrude itself in R1, R3, R4 and R6; the layers feature in R2."""
    marked = {}
    for case, (make, _, _, _, index) in W5_EXTRUDE.items():
        features = make()["geometry"]["components"]["c"]["features"]
        marked[case[:2]] = None if index is None else features[index]["type"]
    assert marked == {"R1": "extrude", "R2": "layers", "R3": "extrude", "R4": "extrude", "R5": None, "R6": "extrude",
                      "R7": None}
