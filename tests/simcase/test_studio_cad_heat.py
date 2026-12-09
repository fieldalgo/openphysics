# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A real CAD mesh, its named fixed temperatures and the actual 3D conduction solver."""
import base64
import math
import os
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient
from simcase.studio import app, cad_replay

# cad_document_v6.md section 9: a run of a version 1-4 document solves its upgrade, which the worker
# makes (track A, cad_replay.upgrade). These tests post version 2 and 3 documents.
needs_upgrade = pytest.mark.skipif(not hasattr(cad_replay, "upgrade"),
                                   reason="needs: the worker upgrade of version 1-4 documents (track A, v6 section 9)")

URL = "/api/model3d/cad/heat"
START, END = ("plate/pad/profile/" + side for side in ("start", "end"))


def plate(depth, hot=320, cold=300):
    corners = [(2, 3), (22, 3), (22, 13), (2, 13)]
    return dict(format="openphysics-cad", version=2, name="Offset plate", unit="mm",
                commands=[dict(op="sketch", id="profile", plane="XY",
                               points=[dict(id=f"p{i}", xy=list(p)) for i,p in enumerate(corners)],
                               lines=[dict(id=f"edge{i}", start=f"p{i}", end=f"p{(i+1)%4}") for i in range(4)],
                               constraints=[dict(kind="fixed", id=f"fix{i}", point=f"p{i}") for i in range(4)]),
                          dict(op="extrude", id="pad", sketch="profile", body="plate", depth=depth)],
                fixed_temperatures=[dict(face=START, kelvin=cold), dict(face=END, kelvin=hot)])


def run(doc, size=2, k=10):
    return TestClient(app).post(URL, json={"doc":doc, "h_mm":size, "conductivity":k}).json()


@pytest.fixture
def native():
    if not os.environ.get("OPENPHYSICS_CAD_WORKER") or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


@pytest.mark.parametrize("k", [False, None, "10", 0, -1])
def test_invalid_conductivity(k):
    assert run({}, k=k)["code"]=="CAD_HEAT_K"


@needs_upgrade
def test_an_empty_request_is_refused_by_the_document_reader():
    # v6 section 9: anchors are checked after the replay, so an empty object gets the reader's refusal
    # (it was CAD_HEAT_ANCHOR before version 6, from a check that read no geometry)
    assert run({})["code"]==cad_replay.replay({})["code"]


def corpus_fixture(name):
    from pathlib import Path
    import json
    cases = json.loads((Path(__file__).parent / "cad_parametric_cases.json").read_text(encoding="utf-8"))
    return cases["fixtures"][name]


def test_refusal_order_without_a_fixed_temperature(native):
    """cad_document_v6.md section 9: CAD_UNRESOLVED before CAD_HEAT_ANCHOR, both before meshing."""
    cylinder, plate = corpus_fixture("cylinder"), corpus_fixture("plate")
    assert cylinder["conditions"] == [] and plate["conditions"] == []
    # the worker samples curved faces (section 8): the cylinder is no longer refused for meshing, so
    # without a condition its run stops at the anchor, naming its thermal group (stage 4 cases L2 and
    # L3 carry the meshing refusals of stage 3 M5, which this test followed)
    for doc, body in ((cylinder, "body3"), (plate, "body3")):
        refused = run(doc)
        assert (refused["code"], refused["params"]) == ("CAD_HEAT_ANCHOR", {"bodies": [body]}), refused
    lost = dict(id="bc9", kind="fixed_temperature", kelvin=310, faces=[],
                unresolved=[dict(face="body3/extrude2/sketch1/side/rim", reason="deleted", candidates=[])])
    assert run(dict(cylinder, conditions=[lost]))["code"] == "CAD_UNRESOLVED"


def test_a_cylinder_conducts_along_its_axis(native):
    """The cylinder of stage 3 (r 5 mm, 10 mm long, k 10) with 300 K and 320 K on its ends carries
    Q = k dT pi r^2 / L = pi/2 W. Its wall is sampled on the exact surface (section 8), so the mesh's
    cross-section is an inscribed polygon: its area falls short by at most the sag d times the
    perimeter, a relative 2 d / r (the chord bound of the stage 4 corpus), with d the worker's
    deviation_mm. The error must lie within that bound, decrease, and converge at order 1.5 or more
    from h = 2 to 1 mm (the corpus's order rule): the sag follows h^2."""
    doc = corpus_fixture("cylinder")
    doc = dict(doc, next_id=6, conditions=[
        dict(id="bc4", kind="fixed_temperature", kelvin=300, faces=["body3/extrude2/sketch1/start"], unresolved=[]),
        dict(id="bc5", kind="fixed_temperature", kelvin=320, faces=["body3/extrude2/sketch1/end"], unresolved=[])])
    exact = 10 * math.pi * 0.005 ** 2 * 20 / 0.010
    errors = []
    for h in (2, 1):
        reply = run(doc, size=h)
        assert reply["ok"], reply
        v = reply["record"]["values"]
        leaving, entering = v["outward_w"]["body3/extrude2/sketch1/start"], v["outward_w"]["body3/extrude2/sketch1/end"]
        assert leaving > 0 > entering and abs(leaving + entering) <= 1e-9 * leaving
        d = max(c["deviation_mm"] for c in cad_replay.replay(doc, for_mesh=True, h_mm=h)["plc"]["curved"])
        errors.append(abs(leaving - exact) / exact)
        assert errors[-1] <= 2 * d / 5, (h, errors[-1], d)
    assert errors[1] < errors[0] and math.log2(errors[0] / errors[1]) >= 1.5, errors


@needs_upgrade
@pytest.mark.parametrize("depth,h", [(5,3), (5,1.5), (8,3), (8,1.5)])
def test_plate_analytic_field_and_named_rates(native, depth, h):
    result = run(plate(depth), size=h)
    assert result["ok"], result
    record = result["record"]
    assert record["result"] == "cad-steady-heat-v3"
    v = record["values"]
    # v6 section 9: every exposed face with a reference is listed, the insulated sides with 0 W, and
    # the centre probe of the v1 and v2 records is not a v3 value (the field below gives it)
    assert {k: x for k, x in v["outward_w"].items() if x} == pytest.approx({START:40/depth,END:-40/depth},abs=1e-9)
    assert set(v["outward_w"]) == {START, END, *(f"plate/pad/profile/side/edge{i}" for i in range(4))}
    assert abs(v["balance_w"])<1e-9
    field = record["field"]
    z = np.frombuffer(base64.b64decode(field["nodes_m"]),"<f8").reshape(-1,3)[:,2]
    T = np.frombuffer(base64.b64decode(field["temperature_k"]),"<f8")
    np.testing.assert_allclose(T,300+20*z/(depth*.001),rtol=0,atol=1e-9)


@needs_upgrade
def test_reverse_temperature_and_change_material_without_changing_mesh(native):
    baseline=run(plate(5))["record"]
    rev=run(plate(5,hot=300,cold=320),k=20)["record"]
    assert baseline["mesh_key"]==rev["mesh_key"] and baseline["run"]!=rev["run"]
    assert {k: x for k, x in rev["values"]["outward_w"].items() if x}==pytest.approx({START:-16,END:16},abs=1e-9)


@needs_upgrade
def test_contradictory_adjacent_faces_refused(native):
    doc=plate(5)
    doc["fixed_temperatures"][1]["face"]="plate/pad/profile/side/edge0"
    reply=run(doc)
    # v6 section 6 names this refusal (it was CAD_HEAT "... share a node" before version 6)
    assert (reply["code"], reply["params"]["faces"]) == ("CAD_CONDITION_CONFLICT", [START, "plate/pad/profile/side/edge0"])


@needs_upgrade
def test_real_split_preserves_cap_rates_and_blocks_unresolved_temperature(native):
    doc = plate(5)
    doc.update(version=3)
    doc["commands"].append(dict(op="split_side", line="edge0", children=["halfA", "halfB"]))
    reply = run(doc)
    assert reply["ok"], reply
    record = reply["record"]
    assert len(record["field"]["boundary_faces"]) == 7
    assert {k: x for k, x in record["values"]["outward_w"].items() if x} == pytest.approx({START: 8, END: -8}, abs=1e-9)
    children = ["plate/pad/profile/side/halfA", "plate/pad/profile/side/halfB"]
    doc["pending_temperatures"] = [dict(face="plate/pad/profile/side/edge0", kelvin=300,
                                        reason="split", candidates=children)]
    assert run(doc)["code"] == "CAD_BOUNDARY_RESELECT"
    client = TestClient(app)
    assert client.post("/api/model3d/cad/replay", json={"doc": doc}).json()["ok"]
    mesh = client.post("/api/model3d/cad/mesh", json={"doc": doc, "h_mm": 2}).json()
    assert not mesh["ok"] and "Reselect" in mesh["refused"]


@pytest.mark.parametrize("reverse, expected_x", [(False, [7, 17]), (True, [17, 7])])
def test_split_identifies_the_half_at_the_authored_start(native, reverse, expected_x):
    doc = plate(5)
    if reverse:
        for line in doc["commands"][0]["lines"]:
            line["start"], line["end"] = line["end"], line["start"]
    doc["version"] = 3
    doc["commands"].append(dict(op="split_side", line="edge0", children=["halfA", "halfB"]))
    reply = TestClient(app).post("/api/model3d/cad/replay", json={"doc": doc}).json()
    assert reply["ok"], reply
    faces = {f["reference"]: f for b in reply["bodies"] for f in b["face_table"]}
    for name, x in zip(["halfA", "halfB"], expected_x):
        half = faces["plate/pad/profile/side/" + name]
        assert half["centroid_mm"] == pytest.approx([x, 3, 2.5])
        assert half["area_mm2"] == pytest.approx(50)


@pytest.mark.parametrize("source", [False, None, "8000000", -1])
def test_invalid_volumetric_source(source):
    response = TestClient(app).post(URL, json=dict(doc=plate(5), h_mm=3, conductivity=10,
                                                   heat_source_density=source)).json()
    assert response["code"] == "CAD_HEAT_SOURCE"


@needs_upgrade
def test_uniform_generation_refines_quadratic_slab(native):
    from simcase.studio.heat3d_slice import probe
    doc = plate(5)
    errors = []
    for h in (3, 1.5, 0.75):
        payload = dict(doc=doc, h_mm=h, conductivity=10, heat_source_density=8e6)
        response = TestClient(app).post(URL, json=payload).json()
        assert response["ok"], response
        record = response["record"]
        # v6 section 9: a v3 record; the source is in the upgraded document's body entry
        assert record["result"] == "cad-steady-heat-v3" and record["settings"] == {"h_mm": h}
        assert record["document"]["bodies"][0]["heat_source_density"] == 8e6
        v = record["values"]
        assert v["bodies"]["plate"]["generated_w"] == pytest.approx(8, abs=1e-9)
        assert {k: x for k, x in v["outward_w"].items() if x} == pytest.approx({START: 12, END: -4}, abs=1e-9)
        assert abs(v["balance_w"]) < 1e-9
        field = record["field"]
        xyz = np.frombuffer(base64.b64decode(field["nodes_m"]), "<f8").reshape(-1, 3)
        cells = np.frombuffer(base64.b64decode(field["tetrahedra"]), "<u4").reshape(-1, 4)
        temp = np.frombuffer(base64.b64decode(field["temperature_k"]), "<f8")
        z = xyz[cells, 2].mean(axis=1)
        exact = 300 + 20*z/0.005 + 8e6*z*(0.005-z)/20
        volumes = np.linalg.det(xyz[cells[:, 1:]] - xyz[cells[:, :1]]) / 6
        errors.append(np.sqrt(np.average((temp[cells].mean(axis=1)-exact)**2, weights=volumes)))
    assert errors[0] > errors[1] > errors[2]
    centre = probe(xyz, cells, temp, np.array([0.012, 0.008, 0.0025]))
    assert abs(centre.value - 312.5) < 0.1


def test_a_face_without_a_reference_leaves_no_tag_in_the_record(native):
    """cad_document_v5.md section 10: the joined box's merged faces are insulated under internal tags
    that the saved record does not carry; its named faces keep their names and triangles."""
    import json
    left, right = "body3/extrude2/sketch1/side/left", "body3/extrude5/sketch4/side/e-right"
    doc = dict(corpus_fixture("joined"), conditions=[
        dict(id="bc9", kind="fixed_temperature", kelvin=300, faces=[left], unresolved=[]),
        dict(id="bc10", kind="fixed_temperature", kelvin=320, faces=[right], unresolved=[])])
    doc["next_id"] = max(doc["next_id"], 11)
    reply = run(doc)
    assert reply["ok"], reply
    record = reply["record"]
    assert "?" not in json.dumps(record)
    faces = record["surface"]["faces"]
    unnamed = [f for f in faces if not f["names"]]
    assert len(unnamed) == 4 and all(f["triangle_count"] > 0 for f in unnamed)
    named = {f["names"][0] for f in faces if f["names"]}
    assert set(record["field"]["boundary_faces"]) == named and {left, right} <= named
    assert set(record["values"]["outward_w"]) == {left, right}


def test_tilted_boxes_mesh_and_conduct_exactly(native):
    """Track B's boxes at 45 and 30 degrees (studio_cad_plc.cjs), whose corners lie exactly in their
    tilted planes, mesh through Studio's mesh route in the worker's millimetres with their exact
    volume, and with 300/320 K on their caps conduct k dT A / L exactly (P1 reproduces the linear
    field: the sides contain the extrusion direction), 1e-9. A box on a skew plane, whose caps are not
    exactly planar after rounding, is refused for meshing as surface at a planar face.

    Open item: that refusal is a limit of today's meshing, not a design choice. Section 8 meshes every
    model version 5 can make, and the skew box is a valid one; it is refused only because its planar
    faces are not exactly coplanar once rounded to doubles. When that refusal is lifted (the mesher
    accepting nearly coplanar facets, or tilted planar faces given as triangulated facets), the skew
    box meshes and this test's last check changes."""
    sys.path.insert(0, str(Path(__file__).parent / "lib"))
    from cad_curved_models import tilted_box
    s = math.sqrt(0.5)
    client, faces = TestClient(app), [f"body3/extrude2/sketch1/{side}" for side in ("start", "end")]
    for normal in ([0, s, s], [0, 0.5, math.sqrt(3) / 2]):
        doc = tilted_box(normal, [1, 0, 0])
        meshed = client.post("/api/model3d/cad/mesh", json=dict(doc=doc, h_mm=2)).json()
        assert meshed["ok"], meshed
        assert meshed["stats"]["volume_mm3"] == pytest.approx(1000, rel=1e-9)
        doc = dict(doc, next_id=200, conditions=[
            dict(id="bc101", kind="fixed_temperature", kelvin=300, faces=[faces[0]], unresolved=[]),
            dict(id="bc102", kind="fixed_temperature", kelvin=320, faces=[faces[1]], unresolved=[])])
        reply = run(doc, size=2, k=10)
        assert reply["ok"], reply
        rate = 10 * 200e-6 * 20 / 0.005                        # 16 W through 20 x 10 mm over 5 mm
        assert reply["record"]["values"]["outward_w"][faces[0]] == pytest.approx(rate, rel=1e-9)
        assert reply["record"]["values"]["outward_w"][faces[1]] == pytest.approx(-rate, rel=1e-9)
    skew = client.post("/api/model3d/cad/mesh", json=dict(doc=tilted_box([1 / 3, 2 / 3, 2 / 3], [2 / 3, 1 / 3, -2 / 3]),
                                                           h_mm=2)).json()
    assert (skew["ok"], skew["code"], skew["params"]["reason"]) == (False, "CAD_MESH_UNSUPPORTED", "surface")
    assert skew["params"]["face"].startswith("body3/extrude2/sketch1/")
