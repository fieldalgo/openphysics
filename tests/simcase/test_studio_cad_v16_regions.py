# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The region commands of CAD document version 16 (cad_document_v16.md section 6): `enclosure` (6.1) and
`cavity` (6.2), against closed forms.

The part is a 10 mm cube from the origin (an extrusion fully fixed by coordinates, cad_enclosure_docs). An
enclosure box with margin m is (10 + 2m)^3 less the cube; the smallest cylinder about an axis that holds the
cube has radius 10 * sqrt(2) / 2, the sphere through its corners radius 10 * sqrt(3) / 2. The cavity is the
void of cad_enclosure_docs.box_in_box_boolean: a 20 mm box less the centred 10 mm cube, so 1000 mm3. The tests
need the CAD worker; without it they are skipped, not passed.
"""
import math

import pytest
import cad_worker
import cad_enclosure_docs as E

from simcase.studio import cad_replay


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def cube():
    return E.doc([E.rect("s1", "XY", 0, 0, 10, 10, "A"), E.ext("e2", "s1", "body3", "new", 10)])


def replayed(doc, *commands):
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    doc = upgraded["document"]
    doc["commands"] += list(commands)
    doc["next_id"] = 200
    return cad_replay.replay(doc)


def enclosure(**keys):
    return dict({"op": "enclosure", "id": "enclosure50", "body": "body51", "around": "all"}, **keys)


def body(reply, name):
    assert reply["ok"], reply
    return next(b for b in reply["bodies"] if b["id"] == name)


def outer(entry):
    """The enclosure's own faces: reference → area (mm2)."""
    return {f["reference"]: f["area_mm2"] for f in entry["face_table"] if f["reference"]}


def test_a_box_enclosure_with_one_margin(worker):
    reply = replayed(cube(), enclosure(shape="box", margin=5))
    air = body(reply, "body51")
    assert air["measure"]["volume"] == pytest.approx(20 ** 3 - 1000, rel=1e-12)
    assert air["measure"]["bbox"] == {"min": [-5, -5, -5], "max": [15, 15, 15]}
    sides = [f"body51/enclosure50/{a}_{e}" for a in "xyz" for e in ("low", "high")]
    assert outer(air) == {s: pytest.approx(400.0, rel=1e-12) for s in sides}
    # the six faces the cut leaves lie on the cube's and have no reference of their own (section 6.1)
    inner = [f for f in air["face_table"] if f["reference"] is None]
    assert len(inner) == 6 and all(f["sources"] == [] and f["area_mm2"] == pytest.approx(100.0, rel=1e-12) for f in inner)
    assert air["voids"] == 1 and body(reply, "body3")["voids"] == 0
    # section 6.3: the cube and the enclosure share its six faces, a contact of version 6
    contact = next(c for c in reply["contacts"] if c["bodies"] == ["body3", "body51"])
    assert contact["area_mm2"] == pytest.approx(600.0, rel=1e-12)
    assert sorted(a for a, _ in contact["faces"]) == sorted(
        ["body3/e2/s1/start", "body3/e2/s1/end"] + [f"body3/e2/s1/side/Al{k}" for k in range(4)])


def test_a_box_enclosure_with_a_margin_per_axis(worker):
    """x [1, 2], y [0, 3], z [4, 0.5]: 13 x 13 x 14.5 less the cube; with y low 0 the cube's face lies on y_low,
    so the cut leaves five inner faces and no void."""
    reply = replayed(cube(), enclosure(shape="box", around=["body3"], margin={"x": [1, 2], "y": [0, 3], "z": [4, 0.5]}))
    air = body(reply, "body51")
    assert air["measure"]["volume"] == pytest.approx(13 * 13 * 14.5 - 1000, rel=1e-12)
    assert air["measure"]["bbox"] == {"min": [-1, 0, -4], "max": [12, 13, 10.5]}
    assert outer(air)["body51/enclosure50/y_low"] == pytest.approx(13 * 14.5 - 100, rel=1e-12)
    assert outer(air)["body51/enclosure50/x_low"] == pytest.approx(13 * 14.5, rel=1e-12)
    assert air["voids"] == 0


@pytest.mark.parametrize("axis", [None, "x", "y"])
def test_a_cylinder_enclosure(worker, axis):
    keys = {"shape": "cylinder", "margin": {"radial": 1, "axial": [1, 2]}}
    if axis:
        keys["axis"] = axis
    air = body(replayed(cube(), enclosure(**keys)), "body51")
    r, h = 10 * math.sqrt(2) / 2 + 1, 13
    assert air["measure"]["volume"] == pytest.approx(math.pi * r * r * h - 1000, rel=1e-12)
    faces = outer(air)
    assert faces["body51/enclosure50/side"] == pytest.approx(2 * math.pi * r * h, rel=1e-9)
    assert faces["body51/enclosure50/low"] == pytest.approx(math.pi * r * r, rel=1e-9)
    assert faces["body51/enclosure50/high"] == pytest.approx(math.pi * r * r, rel=1e-9)
    k = "xyz".index(axis or "z")
    assert air["measure"]["bbox"]["min"][k] == pytest.approx(-1, abs=1e-9)
    assert air["measure"]["bbox"]["max"][k] == pytest.approx(12, abs=1e-9)


def test_a_sphere_enclosure(worker):
    air = body(replayed(cube(), enclosure(shape="sphere", margin=1)), "body51")
    r = 10 * math.sqrt(3) / 2 + 1
    assert air["measure"]["volume"] == pytest.approx(4 / 3 * math.pi * r ** 3 - 1000, rel=1e-12)
    assert outer(air) == {"body51/enclosure50/surface": pytest.approx(4 * math.pi * r * r, rel=1e-9)}


def test_an_enclosure_without_subtract_overlaps(worker):
    air = body(replayed(cube(), enclosure(shape="box", margin=5, subtract=False)), "body51")
    assert air["measure"]["volume"] == pytest.approx(20 ** 3, rel=1e-12)
    assert len(air["face_table"]) == 6 and air["voids"] == 0


def test_a_margin_in_inches(worker):
    """The margin is in the document unit (section 6.1): 0.5 in = 12.7 mm."""
    doc = cube()
    doc["unit"] = "mm"
    reply = replayed(doc, enclosure(shape="box", margin=12.7))
    doc_in = E.doc([E.rect("s1", "XY", 0, 0, 10 / 25.4, 10 / 25.4, "A"), E.ext("e2", "s1", "body3", "new", 10 / 25.4)])
    doc_in["unit"] = "in"
    inches = replayed(doc_in, enclosure(shape="box", margin=0.5))
    a, b = body(reply, "body51")["measure"]["volume"], body(inches, "body51")["measure"]["volume"]
    assert a == pytest.approx((10 + 2 * 12.7) ** 3 - 1000, rel=1e-12)
    assert b == pytest.approx(a, rel=1e-9)


def test_a_cavity_is_the_void(worker):
    reply = replayed(E.box_in_box_boolean(), {"op": "cavity", "id": "cavity50", "body": "body51", "from": "body3"})
    shell, void = body(reply, "body3"), body(reply, "body51")
    assert shell["voids"] == 1 and void["voids"] == 0
    assert shell["measure"]["volume"] == pytest.approx(7000, rel=1e-12)
    assert void["measure"]["volume"] == pytest.approx(1000, rel=1e-12)
    # each wall is named by the face of body3 it lies on, the six inner faces of the shell (section 6.2)
    inner = {f["index"] for f in shell["face_table"] if f["area_mm2"] == pytest.approx(100.0, rel=1e-12)}
    walls = {int(f["reference"].rsplit("/", 1)[1]) for f in void["face_table"]}
    assert all(f["reference"].startswith("body51/cavity50/wall/") for f in void["face_table"])
    assert walls == inner and len(walls) == 6


def test_a_cavity_of_a_body_without_a_void_is_refused(worker):
    reply = replayed(cube(), {"op": "cavity", "id": "cavity50", "body": "body51", "from": "body3"})
    assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_CAVITY", "/commands/2")
    assert reply["params"] == {"reason": "none", "from": "body3"}


def test_a_cavity_void_index_beyond_the_count_is_refused(worker):
    reply = replayed(E.box_in_box_boolean(), {"op": "cavity", "id": "cavity50", "body": "body51", "from": "body3", "void": 1})
    assert (reply["ok"], reply["code"]) == (False, "CAD_CAVITY")
    assert reply["params"] == {"reason": "void", "void": 1, "count": 1}


def imported_half_cylinder(worker):
    """The half cylinder of cad_iges_cards (radius 5, height 10; its curved side a free-form face) imported as
    body3 from its IGES file."""
    import json as _json
    import subprocess
    from cad_iges_cards import half_cylinder
    text = half_cylinder()[0]
    listing = _json.loads(subprocess.run([worker, "--iges-list"], input=_json.dumps({"protocol": 8, "text": text}).encode(),
                                         capture_output=True, timeout=600, check=True).stdout)
    solid = next(s for s in listing["solids"] if s["closed"])
    sha256, size = cad_replay.text_digest(text)
    upgraded = cad_replay.upgrade({"format": "openphysics-cad", "version": 9, "name": "Free form", "unit": "mm", "next_id": 4,
                                   "files": [{"id": "file1", "name": "part.igs", "sha256": sha256, "bytes": size, "text": text}],
                                   "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3",
                                                                   "item": solid["item"], "occurrence": solid["occurrence"]}],
                                   "materials": [], "bodies": [], "interfaces": [], "conditions": []})
    assert upgraded["ok"], upgraded
    return upgraded["document"]


def meshed(doc, h):
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app).post("/api/model3d/cad/mesh", json={"doc": doc, "h_mm": h}).json()


@pytest.mark.parametrize("h", [1.0, 0.5])
def test_an_enclosure_around_a_free_form_part_meshes(worker, h):
    """Section 6.3 with the coordinator's option (a): the enclosure's inner faces are the kernel cut's copies of the
    part's faces, the free-form side among them, so the contact on it is meshed; the part and the air fill the box
    exactly, 24 x 14 x 14 less nothing (1764 mm3), at h 1 and at h 0.5 (where the contact piece's flat quads take
    12 settle rounds, within the 16 such a mesh is allowed)."""
    doc = imported_half_cylinder(worker)
    doc["commands"].append(enclosure(shape="box", margin=2))
    doc["next_id"] = 200
    reply = meshed(doc, h)
    stats = reply.get("stats")
    assert stats, reply
    assert stats["volume_mm3"] == pytest.approx(1764.0, rel=1e-12)
    assert stats["cad_volume_mm3"] == pytest.approx(1764.0, rel=1e-12)
    part = stats["bodies"]["body3"]
    assert part["cad_volume_mm3"] == pytest.approx(math.pi * 25 * 10 / 2, rel=1e-9)
    assert part["volume_mm3"] == pytest.approx(part["cad_volume_mm3"], rel=2e-3)


def test_a_free_form_part_in_the_hole_its_copy_cut_meshes(worker):
    """A box cut by a second import of the same part, the first import in the hole: the same surface, made by a boolean and
    not by a region of section 6. The contact on the free-form side is measured (section 6.3) and meshed, and the two bodies
    fill the box exactly, 16 x 10 x 12 (1920 mm3). It was refused before the measurement."""
    import cad_enclosure_docs as E
    doc = imported_half_cylinder(worker)
    doc["commands"].append(dict(doc["commands"][0], id="import20", body="body21"))
    doc["commands"] += [E.rect("s22", "XY", -8, -2, 8, 8, "B"), dict(E.ext("e23", "s22", "body24", "new", 12)),
                        {"op": "boolean", "id": "b25", "body": "body24", "operation": "cut", "tools": ["body21"]}]
    doc["next_id"] = 200
    stats = meshed(doc, 1.0).get("stats")
    assert stats["volume_mm3"] == pytest.approx(1920.0, rel=1e-12)
    part = stats["bodies"]["body3"]
    assert part["cad_volume_mm3"] == pytest.approx(math.pi * 25 * 10 / 2, rel=1e-9)
    assert part["volume_mm3"] == pytest.approx(part["cad_volume_mm3"], rel=2e-3)


def test_an_enclosure_in_pieces_is_refused(worker):
    """Section 6.1, one command one body: a 20 x 10 x 2 plate in the smallest cylinder about x that holds it, at
    margin 0, leaves four pieces that meet only along the plate's long edges; refused `pieces` with their count
    and the bodies of `around`. With an axial margin it is one body, pi r^2 (20 + 2) less the plate."""
    plate = E.doc([E.rect("s1", "XY", 0, 0, 20, 10, "A"), E.ext("e2", "s1", "body3", "new", 2)])
    reply = replayed(plate, enclosure(shape="cylinder", axis="x", margin={"radial": 0, "axial": [0, 0]}))
    assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_ENCLOSURE", "/commands/2")
    assert reply["params"] == {"reason": "pieces", "count": 4, "bodies": ["body3"]}
    air = body(replayed(plate, enclosure(shape="cylinder", axis="x", margin={"radial": 0, "axial": [1, 1]})), "body51")
    assert air["measure"]["volume"] == pytest.approx(math.pi * (100 + 4) / 4 * 22 - 400, rel=1e-12)


def test_an_enclosure_that_subtract_leaves_empty_is_refused(worker):
    """Section 6.1: a box with margin 0 around a box is the box itself, and `subtract` leaves no region: refused
    `empty` with the bodies of `around`. With margin 0.5 it is 11^3 - 10^3 mm3."""
    reply = replayed(cube(), enclosure(shape="box", margin=0))
    assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_ENCLOSURE", "/commands/2")
    assert reply["params"] == {"reason": "empty", "bodies": ["body3"]}
    air = body(replayed(cube(), enclosure(shape="box", margin=0.5)), "body51")
    assert air["measure"]["volume"] == pytest.approx(11 ** 3 - 1000, rel=1e-12)
