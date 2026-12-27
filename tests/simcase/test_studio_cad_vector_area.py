# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The worker's exact vector area of each face in a meshing reply (cad_document_v16.md sections 10 and 16).

``vector_area_mm2`` is the integral of the body's outward normal over the face, half the integral of x × dx round its
loops. Each part here is a profile revolved about y, so every face's vector area has a closed form: a cap or a cone's side
pushes with its base circle's pi r^2 along the axis, a cylinder's side cut to an angle t with the chord 2 r sin(t/2)
times its height, a torus cut to 90 degrees with pi r^2 times the root of 2, a sphere's quarter with pi R^2/4 times the
root of 3, and a dome drilled through its top with the annulus pi (R^2 - a^2). The faces of a closed body add up to
nothing, whatever their loops and senses (a revolve the other way round, holes): that is checked on every part. A reply
that is not for meshing is as before. Needs the CAD worker; skipped, not passed, without it."""
import math
from pathlib import Path

import numpy as np
import pytest

import cad_worker  # noqa: F401  (registers the worker skip)
from simcase.studio import cad_replay

from test_studio_cad_runs import URL, client, wait  # noqa: F401  (client is a fixture)

TIGHT = 1e-9                                              # mm², on faces of some tens of mm²


def needs_worker():
    if not cad_replay.worker_path():
        pytest.skip("CAD worker required")


def sketch(points, lines=(), arcs=(), circles=()):
    """A sketch on XY whose every point is held by coordinates, but an arc's end's y, which its radius holds."""
    ends = {(e, "y") for _, _, e in arcs}
    cons = [dict(id=f"k{p}{ax}", kind="coordinate", point=p, axis=ax, value=v)
            for p, (x, y) in points.items() for ax, v in (("x", x), ("y", y)) if (p, ax) not in ends]
    return dict(op="sketch", id="sketch1", plane="XY", points=[dict(id=p, xy=list(xy)) for p, xy in points.items()],
                lines=[dict(id=f"l{a}{b}", start=a, end=b) for a, b in lines],
                arcs=[dict(id=f"a{s}{e}", center=c, start=s, end=e) for c, s, e in arcs],
                circles=[dict(id=f"c{c}", center=c, r=r) for c, r in circles],
                constraints=cons + [dict(id=f"r{c}", kind="radius", curve=f"c{c}", value=r) for c, r in circles])


def part(profile, angle=360, flip=False, more=()):
    return {"format": "openphysics-cad", "version": 16, "name": "Revolved", "unit": "mm", "next_id": 20, "files": [],
            "workplanes": [], "commands": [profile, dict(op="revolve", id="revolve2", sketch="sketch1", body="body3",
                                                         operation="new", axis="y", angle=angle, flip=flip), *more],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


def faces(doc):
    """The face table of a meshing reply, each row with its vector area as an array; and the plain reply's table."""
    needs_worker()
    meshing = cad_replay.replay(doc, for_mesh=True, h_mm=2.0)
    plain = cad_replay.replay(doc)
    assert meshing["ok"] and plain["ok"], (meshing, plain)
    table = meshing["bodies"][0]["face_table"]
    assert all("vector_area_mm2" not in f for f in plain["bodies"][0]["face_table"])
    assert [{k: v for k, v in f.items() if k != "vector_area_mm2"} for f in table] == plain["bodies"][0]["face_table"]
    for f in table:
        f["vector"] = np.array(f["vector_area_mm2"])
    # a closed body pushes on itself with nothing
    assert np.abs(np.sum([f["vector"] for f in table], axis=0)).max() < TIGHT
    return table


def by_surface(table, kind):
    return [f for f in table if f["surface"] == kind]


R = 5.0


def test_a_hemisphere_s_dome_pushes_with_its_base_circle():
    t = faces(part(sketch({"o": (0, 0), "a": (R, 0), "b": (0, R)}, lines=[("o", "a"), ("b", "o")], arcs=[("o", "a", "b")])))
    (dome,), (base,) = by_surface(t, "sphere"), by_surface(t, "plane")
    assert dome["vector"] == pytest.approx([0, math.pi * R * R, 0], abs=TIGHT)                 # outward: up
    assert base["vector"] == pytest.approx([0, -math.pi * R * R, 0], abs=TIGHT)


def test_a_cone_s_side_pushes_with_its_base_and_its_height_does_not_matter():
    for height in (3.0, 12.0):
        t = faces(part(sketch({"o": (0, 0), "a": (4, 0), "b": (0, height)}, lines=[("o", "a"), ("a", "b"), ("b", "o")])))
        (side,) = by_surface(t, "cone")
        assert side["vector"] == pytest.approx([0, 16 * math.pi, 0], abs=TIGHT)


def test_a_cylinder_cut_to_an_angle_pushes_with_its_chord_and_the_other_way_round_too():
    profile = sketch({"a": (3, 0), "b": (5, 0), "c": (5, 4), "d": (3, 4)}, lines=[("a", "b"), ("b", "c"), ("c", "d"), ("d", "a")])
    for angle, flip in ((90, False), (90, True), (200, False)):
        t = faces(part(profile, angle, flip))
        cylinders = sorted(by_surface(t, "cylinder"), key=lambda f: np.hypot(f["centroid_mm"][0], f["centroid_mm"][2]))
        inner, outer = cylinders
        for f, r, out in ((inner, 3.0, -1), (outer, 5.0, 1)):
            chord = 2 * r * math.sin(math.radians(angle) / 2) * 4.0
            assert np.linalg.norm(f["vector"]) == pytest.approx(chord, abs=TIGHT)
            radial = np.array([f["centroid_mm"][0], 0, f["centroid_mm"][2]])
            assert out * f["vector"] @ radial > 0 and abs(f["vector"][1]) < TIGHT          # outward, and level


def test_a_whole_cylinder_s_side_pushes_with_nothing():
    t = faces(part(sketch({"a": (3, 0), "b": (5, 0), "c": (5, 4), "d": (3, 4)}, lines=[("a", "b"), ("b", "c"), ("c", "d"), ("d", "a")])))
    assert all(np.abs(f["vector"]).max() < TIGHT for f in by_surface(t, "cylinder"))


def test_a_torus_cut_to_90_degrees_pushes_with_its_two_ends():
    t = faces(part(sketch({"m": (6, 0)}, circles=[("m", 2.0)]), 90))
    (ring,) = by_surface(t, "torus")
    assert np.linalg.norm(ring["vector"]) == pytest.approx(4 * math.pi * math.sqrt(2), abs=TIGHT)


def test_a_quarter_of_a_sphere_pushes_with_its_three_quarter_discs():
    t = faces(part(sketch({"o": (0, 0), "a": (R, 0), "b": (0, R)}, lines=[("o", "a"), ("b", "o")], arcs=[("o", "a", "b")]), 90))
    (dome,) = by_surface(t, "sphere")
    assert np.linalg.norm(dome["vector"]) == pytest.approx(math.pi * R * R / 4 * math.sqrt(3), abs=TIGHT)
    assert dome["vector"][1] == pytest.approx(math.pi * R * R / 4, abs=TIGHT)


def test_a_dome_drilled_through_its_top_pushes_with_the_annulus():
    a = 1.0
    drill = dict(op="sketch", id="sketch4", plane="ZX", points=[dict(id="m", xy=[0, 0])], lines=[], arcs=[],
                 circles=[dict(id="hole", center="m", r=a)],
                 constraints=[dict(id="mo", kind="origin", point="m"), dict(id="mr", kind="radius", curve="hole", value=a)])
    cut = dict(op="extrude", id="extrude5", sketch="sketch4", body="body3", operation="cut", depth=2 * R, flip=False)
    t = faces(part(sketch({"o": (0, 0), "a": (R, 0), "b": (0, R)}, lines=[("o", "a"), ("b", "o")], arcs=[("o", "a", "b")]),
                   more=[drill, cut]))
    (dome,) = by_surface(t, "sphere")
    assert dome["vector"] == pytest.approx([0, math.pi * (R * R - a * a), 0], abs=TIGHT)
    (wall,) = by_surface(t, "cylinder")
    assert np.abs(wall["vector"]).max() < TIGHT                     # the hole's wall: a whole cylinder's side


def test_a_run_s_pressure_on_a_dome_is_compared_by_its_net_force(client):              # noqa: F811
    """Beside a run (section 16, net_force): the mesh's force is the solve's own loads_n, the exact one pi R^2 p along
    the axis; at a curve tolerance of 0.5 mm the base circle's polygon loses 2.6 % of it (at the default 0.1 mm,
    0.6 %, which is not marked), and curved second-order edges keep nearly all of it."""
    doc = part(sketch({"o": (0, 0), "a": (R, 0), "b": (0, R)}, lines=[("o", "a"), ("b", "o")], arcs=[("o", "a", "b")]))
    table = faces(doc)
    (dome,), (base,) = by_surface(table, "sphere"), by_surface(table, "plane")
    doc.update(materials=[dict(id="mat1", name="M", thermal_conductivity=100.0, young_modulus=7e10, poisson_ratio=0.3)],
               bodies=[dict(body="body3", material="mat1")],
               conditions=[dict(id="bc1", kind="fixed", unresolved=[], faces=[base["reference"]]),
                           dict(id="bc2", kind="pressure", pa=1e6, unresolved=[], faces=[dome["reference"]])])
    entries = {}
    for shape in (None, "curved"):
        study = dict(id="study1", name="S", kind="structural", **({} if shape is None else dict(element_order=2, element_shape=shape)))
        reply = client.post(URL, json=dict(doc=dict(doc, studies=[study]), study="study1", h_mm=2.0, curve_tolerance_mm=0.5)).json()
        assert reply["ok"], reply
        final, _ = wait(client, reply["run"], seconds=300)
        assert final["status"] == "done", final
        e = entries[shape] = final["amounts"]["net_force"]["bc2"]
        assert "bc2" not in final["amounts"].get("conditions", {})                      # a curved face has no area entry
        assert e["asked_vector"] == pytest.approx([0, -math.pi * R * R, 0], abs=1e-9)    # 1 MPa on 78.5 mm², pushing down
        assert e["applied_vector"] == pytest.approx(final["record"]["values"]["loads_n"]["bc2"], rel=1e-9, abs=1e-9)
        assert e["off_of"] == "asked" and e["faces"] == [dome["reference"]]
    assert entries[None]["differs"] is True and 0.01 < entries[None]["off"] / entries[None]["asked"] < 0.1
    assert entries["curved"]["off"] < 0.1 * entries[None]["off"]


def test_an_imported_part_whose_loops_run_both_ways_has_every_face_outward():
    """NIST CTC-01 rd (tests/simcase/data/cad_step/nist): 76 of its 139 faces keep their loops round the inward normal
    (measured on the kernel's own loops). Each face's vector area still points out of the material: a plane face's is
    its area along its normal, every face's agrees in sign with the mesh's outward triangles, and they add up to
    nothing."""
    needs_worker()
    import test_cad_part_runner as runner
    from fastapi.testclient import TestClient
    from simcase.studio import app, cad_amounts, cad_heat, cad_mesh
    name = "nist_ctc_01_asme1_rd.stp"
    text = (Path(__file__).parent / "data" / "cad_step" / "nist" / name).read_bytes().decode("latin-1")
    listed = TestClient(app).post("/api/model3d/cad/step-list", json={"name": name, "text": text}).json()
    chosen = [{"item": s["item"], "occurrence": s["occurrence"]} for s in listed["solids"] if s.get("closed")][:1]
    blank = runner.driver("read", doc={"format": "openphysics-cad", "version": 7, "name": "c", "unit": "mm", "next_id": 1,
                                       "files": [], "workplanes": [], "commands": [], "materials": [], "bodies": [],
                                       "interfaces": [], "conditions": []})["doc"]
    doc = cad_replay.upgrade(runner.driver("add_import", doc=blank, name=name, text=text, solids=chosen)["doc"])["document"]
    table = faces(doc)
    assert len(table) == 139
    for f in table:
        if f["surface"] == "plane":
            assert np.linalg.norm(f["vector"]) == pytest.approx(f["area_mm2"], rel=1e-9)
    part = next(c["body"] for c in doc["commands"] if "body" in c)
    plane = next(f["reference"] for f in table if f["surface"] == "plane")
    doc = dict(doc, materials=[dict(id="mat1", name="M", thermal_conductivity=50.0)], bodies=[dict(body=part, material="mat1")],
               conditions=[dict(id="bc1", kind="fixed_temperature", kelvin=300.0, unresolved=[], faces=[plane])])
    checked = cad_heat.check(doc, 46.5, cad_heat.ABSENT, cad_heat.ABSENT, None)
    built = cad_mesh.mesh(dict(checked["prepared"], doc=checked["model"]), jobs=type("J", (), dict(
        claim_slot=lambda self, o: True, release_slot=lambda self, o: None))())
    assert built["ok"], built
    meshed = cad_amounts._meshed_vectors(dict(nodes_m=built["volume_mesh"]["nodes_m"],
                                              boundary_faces=built["volume_mesh"]["boundary_faces"]))
    rows = {f["reference"]: f for f in checked["prepared"]["solid"]["bodies"][0]["face_table"]}
    counted = 0
    for ref, m in meshed.items():
        v = np.array(rows[ref]["vector_area_mm2"])
        if np.linalg.norm(v) > 1e-6 * rows[ref]["area_mm2"]:
            assert v @ m > 0, ref
            counted += 1
    assert counted > 100
