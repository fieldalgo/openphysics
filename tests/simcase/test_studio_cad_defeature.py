# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""`defeature` (cad_document_v16.md section 5.2) on plates whose volumes follow from their construction.

A 60 x 40 x 5 mm plate carries through holes of 2, 3 and 6 mm, a blind hole of 4 mm (3 mm deep, flat
floor), fillets of radius 1 and 2 mm on two vertical edges and a 1 mm chamfer on a third. Each removal
puts back an exact volume: a hole of diameter d and depth h gives back pi d^2 h / 4, a fillet of radius
r on a 5 mm edge (1 - pi/4) r^2 5, the chamfer 5/2. The sizes reach some features and not others, so
the reply's groups, the faces that remain and the volume after are all known in closed form.

The tests need the CAD worker; without it they are skipped, not passed.
"""
import copy
import json
import math
import subprocess

import pytest
import cad_worker

from simcase.studio import cad_replay

W, H, T = 60, 40, 5
#: (x, y, diameter, depth): three through holes and one blind hole
HOLES = [(10, 10, 2, "through"), (25, 10, 3, "through"), (40, 10, 4, 3), (45, 28, 6, "through")]
#: (side, side, radius) of the vertical edge between the two sides
FILLETS = [("right", "top", 1), ("top", "left", 2)]
CHAMFERS = [("left", "bottom", 1)]
#: the exact volume of the plate as built (the chamfer takes a right triangle of legs 1 on a 5 mm edge)
BUILT = (W * H * T - math.pi / 4 * (2 ** 2 + 3 ** 2 + 6 ** 2) * T - math.pi / 4 * 4 ** 2 * 3
         - (1 - math.pi / 4) * (1 ** 2 + 2 ** 2) * T - 0.5 * T)
#: the volume once the holes to 4 mm, the fillets to 1.5 mm and the chamfers to 1.5 mm are gone
DEFEATURED = W * H * T - math.pi / 4 * 6 ** 2 * T - (1 - math.pi / 4) * 2 ** 2 * T
#: a volume to within the kernel's exact measurement on these analytic faces
EXACT = 1e-6


def sketch(sid, points, circles=()):
    constraints = [c for pid, (x, y) in points.items() for c in (
        {"id": f"{pid}-x", "kind": "coordinate", "point": pid, "axis": "x", "value": x},
        {"id": f"{pid}-y", "kind": "coordinate", "point": pid, "axis": "y", "value": y})]
    constraints += [{"id": f"{cid}-d", "kind": "diameter", "curve": cid, "value": 2 * r} for cid, _, r in circles]
    return {"op": "sketch", "id": sid, "plane": "wp4", "points": [{"id": p, "xy": list(xy)} for p, xy in points.items()],
            "lines": [], "arcs": [], "circles": [{"id": cid, "center": c, "r": r} for cid, c, r in circles],
            "constraints": constraints}


def edge(eid, a, b):
    return [{"id": eid, "faces": [f"body3/extrude2/sketch1/side/{a}", f"body3/extrude2/sketch1/side/{b}"]}]


def plate(holes=HOLES, fillets=FILLETS, chamfers=CHAMFERS, extra=()):
    """A version 16 part document of the plate (body3) with its features; its next free number."""
    commands = [
        {"op": "sketch", "id": "sketch1", "plane": "XY",
         "points": [{"id": "a", "xy": [0, 0]}, {"id": "b", "xy": [W, 0]}, {"id": "c", "xy": [W, H]}, {"id": "d", "xy": [0, H]}],
         "lines": [{"id": "bottom", "start": "a", "end": "b"}, {"id": "right", "start": "b", "end": "c"},
                   {"id": "top", "start": "c", "end": "d"}, {"id": "left", "start": "d", "end": "a"}],
         "arcs": [], "circles": [],
         "constraints": [{"id": "a-x", "kind": "coordinate", "point": "a", "axis": "x", "value": 0},
                         {"id": "a-y", "kind": "coordinate", "point": "a", "axis": "y", "value": 0},
                         {"id": "align-bottom", "kind": "horizontal", "line": "bottom"},
                         {"id": "align-right", "kind": "vertical", "line": "right"},
                         {"id": "align-top", "kind": "horizontal", "line": "top"},
                         {"id": "align-left", "kind": "vertical", "line": "left"},
                         {"id": "width", "kind": "length", "line": "bottom", "value": W},
                         {"id": "height", "kind": "length", "line": "right", "value": H}]},
        {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new", "depth": T, "flip": False},
    ]
    n = 10
    for x, y, d, depth in holes:
        commands.append(sketch(f"sketch{n}", {f"p{n}": (x, y)}))
        commands.append({"op": "hole", "id": f"hole{n + 1}", "sketch": f"sketch{n}", "body": "body3", "diameter": d, "depth": depth})
        n += 2
    for a, b, r in fillets:
        commands.append({"op": "fillet", "id": f"fillet{n}", "body": "body3", "radius": r, "edges": edge(f"e{n + 1}", a, b)})
        n += 2
    for a, b, d in chamfers:
        commands.append({"op": "chamfer", "id": f"chamfer{n}", "body": "body3", "distance": d, "edges": edge(f"e{n + 1}", a, b)})
        n += 2
    commands += [copy.deepcopy(c) for c in extra]
    doc = {"format": "openphysics-cad", "version": 8, "name": "Defeature plate", "unit": "mm", "next_id": n + 20,
           "files": [], "workplanes": [{"id": "wp4", "on_face": "body3/extrude2/sketch1/end", "offset": 0}],
           "commands": commands, "materials": [], "bodies": [], "interfaces": [], "conditions": []}
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    current = upgraded["document"]
    assert current["version"] == cad_replay.DOCUMENT_VERSION
    current["next_id"] = n + 20
    return current, n


def defeature(doc, n, **keys):
    """The reply of `doc` with one defeature of body3 appended (command index len(commands))."""
    doc = copy.deepcopy(doc)
    doc["commands"].append({"op": "defeature", "id": f"defeature{n}", "body": "body3", **keys})
    return cad_replay.replay(doc)


def defeature_direct(doc, n, env, **keys):
    """The worker's own reply to `doc` with one defeature of body3 appended, the worker run directly with `env` added
    to the environment (a variable the server never passes on, cad_replay.WORKER_TEST_ONLY_ENV)."""
    doc = copy.deepcopy(doc)
    doc["commands"].append({"op": "defeature", "id": f"defeature{n}", "body": "body3", **keys})
    raw, refused = cad_replay._encoded(doc)
    assert refused is None
    job = subprocess.run([cad_worker.worker_path()], input=raw, capture_output=True, check=True, timeout=600,
                         env={**cad_replay.worker_env(cad_replay.time_limit(doc)), **env})
    return json.loads(job.stdout)


@pytest.fixture(scope="module")
def built():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    return plate()


def body(reply):
    assert reply["ok"], reply
    (b,) = reply["bodies"]
    return b


def references(b):
    return {row["reference"] for row in b["face_table"] if row["reference"]}


def test_the_plate_has_its_constructed_volume(built):
    doc, _ = built
    assert body(cad_replay.replay(doc))["measure"]["volume"] == pytest.approx(BUILT, abs=EXACT)


def test_small_holes_fillets_and_chamfers_go_and_the_volume_is_exact(built):
    doc, n = built
    b = body(defeature(doc, n, holes_mm=4, fillets_mm=1.5, chamfers_mm=1.5))
    (done,) = b["defeatures"]
    # the groups in face order of their first face: the 6 mm hole and the 2 mm fillet are not found
    assert done["groups"] == [
        {"group": 0, "kind": "hole", "size_mm": 4.0, "kept": False,
         "faces": ["body3/hole15/sketch14/wall/p14", "body3/hole15/sketch14/floor/p14"]},
        {"group": 1, "kind": "hole", "size_mm": 3.0, "kept": False, "faces": ["body3/hole13/sketch12/wall/p12"]},
        {"group": 2, "kind": "hole", "size_mm": 2.0, "kept": False, "faces": ["body3/hole11/sketch10/wall/p10"]},
        {"group": 3, "kind": "fillet", "size_mm": 1.0, "kept": False, "faces": ["body3/fillet18/round/e19"]},
        # a chamfer's size is its width across, between its two long edges: a 1 mm chamfer is sqrt(2) wide
        {"group": 4, "kind": "chamfer", "size_mm": pytest.approx(math.sqrt(2), abs=1e-12), "kept": False,
         "faces": ["body3/chamfer22/bevel/e23"]},
    ]
    assert done["id"] == f"defeature{n}"
    assert done["params"] == {"tangent_deg": 0.5, "axis_point": 0.5}
    assert b["measure"]["volume"] == pytest.approx(DEFEATURED, abs=EXACT)
    # the neighbours keep their references; the removed faces lose theirs, the larger features stay
    names = references(b)
    assert {"body3/extrude2/sketch1/end", "body3/extrude2/sketch1/side/left", "body3/extrude2/sketch1/side/bottom",
            "body3/hole17/sketch16/wall/p16", "body3/fillet20/round/e21"} <= names
    assert not any("hole11" in r or "hole13" in r or "hole15" in r or "fillet18" in r or "chamfer22" in r for r in names)
    assert b["measure"]["faces"] == 8


def test_a_kept_group_stays_whole(built):
    doc, n = built
    # naming the blind hole's floor keeps its wall too
    b = body(defeature(doc, n, holes_mm=4, keep=["body3/hole15/sketch14/floor/p14"]))
    (done,) = b["defeatures"]
    assert [(g["group"], g["size_mm"], g["kept"]) for g in done["groups"]] == [(0, 4.0, True), (1, 3.0, False), (2, 2.0, False)]
    assert b["measure"]["volume"] == pytest.approx(BUILT + math.pi / 4 * (2 ** 2 + 3 ** 2) * T, abs=EXACT)
    assert {"body3/hole15/sketch14/wall/p14", "body3/hole15/sketch14/floor/p14"} <= references(b)


def test_nothing_found_is_not_refused(built):
    doc, n = built
    b = body(defeature(doc, n, holes_mm=1.5, fillets_mm=0.5))
    assert b["defeatures"] == [{"id": f"defeature{n}", "groups": [], "params": {"tangent_deg": 0.5, "axis_point": 0.5}}]
    assert b["measure"]["volume"] == pytest.approx(BUILT, abs=EXACT)


def test_the_same_body_and_sizes_give_the_same_groups(built):
    doc, n = built
    first = body(defeature(doc, n, holes_mm=4, fillets_mm=1.5, chamfers_mm=1.5))["defeatures"]
    assert body(defeature(doc, n, holes_mm=4, fillets_mm=1.5, chamfers_mm=1.5))["defeatures"] == first


def test_a_boss_is_not_a_hole(built):
    # a 4 mm boss, 3 mm high, on the top of a plate with one 2 mm through hole
    doc, n = plate(holes=[(10, 10, 2, "through")], fillets=[], chamfers=[], extra=[
        sketch("sketch40", {"bc": (40, 20)}, circles=[("rim", "bc", 2)]),
        {"op": "extrude", "id": "extrude41", "sketch": "sketch40", "body": "body3", "operation": "join", "depth": 3, "flip": False}])
    doc["next_id"] = 60
    b = body(defeature(doc, 50, holes_mm=10))
    (done,) = b["defeatures"]
    assert [(g["kind"], g["size_mm"], g["faces"]) for g in done["groups"]] == [("hole", 2.0, ["body3/hole11/sketch10/wall/p10"])]
    assert b["measure"]["volume"] == pytest.approx(W * H * T + math.pi * 2 ** 2 * 3, abs=EXACT)


def test_every_group_the_kernel_cannot_remove_is_named_and_keeping_them_lets_the_rest_go(built):
    # plain through holes of 2, 2.5 and 3 mm, and a 4 mm one with a 0.5 mm chamfer at its mouth, whose
    # wall alone cannot be deleted (the kernel will not close a gap beside the cone): the four together
    # are refused, so the worker halves them on the body as it goes and names the one that fails
    doc, n = plate(holes=[(10, 10, 2, "through"), (20, 20, 4, "through"), (35, 10, 2.5, "through"), (45, 30, 3, "through")],
                   fillets=[], chamfers=[], extra=[
        {"op": "chamfer", "id": "chamfer40", "body": "body3", "distance": 0.5,
         "edges": [{"id": "e41", "faces": ["body3/hole13/sketch12/wall/p12", "body3/extrude2/sketch1/end"]}]}])
    doc["next_id"] = 60
    reply = defeature(doc, 50, holes_mm=5)
    assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_DEFEATURE", f"/commands/{len(doc['commands'])}")
    params = reply["params"]
    assert (params["reason"], params["complete"]) == ("kernel", True)
    assert params["message"]
    (failed,) = params["failed"]
    assert (failed["kind"], failed["size_mm"], failed["faces"]) == ("hole", 4.0, ["body3/hole13/sketch12/wall/p12"])
    assert failed["message"] and isinstance(failed["group"], int)
    # the failed group kept, the rest goes: the three plain holes' volume comes back exactly
    before = body(cad_replay.replay(doc))["measure"]["volume"]
    b = body(defeature(doc, 50, holes_mm=5, keep=["body3/hole13/sketch12/wall/p12"]))
    (done,) = b["defeatures"]
    assert [(g["size_mm"], g["kept"]) for g in sorted(done["groups"], key=lambda g: g["size_mm"])] == [
        (2.0, False), (2.5, False), (3.0, False), (4.0, True)]
    assert b["measure"]["volume"] == pytest.approx(before + math.pi * (1 ** 2 + 1.25 ** 2 + 1.5 ** 2) * T, abs=EXACT)
    assert "body3/hole13/sketch12/wall/p12" in references(b)


def test_the_outer_wall_of_a_ring_part_is_not_a_hole(built):
    # a 20 mm disc, 5 mm thick, with a 6 mm bore: the point halfway along the outer wall's axis lies in
    # the bore, outside the body, yet the material is inside that wall; only the bore is a hole
    doc = {"format": "openphysics-cad", "version": 8, "name": "Ring part", "unit": "mm", "next_id": 40, "files": [],
           "workplanes": [{"id": "wp4", "on_face": "body3/extrude2/sketch1/end", "offset": 0}],
           "commands": [
               {"op": "sketch", "id": "sketch1", "plane": "XY", "points": [{"id": "o", "xy": [0, 0]}], "lines": [], "arcs": [],
                "circles": [{"id": "rim", "center": "o", "r": 10}],
                "constraints": [{"id": "origin", "kind": "origin", "point": "o"},
                                {"id": "dia", "kind": "diameter", "curve": "rim", "value": 20}]},
               {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new", "depth": T, "flip": False},
               sketch("sketch10", {"p10": (0, 0)}),
               {"op": "hole", "id": "hole11", "sketch": "sketch10", "body": "body3", "diameter": 6, "depth": "through"}],
           "materials": [], "bodies": [], "interfaces": [], "conditions": []}
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    doc = upgraded["document"]
    doc["next_id"] = 40
    b = body(defeature(doc, 30, holes_mm=25))
    (done,) = b["defeatures"]
    assert [(g["kind"], g["size_mm"], g["faces"]) for g in done["groups"]] == [("hole", 6.0, ["body3/hole11/sketch10/wall/p10"])]
    assert b["measure"]["volume"] == pytest.approx(math.pi * 10 ** 2 * T, abs=EXACT)


def test_a_size_above_the_box_diagonal_is_out_of_range(built):
    doc, n = built
    diagonal = math.sqrt(W ** 2 + H ** 2 + T ** 2)
    reply = defeature(doc, n, holes_mm=4, fillets_mm=diagonal * 1.001)
    index = len(doc["commands"])
    assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_RANGE", f"/commands/{index}/fillets_mm")
    (done,) = body(defeature(doc, n, holes_mm=diagonal))["defeatures"]
    assert sorted(g["size_mm"] for g in done["groups"] if not g["kept"]) == pytest.approx([2, 3, 4, 6], abs=1e-9)


def test_more_than_500_faces_are_refused():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    # 24 holes of 0.5 mm in a column, repeated 21 times: 504 hole walls on an 84 x 96 x 2 plate
    nx, ny = 21, 24
    column = sketch("sketch10", {f"q{j}": (1, 1 + 4 * j) for j in range(ny)})
    doc, n = plate(holes=[], fillets=[], chamfers=[], extra=[
        column,
        {"op": "hole", "id": "hole11", "sketch": "sketch10", "body": "body3", "diameter": 0.5, "depth": "through"},
        {"op": "pattern", "id": "pattern12", "body": "body3", "features": ["hole11"], "kind": "linear",
         "direction": {"plane": "XY", "axis": "x", "flip": False}, "spacing": 4, "count": nx}])
    doc["commands"][0]["constraints"][-2]["value"] = 4 * nx
    doc["commands"][0]["constraints"][-1]["value"] = 4 * ny
    doc["commands"][0]["points"][1]["xy"] = [4 * nx, 0]
    doc["commands"][0]["points"][2]["xy"] = [4 * nx, 4 * ny]
    doc["commands"][0]["points"][3]["xy"] = [0, 4 * ny]
    doc["commands"][1]["depth"] = 2
    doc["next_id"] = 40
    reply = defeature(doc, 30, holes_mm=0.5)
    assert reply == {"ok": False, "code": "CAD_DEFEATURE", "path": f"/commands/{len(doc['commands'])}",
                     "refused": "The defeature would remove 504 faces, more than the 500 one defeature removes.",
                     "params": {"reason": "too_many", "count": 504, "limit": 500}}


def chamfered_hole_plate():
    """Plain through holes of 2, 2.5 and 3 mm and a 4 mm one with a 0.5 mm chamfer at its mouth, whose wall alone
    the kernel cannot delete (the plate of the test above)."""
    doc, n = plate(holes=[(10, 10, 2, "through"), (20, 20, 4, "through"), (35, 10, 2.5, "through"), (45, 30, 3, "through")],
                   fillets=[], chamfers=[], extra=[
        {"op": "chamfer", "id": "chamfer40", "body": "body3", "distance": 0.5,
         "edges": [{"id": "e41", "faces": ["body3/hole13/sketch12/wall/p12", "body3/extrude2/sketch1/end"]}]}])
    doc["next_id"] = 60
    return doc


@pytest.mark.parametrize("calls", [0, 1, 2])
def test_out_of_time_the_refusal_names_the_groups_not_yet_decided(built, calls):
    # The removal stopped after `calls` kernel calls of its halving, as if its time had run out
    # (OPENPHYSICS_CAD_DEFEATURE_TEST_CALLS, for tests only). The groups it neither removed nor found failing are
    # `undecided`; keeping them and those in `failed` lets the rest go.
    doc = chamfered_hole_plate()
    # the server never passes the variable on (cad_replay.worker_env): the worker is run directly with it
    reply = defeature_direct(doc, 50, {"OPENPHYSICS_CAD_DEFEATURE_TEST_CALLS": str(calls)}, holes_mm=5)
    assert (reply["ok"], reply["code"]) == (False, "CAD_DEFEATURE"), reply
    params = reply["params"]
    assert (params["reason"], params["complete"]) == ("kernel", False)
    assert "0 of" not in reply["refused"] and "time ran out" in reply["refused"] and "undecided" in reply["refused"]
    undecided, failed = params["undecided"], params["failed"]
    assert all(sorted(g) == ["faces", "group", "kind", "size_mm"] for g in undecided)
    assert undecided and len(undecided) + len(failed) <= 4
    if calls == 0:
        assert (len(undecided), failed) == (4, [])
    keep = [f for g in undecided + failed for f in g["faces"]]
    b = body(defeature(doc, 50, holes_mm=5, keep=keep))
    (done,) = b["defeatures"]
    assert sum(g["kept"] for g in done["groups"]) == len(undecided) + len(failed)


def test_a_refusal_with_time_to_spare_has_no_undecided_groups(built):
    reply = defeature(chamfered_hole_plate(), 50, holes_mm=5)
    assert reply["params"]["complete"] is True and "undecided" not in reply["params"]


def test_a_clean_up_that_removes_faces_of_conditions_names_every_one(built):
    """cad_document_v16.md section 9: CAD_REF_UNRESOLVED gives `conditions`, every condition (in document order) with a
    face that no longer resolves, and those faces in the condition's order; a condition whose faces all remain is not
    named. Here the clean-up removes the 1 mm fillet and the 2 mm hole of a convection and the chamfer of a fixed
    temperature, of either kind at once (before, the first unresolved face was refused, by none of its names)."""
    doc, n = built
    doc = copy.deepcopy(doc)
    side = "body3/extrude2/sketch1/side/"
    doc["conditions"] = [
        {"id": "bc7", "kind": "convection", "coefficient": 10, "ambient_kelvin": 300, "unresolved": [],
         "faces": [side + "left", "body3/fillet18/round/e19", "body3/hole11/sketch10/wall/p10"]},
        {"id": "bc8", "kind": "fixed_temperature", "kelvin": 320, "unresolved": [], "faces": ["body3/chamfer22/bevel/e23"]},
        {"id": "bc9", "kind": "fixed_temperature", "kelvin": 300, "unresolved": [], "faces": [side + "bottom"]},
    ]
    reply = defeature(doc, n, holes_mm=4, fillets_mm=1.5, chamfers_mm=1.5)
    assert not reply["ok"]
    assert reply["code"] == "CAD_REF_UNRESOLVED", reply
    assert reply["params"]["conditions"] == [
        {"id": "bc7", "faces": ["body3/fillet18/round/e19", "body3/hole11/sketch10/wall/p10"]},
        {"id": "bc8", "faces": ["body3/chamfer22/bevel/e23"]},
    ]
    # the same conditions on the plate as built resolve
    assert body(cad_replay.replay(doc))["measure"]["volume"] == pytest.approx(BUILT, abs=EXACT)
