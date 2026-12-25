# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A `mesh_size` condition's size divides its curved face too (cad_document_v16.md section 23): the face, its edges, a
contact it lies in, and the curved faces beside it, whose triangles grow from the shared edge. The worker's own replies, and a
study across a sized contact, which needs the compiled mesher too; without what they need the tests are skipped, not passed."""
import base64
import json
import os
import subprocess
import time

import numpy as np
import pytest
import cad_enclosure_docs as E
import cad_worker

from simcase.studio import cad_study

W, H, T, R = 60.0, 40.0, 20.0, 6.0
WALL = "body3/hole12/sketch10/wall/p11"


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def document(*more, sizes=()):
    """A plate with a through hole of radius R at its middle (body3), more commands, and one condition a (size, faces)."""
    commands = [E.rect("sketch1", "XY", 0, 0, W, H, "a"), E.ext("extrude2", "sketch1", "body3", "new", T),
                {"op": "sketch", "id": "sketch10", "plane": "wp4", "points": [{"id": "p11", "xy": [W / 2, H / 2]}], "lines": [], "arcs": [],
                 "circles": [], "constraints": [{"id": "px", "kind": "coordinate", "point": "p11", "axis": "x", "value": W / 2},
                                                {"id": "py", "kind": "coordinate", "point": "p11", "axis": "y", "value": H / 2}]},
                {"op": "hole", "id": "hole12", "sketch": "sketch10", "body": "body3", "diameter": 2 * R, "depth": "through"}]
    return {"format": "openphysics-cad", "version": 16, "name": "sizes", "unit": "mm", "next_id": 200, "files": [],
            "workplanes": [{"id": "wp4", "on_face": "body3/extrude2/sketch1/end", "offset": 0}],
            "commands": commands + list(more), "materials": [], "bodies": [], "interfaces": [], "studies": [],
            "conditions": [{"id": f"mesh_size{90 + k}", "kind": "mesh_size", "size": size, "faces": list(faces), "unresolved": []}
                           for k, (size, faces) in enumerate(sizes)]}


def ask(worker, doc, h=8, cache=None):
    env = {k: v for k, v in os.environ.items() if not k.startswith("OPENPHYSICS_CAD")}
    if cache:
        env["OPENPHYSICS_CAD_STEP_CACHE"] = str(cache)
    out = subprocess.run([worker, "--plc", f"--h-mm={h}"], input=json.dumps(doc).encode(), capture_output=True, timeout=300, env=env)
    return out.stdout


def triangles(reply):
    """Each curved face's triangles' (longest side, smallest angle), by the facets' tag."""
    assert reply.get("ok") is not False, reply
    points, out = np.array(reply["plc"]["vertices_mm"]), {}
    for loops, tag in zip(reply["plc"]["facets"], reply["plc"]["tags"], strict=True):
        if len(loops) == 1 and len(loops[0]) == 3:
            p = points[loops[0]]
            sides = np.linalg.norm(p - np.roll(p, -1, 0), axis=1)
            a, b, c = sorted(sides)
            out.setdefault(tag, []).append((c, np.degrees(np.arccos(np.clip((b * b + c * c - a * a) / (2 * b * c), -1, 1)))))
    return {tag: np.array(rows) for tag, rows in out.items()}


def fillet(radius):
    """The hole's upper edge rounded: a torus that meets the wall along a circle."""
    return {"op": "fillet", "id": "fillet50", "body": "body3", "radius": radius,
            "edges": [{"id": "e51", "faces": ["body3/extrude2/sketch1/end", WALL]}]}


def shaft():
    """A round bar in the hole and out of its upper end (body67)."""
    return [E.circle("sketch60", "XY", W / 2, H / 2, R, "c"), E.ext("extrude66", "sketch60", "body67", "new", T + 10)]


def test_the_face_is_divided_to_its_size_and_a_size_the_tolerance_already_gives_changes_nothing(worker):
    plain = ask(worker, document())
    count = len(triangles(json.loads(plain))[WALL])
    # 0.1 mm of curve tolerance alone: sqrt(8 R 0.1) = 2.19 mm
    assert ask(worker, document(sizes=[(3, [WALL])])) == plain
    for size in (1.5, 0.75):
        found = triangles(json.loads(ask(worker, document(sizes=[(size, [WALL])]))))[WALL]
        assert found[:, 0].max() <= size * (1 + 1e-9)
        assert found[:, 1].min() > 25
        # the area 2 pi R T over an equilateral triangle's of side `size` is the least; the lattice stays within twice that
        least = 2 * np.pi * R * T / (3 ** 0.5 / 4 * size ** 2)
        assert max(count, 0.99 * least) < len(found) < 2 * least


def test_the_wall_under_a_rounded_edge_grows_from_it(worker):
    doc = document(fillet(3))
    torus = next(tag for tag in triangles(json.loads(ask(worker, doc, 10))) if "fillet50" in tag)
    doc["conditions"] = document(sizes=[(0.25, [torus])])["conditions"]
    found = triangles(json.loads(ask(worker, doc, 10)))
    assert found[torus][:, 0].max() <= 0.25 * (1 + 1e-9)
    assert found[WALL][:, 1].min() > 15        # 3.6 degrees when the wall is fanned out from the shared edge
    assert found[WALL][:, 0].max() > 1.5       # and it is not divided to the size all over


def test_a_contact_has_the_smaller_size_whichever_body_has_it(worker):
    bar = "body67/extrude66/sketch60/side/crim"
    contact = "~body3|body67"
    counts = {}
    for name, sizes in dict(none=[], hole=[(1, [WALL])], bar=[(1, [bar])], both=[(2, [WALL]), (1, [bar])]).items():
        found = triangles(json.loads(ask(worker, document(*shaft(), sizes=sizes))))
        counts[name] = len(found[contact])
        assert min(rows[:, 1].min() for rows in found.values()) > 15
        if sizes:
            assert found[contact][:, 0].max() <= 1 + 1e-9
    assert counts["hole"] == counts["bar"] == counts["both"] > 2 * counts["none"]


def test_an_edge_of_a_sized_planar_face_is_sampled_once_for_both_bodies(worker):
    """The size is on the plate's top alone; the hole's rim there is the bar's too, whose faces have none."""
    found = triangles(json.loads(ask(worker, document(*shaft(), sizes=[(1, ["body3/extrude2/sketch1/end"])]))))
    assert min(rows[:, 1].min() for rows in found.values()) > 25     # 5.8 degrees with the rim sampled twice


def test_a_size_far_too_small_is_refused_before_sampling(worker):
    for size in (R / 1000, 1e-5):
        started = time.perf_counter()
        reply = json.loads(ask(worker, document(sizes=[(size, [WALL])])))
        assert time.perf_counter() - started < 20
        assert (reply["code"], reply["params"]["reason"]) == ("CAD_MESH_UNSUPPORTED", "triangles")
        least = 2 * np.pi * R * T / (3 ** 0.5 / 4 * size ** 2)
        assert reply["params"]["triangles"] == pytest.approx(least, rel=1e-3) and reply["params"]["limit"] == 300_000
        assert reply["params"]["conditions"] == ["mesh_size90"]


def test_the_refusal_names_the_conditions_to_make_larger(worker):
    """The fewest without which the others' curved faces fit the limit: not one on a planar face, nor one that needs little."""
    end = "body3/extrude2/sketch1/end"
    shaft_wall = "body67/extrude66/sketch60/side/crim"
    names = {f["reference"] for b in json.loads(ask(worker, document(*shaft())))["bodies"] for f in b["face_table"]}
    assert {end, shaft_wall, WALL} <= names
    asked = lambda *sizes: json.loads(ask(worker, document(*shaft(), sizes=sizes)))["params"]        # noqa: E731
    assert asked((1e-3, [end]), (R / 1000, [WALL]), (3, [shaft_wall]))["conditions"] == ["mesh_size91"]
    # the shaft's wall lies in the hole: the smaller size counts there, whichever face it is given to
    assert asked((1, [WALL]), (R / 1000, [shaft_wall]))["conditions"] == ["mesh_size91"]
    # each alone passes the limit: both have to be larger, in the document's order
    more = [E.circle("sketch70", "XY", W / 6, H / 6, R / 4, "d"), E.ext("extrude76", "sketch70", "body3", "join", 3 * T)]
    doc = document(*more, sizes=[(R / 1000, [WALL]), (1, [end]), (R / 1100, ["body3/extrude76/sketch70/side/drim"])])
    assert json.loads(ask(worker, doc))["params"]["conditions"] == ["mesh_size90", "mesh_size92"]


def test_a_kept_reply_is_never_another_size_s(worker, tmp_path):
    sizes = [[], [(1.5, [WALL])], [(0.75, [WALL])], [(1.5, ["body3/extrude2/sketch1/end"])]]
    fresh = [ask(worker, document(sizes=s)) for s in sizes]
    assert len(set(fresh)) == len(fresh)
    for _ in range(2):
        assert [ask(worker, document(sizes=s), cache=tmp_path) for s in sizes] == fresh
    # how the faces are grouped does not matter: the same kept entry
    kept = {p.name for p in tmp_path.iterdir() if p.name.endswith(".plc.json")}
    assert len(kept) == len(sizes)
    top = "body3/extrude2/sketch1/end"
    one, two = document(sizes=[(1.5, [WALL, top])]), document(sizes=[(1.5, [top]), (1.5, [WALL])])
    assert ask(worker, one, cache=tmp_path) == ask(worker, two, cache=tmp_path)
    assert len([p for p in tmp_path.iterdir() if p.name.endswith(".plc.json")]) == len(sizes) + 1


def test_an_instance_s_face_has_its_size_and_the_other_instance_s_does_not(worker):
    part = document()
    keys = ("workplanes", "commands", "files")
    doc = {"format": "openphysics-cad", "version": 16, "kind": "assembly", "name": "two", "unit": "mm", "next_id": 300,
           "parts": [dict({k: part[k] for k in keys}, id="partdef201", name="plate", next_id=200)],
           "instances": [{"id": "inst202", "part": "partdef201"},
                         {"id": "inst203", "part": "partdef201", "placement": {"translation": [100, 0, 0]}}],
           "constraints": [{"id": f"ac{k}", "kind": "fixed", "instance": f"inst{k - 3}"} for k in (205, 206)], "materials": [], "bodies": [], "interfaces": [], "studies": [],
           "conditions": [{"id": "mesh_size204", "kind": "mesh_size", "size": 1, "faces": [f"inst203:{WALL}"], "unresolved": []}]}
    found = triangles(json.loads(ask(worker, doc)))
    assert found[f"inst203:{WALL}"][:, 0].max() <= 1 + 1e-9 < found[f"inst202:{WALL}"][:, 0].max()


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


def unpack(text, dtype, width):
    return np.frombuffer(base64.b64decode(text), dtype=dtype).reshape(-1, width)


@pytest.mark.parametrize("extra", [{}, {"element_order": 2}], ids=["order 1", "order 2"])
def test_a_bar_in_tension_across_a_sized_contact_is_exact(worker, monkeypatch, extra):
    """A plug fills the hole, bonded, of the plate's material, and only the plug's round face has a size: pulled along x, the
    displacement is linear to rounding, which a node of one body without its partner on the other would break, and the volumes
    leave no gap."""
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", worker)
    young, poisson, force = 7e10, 0.33, 1000.0
    doc = document(E.circle("sketch60", "XY", W / 2, H / 2, R, "c"), E.ext("extrude66", "sketch60", "body67", "new", T),
                   sizes=[(1.5, ["body67/extrude66/sketch60/side/crim"])])
    plain = json.loads(ask(worker, dict(doc, conditions=[]), 10))
    sized = triangles(json.loads(ask(worker, doc, 10)))
    assert len(sized["~body3|body67"]) > 1.5 * len(triangles(plain)["~body3|body67"])
    planes = [f for b in plain["bodies"] for f in b["face_table"] if f["surface"] == "plane"]
    held = [[f["reference"] for f in planes if abs(f["centroid_mm"][k]) < 1e-9] for k in range(3)]
    pulled = [f["reference"] for f in planes if abs(f["centroid_mm"][0] - W) < 1e-9]
    doc.update(materials=[{"id": "mat101", "name": "A", "thermal_conductivity": 10.0, "young_modulus": young, "poisson_ratio": poisson}],
               bodies=[{"body": b, "material": "mat101"} for b in ("body3", "body67")],
               conditions=doc["conditions"]
               + [{"id": f"bc{102 + k}", "kind": "displacement", "d" + "xyz"[k]: 0, "faces": held[k], "unresolved": []} for k in range(3)]
               + [{"id": "bc105", "kind": "force", "fx": force, "fy": 0.0, "fz": 0.0, "faces": pulled, "unresolved": []}],
               studies=[{"id": "study106", "name": "Pull", "kind": "structural", **extra}])
    reply = cad_study.run(doc, "study106", 10.0, None, jobs=Jobs())
    assert reply["ok"], reply
    field = reply["record"]["field"]
    nodes = unpack(field["nodes_m"], "<f8", 3)
    count = len(nodes)
    moved = unpack(field["displacement_m"], "<f8", 3)
    if "quadratic_edges" in field and len(moved) != count:
        nodes = np.vstack([nodes, nodes[unpack(field["quadratic_edges"], "<u4", 2).astype(int)].mean(axis=1)])
    assert len(moved) == len(nodes)
    strain = force / (young * H * T * 1e-6)
    exact = nodes * np.array([strain, -poisson * strain, -poisson * strain])
    assert np.abs(moved - exact).max() <= 1e-9 * np.abs(exact).max()
    p = nodes[unpack(field["tetrahedra"], "<u4", 4).astype(int)]
    volume = np.abs(np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])).sum() / 6
    assert volume == pytest.approx(W * H * T * 1e-9, rel=1e-9)
