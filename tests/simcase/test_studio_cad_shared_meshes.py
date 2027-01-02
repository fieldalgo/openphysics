# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""An assembly's display meshes shared by the instances of one part definition body (cad_document_v17.md section 12).

The worker writes each part definition body's display mesh once, before any placement, in the reply's ``meshes``, and
on each body ``mesh_of`` and ``motion``. Studio moves each instance's copy itself, with the worker's arithmetic, so what
the page receives is what it received when the worker wrote every copy moved: the same display to the bit.

The first tests write replies as the worker writes them (compact JSON, keys sorted) and need no worker: a reply of
shared meshes gives the display and the bodies of the reply in which each body carries its own mesh, moved point by
point in plain Python floats in the worker's order (placement.rs ``Motion::point``, then ``v3``). The last ones run
the worker: its own moved face centroids are the server's arithmetic to the bit, on the system the test runs on (a
compiler that fused a multiply and an add would show here), and every instance of a part definition body names the
one mesh.
"""

import copy
import json
import math
from pathlib import Path
import subprocess

import numpy as np
import pytest

import cad_worker  # noqa: F401  (registers the worker skip)
from simcase.studio import cad_replay, cad_reply

HERE = Path(__file__).parent


def moved(p, m):
    """One point moved as placement.rs moves it: m[0][i] x + m[1][i] y + m[2][i] z + m[3][i], then + 0."""
    if m is None:
        return list(p)
    x, y, z = p
    return [m[0][i] * x + m[1][i] * y + m[2][i] * z + m[3][i] + 0.0 for i in range(3)]


def rotation(axis, degrees, t=(0.0, 0.0, 0.0)):
    """A 4 x 4 motion in the worker's layout (row 3 the translation), entries of an irrational rotation."""
    n = math.sqrt(sum(a * a for a in axis))
    x, y, z = (a / n for a in axis)
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    k = 1 - c
    r = [[c + x * x * k, y * x * k + z * s, z * x * k - y * s],
         [x * y * k - z * s, c + y * y * k, z * y * k + x * s],
         [x * z * k + y * s, y * z * k - x * s, c + z * z * k]]
    return [r[0] + [0.0], r[1] + [0.0], r[2] + [0.0], list(t) + [1.0]]


MOTIONS = [None, [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [12.5, -3.25, 1e-7, 1.0]],
           [[0.0, 1.0, 0.0, 0.0], [-1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 40.0, 0.0, 1.0]],
           rotation((1, 2, 3), 17.3, (60.0, 0.0, 0.0)), rotation((0.3, -1, 0.2), 241.7, (-80.0, -80.0, 30.0)),
           # negative zeros throughout: a product -0.0 summed with others stays -0.0 until the worker's + 0
           [[-1.0, -0.0, -0.0, 0.0], [-0.0, -1.0, -0.0, 0.0], [-0.0, -0.0, -1.0, 0.0], [-0.0, -0.0, -0.0, 1.0]]]


def definition(k, n=4):
    """The display mesh of a part definition body: a strip of squares, with awkward floats, zeros and a seam edge."""
    xs = [k * 0.7 + i * 1.1 + 1e-13 * k for i in range(n + 1)]
    vertices = [[x, y, -0.0 if y else 4.733165431326071e-30] for x in xs for y in (0.0, 2.5)]
    vertices[0] = [0.0, 0.0, 0.0]
    triangles, owners = [], []
    for i in range(n):
        a, b, c, d = 2 * i, 2 * i + 1, 2 * i + 2, 2 * i + 3
        triangles += [[a, c, b], [b, c, d]]
        owners += [i % 2, i % 2]
    edges = [[vertices[0], vertices[1]], [vertices[0], vertices[2], vertices[4]], [vertices[3]]]
    return dict(edge_faces=[[0, 1], [0], [1]], edges_mm=edges, owners=owners, triangles=triangles,
                vertices_mm=vertices)


def replies():
    """(shared, own): one assembly reply in the protocol 11 form and the same with each body's mesh moved in it."""
    definitions = [("partdef1", "body3", definition(0)), ("partdef1", "body4", definition(1, 3)),
                   ("partdef2", "body3", definition(2, 5))]
    shared, own = [], []
    for i, motion in enumerate(MOTIONS):
        for d, (part, body_id, mesh) in enumerate(definitions):
            if d == 2 and i % 2:
                continue                                  # partdef2 in fewer instances
            points = [moved(p, motion) for p in mesh["vertices_mm"]]
            lo = [min(p[a] for p in points) for a in range(3)]
            hi = [max(p[a] for p in points) for a in range(3)]
            table = [dict(area_mm2=1.0 + f, index=f, reference=f"inst{i}:{body_id}/f{f}", sources=[f"s/{f}"])
                     for f in range(2)]
            entry = dict(face_table=table, id=f"inst{i}:{body_id}", instance=f"inst{i}",
                         measure=dict(bbox=dict(max=hi, min=lo), faces=2), part=part, voids=0)
            shared.append(dict(entry, mesh_of=d, motion=motion))
            own.append(dict(copy.deepcopy(entry), mesh=dict(
                mesh, vertices_mm=points, edges_mm=[[moved(p, motion) for p in line] for line in mesh["edges_mm"]])))
    head = dict(contacts=[], kernel_commit=cad_replay.REVISION, ok=True, protocol=cad_replay.PROTOCOL, stage="solid")
    meshes = [dict(body=b, mesh=m, part=p) for p, b, m in definitions]
    return dict(head, bodies=shared, meshes=meshes), dict(head, bodies=own)


def written(reply):
    return json.dumps(reply, sort_keys=True, separators=(",", ":")).encode()


def shown(result):
    display = cad_replay._display(result)
    return display, result


@pytest.mark.parametrize("read", ["json", "arrays"])
def test_shared_meshes_give_the_display_and_bodies_of_moved_copies_to_the_bit(read):
    shared, own = replies()
    load = (lambda raw: json.loads(raw)) if read == "json" else cad_reply.loads
    got_display, got = shown(load(written(shared)))
    want_display, want = shown(load(written(own)))
    assert got_display == want_display                     # positions, edges and the rest, bytes included
    assert got == want                                     # no `meshes`, `mesh_of` or `motion` left to the page
    assert "meshes" not in got and not any({"mesh_of", "motion", "mesh"} & set(b) for b in got["bodies"])


def test_the_array_reading_takes_the_shared_meshes_once():
    shared, _ = replies()
    result = cad_reply.loads(written(shared))
    assert [type(m["mesh"]) for m in result["meshes"]] == [cad_reply.Mesh] * 3
    assert all(type(b["mesh_of"]) is int for b in result["bodies"])


def test_a_reply_of_both_forms_is_read_the_plain_way():
    shared, own = replies()
    both = dict(shared, bodies=[dict(b, mesh=definition(0)) for b in shared["bodies"]])
    assert cad_reply.loads(written(both)) is None          # the plain reading then refuses or reads it as written
    assert cad_reply.loads(written(own)) is not None


def pair(rotated=True):
    """The repository's assembly pair, with rotated instances and a second part definition of other values."""
    doc = json.loads((HERE / "data" / "cad_assembly_pair.json").read_text())
    if rotated:
        doc["instances"] += [
            {"id": "inst3", "part": "partdef1", "placement": {"translation": [0, 40, 0], "rotation": {"axis": [0, 0, 1], "angle": 90}}},
            {"id": "inst4", "part": "partdef1", "placement": {"translation": [60, 0, 0], "rotation": {"axis": [1, 2, 3], "angle": 17.3}}},
            {"id": "inst5", "part": "partdef2", "placement": {"translation": [-80, -80, 30], "rotation": {"axis": [-0.3, 1, -0.2], "angle": 118.3}}},
            {"id": "inst6", "part": "partdef2"}]
        variant = copy.deepcopy(doc["parts"][0])
        variant.update(id="partdef2", name="variant")
        for c in variant["commands"]:
            if c["op"] == "extrude":
                c["depth"] = c["depth"] * 2.5
        doc["parts"].append(variant)
        doc["constraints"] += [{"id": f"ac{30 + i}", "kind": "fixed", "instance": f"inst{i}"} for i in (3, 4, 5, 6)]
        doc["next_id"] = 60
    return doc


def worker_reply(doc):
    worker = cad_replay.worker_path()
    if not worker:
        pytest.skip("CAD worker required")
    done = subprocess.run([worker], input=json.dumps(doc).encode(), capture_output=True, timeout=600, check=True)
    reply = json.loads(done.stdout)
    assert reply["ok"], reply
    return reply


def test_each_part_definition_body_has_one_mesh_and_every_instance_names_it():
    reply = worker_reply(pair())
    assert reply["protocol"] == cad_replay.PROTOCOL == 12
    assert [(m["part"], m["body"]) for m in reply["meshes"]] == [("partdef1", "body3"), ("partdef2", "body3")]
    assert [(b["id"], b["mesh_of"]) for b in reply["bodies"]] == [
        ("inst1:body3", 0), ("inst2:body3", 0), ("inst3:body3", 0), ("inst4:body3", 0), ("inst5:body3", 1),
        ("inst6:body3", 1)]
    assert reply["bodies"][0]["motion"] is None and reply["bodies"][5]["motion"] is None
    assert reply["bodies"][1]["motion"] == [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 5, 1]]
    assert not any("mesh" in b for b in reply["bodies"])


def test_the_server_moves_points_as_the_worker_does_to_the_bit():
    # The worker moves each face centroid with Motion::point and v3, as it moved the display points before; the
    # unplaced instance of each definition gives the centroids before the placement.
    reply = worker_reply(pair())
    bodies = {b["id"]: b for b in reply["bodies"]}
    compared = 0
    for placed, unplaced in (("inst2:body3", "inst1:body3"), ("inst3:body3", "inst1:body3"),
                             ("inst4:body3", "inst1:body3"), ("inst5:body3", "inst6:body3")):
        before = np.array([row["centroid_mm"] for row in bodies[unplaced]["face_table"]], dtype=float)
        after = np.array([row["centroid_mm"] for row in bodies[placed]["face_table"]], dtype=float)
        server = cad_replay._moved(before, bodies[placed]["motion"])
        assert server.tobytes() == after.tobytes(), (placed, np.abs(server - after).max())
        compared += len(before)
    assert compared == 24


def test_the_replay_through_studio_reads_the_shared_meshes():
    if not cad_replay.worker_path():
        pytest.skip("CAD worker required")
    result = cad_replay.replay(pair())
    assert result["ok"], result
    assert "meshes" not in result and len(result["bodies"]) == 6
    assert not any({"mesh_of", "motion", "mesh"} & set(b) for b in result["bodies"])
    assert len(result["display"]["regions"]) == 6


def holed():
    """The pair's plate with a second body cut through it (consumed) and a third body of its own below it, placed
    three times: the definition keeps two of its three bodies, so an instance shows two."""
    doc = json.loads((HERE / "data" / "cad_assembly_pair.json").read_text())
    part = doc["parts"][0]

    def sketch(sid, corners):
        points = [(f"{sid}p{k}", xy) for k, xy in enumerate(corners)]
        return {"op": "sketch", "id": sid, "plane": "XY", "points": [{"id": p, "xy": xy} for p, xy in points],
                "lines": [{"id": f"{sid}l{k}", "start": points[k][0], "end": points[(k + 1) % 4][0]} for k in range(4)],
                "arcs": [], "circles": [],
                "constraints": [{"id": f"{p}{axis}", "kind": "coordinate", "point": p, "axis": axis, "value": xy[i]}
                                for p, xy in points for i, axis in enumerate("xy")]}

    part["commands"] += [
        sketch("sketch4", [[5, 3], [8, 3], [8, 6], [5, 6]]),
        {"op": "extrude", "id": "extrude5", "sketch": "sketch4", "body": "body6", "operation": "new", "depth": 5,
         "flip": False},
        {"op": "boolean", "id": "boolean7", "body": "body3", "operation": "cut", "tools": ["body6"]},
        sketch("sketch10", [[0, 0], [20, 0], [20, 10], [0, 10]]),
        {"op": "extrude", "id": "extrude8", "sketch": "sketch10", "body": "body9", "operation": "new", "depth": 3,
         "flip": True}]
    part["next_id"] = 11
    doc["instances"].append({"id": "inst3", "part": "partdef1",
                             "placement": {"translation": [0, 40, 0], "rotation": {"axis": [1, 2, 3], "angle": 17.3}}})
    doc["constraints"].append({"id": "ac30", "kind": "fixed", "instance": "inst3"})
    doc["next_id"] = 60
    return doc


def test_a_consumed_body_has_no_mesh_and_each_kept_body_has_one():
    reply = worker_reply(holed())
    assert [(m["part"], m["body"]) for m in reply["meshes"]] == [("partdef1", "body3"), ("partdef1", "body9")]
    assert [(b["id"], b["mesh_of"]) for b in reply["bodies"]] == [
        ("inst1:body3", 0), ("inst1:body9", 1), ("inst2:body3", 0), ("inst2:body9", 1), ("inst3:body3", 0),
        ("inst3:body9", 1)]
    bodies = {b["id"]: b for b in reply["bodies"]}
    for body in ("body3", "body9"):
        before = np.array([row["centroid_mm"] for row in bodies[f"inst1:{body}"]["face_table"]], dtype=float)
        for inst in ("inst2", "inst3"):
            placed = bodies[f"{inst}:{body}"]
            after = np.array([row["centroid_mm"] for row in placed["face_table"]], dtype=float)
            assert cad_replay._moved(before, placed["motion"]).tobytes() == after.tobytes(), (inst, body)
    result = cad_replay.replay(holed())
    assert result["ok"], result
    assert len(result["display"]["regions"]) == 6
