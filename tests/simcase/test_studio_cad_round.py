# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tetrahedra that curved second-order edges would fold flat are split before the edges are curved (cad_round,
cad_document_v16.md section 17)."""
import hashlib
import json
import math

import cad_worker
import numpy as np
import pytest
from simcase.studio import cad_mesh, cad_round

FACES = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]
EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))


def never(points, region):
    return False


def ring(degrees, below=-1.0):
    """Three tetrahedra round the chord p q under two triangles r s p and r s q of a unit cylinder about z, each a piece of ``degrees``."""
    a = math.radians(degrees)
    nodes = [(-math.sin(a), math.cos(a), 0.0), (math.sin(a), math.cos(a), 0.0), (0.0, 1.0, -0.5), (0.0, 1.0, 0.5), (0.0, below, 0.0)]
    cells = [c if cad_round.volume6(*(nodes[v] for v in c)) > 0 else (c[1], c[0], c[2], c[3]) for c in ((0, 1, 2, 3), (0, 1, 3, 4), (0, 1, 4, 2))]
    return nodes, cells, [(2, 3, 0), (2, 3, 1)]


def on_cylinder(nodes, triangles, radius=1.0):
    """The middle of every edge of ``triangles`` moved out to the cylinder about z."""
    out = {}
    for t in triangles:
        for i, j in ((0, 1), (0, 2), (1, 2)):
            a, b = sorted((int(t[i]), int(t[j])))
            m = [0.5 * (p + q) for p, q in zip(nodes[a], nodes[b])]
            k = radius / math.hypot(m[0], m[1])
            out[a, b] = (m[0] * k, m[1] * k, m[2])
    return out


def least_opening(nodes, cells, triangles, middles):
    """The least of det J at the common edge's ends and middle over every cell with two faces in ``triangles``, relative to the straight
    cell's: an independent count through the shape functions' gradients of the whole ten-node element."""
    nodes = np.asarray(nodes, float)
    skin, worst = {tuple(sorted(map(int, t))) for t in triangles}, math.inf
    for c in np.asarray(cells).tolist():
        far = [i for i, f in enumerate(FACES) if tuple(sorted(c[k] for k in f)) in skin]
        for k, p in enumerate(far):
            for q in far[k + 1:]:
                r, s = (v for v in range(4) if v not in (p, q))
                x = [nodes[v] for v in c] + [np.array(middles.get(tuple(sorted((c[i], c[j]))), 0.5 * (nodes[c[i]] + nodes[c[j]]))) for i, j in EDGES]
                for t in (0.0, 0.5, 1.0):
                    lam = np.zeros(4)
                    lam[r], lam[s] = 1 - t, t
                    d = np.zeros((10, 4))
                    d[range(4), range(4)] = 4 * lam - 1
                    for n, (i, j) in enumerate(EDGES):
                        d[4 + n, i], d[4 + n, j] = 4 * lam[j], 4 * lam[i]
                    J = np.array(x).T @ d
                    straight = np.linalg.det(np.array(x[1:4]) - x[0])
                    worst = min(worst, np.linalg.det(np.column_stack([J[:, n] - J[:, 0] for n in (1, 2, 3)])) / straight)
    return worst


@pytest.mark.parametrize("degrees, folds", [(10, True), (30, True), (36, True), (45, False), (90, False)])
def test_only_a_pair_the_curved_skin_opens_flat_is_split(degrees, folds):
    nodes, cells, skin = ring(degrees)
    middles = on_cylinder(nodes, skin)
    # the parabola through an arc's ends and middle leaves the end 2 tan(arc / 4) steep, the arc itself tan(arc / 2)
    room = degrees - 2 * math.degrees(math.atan(2 * math.tan(math.radians(degrees) / 4)))
    assert (room < cad_round.MARGIN) == folds
    found = cad_round.split(nodes, cells, [0, 0, 0], skin, middles, never)
    if not folds:
        assert found is None
        return
    x, after, regions, counts = found
    assert counts == {"nodes": 1, "left": 0} and len(after) == 6 and regions.tolist() == [0] * 6
    assert np.array_equal(x[:5], np.array(nodes))
    six = [cad_round.volume6(*(x[v].tolist() for v in c)) for c in after]
    assert min(six) > 0 and math.fsum(six) == pytest.approx(math.fsum(cad_round.volume6(*(nodes[v] for v in c)) for c in cells), rel=1e-12)
    faces = [tuple(sorted(c[k] for k in f)) for c in after.tolist() for f in FACES]
    assert all(faces.count(tuple(sorted(t))) == 1 for t in skin)
    assert cad_round.chords(x, after, skin, middles) == [] and least_opening(x, after, skin, middles) == math.inf


def test_straight_edges_need_nothing():
    nodes, cells, skin = ring(30)
    assert cad_round.split(nodes, cells, [0, 0, 0], skin, {}, never) is None
    middles = {k: tuple(0.5 * (p + q) for p, q in zip(nodes[k[0]], nodes[k[1]])) for k in on_cylinder(nodes, skin)}
    assert cad_round.split(nodes, cells, [0, 0, 0], skin, middles, never) is None


def test_two_faces_that_meet_without_a_corner_fold_too():
    """A plane beside a cylinder tangent to it: one of the two triangles stays flat."""
    nodes, cells, skin = ring(30)
    nodes[0] = (-0.5, 1.0, 0.0)
    middles = on_cylinder(nodes, skin[1:])
    assert least_opening(nodes, cells, skin, middles) < 0.03
    assert cad_round.split(nodes, cells, [0, 0, 0], skin, middles, never)[3] == {"nodes": 1, "left": 0}


def test_what_cannot_be_split_stays_and_is_counted():
    nodes, cells, skin = ring(30)
    middles = on_cylinder(nodes, skin)
    # the chord on the skin; tetrahedra the caller would refuse wherever the node goes; two bodies round the chord
    for more, regions, flat in (([(0, 1, 4)], [0, 0, 0], never), ([], [0, 0, 0], lambda points, region: True), ([], [0, 1, 1], never)):
        x, after, got, counts = cad_round.split(nodes, cells, regions, skin + more, middles, flat)
        assert counts == {"nodes": 0, "left": 1} and np.array_equal(after, cells) and np.array_equal(x, nodes) and got.tolist() == regions


def test_the_result_is_the_same_to_the_last_bit_on_every_platform():
    nodes = [(-0.5, 0.875, 0.0), (0.5, 0.875, 0.0), (0.0, 1.0, -0.5), (0.0, 1.0, 0.5), (0.1, -1.0, 0.2)]
    cells = [(1, 0, 2, 3), (1, 0, 3, 4), (1, 0, 4, 2)]
    cells = [c if cad_round.volume6(*(nodes[v] for v in c)) > 0 else (c[1], c[0], c[2], c[3]) for c in cells]
    skin = [(2, 3, 0), (2, 3, 1)]
    middles = {(0, 2): (-0.25, 0.96875, -0.25), (0, 3): (-0.25, 0.96875, 0.25), (1, 2): (0.25, 0.96875, -0.25), (1, 3): (0.25, 0.96875, 0.25)}
    x, after, regions, counts = cad_round.split(nodes, cells, [0, 0, 0], skin, middles, never)
    text = json.dumps([[[float(v).hex() for v in p] for p in x], after.tolist(), regions.tolist(), counts])
    assert hashlib.sha256(text.encode()).hexdigest() == DIGEST


DIGEST = "8418cfa4ab284a424642ac24c72b63bea9e839cc93fb920a57bc69ca2ea09fb2"
#: radius, depth, mesh size and curve tolerance in mm: the wall is cut into eight pieces
CASE = (2, 3, 3, 0.16)


# ---- through the worker and the mesher -----------------------------------------------------------------

@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def disc(radius, depth):
    at = [{"id": f"c-{a}", "kind": "coordinate", "point": "c", "axis": a, "value": 0} for a in "xy"]
    return {"format": "openphysics-cad", "version": 15, "name": "Disc", "unit": "mm", "next_id": 50, "files": [], "workplanes": [],
            "commands": [{"op": "sketch", "id": "sketch1", "plane": "XY", "points": [{"id": "c", "xy": [0, 0]}], "lines": [], "arcs": [],
                          "circles": [{"id": "rim", "center": "c", "r": radius}],
                          "constraints": at + [{"id": "rim-d", "kind": "diameter", "curve": "rim", "value": 2 * radius}]},
                         {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new", "depth": depth,
                          "flip": False}],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


def wall(points, triangles, radius):
    """The triangles on the cylinder's wall: every corner at its radius, not all at one height."""
    return [t for t in triangles if all(abs(math.hypot(points[v][0], points[v][1]) - radius) < 1e-9 for v in t)
            and len({round(points[v][2], 9) for v in t}) > 1]


def curved(solid, radius):
    """``solid`` as the worker is to give it for curved edges: a point on the cylinder for each edge of the wall's triangles (the
    flat ends of a thin disc are locked too, and stay flat)."""
    plc = solid["plc"]
    points = plc["vertices_mm"]
    middles = on_cylinder(points, wall(points, [plc["facets"][i][0] for i in plc["locked"]], radius), radius)
    return dict(solid, plc=dict(plc, edge_points=[[a, b, list(p)] for (a, b), p in sorted(middles.items())]))


def test_a_cylinder_is_split_only_when_its_edge_points_are_given(native):
    radius, depth, h_mm, tolerance = CASE
    doc = disc(radius, depth)
    prepared, refusal = cad_mesh.prepare(doc, h_mm, tolerance)
    assert refusal is None, refusal
    plain = cad_mesh.build(prepared["solid"], doc, prepared["settings"])
    assert "curved_split" not in plain
    solid = curved(prepared["solid"], radius)
    mesh = cad_mesh.build(solid, doc, prepared["settings"])
    x, cells = mesh["nodes_m"] * 1e3, mesh["tetrahedra"]
    n = len(plain["nodes_m"])
    assert mesh["curved_split"]["nodes"] == len(x) - n > 0 and mesh["curved_split"]["left"] == 0
    # the mesher's nodes and every triangle on a face stay; only the inside gains nodes
    assert np.array_equal(mesh["nodes_m"][:n], plain["nodes_m"]) and list(mesh["faces"]) == list(plain["faces"])
    assert all(np.array_equal(mesh["faces"][t], plain["faces"][t]) for t in plain["faces"])
    skin = np.concatenate(list(mesh["faces"].values())).tolist()
    middles = on_cylinder(x.tolist(), wall(x.tolist(), skin, radius), radius)
    assert least_opening(plain["nodes_m"] * 1e3, plain["tetrahedra"], skin, middles) < 0.05 < least_opening(x, cells, skin, middles)
    # without a point an edge is straight, and with none there is nothing to split
    none = dict(solid, plc=dict(solid["plc"], edge_points=[[a, b, None] for a, b, _ in solid["plc"]["edge_points"]]))
    same = cad_mesh.build(none, doc, prepared["settings"])
    assert "curved_split" not in same and np.array_equal(same["nodes_m"], plain["nodes_m"]) and np.array_equal(same["tetrahedra"], plain["tetrahedra"])
    # the edge points are part of the mesh's name, and the counts reach its statistics
    keys = {cad_mesh.mesh_key(dict(prepared, solid=q))[0] for q in (prepared["solid"], solid)}
    assert len(keys) == 2
    assert cad_mesh._pack_mesh(mesh, solid, "k")["stats"]["curved_split"] == mesh["curved_split"]
