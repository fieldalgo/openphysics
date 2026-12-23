# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tetrahedra that curved second-order edges would fold flat are split before the edges are curved, and triangles of flat faces
that would fold beside a round edge are cut anew (cad_round, cad_document_v16.md section 17)."""
import hashlib
import json
import math
import subprocess

import cad_worker
import numpy as np
import pytest
from simcase.studio import cad_mesh, cad_round
from test_cad_contact_groups import package
from test_studio_cad_defeature import plate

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


# ---- a triangle of a flat face beside a round edge ---------------------------------------------------------

#: a flat piece z = 0 with the thin triangle 0 1 2 under the arc 0 1, inside the triangle 0 1 3; 4 below the plane and 5 above it
FLAT = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.25, 0.125, 0.0), (0.5, 1.0, 0.0), (0.5, 0.375, -1.0), (0.5, 0.375, 1.0)]
PIECE = [(0, 1, 2), (1, 3, 2), (3, 0, 2)]


def piece(sides):
    cells = [t + (a,) for a in sides for t in PIECE]
    return [c if cad_round.volume6(*(FLAT[v] for v in c)) > 0 else (c[1], c[0], c[2], c[3]) for c in cells], [a - 4 for a in sides for _ in PIECE]


def least_area(x, triangles, middles):
    """The least of the six-node triangles' signed area elements over the straight ones', at 66 points: a count of its own."""
    worst = math.inf
    for t in triangles:
        p = [np.asarray(x[v], float) for v in t]
        p += [np.array(middles.get((min(t[i], t[j]), max(t[i], t[j])), 0.5 * (p[i] + p[j]))) for i, j in ((0, 1), (1, 2), (2, 0))]
        n = np.cross(p[1] - p[0], p[2] - p[0])
        for i in range(11):
            for j in range(11 - i):
                a, b, c = i / 10, j / 10, 1 - (i + j) / 10
                u = (4 * a - 1) * p[0] + 4 * b * p[3] + 4 * c * p[5]
                v = (4 * b - 1) * p[1] + 4 * a * p[3] + 4 * c * p[4]
                w = (4 * c - 1) * p[2] + 4 * b * p[4] + 4 * a * p[5]
                worst = min(worst, float(np.cross(u - w, v - w) @ n / (n @ n)))
    return worst


@pytest.mark.parametrize("sides", [(4,), (4, 5)], ids=["outer face", "contact"])
def test_a_flat_triangle_that_folds_under_its_arc_is_cut_anew(sides):
    cells, regions = piece(sides)
    middles = {(0, 1): (0.5, 0.0625, 0.0)}
    assert least_area(FLAT, PIECE, middles) < 0
    x, after, got, (faces,), counts = cad_round.unfold(FLAT[:4 + len(sides)], cells, regions, [PIECE], [True], middles, 0.0)
    assert counts["left"] == 0 and counts["flips"] + counts["nodes"] > 0 and len(x) == 4 + len(sides) + counts["nodes"]
    assert np.array_equal(x[:4 + len(sides)], FLAT[:4 + len(sides)]) and least_area(x, faces, middles) > 0
    # the face is the same piece of the plane, turned the same way, and the arc is still an edge of it
    area = [np.cross(x[b] - x[a], x[c] - x[a])[2] for a, b, c in faces]
    assert min(area) > 0 and sum(area) == pytest.approx(1.0, rel=1e-12) and set(x[np.unique(faces)][:, 2].tolist()) == {0.0}
    assert sum({0, 1} <= set(t) for t in faces.tolist()) == 1
    # each body is still full, and each triangle of the face lies in one tetrahedron on each side
    six = np.array([cad_round.volume6(*(x[v].tolist() for v in c)) for c in after])
    assert six.min() > 0 and all(six[got == k].sum() == pytest.approx(1.0, rel=1e-12) for k in set(regions))
    count = [tuple(sorted(c[k] for k in f)) for c in after.tolist() for f in FACES]
    assert all(count.count(tuple(sorted(t))) == len(sides) for t in faces.tolist())


def test_a_flat_triangle_that_needs_nothing_or_may_not_change_stays():
    cells, regions = piece((4,))
    given = FLAT[:5], cells, regions, [PIECE]
    middles = {(0, 1): (0.5, 0.0625, 0.0)}
    assert cad_round.unfold(*given, [True], {}, 0.0) is None
    assert cad_round.unfold(*given, [True], {(0, 1): (0.5, -0.0625, 0.0)}, 0.0) is None        # the arc bulges away
    assert cad_round.unfold(*given, [False], middles, 0.0) is None                             # the CAD worker's triangles
    x, after, got, (faces,), counts = cad_round.unfold(*given, [True], middles, math.inf)
    assert counts == {"flips": 0, "nodes": 0, "left": 1} and np.array_equal(after, cells) and sorted(map(tuple, faces.tolist())) == sorted(PIECE)
    assert np.array_equal(x, FLAT[:5]) and got.tolist() == regions


def test_a_flat_triangle_too_narrow_at_both_ends_of_its_arc_is_counted():
    """Only cutting a triangle further away as well would help here; the mesh must stay whole."""
    points = [(0.5, 0.125, 0.0) if i == 2 else p for i, p in enumerate(FLAT[:5])]
    cells, regions = piece((4,))
    x, after, _, (faces,), counts = cad_round.unfold(points, cells, regions, [PIECE], [True], {(0, 1): (0.5, 0.0625, 0.0)}, 0.0)
    six = [cad_round.volume6(*(x[v].tolist() for v in c)) for c in after]
    assert counts["left"] == 1 and min(six) > 0 and math.fsum(six) == pytest.approx(1.0, rel=1e-12)
    assert sum(np.cross(x[b] - x[a], x[c] - x[a])[2] for a, b, c in faces) == pytest.approx(1.0, rel=1e-12)


def test_a_flat_triangle_is_cut_the_same_to_the_last_bit_on_every_platform():
    cells, regions = piece((4, 5))
    x, after, got, (faces,), counts = cad_round.unfold(FLAT, cells, regions, [PIECE], [True], {(0, 1): (0.5, 0.0625, 0.0)}, 0.0)
    text = json.dumps([[[float(v).hex() for v in p] for p in x], after.tolist(), got.tolist(), faces.tolist(), counts])
    assert hashlib.sha256(text.encode()).hexdigest() == UNFOLDED


UNFOLDED = "23510265988373c030d3f48505e36d1ef0144e130435ce3d3d6b46f7dfd8186e"


def test_a_mesh_whose_outside_changed_is_told():
    cells, _ = piece((4,))
    cut = [(0, 1, 3), (0, 3, 2), (0, 2, 1)]
    outside = cad_round.same_outside
    assert outside(cells, cells, PIECE, PIECE)
    assert not outside(cells, cells[:2], PIECE, PIECE[:2])               # a tetrahedron is missing
    assert not outside(cells, cells + cells[:1] * 2, PIECE, PIECE)       # a triangle lies in three
    assert not outside(cells, cells, PIECE, cut)                         # a facet triangle that is not in the mesh
    flipped, skin = [(0, 1, 2, 3), (0, 2, 1, 4)], [(0, 1, 3), (1, 2, 3)]
    new = [(0, 1, 5, 3), (5, 1, 2, 3), (0, 5, 1, 4), (5, 2, 1, 4)]
    assert not outside(flipped, new, skin, skin)                         # the outside is cut anew, no facet triangle is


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


def least_sine(mesh):
    """The least sine of a dihedral angle, by normals."""
    p = mesh["nodes_m"][mesh["tetrahedra"]]
    n = np.stack([np.cross(p[:, f[1]] - p[:, f[0]], p[:, f[2]] - p[:, f[0]]) for f in FACES], axis=1)
    n /= np.linalg.norm(n, axis=2, keepdims=True)
    return min(float(np.linalg.norm(np.cross(n[:, i], n[:, j]), axis=1).min()) for i, j in EDGES)


@pytest.mark.parametrize("make, h_mm, tolerance", [(plate, 3.0, 0.4), (lambda: package(2), 4.0, None)], ids=["plate", "package"])
def test_the_worker_s_edge_points_leave_no_folded_triangle_or_pair(native, make, h_mm, tolerance):
    """Outer flat faces beside holes, and contacts round bumps, with the points the worker itself gives."""
    doc, _ = make()
    settings, refusal = cad_mesh.run_settings(h_mm, tolerance)
    assert refusal is None, refusal
    settings.update(quality="practical", alpha=1.0)                      # as prepare gives them
    options = [f"--h-mm={h_mm!r}"] + ([f"--curve-tolerance-mm={tolerance!r}"] if tolerance else [])
    reply = subprocess.run([cad_worker.worker_path(), "--plc", *options, "--edge-points"], input=json.dumps(doc).encode(), capture_output=True,
                           timeout=600, check=True).stdout
    solid = json.loads(reply)
    points = solid["plc"].pop("edge_points")
    plain = cad_mesh.build(solid, doc, settings)
    assert not {"curved_split", "curved_unfolded"} & set(plain)
    solid["plc"]["edge_points"] = points
    mesh = cad_mesh.build(solid, doc, settings)
    assert mesh["curved_unfolded"]["flips"] + mesh["curved_unfolded"]["nodes"] > 0
    assert mesh["curved_unfolded"]["left"] == mesh["curved_split"]["left"] == 0
    n = len(plain["nodes_m"])
    assert np.array_equal(mesh["nodes_m"][:n], plain["nodes_m"]) and list(mesh["faces"]) == list(plain["faces"])
    assert mesh["volumes_mm3"] == pytest.approx(plain["volumes_mm3"], rel=1e-12) and mesh["areas_mm2"] == pytest.approx(plain["areas_mm2"], rel=1e-9)
    # no tetrahedron became thin, and every node added is counted
    assert set(mesh["curved_thickened"]) == {"flips", "nodes", "moves", "left"} and len(mesh["nodes_m"]) == n + sum(
        mesh[k]["nodes"] for k in ("curved_split", "curved_unfolded", "curved_thickened"))
    assert least_sine(mesh) >= min(least_sine(plain), math.sin(math.radians(10)))
    # both bodies at a contact are cut along the same triangles: each lies in one tetrahedron of each, and a free one in one
    share = {}
    for c, r in zip(mesh["tetrahedra"].tolist(), mesh["regions"].tolist()):
        for f in FACES:
            share.setdefault(tuple(sorted(c[k] for k in f)), []).append(mesh["bodies"][r])
    for tag, faces in mesh["faces"].items():
        bodies = sorted(cad_mesh.tag_bodies(tag))
        assert all(sorted(share[tuple(sorted(t))]) == bodies for t in faces.tolist()), tag
    if make is not plate:
        assert any(t.startswith("~") and not np.array_equal(f, plain["faces"][t]) for t, f in mesh["faces"].items()), "no contact was cut anew"
    # the PLC's points among the mesh's nodes
    near = {tuple(np.round(p, 7)): i for i, p in enumerate(plain["nodes_m"] * 1e3)}
    at = [near[tuple(np.round(p, 7))] for p in solid["plc"]["vertices_mm"]]
    middles = {(min(at[a], at[b]), max(at[a], at[b])): tuple(p) for a, b, p in points}
    for m, folded in ((plain, True), (mesh, False)):
        skin = np.concatenate(list(m["faces"].values())).tolist()
        edged = [t for t in skin if any((min(a, b), max(a, b)) in middles for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])))]
        x = m["nodes_m"] * 1e3
        assert (least_area(x, edged, middles) <= 0.05) == folded
        assert not cad_round.chords(x, m["tetrahedra"], skin, middles) or folded
    stats = cad_mesh._pack_mesh(mesh, solid, "k")["stats"]
    assert stats["curved_unfolded"] == mesh["curved_unfolded"]
