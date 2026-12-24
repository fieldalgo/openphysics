# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Flat tetrahedra removed from a mesh that would be refused for them (cad_document_v9.md section 7, cad_flat).

The first tests need numpy only. Those taking ``native`` mesh drawn stacks through the CAD worker and meshloom, and are
skipped, not passed, without them."""
import hashlib
import itertools
import json
import math
import random
from pathlib import Path

import numpy as np
import pytest

from simcase.studio import cad_flat, cad_mesh

import cad_worker

FLOOR = 1e-12
#: test_the_answer_is_the_same_on_every_platform, made on Linux x86_64
COUNTS = {"flips": 6, "nodes": 1}
DIGEST = "f516b79cf1568f809192e6afefb715a1188137fbc328a6a4359d433974fef67e"


def flat(points, region):
    return not cad_flat.volume6(*points) / 6 >= FLOOR


def oriented(nodes, cells):
    out = []
    for c in cells:
        v = cad_flat.volume6(*(nodes[i] for i in c))
        out.append(list(c) if v >= 0 else [c[1], c[0], c[2], c[3]])
    return out


def faces(cells):
    count = {}
    for c in cells:
        for f in itertools.combinations(sorted(c), 3):
            count[f] = count.get(f, 0) + 1
    return count


def volume(nodes, cells):
    return sum(cad_flat.volume6(*(nodes[i] for i in c)) for c in cells) / 6


# a square a rounding step off flat, as a mesher leaves it: the diagonal 0-2 on top, 1-3 below, so that a tetrahedron on
# its four corners has a positive volume of about 1e-15
SQUARE = [(0.0, 0.0, 1e-15), (1.0, 0.0, 0.0), (1.0, 1.0, 1e-15), (0.0, 1.0, 0.0)]


def check(nodes, cells, out, may_move=(), regions_before=None, facets=(), least=None):
    """What a clean-up must keep: the given nodes but those of ``may_move``, the outer triangles, every triangle on a facet,
    the volume of the whole and of each body; and with ``least``, the smallest volume over longest edge cubed."""
    x, got, regions, counts = out
    changed = {i for i, p in enumerate(nodes) if tuple(p) != x[i]}
    assert changed <= set(may_move) and len(changed) == counts.get("moved", 0) and len(x) == len(nodes) + counts["nodes"]
    assert not any(flat([x[i] for i in c], 0) for c in got)
    assert volume(x, got) == pytest.approx(volume(nodes, cells), rel=1e-13)
    before, after = faces(cells), faces(got)
    assert max(after.values()) <= 2
    assert {f for f, n in before.items() if n == 1} == {f for f, n in after.items() if n == 1}
    assert {tuple(sorted(f)) for f in facets} <= set(after)
    for body in set(regions_before or ()):
        was, now = ([c for c, g in zip(some, own) if g == body] for some, own in ((cells, regions_before), (got, regions)))
        assert volume(x, now) == pytest.approx(volume(nodes, was), rel=1e-13)
    if least is not None:
        assert min(cad_flat._Mesh(x, got, regions, set()).ratio(c) for c in got) > least


def test_a_flat_tetrahedron_between_two_apexes_goes_with_one_flip():
    """A square between an apex above and one below, cut along different diagonals: the flat tetrahedron between."""
    nodes = SQUARE + [(0.5, 0.5, 1.0), (0.5, 0.5, -1.0)]
    cells = oriented(nodes, [(0, 1, 2, 4), (0, 2, 3, 4), (0, 1, 3, 5), (1, 2, 3, 5), (0, 1, 2, 3)])
    out = cad_flat.remove(nodes, cells, [0] * 5, [], flat)
    assert out[3] == {"flips": 1, "nodes": 0} and len(out[1]) == 4
    check(nodes, cells, out)


def two_sided():
    """The same square with two apexes on each side, whose tetrahedra no flip can rearrange: each side's two apexes are
    joined, so both diagonals have four tetrahedra round them."""
    nodes = SQUARE + [(0.9, 0.1, 1.0), (0.1, 0.9, 1.0), (0.1, 0.1, -1.0), (0.9, 0.9, -1.0)]
    cells = oriented(nodes, [(0, 1, 2, 4), (0, 2, 3, 5), (0, 2, 4, 5), (0, 1, 3, 6), (1, 2, 3, 7), (1, 3, 6, 7), (0, 1, 2, 3)])
    return nodes, cells


def test_a_node_where_the_diagonals_cross_removes_what_no_flip_does(monkeypatch):
    nodes, cells = two_sided()
    monkeypatch.setattr(cad_flat._Mesh, "removal", lambda self, a, b: None)
    out = cad_flat.remove(nodes, cells, [0] * 7, [], flat)
    assert out[3] == {"flips": 0, "nodes": 1} and out[0][-1] == pytest.approx((0.5, 0.5, 0.0), abs=2e-15) and len(out[1]) == 12
    check(nodes, cells, out)


def test_an_edge_on_a_facet_is_neither_removed_nor_cut():
    nodes, cells = two_sided()
    assert cad_flat.remove(nodes, cells, [0] * 7, [(0, 1, 2), (0, 2, 3), (0, 1, 3)], flat) is None


ON_FACE = [(0, 1, 3), (1, 2, 3)]                     # the square is part of a face, cut along 1-3: only 0-2 is free


def test_a_node_inside_removes_a_flat_tetrahedron_that_lies_on_a_face(monkeypatch):
    nodes = SQUARE + [(0.9, 0.1, 1.0), (0.1, 0.9, 1.0)]
    cells = oriented(nodes, [(0, 1, 2, 4), (0, 2, 3, 5), (0, 2, 4, 5), (0, 1, 2, 3)])
    monkeypatch.setattr(cad_flat._Mesh, "removal", lambda self, a, b: None)
    out = cad_flat.remove(nodes, cells, [0] * 4, ON_FACE, flat)
    assert out[3] == {"flips": 0, "nodes": 1} and len(out[1]) == 8
    check(nodes, cells, out)
    assert set(ON_FACE) <= set(faces(out[1])) and 0 < out[0][-1][2] < 1                  # the face's triangles; the node is inside
    assert cad_flat.remove(nodes, cells, [0] * 4, ON_FACE + [(0, 1, 2)], flat) is None   # both diagonals on a facet
    assert cad_flat.remove(nodes, cells, [0, 1, 0, 0], ON_FACE, flat) is None            # two bodies round the diagonal


def test_random_rings_on_a_face_always_take_an_inner_node():
    """A flat tetrahedron on a face with one to five nodes over its free diagonal, at random: a node is always found, every new
    tetrahedron has volume, and the outer triangles are the same."""
    rng, done = random.Random(7), 0
    for _ in range(300):
        turns = sorted(rng.uniform(0.15, 0.85) for _ in range(rng.randint(1, 5)))
        nodes = [(-1.0, 0.0, 0.0), (0.0, -rng.uniform(0.3, 2.0), 0.0), (1.0, 0.0, 0.0), (0.0, rng.uniform(0.3, 2.0), 0.0)]
        for u in turns:
            r = rng.uniform(0.2, 2.0)
            nodes.append((rng.uniform(-0.8, 0.8), -r * math.cos(math.pi * u), r * math.sin(math.pi * u)))
        loop = [1, *range(4, len(nodes)), 3]
        cells = oriented(nodes, [(0, 2, a, b) for a, b in zip(loop, loop[1:])] + [(0, 1, 2, 3)])
        if any(cad_flat.volume6(*(nodes[v] for v in c)) < 1e-3 for c in cells[:-1]):
            continue
        done += 1
        ratio, ring, point, new = cad_flat._Mesh(nodes, cells, [0] * len(cells), set()).star(0, 2, cells[-1])
        got = [tuple(len(nodes) if v is None else v for v in c) for c in new]
        assert ratio > FLOOR and ring == list(range(len(cells)))
        check(nodes, cells, (nodes + [point], got, [0] * len(got), {"nodes": 1}))
    assert done > 200


def test_a_flat_tetrahedron_with_a_node_inside_its_triangle_goes_when_that_node_may_move(monkeypatch):
    """No diagonals cross there. The node moves off the triangle; on a facet it may not, and the mesh is left for refusal."""
    nodes = [(0.0, 0.0, 0.0), (3.0, 0.0, 0.0), (0.0, 3.0, 0.0), (1.0, 1.0, 0.0), (1.0, 1.0, 1.0), (1.0, 1.0, -1.0)]
    cells = oriented(nodes, [(0, 1, 2, 5), (0, 1, 3, 4), (1, 2, 3, 4), (0, 2, 3, 4), (0, 1, 2, 3)])
    monkeypatch.setattr(cad_flat._Mesh, "removal", lambda self, a, b: None)
    out = cad_flat.remove(nodes, cells, [0] * 5, [], flat)
    assert out[3] == {"flips": 0, "nodes": 0, "moved": 1} and out[0][3][2] > 0.1
    check(nodes, cells, out, may_move=[3], regions_before=[0] * 5, least=1e-3)
    assert cad_flat.remove(nodes, cells, [0] * 5, [(0, 1, 3), (1, 2, 3), (0, 2, 3), (0, 1, 2)], flat) is None


def test_nodes_in_a_row_beside_a_face_are_moved_off_it(monkeypatch):
    """What a mesher can leave beside a long edge of a narrow triangle: nodes of the body in a row, 1e-13 from the face. The
    tetrahedra between two of them and the edge's ends have no volume."""
    monkeypatch.setattr(cad_flat._Mesh, "removal", lambda self, a, b: None)
    # the face y-z at x = 0, cut along its edge 0-1; the row 2, 3 beside that edge; 4 to 7 the corners round it
    nodes = [(0.0, 0.0, 0.0), (0.0, 0.0, 4.0), (1e-13, 0.0, 1.0), (1e-13, 0.0, 2.5),
             (0.0, 1.0, 2.0), (0.0, -1.0, 2.0), (1.0, 1.0, 2.0), (1.0, -1.0, 2.0)]
    sides = [(4, 5), (5, 7), (7, 6), (6, 4)]                      # round the row, seen from its end
    loop = [(4, 0, 5), (4, 5, 1)]                                 # the face
    cells = []
    for a, b in ((0, 2), (2, 3), (3, 1)):
        cells += [(a, b, *s) for s in sides[1:]]
    cells += [(0, 2, 4, 5), (2, 3, 4, 5), (3, 1, 4, 5)]           # flat: on the face
    cells = oriented(nodes, cells)
    assert sum(flat([nodes[v] for v in c], 0) for c in cells) >= 3
    out = cad_flat.remove(nodes, cells, [0] * len(cells), loop, flat)
    assert out is not None and out[3]["moved"] == 2 and min(out[0][2][0], out[0][3][0]) > 1e-3
    check(nodes, cells, out, may_move=[2, 3], regions_before=[0] * len(cells), facets=loop, least=1e-4)


def test_two_bodies_keep_their_volumes_and_their_contact():
    """A flat tetrahedron in one body, whose free node moves: the other body, over the contact, stays as it was."""
    nodes = [(0.0, 0.0, 0.0), (3.0, 0.0, 0.0), (0.0, 3.0, 0.0), (1.0, 1.0, 1e-14), (1.0, 1.0, 1.0), (1.0, 1.0, -1.0)]
    cells = oriented(nodes, [(0, 1, 3, 4), (1, 2, 3, 4), (0, 2, 3, 4), (0, 1, 2, 3), (0, 1, 2, 5)])
    regions, contact = [0, 0, 0, 0, 1], [(0, 1, 2)]
    out = cad_flat.remove(nodes, cells, regions, contact, flat)
    assert out[3]["moved"] == 1 and out[3]["nodes"] == 0
    check(nodes, cells, out, may_move=[3], regions_before=regions, facets=contact, least=1e-3)


def test_a_mesh_with_many_flat_tetrahedra_left_is_refused_without_moving(monkeypatch):
    """The two last steps have an end: past ``MAX_LEFT`` flat tetrahedra the mesh is left for refusal at once."""
    nodes = [(0.0, 0.0, 0.0), (3.0, 0.0, 0.0), (0.0, 3.0, 0.0), (1.0, 1.0, 0.0), (1.0, 1.0, 1.0), (1.0, 1.0, -1.0)]
    cells = oriented(nodes, [(0, 1, 2, 5), (0, 1, 3, 4), (1, 2, 3, 4), (0, 2, 3, 4), (0, 1, 2, 3)])
    monkeypatch.setattr(cad_flat, "MAX_LEFT", 0)
    monkeypatch.setattr(cad_flat._Mesh, "settle", lambda *a: pytest.fail("a node was moved"))
    assert cad_flat.remove(nodes, cells, [0] * 5, [], flat) is None


def test_flat_tetrahedra_side_by_side_on_a_face_are_refilled(monkeypatch):
    """Three flat tetrahedra on one face, every node on it: no diagonal is free to cut with the others in the way, and no
    node may move. They go with those over them, and one node inside fills the hollow."""
    monkeypatch.setattr(cad_flat._Mesh, "removal", lambda self, a, b: None)
    monkeypatch.setattr(cad_flat._Mesh, "star", lambda self, a, b, cell: None)
    ring = [(math.cos(t), math.sin(t), 1e-16 * (i % 2)) for i, t in enumerate(math.pi * k / 3 for k in range(6))]
    nodes = ring + [(0.1, 0.05, 1.0)]
    face = [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5)]           # as the face is cut
    inner = [(1, 2, 3), (1, 3, 5), (3, 4, 5), (0, 1, 5)]          # as the tetrahedra over it need it
    flats = [(0, 1, 2, 3), (0, 1, 3, 5), (0, 3, 4, 5)]
    cells = oriented(nodes, [(*f, 6) for f in inner] + flats)
    out = cad_flat.remove(nodes, cells, [0] * len(cells), face + [(i, (i + 1) % 6, 6) for i in range(6)], flat)
    assert out[3] == {"flips": 0, "nodes": 1}
    check(nodes, cells, out, regions_before=[0] * len(cells), facets=face, least=1e-4)


def test_bodies_are_not_mixed():
    """The four tetrahedra above and below belong to two bodies: the square is a contact, its edges are on facets."""
    nodes = SQUARE + [(0.5, 0.5, 1.0), (0.5, 0.5, -1.0)]
    cells = oriented(nodes, [(0, 1, 2, 4), (0, 2, 3, 4), (0, 1, 3, 5), (1, 2, 3, 5), (0, 1, 2, 3)])
    assert cad_flat.remove(nodes, cells, [0, 0, 1, 1, 0], [], flat)[3]["flips"] == 1           # inside body 0
    assert cad_flat.remove(nodes, cells, [0, 0, 1, 1, 0], [(0, 1, 3), (1, 2, 3), (0, 1, 2), (0, 2, 3)], flat) is None


def test_random_rings_keep_volume_boundary_and_orientation():
    """Edge removal round an edge with 3 to 8 tetrahedra, on random loops: the best triangulation fills the same space."""
    rng = random.Random(5)
    done = 0
    for _ in range(300):
        n = rng.randint(3, 8)
        loop = [(rng.uniform(0.6, 1.4) * np.cos(2 * np.pi * i / n), rng.uniform(0.6, 1.4) * np.sin(2 * np.pi * i / n), rng.uniform(-0.2, 0.2))
                for i in range(n)]
        nodes = [tuple(map(float, p)) for p in loop] + [(0.0, 0.0, -1.0), (0.0, 0.0, 1.0)]
        cells = [(i, (i + 1) % n, n, n + 1) for i in range(n)]
        if any(cad_flat.volume6(*(nodes[v] for v in c)) <= 0 for c in cells):
            continue
        found = cad_flat._Mesh(nodes, cells, [0] * n, set()).removal(n, n + 1)
        if found is None or found[0] <= 0:
            continue
        done += 1
        assert volume(nodes, found[2]) == pytest.approx(volume(nodes, cells), rel=1e-12)
        a, b = faces(cells), faces(found[2])
        assert {f for f, k in a.items() if k == 1} == {f for f, k in b.items() if k == 1} and max(b.values()) <= 2
    assert done > 100


def test_the_answer_is_the_same_on_every_platform():
    """Part of a real mesh, stored as the mesher made it: the removals, the added nodes and the order of the answer are
    fixed to the last bit, whatever the platform's libraries are."""
    data = json.loads((Path(__file__).parent / "data" / "cad_flat_patch.json").read_text(encoding="utf-8"))
    nodes, cells = data["nodes"], data["tetrahedra"]
    x, got, regions, counts = cad_flat.remove(nodes, cells, data["regions"], data["facet_faces"], flat)
    check(nodes, cells, (x, got, regions, counts))
    assert counts == COUNTS
    text = json.dumps([[[c.hex() for c in p] for p in x], [list(c) for c in got], regions])
    assert hashlib.sha256(text.encode()).hexdigest() == DIGEST


# ---- through the worker and the mesher -----------------------------------------------------------------

@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def stack(layers, side):
    """Square layers drawn on one another: (thickness mm, ...) from z = 0."""
    commands, planes, z, corners = [], [], 0.0, [("a", 0, 0), ("b", side, 0), ("c", side, side), ("d", 0, side)]
    for i, t in enumerate(layers):
        n = lambda k: f"s{i}-{k}"
        if z:
            planes.append(dict(id=f"wp{i}", origin=[0, 0, z], x_axis=[1, 0, 0], normal=[0, 0, 1]))
        commands.append(dict(op="sketch", id=f"sketch{i}", plane=f"wp{i}" if z else "XY",
                             points=[dict(id=n(p), xy=[x, y]) for p, x, y in corners],
                             lines=[dict(id=n(p + q), start=n(p), end=n(q)) for p, q in ("ab", "bc", "cd", "da")], arcs=[], circles=[],
                             constraints=[dict(id=n(p + ax), kind="coordinate", point=n(p), axis=ax, value=v)
                                          for p, x, y in corners for ax, v in (("x", x), ("y", y))]))
        commands.append(dict(op="extrude", id=f"extrude{i}", sketch=f"sketch{i}", body=f"body{i}", operation="new", depth=t, flip=False))
        z = round(z + t, 9)
    return {"format": "openphysics-cad", "version": 15, "name": "Stack", "unit": "mm", "next_id": 50, "files": [], "workplanes": planes,
            "commands": commands, "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


def built(doc, h_mm):
    prepared, refusal = cad_mesh.prepare(doc, h_mm=h_mm)
    assert refusal is None, refusal
    return cad_mesh.build(prepared["solid"], doc, prepared["settings"])


@pytest.mark.parametrize("layers, h_mm", [((1, 0.1), 0.8), ((1, 0.1, 0.5), 1.0), ((1, 0.1, 0.5), 0.8)])
def test_a_stack_with_a_thin_layer_meshes_and_keeps_its_faces(native, monkeypatch, layers, h_mm):
    doc = stack(layers, 5)
    mesh = built(doc, h_mm)
    if "flat_removed" not in mesh:
        pytest.fail("the mesher left no flat tetrahedron here: choose another stack for this test")
    x, cells = mesh["nodes_m"] * 1e3, mesh["tetrahedra"]
    v = np.linalg.det(x[cells][:, 1:] - x[cells][:, :1]) / 6
    assert v.min() / h_mm ** 3 >= cad_mesh.SLIVER_RATIO
    for i, t in enumerate(layers):
        assert v[mesh["regions"] == mesh["bodies"].index(f"body{i}")].sum() == pytest.approx(25 * t, rel=1e-9)
    f = np.sort(cells[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    tri, count = np.unique(f, axis=0, return_counts=True)
    shared = dict(zip(map(tuple, tri.tolist()), count.tolist()))
    for tag, triangles in mesh["faces"].items():
        assert {shared[tuple(sorted(t))] for t in triangles.tolist()} == {2 if tag.startswith("~") else 1}, tag
    assert sum(c == 1 for c in count) == sum(len(t) for tag, t in mesh["faces"].items() if not tag.startswith("~"))
    # the mesher's own nodes and facet triangles are untouched, and a second build gives the same mesh
    again = built(doc, h_mm)
    assert np.array_equal(again["nodes_m"], mesh["nodes_m"]) and np.array_equal(again["tetrahedra"], cells)
    monkeypatch.setattr(cad_mesh, "_without_flat", lambda *a: None)
    with pytest.raises(cad_mesh.Quality) as refused:
        built(doc, h_mm)
    assert refused.value.params["reason"] == "sliver"


def test_a_mesh_that_passes_is_not_touched(native, monkeypatch):
    monkeypatch.setattr(cad_mesh, "_without_flat", lambda *a: pytest.fail("a good mesh was cleaned"))
    assert "flat_removed" not in built(stack((1, 0.1, 0.5), 5), 0.5)


def test_a_thin_plate_at_45_degrees_meshes(native):
    """Its large faces are off their planes by rounding. At this size the mesher leaves flat tetrahedra lying on them on
    Linux x86_64, which only the inner node removes; the checks below hold however the mesher cuts the plate."""
    doc, c = stack((1, 3), 84), 0.5 ** 0.5
    doc["commands"] = doc["commands"][2:]
    doc["workplanes"][0].update(origin=[0, 0, 0], x_axis=[c, 0, c], normal=[-c, 0, c])
    mesh = built(doc, 14)
    x, cells = mesh["nodes_m"] * 1e3, mesh["tetrahedra"]
    v = np.linalg.det(x[cells][:, 1:] - x[cells][:, :1]) / 6
    assert v.min() / 14 ** 3 >= cad_mesh.SLIVER_RATIO and v.sum() == pytest.approx(84 * 84 * 3, rel=1e-9)
    print("CAD-FLAT-TILTED", mesh.get("flat_removed"), v.min() / 14 ** 3)
