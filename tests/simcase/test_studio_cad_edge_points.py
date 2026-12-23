# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The worker's edge points (cad_document_v16.md section 17.2): with `--edge-points` beside `--plc`, every edge
of a locked facet once, with the point of the exact geometry nearest its chord's midpoint. Every row is an edge
of a facet: the segments of curved model edges the rule also takes are the pieces of the edges' samples as the
faces' triangulations keep them (a split or a resampling replaces a segment by its pieces), so none lies
between two PLC vertices without a facet edge there.

The plate of test_studio_cad_defeature.py has vertical holes of known centres and radii, so a point on a hole wall
must lie at the hole's radius from its axis; the flip-chip package of test_cad_contact_groups.py has curved contact
areas shared by two bodies, whose edges are listed once. Without the option the reply is byte for byte the same.

The tests need the CAD worker; without it they are skipped, not passed.
"""
import json
import math
import subprocess

from pathlib import Path

import pytest
import cad_worker
from test_cad_contact_groups import package
from test_studio_cad_defeature import plate

from simcase.studio import cad_replay

DATA = Path(__file__).parent / "data" / "cad_step"

H = ["--plc", "--h-mm=2.0"]


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def ask(worker, doc, *options):
    return subprocess.run([worker, *options], input=json.dumps(doc).encode(), capture_output=True, timeout=900, check=True).stdout


def locked_edges(plc):
    edges = set()
    for k in plc["locked"]:
        (tri,) = plc["facets"][k]
        for e in range(3):
            edges.add(tuple(sorted((tri[e], tri[(e + 1) % 3]))))
    return edges


def facet_edges(plc):
    """Every edge of every facet of the PLC (each loop of each facet), as sorted vertex pairs."""
    edges = set()
    for facet in plc["facets"]:
        for loop in facet:
            for e in range(len(loop)):
                edges.add(tuple(sorted((loop[e], loop[(e + 1) % len(loop)]))))
    return edges


@pytest.mark.parametrize("make", [plate, lambda: package(2)], ids=["plate", "package"])
def test_every_locked_edge_once_sorted_and_the_rest_unchanged(worker, make):
    doc, _ = make()
    plain = ask(worker, doc, *H)
    raw = ask(worker, doc, *H, "--edge-points")
    reply = json.loads(raw)
    plc = reply["plc"]
    points = plc.pop("edge_points")
    assert reply == json.loads(plain)
    pairs = [(a, b) for a, b, _ in points]
    assert all(a < b for a, b in pairs) and pairs == sorted(pairs) and len(set(pairs)) == len(pairs)
    assert set(pairs) == locked_edges(plc)
    assert set(pairs) <= facet_edges(plc)
    assert all(q is not None and len(q) == 3 for *_, q in points)


def test_a_point_on_a_hole_wall_lies_on_its_cylinder(worker):
    doc, _ = plate()
    plc = json.loads(ask(worker, doc, *H, "--edge-points"))["plc"]
    holes = [(10, 10, 1.0), (25, 10, 1.5), (40, 10, 2.0), (45, 28, 3.0)]
    on_walls = 0
    for _, _, q in plc["edge_points"]:
        error = min(abs(math.hypot(q[0] - x, q[1] - y) - r) for x, y, r in holes)
        if error < 0.2:
            on_walls += 1
            assert error <= 1e-12, q
    assert on_walls > 100


def test_the_option_belongs_to_a_meshing_replay(worker):
    doc, _ = plate()
    reply = json.loads(ask(worker, doc, "--edge-points"))
    assert (reply["ok"], reply["code"]) == (False, "CAD_WORKER")


def split_top(text):
    """box_mm.step with its top face (z = 5) split by a circle of radius 3 about (10, 5, 5) into an annulus and a
    disk on the same plane, as a file splits a face for a load: a curved model edge both of whose faces are
    planar, so that no facet of a curved face has an edge on it."""
    circle = (
        "#200=CARTESIAN_POINT('',(13.0,5.0,5.0));\n#201=VERTEX_POINT('',#200);\n"
        "#202=CARTESIAN_POINT('',(10.0,5.0,5.0));\n#203=DIRECTION('',(0.0,0.0,1.0));\n#204=DIRECTION('',(1.0,0.0,0.0));\n"
        "#205=AXIS2_PLACEMENT_3D('',#202,#203,#204);\n#206=CIRCLE('',#205,3.0);\n#207=EDGE_CURVE('',#201,#201,#206,.T.);\n"
        "#208=ORIENTED_EDGE('',*,*,#207,.F.);\n#209=EDGE_LOOP('',(#208));\n#210=FACE_BOUND('',#209,.T.);\n"
        "#211=ORIENTED_EDGE('',*,*,#207,.T.);\n#212=EDGE_LOOP('',(#211));\n#213=FACE_OUTER_BOUND('',#212,.T.);\n"
        "#214=ADVANCED_FACE('z1disk',(#213),#165,.T.);\n")
    top = "#166=ADVANCED_FACE('z1',(#160),#165,.T.);"
    shell = "#167=CLOSED_SHELL('',(#66,#98,#120,#142,#154,#166));"
    assert top in text and shell in text
    text = text.replace(top, circle + "#166=ADVANCED_FACE('z1',(#160,#210),#165,.T.);")
    return text.replace(shell, "#167=CLOSED_SHELL('',(#66,#98,#120,#142,#154,#166,#214));")


def test_a_circle_between_two_planar_faces_gets_its_points_on_the_circle(worker):
    """Section 17.2's rule for every segment of a curved model edge that only planar facets use: the box whose
    top is split by a circle has no curved face, so no locked facet, and every edge point is a segment of the
    circle, its point on the circle (radius 3 about (10, 5, 5)) within 1e-12 mm. Each segment between two
    neighbouring PLC vertices on the circle is listed once, and nothing else changes."""
    text = split_top((DATA / "box_mm.step").read_text(encoding="utf-8"))
    listing = json.loads(subprocess.run([worker, "--step-list"], input=json.dumps({"protocol": 8, "text": text}).encode(),
                                        capture_output=True, timeout=600, check=True).stdout)
    (solid,) = listing["solids"]
    assert (solid["closed"], solid["faces"]) == (True, 7)
    sha256, size = cad_replay.text_digest(text)
    doc = {"format": "openphysics-cad", "version": 9, "name": "Split top", "unit": "mm", "next_id": 4,
           "files": [{"id": "file1", "name": "part.step", "sha256": sha256, "bytes": size, "text": text}],
           "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3",
                                           "item": solid["item"], "occurrence": solid["occurrence"]}],
           "materials": [], "bodies": [], "interfaces": [], "conditions": []}
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    options = ["--plc", "--h-mm=1.0"]
    plain = json.loads(ask(worker, upgraded["document"], *options))
    reply = json.loads(ask(worker, upgraded["document"], *options, "--edge-points"))
    plc = reply["plc"]
    points = plc.pop("edge_points")
    assert reply == plain
    assert plc["locked"] == [] and plc["curved"] == []
    vertices = plc["vertices_mm"]
    on_circle = sorted(i for i, (x, y, z) in enumerate(vertices) if abs(math.hypot(x - 10, y - 5) - 3) <= 1e-9 and z == 5)
    assert len(on_circle) >= 8
    for a, b, q in points:
        assert a in on_circle and b in on_circle, (a, b)
        assert abs(math.hypot(q[0] - 10, q[1] - 5) - 3) <= 1e-12 and q[2] == 5, q
    # one segment per pair of neighbours around the circle
    angle = {i: math.atan2(vertices[i][1] - 5, vertices[i][0] - 10) for i in on_circle}
    ring = sorted(on_circle, key=angle.get)
    expected = sorted(tuple(sorted((ring[k], ring[(k + 1) % len(ring)]))) for k in range(len(ring)))
    assert [(a, b) for a, b, _ in points] == expected
    # each listed segment is an edge of the planar facets beside it: the rule takes no segment the facets lack
    assert set(expected) <= facet_edges(plc)
