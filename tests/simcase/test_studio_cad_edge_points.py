# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The worker's edge points (cad_document_v16.md section 17.2): with `--edge-points` beside `--plc`, every edge
of a locked facet once, with the point of the exact geometry nearest its chord's midpoint.

The plate of test_studio_cad_defeature.py has vertical holes of known centres and radii, so a point on a hole wall
must lie at the hole's radius from its axis; the flip-chip package of test_cad_contact_groups.py has curved contact
areas shared by two bodies, whose edges are listed once. Without the option the reply is byte for byte the same.

The tests need the CAD worker; without it they are skipped, not passed.
"""
import json
import math
import subprocess

import pytest
import cad_worker
from test_cad_contact_groups import package
from test_studio_cad_defeature import plate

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
