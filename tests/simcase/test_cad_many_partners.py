# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A board with 100 packages on it: from 64 partners on, those apart from one another cut the board as one tool when the
model is meshed (cad_document_v16.md section 6.3), where one after another took the square of their number.

The model is ours (cad_board_step.py), its areas and volumes known from its dimensions. The surface mesh is held to
them, and to the mesh the partners give one after another, which the worker falls back to when a joined tool fails
(``OPENPHYSICS_CAD_FORCE_GROUP_FAILURE=1``). The tests need the CAD worker; without it they are skipped, not passed.
"""
import collections
import json
import os
import subprocess

import numpy as np
import pytest
import cad_board_step as B
import cad_worker

N = 10


def mesh(worker, one_by_one=False, document=None):
    env = {**os.environ, "OPENPHYSICS_CAD_FORCE_GROUP_FAILURE": "1" if one_by_one else "0"}
    return subprocess.run([worker, "--plc", "--h-mm=5"], input=json.dumps(document or B.document(N)).encode(), capture_output=True,
                          check=True, timeout=300, env=env).stdout


@pytest.fixture(scope="module")
def reply():
    worker = cad_worker.worker_path()
    if not worker:
        pytest.skip("the CAD worker is not installed")
    return worker, mesh(worker)


def test_the_packages_together_cut_the_board_as_one_after_another_does(reply):
    worker, together = reply
    assert together == mesh(worker, one_by_one=True)


def test_the_board_s_mesh_has_the_exact_areas_and_volumes_and_no_gap(reply):
    answer = json.loads(reply[1])
    assert answer["ok"] and len(answer["bodies"]) == N * N + 1 and len(answer["contacts"]) == N * N
    plc = answer["plc"]
    points = np.array(plc["vertices_mm"])
    owner = {f.get("reference") or f"?{b['id']}/{k}": b["id"] for b in answer["bodies"]
             for k, f in enumerate(b["face_table"])}
    area, volume = collections.Counter(), collections.Counter()
    sides = collections.defaultdict(collections.Counter)
    for loops, tag in zip(plc["facets"], plc["tags"], strict=True):
        normal = sum(np.cross(points[loop] - points[loop[0]], np.roll(points[loop], -1, axis=0) - points[loop[0]]).sum(0)
                     for loop in loops) / 2
        area[tag] += np.linalg.norm(normal)
        first, _, second = tag[1:].partition("|") if tag.startswith("~") else (owner[tag], "", "")
        for body, sign in [(first, 1), (second, -1)][: 2 if second else 1]:
            volume[body] += sign * points[loops[0][0]] @ normal / 3
            for loop in loops:
                for a, b in zip(loop, loop[1:] + loop[:1]):
                    sides[body][a, b] += sign
                    sides[body][b, a] -= sign
    for contact in answer["contacts"]:
        assert contact["area_mm2"] == pytest.approx(B.SIDE**2, rel=1e-12)
        assert area[contact["tag"]] == pytest.approx(B.SIDE**2, rel=1e-12)
    board = (B.CELL * N) ** 2
    assert volume == pytest.approx({"body3": board * B.THICK} | {
        f"body{10 * k + 13}": B.SIDE**2 * B.TALL for k in range(N * N)}, rel=1e-12)
    # the board's top less the packages' feet
    assert max(area[t] for t in area if owner.get(t) == "body3") == pytest.approx(board, rel=1e-12)
    assert sorted(area[t] for t in area if owner.get(t) == "body3")[-2] == pytest.approx(board - N * N * B.SIDE**2, rel=1e-12)
    # every edge of a body's facets is used once each way: its surface is closed
    assert all(not any(uses.values()) for uses in sides.values())


def test_parts_with_spline_faces_cut_the_board_as_one_after_another_does(reply):
    """64 pillars of B-spline faces, the fewest that cut as one: a foot is a plane face bounded by B-spline edges."""
    document = B.document(8, spline=True)
    together = mesh(reply[0], document=document)
    answer = json.loads(together)
    assert answer["ok"] and "plc" in answer and len(answer["contacts"]) == 64
    assert {f["surface"] for b in answer["bodies"][1:] for f in b["face_table"]} == {"plane", "bspline"}
    assert [c["area_mm2"] for c in answer["contacts"]] == pytest.approx([B.PILLAR_AREA] * 64, rel=1e-9)
    assert together == mesh(reply[0], one_by_one=True, document=document)
