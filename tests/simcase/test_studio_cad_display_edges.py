# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD display mesh keeps both faces of each drawn edge (cad_document_v7.md section 10):
``edge_faces`` holds two display face IDs per edge, the second 2^32 - 1 for an edge with one face,
and ``edge_first`` the index of each edge's first segment in ``edges``."""
import base64
import json
import os
from pathlib import Path

import numpy as np
import pytest

from simcase.studio import cad_replay

NO_FACE = 2**32 - 1


def decoded(text, dtype):
    return np.frombuffer(base64.b64decode(text), dtype=dtype)


def body(id, faces, edges, edge_faces, lo=0.0):
    """A protocol 5 body with ``faces`` faces, one display triangle each, and the given lines."""
    return {"id": id, "measure": {"faces": faces, "bbox": {"min": [lo, 0, 0], "max": [lo + 10, 10, 10]}},
            "face_table": [{"index": i, "reference": f"{id}/f/{i}", "sources": [f"f/{i}"]} for i in range(faces)],
            "mesh": {"vertices_mm": [lo, 0, 0, lo + 1, 0, 0, lo, 1, 0], "triangles": [[0, 1, 2]] * faces,
                     "owners": list(range(faces)), "edges_mm": edges, "edge_faces": edge_faces}}


def test_pairs_and_first_segments_over_two_bodies():
    result = {"bodies": [
        body("body1", 3, [[[0, 0, 0], [1, 0, 0], [2, 0, 0]], [[0, 0, 0], [0, 1, 0]]], [[0, 2], [1]]),
        body("body2", 2, [[[20, 0, 0], [21, 0, 0]], [[20, 0, 0], [20, 0, 1], [20, 0, 2], [20, 0, 3]]],
             [[1, 0], [0]], lo=20)]}
    view = cad_replay._display(result)
    pairs = decoded(view["edge_faces"], "<u4").reshape(-1, 2)
    assert pairs.tolist() == [[0, 2], [1, NO_FACE], [3 + 1, 3 + 0], [3 + 0, NO_FACE]]   # body2's faces start at 3
    assert decoded(view["edge_first"], "<u4").tolist() == [0, 2, 3, 4]
    segments = decoded(view["edges"], "<f4").reshape(-1, 6)
    assert len(segments) == 2 + 1 + 1 + 3                                                  # points - 1 per line
    origin = np.asarray(view["origin_m"])
    assert np.allclose(segments[4, :3], np.array([20, 0, 0]) / 1000 - origin, atol=1e-7)  # body2's second edge


def test_a_line_of_one_point_is_not_an_edge():
    result = {"bodies": [body("body1", 2, [[[0, 0, 0]], [[0, 0, 0], [1, 0, 0]]], [[0], [0, 1]])]}
    view = cad_replay._display(result)
    assert decoded(view["edge_faces"], "<u4").tolist() == [0, 1]
    assert decoded(view["edge_first"], "<u4").tolist() == [0]


def test_a_face_without_display_triangles_is_listed_with_none():
    """A kernel tessellation may give a face no triangle (a horn torus, R = r): the empty lists are read as
    integers, and the face is listed with no triangles instead of failing the replay."""
    empty = body("body1", 1, [[[0, 0, 0], [1, 0, 0]]], [[0]])
    empty["mesh"].update(vertices_mm=[], triangles=[], owners=[])
    view = cad_replay._display({"bodies": [empty]})
    assert [f["triangle_count"] for f in view["faces"]] == [0]
    assert decoded(view["indices"], "<u4").size == 0 and decoded(view["positions"], "<f4").size == 0
    two = body("body1", 2, [[[0, 0, 0], [1, 0, 0]]], [[0, 1]])
    two["mesh"].update(triangles=[[0, 1, 2]], owners=[1])
    view = cad_replay._display({"bodies": [two]})
    assert [(f["first_triangle"], f["triangle_count"]) for f in view["faces"]] == [(0, 0), (0, 1)]
    assert decoded(view["triangle_faces"], "<u4").tolist() == [1]


@pytest.mark.parametrize("edge_faces", [[[]], [[0, 1, 2]], [[3]], [[0, -1]]])
def test_invalid_edge_faces_are_refused(edge_faces):
    with pytest.raises(ValueError):
        cad_replay._display({"bodies": [body("body1", 3, [[[0, 0, 0], [1, 0, 0]]], edge_faces)]})


def test_lines_and_faces_must_pair_up():
    with pytest.raises(ValueError):
        cad_replay._display({"bodies": [body("body1", 3, [[[0, 0, 0], [1, 0, 0]]], [[0], [1]])]})


def test_a_replayed_ring_keeps_both_faces_of_each_edge():
    """The pinned worker: the N1 ring's edges each bound two faces, and a seam bounds one."""
    if not os.environ.get("OPENPHYSICS_CAD_WORKER"):
        pytest.skip("Pinned CAD worker required")
    corpus = json.loads((Path(__file__).parent / "cad_analysis_cases.json").read_text(encoding="utf-8"))
    reply = cad_replay.replay(corpus["fixtures"]["ring"])
    assert reply["ok"] is not False, reply
    view = reply["display"]
    pairs = decoded(view["edge_faces"], "<u4").reshape(-1, 2)
    first = decoded(view["edge_first"], "<u4")
    segments = len(decoded(view["edges"], "<f4")) // 6
    assert len(first) == len(pairs) and first[0] == 0
    assert np.all(np.diff(first) >= 1) and first[-1] < segments
    faces = len(view["faces"])
    assert np.all(pairs[:, 0] < faces)
    assert np.all((pairs[:, 1] < faces) | (pairs[:, 1] == NO_FACE))
    assert np.any(pairs[:, 1] < faces)                       # the rims bound a cap and a wall
    assert np.any(pairs[:, 1] == NO_FACE)                    # a seam of a wall bounds one face
