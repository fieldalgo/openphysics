# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``unfold``: triangles of flat faces that would turn over beside a curved edge are cut anew. The interface; what it makes of such
triangles, on one side of a face and on both, is tested where Studio's meshes for curved elements are."""
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

#: the thin triangle 0 1 2 in the triangle 0 1 3 of the plane z = 0, and one node below it
NODES = np.array([(0, 0, 0), (1, 0, 0), (0.25, 0.125, 0), (0.5, 1, 0), (0.5, 0.375, -1)], dtype=float)
FACE = [(0, 1, 2), (1, 3, 2), (3, 0, 2)]
CELLS = np.array([(1, 0, 2, 4), (3, 1, 2, 4), (0, 3, 2, 4)])
ARC = [(0, 1)], [(0.5, 0.0625, 0.0)]


def test_other_facets_keep_their_triangles_and_their_order():
    assert (np.linalg.det(NODES[CELLS][:, 1:] - NODES[CELLS][:, :1]) > 0).all()
    side = [(0, 1, 4)]
    nodes, cells, regions, faces, counts = meshloom.unfold(NODES, CELLS, [0, 0, 0], [side, FACE, []], [False, True, True], *ARC)
    assert counts["flips"] + counts["nodes"] > 0 and counts["left"] == 0
    assert np.array_equal(nodes[:5], NODES) and len(regions) == len(cells)
    assert [len(f) for f in faces][::2] == [1, 0] and faces[0].tolist() == [list(side[0])] and len(faces[1]) > 0
    # the edges' order and direction do not matter
    again = meshloom.unfold(NODES, CELLS, [0, 0, 0], [side, FACE, []], [False, True, True], [(1, 0)], ARC[1])
    assert np.array_equal(again[0], nodes) and np.array_equal(again[1], cells)


def test_none_without_a_folded_triangle():
    assert meshloom.unfold(NODES, CELLS, [0, 0, 0], [FACE], [True], [], []) is None
    assert meshloom.unfold(NODES, CELLS, [0, 0, 0], [FACE], [False], *ARC) is None


def test_malformed_input_is_refused():
    for bad in (dict(tetrahedra=CELLS + 2), dict(regions=[0, 0]), dict(middles=[]), dict(middles=[(math.nan, 0, 0)]), dict(free=[]),
                dict(regions=[0, 0, 1], least_volume=[0.0])):
        given = dict(dict(nodes=NODES, tetrahedra=CELLS, regions=[0, 0, 0], facet_faces=[FACE], free=[True], curved_edges=ARC[0],
                          middles=ARC[1]), **bad)
        with pytest.raises(ValueError):
            meshloom.unfold(**given)
