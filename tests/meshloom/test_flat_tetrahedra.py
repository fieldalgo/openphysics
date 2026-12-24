# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``remove_flats``: tetrahedra without volume between two close sampled cylinders (four given points on one circle)."""
import json
from pathlib import Path

import numpy as np
import pytest

import meshloom

pytestmark = pytest.mark.skipif(not meshloom.kernel_available(), reason="needs the compiled kernel")
INPUT = json.loads((Path(__file__).parent / "data" / "close_cylinders.json").read_text(encoding="utf-8"))


def mesh(**options):
    return meshloom.generate3d(np.array(INPUT["points"]), INPUT["facets"], h=INPUT["h"], locked_facets=INPUT["locked_facets"],
                               region_points=[(tuple(p), name) for p, name in INPUT["region_points"]], **options)


def shape(m):
    """6 V over the cube of the longest edge, and the volumes."""
    p = m["nodes"][m["tetrahedra"]]
    six = np.linalg.det(p[:, 1:] - p[:, :1])
    longest = np.max([np.linalg.norm(p[:, a] - p[:, b], axis=1) for a in range(4) for b in range(a)], axis=0)
    return six / longest**3, six / 6


def test_the_flat_tetrahedron_is_replaced_and_nothing_else_moves():
    before, after = mesh(), mesh(remove_flats=True)
    assert np.count_nonzero(shape(before)[0] < 1e-9) == 1 and before["stats"]["flats_left"] == 1
    assert shape(after)[0].min() > 1e-2 and after["stats"]["flats_left"] == 0 and after["stats"]["flat_removals"] == 1
    assert len(after["nodes"]) == len(before["nodes"]) + 1
    for i in range(len(before["region_names"])):
        volume = [shape(m)[1][m["regions"] == i].sum() for m in (before, after)]
        assert volume[0] == pytest.approx(volume[1], rel=1e-12)
    corners = lambda m: sorted(tuple(sorted(map(tuple, m["nodes"][f].tolist()))) for f in np.concatenate(list(m["boundary_faces"].values())))    # noqa: E731
    assert corners(before) == corners(after)
    given = after["node_source"] >= 0
    assert np.count_nonzero(given) >= len(INPUT["points"])


def test_a_mesh_without_one_is_the_same_bit_for_bit():
    cube = np.array([[x, y, z] for x in (0.0, 1) for y in (0.0, 1) for z in (0.0, 1)])
    facets = [[[0, 1, 3, 2]], [[4, 6, 7, 5]], [[0, 4, 5, 1]], [[2, 3, 7, 6]], [[0, 2, 6, 4]], [[1, 5, 7, 3]]]
    a, b = (meshloom.generate3d(cube, facets, h=0.3, remove_flats=flag) for flag in (False, True))
    assert a["nodes"].tobytes() == b["nodes"].tobytes() and a["tetrahedra"].tobytes() == b["tetrahedra"].tobytes()


def test_the_answer_does_not_depend_on_the_threads():
    a, b = mesh(remove_flats=True), mesh(remove_flats=True, threads=3)
    assert a["nodes"].tobytes() == b["nodes"].tobytes() and a["tetrahedra"].tobytes() == b["tetrahedra"].tobytes()
