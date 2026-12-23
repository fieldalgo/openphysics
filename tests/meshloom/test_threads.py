# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``threads`` of ``meshloom.generate3d`` and ``meshloom._core.mesh_plc``.

Refinement in a thread pool of ``threads`` threads gives the mesh and the stats of one
thread, bit for bit: the flip passes test candidates in parallel on a snapshot and the
sequential pass reuses a result only where the snapshot still holds. The unit cube at
h = 0.1 has enough interior faces and edges (over 4096) for the parallel tests to run.
"""

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

CUBE_POINTS = np.array([[x, y, z] for z in (0, 1) for y in (0, 1) for x in (0, 1)], dtype=float)
CUBE_FACETS = [[[0, 1, 3, 2]], [[4, 6, 7, 5]], [[0, 4, 5, 1]], [[2, 3, 7, 6]], [[0, 2, 6, 4]], [[1, 5, 7, 3]]]


def _same(a, b):
    assert a.keys() == b.keys()
    for k in a:
        x, y = a[k], b[k]
        if isinstance(x, dict):
            _same(x, y)
        elif isinstance(x, list):
            assert len(x) == len(y)
            for u, v in zip(x, y):
                np.testing.assert_array_equal(u, v)
        elif isinstance(x, np.ndarray):
            assert x.dtype == y.dtype
            np.testing.assert_array_equal(x, y)
        else:
            assert x == y, k


@pytest.mark.parametrize("threads", [2, 4])
def test_generate3d_mesh_is_the_same_for_any_thread_count(threads):
    one = meshloom.generate3d(CUBE_POINTS, CUBE_FACETS, h=0.1)
    many = meshloom.generate3d(CUBE_POINTS, CUBE_FACETS, h=0.1, threads=threads)
    assert len(one["tetrahedra"]) > 5000
    _same(one, many)


@pytest.mark.parametrize("threads", [2, 4])
def test_a_mesh_inside_a_locked_surface_is_the_same_for_any_thread_count(threads):
    """Studio CAD's case: no point moves on the surface, and smoothing moves those inside, in parallel."""
    from test_locked_steiner import triangulated_cube
    points, facets = triangulated_cube(8)
    given = dict(points=points, facets=facets, h=0.09, locked_facets=list(range(len(facets))), quality="practical")
    one = meshloom.generate3d(**given)
    assert len(one["tetrahedra"]) > 5000 and one["stats"]["smooth_moves"] > 1000
    _same(one, meshloom.generate3d(**given, threads=threads))


def test_mesh_plc_accepts_threads():
    from meshloom._core import mesh_plc

    one = mesh_plc(CUBE_POINTS, CUBE_FACETS, h=0.1, ratio=meshloom.PRACTICAL_RATIO)
    many = mesh_plc(CUBE_POINTS, CUBE_FACETS, h=0.1, ratio=meshloom.PRACTICAL_RATIO, threads=3)
    _same(one, many)


def test_threads_accepts_numpy_integers():
    m = meshloom.generate3d(CUBE_POINTS, CUBE_FACETS, h=0.5, threads=np.int64(2))
    assert len(m["tetrahedra"]) > 0


@pytest.mark.parametrize("bad, error", [(0, ValueError), (-1, ValueError), (True, TypeError), (2.0, TypeError),
                                        ("2", TypeError), (None, TypeError)])
def test_threads_refuses_other_values(bad, error):
    with pytest.raises(error, match="threads"):
        meshloom.generate3d(CUBE_POINTS, CUBE_FACETS, h=0.5, threads=bad)
