# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The refinement's edge queries come from Qhull's own adjacency; they must answer as the
sort of the 3T edge keys they replaced.

* Segment presence: ``_edges_present`` reads ``vertex_neighbor_vertices`` instead of
  looking each segment's key up among the sorted edge keys (``_edge_keys``).
* Region classification: ``_classify`` links triangles across unconstrained edges with
  ``neighbors`` instead of pairing equal keys in the sorted list, and picks each
  component's largest triangle with one ``np.unique`` instead of a Python loop.

The old implementations are kept here as references and compared on Delaunay
triangulations of built domains with extra points, where some segments are missing from
the triangulation (so regions leak into each other) and some triangles are degenerate.
That ``generate`` reuses its last round's triangulation instead of computing it again is
checked by the SIPI template meshes listed in the changelog, not here.
"""

import numpy as np
import pytest
from scipy.spatial import Delaunay

from meshine import Circle, Domain, rectangle
from meshine.geometry import points_in_loops
from meshine.refine import AREA_EPS, _classify, _edges_present, _longest_edge_squared


# ---- the implementations before this change, kept as references ----------------------

def _old_edge_keys(simp, n):
    simp = simp.astype(np.int64)
    e = np.vstack([simp[:, [0, 1]], simp[:, [1, 2]], simp[:, [2, 0]]])
    return np.unique(np.minimum(e[:, 0], e[:, 1]) * n + np.maximum(e[:, 0], e[:, 1]))


def _old_classify(P, simp, regions, seg_keys=None):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    n = len(P)
    T = len(simp)
    simp = simp.astype(np.int64)
    p = P[simp]
    area2 = ((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
             - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    degenerate = np.abs(area2) <= AREA_EPS * _longest_edge_squared(p)
    e = np.vstack([simp[:, [0, 1]], simp[:, [1, 2]], simp[:, [2, 0]]])
    keys = np.minimum(e[:, 0], e[:, 1]) * n + np.maximum(e[:, 0], e[:, 1])
    owner = np.tile(np.arange(T), 3)
    order = np.argsort(keys, kind="stable")
    ks, ow = keys[order], owner[order]
    same = ks[1:] == ks[:-1]
    if seg_keys is not None and len(seg_keys):
        same &= ~np.isin(ks[1:], seg_keys)
    a, b = ow[:-1][same], ow[1:][same]
    graph = coo_matrix((np.ones(len(a)), (a, b)), shape=(T, T))
    ncomp, labels = connected_components(graph, directed=False)
    rep = np.full(ncomp, -1, dtype=int)
    big = np.where(degenerate, -1.0, np.abs(area2))
    for t in np.argsort(-big):
        if rep[labels[t]] < 0:
            rep[labels[t]] = t
    cent = p[rep].mean(axis=1)
    comp_region = np.full(ncomp, -1, dtype=int)
    for r, reg in enumerate(regions):
        polys = [P[np.array(lp)] for lp in reg.loops]
        hit = points_in_loops(cent, polys) & (comp_region < 0)
        comp_region[hit] = r
    region_id = comp_region[labels]
    region_id[degenerate] = -1
    return region_id, degenerate


# ---- inputs ------------------------------------------------------------------------------

def _domains():
    yield (Domain(size=0.5)
           .add_region("box", rectangle(0, 0, 4, 2), holes=[rectangle(1, 0.5, 2, 1.5), Circle((3, 1), 0.4, n=16)])
           .add_region("core", rectangle(1, 0.5, 2, 1.5), size=0.2))
    yield (Domain(size=0.2)
           .add_region("air", rectangle(-2, 0, 2, 2), holes=[rectangle(-0.5, 0, 0.5, 0.05)])
           .add_region("sub", rectangle(-2, -1, 2, 0)))   # a thin trace hole on the interface


def _triangulations(seed):
    rng = np.random.default_rng(seed)
    for d in _domains():
        pts, segs, regions = d.build("outer")
        lo, hi = pts.min(axis=0), pts.max(axis=0)
        extra = lo + (hi - lo) * rng.random((int(rng.integers(0, 400)), 2))
        if seed % 2:                                # on a lattice: cocircular and collinear points
            extra = np.round(extra * 4) / 4
        P = np.unique(np.vstack([pts, extra]), axis=0)[::-1]
        index = {tuple(q): i for i, q in enumerate(P)}
        order = np.array([index[tuple(q)] for q in pts])
        seg_arr = np.array([(order[s.a], order[s.b]) for s in segs], dtype=np.int64)
        for r in regions:
            r.loops = [[int(order[v]) for v in lp] for lp in r.loops]
        on_segment = np.zeros(len(P), dtype=bool)
        on_segment[seg_arr.ravel()] = True
        yield P, Delaunay(P), seg_arr, regions, on_segment


# ---- the comparisons -------------------------------------------------------------------------

@pytest.mark.parametrize("seed", range(8))
def test_segment_presence_from_qhull_equals_the_edge_key_lookup(seed):
    for P, tri, seg_arr, _, _ in _triangulations(seed):
        keys = np.minimum(seg_arr[:, 0], seg_arr[:, 1]) * len(P) + np.maximum(seg_arr[:, 0], seg_arr[:, 1])
        old = np.isin(keys, _old_edge_keys(tri.simplices, len(P)))
        # both directions of each pair, and every edge of the triangulation
        np.testing.assert_array_equal(_edges_present(tri.vertex_neighbor_vertices, seg_arr), old)
        np.testing.assert_array_equal(_edges_present(tri.vertex_neighbor_vertices, seg_arr[:, ::-1]), old)
        simp = tri.simplices.astype(np.int64)
        every = np.vstack([simp[:, [0, 1]], simp[:, [1, 2]], simp[:, [2, 0]]])
        assert _edges_present(tri.vertex_neighbor_vertices, every).all()


@pytest.mark.parametrize("seed", range(8))
def test_classification_from_qhull_neighbors_equals_the_sorted_edges(seed):
    checked = 0
    for P, tri, seg_arr, regions, on_segment in _triangulations(seed):
        simp = tri.simplices.astype(np.int64)
        keys = np.minimum(seg_arr[:, 0], seg_arr[:, 1]) * len(P) + np.maximum(seg_arr[:, 0], seg_arr[:, 1])
        for seg_keys in (keys, None, keys[:0]):
            new = _classify(P, simp, regions, seg_keys, tri.neighbors, on_segment)
            old = _old_classify(P, simp, regions, seg_keys)
            np.testing.assert_array_equal(new[0], old[0])
            np.testing.assert_array_equal(new[1], old[1])
            checked += 1
    assert checked == 6


def test_segment_keys_do_not_overflow_int32():
    # Qhull returns int32 simplices; with > 46341 points min*n + max exceeds 2^31
    n = 60000
    P = np.zeros((n, 2))
    P[[1, 59998, 59999, 59997]] = [[0, 0], [1, 0], [0, 1], [1, 1]]
    simp = np.array([[59999, 59998, 1], [59998, 59999, 59997]], dtype=np.int32)
    neighbors = np.array([[-1, -1, 1], [-1, -1, 0]], dtype=np.int32)
    on_segment = np.zeros(n, dtype=bool)
    on_segment[[59998, 59999]] = True
    key = np.array([59998 * n + 59999], dtype=np.int64)
    regions = []
    # the shared edge (59998, 59999) is a segment: the two triangles stay apart
    _, degenerate = _classify(P, simp, regions, key, neighbors, on_segment)
    assert not degenerate.any()
    from meshine.refine import _unconstrained_links
    a, _ = _unconstrained_links(simp.astype(np.int64), neighbors, on_segment, key)
    assert len(a) == 0
    a, _ = _unconstrained_links(simp.astype(np.int64), neighbors, on_segment, None)
    assert len(a) == 1
