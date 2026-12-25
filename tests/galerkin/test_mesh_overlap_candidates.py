# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D mesh overlap check finds its candidates within each triangle's own reach.

The thermal and elasticity mesh checks reject overlapping triangle interiors.
With r the largest centroid-to-vertex distance of a triangle, two interiors can
overlap only if |c_i - c_k| < r_i + r_k. The checks used to query every centroid
with r_i + max(r), so one large triangle made every query cover most of the
mesh. They now query each centroid with 2*r_i and keep a pair found from either
side.

Pre-registered criteria:
  G1  after the strict filter the candidate pairs equal a chunked O(M^2) brute
      force, and include every pair the old query kept;
  G2  a crafted overlap with radius ratio 1e3 still raises, and touching
      triangles still pass the overlap test, in both checks;
  G3  on a graded annulus (M = 6400) the centroid query of each check returns
      at most 50*M indices. The old query returns about 24 million there; it
      is not run.
The old query stays below as a private reference, so nothing is stored.
"""
from collections import Counter

import numpy as np
import pytest
from scipy.spatial import Delaunay, cKDTree

import galerkin.core.triangles as triangles
from galerkin.elasticity import solve_elasticity
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.thermal import solve_steady_heat

OVERLAP = "mesh triangles have overlapping interiors"


def _discs(nodes, triangles):
    # The mesh check's own expressions, so the filter below sees identical floats.
    q = np.asarray(nodes, dtype=float)[np.asarray(triangles)]
    centers = q.mean(axis=1)
    return centers, np.linalg.norm(q-centers[:, None], axis=2).max(axis=1)


def _strict(centers, radii, i, ids):
    # The mesh check's strict filter, verbatim.
    return ids[np.linalg.norm(centers[ids]-centers[i], axis=1) < radii[ids]+radii[i]]


def _new_pairs(centers, radii):
    candidates, kept = set(), set()
    for i, ids in triangles.overlap_candidates(centers, radii):
        assert np.all(ids > i) and np.all(np.diff(ids) > 0)
        candidates.update((i, int(k)) for k in ids)
        kept.update((i, int(k)) for k in _strict(centers, radii, i, ids))
    return candidates, kept


def _old_pairs(centers, radii, chunk=256):
    """The query the checks used before this change, after the strict filter.

    The same per-centroid query with radius r_i + max(r), run on blocks of
    centroids: each centroid gets the same list, with bounded memory.
    """
    tree, kept = cKDTree(centers), set()
    for start in range(0, len(centers), chunk):
        stop = min(start+chunk, len(centers))
        found = tree.query_ball_point(centers[start:stop], radii[start:stop]+radii.max())
        for i, candidates in enumerate(found, start):
            ids = np.array([k for k in candidates if k > i], dtype=int)
            if len(ids):
                kept.update((i, int(k)) for k in _strict(centers, radii, i, ids))
    return kept


def _brute_force(centers, radii, chunk=256):
    """Every pair i < k with |c_i - c_k| < r_i + r_k, one block of rows at a time.

    Same arithmetic as the strict filter: c_k - c_i, its 2-norm, r_k + r_i.
    """
    every, kept = np.arange(len(centers)), set()
    for start in range(0, len(centers), chunk):
        rows = every[start:start+chunk]
        distance = np.linalg.norm(centers[None, :, :]-centers[rows, None, :], axis=2)
        hit = (distance < radii[None, :]+radii[rows, None]) & (every[None, :] > rows[:, None])
        a, b = np.nonzero(hit)
        kept.update(zip(rows[a].tolist(), b.tolist()))
    return kept


def _delaunay(points, seed):
    # Points crowd into one corner, so sizes span orders of magnitude and the
    # convex hull adds long slivers: the case that made the old query global.
    xy = np.random.default_rng(seed).random((points, 2))**3
    return xy, Delaunay(xy).simplices


def _grid(spacing, origin):
    mesh = rectangle_mesh(30*spacing, 20*spacing, 30, 20)
    return mesh.nodes+origin, mesh.triangles


def _graded_annulus(per_ring=32, layers=100, ratio=1.1):
    """Rings of radius ratio**k, alternate rings turned by half a step."""
    angle = 2*np.pi*np.arange(per_ring)/per_ring
    nodes = np.vstack([ratio**k*np.column_stack([np.cos(angle+(k % 2)*np.pi/per_ring),
                                                 np.sin(angle+(k % 2)*np.pi/per_ring)])
                       for k in range(layers+1)])
    triangles = []
    for k in range(layers):
        a, b = k*per_ring, (k+1)*per_ring
        for j in range(per_ring):
            n = (j+1) % per_ring
            triangles += ([[a+j, a+n, b+j], [a+n, b+n, b+j]] if k % 2 == 0 else
                          [[a+j, a+n, b+n], [a+j, b+n, b+j]])
    return nodes, np.array(triangles)


MESHES = {
    "delaunay-200": lambda: _delaunay(110, 1),
    "delaunay-800": lambda: _delaunay(410, 2),
    "delaunay-2000": lambda: _delaunay(1010, 3),
    # Integer centroids: radii tie exactly and many pairs sit at exactly r_i + r_k.
    "grid-exact-ties": lambda: _grid(3., np.array([0., 0.])),
    # The same ties broken only by rounding, on both sides of the strict bound.
    "grid-rounded-ties": lambda: _grid(.1, np.array([.37, .185])),
    "graded-annulus": _graded_annulus,
}


@pytest.mark.parametrize("name", MESHES)
def test_g1_candidates_after_strict_filter_equal_brute_force(name):
    centers, radii = _discs(*MESHES[name]())
    candidates, kept = _new_pairs(centers, radii)
    brute = _brute_force(centers, radii)
    assert kept == brute
    assert brute <= candidates
    if name != "graded-annulus":  # the old query returns ~24 million indices there
        assert _old_pairs(centers, radii) <= kept
    print(f"{name}: M={len(centers)} candidates={len(candidates)} strict={len(brute)}")


def test_g1_meshes_have_the_intended_sizes():
    sizes = {name: len(build()[1]) for name, build in MESHES.items()}
    assert 150 <= sizes["delaunay-200"] <= 250
    assert 700 <= sizes["delaunay-800"] <= 900
    assert 1800 <= sizes["delaunay-2000"] <= 2200
    assert sizes["graded-annulus"] == 6400
    # Exact: integer coordinates and centroids leave nothing to round.
    assert np.ptp(_discs(*MESHES["grid-exact-ties"]())[1]) == 0
    radii = _discs(*MESHES["grid-rounded-ties"]())[1]
    assert np.ptp(radii) <= 1e-12*radii.max()


@pytest.mark.parametrize("name", ["delaunay-800", "graded-annulus"])
def test_candidates_do_not_depend_on_the_query_block(name):
    # The helper queries centroids in blocks; any block size gives the same pairs.
    centers, radii = _discs(*MESHES[name]())

    def listed(block):
        return [(i, ids.tolist()) for i, ids in
                triangles.overlap_candidates(centers, radii, block=block)]
    whole = listed(len(centers))
    for block in (1, 7, 4096):
        assert listed(block) == whole


def _big_around_small(small_first):
    # Similar right triangles, the small one inside the large one: r ratio 1e3.
    big = [[0., 0.], [1000., 0.], [0., 1000.]]
    small = [[100., 100.], [101., 100.], [100., 101.]]
    nodes = small+big if small_first else big+small
    return Mesh(nodes, [[0, 1, 2], [3, 4, 5]], {})


def _thermal(mesh):
    return solve_steady_heat(mesh, thermal_conductivity=1., prescribed_temperature={0: 300.})


def _elasticity(mesh):
    fixed = {(node, component): 0. for node in (0, 1) for component in (0, 1)}
    return solve_elasticity(mesh, youngs_modulus=1e9, poisson_ratio=.3, plane="stress",
                            prescribed_displacement=fixed, body_force_density=(0., -1e3))


CHECKS = {"thermal": _thermal, "elasticity": _elasticity}


@pytest.mark.parametrize("small_first", [True, False])
@pytest.mark.parametrize("check", CHECKS)
def test_g2_overlap_across_radius_ratio_1e3_still_raises(check, small_first):
    mesh = _big_around_small(small_first)
    centers, radii = _discs(mesh.nodes, mesh.triangles)
    small, big = np.argsort(radii)
    assert radii[big]/radii[small] == pytest.approx(1e3, rel=1e-12)
    # The small triangle's own query cannot reach the large centroid; only the
    # large triangle's query finds the pair.
    assert np.linalg.norm(centers[big]-centers[small]) > 2*radii[small]
    with pytest.raises(ValueError, match=OVERLAP):
        CHECKS[check](mesh)


def _sliver_on_small():
    # A 1000 m sliver shares its 1 m base with a unit equilateral triangle.
    nodes = [[0., 0.], [1., 0.], [.5, 1000.], [.5, -np.sqrt(.75)]]
    return Mesh(nodes, [[0, 1, 2], [1, 0, 3]], {})


def _small_touching_big_edge():
    # The small triangle's apex lies inside the large triangle's bottom edge.
    nodes = [[0., 0.], [1000., 0.], [0., 1000.], [500., 0.], [499.5, -.5], [500.5, -.5]]
    return Mesh(nodes, [[0, 1, 2], [3, 4, 5]], {})


@pytest.mark.parametrize("check", CHECKS)
def test_g2_touching_triangles_still_pass_the_overlap_test(check):
    shared = _sliver_on_small()
    radii = _discs(shared.nodes, shared.triangles)[1]
    assert radii.max()/radii.min() > 1e3
    CHECKS[check](shared)  # a conforming mesh: accepted and solved
    touching = _small_touching_big_edge()
    radii = _discs(touching.nodes, touching.triangles)[1]
    assert radii.max()/radii.min() > 1e3
    # Rejected, but by the later hanging-node test: the interiors only touch.
    with pytest.raises(ValueError, match="nonconforming mesh: node inside an edge"):
        CHECKS[check](touching)


def _counting_tree(returned):
    class CountingTree(cKDTree):
        def query_ball_point(self, x, r, *args, **kwargs):
            found = super().query_ball_point(x, r, *args, **kwargs)
            if np.ndim(r):  # one radius per centroid: the overlap query
                returned.append(sum(map(len, found)))
            return found
    return CountingTree


# Both solvers check meshes with galerkin.core.triangles.triangle_geometry;
# elasticity accepts either triangle orientation.
GEOMETRY = {"thermal": (triangles.triangle_geometry, [triangles]),
            "elasticity": (lambda mesh: triangles.triangle_geometry(mesh, counterclockwise=False), [triangles])}


@pytest.mark.parametrize("check", GEOMETRY)
def test_g3_graded_annulus_query_is_local(check, monkeypatch):
    nodes, triangles = _graded_annulus()
    mesh = Mesh(nodes, triangles, {})
    radii = _discs(mesh.nodes, mesh.triangles)[1]
    assert len(triangles) == 6400 and radii.max()/radii.min() > 1e4
    function, modules = GEOMETRY[check]
    returned = []
    for module in modules:
        monkeypatch.setattr(module, "cKDTree", _counting_tree(returned))
    function(mesh)  # a valid conforming mesh
    assert returned, "the centroid query was not observed"
    assert sum(returned) <= 50*len(triangles)
    print(f"{check}: M={len(triangles)} returned={sum(returned)} in {len(returned)} queries")


def _corners(nodes, triangle_nodes):
    return np.asarray(nodes, dtype=float)[np.asarray(triangle_nodes)]


@pytest.mark.parametrize("block", [7, 4096])
@pytest.mark.parametrize("name", MESHES)
def test_streamed_pairs_are_the_strict_pairs_with_overlapping_boxes(name, block):
    # The mesh check tests its pairs block by block (_close_pairs): each strict pair whose boxes overlap, once.
    nodes, t = MESHES[name]()
    centers, radii = _discs(nodes, t)
    q = _corners(nodes, t)
    low, high = q.min(axis=1), q.max(axis=1)
    listed = [(int(i), int(k)) for lo, hi in triangles._close_pairs(q, centers, radii, block) for i, k in zip(lo, hi)]
    assert len(set(listed)) == len(listed)
    expected = {(i, k) for i, k in _brute_force(centers, radii)
                if np.all(low[i] < high[k]) and np.all(low[k] < high[i])}
    assert set(listed) == expected


def _every_pair_overlaps(q, centers, radii):
    """The check before the streamed pairs: the same test on every strict pair, boxes not looked at."""
    for i, k in sorted(_brute_force(centers, radii)):
        a, b = q[i]-centers[i], q[k]-centers[i]
        edges = np.concatenate([np.roll(a, -1, axis=0)-a, np.roll(b, -1, axis=0)-b])
        axes = np.stack([-edges[:, 1], edges[:, 0]], axis=1)/np.linalg.norm(edges, axis=1)[:, None]
        pa, pb = a @ axes.T, b @ axes.T
        gap = np.minimum(pa.max(axis=0), pb.max(axis=0))-np.maximum(pa.min(axis=0), pb.min(axis=0))
        if np.all(gap > 1e-12*max(radii[i], radii[k])):
            return True
    return False


def test_the_verdict_is_that_of_every_strict_pair():
    rng, verdicts = np.random.default_rng(11), []
    for trial in range(300):
        q = rng.normal(size=(4, 1, 2))*rng.choice([0.7, 2.0, 4.0]) + rng.normal(size=(4, 3, 2))*[1.0, rng.choice([1.0, 0.02])]
        centers = q.mean(axis=1)
        radii = np.linalg.norm(q-centers[:, None], axis=2).max(axis=1)
        verdicts.append(triangles._interiors_overlap(q, centers, radii, block=int(rng.integers(1, 6))))
        assert verdicts[-1] == _every_pair_overlaps(q, centers, radii), trial
    assert 50 < sum(verdicts) < 250


@pytest.mark.parametrize("moved, overlaps", [(0, False), (3, True)])
def test_a_fan_is_judged_in_chunks_of_bounded_size(moved, overlaps, monkeypatch):
    # Every pair of a fan's triangles is close, so a block's pairs are many times the block; they are tested in chunks.
    n = 600
    angle = np.linspace(0, 2*np.pi, n+1)
    rim = np.column_stack([np.cos(angle), np.sin(angle)])
    q = np.stack([np.zeros((n, 2)), rim[:-1], rim[1:]], axis=1)
    if moved:
        q[n//2, 2] = rim[(n//2+moved) % n]
    centers = q.mean(axis=1)
    radii = np.linalg.norm(q-centers[:, None], axis=2).max(axis=1)
    sizes, bounds = [], triangles._projection_bounds
    monkeypatch.setattr(triangles, "_projection_bounds", lambda x, *rest: sizes.append(len(x)) or bounds(x, *rest))
    for block, chunk in ((512, 1 << 16), (n, 1000), (7, 64)):
        sizes.clear()
        assert triangles._interiors_overlap(q, centers, radii, block=block, chunk=chunk) is overlaps
        assert 0 < max(sizes) <= chunk


def _wound_strip(rng):
    """A strip of counter-clockwise triangles around the origin; past one turn it may cover its own start."""
    m, turns, width = int(rng.integers(8, 80)), rng.uniform(0.5, 2.5), rng.uniform(0.05, 0.6)
    angle = np.linspace(0, 2*np.pi*turns, m)
    inner = np.column_stack([np.cos(angle), np.sin(angle)])*(1+rng.uniform(0, 0.12)*angle)[:, None]
    k = np.arange(m-1)
    return np.concatenate([inner, inner*(1+width)]), np.concatenate([np.column_stack([k, k+m, k+m+1]), np.column_stack([k, k+m+1, k+1])])


def _moved_delaunay(rng):
    """Points' Delaunay triangles, some left out, then some points moved: triangles may turn over or lie on others."""
    points = rng.uniform(size=(int(rng.integers(6, 60)), 2))*[1, rng.choice([1, 0.05])]
    found = Delaunay(points).simplices
    found = found[rng.random(len(found)) < rng.choice([0.8, 1.0])]
    used, found = np.unique(found, return_inverse=True)
    moved = rng.random(len(used)) < 0.3
    return points[used]+moved[:, None]*rng.normal(size=(len(used), 2))*rng.choice([0.0, 0.003, 0.03]), found.reshape(-1, 3)


def test_the_boundary_triangles_give_the_verdict_of_all_pairs():
    """An overlap is found from a triangle with an exterior edge (``_boundary_triangles`` has why), whatever the mesh."""
    rng, verdicts = np.random.default_rng(5), {_wound_strip: [], _moved_delaunay: []}
    for trial in range(400):
        make = (_wound_strip, _moved_delaunay)[trial % 2]
        nodes, t = make(rng)
        if len(t) < 2:
            continue
        q = nodes[t]
        d = q[:, 1:]-q[:, :1]
        det = d[:, 0, 0]*d[:, 1, 1]-d[:, 0, 1]*d[:, 1, 0]
        centers, radii = _discs(nodes, t)
        _edges, counts, slots = triangles.edge_table(t, len(nodes))
        some = triangles._boundary_triangles(t, det, counts, slots)
        verdict = triangles._interiors_overlap(q, centers, radii)
        assert triangles._interiors_overlap(q, centers, radii, chosen=some, block=int(rng.integers(1, 40))) == verdict, trial
        if some is not None:
            uses = Counter(frozenset((int(one[i-1]), int(one[i]))) for one in t for i in range(3))
            assert some.tolist() == [k for k, one in enumerate(t)
                                     if any(uses[frozenset((int(one[i-1]), int(one[i])))] == 1 for i in range(3))]
        verdicts[make].append(verdict)
    assert all(0.1 < np.mean(v) < 0.9 for v in verdicts.values()), {k.__name__: np.mean(v) for k, v in verdicts.items()}
