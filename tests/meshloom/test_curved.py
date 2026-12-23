# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes prepared for ten-node tetrahedra with curved edges: ``unfold`` (flat faces beside an arc; more in
tests/simcase/test_studio_cad_round.py) and ``thicken`` (thin tetrahedra worked on from inside)."""
import hashlib
import json
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

FACES = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])
EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
LAYER = 0.0625


def volumes(x, t):
    return np.linalg.det(x[t][:, 1:] - x[t][:, :1]) / 6


def sines(x, t):
    p = x[t]
    n = np.stack([np.cross(p[:, f[1]] - p[:, f[0]], p[:, f[2]] - p[:, f[0]]) for f in FACES], axis=1)
    n /= np.linalg.norm(n, axis=2, keepdims=True)
    return np.min([np.linalg.norm(np.cross(n[:, i], n[:, j]), axis=1) for i, j in EDGES], axis=0)


def jacobian(x, t, middles):
    """The least det J over the straight one's on a lattice of 35 points, from the shape functions' gradients."""
    worst = math.inf
    for c in t.tolist():
        p = [x[v] for v in c]
        p += [np.array(middles.get((min(c[i], c[j]), max(c[i], c[j])), 0.5 * (x[c[i]] + x[c[j]]))) for i, j in EDGES]
        six = np.linalg.det(np.array(p[1:4]) - p[0])
        for i in range(5):
            for j in range(5 - i):
                for k in range(5 - i - j):
                    lam = np.array([i, j, k, 4 - i - j - k]) / 4
                    d = np.zeros((10, 4))
                    d[range(4), range(4)] = 4 * lam - 1
                    for n, (a, b) in enumerate(EDGES):
                        d[4 + n, a], d[4 + n, b] = 4 * lam[b], 4 * lam[a]
                    J = np.array(p).T @ d
                    worst = min(worst, np.linalg.det(J[:, 1:] - J[:, :1]) / six)
    return worst


def layered():
    """A box of 2 x 2 x 1 meshed at 1 with a layer of LAYER on it, both faces of the layer locked on one lattice of 0.5."""
    n = 5
    grid = [(0.5 * i, 0.5 * j) for j in range(n) for i in range(n)]
    points = [(x, y, z) for z in (0.0, 1.0, 1.0 + LAYER) for x, y in grid]
    facets, tags, locked = [], [], []
    for k, tag in enumerate(("bottom", "between", "top")):
        for j in range(n - 1):
            for i in range(n - 1):
                a = k * n * n + j * n + i
                for t in ((a, a + 1, a + n + 1), (a, a + n + 1, a + n)):
                    locked.append(len(facets))
                    facets.append([list(t)])
                    tags.append(tag)
    rim = [i for i in range(n)] + [n * j + n - 1 for j in range(1, n)] + [n * n - 1 - i for i in range(1, n)] + [n * j for j in range(n - 2, 0, -1)]
    for k in range(2):
        for s in range(4):
            low = [rim[(4 * s + q) % len(rim)] + k * n * n for q in range(5)]
            facets.append([low + [v + n * n for v in reversed(low)]])
            tags.append(f"side{k}{s}")
    return meshloom.generate3d(np.array(points), facets, h=1.0, facet_tags=tags, quality="practical", locked_facets=locked,
                               region_points=[((1.0, 1.0, 0.5), "box"), ((1.0, 1.0, 1.0 + LAYER / 2), "layer")]), len(points)


def test_thin_tetrahedra_of_a_layer_are_worked_on_and_the_faces_stay():
    m, _ = layered()
    x, t, r = m["nodes"], m["tetrahedra"], np.asarray(m["regions"])
    skin = np.concatenate([np.asarray(f).reshape(-1, 3) for f in m["facet_faces"]])
    before = sines(x, t).min()
    assert before < math.sin(math.radians(10))
    y, after, regions, counts = meshloom.thicken(x, t, r, skin)
    assert counts["flips"] + counts["nodes"] > 0 and counts["moves"] >= 0 and len(y) == len(x) + counts["nodes"]
    assert np.array_equal(y[:len(x)], x) and sines(y, after).min() > 1.1 * before
    assert volumes(y, after).min() > 0
    for k in np.unique(r):
        assert volumes(y, after)[regions == k].sum() == pytest.approx(volumes(x, t)[r == k].sum(), rel=1e-12)
    faces = {tuple(f) for f in np.sort(after[:, FACES].reshape(-1, 3), axis=1).tolist()}
    assert {tuple(sorted(f)) for f in skin.tolist()} <= faces
    # a second time there is nothing it did not already try, and a least volume no new one can have stops everything
    again = meshloom.thicken(x, t, r, skin)
    assert np.array_equal(again[0], y) and np.array_equal(again[1], after)
    y, same, _, counts = meshloom.thicken(x, t, r, skin, least_volume=1e3)
    assert np.array_equal(same, t) and np.array_equal(y, x) and counts["flips"] == counts["nodes"] == counts["moves"] == 0


@pytest.mark.parametrize("rise", [0.1, 0.2])
def test_an_arc_that_turns_a_tetrahedron_over_is_given_room(rise):
    """The middle of one edge of the box's bottom lifted into it, as an edge on a round face would be."""
    m, _ = layered()
    x, t = m["nodes"], m["tetrahedra"]
    skin = np.concatenate([np.asarray(f).reshape(-1, 3) for f in m["facet_faces"]])
    a, b = sorted(int(np.flatnonzero((x == p).all(axis=1))[0]) for p in ((1.0, 1.5, 0.0), (1.5, 1.5, 0.0)))
    middle = [1.25, 1.5, rise]
    at_edge = lambda cells: cells[[a in c and b in c for c in cells.tolist()]]
    assert jacobian(x, at_edge(t), {(a, b): middle}) < 0
    y, after, _, _ = meshloom.thicken(x, t, m["regions"], skin, [(a, b)], [middle])
    assert jacobian(y, at_edge(after), {(a, b): middle}) > 0.1 and volumes(y, after).min() > 0
    assert volumes(y, after).sum() == pytest.approx(volumes(x, t).sum(), rel=1e-12)


def wedge():
    """Five tetrahedra round the inner edge 0 1, one of them thin."""
    a = [math.radians(v) for v in (0, 20, 110, 200, 290)]
    x = np.array([(0, 0, -1.0), (0, 0, 1.0)] + [(math.cos(v), math.sin(v), 0.0) for v in a])
    t = np.array([(0, 1, 2 + i, 2 + (i + 1) % 5) for i in range(5)])
    t = np.where(volumes(x, t)[:, None] > 0, t, t[:, [1, 0, 2, 3]])
    skin = np.array([(p, 2 + i, 2 + (i + 1) % 5) for p in (0, 1) for i in range(5)])
    return x, t, skin, 0.5 * (x[2] + x[3])


def test_only_nodes_after_keep_and_off_the_skin_move():
    x, t, skin, _ = wedge()
    x = np.concatenate([x, [(0.05, 0.02, 0.9)]])                         # a node inside, far off the middle
    cells = np.concatenate([np.where(t == w, 7, t) for w in (0, 1)])
    zero = np.zeros(len(cells), int)
    assert volumes(x, cells).min() > 0
    fixed = meshloom.thicken(x, cells, zero, skin)
    assert np.array_equal(fixed[0][:8], x)
    freed = meshloom.thicken(x, cells, zero, skin, keep=7)
    assert freed[3]["moves"] > 0
    assert np.array_equal(freed[0][:7], x[:7]) and not np.array_equal(freed[0][7], x[7])
    assert sines(freed[0], freed[1]).min() > sines(x, cells).min()


def test_unfold_returns_none_without_a_folded_triangle():
    x, t, _, _ = wedge()
    assert meshloom.unfold(x, t, np.zeros(5, int), [[(0, 2, 3)]], [True], [], []) is None


def test_malformed_input_is_refused():
    x, t, skin, middle = wedge()
    zero = np.zeros(5, int)
    for bad in (lambda: meshloom.thicken(x, t + 5, zero, skin), lambda: meshloom.thicken(x, t, zero[:3], skin),
                lambda: meshloom.thicken(x, t, zero, skin, [(2, 3)], []), lambda: meshloom.thicken(x, t, zero, skin, [(2, 3)], [[math.nan] * 3]),
                lambda: meshloom.unfold(x, t, zero, [skin], [], [(2, 3)], [middle])):
        with pytest.raises((ValueError, IndexError)):
            bad()


def test_the_result_is_the_same_to_the_last_bit_on_every_platform():
    x = np.array([(0, 0, -1), (0, 0, 1), (1, 0, 0), (0.9375, 0.34375, 0), (-0.34375, 0.9375, 0), (-0.9375, -0.34375, 0), (0.34375, -0.9375, 0)],
                 dtype=float)
    t = np.array([(0, 1, 2 + i, 2 + (i + 1) % 5) for i in range(5)])
    t = np.where(volumes(x, t)[:, None] > 0, t, t[:, [1, 0, 2, 3]])
    skin = [(p, 2 + i, 2 + (i + 1) % 5) for p in (0, 1) for i in range(5)]
    y, after, regions, counts = meshloom.thicken(x, t, [0] * 5, skin, [(2, 3), (4, 0)], [(0.375, 0.0625, 0.0), (-0.171875, 0.46875, -0.625)])
    text = json.dumps([[[float(v).hex() for v in p] for p in y], after.tolist(), regions.tolist(), counts])
    assert counts["nodes"] > 0 and hashlib.sha256(text.encode()).hexdigest() == DIGEST


DIGEST = "79a3aaa0b2190a0b988893b9815d9960eede8a87eb6f8105778badbed21124d6"
