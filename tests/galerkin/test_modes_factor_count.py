# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.kernels.modes_factor_count: the path it names is the one lowest_modes takes for the same solid, and the count
is of the largest uncoupled part, which lowest_modes solves alone."""
import numpy as np
import pytest
import scipy.sparse as sp

from galerkin import _structural_eigen
from galerkin.kernels import modes_factor_count
from galerkin.mesh3d import box_mesh
from galerkin.structural_modes3d import solve_structural_modes_3d


def node_graph(nodes, tets, held):
    """The CSC pattern of the free nodes with the diagonal, and their positions."""
    free = np.ones(len(nodes), bool)
    free[held] = False
    index = np.full(len(nodes), -1)
    index[free] = np.arange(free.sum())
    i, j = np.triu_indices(tets.shape[1], 1)
    a, b = index[tets[:, i]].ravel(), index[tets[:, j]].ravel()
    keep = (a >= 0) & (b >= 0)
    n = int(free.sum())
    g = sp.coo_matrix((np.ones(int(keep.sum())), (a[keep], b[keep])), shape=(n, n)).tocsr()
    g = (g + g.T + sp.identity(n, format="csr")).tocsc()
    g.sum_duplicates()
    return g, np.asarray(nodes, float)[free]


def engine_path(mesh, held, monkeypatch):
    """How solve_block factored: in the nested-dissection order (its dense fronts, or nested_dissection where they are
    refused), SuperLU's own order, or the dense solve."""
    seen = []
    real_nd, real_eigh = _structural_eigen.nested_dissection, _structural_eigen.linalg.eigh
    real_fronts = _structural_eigen.Fronts
    monkeypatch.setattr(_structural_eigen, "nested_dissection", lambda *a, **k: seen.append("dissection") or real_nd(*a, **k))
    monkeypatch.setattr(_structural_eigen, "Fronts", lambda *a, **k: seen.append("dissection") or real_fronts(*a, **k))
    monkeypatch.setattr(_structural_eigen.linalg, "eigh", lambda *a, **k: seen.append("dense") or real_eigh(*a, **k))
    prescribed = {(int(n), c): 0.0 for n in held for c in range(3)}
    solve_structural_modes_3d(mesh, youngs_modulus=2e11, poisson_ratio=0.3, mass_density=7850.0,
                              prescribed_displacement=prescribed, mode_count=2)
    return seen[0] if seen else "superlu"


@pytest.mark.parametrize("box", [(0.1, 0.1, 0.1, 16, 16, 16), (0.1, 0.1, 0.1, 8, 8, 8), (0.08, 0.07, 0.07, 8, 7, 7),
                                 (1.0, 0.01, 0.01, 200, 1, 1), (0.01, 0.01, 0.01, 2, 2, 2)],
                         ids=["cube16", "cube8", "near_threshold", "slender", "tiny"])
def test_the_path_is_the_engines(box, monkeypatch):
    import warnings
    mesh = box_mesh(*box)
    held = np.flatnonzero(mesh.nodes[:, 0] <= 1e-12)
    count = modes_factor_count(*node_graph(np.asarray(mesh.nodes), np.asarray(mesh.tets), held))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert count["path"] == engine_path(mesh, held, monkeypatch)
    assert count["blocks"] == 1 and count["unknowns"] == 3 * (len(mesh.nodes) - len(held)) and count["entries"] > 0


def test_separate_parts_are_counted_one_at_a_time():
    a, b = box_mesh(0.1, 0.01, 0.01, 20, 2, 2), box_mesh(0.2, 0.01, 0.01, 40, 2, 2)
    nodes = np.vstack([a.nodes, b.nodes + [0.0, 0.05, 0.0]])
    tets = np.vstack([a.tets, b.tets + len(a.nodes)])
    held_a, held_b = np.flatnonzero(a.nodes[:, 0] <= 1e-12), np.flatnonzero(b.nodes[:, 0] <= 1e-12)
    both = modes_factor_count(*node_graph(nodes, tets, np.r_[held_a, held_b + len(a.nodes)]))
    alone = modes_factor_count(*node_graph(np.asarray(b.nodes), np.asarray(b.tets), held_b))
    assert both == dict(alone, blocks=2)


@pytest.mark.parametrize("partly", [False, True], ids=["held", "partly_held"])
def test_the_cross_section_and_the_factor_are_the_engines(partly):
    """The count's cross-section is that of K on the free components, as solve_block takes it (also where a support
    holds one component of a node), and its entries are what K's dense-front factor holds at once where every free node
    has its three components."""
    from galerkin import _elasticity3d
    from galerkin._solid_operators3d import SolidOperators
    from galerkin.core.cholesky import Fronts
    from galerkin.core.dissection import cross_section
    mesh = box_mesh(0.08, 0.07, 0.07, 8, 7, 7)
    nodes = np.asarray(mesh.nodes)
    held = np.flatnonzero(nodes[:, 0] <= 1e-12)
    prescribed = {(int(n), c): 0.0 for n in held for c in range(3)}
    if partly:
        prescribed.update({(int(n), 2): 0.0 for n in np.flatnonzero(nodes[:, 2] <= 1e-12)})
    _, free = _elasticity3d.supported_dofs(mesh, prescribed)
    k = SolidOperators(mesh, 2e11, 0.3, 7850.0).stiffness[free][:, free].tocsc()
    k.sum_duplicates()
    k.sort_indices()
    graph, points = node_graph(nodes, np.asarray(mesh.tets), held)
    local = np.full(len(nodes), -1)
    local[np.setdiff1d(np.arange(len(nodes)), held)] = np.arange(graph.shape[0])
    components = 3 * local[free // 3] + free % 3
    standing = np.zeros((graph.shape[0], 3), bool)
    standing.reshape(-1)[components] = True
    engine = cross_section(k, nodes[free // 3])[1]
    assert _structural_eigen._unknowns_cross_section(graph, points, standing) == pytest.approx(engine, rel=1e-12)
    count = modes_factor_count(graph, points, components)
    assert count["unknowns"] == len(free) and count["path"] == "dissection"
    if not partly:
        assert count["entries"] == Fronts(k, nodes[free // 3], free // 3).numbers()[1]
