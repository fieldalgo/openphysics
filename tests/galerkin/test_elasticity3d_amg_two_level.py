# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The two-level cycle of ``preconditioner="amg"`` on ten-node tetrahedra (``_amg.two_level_elastic_preconditioner``):
one block Gauss-Seidel sweep on the ten-node operator, the smoothed-aggregation hierarchy on the first-order operator
of the vertices, one backward sweep.

- S1 (symmetry and positivity): written out as a matrix on a small mesh, the cycle is symmetric to 1e-12 of its
  largest entry and its smallest eigenvalue is positive, with a face held in every component and a face held in one
  component (a node block partly held), on straight-sided tetrahedra, on tetrahedra whose edge nodes are moved off
  the midpoints (``CurvedMesh3D``: the vertex field is then only close to first order) and on two bonded bodies
  (node groups);
- S2: the interpolation keeps a vertex and averages the two vertices of an edge, also across node groups, and is
  refused (None, the hierarchy of ``elastic_preconditioner`` used) where a group joins a vertex and an edge node;
- S3: above the iteration threshold the solve uses the cycle, nothing is factored, and the displacement is within
  1e-10 of max|u| of the factorization's, for straight, curved and bonded ten-node meshes;
- S4 (what follows when the iteration fails): with the iteration cap at 10 the factorization solves, to the bit of
  the solve that factors at once (the threshold raised); without a factorization the system is refused as before;
- S5: first-order tetrahedra keep ``elastic_preconditioner``'s hierarchy, to the bit.
"""
import numpy as np
import pytest

pytest.importorskip("pyamg")

import galerkin._amg as amg  # noqa: E402
import galerkin._elasticity3d as e3  # noqa: E402
import galerkin._spd_solve as spd  # noqa: E402
from galerkin import CurvedMesh3D  # noqa: E402
from galerkin._quadratic_elasticity3d import CurvedEquilibrium, QuadraticEquilibrium  # noqa: E402
from galerkin.elasticity3d import solve_elasticity_3d  # noqa: E402
from galerkin.mesh3d import box_mesh  # noqa: E402
from galerkin.quadratic_mesh3d import QuadraticMesh3D  # noqa: E402
from test_bonded_thermoelasticity3d import BOND, layer_pair  # noqa: E402

STEEL = dict(youngs_modulus=200e9, poisson_ratio=0.3)
AMG = {"preconditioner": "amg"}


def supports(mesh):
    """z = 0 held in every component, the top face held in x only (moved by 1 um)."""
    nodes = np.asarray(mesh.nodes)
    held = {(int(i), c): 0.0 for i in np.flatnonzero(nodes[:, 2] <= 1e-12) for c in range(3)}
    held.update({(int(i), 0): 1e-6 for i in np.flatnonzero(nodes[:, 2] >= nodes[:, 2].max() - 1e-12)})
    return held


def straight(n):
    return QuadraticMesh3D.from_mesh(box_mesh(0.01, 0.01, 0.01, n, n, n))


def curved(n, amount=0.03, seed=3):
    """Edge nodes moved by up to ``amount`` of a cell off their midpoints, inside the box (its faces stay flat)."""
    quad = straight(n)
    middle = np.array(quad.nodes[quad.linear_mesh.num_nodes:])
    shift = np.random.default_rng(seed).uniform(-amount, amount, middle.shape) * 0.01 / n
    inside = (middle > 1e-12) & (middle < 0.01 - 1e-12)
    return CurvedMesh3D(quad, middle + np.where(inside, shift, 0.0))


def bonded(n):
    return QuadraticMesh3D.from_mesh(layer_pair(0.01, 0.01, [0.005, 0.005], n, n, n))


def system(mesh, **options):
    kind = CurvedEquilibrium if isinstance(mesh, CurvedMesh3D) else QuadraticEquilibrium
    extra = {"bonded_interfaces": [BOND]} if "lower_z0" in getattr(mesh, "boundary", {}) else {}
    return kind(mesh, prescribed_displacement=supports(mesh), body_force_density=(0.0, 3e4, -7.8e4),
                **STEEL, **extra, **options)


def cycle_matrix(mesh):
    """The cycle written out column by column on the free unknowns, and the free operator."""
    eq = system(mesh)
    groups = None
    reduced = eq.stiffness.tocsr()
    if eq.tied_nodes is not None:
        groups = eq.dofs[::3] // 3
        entries = eq.stiffness.tocoo()
        size = 3 * (int(groups.max()) + 1)
        reduced = e3.sparse.coo_matrix((entries.data, (eq.dofs[entries.row], eq.dofs[entries.col])),
                                       shape=(size, size)).tocsr()
    held = np.setdiff1d(np.arange(reduced.shape[0]), eq.free)
    calls = []
    real = amg.two_level_elastic_preconditioner

    def spy(*args, **kw):
        calls.append(args)
        return real(*args, **kw)
    amg.two_level_elastic_preconditioner = spy
    try:
        apply, levels = e3._amg_builder(mesh, reduced, held, groups)(0)
    finally:
        amg.two_level_elastic_preconditioner = real
    assert calls, "the two-level cycle was not chosen"
    n = eq.free.size
    M = np.column_stack([apply(np.eye(n)[:, j]) for j in range(n)])
    return M, reduced[eq.free][:, eq.free].toarray(), levels


@pytest.mark.parametrize("make", [straight, curved, bonded], ids=["straight", "curved", "bonded"])
def test_s1_the_cycle_is_symmetric_positive_definite(make):
    M, A, levels = cycle_matrix(make(2))
    scale = np.abs(M).max()
    assert np.abs(M - M.T).max() <= 1e-12 * scale
    eigen = np.linalg.eigvalsh(0.5 * (M + M.T))
    assert eigen.min() > 0.0, eigen.min()
    assert levels >= 2
    # a preconditioner of A: the spectrum of M A is positive and bounded by 1 in the A-norm sense (one sweep at
    # least as good as nothing): every eigenvalue of M A lies in (0, 1 + 1e-9]
    ev = np.linalg.eigvals(M @ A).real
    assert ev.min() > 0.0 and ev.max() <= 1.0 + 1e-9, (ev.min(), ev.max())


def test_s2_the_interpolation_keeps_vertices_and_averages_edges():
    mesh = straight(2)
    I, coarse = amg.vertex_interpolation(mesh.edges, mesh.linear_mesh.num_nodes)
    V = mesh.linear_mesh.num_nodes
    np.testing.assert_array_equal(coarse, np.arange(V))
    linear = np.asarray(mesh.linear_mesh.nodes)
    np.testing.assert_allclose(I @ linear, np.asarray(mesh.nodes), rtol=0, atol=1e-18)   # straight: midpoints
    eq = system(bonded(2))
    groups = eq.dofs[::3] // 3
    m = bonded(2)
    I, coarse = amg.vertex_interpolation(m.edges, m.linear_mesh.num_nodes, groups)
    assert I.shape == (int(groups.max()) + 1, len(coarse))
    np.testing.assert_allclose(np.asarray(I.sum(axis=1)).ravel(), 1.0)
    joined = groups.copy()
    joined[m.linear_mesh.num_nodes] = groups[0]                    # an edge node tied to a vertex
    assert amg.vertex_interpolation(m.edges, m.linear_mesh.num_nodes, joined) is None


@pytest.mark.parametrize("make,n", [(straight, 8), (curved, 8), (bonded, 6)], ids=["straight", "curved", "bonded"])
def test_s3_above_the_threshold_the_cycle_solves_as_the_factorization(make, n, monkeypatch):
    mesh = make(n)
    chosen = []
    real = amg.two_level_elastic_preconditioner
    monkeypatch.setattr(amg, "two_level_elastic_preconditioner", lambda *a, **k: chosen.append(1) or real(*a, **k))
    iterated = system(mesh, **AMG)
    assert iterated.free.size > spd.ITERATIVE_ABOVE
    u = np.asarray(iterated.fields()["displacement"])
    assert chosen and not iterated.factor.factorizations
    monkeypatch.setattr(spd, "ITERATIVE_ABOVE", 10 ** 9)
    direct = np.asarray(system(mesh).fields()["displacement"])
    assert np.abs(u - direct).max() <= 1e-10 * np.abs(direct).max()


def test_s4_where_the_cycle_does_not_converge_the_factorization_solves(monkeypatch):
    mesh = straight(8)
    keywords = dict(prescribed_displacement=supports(mesh), body_force_density=(0.0, 3e4, -7.8e4), **STEEL)
    monkeypatch.setattr(spd, "AMG_ITERATION_CAP", 10)
    stopped = solve_elasticity_3d(mesh, **keywords, **AMG)
    assert stopped.solver_path["factorized"]
    with pytest.raises(ValueError, match="was not solved"):
        solve_elasticity_3d(mesh, **keywords, **AMG, direct_fallback=False)
    monkeypatch.setattr(spd, "ITERATIVE_ABOVE", 10 ** 9)
    plain = solve_elasticity_3d(mesh, **keywords)
    for name in ("displacement", "stress", "reaction_force"):
        assert np.asarray(getattr(plain, name)).tobytes() == np.asarray(getattr(stopped, name)).tobytes(), name


def test_s5_first_order_tetrahedra_keep_the_hierarchy(monkeypatch):
    mesh = box_mesh(0.01, 0.01, 0.01, 16, 16, 16)
    keywords = dict(prescribed_displacement=supports(mesh), body_force_density=(0.0, 3e4, -7.8e4), **STEEL)
    monkeypatch.setattr(amg, "two_level_elastic_preconditioner", lambda *a, **k: pytest.fail("two-level on P1"))
    result = solve_elasticity_3d(mesh, **keywords, **AMG)
    assert not result.solver_path["factorized"]
