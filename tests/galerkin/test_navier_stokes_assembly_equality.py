# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D Taylor–Hood element contractions as matrix products equal their einsum forms (gate registered
2026-12-22): the Stokes viscous blocks, the divergence blocks and the body-force load, the convection matrix C(w), its
Newton part, the velocity fields at the quadrature points and the transient mass matrix, each within 1e-14 relative
(max |difference| / max |value|) on a Kovasznay box mesh and an annulus mesh, with random fields."""
import numpy as np
import pytest

import navier_stokes_cases as nc
from galerkin.transient_navier_stokes import _Transient

TOL = 1e-14


def _rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), np.finfo(float).tiny))


def _csr(M):
    return np.asarray(M.toarray()) if hasattr(M, "toarray") else np.asarray(M)


@pytest.fixture(scope="module", params=["kovasznay", "annulus"])
def problem(request):
    mesh = nc.kovasznay_mesh(6) if request.param == "kovasznay" else nc.annulus(4, 16)
    tags = list(mesh.boundary_edges)
    force = lambda x, y, t: np.stack([np.sin(3 * x + y), np.cos(x - 2 * y)], axis=-1)   # noqa: E731
    return _Transient(mesh, 1.3, 0.7, {tags[0]: (0.0, 0.0)}, None, force, 0.25)


def test_stokes_blocks_equal_the_einsum_forms(problem):
    p = problem
    w, G, p1, cells = p.weights, p.gradients, p.p1_values, p.space.cells
    gg = np.einsum("tq,tqid,tqjd->tij", w, G, G)
    n2, rows, cols, vals = p.n2, [], [], []
    for c in range(2):
        for d in range(2):
            cross = np.einsum("tq,tqi,tqj->tij", w, G[..., d], G[..., c])
            block = p.mu[:, None, None] * ((gg if c == d else 0.0) + cross)
            rows.append((np.repeat(cells, 6, axis=1) + c * n2).ravel())
            cols.append((np.tile(cells, (1, 6)) + d * n2).ravel())
            vals.append(block.ravel())
    import scipy.sparse as sp
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), (2 * n2, 2 * n2))
    assert _rel(_csr(p.A), _csr(A)) <= TOL
    brows, bcols, bvals = [], [], []
    for d in range(2):
        block = -np.einsum("tq,qa,tqi->tai", w, p1, G[..., d])
        brows.append(np.repeat(p.t, 6, axis=1).ravel())
        bcols.append((np.tile(cells, (1, 3)) + d * n2).ravel())
        bvals.append(block.ravel())
    B = sp.csr_matrix((np.concatenate(bvals), (np.concatenate(brows), np.concatenate(bcols))), (p.n1, 2 * n2))
    assert _rel(_csr(p.B), _csr(B)) <= TOL


def test_load_and_mass_equal_the_einsum_forms(problem):
    p = problem
    f = np.stack([np.sin(3 * p.points[..., 0] + p.points[..., 1]), np.cos(p.points[..., 0] - 2 * p.points[..., 1])], -1)
    load = np.zeros(2 * p.n2)
    for d in range(2):
        local = np.einsum("tq,qi,tq->ti", p.weights, p.p2_values, f[..., d])
        load += np.bincount((p.space.cells + d * p.n2).ravel(), weights=local.ravel(), minlength=2 * p.n2)
    assert _rel(p.load, load) <= TOL
    nn = np.einsum("tq,qi,qj->tij", p.weights_rho, p.p2_values, p.p2_values)
    assert _rel(_csr(p.M), _csr(p._matrix({(0, 0): nn, (1, 1): nn}))) <= TOL


def test_convection_and_its_newton_part_equal_the_einsum_forms(problem):
    p = problem
    u = np.random.default_rng(7).standard_normal(2 * p.n2)
    cells = p.space.cells
    uc = np.stack([u[:p.n2][cells], u[p.n2:][cells]], axis=-1)
    w_ref = np.einsum("qi,tic->tqc", p.p2_values, uc)
    g_ref = np.einsum("tqid,tic->tqcd", p.gradients, uc)
    w, g = p._fields(u)
    assert _rel(w, w_ref) <= TOL and _rel(g, g_ref) <= TOL
    local = np.einsum("tq,qi,tqd,tqjd->tij", p.weights_rho, p.p2_values, w_ref, p.gradients)
    assert _rel(_csr(p.oseen(u)), _csr(p._matrix({(0, 0): local, (1, 1): local}))) <= TOL
    nn = np.einsum("tq,qi,qj->tqij", p.weights_rho, p.p2_values, p.p2_values)
    ref = p._matrix({(c, d): np.einsum("tqij,tq->tij", nn, g_ref[..., c, d]) for c in range(2) for d in range(2)})
    assert _rel(_csr(p.newton_part(u)), _csr(ref)) <= TOL


def test_a_reset_density_reaches_the_convection_matrix(problem):
    """Subclasses (galerkin.level_set) reset weights_rho between steps; C(w) and its Newton part follow it."""
    p = problem
    u = np.random.default_rng(3).standard_normal(2 * p.n2)
    kept = p.weights_rho.copy()
    try:
        p.weights_rho = kept * np.linspace(0.5, 2.0, kept.size).reshape(kept.shape)
        cells = p.space.cells
        uc = np.stack([u[:p.n2][cells], u[p.n2:][cells]], axis=-1)
        w_ref = np.einsum("qi,tic->tqc", p.p2_values, uc)
        local = np.einsum("tq,qi,tqd,tqjd->tij", p.weights_rho, p.p2_values, w_ref, p.gradients)
        assert _rel(_csr(p.oseen(u)), _csr(p._matrix({(0, 0): local, (1, 1): local}))) <= TOL
    finally:
        p.weights_rho = kept
