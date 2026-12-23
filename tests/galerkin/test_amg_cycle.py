# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``galerkin._amg.v_cycle``: one V-cycle of a PyAMG hierarchy from zero, the vector
``hierarchy.aspreconditioner(cycle='V')`` gives, bit for bit, without the two residual norms PyAMG's ``solve``
computes around a single cycle; its residual, restriction and prolongation products on galerkin's threads
(``core.threads.RowSplitMatvec``, now also for BSR), the same bits at every thread count.
"""
from types import SimpleNamespace

import numpy as np
import pytest
import scipy.sparse as sp

from galerkin import _amg
from galerkin.core import threads as _parallel

pyamg = pytest.importorskip("pyamg")


def elastic_hierarchy():
    """The elastic hierarchy of a 6 x 6 x 6 steel box held on z = 0 (_amg.elastic_preconditioner's setup)."""
    from galerkin import _elasticity3d as e3
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1.0, 1.0, 1.0, 6, 6, 6)
    held = {(int(i), c): 0.0 for i in np.flatnonzero(mesh.nodes[:, 2] < 1e-12) for c in range(3)}
    system = e3.ElasticEquilibrium(mesh, prescribed_displacement=held, youngs_modulus=200e9, poisson_ratio=0.3)
    K = system.stiffness.tocsr()
    is_held = np.zeros(K.shape[0], dtype=bool)
    is_held[[3 * n + c for n, c in held]] = True
    keep = sp.diags((~is_held).astype(float))
    A = (keep @ K @ keep + sp.diags(np.where(is_held, K.diagonal(), 0.0))).tocsr()
    A.eliminate_zeros()
    A.sort_indices()
    return pyamg.smoothed_aggregation_solver(A.tobsr(blocksize=(3, 3)), B=_amg.near_null_space(mesh.nodes),
                                             **_amg.SETUP)


@pytest.mark.parametrize("threads", ["1", "4"])
def test_the_cycle_is_pyamgs_preconditioner_bit_for_bit(monkeypatch, threads):
    monkeypatch.setenv(_parallel.VARIABLE, threads)
    monkeypatch.setattr(_parallel, "ROW_SPLIT_MIN_ROWS", 10)       # split this small system too
    hierarchy = elastic_hierarchy()
    assert len(hierarchy.levels) >= 3 and hierarchy.levels[0].A.format == "bsr"
    reference = hierarchy.aspreconditioner(cycle="V")
    cycle = _amg.v_cycle(hierarchy)
    for seed in range(3):
        b = np.random.default_rng(seed).standard_normal(hierarchy.levels[0].A.shape[0])
        assert np.asarray(reference @ b).tobytes() == cycle(b).tobytes()


@pytest.mark.parametrize("ratio", [1.0, 1e8])
def test_a_scalar_cycle_smooths_its_one_by_one_blocks_bit_for_bit(ratio):
    """The coarser levels of a heat problem are in 1 x 1 blocks; their sweep is PyAMG's scalar kernel, not its block one."""
    from galerkin.assembly3d import assemble_stiffness_3d
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1.0, 1.0, 1.0, 14, 14, 14)
    rng = np.random.default_rng(5)
    A = assemble_stiffness_3d(mesh, np.where(rng.random(mesh.num_tets) < 0.3, ratio, 1.0)).tocsr()[1:, 1:]
    hierarchy = pyamg.smoothed_aggregation_solver(A, B=np.ones((A.shape[0], 1)), **_amg.SETUP)
    blocks = [level for level in hierarchy.levels[:-1] if level.A.format == "bsr"]
    assert _amg.scalar_sweep(hierarchy.levels[0]) is None and blocks
    reference, cycle = hierarchy.aspreconditioner(cycle="V"), _amg.v_cycle(hierarchy)
    for _ in range(3):
        b = rng.standard_normal(A.shape[0]) * 10.0 ** rng.integers(-9, 9, A.shape[0])
        assert np.asarray(reference @ b).tobytes() == cycle(b).tobytes()
        for level in blocks:
            n = level.A.shape[0]
            x, b = rng.standard_normal(n), rng.standard_normal(n)
            y, sweep = x.copy(), _amg.scalar_sweep(level)
            level.presmoother(level.A, x, b)
            sweep(level.A, y, b)
            assert x.tobytes() == y.tobytes()


@pytest.mark.parametrize("fmt", ["csr", "bsr"])
def test_a_row_split_product_is_scipys_bit_for_bit(monkeypatch, fmt):
    monkeypatch.setenv(_parallel.VARIABLE, "4")
    monkeypatch.setattr(_parallel, "ROW_SPLIT_MIN_ROWS", 10)
    rng = np.random.default_rng(7)
    A = sp.random(3 * 400, 3 * 300, density=0.02, random_state=11, format="csr")
    A = A.tobsr(blocksize=(3, 3)) if fmt == "bsr" else A
    x = rng.standard_normal(A.shape[1])
    with _parallel.RowSplitMatvec(A) as matvec:
        assert matvec.blocks is not None and len(matvec.blocks) == 4
        assert matvec(x).tobytes() == (A @ x).tobytes()
    assert matvec.blocks is None and matvec(x).tobytes() == (A @ x).tobytes()      # closed: plain A @ x


@pytest.mark.parametrize("index", [np.int32, np.int64])
def test_the_scalar_sweep_is_used_whatever_the_index_type(monkeypatch, index):
    """The vertex Laplacian of the 3D magnetic iteration has int64 indices."""
    A = sp.diags([-np.ones(2999), 2.0 * np.ones(3000), -np.ones(2999)], [-1, 0, 1], format="csr")
    A = sp.csr_array((A.data, A.indices.astype(index), A.indptr.astype(index)), shape=A.shape)
    made, real = [], _amg.scalar_sweep
    monkeypatch.setattr(_amg, "scalar_sweep", lambda level: made.append(real(level)) or made[-1])
    apply, levels = _amg.preconditioner(A)
    assert len(made) == levels - 1 >= 2 and made[0] is None and all(sweep is not None for sweep in made[1:])
    b = np.linspace(-1.0, 1.0, 3000)
    reference = pyamg.smoothed_aggregation_solver(A, B=np.ones((3000, 1)), **_amg.SETUP).aspreconditioner(cycle="V")
    assert apply(b).tobytes() == np.asarray(reference @ b).tobytes()


def test_a_level_whose_lengthened_rows_pass_int32_keeps_pyamgs_smoother():
    """Its entries fit in int32, but not with one more per row; the arrays here are one number seen 2^31 - 5 times."""
    entries = 2 ** 31 - 5
    A = SimpleNamespace(format="bsr", blocksize=(1, 1), shape=(5, 5), indices=np.broadcast_to(np.int32(0), entries),
                        data=np.broadcast_to(1.0, (entries, 1, 1)))
    assert _amg.scalar_sweep(SimpleNamespace(A=A)) is None


def test_the_heat_and_elastic_preconditioners_use_the_cycle(monkeypatch):
    calls = []
    real = _amg.v_cycle
    monkeypatch.setattr(_amg, "v_cycle", lambda h: calls.append(len(h.levels)) or real(h))
    A = sp.diags([-np.ones(2999), 2.0 * np.ones(3000), -np.ones(2999)], [-1, 0, 1], format="csr")
    apply, levels = _amg.preconditioner(A)
    b = np.linspace(0.0, 1.0, 3000)
    assert calls == [levels] and apply(b).shape == (3000,)
    reference = pyamg.smoothed_aggregation_solver(A, B=np.ones((3000, 1)), **_amg.SETUP).aspreconditioner(cycle="V")
    assert apply(b).tobytes() == np.asarray(reference @ b).tobytes()
