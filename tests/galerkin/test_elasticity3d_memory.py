# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The elastic solve's matrix copies and stress temporaries: the same numbers with less memory.

Registered before the implementation: every result is that of the plain expressions, bit for bit. Each helper is
compared here with the expression it replaced, and the ones that share index arrays are checked to share them
and to leave their input unchanged.
"""
import tracemalloc

import numpy as np
import pytest
import scipy.sparse as sp

from galerkin import _elasticity3d as e3
from galerkin import _spd_solve as spd
from galerkin.mesh3d import box_mesh


def stiffness(n):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    gradients, volumes = e3.element_geometry(mesh)
    _, _, shear, lame = e3.elastic_moduli(mesh, 200e9, 0.3)
    return mesh, gradients, shear, lame, e3.stiffness_matrix(mesh, gradients, volumes, shear, lame)


def same(a, b):
    assert type(a) is type(b) and a.shape == b.shape
    for name in ("data", "indices", "indptr"):
        x, y = getattr(a, name), getattr(b, name)
        assert x.dtype == y.dtype and x.tobytes() == y.tobytes(), name


@pytest.mark.parametrize("kept", ["whole nodes", "single components", "one row", "none", "all"])
def test_the_free_block_is_scipys(kept):
    K = stiffness(4)[-1]
    n = K.shape[0]
    free = {"whole nodes": np.arange(75, n), "single components": np.flatnonzero(np.arange(n) % 7 != 2),
            "one row": np.array([n // 2]), "none": np.zeros(0, dtype=int), "all": np.arange(n)}[kept]
    same(e3._free_block(K, free), K[free][:, free].tocsc().tocsr())


def test_the_free_block_of_rows_without_entries_or_order():
    rows, cols = np.array([0, 0, 3, 3, 5, 5]), np.array([5, 0, 3, 1, 5, 0])
    K = sp.csr_matrix((np.arange(1.0, 7.0), (rows, cols)), shape=(7, 7))
    K.indices[:2], K.data[:2] = K.indices[:2][::-1].copy(), K.data[:2][::-1].copy()      # unsorted first row
    K.has_sorted_indices = K.has_canonical_format = False
    free = np.array([0, 2, 3, 5, 6])
    same(e3._free_block(K, free), K[free][:, free].tocsc().tocsr())


def test_scaled_and_absolute_matrices_share_the_index_arrays_and_keep_their_input():
    K = stiffness(3)[-1]
    before = K.data.tobytes(), K.indices.tobytes(), K.indptr.tobytes()
    plain = K.copy()
    plain.data = np.ldexp(plain.data, -37)
    shared, own = spd._scaled(K, 37, own=False), spd._scaled(K, 37, own=True)
    same(shared, plain)
    same(own, plain)
    same(spd._absolute(K), abs(K))
    assert np.shares_memory(shared.indices, K.indices) and not np.shares_memory(own.indices, K.indices)
    assert np.shares_memory(spd._absolute(K).indices, K.indices)
    assert (K.data.tobytes(), K.indices.tobytes(), K.indptr.tobytes()) == before
    # duplicate entries: summed first, as abs() does
    twice = sp.csr_matrix((np.array([1.0, -3.0, 2.0]), np.array([1, 1, 0]), np.array([0, 2, 3])), shape=(2, 2))
    assert np.array_equal(spd._absolute(twice.copy()).toarray(), abs(twice.copy()).toarray())
    assert not np.shares_memory(spd._scaled(twice, 1, own=False).indices, twice.indices)
    assert np.array_equal(spd._absolute(K.tocoo()).toarray(), abs(K).toarray())


@pytest.mark.parametrize("thermal", [False, True])
@pytest.mark.parametrize("dtype", [float, complex])
def test_stress_blocks_do_not_change_a_bit(thermal, dtype, monkeypatch):
    mesh, gradients, shear, lame, _ = stiffness(6)
    rng = np.random.default_rng(3)
    u = rng.standard_normal((mesh.num_nodes, 3)).astype(dtype)
    if dtype is complex:
        u += 1j * rng.standard_normal(u.shape)
    strain0 = rng.standard_normal(mesh.num_tets) if thermal else None
    whole = e3.strain_stress(mesh, u, gradients, shear, lame, strain0)
    for block in (1, 97, mesh.num_tets - 1):
        monkeypatch.setattr(e3, "STRESS_BLOCK", block)
        for a, b in zip(e3.strain_stress(mesh, u, gradients, shear, lame, strain0), whole):
            assert a.dtype == b.dtype and a.tobytes() == b.tobytes()


@pytest.mark.parametrize("thermal", [False, True])
def test_stress_blocks_of_an_anisotropic_solid_do_not_change_a_bit(thermal, monkeypatch):
    mesh, gradients, *_ = stiffness(6)
    rng = np.random.default_rng(4)
    u = rng.standard_normal((mesh.num_nodes, 3))
    root = rng.standard_normal((mesh.num_tets, 6, 6))
    tensor = root @ root.swapaxes(1, 2)                          # another full tensor in every tetrahedron
    strain0 = rng.standard_normal((mesh.num_tets, 6)) if thermal else None
    whole = e3.strain_stress(mesh, u, gradients, None, None, strain0, tensor)
    for block in (1, 97, mesh.num_tets - 1):
        monkeypatch.setattr(e3, "STRESS_BLOCK", block)
        for a, b in zip(e3.strain_stress(mesh, u, gradients, None, None, strain0, tensor), whole):
            assert a.dtype == b.dtype and a.tobytes() == b.tobytes()


def test_the_copies_stay_small():
    """Peak of traced allocations, in units of the matrix's own arrays: a count of copies, not a time."""
    K = stiffness(14)[-1]
    size = K.data.nbytes + K.indices.nbytes + K.indptr.nbytes
    free = np.arange(3 * 15 ** 2, K.shape[0])

    def peak(call):
        tracemalloc.start()
        try:
            result = call()                       # noqa: F841 - alive while the peak is read
            return tracemalloc.get_traced_memory()[1] / size
        finally:
            tracemalloc.stop()
    assert peak(lambda: e3._free_block(K, free)) < 1.5            # was 1.9: the row block, then a CSC copy
    assert peak(lambda: spd._scaled(K, 5, own=False)) < 0.75      # was 1.67: a full copy and the new values
    assert peak(lambda: spd._absolute(K)) < 0.75
