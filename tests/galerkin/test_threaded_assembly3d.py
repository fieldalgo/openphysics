# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Threaded 3D P1 assembly and conjugate-gradient matvec: the same bits for every thread count.

Registered before the code (ids D1-D7). The chunked CSR route of galerkin.core.p1csr computes each
chunk's element matrices, entry positions and edge keys on worker threads and adds them in chunk
order; _spd_solve.pcg splits its CSR matvec into row blocks. OPENPHYSICS_GALERKIN_THREADS selects the
thread count (galerkin.core.threads); one thread is the default.
"""
import threading

import numpy as np
import pytest

from galerkin import _spd_solve
from galerkin.core import threads as _parallel
from galerkin.core import kernels
from galerkin.assembly3d import _Chunk
from galerkin.core import p1csr
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.thermal3d import solve_steady_heat_3d

THREADS = ["1", "2", "3", "4", "auto"]


def _mesh():
    mesh = box_mesh(1.0, 0.5, 0.25, 20, 10, 5)                 # 6,000 tetrahedra
    rng = np.random.default_rng(3)
    inside = np.all((mesh.nodes > 0) & (mesh.nodes < [1.0, 0.5, 0.25]), axis=1)
    mesh.nodes[inside] += rng.uniform(-0.2, 0.2, (int(inside.sum()), 3)) * 0.05
    return mesh


def _scalar(mesh, chunk=512):
    pattern = p1csr.NodePattern(mesh.tets, mesh.num_nodes, chunk)
    return p1csr.scalar_csr(pattern, mesh.tets,
                            lambda a, b: kernels.tet_stiffness(_Chunk(mesh, a, b), 1.0), 16 * mesh.num_tets, chunk)


def _vector(mesh, chunk=512):
    pattern = p1csr.NodePattern(mesh.tets, mesh.num_nodes, chunk)
    rng = np.random.default_rng(5)
    blocks = rng.standard_normal((mesh.num_tets, 4, 3, 4, 3))
    return p1csr.vector_csr(pattern, mesh.tets, lambda a, b: blocks[a:b], 144 * mesh.num_tets, chunk)


def _same(a, b):
    assert len(a) == len(b)
    for x, y in zip(a, b):
        assert x.dtype == y.dtype and np.array_equal(x, y)


@pytest.mark.parametrize("threads", THREADS)
def test_d1_chunked_csr_is_the_same_for_every_thread_count(threads, monkeypatch):
    mesh = _mesh()
    monkeypatch.setenv(_parallel.VARIABLE, "1")
    scalar, vector = _scalar(mesh), _vector(mesh)
    monkeypatch.setenv(_parallel.VARIABLE, threads)
    _same(_scalar(mesh), scalar)
    _same(_vector(mesh), vector)


@pytest.mark.parametrize("threads", THREADS)
def test_d2_pattern_is_the_same_for_every_thread_count(threads, monkeypatch):
    mesh = _mesh()
    monkeypatch.setenv(_parallel.VARIABLE, "1")
    one = p1csr.NodePattern(mesh.tets, mesh.num_nodes, 512)
    monkeypatch.setenv(_parallel.VARIABLE, threads)
    other = p1csr.NodePattern(mesh.tets, mesh.num_nodes, 512)
    _same((other.keys, other.indptr, other.indices), (one.keys, one.indptr, one.indices))


def _elastic_system():
    mesh = box_mesh(1.0, 1.0, 1.0, 20, 20, 20)              # 3 x 9,261 = 27,783 rows, above the row-split minimum
    data, indices, indptr = _scalar(mesh)
    import scipy.sparse as sp
    K = sp.csr_array((data, indices, indptr), shape=(mesh.num_nodes,) * 2)
    shift = sp.identity(mesh.num_nodes, format="csr") * 1e-3
    return sp.kron(sp.identity(3, format="csr"), (K + shift).tocsr(), format="csr")


def test_d3_pcg_is_the_same_with_threads(monkeypatch):
    A = _elastic_system()
    assert A.shape[0] >= _parallel.ROW_SPLIT_MIN_ROWS
    b = np.sin(np.arange(A.shape[0]) * 0.1)
    diagonal = A.diagonal()
    monkeypatch.setenv(_parallel.VARIABLE, "1")
    x1, ok1, it1 = _spd_solve.pcg(A, diagonal, b, 2000)
    monkeypatch.setenv(_parallel.VARIABLE, "4")
    x4, ok4, it4 = _spd_solve.pcg(A, diagonal, b, 2000)
    assert ok1 and ok4 and it1 == it4
    assert np.array_equal(x1, x4)


def _solves():
    mesh = box_mesh(1.0, 1.0, 1.0, 32, 32, 32)              # 196,608 tetrahedra: the chunked CSR route
    assert mesh.num_tets > p1csr.COO_UP_TO
    x0 = np.flatnonzero(mesh.nodes[:, 0] == 0.0)
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=1.0, prescribed_temperature={int(i): 300.0 for i in x0},
                                heat_source_density=1.0)
    elastic = solve_elasticity_3d(mesh, youngs_modulus=1e9, poisson_ratio=0.3,
                                  prescribed_displacement={(int(i), c): 0.0 for i in x0 for c in range(3)},
                                  body_force_density=(0.0, 0.0, -1e3))
    return heat, elastic


def _arrays(result):
    return {k: v for k, v in vars(result).items() if isinstance(v, np.ndarray)}


def test_d4_whole_solves_are_the_same_with_threads(monkeypatch):
    monkeypatch.setenv(_parallel.VARIABLE, "1")
    one = _solves()
    monkeypatch.setenv(_parallel.VARIABLE, "4")
    four = _solves()
    for a, b in zip(one, four):
        arrays_a, arrays_b = _arrays(a), _arrays(b)
        assert arrays_a.keys() == arrays_b.keys() and arrays_a
        for name in arrays_a:
            assert np.array_equal(arrays_a[name], arrays_b[name]), name


def test_d6_two_threads_do_the_chunk_work(monkeypatch):
    mesh = _mesh()
    seen = set()
    lock = threading.Lock()

    def element(a, b):
        with lock:
            seen.add(threading.get_ident())
        return kernels.tet_stiffness(_Chunk(mesh, a, b), 1.0)
    monkeypatch.setenv(_parallel.VARIABLE, "2")
    pattern = p1csr.NodePattern(mesh.tets, mesh.num_nodes, 512)
    barrier = threading.Barrier(2, timeout=10)

    def waiting(a, b):
        if a < 2 * 512:                                     # the first two chunks meet: two threads at once
            barrier.wait()
        return element(a, b)
    p1csr.scalar_csr(pattern, mesh.tets, waiting, 16 * mesh.num_tets, 512)
    assert len(seen) >= 2


def test_d7_refused_threads_run_serially(monkeypatch):
    mesh = _mesh()
    monkeypatch.setenv(_parallel.VARIABLE, "1")
    reference = _scalar(mesh)
    monkeypatch.setenv(_parallel.VARIABLE, "4")

    def refuse(self, *args, **kwargs):
        raise RuntimeError("can't start new thread")
    monkeypatch.setattr(_parallel.ThreadPoolExecutor, "submit", refuse)
    _same(_scalar(mesh), reference)
    A = _elastic_system()
    b = np.cos(np.arange(A.shape[0]) * 0.1)
    with _parallel.RowSplitMatvec(A) as matvec:
        assert np.array_equal(matvec(b), A @ b)
