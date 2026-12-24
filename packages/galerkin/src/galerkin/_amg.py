# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Smoothed-aggregation AMG preconditioner from the optional PyAMG dependency (``galerkin[amg]``).

Internal module, not part of galerkin's public API. ``_spd_solve`` uses ``preconditioner`` when a caller
of the steady 3D heat solve asks for ``preconditioner="amg"``, ``elastic_preconditioner`` when a caller of
the static 3D elastic solve asks for it, and ``_curl_iterate`` uses ``SETUP`` when a caller of the 3D
magnetostatic or eddy-current solve asks for ``solver="hx-pcg"``; PyAMG is imported only then, never by a
default path.

Every option of the setup is passed explicitly, so a change of PyAMG's defaults cannot change the
preconditioner, and none of them draws a random number. PyAMG's default prolongation smoothing
(Jacobi with ``weighting='diagonal'``) estimates a spectral radius from a ``numpy.random`` start vector;
``weighting='local'`` uses a Gershgorin row weight instead, so the setup is a function of the matrix
alone. The preconditioner is one symmetric V-cycle (symmetric block Gauss-Seidel before and after,
pseudo-inverse on the coarsest level), which keeps it symmetric positive definite for conjugate
gradients.
"""

import numpy as np
from scipy import sparse

EXTRA = 'galerkin[amg]'


class AMGUnavailableError(ImportError):
    """An option that needs PyAMG was asked for without it: ``preconditioner="amg"`` of the steady 3D heat
    solve or of the static 3D elastic solve, or ``solver="hx-pcg"`` of the 3D magnetostatic and eddy-current
    solves. The message names the option and ``pip install "galerkin[amg]"``."""


def require(option='preconditioner="amg"'):
    """The ``pyamg`` module, or AMGUnavailableError naming ``option`` (the caller's keyword and value) and
    the extra."""
    try:
        import pyamg
    except ImportError as exc:
        raise AMGUnavailableError(
            f'{option} needs PyAMG, an optional dependency: pip install "{EXTRA}"') from exc
    return pyamg


SETUP = dict(
    symmetry='hermitian',
    strength=('symmetric', {'theta': 0.0}),
    aggregate='standard',
    smooth=('jacobi', {'omega': 4.0 / 3.0, 'weighting': 'local'}),
    presmoother=('block_gauss_seidel', {'sweep': 'symmetric'}),
    postsmoother=('block_gauss_seidel', {'sweep': 'symmetric'}),
    improve_candidates=(('block_gauss_seidel', {'sweep': 'symmetric', 'iterations': 4}), None),
    max_levels=10,
    max_coarse=10,
    coarse_solver='pinv',
    keep=False,
)


def scalar_sweep(level):
    """``sweep(A, x, b)``: one symmetric Gauss-Seidel sweep of a level whose matrix is stored in 1 x 1 blocks, the vector
    PyAMG's block kernel gives, bit for bit, about ten times faster; None for any other level.

    The block kernel subtracts, b - a1 x1 - a2 x2 ..., and the scalar one adds the products before it subtracts, which
    rounds differently. So each row starts with an extra unknown of value -b and coefficient 1: the scalar kernel then
    forms -b + a1 x1 + a2 x2 ..., the same roundings with the other sign."""
    A = level.A
    if A.format != 'bsr' or A.blocksize != (1, 1) or A.indices.dtype != np.int32 or A.data.dtype != np.float64:
        return None
    n = A.shape[0]
    if A.indices.size + n >= 2 ** 31:                    # the rows, each one entry longer, need int64 pointers
        return None
    from pyamg import amg_core
    pointers = A.indptr + np.arange(n + 1, dtype=np.int32)
    first = np.zeros(A.indices.size + n, dtype=bool)
    first[pointers[:-1]] = True
    columns, values, zero = np.empty(first.size, dtype=np.int32), np.ones(first.size), np.zeros(n)
    columns[first] = np.arange(n, 2 * n)
    columns[~first], values[~first] = A.indices, A.data.ravel()

    def sweep(_A, x, b):
        both = np.concatenate([x, -b])
        amg_core.gauss_seidel(pointers, columns, values, both, zero, 0, n, 1)
        amg_core.gauss_seidel(pointers, columns, values, both, zero, n - 1, -1, -1)
        x[:] = both[:n]
    return sweep


def symmetric_sweep(A):
    """``sweep(x, b)``: PyAMG's ``gauss_seidel(A, x, b, sweep="symmetric")`` for a float64 CSR matrix, its two kernel
    calls without the argument checks before each (on small systems those cost as much as the sweep). ``x`` and ``b``
    are contiguous float64 vectors; ``x`` is changed in place. The kernels take int32 indices and copy int64 ones at
    every call, so they are converted here once."""
    from pyamg import amg_core
    n = A.shape[0]
    pointers, columns, values = A.indptr, A.indices, A.data
    if columns.dtype != np.int32 and max(A.nnz, n) < 2 ** 31:
        pointers, columns = pointers.astype(np.int32), columns.astype(np.int32)

    def sweep(x, b):
        amg_core.gauss_seidel(pointers, columns, values, x, b, 0, n, 1)
        amg_core.gauss_seidel(pointers, columns, values, x, b, n - 1, -1, -1)
    return sweep


def v_cycle(hierarchy):
    """``cycle(b)``: one V-cycle of ``hierarchy`` from zero, the vector ``hierarchy.aspreconditioner(cycle='V')``
    returns, bit for bit (PyAMG's ``solve`` with ``maxiter=1`` and no ``x0``). Not done here: the two residual
    norms ``solve`` computes around the cycle, which with one cycle decide nothing (each a product with the
    finest matrix; 7 to 16 % of the cycle's time on a 263,016-unknown elastic system). The residual, restriction and
    prolongation products of a level with at least ``core.threads.ROW_SPLIT_MIN_ROWS`` rows run on galerkin's
    threads (``RowSplitMatvec``, the same bits; one thread by default). A level in 1 x 1 blocks, as the coarser ones
    of a scalar problem are, is smoothed by ``scalar_sweep``; the other smoothers (``SETUP``'s) and the coarse solve are
    PyAMG's. The threads end with the cycle's last reference."""
    import weakref
    from .core.threads import RowSplitMatvec
    levels = hierarchy.levels
    products = [(RowSplitMatvec(level.A), RowSplitMatvec(level.R), RowSplitMatvec(level.P))
                for level in levels[:-1]]
    sweeps = [scalar_sweep(level) for level in levels[:-1]]
    last = len(levels) - 2

    def descend(index, x, b):
        level = levels[index]
        A_x, R_r, P_x = products[index]
        (sweeps[index] or level.presmoother)(level.A, x, b)
        coarse_b = R_r(b - A_x(x))
        coarse_x = np.zeros_like(coarse_b)
        if index == last:
            coarse_x[:] = hierarchy.coarse_solver(levels[-1].A, coarse_b)
        else:
            descend(index + 1, coarse_x, coarse_b)
        x += P_x(coarse_x)
        (sweeps[index] or level.postsmoother)(level.A, x, b)

    def cycle(b):
        b = np.ravel(np.asarray(b, dtype=float))
        if len(levels) == 1:
            return np.ravel(hierarchy.coarse_solver(levels[0].A, b))
        x = np.zeros_like(b)
        descend(0, x, b)
        return x

    weakref.finalize(cycle, lambda: [p.close() for triple in products for p in triple])
    return cycle


def preconditioner(A):
    """``(apply, levels)``: ``apply(r)`` returns one V-cycle applied to ``r`` (float64), for the
    symmetric positive definite CSR matrix ``A`` (``v_cycle``). Its indices are given to PyAMG as int32 where they
    fit: every kernel call copies int64 ones, and ``scalar_sweep`` takes int32 only."""
    pyamg = require()
    A = A.tocsr()
    if A.indices.dtype != np.int32 and max(A.nnz, *A.shape) < 2 ** 31:
        A = sparse.csr_array((A.data, A.indices.astype(np.int32), A.indptr.astype(np.int32)), shape=A.shape)
    B = np.ones((A.shape[0], 1))
    hierarchy = pyamg.smoothed_aggregation_solver(A, B=B, **SETUP)
    cycle = v_cycle(hierarchy)

    def apply(r):
        return cycle(r).reshape(-1)
    return apply, len(hierarchy.levels)


# Unknowns per node block of the elastic hierarchy (the displacement components of one node group).
ELASTIC_BLOCK = 3


def rigid_modes(coordinates):
    """(3 m, 6) near-null space of 3D elasticity for m node groups at ``coordinates`` (m, 3), interleaved by
    group (row 3 g + c): three unit translations and three infinitesimal rotations about the mean point,
    divided by the largest extent of the bounding box (each column of order one)."""
    x = np.asarray(coordinates, dtype=float)
    centred = x - x.mean(axis=0)
    extent = float(np.max(np.ptp(x, axis=0))) if len(x) else 0.0
    if extent > 0.0:
        centred = centred / extent
    m = len(x)
    B = np.zeros((m, 3, 6))
    B[:, 0, 0] = B[:, 1, 1] = B[:, 2, 2] = 1.0
    X, Y, Z = centred.T
    B[:, 1, 3], B[:, 2, 3] = -Z, Y          # rotation about x: (0, -z, y)
    B[:, 0, 4], B[:, 2, 4] = Z, -X          # rotation about y: (z, 0, -x)
    B[:, 0, 5], B[:, 1, 5] = -Y, X          # rotation about z: (-y, x, 0)
    return B.reshape(3 * m, 6)


def near_null_space(coordinates):
    """The near-null space given to the elastic hierarchy: ``rigid_modes``."""
    return rigid_modes(coordinates)


def elastic_preconditioner(operator, held, coordinates):
    """``(apply, levels)`` for the free block of a supported elastic operator.

    ``operator`` is the symmetric (3 m, 3 m) operator on m node groups, interleaved by group (row 3 g + c),
    before the supported components are removed; ``held`` (3 m,) bool marks those components;
    ``coordinates`` (m, 3) is a point of each group. The hierarchy is built on ``operator`` with each held
    row and column replaced by a unit row scaled to its diagonal entry, so every node keeps its block of
    ``ELASTIC_BLOCK`` = 3 unknowns also where a support holds only some components, with the rigid-body
    modes of ``near_null_space`` as near-null space and the options of ``SETUP``. ``apply(r)``, for ``r`` on
    the free components in increasing order, embeds ``r`` with zeros on the held ones, applies one V-cycle
    and returns the free components: P^T M^-1 P, symmetric positive definite when M^-1 is."""
    pyamg = require()
    held = np.asarray(held, dtype=bool)
    keep = sparse.diags((~held).astype(float))
    A = operator.tocsr()
    A = (keep @ A @ keep + sparse.diags(np.where(held, A.diagonal(), 0.0))).tocsr()
    A.eliminate_zeros()
    A.sort_indices()
    if ELASTIC_BLOCK > 1:
        A = A.tobsr(blocksize=(ELASTIC_BLOCK, ELASTIC_BLOCK))
    B = near_null_space(coordinates)
    hierarchy = pyamg.smoothed_aggregation_solver(A, B=B, **SETUP)
    cycle = v_cycle(hierarchy)
    free = np.flatnonzero(~held)
    size = held.size

    def apply(r):
        full = np.zeros(size)
        full[free] = r
        return cycle(full).reshape(-1)[free]
    return apply, len(hierarchy.levels)
