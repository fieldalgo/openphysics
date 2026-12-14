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


def preconditioner(A):
    """``(apply, levels)``: ``apply(r)`` returns one V-cycle applied to ``r`` (float64), for the
    symmetric positive definite CSR matrix ``A``."""
    pyamg = require()
    B = np.ones((A.shape[0], 1))
    hierarchy = pyamg.smoothed_aggregation_solver(A.tocsr(), B=B, **SETUP)
    operator = hierarchy.aspreconditioner(cycle='V')

    def apply(r):
        return np.asarray(operator @ r, dtype=float).reshape(-1)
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
    operator_ = hierarchy.aspreconditioner(cycle='V')
    free = np.flatnonzero(~held)
    size = held.size

    def apply(r):
        full = np.zeros(size)
        full[free] = r
        return np.asarray(operator_ @ full, dtype=float).reshape(-1)[free]
    return apply, len(hierarchy.levels)
