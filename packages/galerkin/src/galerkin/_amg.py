# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Smoothed-aggregation AMG preconditioner from the optional PyAMG dependency (``galerkin[amg]``).

Internal module, not part of galerkin's public API. ``_spd_solve`` uses ``preconditioner`` when a caller
of the steady 3D heat solve asks for ``preconditioner="amg"``, and ``_curl_iterate`` uses ``SETUP`` when a
caller of the 3D magnetostatic or eddy-current solve asks for ``solver="hx-pcg"``; PyAMG is imported only
then, never by a default path.

Every option of the setup is passed explicitly, so a change of PyAMG's defaults cannot change the
preconditioner, and none of them draws a random number. PyAMG's default prolongation smoothing
(Jacobi with ``weighting='diagonal'``) estimates a spectral radius from a ``numpy.random`` start vector;
``weighting='local'`` uses a Gershgorin row weight instead, so the setup is a function of the matrix
alone. The preconditioner is one symmetric V-cycle (symmetric block Gauss-Seidel before and after,
pseudo-inverse on the coarsest level), which keeps it symmetric positive definite for conjugate
gradients.
"""

import numpy as np

EXTRA = 'galerkin[amg]'


class AMGUnavailableError(ImportError):
    """An option that needs PyAMG was asked for without it: ``preconditioner="amg"`` of the steady 3D heat
    solve, or ``solver="hx-pcg"`` of the 3D magnetostatic and eddy-current solves. The message names the
    option and ``pip install "galerkin[amg]"``."""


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
