# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The size of the sparse factorizations a solve makes, for measuring its memory.

``record_factorizations(on_factor=None)`` is a context manager: inside it, every SuperLU factorization made
through galerkin's shared Dirichlet solve (``core.solve``: the 3D electric and steady heat direct solves, and
the other solvers built on it), the transient 3D heat integrator (one factorization per step-size group) and
the 3D elastic equilibrium (its direct factor, and a direct fallback of its iteration) and the 3D Stokes direct
solve is noted as ``{"rows", "nnz"}``, the Stokes notes also with ``"ordering"`` (``"dissection"`` or
``"COLAMD"``): the factored block's rows and SuperLU's own count of the factor's stored entries (the
``nnz`` of scipy's SuperLU object, its supernodal L and U as stored). It yields the list of these entries and
calls ``on_factor(rows, nnz)`` for each when given. Reading the count copies nothing, and a solve outside the
manager does exactly what it did before. Solves through ``scipy.sparse.linalg.spsolve`` (a steady heat
system at or below 10,000 free unknowns solved without a factor object) and iterative solves are not noted.
"""
from contextlib import contextmanager

from .core.factor_notes import recording

__all__ = ["record_factorizations"]


@contextmanager
def record_factorizations(on_factor=None):
    """Note every factorization made inside the block (the module's docstring); yields the list of notes."""
    with recording(on_factor) as notes:
        yield notes
