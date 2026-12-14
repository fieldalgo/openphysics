# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The size of the sparse factorizations a solve makes, for measuring its memory.

``record_factorizations(on_factor=None)`` is a context manager: inside it, every SuperLU factorization made
through galerkin's shared Dirichlet solve (``core.solve``: the 3D electric and steady heat direct solves, and
the other solvers built on it), the transient 3D heat integrator (one factorization per step-size group) and
the 3D elastic equilibrium (its direct factor, and a direct fallback of its iteration) is noted as
``{"rows", "nnz"}``: the factored block's rows and SuperLU's own count of the factor's stored entries (the
``nnz`` of scipy's SuperLU object, its supernodal L and U as stored). It yields the list of these entries and
calls ``on_factor(rows, nnz)`` for each when given. Reading the count copies nothing, and a solve outside the
manager does exactly what it did before. Solves through ``scipy.sparse.linalg.spsolve`` (a steady heat
system at or below 10,000 free unknowns solved without a factor object) and iterative solves are not noted.
"""
from contextlib import contextmanager

__all__ = ["record_factorizations"]

_active = []


@contextmanager
def record_factorizations(on_factor=None):
    """Note every factorization made inside the block (the module's docstring); yields the list of notes."""
    if on_factor is not None and not callable(on_factor):
        raise TypeError("on_factor must be callable")
    notes = []
    recorder = (notes, on_factor)
    _active.append(recorder)
    try:
        yield notes
    finally:
        # by identity: two recorders with equal (empty) notes compare equal
        del _active[next(i for i, r in enumerate(_active) if r is recorder)]


def note(lu):
    """``lu`` unchanged, noted by every active recorder (internal: called where galerkin factors)."""
    if _active and lu is not None:
        rows, nnz = int(lu.shape[0]), int(lu.nnz)
        for notes, on_factor in _active:
            notes.append({"rows": rows, "nnz": nnz})
            if on_factor is not None:
                on_factor(rows, nnz)
    return lu
