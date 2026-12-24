# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The notes of the sparse factorizations galerkin makes (``galerkin.factorizations``).

Internal module, consistent units: not part of galerkin's public API. ``recording(on_factor)`` is the
context manager behind ``galerkin.factorizations.record_factorizations``; ``note(lu)`` is called where galerkin
factors (the shared Dirichlet solve here in core, the transient 3D heat integrator, the 3D elastic
equilibrium) and hands every active recorder ``{"rows", "nnz"}``. It lives in core so that core's solve can
note without importing a layer above it.
"""
from contextlib import contextmanager

_active = []


@contextmanager
def recording(on_factor=None):
    """Note every factorization made inside the block; yields the list of notes."""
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


def note(lu, ordering=None):
    """``lu`` unchanged, noted by every active recorder; ``ordering`` (a name) is added to the note when given."""
    if _active and lu is not None:
        rows, nnz = int(lu.shape[0]), int(lu.nnz)
        for notes, on_factor in _active:
            notes.append({"rows": rows, "nnz": nnz} if ordering is None
                         else {"rows": rows, "nnz": nnz, "ordering": ordering})
            if on_factor is not None:
                on_factor(rows, nnz)
    return lu
