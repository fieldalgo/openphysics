# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The sparse factorizations a solve makes, for measuring a run (galerkin's ``record_factorizations``)."""
from contextlib import contextmanager


@contextmanager
def record_factorizations(on_factor=None):
    """Note every sparse direct factorization the solves inside the block make: galerkin's
    ``factorizations.record_factorizations``. It yields the list of notes ``{"rows", "nnz"}`` (``nnz`` SuperLU's own
    count of stored entries) and calls ``on_factor(rows, nnz)`` for each; recorders nest. Outside it nothing is
    noted and the solves are unchanged. Studio's CAD runs measure ``measured.factors`` with it."""
    from galerkin.factorizations import record_factorizations as recorder
    with recorder(on_factor=on_factor) as notes:
        yield notes
