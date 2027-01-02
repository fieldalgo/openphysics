# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A factor used again where its matrix is the same, byte for byte.

Internal module, consistent units: not part of galerkin's public API. Across public calls, for a caller that opens it;
``core.factor_reuse`` is for the solves of one call. ``kept_factor(name, matrix, points, make)`` is ``make()``, the factor of
``matrix``. Inside ``keeping_factors(kept)`` it is the last factor of that name when the matrix had the same shape, pattern and
values and its unknowns the same places ``points``, from which the order of elimination is made. Nothing else decides, so a
value that changes any entry of the matrix makes a new factor, and one that changes only the right-hand side does not. A
factor is a function of these alone: a solve with a kept one gives the bits of a solve with a new one.

One factor per name is held, and none of more than ``limit`` bytes.
"""
import contextvars
import hashlib
from contextlib import contextmanager

import numpy as np

from .factor_reuse import factor_bytes

__all__ = ["KEPT_LIMIT", "KeptFactors", "keeping_factors", "kept_factor"]

#: the most bytes of one factor that is held, counted by ``core.factor_reuse.factor_bytes``
KEPT_LIMIT = 2 * 2**30

_OPEN: contextvars.ContextVar = contextvars.ContextVar("galerkin_kept_factors", default=None)


class KeptFactors:
    """``{name: (digest of the matrix and the points, factor)}``; ``clear()`` lets go of all."""

    def __init__(self, limit=KEPT_LIMIT):
        self.limit, self.held = limit, {}

    def clear(self):
        self.held.clear()


@contextmanager
def keeping_factors(kept):
    token = _OPEN.set(kept)
    try:
        yield kept
    finally:
        _OPEN.reset(token)


def _digest(matrix, points):
    sink = hashlib.sha256(f"{matrix.format} {matrix.shape}".encode())
    for array in (matrix.indptr, matrix.indices, matrix.data, np.asarray(points)):
        sink.update(f"{array.dtype.str} {array.shape}".encode())
        sink.update(np.ascontiguousarray(array).data)
    return sink.digest()


def kept_factor(name, matrix, points, make):
    """``make()``, the factor of the sparse (CSC or CSR) ``matrix``, or the kept one (module text)."""
    kept = _OPEN.get()
    if kept is None:
        return make()
    key = _digest(matrix, points)
    held = kept.held.get(name)
    if held is not None and held[0] == key:
        return held[1]
    kept.held.pop(name, None)                            # let go before the next one is made: one at a time in memory
    held = None
    factor = make()
    if factor_bytes(factor, matrix.dtype) <= kept.limit:
        kept.held[name] = (key, factor)
    return factor
