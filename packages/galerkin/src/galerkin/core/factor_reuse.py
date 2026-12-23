# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Keep a sparse factor while the matrix it was made from comes back bitwise the same.

Internal module, consistent units: not part of galerkin's public API.

``KeptFactor(factor)`` wraps a factor function (``splu``, or one with fixed options). Calling it with a matrix
returns the factor of that matrix. It keeps the last matrix and its factor. If the next matrix has the same
shape, dtype, index arrays and the same bytes of values, it returns the kept factor instead of factoring again.
The arrays are compared in full, with no hash and so no collision. The values are compared byte for byte, so
-0.0 and 0.0 differ and a NaN matches only a NaN with the same bits.

The kept factor solves exactly as a new factor of the same matrix would, since SuperLU factors the same input the
same way. So the answers are bitwise those of factoring every time.

Otherwise it releases the kept factor **before** it factors the new matrix, so the two are never alive together.
A factor that raises is not kept, and the same matrix then raises again. One instance holds at most one factor; it
is meant to live for one public call (a Newton loop or load path), never across calls.

``keep_limit`` (bytes, optional) bounds what is kept: a factor whose estimated size is above it is returned but not
kept, so it is freed once the caller drops it, as without this class. The estimate is SuperLU's count of stored
entries times the value size plus a 4-byte index. Answers are the same on either side of the bound.
"""
import numpy as np
import scipy.sparse as sp


class KeptFactor:
    """The factor of the last matrix, reused while the next matrix is bitwise the same."""

    def __init__(self, factor, keep_limit=None):
        self._factor = factor
        self._limit = keep_limit
        self._key = None
        self._lu = None

    def __call__(self, matrix):
        matrix = sp.csc_matrix(matrix) if not sp.issparse(matrix) or matrix.format != "csc" else matrix
        key = (matrix.shape, matrix.dtype, matrix.indptr, matrix.indices, matrix.data)
        if self._lu is not None and _same(self._key, key):
            return self._lu
        self._key = self._lu = None                     # release the old factor first
        lu = self._factor(matrix)
        if self._limit is not None and factor_bytes(lu, matrix.dtype) > self._limit:
            return lu                                   # too large to keep: freed when the caller drops it
        self._key = (key[0], key[1], key[2].copy(), key[3].copy(), key[4].copy())
        self._lu = lu
        return lu

    def release(self):
        """Drop the kept factor and matrix."""
        self._key = self._lu = None


def factor_bytes(lu, dtype):
    """Estimated memory of a SuperLU factor: its stored entries times (value size + a 4-byte index)."""
    return int(lu.nnz) * (np.dtype(dtype).itemsize + 4)


def _same(a, b):
    return (a[0] == b[0] and a[1] == b[1] and np.array_equal(a[2], b[2]) and np.array_equal(a[3], b[3])
            and a[4].shape == b[4].shape
            and np.array_equal(np.ascontiguousarray(a[4]).view(np.uint8), np.ascontiguousarray(b[4]).view(np.uint8)))
