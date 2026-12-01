# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The entry that fixes an eigenvector's phase or sign.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

The solvers make the largest-magnitude entry of each returned vector real and
positive. Symmetric meshes often give several entries of equal magnitude, and
which of them ``argmax`` returns then depends on the last bit of each one: a
phase rotation, another BLAS kernel or another LAPACK build can move that bit
and with it the chosen entry, flipping the sign of a real vector. The pivot is
therefore the lowest index among the entries within a relative ``TIE`` of the
largest magnitude. Rounding moves a magnitude by a few units in the last place,
far below ``TIE``, so the solver and a test that re-selects the pivot from the
returned (already rotated) vector agree.
"""
import numpy as np

TIE = 1e-12


def pivot_index(values, axis=None):
    """Lowest index whose magnitude is within ``TIE`` (relative) of the largest.

    ``axis=None`` takes a 1-D array and returns an ``int``; ``axis=0`` takes a
    2-D array of column vectors and returns one index per column.

    A vector holding NaN or infinity keeps ``argmax``'s choice (the first NaN, or
    the first infinity), so the caller's finiteness check still sees it.
    """
    size = np.abs(np.asarray(values))
    if axis is None:
        if size.ndim != 1:
            raise ValueError("pivot_index without axis takes a 1-D array")
        if not np.isfinite(size).all():
            return int(np.argmax(size))
        return int(np.argmax(size >= (1 - TIE) * size.max()))
    if axis != 0 or size.ndim != 2:
        raise ValueError("pivot_index takes axis=None (1-D) or axis=0 (2-D columns)")
    tied = np.argmax(size >= (1 - TIE) * size.max(axis=0), axis=0)
    return np.where(np.isfinite(size).all(axis=0), tied, np.argmax(size, axis=0))
