# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The node whose value fixes a scalar mode's peak normalization.

Private module. The scalar mode solvers divide each field by its value at the
node of largest magnitude. On a symmetric mesh several nodes are equally large,
and ``argmax`` then picks among them by the last bit of each value, which a BLAS
kernel or a phase rotation can move, flipping the sign of the returned field.
The pivot is therefore the lowest index within a relative ``TIE`` of the
largest magnitude: the same rule as galerkin's eigenvector phase (``"peak"`` in
``galerkin.mode_overlap.normalize_scalar``), copied here because simcase uses
galerkin through its public API only.
"""
import numpy as np

TIE = 1e-12


def pivot_index(values, axis=None):
    """Lowest index whose magnitude is within ``TIE`` (relative) of the largest.

    ``axis=None`` takes a 1-D array and returns an ``int``; ``axis=0`` takes a
    2-D array of column vectors and returns one index per column. A vector
    holding NaN or infinity keeps ``argmax``'s choice, so the caller's
    finiteness check still sees it.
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
