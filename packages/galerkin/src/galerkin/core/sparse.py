# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Sparse matrices whose values may be live while their pattern is static.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

A ``CooMatrix`` keeps row and column indices as NumPy integer arrays (the
sparsity pattern, fixed by the mesh) and its entries in the caller's array
library, so an entry can carry a derivative. Repeated (row, column) pairs add,
as in SciPy's COO format. Solvers convert to SciPy only at the solve.
"""
from dataclasses import dataclass

import numpy as np

from .backend import Backend, backend_of, lift, live_namespace, namespace, scatter_add


@dataclass(frozen=True)
class CooMatrix:
    rows: np.ndarray
    cols: np.ndarray
    values: object
    shape: tuple

    def __post_init__(self):
        rows, cols = np.asarray(self.rows), np.asarray(self.cols)
        if rows.ndim != 1 or cols.shape != rows.shape or rows.dtype.kind not in "iu" or cols.dtype.kind not in "iu":
            raise ValueError("rows and cols must be 1-D integer arrays of equal length")
        if len(self.shape) != 2 or self.values.shape != rows.shape:
            raise ValueError("values must be 1-D with one entry per (row, col) pair, shape must be 2-D")
        if len(rows) and (rows.min() < 0 or cols.min() < 0
                          or rows.max() >= self.shape[0] or cols.max() >= self.shape[1]):
            raise ValueError("row or column index outside the matrix shape")
        object.__setattr__(self, "rows", rows)
        object.__setattr__(self, "cols", cols)
        object.__setattr__(self, "shape", (int(self.shape[0]), int(self.shape[1])))

    @property
    def xp(self):
        return namespace(self.values)

    def to_dense(self):
        """The dense matrix in the values' library (duplicates added)."""
        n, m = self.shape
        flat = scatter_add(self.xp, n * m, self.rows * m + self.cols, self.values)
        return self.xp.reshape(flat, (n, m))

    def to_scipy(self):
        """A SciPy CSR matrix. NumPy values only: SciPy cannot carry a derivative."""
        if backend_of(self.xp) is not Backend.NUMPY:
            raise TypeError("to_scipy needs NumPy values; converting JAX or PyTorch values "
                            "would cut their derivatives")
        import scipy.sparse as sp
        return sp.coo_matrix((self.values, (self.rows, self.cols)), shape=self.shape).tocsr()

    def to_scipy_array(self):
        """A SciPy CSR sparse array (``csr_array``), for galerkin's own solves.

        The same entries as :meth:`to_scipy`, summed in the same order (the index
        arrays keep their 64-bit type, which ``csr_matrix`` narrows to 32 bits), but
        SciPy's array interface: ``*`` is entrywise and ``@`` the product, and
        ``sum(axis=...)`` returns a 1-D ndarray. SciPy is
        deprecating the matrix classes (``csr_matrix``) in favour of these.
        :meth:`to_scipy` still returns ``csr_matrix`` because the assembly functions
        return it to callers. NumPy values only, as for :meth:`to_scipy`.
        """
        if backend_of(self.xp) is not Backend.NUMPY:
            raise TypeError("to_scipy_array needs NumPy values; converting JAX or PyTorch values "
                            "would cut their derivatives")
        import scipy.sparse as sp
        return sp.coo_array((self.values, (self.rows, self.cols)), shape=self.shape).tocsr()

    def coalesce(self):
        """The same matrix with each (row, col) pair once, duplicates added.

        A smaller pattern for repeated products: assembled matrices hold one entry
        per element contribution. Values stay in their library (a scatter-add).
        """
        n, m = self.shape
        keys, inverse = np.unique(self.rows.astype(np.int64) * m + self.cols, return_inverse=True)
        values = scatter_add(self.xp, len(keys), inverse.ravel(), self.values)
        return CooMatrix(keys // m, keys % m, values, self.shape)

    def matvec(self, x):
        """``A @ x`` for x of shape (n,), in the values' library.

        On NumPy this is the SciPy CSR product of :meth:`to_scipy_array`, so it rounds
        as the hand-written assembly's ``K @ x`` did; elsewhere a scatter-add.
        """
        xp = live_namespace(self.values, x)
        if backend_of(xp) is Backend.NUMPY:
            return self.to_scipy_array() @ x
        return scatter_add(xp, self.shape[0], self.rows, lift(xp, self.values) * lift(xp, x)[self.cols])

    def __add__(self, other):
        """The sum as one CooMatrix (entries concatenated, duplicates add)."""
        if not isinstance(other, CooMatrix) or other.shape != self.shape:
            return NotImplemented
        xp = live_namespace(self.values, other.values)
        return CooMatrix(np.concatenate([self.rows, other.rows]), np.concatenate([self.cols, other.cols]),
                         xp.concat([lift(xp, self.values), lift(xp, other.values)]), self.shape)
