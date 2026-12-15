# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The inverse one-norm estimate of a sparse LU factor, shared by the harmonic solvers' singularity tests."""
import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import LinearOperator, aslinearoperator, onenormest


def inverse_one_norm(factor):
    size = factor.shape[0]
    if size <= 32:
        return linalg.norm(factor.solve(np.eye(size)), 1)
    # The deterministic one-column estimator starts with ones, which can
    # be orthogonal to an antisymmetric mode. Right multiplication by a
    # diagonal of unit phases preserves the inverse one-norm and gives that
    # first probe distinct phases on the DOFs without using global RNG state.
    phase = np.exp(2j * np.pi * np.random.default_rng(0).random(size))
    inverse = LinearOperator(factor.shape, dtype=complex, matvec=factor.solve,
                             rmatvec=lambda x: factor.solve(x, trans="H"))
    # Operator composition also supplies the Hermitian adjoint to the estimator.
    rotation = aslinearoperator(sparse.diags(phase, format="csr"))
    return onenormest(inverse @ rotation, t=1)
