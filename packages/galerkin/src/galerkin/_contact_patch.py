# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the mortar contact solvers of contact2d and contact3d share about a contact pair after the solve."""


def pair_force(offset, count, dim, *terms):
    """Force of one pair on its slave body, (dim,): the sum over the body's ``count`` DOFs from ``offset`` of B^T lambda for
    every (B, lambda) in terms. A body in several pairs feels their sum, which is not the force of any one of them."""
    total = sum(coupling.T @ multiplier for coupling, multiplier in terms)
    return total[offset:offset + count].reshape(-1, dim).sum(axis=0)
