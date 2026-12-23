# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: lowest generalized eigenpairs of a supported structural pencil.

Shared by structural_modes3d and random_vibration3d. Columns are M-orthonormal.
"""
import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import eigsh

from .core.eigen import arpack_rng

#: the refusal of an eigenpair whose residual fails: rounding alone fails it on a slender solid that is well supported
#: (measured: solved up to 100 to 130 thicknesses long, refused from 160 to 300)
RESIDUAL_REFUSAL = ("structural eigenpair residual exceeds 1e-6; check supports and mesh conditioning; the solid may also be "
                    "too slender or thin: rounding alone can cause this from a length of about 150 times the thickness")


def solve_block(stiffness, mass, count):
    size = stiffness.shape[0]
    # Use a direct symmetric solver for tiny pencils or a requested full spectrum.
    if size <= 96 or count == size:
        values, vectors = linalg.eigh(stiffness.toarray(), mass.toarray(),
                                      subset_by_index=(0, count - 1))
    else:
        # ARPACK's convergence test has an absolute floor, eps^(2/3), on the transformed eigenvalue 1 / omega^2: in
        # s^2 a part of 1 um lies below it and stops too early. A power of two leaves the arithmetic unchanged.
        unit = 2.0 ** np.round(np.log2(np.max(np.abs(stiffness.diagonal())) / np.max(np.abs(mass.diagonal()))))
        values, vectors = eigsh(stiffness / unit, k=count, M=mass, sigma=0.0, which="LM",
                                v0=np.random.default_rng(0).standard_normal(size),
                                **arpack_rng("eigsh"))
        values = values * unit
    order = np.argsort(values)
    values, vectors = values[order], vectors[:, order]
    return values, vectors


def lowest_modes(stiffness, mass, count):
    # Separate uncoupled blocks before using Lanczos: a single starting vector
    # can miss copies of an exactly repeated eigenvalue on identical solids.
    graph = stiffness.astype(bool) + mass.astype(bool)
    blocks, labels = sparse.csgraph.connected_components(graph, directed=False)
    if blocks == 1:
        return solve_block(stiffness, mass, count)
    ordering = np.argsort(labels, kind="stable")
    groups = np.split(ordering, np.flatnonzero(np.diff(labels[ordering])) + 1)
    solutions = []
    candidates = []
    for block, dofs in enumerate(groups):
        values, vectors = solve_block(stiffness[dofs][:, dofs], mass[dofs][:, dofs],
                                       min(count, len(dofs)))
        solutions.append(vectors)
        candidates.extend((value, block, mode) for mode, value in enumerate(values))
    lowest = sorted(candidates)[:count]
    vectors = np.zeros((len(labels), count))
    for column, (_, block, mode) in enumerate(lowest):
        vectors[groups[block], column] = solutions[block][:, mode]
    return np.array([value for value, _, _ in lowest]), vectors
