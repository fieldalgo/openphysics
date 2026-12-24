# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: lowest generalized eigenpairs of a supported structural pencil.

Shared by structural_modes3d and random_vibration3d. Columns are M-orthonormal.
"""
import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import eigsh, splu

from ._missing_modes import Uncounted, complete, negative_eigenvalues
from .core.dissection import cross_section, nested_dissection
from .core.eigen import arpack_rng
from .core.solve import spd_options

#: the refusal of an eigenpair whose residual fails: rounding alone fails it on a slender solid that is well supported
#: (measured: solved up to 100 to 130 thicknesses long, refused from 160 to 300)
SLENDER = ("the solid may also be too slender or thin: rounding alone can cause this from a length of about 150 times the "
           "thickness")
RESIDUAL_REFUSAL = f"structural eigenpair residual exceeds 1e-6; check supports and mesh conditioning; {SLENDER}"


#: couplings in a section of the mesh (``core.dissection.cross_section``) from which that order saves more than it costs;
#: the value measured for the elastic block of ``piezoelectric3d``
DISSECTION_COUPLINGS = 6000


def solve_block(stiffness, mass, count, points=None, node=None):
    size = stiffness.shape[0]
    # Use a direct symmetric solver for tiny pencils or a requested full spectrum.
    if size <= 96 or count == size:
        values, vectors = linalg.eigh(stiffness.toarray(), mass.toarray(),
                                      subset_by_index=(0, count - 1))
    else:
        values, vectors = eigsh(stiffness, k=count, M=mass, sigma=0.0, which="LM",
                                v0=np.random.default_rng(0).standard_normal(size),
                                **arpack_rng("eigsh"))
    order = np.argsort(values)
    values, vectors = values[order], vectors[:, order]
    if size > 96 and count < size:
        order = None
        if points is not None and cross_section(stiffness.tocsc(), points)[1] >= DISSECTION_COUPLINGS:
            order = nested_dissection(stiffness, points, node)
        # on a mesh as symmetric as a square or a cube one start vector can miss a copy of a repeated frequency
        factor = []

        def inverse(x):
            if not factor:
                factor.append(splu(stiffness.tocsc(), **spd_options()))
            return factor[0].solve(x)
        try:
            values, vectors = complete(values, vectors, mass=mass, shift=0.0, inverse=inverse,
                                       count_below=lambda cut: negative_eigenvalues(stiffness - cut * mass, order))
        except Uncounted as exc:
            raise ValueError(f"{exc}, or check supports and mesh conditioning; {SLENDER}") from None
    return values, vectors


def lowest_modes(stiffness, mass, count, *, nodes=None, free=None):
    """(eigenvalues, M-orthonormal columns). ``nodes`` (N, 3) and the ``free`` ones of the 3 N node-major components, if
    given, place the unknowns: the modes of a large solid are then counted in a nested-dissection order."""
    points, node = (None, None) if nodes is None else (np.asarray(nodes)[free // 3], free // 3)
    # Separate uncoupled blocks before using Lanczos: a single starting vector
    # can miss copies of an exactly repeated eigenvalue on identical solids.
    graph = stiffness.astype(bool) + mass.astype(bool)
    blocks, labels = sparse.csgraph.connected_components(graph, directed=False)
    if blocks == 1:
        return solve_block(stiffness, mass, count, points, node)
    ordering = np.argsort(labels, kind="stable")
    groups = np.split(ordering, np.flatnonzero(np.diff(labels[ordering])) + 1)
    solutions = []
    candidates = []
    for block, dofs in enumerate(groups):
        values, vectors = solve_block(stiffness[dofs][:, dofs], mass[dofs][:, dofs],
                                       min(count, len(dofs)), *(() if points is None else (points[dofs], node[dofs])))
        solutions.append(vectors)
        candidates.extend((value, block, mode) for mode, value in enumerate(values))
    lowest = sorted(candidates)[:count]
    vectors = np.zeros((len(labels), count))
    for column, (_, block, mode) in enumerate(lowest):
        vectors[groups[block], column] = solutions[block][:, mode]
    return np.array([value for value, _, _ in lowest]), vectors
