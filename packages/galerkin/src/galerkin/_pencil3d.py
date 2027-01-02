# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: pieces shared by the prestressed and the rotating 3D modes.

The consistent mass of both tetrahedra, factorizations that also count negative eigenvalues, and the lowest
eigenpairs of a symmetric pencil with a count that no mode below the highest returned one is missing.
"""
import numpy as np
from scipy import linalg, sparse
from scipy.sparse.csgraph import reverse_cuthill_mckee
from scipy.sparse.linalg import LinearOperator, eigsh
from .core.solve import splu

from . import _elasticity3d, buckling3d
from ._quadratic_bulk3d import tet10_basis
from ._tetra_materials import region_property
from .assembly3d import assemble_mass_3d
from .core.eigen import arpack_rng, arpack_search
from .mesh3d import Mesh3D

#: pencils of at most this size are solved densely
DENSE = 96
#: the count of modes is taken this far (relative, in omega^2) below the highest returned one
COUNT_MARGIN = 1e-6

_N14, D14 = tet10_basis(buckling3d.RULE14[0])
#: int N_a N_b dV / V on a straight-sided ten-node tetrahedron (degree 4, inside the rule's degree 5)
_MASS10 = np.einsum("q,qa,qb->ab", buckling3d.RULE14[1], _N14, _N14)


def scalar_mass(mesh, mass_density):
    """The consistent mass (num_nodes, num_nodes) of one displacement component."""
    if isinstance(mesh, Mesh3D):
        return assemble_mass_3d(mesh, region_property(mesh, mass_density, "mass_density", positive=True)).tocsr()
    density = region_property(mesh.linear_mesh, mass_density, "mass_density", positive=True)
    _, volumes = _elasticity3d.element_geometry(mesh.linear_mesh)
    density = np.broadcast_to(np.asarray(density, dtype=float), volumes.shape)
    tets = mesh.tets
    rows, cols = np.repeat(tets, 10, axis=1).ravel(), np.tile(tets, (1, 10)).ravel()
    data = ((density * volumes)[:, None, None] * _MASS10).ravel()
    return sparse.coo_matrix((data, (rows, cols)), shape=(mesh.num_nodes, mesh.num_nodes)).tocsr()


def vector_mass(scalar):
    """The scalar mass on each of the three components, node-major like the stiffness."""
    return sparse.kron(scalar, sparse.identity(3, format="csr"), format="csr")


def static_geometric_stiffness(mesh, **loads):
    """(K_sigma, displacement, element stress) of the static loads on all components, or None without a load."""
    if all(loads[name] is None for name in ("traction", "body_force_density", "temperature")):
        if loads["stress_free_temperature"] is not None or loads["linear_expansion_coefficient"] is not None:
            raise ValueError("stress_free_temperature and linear_expansion_coefficient need a temperature")
        return None
    sigma, static = buckling3d.prestress_state(mesh, **loads)
    if not np.isfinite(sigma).all():
        raise ValueError("the static stress is not finite")
    return buckling3d.geometric_stiffness(mesh, sigma), \
        np.asarray(static.displacement, dtype=float), np.asarray(static.stress, dtype=float)


class Singular(ValueError):
    """The matrix has no factorization with diagonal pivots."""


class Unresolved(ValueError):
    """Repeated searches do not bring the modes that the count finds missing: rounding decides the count."""


def factorize(matrix):
    """(solve, number of negative eigenvalues) of a sparse Hermitian matrix.

    With diagonal pivots only, P A P^T = L U with U = D L^H, so the signs of U's diagonal are the inertia
    of A (Sylvester). The reverse Cuthill-McKee ordering suits slender bodies: a pinned bar with 38,880
    components factors in 1.2 s against 13.4 s with SuperLU's minimum-degree ordering.
    """
    matrix = matrix.tocsr()
    order = reverse_cuthill_mckee(matrix, symmetric_mode=True)
    try:
        factor = splu(matrix[order][:, order].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.0,
                      options={"SymmetricMode": True})
    except RuntimeError as exc:
        raise Singular(str(exc)) from None
    if not np.array_equal(factor.perm_r, factor.perm_c):
        raise Singular("a diagonal pivot vanished")
    inverse = np.argsort(order)

    def solve(x):
        return factor.solve(x[order])[inverse]

    return solve, int(np.sum(factor.U.diagonal().real < 0))


def unstable_static_modes(mesh, elastic, geometric, prestress_displacement, free) -> int:
    """How many modes of the static state are unstable: the negative eigenvalues of K + K_sigma on the components that
    the static solve leaves free.

    ``elastic`` and ``geometric`` hold all components; ``free`` are those of the vibration, on which the caller has
    found K + K_sigma positive definite. It is then positive definite on every subset of them, so static supports that
    hold all the vibration's need no factorization. A state exactly at its buckling load counts as unstable.
    """
    if geometric is None or prestress_displacement is None:
        return 0
    held = np.zeros(3 * mesh.num_nodes, dtype=bool)
    held[[3 * int(node) + int(component) for node, component in prestress_displacement]] = True
    loose = np.flatnonzero(~held)
    if np.isin(loose, free).all():
        return 0
    return negative_modes(elastic, elastic + geometric, loose)


def negative_modes(elastic, tangent, loose) -> int:
    """The negative eigenvalues of ``tangent`` on the components ``loose``, scaled by ``elastic``; a zero one counts."""
    _, (tangent,) = scaled(elastic[loose][:, loose], (tangent[loose][:, loose],))
    try:
        return factorize(tangent)[1]
    except Singular:                                   # a zero pivot: move the zero to the unstable side and count
        return factorize(tangent - 1e-12 * sparse.identity(len(loose), format="csr"))[1]


def scaled(elastic, matrices):
    """Diagonal scaling by the elastic stiffness: (scale, [scale * matrix * scale])."""
    scale = 1 / np.sqrt(elastic.diagonal())
    diagonal = sparse.diags(scale)
    return scale, [(diagonal @ m @ diagonal).tocsr() for m in matrices]


def lowest_modes(stiffness, mass, count):
    """The ``count`` lowest eigenpairs of a positive definite symmetric pencil, columns M-orthonormal.

    A single Lanczos start vector can miss a copy of a repeated eigenvalue. The number of eigenvalues below
    the highest returned one is therefore counted from a factorization; while copies are missing, the search
    is repeated with the modes already found deflated. Raises ``Singular`` for a stiffness that is not
    positive definite.
    """
    size = stiffness.shape[0]
    if size <= DENSE or count >= size - 1:
        a, b = stiffness.toarray(), mass.toarray()
        values, vectors = linalg.eigh((a + a.T) / 2, (b + b.T) / 2, subset_by_index=(0, count - 1))
        if values[0] <= 0:
            raise Singular("not positive definite")
        return values, vectors
    inverse, negative = factorize(stiffness)
    if negative:
        raise Singular(f"{negative} negative eigenvalue(s)")
    found_values, found = np.empty(0), np.empty((size, 0))
    rng = np.random.default_rng(0)
    wanted, before = count, None
    while True:
        def solve(x, basis=found, weighted=mass @ found):
            y = inverse(np.ravel(x))
            return y - basis @ (weighted.T @ y)
        values, vectors = arpack_search(eigsh, stiffness, k=min(wanted, size - 1), M=mass, sigma=0.0, which="LM",
                                        OPinv=LinearOperator(stiffness.shape, matvec=solve, dtype=float),
                                        v0=solve(rng.standard_normal(size)), **arpack_rng("eigsh"))
        found_values = np.concatenate([found_values, values])
        found = np.column_stack([found, vectors])
        order = np.argsort(found_values)
        found_values, found = found_values[order], found[:, order]
        cut = found_values[count - 1] * (1 - COUNT_MARGIN)
        below = factorize(stiffness - cut * mass)[1]
        missing = below - int(np.sum(found_values < cut))
        if missing <= 0:
            return found_values[:count], found[:, :count]
        if before is not None and missing >= before:
            raise Unresolved(f"{missing} mode(s) below the highest returned frequency were not found")
        before = missing
        if found.shape[1] + missing >= size - 1:
            raise ValueError(f"{missing} mode(s) below the highest returned frequency were not found")
        wanted = missing
