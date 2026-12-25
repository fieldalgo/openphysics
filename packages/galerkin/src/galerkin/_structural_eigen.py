# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: lowest generalized eigenpairs of a supported structural pencil.

Shared by structural_modes3d, prestressed_modes3d and random_vibration3d. Columns are M-orthonormal.

A slender body's restoring forces are small differences of the large nodal forces |K| |v|. Rounding in those moves an
eigenvalue by up to eps |v|^T |K| |v| whatever the solver does; ``rounding`` turns that into an estimate for each frequency, not a strict bound.
"""
import warnings

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import LinearOperator, eigsh, splu

from . import _elasticity3d, _pencil3d
from ._missing_modes import MARGIN, Skipped, Uncounted, complete, negative_eigenvalues
from ._pivot_check import clearly_regular
from .core.dissection import cross_section, dissected_factor, nested_dissection
from .core.eigen import arpack_rng, arpack_search
from .core.solve import spd_options
from .mesh3d import Mesh3D

#: the refusal of an eigenpair whose residual fails: rounding alone fails it on a slender solid that is well supported
#: (measured: solved up to 100 to 130 thicknesses long, refused from 160 to 300)
SLENDER = ("the solid may also be too slender or thin: rounding alone can cause this from a length of about 150 times the "
           "thickness")
RESIDUAL_REFUSAL = f"structural eigenpair residual exceeds 1e-6; check supports and mesh conditioning; {SLENDER}"
#: largest accepted estimate of the relative change of a frequency by rounding, and the estimate above which a result warns
ROUNDING_LIMIT, ROUNDING_NOTICE = 0.1, 0.01
#: a first search is kept with this residual relative to the elastic and inertial forces ...
FIRST_RESIDUAL = 1e-6
#: ... a repaired one needs this residual relative to |K| |v|
RESIDUAL = 1e-10
#: part of a mode's strain energy in the stress jumps of linear tetrahedra above which a result warns: a frequency about 12 % too high
LOCKING = 0.2
#: the same part for a static answer: about how much too small its motion is, within 0.09 in 12 of the 13 cases it was chosen on
STATIC_LOCKING = 0.1
#: ... and the same part with Poisson's ratio at most ``CAPPED``, which keeps the pressure jumps of nearly incompressible solids
PRESSURE_LOCKING, CAPPED = 0.5, 0.3


#: from this distance below the highest mode on, relative to it, the modes are not counted (a rounding estimate of 3.1 %)
BLIND = 0.25
#: couplings in a section of the mesh (``core.dissection.cross_section``) from which that order saves more than it costs;
#: the value measured for the elastic block of ``piezoelectric3d``
DISSECTION_COUPLINGS = 6000


def solve_block(stiffness, mass, count, points=None, node=None):
    size = stiffness.shape[0]
    # Use a direct symmetric solver for tiny pencils or a requested full spectrum.
    if size <= 96 or count == size:
        values, vectors = linalg.eigh(stiffness.toarray(), mass.toarray(),
                                      subset_by_index=(0, count - 1))
        order = np.argsort(values)
        return values[order], vectors[:, order]
    # ARPACK's convergence test has an absolute floor, eps^(2/3), on the transformed eigenvalue 1 / omega^2: in
    # s^2 a part of 1 um lies below it and stops too early. A power of two leaves the arithmetic unchanged.
    unit = 2.0 ** np.round(np.log2(np.max(np.abs(stiffness.diagonal())) / np.max(np.abs(mass.diagonal()))))
    stiffness = stiffness / unit
    order = None
    if points is not None and cross_section(stiffness.tocsc(), points)[1] >= DISSECTION_COUPLINGS:
        order = nested_dissection(stiffness, points, node)

    def dissected():
        """The factor in that order; None without one and when it fails its checks: SuperLU then orders and pivots."""
        return None if order is None else dissected_factor(splu, stiffness.tocsc(), None, order=order, accepted=clearly_regular)

    def search():
        lu = dissected()                                     # freed before the modes are counted with another factor
        return arpack_search(eigsh, stiffness, k=count, M=mass, sigma=0.0, which="LM", v0=np.random.default_rng(0).standard_normal(size),
                             OPinv=None if lu is None else LinearOperator((size, size), matvec=lu.solve, dtype=float), **arpack_rng("eigsh"))
    values, vectors = search()
    rank = np.argsort(values)
    values, vectors = values[rank], vectors[:, rank]
    # The count is blind within rounding of its cut: on a slender body it is taken further below the highest mode, or not at all.
    margin = max(MARGIN, 8 * float(rounding((stiffness,), mass, values[-1], vectors[:, [-1]])[1][0]))
    if margin < BLIND:
        # on a mesh as symmetric as a square or a cube one start vector can miss a copy of a repeated frequency
        factor = []

        def inverse(x):
            if not factor:
                factor.append(dissected() or splu(stiffness.tocsc(), **spd_options()))
            return factor[0].solve(x)
        try:
            values, vectors = complete(values, vectors, mass=mass, shift=0.0, inverse=inverse, margin=margin,
                                       count_below=lambda cut: negative_eigenvalues(stiffness - cut * mass, order))
        except Uncounted as exc:
            raise Uncounted(f"{exc}, or check supports and mesh conditioning; {SLENDER}") from None
    return values * unit, vectors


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


class FrequencyRoundingWarning(RuntimeWarning):
    """Rounding may move a returned frequency of a slender body by more than 1 %."""


class LockingWarning(RuntimeWarning):
    """Linear tetrahedra are much too stiff in this body, so the frequencies are too high."""


def jump_energy(mesh, displacement, youngs_modulus, poisson_ratio):
    """(2, count) part of the strain energy of each field (count, nodes, 3) on a linear mesh that lies in the difference between the stress of
    the elements and its volume-weighted nodal means, taken in each region on its own.

    It estimates how much too large the energy is: in bending modes of clamped bars it came within 0.1 of 1 - (true / computed frequency)^2 up
    to errors of 60 %, and stayed at 0.6 to 0.9 beyond. For other modes it can be lower.
    Towards incompressibility pressure jumps cost no energy although they block the motion: the first row falls to 0 there. The second
    takes both energies with Poisson's ratio at most 0.3 and overstates the error above that ratio.
    """
    gradients, volumes = _elasticity3d.element_geometry(mesh)
    _, _, shear, lame = _elasticity3d.elastic_moduli(mesh, youngs_modulus, poisson_ratio)
    shear, lame = (np.broadcast_to(value, volumes.shape) for value in (shear, lame))
    ratios = [lame / (3 * lame + 2 * shear)]
    ratios.append(np.minimum(ratios[0], CAPPED / (1 + CAPPED)))
    regions = np.zeros(len(volumes), dtype=int) if mesh.regions is None else np.asarray(mesh.regions)
    place = mesh.tets + mesh.num_nodes * regions[:, None]
    size = mesh.num_nodes * (int(regions.max()) + 1)
    weight = np.bincount(place.ravel(), np.repeat(volumes, 4), size)
    weight[weight == 0] = 1.0

    def product(stress, ratio):
        """2 mu times twice the energy density of a stress (T, ..., 3, 3)."""
        trace = np.trace(stress, axis1=-2, axis2=-1)
        return np.sum(stress ** 2, axis=(-2, -1)) - (ratio * (trace ** 2).T).T

    parts = []
    for field in displacement:
        _, stress = _elasticity3d.strain_stress(mesh, field, gradients, shear, lame)
        mean = np.zeros((size, 3, 3))
        np.add.at(mean, place, (volumes[:, None, None] * stress)[:, None])
        jump = (mean / weight[:, None, None])[place] - stress[:, None]
        # The exact integral of the square of a field that is linear in the tetrahedron.
        for ratio in ratios:
            error = (product(jump, ratio).sum(axis=1) + product(jump.sum(axis=1), ratio)) / 20
            total = np.sum(volumes / shear * product(stress, ratio))
            parts.append(np.sum(volumes / shear * error) / total if total > 0 else 0.0)
    return np.reshape(parts, (-1, 2)).T


def warn_locking(mesh, displacement, youngs_modulus, poisson_ratio, stacklevel=3, *, loads=False):
    """Warn when modes (count, nodes, 3) on linear tetrahedra, or with ``loads`` static responses, are much too stiff. Quadratic meshes pass."""
    if not isinstance(mesh, Mesh3D) or not len(displacement):
        return
    what = "motions under a load may be several times too small" if loads else "frequencies may be several times too high"
    part, pressure = (float(row.max()) for row in jump_energy(mesh, displacement, youngs_modulus, poisson_ratio))
    if pressure > PRESSURE_LOCKING and pressure > part + 0.1:
        warnings.warn(f"linear tetrahedra are too stiff for this nearly incompressible body: the pressure jumps between elements, so {what}, by an "
                      "amount that cannot be told here, and more cells help little. Use a QuadraticMesh3D (solve_prestressed_modes_3d without a load "
                      "takes one); the rounding estimate does not contain this error", LockingWarning, stacklevel=stacklevel)
    elif loads and part > STATIC_LOCKING:
        warnings.warn(f"linear tetrahedra are about {part:.0%} too stiff for this body: a load moves it too little by at least roughly that "
                      "much (estimated from the stress jumps between elements). Use a QuadraticMesh3D, which removes this, or a finer mesh; the rounding estimate does not "
                      "contain this error", LockingWarning, stacklevel=stacklevel)
    elif not loads and part > LOCKING:
        warnings.warn(f"linear tetrahedra are too stiff for this body: stress jumps between elements hold {part:.0%} of the strain energy of a mode, so its "
                      f"frequency is too high, by roughly {1 / np.sqrt(1 - min(part, 0.99)) - 1:.0%}. Use a QuadraticMesh3D (solve_prestressed_modes_3d "
                      "without a load takes one) or more cells across the thickness; the rounding estimate does not contain this error",
                      LockingWarning, stacklevel=stacklevel)


class Inseparable(ValueError):
    """Rounding decides the lowest eigenvalue, or a part of the body moves without strain."""


def rounding(terms, mass, values, vectors):
    """(residual relative to |K| |v|, estimate of the relative change of each frequency by rounding).

    ``terms`` are the matrices whose sum is the stiffness. The estimate is |v|^T (eps |K| |v| + |r|) / (2 lambda), the relative
    error of the frequency and not of its square; it is infinite for an eigenvalue that is not positive.
    """
    size = np.abs(vectors)
    forces = sum(abs(term) @ size for term in terms)
    unbalanced = np.abs(sum(term @ vectors for term in terms) - (mass @ vectors) * values)
    moved = np.sum(size * (np.finfo(float).eps * forces + unbalanced), axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        estimate = np.where(values > 0, moved / (2 * values), np.inf)
        residual = np.linalg.norm(unbalanced, axis=0) / np.linalg.norm(forces, axis=0)
    return residual, estimate


def warn_rounding(estimate, stacklevel=3):
    """Warn when the largest estimate is above the notice level."""
    largest = float(np.max(estimate, initial=0.0))
    if largest > ROUNDING_NOTICE:
        warnings.warn(f"rounding may move a frequency of this slender body by an estimated {largest:.1%} (relative_rounding_estimate); in "
                      "measurements on slender bars the true error was about a tenth of this estimate", FrequencyRoundingWarning,
                      stacklevel=stacklevel)


def resolved_modes(terms, mass, count):
    """The ``count`` lowest eigenpairs of an ill-conditioned positive definite pencil, for bodies on which a plain search fails.

    The count of missed modes is taken as far below the highest one as rounding requires, and not at all where the rounding estimate of that
    mode exceeds 3.1 %. The values are Rayleigh quotients. One inverse iteration at the end cleans copies of a repeated value.
    Refined solves or a Rayleigh-Ritz step brought nothing on bars 1000 to 2000 times longer than thick. Raises ``_pencil3d.Singular`` or ``_pencil3d.Unresolved``.
    """
    scale, scaled = _pencil3d.scaled(terms[0], (*terms, mass))
    k, m = sum(scaled[:-1]).tocsr(), scaled[-1]
    unit = float(np.max(m.diagonal()))
    m = m / unit
    size = k.shape[0]

    def finish(values, vectors):
        return values[:count] / unit, scale[:, None] * vectors[:, :count] / np.sqrt(unit)

    if size <= _pencil3d.DENSE or count + 2 >= size - 1:
        a, b = k.toarray(), m.toarray()
        return finish(*linalg.eigh((a + a.T) / 2, (b + b.T) / 2, subset_by_index=(0, count - 1)))
    inverse, negative = _pencil3d.factorize(k)
    if negative:
        raise _pencil3d.Singular(f"{negative} negative eigenvalue(s)")
    found, search, before = np.empty((size, 0)), count + 2, None
    rng = np.random.default_rng(0)

    def orthonormal(vectors):
        for _ in range(2):
            gram = vectors.T @ (m @ vectors)
            vectors = linalg.solve_triangular(np.linalg.cholesky((gram + gram.T) / 2), vectors.T, lower=True).T
        return vectors

    def cleaned(vectors):
        vectors = orthonormal(np.column_stack([inverse(column) for column in (m @ vectors[:, :count]).T]))
        values = np.einsum("ij,ij->j", vectors, k @ vectors)
        order = np.argsort(values)
        return finish(values[order], vectors[:, order])

    while True:
        def solve(x, basis=found, weighted=m @ found):
            y = inverse(np.ravel(x))
            return y - basis @ (weighted.T @ y)
        _, vectors = arpack_search(eigsh, k, k=min(search, size - 1), M=m, sigma=0.0, which="LM",
                                   OPinv=LinearOperator(k.shape, matvec=solve, dtype=float), v0=solve(rng.standard_normal(size)),
                                   **arpack_rng("eigsh"))
        found = np.column_stack([found, vectors])
        found = orthonormal(found)
        values = np.einsum("ij,ij->j", found, k @ found)
        order = np.argsort(values)
        values, found = values[order], found[:, order]
        top = values[count - 1]
        # The count is blind within rounding of its cut, so it is taken at two of them.
        margin = max(_pencil3d.COUNT_MARGIN, 8 * float(rounding(scaled[:-1], m, top, found[:, [count - 1]])[1][0]))
        if margin >= BLIND:
            return cleaned(found)
        missing = min(_pencil3d.factorize(k - cut * m)[1] - int(np.sum(values < cut))
                      for cut in (top * (1 - margin), top * (1 - 3 * margin)))
        if missing <= 0:
            return cleaned(found)
        if (before is not None and missing >= before) or found.shape[1] + missing >= size - 1:
            raise _pencil3d.Unresolved(f"{missing} mode(s) below the highest returned frequency were not found")
        before, search = missing, missing


def judged_modes(terms, mass, count, first, dilatation):
    """(values, vectors, residual, estimate) of the lowest modes, or ``Inseparable`` with both ratios.

    ``first()`` is the plain search. Its result is returned as it is when it passes; otherwise ``resolved_modes`` decides.
    ``dilatation`` is a uniform dilatation on the same components, whose Rayleigh quotient sets the scale of the message.
    """
    try:
        values, vectors = first()
    except (RuntimeError, Skipped, _pencil3d.Singular, _pencil3d.Unresolved):
        values = None
    if values is not None and np.all(np.isfinite(values) & (values > 0)):
        inertial = (mass @ vectors) * values
        parts = [term @ vectors for term in terms]
        relative = np.linalg.norm(sum(parts) - inertial, axis=0) / (
            sum(np.linalg.norm(part, axis=0) for part in parts) + np.linalg.norm(inertial, axis=0))
        residual, estimate = rounding(terms, mass, values, vectors)
        if np.all(np.isfinite(relative) & (relative <= FIRST_RESIDUAL)) and np.all(estimate <= ROUNDING_LIMIT):
            return values, vectors, residual, estimate
    try:
        values, vectors = resolved_modes(terms, mass, count)
    except (RuntimeError, np.linalg.LinAlgError, _pencil3d.Singular, _pencil3d.Unresolved) as exc:
        raise Inseparable(f"the stiffness cannot be told from a singular one ({exc})") from None
    residual, estimate = rounding(terms, mass, values, vectors)
    worst = int(np.argmax(estimate))
    if not estimate[worst] <= ROUNDING_LIMIT:
        quotient = float(dilatation @ (terms[0] @ dilatation)) / float(dilatation @ (mass @ dilatation))
        moved = float(np.abs(vectors[:, worst]) @ sum(abs(term) @ np.abs(vectors[:, worst]) for term in terms)) * np.finfo(float).eps
        raise Inseparable(f"an eigenvalue is {values[worst] / quotient:.1e} of that of a uniform dilatation, where rounding alone gives "
                          f"up to {moved / quotient:.1e}")
    if not np.all(residual <= RESIDUAL):
        raise ValueError(f"structural eigenpair residual exceeds {RESIDUAL:g}; check supports and mesh conditioning")
    return values, vectors, residual, estimate


CAUSES = ("a mechanism, such as two parts that share only a line of nodes, or a body so slender that its lowest frequency cannot be "
          "separated from zero; very different stiffnesses in one body, or a Poisson ratio near 0.5, add to the rounding")
