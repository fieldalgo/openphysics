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
from scipy.sparse.linalg import LinearOperator, eigsh

from . import _pencil3d
from .core.eigen import arpack_rng

#: the refusal of an eigenpair whose residual fails: rounding alone fails it on a slender solid that is well supported
#: (measured: solved up to 100 to 130 thicknesses long, refused from 160 to 300)
RESIDUAL_REFUSAL = ("structural eigenpair residual exceeds 1e-6; check supports and mesh conditioning; the solid may also be "
                    "too slender or thin: rounding alone can cause this from a length of about 150 times the thickness")
#: largest accepted estimate of the relative change of a frequency by rounding, and the estimate above which a result warns
ROUNDING_LIMIT, ROUNDING_NOTICE = 0.1, 0.01
#: a first search is kept with this residual relative to the elastic and inertial forces ...
FIRST_RESIDUAL = 1e-6
#: ... a repaired one needs this residual relative to |K| |v|
RESIDUAL = 1e-10


def solve_block(stiffness, mass, count):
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


class FrequencyRoundingWarning(RuntimeWarning):
    """Rounding may move a returned frequency of a slender body by more than 1 %."""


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
                      stacklevel=stacklevel + 1)


def resolved_modes(terms, mass, count):
    """The ``count`` lowest eigenpairs of an ill-conditioned positive definite pencil, for bodies on which a plain search fails.

    The count of missed modes is taken as far below the highest one as rounding requires, and the values are Rayleigh quotients.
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
    while True:
        def solve(x, basis=found, weighted=m @ found):
            y = inverse(np.ravel(x))
            return y - basis @ (weighted.T @ y)
        _, vectors = eigsh(k, k=min(search, size - 1), M=m, sigma=0.0, which="LM",
                           OPinv=LinearOperator(k.shape, matvec=solve, dtype=float), v0=solve(rng.standard_normal(size)),
                           **arpack_rng("eigsh"))
        found = np.column_stack([found, vectors])
        for _ in range(2):
            gram = found.T @ (m @ found)
            found = linalg.solve_triangular(np.linalg.cholesky((gram + gram.T) / 2), found.T, lower=True).T
        values = np.einsum("ij,ij->j", found, k @ found)
        order = np.argsort(values)
        values, found = values[order], found[:, order]
        top = values[count - 1]
        # The count is blind within rounding of its cut, so it is taken at two of them.
        margin = max(_pencil3d.COUNT_MARGIN, 8 * float(rounding(scaled[:-1], m, top, found[:, [count - 1]])[1][0]))
        if margin >= 0.25:
            return finish(values, found)
        missing = min(_pencil3d.factorize(k - cut * m)[1] - int(np.sum(values < cut))
                      for cut in (top * (1 - margin), top * (1 - 3 * margin)))
        if missing <= 0:
            return finish(values, found)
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
    except (RuntimeError, _pencil3d.Singular, _pencil3d.Unresolved):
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
          "separated from zero")
