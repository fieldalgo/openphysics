# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Direct solves of the flow solvers' saddle-point systems: the elimination order and the acceptance of a solution of
[[A, B^T, 0], [B, 0, c], [0, c^T, 0]].

Package-private: the 2D and 3D Taylor-Hood flow solvers share it.
"""
import warnings

import numpy as np

from .core.dissection import OrderedFactor, nested_dissection

_TOLERANCE = 1e-10
_TINY = np.finfo(float).tiny
#: In 2D the order takes about as long as two factors save at 9,000 unknowns, and one saves it at 12,000 (measured on
#: regular and distorted meshes): a system is dissected from ALWAYS on, and from REPEATED on after a first solve.
REPEATED, ALWAYS = 7_000, 12_000


def unresolved(system, x, b, velocities, pressures):
    """The name of the equation that ``x`` does not solve to 1e-10, or None.

    The rows are ``velocities`` momentum rows, ``pressures`` continuity rows and at most one row for the mean
    pressure. Momentum and continuity have different units, so one common scale can hide either: with a large
    viscosity over length the momentum terms are large and a velocity that does not conserve mass passes. Each is
    therefore judged against its own terms. The velocity in the continuity scale is at least the momentum terms over
    the largest entry of their row of A, the size at which a velocity rounds, so a fluid at rest under a load passes.
    In a very thin domain (length over gap from about 1e4) that term is large and can still hide a wrong velocity.
    """
    if not np.all(np.isfinite(x)):
        return "system"
    residual = np.abs(system @ x - b)
    rows = abs(system.tocsr())
    terms = rows @ np.abs(x) + np.abs(b)
    if np.max(residual) > _TOLERANCE * max(np.max(terms), _TINY):
        return "system"
    n, end = velocities, velocities + pressures
    if n and np.max(residual[:n]) > _TOLERANCE * max(np.max(terms[:n]), _TINY):
        return "momentum"
    largest = rows[:n, :n].max(axis=1).toarray().ravel() if n else np.zeros(0)
    speed = np.divide(terms[:n], largest, out=np.zeros(n), where=largest > 0)
    continuity = terms[n:end] + rows[n:end, :n] @ speed
    if pressures and np.max(residual[n:end]) > _TOLERANCE * max(np.max(continuity), _TINY):
        return "continuity"
    return None


def refusal(part):
    """The error message for ``part`` of ``unresolved``."""
    message = "Stokes solve failed the normalized residual tolerance"
    if part == "system":
        return message + " (singular or ill-conditioned)"
    return (message + f" of the {part} equation: the viscosity over the smallest dimension of the flow (a gap, a "
            "radius) is too large or too small for the direct solve in these units. Divide the viscosity (every stress "
            "and viscosity of a non-Newtonian law), the density, the tractions and the body forces by one number that "
            "brings it near 1 Pa s/m: the velocity stays the same and the pressure is divided by that number")


class Elimination:
    """The factors of a flow's systems, which share a pattern, by nested dissection with diagonal pivots.

    Within every part of the dissection the pressures are eliminated last, so a pressure's zero diagonal has been
    filled by the velocities around it when its turn comes, and SuperLU needs no row exchanges, which would fill the
    factor. The matrix need not be symmetric; its pattern is. Nothing bounds the pivots from below, so the caller checks
    the solution, not the factor, and factors with partial pivoting when it is not good enough.

    places: (N, 2 or 3) positions of the unknowns; nodes: (N,) equal integers for the unknowns of one node; pressure:
    (N,) booleans. The order is made from the first matrix. pivot: how small a diagonal entry may be beside the largest
    of its column before SuperLU exchanges rows. kept, tail: when the matrix has other unknowns too, the (N,) indices of
    these in it and the indices of the others, which are eliminated last in the order given."""

    def __init__(self, places, nodes, pressure, *, pivot=0.0, kept=None, tail=()):
        self.places = np.column_stack([places, np.zeros((len(places), 3 - places.shape[1]))])
        self.pivot, self.kept, self.tail = pivot, kept, np.asarray(tail, dtype=int)
        self.nodes, self.pressure, self.order, self.solves, self.failed = nodes, pressure, None, 0, False

    def order_from(self, matrix):
        """Makes the order from the pattern of ``matrix``, or of one that couples the same unknowns symmetrically."""
        if self.kept is None:
            self.order = nested_dissection(matrix, self.places, self.nodes, last=self.pressure)
        else:
            order = nested_dissection(matrix[self.kept][:, self.kept], self.places, self.nodes, last=self.pressure)
            self.order = np.concatenate([self.kept[order], self.tail])

    def pays(self):
        """Whether the next system of a 2D flow is worth dissecting; called once for each. Not after one has failed:
        the caller sets ``failed`` when a solution was not good enough."""
        self.solves += 1
        return not self.failed and len(self.nodes) >= (ALWAYS if self.solves == 1 else REPEATED)

    def factor(self, splu, matrix):
        """The factor of the CSC ``matrix``; RuntimeError when it is singular. ``splu``: SciPy's, as the calling module
        names it."""
        if self.order is None:
            self.order_from(matrix)
        lu = splu(matrix[self.order][:, self.order].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=self.pivot,
                  options={"SymmetricMode": True})
        return OrderedFactor(lu, self.order)

    def pivoted(self):
        """Says that a solve took partial pivoting instead, which is slower and needs more memory. Called once, after
        ``failed`` was set and the solution with pivoting was accepted."""
        warnings.warn("the fast factorization of the flow's linear system failed its residual check; partial pivoting "
                      "gave the result and is used for the rest of this solve. It is as accurate, but takes several times "
                      "longer and more memory on large meshes", RuntimeWarning, stacklevel=3)


def balanced(matrix, x, b, sizes):
    """Whether x solves ``matrix`` x = b to 1e-10 of the largest terms in each block of ``sizes`` consecutive rows."""
    if not np.all(np.isfinite(x)):
        return False
    residual, terms = np.abs(matrix @ x - b), abs(matrix) @ np.abs(x) + np.abs(b)
    ends = np.cumsum(sizes)
    return all(np.max(residual[end - size:end]) <= _TOLERANCE * max(np.max(terms[end - size:end]), _TINY)
               for size, end in zip(sizes, ends) if size)
