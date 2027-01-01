# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The scaled direct solve of the Stokes saddle-point system [[A, B^T, 0], [B, 0, c], [0, c^T, 0]] and its acceptance.

A grows with the viscosity and B with the mesh size, so without scaling the factorization loses mass conservation
when the viscosity over the size is large. The pressure and the continuity rows are multiplied by s, the mean
pressure row and its multiplier by g, which keeps the system symmetric; both are powers of two, so units that differ
by powers of two give the same bits. The mean-pressure condition of an enclosed flow is solved outside the factors
(``_EnclosedFactor``), here and nowhere else. Large systems are eliminated by nested dissection with diagonal pivots
(``Elimination``), and with partial pivoting when that solution is not accurate.

Package-private: the direct Stokes and Navier-Stokes solves and the two-phase flow share it.
"""
import logging

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from .core.dissection import OrderedFactor, layers_across, nested_dissection

# The largest entry of s B relative to the largest entry of A. It sets the pivots and with them the fill, not the
# accuracy: measured on closed and open cavities to 96 x 96 and boxes to 8^3, the fill is least and flat from 2^-2 to
# 2^-4 (at 2^-6 four times as much on 64 x 64).
_PRESSURE_SCALE = 2.0 ** -3
#: a solve is refused when its velocity is estimated to be further off than this, relative to the largest speed
_VELOCITY_ERROR = 1e-4
#: a flow without prescribed motion and below this many eps of the speed its loads round at is at rest
_REST = 100.0

_TOLERANCE = 1e-10
#: how many random roundings ``samples`` draws, and the seed of their signs: the same input gives the same answer
_SAMPLES, _SEED = 3, 20261223
_TINY = np.finfo(float).tiny
#: In 2D the order takes about as long as two factors save at 9,000 unknowns, and one saves it at 12,000 (measured on
#: regular and distorted meshes): a system is dissected from ALWAYS on, and from REPEATED on after a first solve.
REPEATED, ALWAYS = 7_000, 12_000
#: ... when the mesh has this many layers (``core.dissection.layers_across``) across its shorter side, about two for a cell.
#: On long thin meshes the previous order fills little: with 18 cells across and 39,000 unknowns the factor took as long in either
#: order, and making the new one as long as two factors; from 24 cells on the factor took about 0.6 of the time or less, and
#: from 44 on order and factor together about as long as the previous factor or less.
LAYERS_REPEATED, LAYERS_ALWAYS = 45.0, 90.0
#: The estimated error of the velocity, relative to the largest speed, from which a solution with diagonal pivots is
#: replaced by one with partial pivoting: in channels 1e7 times as long as their gap it is ten times further off.
_DISSECTED_ERROR = 1e-10
_LOG = logging.getLogger(__name__)


def unresolved(system, x, b, velocities, pressures):
    """The name of the equation that ``x`` does not solve to 1e-10, or None.

    The rows are ``velocities`` momentum rows, ``pressures`` continuity rows and at most one row for the mean
    pressure. Momentum and continuity have different units, so one common scale can hide either: with a large
    viscosity over length the momentum terms are large and a velocity that does not conserve mass passes. Each is
    therefore judged against its own terms. The velocity in the continuity scale is at least the momentum terms over
    the largest entry of their row of A, the size at which a velocity rounds, so a fluid at rest under a load passes.
    In a very thin domain that term is large and the test is weak; ``Factored.solve`` also estimates the velocity's error.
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


def refusal(part, solver="Stokes"):
    """The error message for ``part`` of ``unresolved``; ``solver`` names the flow that is refused."""
    message = f"{solver} solve failed the normalized residual tolerance"
    if part == "system":
        return message + " (singular or ill-conditioned)"
    if part == "velocity":
        return (f"{solver} solve refused: rounding leaves the velocity uncertain by more than 1e-4 of the largest speed. The "
                "system is too ill-conditioned for the direct solve, as with a channel much thinner than the rest of the "
                "domain or viscosities more than about 1e13 apart: refine or thicken the thin part, treat it with a "
                "lubrication model, or bring the viscosities closer. A weight that hardly moves the fluid can do it too: leave a "
                "uniform one out of the body force and add its hydrostatic pressure afterwards")
    return (message + f" of the {part} equation: the system is too ill-conditioned for the direct solve, for example "
            "with elements of extreme shape or viscosities of extreme contrast")


def _power(x):
    """The power of two nearest to x (1 where x is not a positive finite number)."""
    return 2.0 ** np.round(np.log2(x)) if 0 < x < np.inf else 1.0


def _largest(matrix):
    return float(np.max(np.abs(matrix.data))) if matrix.nnz else 0.0


def thinness(B, components):
    """The aspect ratio (>= 1) of the domain as B sees it: the root of the ratio of the extreme eigenvalues of
    sum_i int psi_i grad N_j (...)^T over the entries, with ``components`` the column index of each velocity
    component. It does not depend on the axes."""
    parts = [B[:, columns] for columns in components]
    gram = np.array([[float(p.multiply(q).sum()) for q in parts] for p in parts])
    low, high = np.linalg.eigvalsh(gram)[[0, -1]]
    return float(np.sqrt(high / max(low, np.finfo(float).eps ** 2 * high))) if high > 0 else 1.0


class _EnclosedFactor:
    """The LU of an enclosed flow's system [[K, c], [c^T, 0]], c the zero-mean pressure condition.

    c couples every pressure, and that dense row and column makes the LU of the whole system several times larger
    than that of K. With the velocity held on the whole boundary the constant pressure spans the null space of K and
    of K^T (the sum of the continuity rows is the net flux of a velocity that vanishes there), so the condition is
    solved exactly instead: the sum of the pressure rows gives the multiplier, K without its first pressure row and
    column gives the fields with that pressure zero, and a constant shift gives the mean.

    factor: matrix -> an object with ``solve``, for that K."""

    def __init__(self, system, first_pressure, mean, factor):
        n = system.shape[0] - 1
        self.first, self.mean, self.total = first_pressure, mean, float(np.sum(mean))
        self.kept = np.delete(np.arange(n), first_pressure)
        self.lu = factor(system[:, self.kept][self.kept])

    def solve(self, b):
        """For one right-hand side, or for the columns of several."""
        if b.ndim == 2:
            x = np.zeros(b.shape)
            x[-1] = np.sum(b[self.first:-1], axis=0) / self.total
            rhs = b[:-1].copy()
            rhs[self.first:] -= self.mean[:, None] * x[-1]
            x[self.kept] = self.lu.solve(rhs[self.kept])
            pressure = x[self.first:-1]
            pressure += (b[-1] - self.mean @ pressure) / self.total
            return x
        x = np.zeros(len(b))
        x[-1] = np.sum(b[self.first:-1]) / self.total
        rhs = b[:-1].copy()
        rhs[self.first:] -= x[-1] * self.mean
        x[self.kept] = self.lu.solve(rhs[self.kept])
        pressure = x[self.first:-1]
        pressure += (b[-1] - self.mean @ pressure) / self.total
        return x


class Elimination:
    """The factors of a flow's systems, which share a pattern, by nested dissection with diagonal pivots.

    Within every part of the dissection the pressures are eliminated last, so a pressure's zero diagonal has been
    filled by the velocities around it when its turn comes, and SuperLU needs no row exchanges, which would fill the
    factor. The matrix need not be symmetric; its pattern is. Nothing bounds the pivots from below, so the caller checks
    the solution, not the factor, and factors with partial pivoting when it is not good enough.

    places: (N, 2 or 3) positions of the unknowns; nodes: (N,) equal integers for the unknowns of one node; pressure:
    (N,) booleans. The order is made from the first matrix. pivot: how small a diagonal entry may be beside the largest
    of its column before SuperLU exchanges rows. kept, tail: when the matrix has other unknowns too, the (N,) indices of
    these in it and the indices of the others, which are eliminated last in the order given. least: the sizes from which
    a second and a first system are dissected, None for those of a 2D flow."""

    def __init__(self, places, nodes, pressure, *, pivot=0.0, kept=None, tail=(), least=None):
        self.places = np.column_stack([places, np.zeros((len(places), 3 - places.shape[1]))])
        self.pivot, self.kept, self.tail = pivot, kept, np.asarray(tail, dtype=int)
        self.nodes, self.pressure, self.order, self.solves, self.failed = nodes, pressure, None, 0, False
        self.least, self.layers = least, None

    def order_from(self, matrix):
        """Makes the order from the pattern of ``matrix``, or of one that couples the same unknowns symmetrically."""
        if self.kept is None:
            self.order = nested_dissection(matrix, self.places, self.nodes, last=self.pressure)
        else:
            order = nested_dissection(matrix[self.kept][:, self.kept], self.places, self.nodes, last=self.pressure)
            self.order = np.concatenate([self.kept[order], self.tail])

    def pays(self, matrix):
        """Whether the next system is worth dissecting; called once for each. Not after one has failed: the caller sets
        ``failed`` when a solution was not good enough. matrix: the system, or the block of its first unknowns."""
        self.solves += 1
        first = self.solves == 1
        least = ((REPEATED, ALWAYS) if self.least is None else self.least)[first]
        if self.failed or len(self.nodes) < least:
            return False
        if not least:
            return True
        if self.layers is None:
            unknowns = np.arange(min(len(self.places), matrix.shape[0])) if self.kept is None else self.kept
            self.layers = layers_across(matrix[unknowns][:, unknowns].tocsc(), self.places[:len(unknowns)])[1]
        return self.layers >= (LAYERS_ALWAYS if first else LAYERS_REPEATED)

    def factor(self, splu, matrix):
        """The factor of the CSC ``matrix``; RuntimeError when it is singular. ``splu``: SciPy's, as the calling module
        names it."""
        if self.order is None:
            self.order_from(matrix)
        lu = splu(matrix[self.order][:, self.order].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=self.pivot,
                  options={"SymmetricMode": True})
        return OrderedFactor(lu, self.order)

    def pivoted(self):
        """Records that partial pivoting gave a solution that the diagonal pivots had not. Called once, after ``failed`` was set and
        that solution was accepted. No warning: the answer is as good, and only the time and the memory are more."""
        _LOG.info("the flow's systems are factored with partial pivoting: diagonal pivots left too large a residual or "
                  "estimated error in %d unknowns", len(self.nodes))


def balanced(matrix, x, b, sizes):
    """Whether x solves ``matrix`` x = b to 1e-10 of the largest terms in each block of ``sizes`` consecutive rows."""
    if not np.all(np.isfinite(x)):
        return False
    residual, terms = np.abs(matrix @ x - b), abs(matrix) @ np.abs(x) + np.abs(b)
    ends = np.cumsum(sizes)
    return all(np.max(residual[end - size:end]) <= _TOLERANCE * max(np.max(terms[end - size:end]), _TINY)
               for size, end in zip(sizes, ends) if size)


def elimination_3d(nodes, free, pressures, enclosed):
    """The Elimination of a flow on the P2 ``nodes`` (n, 3), the pressure nodes first: ``free`` are the free velocities
    3 * node + component, ``pressures`` the number of pressures, the first of which an enclosed flow drops. It pays at
    every size."""
    owner = np.concatenate([free // 3, np.arange(1 if enclosed else 0, pressures)])
    return Elimination(nodes[owner], owner, np.arange(len(owner)) >= len(free), least=(0, 0))


class Factored:
    """The factors of the scaled system; ``mean`` None leaves the last row and column out.

    ``aspect`` is the ``thinness`` of the domain: along a thin gap the entries of B in the long direction are that
    much smaller, and s grows with it so that they are not lost. Raises ValueError for a singular system.
    ``solver`` names the flow in a refusal. ``elimination``: the ``Elimination`` of the flow's systems, or None for
    partial pivoting in the column ordering ``ordering``."""

    def __init__(self, A, B, mean=None, aspect=1.0, ordering=None, solver="Stokes", elimination=None):
        self.solver, self.ordering, self.elimination = solver, ordering, elimination
        A, B = A.tocsr(), B.tocsr()
        largest = _largest(A)
        self.s = s = _PRESSURE_SCALE * _power(largest * aspect / (_largest(B) or np.inf))
        self.g = g = 1.0 if mean is None else _power(largest / (s * float(np.max(np.abs(mean))) or np.inf))
        blocks = [[A, s * B.T], [s * B, None]]
        if mean is not None:
            condition = s * g * mean
            row = sp.csr_matrix(condition[None, :])
            blocks = [[A, blocks[0][1], None], [blocks[1][0], None, row.T], [None, row, None]]
        self.shape, self.gauge = B.shape, mean is not None
        self.correction = self.solution = None  # of the last accepted solution, see error() and samples()
        self.at_rest = False                    # whether that solution was accepted as a fluid at rest
        self.system = sp.bmat(blocks, format="csc")
        self.condition = None if mean is None else condition
        self.dissected = self.tried = elimination is not None and elimination.pays(A)
        if self.dissected:
            try:
                self.lu = self._factor(lambda matrix: elimination.factor(splu, matrix))
            except RuntimeError:                                       # a zero pivot, not always a singular system
                self._pivot()
        else:
            self._pivot()

    def _factor(self, factor):
        if self.gauge:
            return _EnclosedFactor(self.system, self.shape[1], self.condition, factor)
        return factor(self.system)

    def _pivot(self):
        """Factors with partial pivoting, instead of the dissected factors when there are any."""
        if self.dissected:
            self.elimination.failed = True
        self.lu, self.dissected = None, False                          # frees the other factors first
        try:
            self.lu = self._factor(lambda matrix: splu(matrix, permc_spec=self.ordering))
        except RuntimeError as error:
            raise ValueError(refusal("system", self.solver)) from error

    def solve(self, momentum, continuity, refinement_steps=2, accept=True, held=None, speed=0.0):
        """The solution (velocity, pressure, multiplier of the mean pressure).

        Unless ``accept`` is False, raises ValueError when the answer does not satisfy the system (``unresolved``) or
        when its velocity is uncertain (``_uncertain``); ``held`` are the prescribed velocities and ``speed`` the largest
        of the state a time step starts from."""
        b = np.concatenate([momentum, self.s * continuity, np.zeros(1 if self.gauge else 0)])
        pressures, velocities = self.shape
        with np.errstate(all="ignore" if self.dissected else None):             # a wrong factor may overflow
            x, part = self._refined(b, refinement_steps, accept, held, speed)
        if self.dissected and (part is not None or not self.accurate):
            self._pivot()
            x, part = self._refined(b, refinement_steps, accept, held, speed)
        if part is not None:
            raise ValueError(refusal(part, self.solver))
        if self.tried and not self.dissected:
            self.tried = False
            self.elimination.pivoted()
        end = velocities + pressures
        return x[:velocities], self.s * x[velocities:end], self.g * float(x[-1]) if self.gauge else 0.0

    def _refined(self, b, refinement_steps, accept, held, speed):
        """(x, the part of the equations it does not solve or None)."""
        x = self.lu.solve(b)
        for _ in range(refinement_steps):           # removes the round-off the fill-reducing ordering spreads
            x += self.lu.solve(b - self.system @ x)
        self.accurate = True
        if not accept:
            return x, None
        pressures, velocities = self.shape
        part = unresolved(self.system, x, b, velocities, pressures)
        if part is None and self._uncertain(x, b, held, speed):
            part = "velocity"
        return x, part

    def error(self, defect=None):
        """The estimated errors (velocity, pressure), computed minus exact, or None when there is no estimate.

        ``defect`` None: of the solution ``solve`` accepted last, at no cost. Otherwise ``defect`` is (momentum,
        continuity, mean pressure), what the terms at some (velocity, pressure) exceed the right-hand side by; of a
        nonlinear flow these factors are of its last linearization, and the estimate includes what the iteration
        left."""
        if defect is None:
            if self.correction is None:
                return None
            y = -self.correction
        else:
            momentum, continuity, mean = defect
            y = self.lu.solve(np.concatenate([momentum, self.s * continuity, [self.g * mean] if self.gauge else []]))
        return self._parts(y)

    def _parts(self, y):
        velocities = self.shape[1]
        return y[:velocities], self.s * y[velocities:velocities + self.shape[0]]

    def samples(self, terms=None):
        """What roundings of the equations of the usual size do to the solution: [(velocity, pressure)] for ``_SAMPLES``
        right-hand sides, each row's sum of absolute terms times 2^-52 with a random sign. One residual can be small by
        chance in the very direction the system is sensitive to; these draw it again. ``terms`` are those sums (momentum,
        continuity) at a nonlinear state, None those of the solution ``solve`` accepted last."""
        if terms is None:
            if self.solution is None:
                return []
            x, b = self.solution
            size = abs(self.system) @ np.abs(x) + np.abs(b)
            if self.gauge:
                size[-1] = 0.0
        else:
            size = np.concatenate([terms[0], self.s * terms[1], [0.0] if self.gauge else []])
        signs = 2.0*np.random.default_rng(_SEED).integers(0, 2, size=(len(size), _SAMPLES)) - 1.0
        y = self.lu.solve(np.finfo(float).eps * size[:, None] * signs)
        return [self._parts(column) for column in y.T]

    def _uncertain(self, x, b, held, earlier=0.0):
        """Whether the velocity of ``x`` may be off by more than ``_VELOCITY_ERROR`` of the largest speed, now or in the
        state ``earlier`` that a time step starts from: a flow that turns back is nearly still for a moment.

        Small residuals do not show it when the system is ill-conditioned. The correction that one more refinement
        step would make does: measured on thin channels joined to a bulk and on viscosity contrasts to 1e18, it is
        within a factor of about 3 of the error, from 1e-15 to 1. It is not added to the answer. A flow without
        prescribed motion whose speed is at the rounding of its loads is at rest, and passes."""
        n = self.shape[1]
        if not n:
            return False
        self.correction, self.solution = self.lu.solve(b - self.system @ x), (x, b)
        error = float(np.max(np.abs(self.correction[:n])))
        moving = 0.0 if held is None or not len(held) else float(np.max(np.abs(held)))
        speed = max(float(np.max(np.abs(x[:n]))), moving)
        self.accurate = error <= _DISSECTED_ERROR * max(speed, earlier)
        if error <= _VELOCITY_ERROR * max(speed, earlier):
            return False
        if moving:
            return True
        rows = abs(self.system[:n].tocsr())
        largest = rows[:, :n].max(axis=1).toarray().ravel()
        terms = rows @ np.abs(x) + np.abs(b[:n])
        rounding = np.divide(terms, largest, out=np.zeros(n), where=largest > 0)
        self.accurate = self.at_rest = resting(speed, rounding)
        return not self.at_rest


def resting(speed, rounding):
    """Whether a flow without prescribed motion whose largest speed is ``speed`` is at rest: within ``_REST`` roundings
    of its rows' terms over their largest velocity coefficient (``rounding``, per row)."""
    return speed <= _REST * np.finfo(float).eps * float(np.max(rounding, initial=0.0))


def solve(A, B, mean, momentum, continuity, aspect=1.0, ordering=None, refinement_steps=2, held=None, keep=None,
          solver="Stokes", speed=0.0, elimination=None):
    """``Factored(A, B, mean, aspect, ordering, solver, elimination).solve(momentum, continuity, held=held, speed=speed)``;
    the factors are appended to the list ``keep``, if given."""
    factors = Factored(A, B, mean, aspect, ordering, solver, elimination)
    solution = factors.solve(momentum, continuity, refinement_steps, held=held, speed=speed)
    if keep is not None:
        keep.append(factors)
    return solution


def refuse_free_motion(points, component, axisymmetric=False):
    """ValueError when the held velocity components leave the fluid a rigid motion: a uniform velocity or a rotation has
    no viscous stress, so any amount of it can be added to a steady flow and the solve would return an arbitrary one.

    points: (K, 2 or 3) m, the places of the held components; component: (K,) integers, their direction. axisymmetric:
    (r, z) coordinates, where only the motion along the axis has no stress. A steady flow with inertia is no exception:
    a uniform velocity satisfies its equations too."""
    dimensions = points.shape[1]
    if axisymmetric:
        rows, translations = (component == 1).astype(float)[:, None], [1]
    else:
        translations = list(range(dimensions))
        centred = points - points.mean(axis=0) if len(points) else points
        centred = centred / max(float(np.max(np.abs(centred), initial=0.0)), _TINY)
        rows = [component == axis for axis in translations]
        for a, b in ((0, 1), (1, 2), (2, 0))[:1 if dimensions == 2 else 3]:          # the rotation that turns a to b
            rows.append(np.where(component == b, centred[:, a], 0.0) - np.where(component == a, centred[:, b], 0.0))
        rows = np.stack(rows, axis=1).astype(float)
    motions = rows.shape[1]
    values = np.linalg.svd(rows, compute_uv=False) if len(rows) else np.zeros(0)
    left = motions - int(np.sum(values > 1e-9 * np.max(values, initial=_TINY)))
    if not left:
        return
    names = "rz" if axisymmetric else "xyz"
    along = [names[axis] for axis in translations if not np.any(component == axis)]
    turns = left - len(along)
    free = ([f"a uniform velocity along {', '.join(along)}"] if along else []) + (["a rotation"] if turns else [])
    raise ValueError(f"the velocity conditions leave the fluid {' and '.join(free)}: a steady flow is then not unique, since "
                     "such a motion has no viscous stress. Hold these components somewhere with prescribed_velocity (a "
                     "wall, an inflow or a symmetry plane); a traction does not hold a velocity")
