# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The dimension-free part of density-based minimum compliance, shared by the 2D and 3D modules.

``Problem`` holds element matrices at unit Young's modulus, their DOFs, the load, the supports and the
density filter, and gives the compliance, its filtered sensitivity and the optimality-criteria update;
``iterate`` runs the update loop. Internal to galerkin.topology_optimization and
galerkin.topology_optimization3d.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from ._elimination import REPEATED_COUPLINGS, of_components
from .core.checks import finite_scalar
from ._wording import told_apart

#: relative residual of the reduced system above which a solve is refused
RESIDUAL_LIMIT = 1e-9
#: From this many free unknowns the design loops keep the last factor and solve with it by conjugate gradients
#: (``Problem.state``); on smaller problems a new factor costs about as much.
KEPT_FROM = 5000
#: The energy-norm error, relative to the solution's energy, at which such a solve stops, and the iterations it may
#: take before the stiffness is factored anew.
KEPT_TOLERANCE, KEPT_ITERATIONS = 1e-12, 18


def fraction(value, name, *, low, high, low_open, high_open):
    v = finite_scalar(value, name)
    if (v < low or (low_open and v == low)) or (v > high or (high_open and v == high)):
        left, right = "(" if low_open else "[", ")" if high_open else "]"
        raise ValueError(f"{name} must lie in {left}{low}, {high}{right}")
    return v


def check_step(move, tolerance):
    """Refuse a move limit no update can exceed the tolerance with: the first update would stop as converged."""
    if move <= tolerance:
        told = told_apart(move, tolerance)
        raise ValueError(f"move_limit {told[0]} must be above relative_tolerance {told[1]}: no update can change a "
                         "density by more than move_limit, so the run would stop as converged after one update, whatever "
                         f"the design. Raise move_limit (default 0.2) or give a relative_tolerance below {told[0]}")


def density_filter(centroids, areas, radius):
    """Sparse (T, T) filter H with rho = H x (rows sum to one), deterministic in its entries' order."""
    tree = cKDTree(centroids)
    neighbours = tree.query_ball_point(centroids, radius, return_sorted=True)
    rows, cols = [], []
    for i, js in enumerate(neighbours):
        rows.append(np.full(len(js), i))
        cols.append(np.asarray(js, dtype=int))
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    weights = radius - np.linalg.norm(centroids[rows] - centroids[cols], axis=1)
    keep = weights > 0
    rows, cols, weights = rows[keep], cols[keep], weights[keep]*areas[cols[keep]]
    sums = np.bincount(rows, weights=weights, minlength=len(areas))
    return sp.csr_array((weights/sums[rows], (rows, cols)), shape=(len(areas),)*2)


def _solved_with(factor, matrix, rhs, start):
    """x with matrix x = rhs by conjugate gradients from ``start``, preconditioned by the ``factor`` of a nearby
    matrix, or None when it does not reach KEPT_TOLERANCE in KEPT_ITERATIONS, will not at the rate it has, or meets a
    number that is not finite.

    With the factor's matrix near ``matrix``, r . z is about the squared energy norm of the error and x . rhs about
    that of the solution, so the stop bounds the error itself, whatever the moduli's contrast."""
    x = start.copy()
    r = rhs - matrix @ x
    z = factor.solve(r)
    p, rz = z, float(r @ z)
    first = rz
    for done in range(1, KEPT_ITERATIONS + 1):
        Ap = matrix @ p
        curvature = float(p @ Ap)
        if not (rz > 0.0 and curvature > 0.0 and np.isfinite(rz) and np.isfinite(curvature)):
            return None
        x += rz/curvature*p
        r -= rz/curvature*Ap
        z = factor.solve(r)
        new = float(r @ z)
        energy = abs(float(x @ rhs))
        if abs(new) <= KEPT_TOLERANCE**2*energy:
            return x if np.linalg.norm(rhs - matrix @ x) <= RESIDUAL_LIMIT*np.linalg.norm(rhs) else None
        p = z + new/rz*p
        rz = new
        # after a few iterations the rate so far says whether the others will do
        if done >= 4 and 0.0 < rz and rz*(rz/first)**(KEPT_ITERATIONS/done - 1) > 1e2*KEPT_TOLERANCE**2*energy:
            return None
    return None


class Problem:
    """The fixed part of a minimum-compliance problem: element matrices, load, constraints, filter. nodes: those of a 3D
    mesh, whose systems are then factored by ``_elimination``."""

    def __init__(self, element_matrices, dofs, load, fixed, centroids, areas, radius, base_modulus, ratio, exponent,
                 what, nodes=None):
        self.k1, self.dofs, self.load = element_matrices, dofs, load
        self.n = len(load)
        self.free = np.setdiff1d(np.arange(self.n), fixed)
        self.dissected = None if nodes is None else of_components(nodes, self.free, REPEATED_COUPLINGS, definite=True)
        m = dofs.shape[1]
        self._rows = np.repeat(dofs, m, axis=1).ravel()
        self._cols = np.tile(dofs, (1, m)).ravel()
        self.areas = areas
        self.filter = density_filter(centroids, areas, radius)
        self.base, self.minimum, self.exponent = base_modulus, ratio*base_modulus, exponent
        self.what = what
        self.volume_gradient = self.filter.T @ (areas/areas.sum())

    def modulus(self, rho):
        return self.minimum + rho**self.exponent*(self.base - self.minimum)

    def modulus_derivative(self, rho):
        return self.exponent*rho**(self.exponent - 1)*(self.base - self.minimum)

    def volume(self, rho):
        return float(self.areas @ rho/self.areas.sum())

    def state(self, rho, kept=None):
        """Solution (n,) of K(rho) u = F with the fixed DOFs at zero.

        kept: None, or a dict that a loop passes to every solve and that carries the last factor and solution. From
        one update to the next the moduli change little, so on ``KEPT_FROM`` unknowns or more that factor
        preconditions a conjugate-gradient solve from the last solution; when it does not converge in a few
        iterations the stiffness is factored as without ``kept``."""
        data = (self.modulus(rho)[:, None, None]*self.k1).ravel()
        stiffness = sp.csc_matrix((data, (self._rows, self._cols)), shape=(self.n, self.n))
        reduced = stiffness[self.free][:, self.free].tocsc()
        rhs = self.load[self.free]
        if kept and len(rhs) >= KEPT_FROM:
            solution = _solved_with(kept["factor"], reduced, rhs, kept["solution"])
            if solution is not None:
                kept["solution"] = solution
                u = np.zeros(self.n)
                u[self.free] = solution
                return u
        try:
            # the reduced stiffness is symmetric positive definite: a minimum-degree ordering of A^T + A with
            # diagonal pivots fills about 40% less than the default COLAMD on 3D meshes (3x faster to factor), and
            # dense fronts, made once for the pattern (``_elimination``), take a fraction of that
            factor = None if self.dissected is None else self.dissected(splu, reduced)
            if factor is None:
                factor = splu(reduced, permc_spec="MMD_AT_PLUS_A", options={"SymmetricMode": True})
            solution = factor.solve(rhs)
        except RuntimeError as exc:
            raise ValueError(f"singular constrained {self.what} system") from exc
        scale = max(float(np.linalg.norm(rhs)), np.finfo(float).tiny)
        if not np.all(np.isfinite(solution)) or np.linalg.norm(reduced @ solution - rhs) > RESIDUAL_LIMIT*scale:
            raise ValueError(f"singular or ill-conditioned constrained {self.what} system")
        if kept is not None:
            kept.update(factor=factor, solution=solution)
        u = np.zeros(self.n)
        u[self.free] = solution
        return u

    def evaluate(self, x, kept=None):
        """(C, dC/dx, rho, u) for design x; ``kept`` as in ``state``."""
        rho = self.filter @ x
        u = self.state(rho) if kept is None else self.state(rho, kept)
        compliance = float(self.load @ u)
        ue = u[self.dofs]
        energy = np.einsum("ti,tij,tj->t", ue, self.k1, ue)
        return compliance, self.filter.T @ (-self.modulus_derivative(rho)*energy), rho, u

    def oc_update(self, x, gradient, target, move):
        """The optimality-criteria design whose filtered volume equals ``target`` (bisection on log lambda)."""
        numerator = np.maximum(-gradient, 0.0)
        low, high = np.maximum(x - move, 0.0), np.minimum(x + move, 1.0)
        ratio = numerator/self.volume_gradient

        def trial(log_lam):
            return np.clip(x*np.sqrt(ratio*np.exp(-log_lam)), low, high)

        def excess(log_lam):
            # the filtered volume fraction is linear in x: volume(H x) = (H^T w) . x = volume_gradient . x
            return float(self.volume_gradient @ trial(log_lam)) - target

        positive = ratio[ratio > 0]
        centre = float(np.log(np.median(positive))) if len(positive) else 0.0
        a, b = centre - 1.0, centre + 1.0
        for _ in range(200):           # excess decreases with lambda; widen until it changes sign
            if excess(a) >= 0:
                break
            a -= 2.0*(b - a)
        for _ in range(200):
            if excess(b) <= 0:
                break
            b += 2.0*(b - a)
        for _ in range(200):
            mid = 0.5*(a + b)
            if mid in (a, b):
                break
            if excess(mid) > 0:
                a = mid
            else:
                b = mid
        candidates = [trial(a), trial(b)]
        errors = [abs(self.volume(self.filter @ c) - target) for c in candidates]
        return candidates[int(np.argmin(errors))]


def iterate(problem, fraction, move, tolerance, limit):
    """The optimality-criteria loop from x = fraction: (x, rho, u, compliance history, volume history,
    design changes, stop reason)."""
    x = np.full(len(problem.areas), fraction)
    compliance, gradient, rho, u = problem.evaluate(x)
    history, volumes, updates = [compliance], [problem.volume(rho)], []
    reason = "iteration_limit"
    for _ in range(limit):
        new = problem.oc_update(x, gradient, fraction, move)
        change = float(np.max(np.abs(new - x)))
        x = new
        compliance, gradient, rho, u = problem.evaluate(x)
        history.append(compliance)
        volumes.append(problem.volume(rho))
        updates.append(change)
        if change <= tolerance:
            reason = "converged"
            break
    return x, rho, u, np.asarray(history), np.asarray(volumes), np.asarray(updates), reason


#: a design variable within this of a bound counts as at that bound in the optimality residual
BOUND_TOLERANCE = 1e-9
#: the MMA initial asymptote distance (the share of the [0, 1] design range)
MMA_INITIAL_ASYMPTOTE = 0.2


def optimality_residual(problem, x, gradient):
    """Relative first-order (KKT) residual of min C subject to the volume equality and 0 <= x <= 1.

    The volume multiplier is the least-squares one over the variables strictly between the bounds; the
    residual of a free variable is |dC/dx + lambda dV/dx|, of one at a bound its sign-violating part.
    Returns the largest residual over max |dC/dx|.
    """
    v = problem.volume_gradient
    free = (x > BOUND_TOLERANCE) & (x < 1 - BOUND_TOLERANCE)
    multiplier = -float(np.dot(gradient[free], v[free])/np.dot(v[free], v[free])) if free.any() else 0.0
    r = gradient + multiplier*v
    residual = np.where(free, np.abs(r), np.where(x <= BOUND_TOLERANCE, np.maximum(-r, 0.0), np.maximum(r, 0.0)))
    return float(residual.max()/max(float(np.abs(gradient).max()), np.finfo(float).tiny))


def iterate_methods(problem, fraction, move, tolerance, limit, *, method="oc", optimality_tolerance=None):
    """``iterate`` with a choice of update ("oc" or "mma"), the optimality residual history and an optional
    stop on it: (x, rho, u, compliance history, volume history, design changes, residual history, reason).

    With method "oc" the designs are those of ``iterate``, operation for operation below ``KEPT_FROM`` unknowns and
    to the tolerance of the kept factor's solves above.
    """
    from . import _mma

    kept = {}
    x = np.full(len(problem.areas), fraction)
    compliance, gradient, rho, u = problem.evaluate(x, kept)
    history, volumes, updates = [compliance], [problem.volume(rho)], []
    residuals = [optimality_residual(problem, x, gradient)]
    asymptotes = _mma.Asymptotes(np.zeros_like(x), np.ones_like(x), initial=MMA_INITIAL_ASYMPTOTE)
    reason = "iteration_limit"
    # MMA's regularization is an absolute number added to the objective gradient (Svanberg assumes a scaled
    # objective), so the gradient goes in over its largest entry at the first design: no unit is left
    largest = float(np.abs(gradient).max())
    unit = 1.0/largest if largest > 0 else 1.0
    for _ in range(limit):
        if method == "oc":
            new = problem.oc_update(x, gradient, fraction, move)
        else:
            new = _mma.step_linear(x, unit*gradient, problem.volume_gradient, fraction, asymptotes, move)
        change = float(np.max(np.abs(new - x)))
        x = new
        compliance, gradient, rho, u = problem.evaluate(x, kept)
        history.append(compliance)
        volumes.append(problem.volume(rho))
        updates.append(change)
        residuals.append(optimality_residual(problem, x, gradient))
        if change <= tolerance:
            reason = "converged"
            break
        if optimality_tolerance is not None and residuals[-1] <= optimality_tolerance:
            reason = "optimal"
            break
    return (x, rho, u, np.asarray(history), np.asarray(volumes), np.asarray(updates), np.asarray(residuals),
            reason)
