# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Density-based topology optimization on P1 triangles: minimum compliance, in SI units.

One design variable x_e in [0, 1] per triangle. The physical density is the density-filtered
design, rho_i = sum_j w_ij A_j x_j / sum_j w_ij A_j with cone weights w_ij = max(0, r - |c_i - c_j|)
(c the centroids, A the areas, r = ``filter_radius`` in metres, so the length scale is fixed in
physical units, not in elements). Young's modulus follows the modified SIMP law
E(rho) = E_min + rho^p (E_0 - E_min), E_min = ``minimum_stiffness_ratio`` * E_0, p =
``penalization_exponent``. The state is galerkin's P1 plane elasticity (the strain matrices,
constitutive law, body and traction loads of ``galerkin.elasticity.solve_elasticity``) with zero
prescribed displacements, and the objective is the compliance C = F . u (J per metre of depth).
Its derivative is self-adjoint: dC/drho_e = -E'(rho_e) u_e^T k_e u_e with k_e the unit-modulus element
matrix, chained through the filter.

``optimize_compliance`` minimises C subject to the area-weighted mean of rho equal to
``volume_fraction`` with the optimality-criteria update (damping 1/2, ``move_limit``), starting
from the uniform design, until the largest design change is at most ``relative_tolerance`` or
``iteration_limit`` updates were made. ``evaluate_compliance`` gives C and dC/dx for one design,
for use with another optimizer. NumPy values only. See docs/packages/galerkin/topology_optimization.md.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from .core.boundary import traction_load
from .core.checks import finite_scalar, one_of, real_array, refuse_live
from .core.constraints import vector_dirichlet
from .core.triangles import triangle_geometry, vector_strain
from ._mechanics_kernels import PLANES, body_load as _body_load, constitutive as _constitutive
from ._p2_boundary import expand_tags
from ._public import ResultSurface, refuse_tagged_text, refuse_text

__all__ = ["STOP_REASONS", "ComplianceEvaluation", "TopologyOptimizationResult", "evaluate_compliance",
           "optimize_compliance"]

#: why ``optimize_compliance`` stopped
STOP_REASONS = ("converged", "iteration_limit")
#: relative residual of the reduced system above which a solve is refused
_RESIDUAL_LIMIT = 1e-9
#: damping exponent of the optimality-criteria update
_DAMPING = 0.5


@dataclass(frozen=True)
class ComplianceEvaluation(ResultSurface):
    """Compliance of one design and its derivative (``evaluate_compliance``).

    compliance_per_depth: C = F . u in J/m (per metre of out-of-plane depth).
    compliance_sensitivity_per_depth (T,): dC/dx_e with respect to each triangle's design
    variable, through the filter, in J/m. filtered_density (T,): the physical density rho.
    volume_fraction: the area-weighted mean of rho. displacement (N, 2) in m.
    """
    UNITS = MappingProxyType({"compliance_per_depth": "J/m", "compliance_sensitivity_per_depth": "J/m",
                              "filtered_density": "1", "volume_fraction": "1", "displacement": "m"})
    BASIS = "planar"

    compliance_per_depth: float
    compliance_sensitivity_per_depth: np.ndarray
    filtered_density: np.ndarray
    volume_fraction: float
    displacement: np.ndarray


@dataclass(frozen=True)
class TopologyOptimizationResult(ResultSurface):
    """The optimized design of ``optimize_compliance`` and its history.

    design_density (T,): the final design variables x. filtered_density (T,): the final physical
    density rho. displacement (N, 2) in m for the final design. compliance_per_depth (n+1,) in J/m
    and volume_fraction (n+1,): the start (uniform design) and every update. relative_update (n,):
    the largest design change of each update. iteration_count: n. reason: one of STOP_REASONS.
    """
    UNITS = MappingProxyType({"design_density": "1", "filtered_density": "1", "displacement": "m",
                              "compliance_per_depth": "J/m", "volume_fraction": "1", "relative_update": "1",
                              "iteration_count": "1"})
    BASIS = "planar"

    design_density: np.ndarray
    filtered_density: np.ndarray
    displacement: np.ndarray
    compliance_per_depth: np.ndarray
    volume_fraction: np.ndarray
    relative_update: np.ndarray
    iteration_count: int
    reason: str


def _fraction(value, name, *, low, high, low_open, high_open):
    v = finite_scalar(value, name)
    if (v < low or (low_open and v == low)) or (v > high or (high_open and v == high)):
        left, right = "(" if low_open else "[", ")" if high_open else "]"
        raise ValueError(f"{name} must lie in {left}{low}, {high}{right}")
    return v


def _density_filter(centroids, areas, radius):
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


class _Problem:
    """The fixed part of a minimum-compliance problem: element matrices, load, constraints, filter."""

    def __init__(self, element_matrices, dofs, load, fixed, centroids, areas, radius, base_modulus, ratio, exponent,
                 what):
        self.k1, self.dofs, self.load = element_matrices, dofs, load
        self.n = len(load)
        self.free = np.setdiff1d(np.arange(self.n), fixed)
        m = dofs.shape[1]
        self._rows = np.repeat(dofs, m, axis=1).ravel()
        self._cols = np.tile(dofs, (1, m)).ravel()
        self.areas = areas
        self.filter = _density_filter(centroids, areas, radius)
        self.base, self.minimum, self.exponent = base_modulus, ratio*base_modulus, exponent
        self.what = what
        self.volume_gradient = self.filter.T @ (areas/areas.sum())

    def modulus(self, rho):
        return self.minimum + rho**self.exponent*(self.base - self.minimum)

    def modulus_derivative(self, rho):
        return self.exponent*rho**(self.exponent - 1)*(self.base - self.minimum)

    def volume(self, rho):
        return float(self.areas @ rho/self.areas.sum())

    def state(self, rho):
        """Solution (n,) of K(rho) u = F with the fixed DOFs at zero."""
        data = (self.modulus(rho)[:, None, None]*self.k1).ravel()
        stiffness = sp.csc_matrix((data, (self._rows, self._cols)), shape=(self.n, self.n))
        reduced = stiffness[self.free][:, self.free].tocsc()
        rhs = self.load[self.free]
        try:
            solution = splu(reduced).solve(rhs)
        except RuntimeError as exc:
            raise ValueError(f"singular constrained {self.what} system") from exc
        scale = max(float(np.linalg.norm(rhs)), np.finfo(float).tiny)
        if not np.all(np.isfinite(solution)) or np.linalg.norm(reduced @ solution - rhs) > _RESIDUAL_LIMIT*scale:
            raise ValueError(f"singular or ill-conditioned constrained {self.what} system")
        u = np.zeros(self.n)
        u[self.free] = solution
        return u

    def evaluate(self, x):
        """(C, dC/dx, rho, u) for design x."""
        rho = self.filter @ x
        u = self.state(rho)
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
            return self.volume(self.filter @ trial(log_lam)) - target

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


def _elastic_problem(mesh, youngs_modulus, poisson_ratio, plane, prescribed_displacement, body_force_density,
                     traction, filter_radius, penalization_exponent, minimum_stiffness_ratio):
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement),
                        ("body_force_density", body_force_density), ("filter_radius", filter_radius),
                        ("penalization_exponent", penalization_exponent),
                        ("minimum_stiffness_ratio", minimum_stiffness_ratio)):
        refuse_text(name, value)
        refuse_live(value, name)
    refuse_tagged_text("traction", traction)
    refuse_live(traction, "traction")
    one_of(plane, PLANES, "plane")
    if isinstance(youngs_modulus, Mapping) or isinstance(poisson_ratio, Mapping):
        raise ValueError("youngs_modulus and poisson_ratio are the one solid material: scalars, not region tables")
    e0 = finite_scalar(youngs_modulus, "youngs_modulus")
    nu = finite_scalar(poisson_ratio, "poisson_ratio")
    if e0 <= 0 or not -1 < nu < 0.5:
        raise ValueError("require youngs_modulus > 0 and -1 < poisson_ratio < 0.5")
    radius = _fraction(filter_radius, "filter_radius", low=0.0, high=np.inf, low_open=True, high_open=True)
    exponent = _fraction(penalization_exponent, "penalization_exponent", low=1.0, high=np.inf, low_open=False,
                         high_open=True)
    ratio = _fraction(minimum_stiffness_ratio, "minimum_stiffness_ratio", low=0.0, high=1.0, low_open=True,
                      high_open=True)
    p, t, area, boundary, count, labels = triangle_geometry(mesh, counterclockwise=False)
    dirichlet = prescribed_displacement
    if isinstance(dirichlet, Mapping) and any(isinstance(k, tuple) and len(k) == 2 and isinstance(k[0], str)
                                              for k in dirichlet):
        dirichlet = expand_tags(mesh, dirichlet, "prescribed_displacement", "vector")
    fixed, values = vector_dirichlet(dirichlet, p, boundary, count, labels)
    if np.any(values != 0):
        raise ValueError("minimum compliance takes zero prescribed displacements (supports), not imposed motion")
    b, dofs = vector_strain(p, t)
    d1 = _constitutive(np, np.float64(1.0), np.float64(nu), plane)
    element = area[:, None, None]*np.einsum("tki,kl,tlj->tij", b, d1, b)
    body = _body_load(p, t, area, dofs, (0.0, 0.0) if body_force_density is None else body_force_density)
    load = np.asarray(body, dtype=float) + traction_load(mesh, p, t, traction)
    if not np.all(np.isfinite(load)) or not np.any(load[np.setdiff1d(np.arange(len(load)), fixed)]):
        raise ValueError("the load must be finite and act on at least one free displacement")
    return _Problem(element, dofs, load, fixed, p[t].mean(axis=1), area, radius, e0, ratio, exponent, "elasticity")


def _design(value, count, name):
    refuse_text(name, value)
    x = real_array(value, name)
    if x.shape != (count,) or np.any(x < 0) or np.any(x > 1):
        raise ValueError(f"{name} must hold one value in [0, 1] per triangle ({count},)")
    return x


def evaluate_compliance(mesh, *, youngs_modulus, poisson_ratio, plane, prescribed_displacement, design_density,
                        filter_radius, body_force_density=None, traction=None, penalization_exponent=3.0,
                        minimum_stiffness_ratio=1e-9):
    """Compliance and its design derivative for one design (no optimization).

    mesh: galerkin.mesh.Mesh of P1 triangles. youngs_modulus (Pa) and poisson_ratio: the solid
    material, scalars. plane: 'stress' or 'strain'. prescribed_displacement: supports as for
    solve_elasticity ({(node, component): 0.0} or {(edge tag, component): 0.0}); every value must be
    zero. body_force_density (N/m^3) and traction (Pa) as for solve_elasticity. design_density (T,):
    one design variable in [0, 1] per triangle. filter_radius (m) > 0: the cone filter radius; a radius
    below the smallest centroid distance leaves the design unfiltered. penalization_exponent p >= 1 and
    minimum_stiffness_ratio in (0, 1): E(rho) = E_min + rho^p (E_0 - E_min), E_min = ratio * E_0.
    Returns ComplianceEvaluation. NumPy values only.
    """
    problem = _elastic_problem(mesh, youngs_modulus, poisson_ratio, plane, prescribed_displacement,
                               body_force_density, traction, filter_radius, penalization_exponent,
                               minimum_stiffness_ratio)
    x = _design(design_density, len(problem.areas), "design_density")
    compliance, gradient, rho, u = problem.evaluate(x)
    return ComplianceEvaluation(compliance, gradient, rho, problem.volume(rho), u.reshape(-1, 2))


def optimize_compliance(mesh, *, youngs_modulus, poisson_ratio, plane, prescribed_displacement, volume_fraction,
                        filter_radius, body_force_density=None, traction=None, penalization_exponent=3.0,
                        minimum_stiffness_ratio=1e-9, move_limit=0.2, relative_tolerance=1e-2, iteration_limit=200):
    """Minimum-compliance topology optimization of a plane solid (SIMP, density filter, optimality criteria).

    The arguments shared with ``evaluate_compliance`` mean the same. volume_fraction in (0, 1): the
    area-weighted mean of the filtered density every design keeps. move_limit in (0, 1]: the largest
    change of a design variable per update. The run starts from x = volume_fraction everywhere and
    stops when the largest design change of an update is at most relative_tolerance (> 0) or after
    iteration_limit (>= 0) updates. Returns TopologyOptimizationResult. NumPy values only.
    """
    for name, value in (("volume_fraction", volume_fraction), ("move_limit", move_limit),
                        ("relative_tolerance", relative_tolerance), ("iteration_limit", iteration_limit)):
        refuse_text(name, value)
    fraction = _fraction(volume_fraction, "volume_fraction", low=0.0, high=1.0, low_open=True, high_open=True)
    move = _fraction(move_limit, "move_limit", low=0.0, high=1.0, low_open=True, high_open=False)
    tolerance = _fraction(relative_tolerance, "relative_tolerance", low=0.0, high=np.inf, low_open=True,
                          high_open=True)
    if (isinstance(iteration_limit, (bool, np.bool_)) or not isinstance(iteration_limit, (int, np.integer))
            or iteration_limit < 0):
        raise ValueError("iteration_limit must be a nonnegative integer")
    problem = _elastic_problem(mesh, youngs_modulus, poisson_ratio, plane, prescribed_displacement,
                               body_force_density, traction, filter_radius, penalization_exponent,
                               minimum_stiffness_ratio)
    return _optimize(problem, fraction, move, tolerance, int(iteration_limit), 2)


def _optimize(problem, fraction, move, tolerance, limit, components):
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
    return TopologyOptimizationResult(x, rho, u.reshape(-1, components) if components > 1 else u,
                                      np.asarray(history), np.asarray(volumes), np.asarray(updates), len(updates),
                                      reason)
