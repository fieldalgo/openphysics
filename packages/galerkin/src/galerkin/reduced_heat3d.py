# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Reduced basis for 3D steady heat conduction with region conductivities and convection coefficients
as parameters.

The P1 system of solve_steady_heat_3d is affine in mu = (k_1 .. k_R, h_1 .. h_F):

    a(u, v; mu) = sum_q theta_q(mu) a_q(u, v),   theta = (k_1 .. k_R, h_1 .. h_F),

with a_q the stiffness of region q at unit conductivity, or the mass of convection tag q at unit
coefficient; every a_q is symmetric positive semidefinite. Heat source, inward flux, prescribed
temperatures and convection ambient temperatures are fixed. Offline, a weak greedy over a
log-uniform training set adds the full-order solution where the error bound is largest until

    max over the training set of  Delta_en(mu) / ||T_N(mu) - lift||_mu  <= tolerance,

with ||v||_mu^2 = a(v, v; mu), lift the constant first prescribed temperature plus the zero
extension of the other prescribed differences, and the bound

    Delta_en(mu) = ||r(mu)||_X' / sqrt(alpha_LB(mu)),   ||v||_X^2 = a(v, v; mu_bar),
    alpha_LB(mu) = min_q theta_q(mu) / theta_q(mu_bar),

mu_bar the geometric mean of each range. Because every a_q is semidefinite,
alpha_LB a(.,.; mu_bar) <= a(.,.; mu) <= gamma_UB a(.,.; mu_bar) (gamma_UB the max ratio), hence
||T_h - T_N||_mu <= Delta_en <= sqrt(gamma_UB/alpha_LB) ||T_h - T_N||_mu. The residual dual norm is
computed from the Riesz representatives orthonormalised in X (no cancelling squared expansion).
Online, a solve costs O(N^3 + P^2) for N basis functions and P residual terms, independent of the
mesh; only the reconstruction of the nodal temperature is O(nodes N).

Out of scope: radiation, temperature-dependent conductivity, contact, motion, transients, P2,
geometric parameters, non-affine coefficients. See docs/packages/galerkin/reduced_heat3d.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy import linalg
from scipy.sparse.linalg import splu

from . import _reduced_heat_adapter3d as adapter
from ._public import ResultSurface, refuse_text
from .core.checks import positive_integer
from .mesh3d import Mesh3D

__all__ = ["ReducedSteadyHeat3D", "ReducedSteadyHeat3DResult", "build_reduced_steady_heat_3d"]

_COLLAPSE = 1e-12          # a snapshot already in the span, relative to its own X-norm
_DEPENDENT = 1e-14         # a Riesz column already in the span, relative to its own X-norm


@dataclass(frozen=True, eq=False)
class ReducedSteadyHeat3DResult(ResultSurface):
    """Online solution: nodal temperature (None without reconstruction), the relative energy-norm
    error bound, the basis size and the reduced coefficients."""

    temperature: np.ndarray | None
    relative_error_bound: float
    reduced_basis_size: int
    reduced_coefficients: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"temperature": "K", "relative_error_bound": "1", "reduced_basis_size": "1"})


def _ranges(mesh, parameter_range):
    if not isinstance(parameter_range, Mapping) or set(parameter_range) - {"thermal_conductivity", "heat_transfer_coefficient"}:
        raise ValueError("parameter_range must map 'thermal_conductivity' (and optionally "
                         "'heat_transfer_coefficient') to {name: (low, high)}")
    conductivity = parameter_range.get("thermal_conductivity")
    convection = parameter_range.get("heat_transfer_coefficient") or {}
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("the reduced model needs mesh.regions and mesh.region_names: one conductivity per region")
    names = list(mesh.region_names)
    if not isinstance(conductivity, Mapping) or sorted(conductivity) != sorted(names):
        raise ValueError(f"parameter_range['thermal_conductivity'] must give a range for every region {names}")
    if not isinstance(convection, Mapping):
        raise ValueError("parameter_range['heat_transfer_coefficient'] must map exterior face tags to (low, high)")
    for tag in convection:
        if tag not in mesh.tagged_faces:
            raise ValueError(f"heat_transfer_coefficient range on {tag!r}: not an exterior face tag of the mesh")
    keys = [("thermal_conductivity", n) for n in names] + [("heat_transfer_coefficient", t) for t in convection]
    bounds = []
    for kind, name in keys:
        value = (conductivity if kind == "thermal_conductivity" else convection)[name]
        try:
            low, high = (float(v) for v in value)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{kind} range of {name!r} must be a (low, high) pair") from exc
        if not (np.isfinite(low) and np.isfinite(high) and 0 < low <= high):
            raise ValueError(f"{kind} range of {name!r} must satisfy 0 < low <= high (finite): a zero lower "
                             f"bound leaves no positive coercivity bound")
        bounds.append((low, high))
    return keys, np.array(bounds)


class ReducedSteadyHeat3D:
    """The offline model: X-orthonormal basis, reduced affine pieces, Riesz representation of the
    residual. Built by build_reduced_steady_heat_3d; solve() is the online stage."""

    def __init__(self, keys, bounds, mu_bar, affine, basis, chosen, training, training_bound):
        self.parameter_names = tuple(keys)
        self.parameter_bounds = bounds
        self.reference_parameter = mu_bar
        self._affine = affine
        self.basis = basis
        self.chosen_parameters = chosen
        self.training_parameters = training
        self.training_bound = training_bound
        for array in (bounds, mu_bar, basis, chosen, training, training_bound):
            array.setflags(write=False)

    @property
    def reduced_basis_size(self):
        return self.basis.shape[1]

    def _theta(self, thermal_conductivity, heat_transfer_coefficient):
        for name, value in (("thermal_conductivity", thermal_conductivity),
                            ("heat_transfer_coefficient", heat_transfer_coefficient)):
            refuse_text(name, value)
        given = {"thermal_conductivity": thermal_conductivity,
                 "heat_transfer_coefficient": heat_transfer_coefficient or {}}
        theta = []
        for (kind, name), (low, high) in zip(self.parameter_names, self.parameter_bounds):
            table = given[kind]
            if not isinstance(table, Mapping) or name not in table:
                raise ValueError(f"{kind} needs a value for {name!r}")
            value = float(table[name])
            if not (low <= value <= high):
                raise ValueError(f"{kind}[{name!r}] = {value} lies outside the trained range [{low}, {high}]")
            theta.append(value)
        for kind, table in given.items():
            known = {n for k, n in self.parameter_names if k == kind}
            extra = set(table) - known
            if extra:
                raise ValueError(f"{kind} names {sorted(extra)}, which are not parameters of the model")
        return np.array(theta)

    def solve(self, *, thermal_conductivity, heat_transfer_coefficient=None, reconstruct=True):
        """Online solve at mu, in SI: thermal_conductivity {region: W/(m K)}, heat_transfer_coefficient
        {tag: W/(m^2 K)},
        each inside the trained range. reconstruct=False skips the nodal temperature (cost independent of
        the mesh). Returns a ReducedSteadyHeat3DResult."""
        theta = self._theta(thermal_conductivity, heat_transfer_coefficient)
        coefficients, bound = self._affine.online(theta, self.reference_parameter)
        temperature = None
        if reconstruct:
            temperature = self._affine.reconstruct(self.basis @ coefficients)
            temperature.setflags(write=False)
        coefficients.setflags(write=False)
        return ReducedSteadyHeat3DResult(temperature, float(bound), self.reduced_basis_size, coefficients)


class _Affine:
    """Free-dof affine pieces, the X factor and the growing reduced quantities."""

    def __init__(self, pieces, mu_bar):
        free = pieces.free
        self.pieces = pieces
        operators = pieces.stiffness + pieces.face_mass
        self.operators = [op[free][:, free].tocsc() for op in operators]
        lift = pieces.lift
        self.rhs0 = pieces.load[free]
        self.rhs = [-(op @ lift)[free] for op in pieces.stiffness]
        self.rhs += [(ambient - op @ lift)[free] for ambient, op in zip(pieces.ambient_load, pieces.face_mass)]
        self.inner = sum(t*op for t, op in zip(mu_bar, self.operators)).tocsc()
        self.x_lu = splu(self.inner)
        self.q_basis = np.zeros((len(free), 0))      # X-orthonormal basis of the Riesz representatives
        self.xq_basis = np.zeros((len(free), 0))     # X @ q_basis
        self.residual_terms = np.zeros((0, 0))       # coordinates of the representatives (rows: q_basis)
        self.reduced_ops = [np.zeros((0, 0)) for _ in self.operators]
        self.reduced_rhs0 = np.zeros(0)
        self.reduced_rhs = [np.zeros(0) for _ in self.rhs]
        self._riesz(np.column_stack([self.rhs0] + self.rhs))

    def full(self, theta):
        """Full-order free solution w (T - T_ref - lift on the free nodes)."""
        matrix = sum(t*op for t, op in zip(theta, self.operators)).tocsc()
        return splu(matrix).solve(self.rhs0 + sum(t*b for t, b in zip(theta, self.rhs)))

    def _riesz(self, columns):
        """Append the Riesz representatives X^-1 columns to the X-orthonormal set (Gram-Schmidt twice)."""
        y = self.x_lu.solve(np.asarray(columns, dtype=float))
        if y.ndim == 1:
            y = y[:, None]
        coordinates = np.zeros((self.q_basis.shape[1] + y.shape[1], y.shape[1]))
        for j in range(y.shape[1]):
            v = y[:, j].copy()
            original = np.sqrt(max(float(v @ columns[:, j]), 0.0))
            for _ in range(2):
                c = self.xq_basis.T @ v
                v -= self.q_basis @ c
                coordinates[:len(c), j] += c
            norm = np.sqrt(max(float(v @ (self.inner @ v)), 0.0))
            if norm > _DEPENDENT*original:
                row = self.q_basis.shape[1]
                self.q_basis = np.column_stack([self.q_basis, v/norm])
                self.xq_basis = np.column_stack([self.xq_basis, self.inner @ (v/norm)])
                coordinates[row, j] = norm
        rows = self.q_basis.shape[1]
        old = self.residual_terms
        terms = np.zeros((rows, old.shape[1] + y.shape[1]))
        terms[:old.shape[0], :old.shape[1]] = old
        terms[:, old.shape[1]:] = coordinates[:rows]
        self.residual_terms = terms

    def add(self, basis, vector):
        """Reduced pieces and Riesz terms for a new X-orthonormal basis vector."""
        n = basis.shape[1]
        grown = []
        for op, reduced in zip(self.operators, self.reduced_ops):
            column = basis.T @ (op @ vector)
            matrix = np.zeros((n, n))
            matrix[:n - 1, :n - 1] = reduced
            matrix[:, -1] = column
            matrix[-1, :] = column
            grown.append(matrix)
        self.reduced_ops = grown
        self.reduced_rhs0 = np.append(self.reduced_rhs0, vector @ self.rhs0)
        self.reduced_rhs = [np.append(r, vector @ b) for r, b in zip(self.reduced_rhs, self.rhs)]
        self._riesz(np.column_stack([op @ vector for op in self.operators]))

    def online(self, theta, mu_bar):
        n = len(self.reduced_rhs0)
        matrix = sum(t*a for t, a in zip(theta, self.reduced_ops))
        rhs = self.reduced_rhs0 + sum(t*b for t, b in zip(theta, self.reduced_rhs))
        coefficients = linalg.solve(matrix, rhs, assume_a="pos") if n else np.zeros(0)
        # residual terms ordered [rhs0, rhs_q..., then per basis vector j: A_q v_j for each q]
        phi = np.concatenate([[1.0], theta, -np.kron(coefficients, theta)])
        dual_norm = float(np.linalg.norm(self.residual_terms @ phi))
        alpha = float(np.min(theta/mu_bar))
        energy = float(np.sqrt(max(coefficients @ (matrix @ coefficients), 0.0))) if n else 0.0
        bound = dual_norm/np.sqrt(alpha)
        if energy == 0.0:
            return coefficients, (0.0 if bound == 0.0 else np.inf)
        return coefficients, bound/energy

    def reconstruct(self, free_values):
        pieces = self.pieces
        temperature = pieces.reference_temperature + pieces.lift
        temperature[pieces.free] += free_values
        return temperature


def build_reduced_steady_heat_3d(mesh, *, parameter_range, prescribed_temperature, heat_source_density=None,
                                 inward_heat_flux=None, ambient_temperature=None, training_size=512,
                                 relative_tolerance=1e-6, max_basis=60, seed=0):
    """Offline stage of a reduced basis for -div(k grad T) = Q on a P1 galerkin.Mesh3D, in SI.

    parameter_range: {"thermal_conductivity": {region: (low, high)} for every region in
        mesh.region_names, "heat_transfer_coefficient": {exterior face tag: (low, high)}} in W/(m K)
        and W/(m^2 K),
        with 0 < low <= high. Training samples are log-uniform in each range; the reference
        parameter mu_bar is the geometric mean.
    prescribed_temperature: {node index: K}, at least one exterior node (fixed for every mu).
    heat_source_density, inward_heat_flux: as for solve_steady_heat_3d (fixed for every mu).
    ambient_temperature: {tag: K} for every tag of parameter_range["heat_transfer_coefficient"].
    training_size, max_basis, seed: integers (training_size, max_basis >= 1, seed >= 0).
    relative_tolerance: the greedy stops when the largest relative energy-norm bound on the training set is
        <= tolerance (> 0). Refused when max_basis is reached first, naming the bound reached.

    Returns a ReducedSteadyHeat3D whose solve() gives the online solution and its bound.
    """
    for name, value in (("parameter_range", parameter_range), ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("ambient_temperature", ambient_temperature), ("training_size", training_size),
                        ("relative_tolerance", relative_tolerance), ("max_basis", max_basis), ("seed", seed)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("build_reduced_steady_heat_3d takes a P1 galerkin.Mesh3D")
    training_size = positive_integer(training_size, "training_size")
    max_basis = positive_integer(max_basis, "max_basis")
    if isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError("seed must be an integer >= 0")
    tolerance = float(relative_tolerance)
    if not (np.isfinite(tolerance) and tolerance > 0):
        raise ValueError("relative_tolerance must be a finite number > 0")
    keys, bounds = _ranges(mesh, parameter_range)
    regions = [n for k, n in keys if k == "thermal_conductivity"]
    tags = [n for k, n in keys if k == "heat_transfer_coefficient"]
    ambient = dict(ambient_temperature or {})
    if sorted(ambient) != sorted(tags):
        raise ValueError(f"ambient_temperature must give a value for every heat_transfer_coefficient tag {tags}")
    pieces = adapter.AffineHeat3D(mesh, regions, tags, ambient, prescribed_temperature, heat_source_density,
                                  inward_heat_flux)
    if not pieces.anchored(tags):
        raise ValueError("each connected component of the mesh needs a prescribed node or a convection face")
    if not len(pieces.free):
        raise ValueError("every node is prescribed: nothing to reduce")
    mu_bar = np.sqrt(bounds[:, 0]*bounds[:, 1])
    rng = np.random.default_rng(seed)
    logs = np.log(bounds)
    training = np.exp(logs[:, 0] + rng.random((training_size, len(keys)))*(logs[:, 1] - logs[:, 0]))
    affine = _Affine(pieces, mu_bar)
    basis = np.zeros((len(pieces.free), 0))
    chosen, candidate = [], mu_bar
    while True:
        snapshot = affine.full(candidate)
        vector = snapshot.copy()
        original = np.sqrt(max(float(vector @ (affine.inner @ vector)), 0.0))
        for _ in range(2):
            vector -= basis @ (basis.T @ (affine.inner @ vector))
        norm = np.sqrt(max(float(vector @ (affine.inner @ vector)), 0.0))
        if basis.shape[1] and norm <= _COLLAPSE*original:
            raise ValueError(f"the greedy stalled at {basis.shape[1]} basis functions with a training bound of "
                             f"{worst:.3e} > relative_tolerance {tolerance:.1e}: the new snapshot lies in the span")
        if original == 0:
            raise ValueError("the full-order solution at the reference parameter is zero: nothing to reduce")
        vector /= norm
        basis = np.column_stack([basis, vector])
        affine.add(basis, vector)
        chosen.append(candidate)
        bounds_now = np.array([affine.online(mu, mu_bar)[1] for mu in training])
        worst = float(np.max(bounds_now))
        if worst <= tolerance:
            break
        if basis.shape[1] >= max_basis:
            raise ValueError(f"max_basis {max_basis} reached with a training bound of {worst:.3e} > relative_tolerance "
                             f"{tolerance:.1e}")
        candidate = training[int(np.argmax(bounds_now))]
    return ReducedSteadyHeat3D(keys, bounds, mu_bar, affine, basis,
                               np.array(chosen).reshape(-1, len(keys)), training, bounds_now)
