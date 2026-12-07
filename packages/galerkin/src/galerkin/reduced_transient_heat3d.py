# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Reduced basis (POD-greedy) for transient 3D heat conduction with region conductivities and convection
coefficients as parameters.

The P1 system of solve_transient_heat_3d with backward Euler on a uniform grid and the consistent capacity
matrix M,

    (M + dt A(mu)) T^k = M T^(k-1) + dt f(mu),   A(mu) = sum_q theta_q(mu) A_q,

is affine in mu = (k_1 .. k_R, h_1 .. h_F) (galerkin.reduced_heat3d's pieces). Capacity, source, flux,
prescribed and ambient temperatures, the initial temperature and the time grid are fixed. With e^k the
error of the reduced trajectory and r^k(v) = f(v) - m((w_N^k - w_N^(k-1))/dt, v) - a(w_N^k, v; mu),

    |||e|||^2 = ||e^K||_M^2 + sum_k dt ||e^k||_mu^2 <= Delta^2 = ||e^0||_M^2 + sum_k dt ||r^k||_X'^2 / alpha_LB(mu)

(M symmetric positive definite, every A_q semidefinite, theta > 0, data constant in time). The residual dual
norms use the Riesz representatives orthonormalised in X = A(mu_bar), as in reduced_heat3d.
relative_error_bound is Delta / |||w_N|||. Offline, a POD-greedy (Haasdonk-Ohlberger) adds, per iteration,
the leading X-weighted POD mode of the projection error of the full trajectory where the relative bound is
largest, until the largest relative bound on the training set is <= relative_tolerance.

Out of scope: time-dependent data or parameters, capacity as a parameter, radiation, contact, motion, P2,
non-uniform time grids, schemes other than backward Euler. See docs/packages/galerkin/reduced_transient_heat3d.md.
"""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy import linalg
from scipy.sparse.linalg import splu

from . import _reduced_transient_heat_adapter3d as adapter
from . import reduced_heat3d as steady
from ._public import ResultSurface, refuse_text
from .core.checks import positive_integer
from .mesh3d import Mesh3D

__all__ = ["ReducedTransientHeat3D", "ReducedTransientHeat3DResult", "build_reduced_transient_heat_3d"]

_COLLAPSE = 1e-12


@dataclass(frozen=True, eq=False)
class ReducedTransientHeat3DResult(ResultSurface):
    """Online solution: time (K+1,), nodal temperature history (K+1, nodes) or None without reconstruction,
    the relative space-time error bound, the basis size and the reduced coefficients (K+1, N)."""

    time: np.ndarray
    temperature: np.ndarray | None
    relative_error_bound: float
    reduced_basis_size: int
    reduced_coefficients: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"time": "s", "temperature": "K", "relative_error_bound": "1",
                              "reduced_basis_size": "1"})


class _Transient(steady._Affine):
    """reduced_heat3d's affine pieces plus the capacity matrix; Riesz terms per basis vector are
    [A_1 v, ..., A_Q v, M v]."""

    def __init__(self, pieces, mass, mu_bar, dt, steps, initial):
        free = pieces.free
        self.mass = mass[free][:, free].tocsc()
        self.dt, self.steps = dt, steps
        self.initial = initial
        super().__init__(pieces, mu_bar)
        self.reduced_mass = np.zeros((0, 0))
        self.reduced_initial = np.zeros(0)

    def trajectory(self, theta):
        """Full-order free trajectory (n, K+1) from the initial w^0."""
        matrix = (self.mass + self.dt*sum(t*op for t, op in zip(theta, self.operators))).tocsc()
        lu = splu(matrix)
        load = self.dt*(self.rhs0 + sum(t*b for t, b in zip(theta, self.rhs)))
        out = np.empty((len(self.initial), self.steps + 1))
        out[:, 0] = self.initial
        for k in range(self.steps):
            out[:, k + 1] = lu.solve(self.mass @ out[:, k] + load)
        return out

    def add(self, basis, vector):
        super().add(basis, vector)
        n = basis.shape[1]
        column = basis.T @ (self.mass @ vector)
        grown = np.zeros((n, n))
        grown[:n - 1, :n - 1] = self.reduced_mass
        grown[:, -1] = column
        grown[-1, :] = column
        self.reduced_mass = grown
        self._riesz((self.mass @ vector)[:, None])

    def project_initial(self, basis):
        """M-orthogonal projection coefficients of w^0 and ||e^0||_M."""
        if not basis.shape[1]:
            return np.zeros(0), float(np.sqrt(max(self.initial @ (self.mass @ self.initial), 0.0)))
        c = linalg.solve(self.reduced_mass, basis.T @ (self.mass @ self.initial), assume_a="pos")
        error = self.initial - basis @ c
        return c, float(np.sqrt(max(error @ (self.mass @ error), 0.0)))

    def online_trajectory(self, theta, mu_bar, c0, e0):
        """Reduced coefficients (K+1, N) and the relative bound Delta / |||w_N|||."""
        n, q, dt = len(c0), len(theta), self.dt
        stiffness = sum(t*a for t, a in zip(theta, self.reduced_ops))
        load = dt*(self.reduced_rhs0 + sum(t*b for t, b in zip(theta, self.reduced_rhs)))
        coefficients = np.empty((self.steps + 1, n))
        coefficients[0] = c0
        factor = linalg.cho_factor(self.reduced_mass + dt*stiffness)
        for k in range(self.steps):
            coefficients[k + 1] = linalg.cho_solve(factor, self.reduced_mass @ coefficients[k] + load)
        current, change = coefficients[1:], (coefficients[1:] - coefficients[:-1])/dt          # (K, N)
        per_vector = np.concatenate([-current[:, :, None]*theta[None, None, :], -change[:, :, None]], axis=2)
        phi = np.concatenate([np.ones((self.steps, 1)), np.tile(theta, (self.steps, 1)),
                              per_vector.reshape(self.steps, n*(q + 1))], axis=1)                  # (K, P)
        duals = np.linalg.norm(self.residual_terms @ phi.T, axis=0)
        alpha = float(np.min(theta/mu_bar))
        bound = np.sqrt(e0**2 + dt*np.sum(duals**2)/alpha)
        final = coefficients[-1]
        size2 = final @ (self.reduced_mass @ final) + dt*np.einsum("ki,ij,kj->", current, stiffness, current)
        size = float(np.sqrt(max(size2, 0.0)))
        if size == 0.0:
            return coefficients, (0.0 if bound == 0.0 else np.inf)
        return coefficients, bound/size


class ReducedTransientHeat3D:
    """The offline model; solve() is the online stage."""

    def __init__(self, keys, bounds, mu_bar, affine, basis, chosen, training, training_bound, time, c0, e0):
        self.parameter_names = tuple(keys)
        self.parameter_bounds = bounds
        self.reference_parameter = mu_bar
        self._affine = affine
        self.basis = basis
        self.chosen_parameters = chosen
        self.training_parameters = training
        self.training_bound = training_bound
        self.time = time
        self._initial = (c0, e0)
        for array in (bounds, mu_bar, basis, chosen, training, training_bound, time):
            array.setflags(write=False)

    @property
    def reduced_basis_size(self):
        return self.basis.shape[1]

    _theta = steady.ReducedSteadyHeat3D._theta

    def solve(self, *, thermal_conductivity, heat_transfer_coefficient=None, reconstruct=True):
        """Online solve at mu, in SI: thermal_conductivity {region: W/(m K)}, heat_transfer_coefficient
        {tag: W/(m^2 K)}, each inside the trained range. reconstruct=False skips the nodal history (cost
        independent of the mesh). Returns a ReducedTransientHeat3DResult."""
        theta = self._theta(thermal_conductivity, heat_transfer_coefficient)
        coefficients, bound = self._affine.online_trajectory(theta, self.reference_parameter, *self._initial)
        temperature = None
        if reconstruct:
            temperature = np.stack([self._affine.reconstruct(self.basis @ c) for c in coefficients])
            temperature.setflags(write=False)
        coefficients.setflags(write=False)
        return ReducedTransientHeat3DResult(self.time, temperature, float(bound), self.reduced_basis_size,
                                            coefficients)


def _time_grid(time):
    grid = np.asarray(time, dtype=float)
    if grid.ndim != 1 or len(grid) < 2 or not np.all(np.isfinite(grid)):
        raise ValueError("time must be a finite 1D grid with at least two values in s")
    steps = np.diff(grid)
    if not np.all(steps > 0):
        raise ValueError("time must increase strictly")
    if np.max(np.abs(steps - steps[0])) > 1e-12*abs(steps[0]):
        raise ValueError("time must be a uniform grid: the reduced model uses one backward Euler step size")
    return grid, float(steps[0]), len(steps)


def build_reduced_transient_heat_3d(mesh, *, parameter_range, volumetric_heat_capacity, time, initial_temperature,
                                    prescribed_temperature, heat_source_density=None, inward_heat_flux=None,
                                    ambient_temperature=None, training_size=256, relative_tolerance=1e-5,
                                    max_basis=80, seed=0):
    """Offline stage (POD-greedy) of a reduced basis for rho c dT/dt - div(k grad T) = Q on a P1
    galerkin.Mesh3D, backward Euler on a uniform grid, in SI.

    parameter_range, prescribed_temperature, heat_source_density, inward_heat_flux, ambient_temperature:
        as for galerkin.reduced_heat3d.build_reduced_steady_heat_3d (fixed in time).
    volumetric_heat_capacity: rho c > 0 in J/(m^3 K), scalar or {region: value} (fixed).
    time: uniform grid in s (K + 1 values). initial_temperature: K, scalar or (nodes,) finite values; the
        prescribed nodes take their prescribed values.
    training_size, max_basis, seed: integers. relative_tolerance: the greedy stops when the largest relative
        space-time bound on the training set is <= relative_tolerance (> 0); refused when max_basis comes first.
    """
    for name, value in (("parameter_range", parameter_range), ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("time", time), ("initial_temperature", initial_temperature),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("ambient_temperature", ambient_temperature), ("training_size", training_size),
                        ("relative_tolerance", relative_tolerance), ("max_basis", max_basis), ("seed", seed)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("build_reduced_transient_heat_3d takes a P1 galerkin.Mesh3D")
    training_size = positive_integer(training_size, "training_size")
    max_basis = positive_integer(max_basis, "max_basis")
    if isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError("seed must be an integer >= 0")
    tolerance = float(relative_tolerance)
    if not (np.isfinite(tolerance) and tolerance > 0):
        raise ValueError("relative_tolerance must be a finite number > 0")
    grid, dt, steps = _time_grid(time)
    keys, bounds = steady._ranges(mesh, parameter_range)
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
    start = np.asarray(initial_temperature, dtype=float)
    start = np.full(mesh.num_nodes, float(start)) if start.ndim == 0 else start
    if start.shape != (mesh.num_nodes,) or not np.all(np.isfinite(start)):
        raise ValueError("initial_temperature must be a finite scalar or one finite value per node in K")
    mass = adapter.capacity_matrix(mesh, volumetric_heat_capacity)
    mu_bar = np.sqrt(bounds[:, 0]*bounds[:, 1])
    initial = (start - pieces.reference_temperature - pieces.lift)[pieces.free]
    affine = _Transient(pieces, mass, mu_bar, dt, steps, initial)
    rng = np.random.default_rng(seed)
    logs = np.log(bounds)
    training = np.exp(logs[:, 0] + rng.random((training_size, len(keys)))*(logs[:, 1] - logs[:, 0]))
    basis = np.zeros((len(pieces.free), 0))

    def append(vector):
        nonlocal basis
        for _ in range(2):
            vector = vector - basis @ (basis.T @ (affine.inner @ vector))
        norm = np.sqrt(max(float(vector @ (affine.inner @ vector)), 0.0))
        vector = vector/norm
        basis = np.column_stack([basis, vector])
        affine.add(basis, vector)

    if np.any(initial):
        append(initial.copy())
    chosen, candidate, worst = [], mu_bar, np.inf
    while True:
        snapshots = affine.trajectory(candidate)[:, 1:]
        error = snapshots - basis @ (basis.T @ (affine.inner @ snapshots))
        gram = error.T @ (affine.inner @ error)
        values, vectors = linalg.eigh((gram + gram.T)/2)
        mode = error @ vectors[:, -1]
        size = np.sqrt(max(float(mode @ (affine.inner @ mode)), 0.0))
        scale = np.sqrt(max(float(np.trace(snapshots.T @ (affine.inner @ snapshots))), 0.0))
        if size <= _COLLAPSE*scale or values[-1] <= 0:
            if basis.shape[1]:
                raise ValueError(f"the POD-greedy stalled at {basis.shape[1]} basis functions with a training bound "
                                 f"of {worst:.3e} > relative_tolerance {tolerance:.1e}: the new mode lies in the span")
            raise ValueError("the full-order trajectory at the reference parameter is zero: nothing to reduce")
        append(mode)
        chosen.append(candidate)
        c0, e0 = affine.project_initial(basis)
        bounds_now = np.array([affine.online_trajectory(mu, mu_bar, c0, e0)[1] for mu in training])
        worst = float(np.max(bounds_now))
        if worst <= tolerance:
            break
        if basis.shape[1] >= max_basis:
            raise ValueError(f"max_basis {max_basis} reached with a training bound of {worst:.3e} > relative_tolerance "
                             f"{tolerance:.1e}")
        candidate = training[int(np.argmax(bounds_now))]
    return ReducedTransientHeat3D(keys, bounds, mu_bar, affine, basis, np.array(chosen).reshape(-1, len(keys)),
                                  training, bounds_now, grid, c0, e0)
