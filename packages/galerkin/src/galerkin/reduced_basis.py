# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Reduced-basis models of steady heat conduction with region-wise conductivity.

A parameter sweep over the thermal conductivity of named regions solves the same
P1 system many times with different coefficients. The stiffness is affine in those
conductivities, K(mu) = K_0 + sum_q mu_q K_q, so a Galerkin projection on a small
basis of full solutions answers each new parameter at a cost independent of the
mesh (offline/online split), with a rigorous a posteriori bound on its error.

- ``AffineSteadyHeat(mesh, thermal_conductivity=..., prescribed_temperature=...)``
  states the problem: in ``thermal_conductivity`` a region (or a tuple of regions)
  mapped to a ``(lower, upper)`` pair in W/(m K) is a parameter, one mapped to a
  number is fixed. ``problem.solve(thermal_conductivity=...)`` is the full solve, by
  the public ``solve_steady_heat`` (planar ``Mesh``) or ``solve_steady_heat_3d``
  (``Mesh3D``), returning their result unchanged.
- ``reduce_steady_heat(problem, training, method="greedy" | "pod")`` builds a
  ``ReducedSteadyHeat``; its ``solve`` returns a ``ReducedSteadyHeatSolution``
  (temperature in the node order of the full result, and the error bound), and its
  ``check`` runs the full solve and returns the true error beside the bound.

Error measure: the X norm ||v||_X = sqrt(v^T X v) on the free (not prescribed) nodes,
X = K_ff(mu_ref) with mu_ref the geometric mean of each parameter's bounds. Because
every parameter multiplies a positive semidefinite K_q, alpha(mu) = min_q mu_q/mu_ref_q
(and 1 if fixed regions exist) is an exact lower bound of the coercivity constant of
K(mu) in that norm (the min-theta bound), and the bound
``||r(mu)||_X' / alpha(mu) >= ||T_h(mu) - T_N(mu)||_X`` holds for every parameter in the
bounds. The residual dual norm is evaluated from X-orthonormalized Riesz representers
of the affine terms, so it stays accurate to about machine precision relative to the
solution rather than its square root.

This step takes prescribed temperatures and a volumetric heat source (a scalar or
one value per region) only; the other steady-heat inputs are refused by name. See
docs/packages/galerkin/reduced_basis.md. NumPy values only.
"""
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import assembly, assembly3d
from .mesh import Mesh, refuse_untagged
from .mesh3d import Mesh3D
from ._public import ResultSurface, refuse_text

__all__ = ["AffineSteadyHeat", "ReducedSteadyHeat", "ReducedSteadyHeatSolution", "ReducedBasisCheck",
           "reduce_steady_heat"]

#: inputs of solve_steady_heat / solve_steady_heat_3d that this step does not take
_EXCLUDED = ("inward_heat_flux", "convection", "radiation", "natural_convection", "enclosure_radiation",
             "thermal_contact_conductance", "motion")
#: a basis vector is dropped when X-orthogonalization leaves less than this share of its norm
_DEPENDENT = 1e-10


def _real(value, label):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError(f"{label} must be a real number (NumPy or Python), got {type(value).__name__}")
    value = float(value)
    if not np.isfinite(value):
        raise ValueError(f"{label} must be finite")
    return value


def _region_tuple(key, names):
    regions = (key,) if isinstance(key, str) else key
    if not isinstance(regions, tuple) or not regions or not all(isinstance(r, str) for r in regions):
        raise ValueError("thermal_conductivity keys are region names or nonempty tuples of region names")
    unknown = [r for r in regions if r not in names]
    if unknown:
        raise ValueError(f"thermal_conductivity names unknown region(s) {unknown}; the mesh has {list(names)}")
    return regions


@dataclass(frozen=True, eq=False)
class ReducedSteadyHeatSolution(ResultSurface):
    """One online solve of a ``ReducedSteadyHeat``.

    temperature (N,) K in the node order of the full result, with the prescribed
    temperatures exactly; coefficients (n,) on the X-orthonormal basis, in X-norm units
    ((W K/m)^(1/2) planar, (W K)^(1/2) 3D; not in ``.units``); thermal_conductivity the parameter table solved, {key: W/(m K)};
    relative_error_bound the bound on ||T_h - T_N||_X / ||T_N||_X over the free nodes
    (dimensionless, inf when T_N is zero there); coercivity_lower_bound alpha(mu).
    """
    temperature: np.ndarray
    coefficients: np.ndarray
    thermal_conductivity: Mapping
    relative_error_bound: float
    coercivity_lower_bound: float

    BASIS = "reduced"
    UNITS = MappingProxyType({"temperature": "K", "thermal_conductivity": "W/(m K)",
                              "relative_error_bound": "1", "coercivity_lower_bound": "1"})


@dataclass(frozen=True, eq=False)
class ReducedBasisCheck(ResultSurface):
    """The full solve against the reduced one at one parameter (``ReducedSteadyHeat.check``).

    relative_error is ||T_h - T_N||_X / ||T_h||_X over the free nodes, with T_h the
    direct solve of the assembled affine system; relative_error_bound the online bound
    (relative to ||T_N||_X); effectivity the bound over the true X error (>= 1 when the
    bound holds; nan when the error is zero); maximum_temperature_difference
    max |T_h - T_N| in K over all nodes; temperature the full solve's temperature (N,) K.
    """
    relative_error: float
    relative_error_bound: float
    effectivity: float
    maximum_temperature_difference: float
    temperature: np.ndarray

    BASIS = "reduced"
    UNITS = MappingProxyType({"relative_error": "1", "relative_error_bound": "1", "effectivity": "1",
                              "maximum_temperature_difference": "K", "temperature": "K"})


class AffineSteadyHeat:
    """Steady heat conduction whose region conductivities are parameters (the full model).

    mesh: a planar ``galerkin.Mesh`` or a ``galerkin.Mesh3D`` with ``regions`` and
        ``region_names``.
    thermal_conductivity: {region name or tuple of region names: value}, covering every
        region exactly once. A ``(lower, upper)`` pair of finite conductivities,
        0 < lower <= upper in W/(m K), makes that key a parameter (one value for all its
        regions); a number fixes it. At least one parameter.
    prescribed_temperature: {node index: K}; the planar and 3D public solvers' rules apply
        (the 3D solver takes exterior nodes only). At least one node.
    heat_source_density: None, a scalar W/m^3, or {region name: W/m^3} over every region.

    Refused by name in this step (ValueError): inward_heat_flux, convection, radiation,
    natural_convection, enclosure_radiation, thermal_contact_conductance, motion and an
    axisymmetric coordinate_system; a conductivity model k(T) (TypeError, numbers only).
    """

    def __init__(self, mesh, *, thermal_conductivity, prescribed_temperature, heat_source_density=None,
                 coordinate_system="cartesian", inward_heat_flux=None, convection=None, radiation=None,
                 natural_convection=None, enclosure_radiation=None, thermal_contact_conductance=None,
                 motion=None):
        for name, value in (("thermal_conductivity", thermal_conductivity),
                            ("prescribed_temperature", prescribed_temperature),
                            ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                            ("thermal_contact_conductance", thermal_contact_conductance)):
            refuse_text(name, value)
        excluded = dict(inward_heat_flux=inward_heat_flux, convection=convection, radiation=radiation,
                        natural_convection=natural_convection, enclosure_radiation=enclosure_radiation,
                        thermal_contact_conductance=thermal_contact_conductance, motion=motion)
        given = [name for name in _EXCLUDED if excluded[name] is not None]
        if given:
            raise ValueError(f"reduced-basis steady heat does not take {', '.join(given)} in this version: "
                             "prescribed temperatures and a volumetric heat source only")
        if coordinate_system != "cartesian":
            raise ValueError("reduced-basis steady heat takes coordinate_system='cartesian' only "
                             "(axisymmetric is not supported in this version)")
        if isinstance(mesh, Mesh3D):
            self.dimension, cells = 3, mesh.tets
        elif isinstance(mesh, Mesh):
            self.dimension, cells = 2, mesh.triangles
        else:
            raise TypeError("mesh must be a galerkin.Mesh or galerkin.Mesh3D")
        if mesh.regions is None or not mesh.region_names:
            raise ValueError("the mesh carries no regions: name the regions whose conductivity varies")
        self.mesh = mesh
        names = list(mesh.region_names)
        if not isinstance(thermal_conductivity, Mapping):
            raise ValueError("thermal_conductivity must map region names (or tuples of them) to a number or "
                             "a (lower, upper) pair in W/(m K)")
        seen, keys, bounds, fixed = set(), [], [], {}
        for key, value in thermal_conductivity.items():
            regions = _region_tuple(key, names)
            twice = seen.intersection(regions)
            if twice:
                raise ValueError(f"thermal_conductivity gives region(s) {sorted(twice)} more than once")
            seen.update(regions)
            if isinstance(value, (tuple, list)) and len(value) == 2:
                lower = _real(value[0], f"thermal_conductivity[{key!r}] lower bound")
                upper = _real(value[1], f"thermal_conductivity[{key!r}] upper bound")
                if not 0 < lower <= upper:
                    raise ValueError(f"thermal_conductivity[{key!r}] needs 0 < lower <= upper, got "
                                     f"({lower}, {upper})")
                keys.append(key)
                bounds.append((lower, upper))
            else:
                k = _real(value, f"thermal_conductivity[{key!r}]")
                if k <= 0:
                    raise ValueError(f"thermal_conductivity[{key!r}] must be > 0")
                for r in regions:
                    fixed[r] = k
        missing = [r for r in names if r not in seen]
        if missing:
            raise ValueError(f"thermal_conductivity gives no value for region(s) {missing}")
        if not keys:
            raise ValueError("thermal_conductivity has no (lower, upper) pair: nothing to reduce over")
        self.parameter_keys = tuple(keys)
        self.bounds = np.array(bounds, dtype=float)
        self.reference = np.sqrt(self.bounds[:, 0]*self.bounds[:, 1])
        self._fixed = dict(fixed)
        self._groups = [_region_tuple(key, names) for key in keys]
        #: True when some regions keep a fixed conductivity (their term carries weight 1)
        self.has_fixed_regions = bool(fixed)

        if not isinstance(prescribed_temperature, Mapping) or not prescribed_temperature:
            raise ValueError("prescribed_temperature must map node indices to temperatures in K (at least one)")
        count = mesh.num_nodes if self.dimension == 2 else len(mesh.nodes)
        prescribed = {}
        for node, value in prescribed_temperature.items():
            if isinstance(node, (bool, np.bool_)) or not isinstance(node, (int, np.integer)):
                raise ValueError("prescribed_temperature node indices must be integers")
            if not 0 <= node < count:
                raise ValueError(f"prescribed_temperature node {node} is outside the mesh's {count} nodes")
            prescribed[int(node)] = _real(value, "prescribed_temperature value")
        self.prescribed_temperature = MappingProxyType(dict(prescribed))
        self.heat_source_density = heat_source_density
        self._source = self._cell_source(heat_source_density, names, len(cells))

        region_id = np.asarray(mesh.regions)
        refuse_untagged(region_id, "cells")
        stiffness = assembly.assemble_stiffness if self.dimension == 2 else assembly3d.assemble_stiffness_3d
        fixed_cells = np.zeros(len(cells))
        for r, k in self._fixed.items():
            fixed_cells[region_id == names.index(r)] = k
        terms = [sp.csr_array(stiffness(mesh, fixed_cells))]
        for regions in self._groups:
            indicator = np.isin(region_id, [names.index(r) for r in regions]).astype(float)
            terms.append(sp.csr_array(stiffness(mesh, indicator)))
        load = self._load()
        dirichlet = np.array(sorted(prescribed), dtype=int)
        free = np.setdiff1d(np.arange(count), dirichlet)
        if not len(free):
            raise ValueError("every node is prescribed: nothing to solve")
        values = np.array([prescribed[i] for i in dirichlet])
        self.num_nodes, self.free_nodes, self.prescribed_nodes = count, free, dirichlet
        self.prescribed_values = values
        self.operators = tuple(sp.csr_array(K[free][:, free]) for K in terms)
        self.loads = tuple([load[free] - terms[0][free][:, dirichlet] @ values]
                           + [-(K[free][:, dirichlet] @ values) for K in terms[1:]])
        self.inner_product = _assembled(self, self.reference)

    # -- parameters --------------------------------------------------------------------------
    def _cell_source(self, value, names, cells):
        if value is None:
            return np.zeros(cells)
        if isinstance(value, Mapping):
            missing = [r for r in names if r not in value]
            if missing or set(value) - set(names):
                raise ValueError(f"heat_source_density must give every region exactly: missing {missing}, "
                                 f"unknown {sorted(set(value) - set(names))}")
            per_region = np.array([_real(value[r], f"heat_source_density[{r!r}]") for r in names])
            return per_region[np.asarray(self.mesh.regions)]
        if callable(value):
            raise ValueError("heat_source_density takes a scalar or {region: value} in this version")
        return np.full(cells, _real(value, "heat_source_density"))

    def _load(self):
        if self.dimension == 2:
            return np.asarray(assembly.assemble_load(self.mesh, self._source), dtype=float)
        p, t = self.mesh.nodes, self.mesh.tets
        a, b, c, d = (p[t[:, i]] for i in range(4))
        volume = np.abs(np.einsum("ij,ij->i", b - a, np.cross(c - a, d - a)))/6.0
        load = np.zeros(len(p))
        np.add.at(load, t.ravel(), np.repeat(self._source*volume/4.0, 4))
        return load

    def parameter_values(self, *, thermal_conductivity):
        """The parameter vector (Q,) W/(m K) of a {parameter key: value} table or a (Q,) sequence.

        Every value must lie within its (lower, upper) bounds.
        """
        refuse_text("thermal_conductivity", thermal_conductivity)
        if isinstance(thermal_conductivity, Mapping):
            extra = [k for k in thermal_conductivity if k not in self.parameter_keys]
            missing = [k for k in self.parameter_keys if k not in thermal_conductivity]
            if extra or missing:
                raise ValueError(f"thermal_conductivity must give exactly the parameters {list(self.parameter_keys)}"
                                 f" (missing {missing}, unknown {extra})")
            mu = np.array([_real(thermal_conductivity[k], f"thermal_conductivity[{k!r}]")
                           for k in self.parameter_keys])
        else:
            mu = np.asarray(thermal_conductivity, dtype=float)
            if mu.shape != (len(self.parameter_keys),) or not np.all(np.isfinite(mu)):
                raise ValueError(f"thermal_conductivity must be a mapping or {len(self.parameter_keys)} finite "
                                 "values in parameter order")
        low, high = self.bounds[:, 0], self.bounds[:, 1]
        outside = np.flatnonzero((mu < low) | (mu > high))
        if len(outside):
            q = int(outside[0])
            raise ValueError(f"thermal_conductivity[{self.parameter_keys[q]!r}] = {mu[q]} is outside its bounds "
                             f"[{low[q]}, {high[q]}]")
        return mu

    def thermal_conductivity_table(self, *, thermal_conductivity):
        """{region name: W/(m K)} over every region, for the public solvers."""
        mu = self.parameter_values(thermal_conductivity=thermal_conductivity)
        table = dict(self._fixed)
        for regions, value in zip(self._groups, mu):
            for r in regions:
                table[r] = float(value)
        return {r: table[r] for r in self.mesh.region_names}

    def coercivity_lower_bound(self, *, thermal_conductivity):
        """alpha(mu) = min_q mu_q/mu_ref_q (with 1 when fixed regions exist), exact in the X norm."""
        return _alpha(self, self.parameter_values(thermal_conductivity=thermal_conductivity))

    def continuity_upper_bound(self, *, thermal_conductivity):
        """gamma(mu) = max_q mu_q/mu_ref_q (with 1 when fixed regions exist)."""
        ratios = self.parameter_values(thermal_conductivity=thermal_conductivity)/self.reference
        return float(max(ratios.max(), 1.0) if self.has_fixed_regions else ratios.max())

    def free_temperature(self, *, thermal_conductivity):
        """T_h (free nodes,) K: a direct sparse solve of the assembled affine system."""
        return _free_solution(self, self.parameter_values(thermal_conductivity=thermal_conductivity))

    def solve(self, *, thermal_conductivity):
        """The full solve at one parameter table, by the public steady-heat solver (its result unchanged)."""
        table = self.thermal_conductivity_table(thermal_conductivity=thermal_conductivity)
        source = self.heat_source_density
        prescribed = dict(self.prescribed_temperature)
        if self.dimension == 2:
            from .thermal import solve_steady_heat
            return solve_steady_heat(self.mesh, thermal_conductivity=table, prescribed_temperature=prescribed,
                                     heat_source_density=source)
        from .thermal3d import solve_steady_heat_3d
        return solve_steady_heat_3d(self.mesh, thermal_conductivity=table, prescribed_temperature=prescribed,
                                    heat_source_density=source)


def _theta(mu):
    """theta(mu) = (1, mu_1, ..., mu_Q): the weights of ``operators`` and ``loads``."""
    return np.concatenate([[1.0], np.asarray(mu, dtype=float)])


def _assembled(problem, mu):
    """K_ff(mu), the stiffness on the free nodes (SciPy CSR)."""
    theta = _theta(mu)
    out = problem.operators[0]*theta[0]
    for c, A in zip(theta[1:], problem.operators[1:]):
        out = out + A*c
    return sp.csr_array(out)


def _alpha(problem, mu):
    ratios = np.asarray(mu, dtype=float)/problem.reference
    return float(min(ratios.min(), 1.0) if problem.has_fixed_regions else ratios.min())


def _free_solution(problem, mu):
    rhs = sum(c*f for c, f in zip(_theta(mu), problem.loads))
    return splu(sp.csc_matrix(_assembled(problem, mu))).solve(rhs)


def _full_temperature(problem, free_values):
    """(N,) K: ``free_values`` on the free nodes and the prescribed temperatures."""
    out = np.empty(problem.num_nodes)
    out[problem.free_nodes] = free_values
    out[problem.prescribed_nodes] = problem.prescribed_values
    return out


class _XBasis:
    """Columns orthonormal in the X inner product, with X times them kept for projections."""

    def __init__(self, X, size):
        self.X = X
        self.V = np.zeros((size, 0))
        self.XV = np.zeros((size, 0))

    def coefficients(self, v):
        """(c, residual, norm before, norm after): v = V c + residual, X-orthogonalized twice."""
        c = np.zeros(self.V.shape[1])
        w = np.array(v, dtype=float)
        before = np.sqrt(max(w @ (self.X @ w), 0.0))
        for _ in range(2):
            step = self.XV.T @ w
            w = w - self.V @ step
            c += step
        after = np.sqrt(max(w @ (self.X @ w), 0.0))
        return c, w, before, after

    def append(self, w, norm):
        w = w/norm
        self.V = np.column_stack([self.V, w])
        self.XV = np.column_stack([self.XV, self.X @ w])


class ReducedSteadyHeat:
    """A reduced-basis model of an ``AffineSteadyHeat`` (returned by ``reduce_steady_heat``).

    basis_size; basis (free nodes, n), X-orthonormal; method; greedy_parameters (the
    training rows chosen, greedy) and greedy_bounds (the largest relative error bound on
    the training set before each addition, and after the last); singular_values (the X
    POD singular values of the training snapshots, pod). ``solve`` and ``check`` take
    ``thermal_conductivity`` as ``AffineSteadyHeat.parameter_values`` does.
    """

    def __init__(self, problem, rows, method, tolerance, limit):
        self.problem, self.method = problem, method
        self._xb = _XBasis(problem.inner_product, len(problem.free_nodes))
        self._representers = _XBasis(problem.inner_product, len(problem.free_nodes))
        self._lu = splu(sp.csc_matrix(problem.inner_product))
        # Riesz representers = W @ _coef (W: the X-orthonormal _representers columns). Column order:
        # the Q+1 load representers X^-1 F_q, then per basis column n the Q+1 operators' X^-1 A_q v_n.
        self._coef = np.zeros((0, 0))
        for f in problem.loads:
            self._add_representer(self._lu.solve(f))
        self.greedy_parameters, self.greedy_bounds, self.singular_values = [], [], None
        self._reduced = None
        self._refresh()
        if method == "greedy":
            self._greedy(rows, tolerance, limit)
        else:
            self._pod(rows, tolerance, limit)
        self.greedy_parameters = tuple(self.greedy_parameters)
        self.greedy_bounds = tuple(self.greedy_bounds)

    def _greedy(self, rows, tolerance, limit):
        while True:
            bounds = np.array([self._online(mu)[1] for mu in rows])
            worst = int(np.argmax(bounds))
            self.greedy_bounds.append(float(bounds[worst]))
            if bounds[worst] <= tolerance or self.basis_size >= limit:
                return
            if not self._extend(_free_solution(self.problem, rows[worst])):
                return
            self.greedy_parameters.append(MappingProxyType(dict(zip(self.problem.parameter_keys,
                                                                    map(float, rows[worst])))))

    def _pod(self, rows, tolerance, limit):
        # X-orthonormal QR of the snapshots (Gram-Schmidt twice; a snapshot with less than 1e-10 of its
        # X norm outside the span so far adds no column), then the SVD of the small R. Unlike the
        # eigenvalues of the snapshot Gram matrix, whose rounding is about sqrt(eps) times the largest
        # singular value, these singular values carry rounding of order eps times the largest.
        snapshots = _XBasis(self.problem.inner_product, len(self.problem.free_nodes))
        R = np.zeros((0, len(rows)))
        for j, mu in enumerate(rows):
            c, w, before, after = snapshots.coefficients(_free_solution(self.problem, mu))
            if before > 0 and after > _DEPENDENT*before:
                snapshots.append(w, after)
                R = np.vstack([R, np.zeros(len(rows))])
                c = np.concatenate([c, [after]])
            R[:len(c), j] = c
        if not len(R):
            self.singular_values = np.zeros(0)
            return
        left, singular, _ = np.linalg.svd(R, full_matrices=False)
        self.singular_values = singular
        keep = min(int(np.sum(singular > tolerance*singular[0])) if singular[0] > 0 else 0, limit)
        for i in range(keep):
            if not self._extend(snapshots.V @ left[:, i]):
                return

    @property
    def basis(self):
        return self._xb.V

    @property
    def basis_size(self):
        return self._xb.V.shape[1]

    def _add_representer(self, r):
        c, w, before, after = self._representers.coefficients(r)
        rows = self._representers.V.shape[1]
        if before > 0 and after > _DEPENDENT*before:
            self._representers.append(w, after)
            c = np.concatenate([c, [after]])
        new_rows = self._representers.V.shape[1]
        coef = np.zeros((new_rows, self._coef.shape[1] + 1))
        coef[:rows, :self._coef.shape[1]] = self._coef
        coef[:len(c), -1] = c
        self._coef = coef

    def _extend(self, v):
        """X-orthogonalize v against the basis and append it with its Riesz representers.

        False (nothing appended) when less than 1e-10 of its X norm remains.
        """
        _, w, before, after = self._xb.coefficients(v)
        if not before > 0 or after <= _DEPENDENT*before:
            return False
        self._xb.append(w, after)
        new = self._xb.V[:, -1]
        for A in self.problem.operators:
            self._add_representer(self._lu.solve(A @ new))
        self._refresh()
        return True

    def _refresh(self):
        V = self._xb.V
        self._reduced = (np.array([V.T @ (A @ V) for A in self.problem.operators]),
                         np.array([V.T @ f for f in self.problem.loads]))

    def _online(self, mu):
        theta = _theta(mu)
        A, F = self._reduced
        n = self.basis_size
        if n:
            c = np.linalg.solve(np.tensordot(theta, A, 1), theta @ F)
        else:
            c = np.zeros(0)
        # residual representer = sum_q theta_q xi_q - sum_q theta_q sum_n c_n eta_{q,n}
        # columns: the Q+1 load representers, then per basis column n the Q+1 operator ones
        weights = np.concatenate([theta, -np.outer(c, theta).ravel()])
        dual = float(np.linalg.norm(self._coef @ weights))
        alpha = _alpha(self.problem, mu)
        norm = float(np.linalg.norm(c))
        bound = dual/alpha
        relative = bound/norm if norm > 0 else np.inf
        return c, relative, alpha, bound

    def solve(self, *, thermal_conductivity):
        """The online solve: a ``ReducedSteadyHeatSolution`` at one parameter table."""
        mu = self.problem.parameter_values(thermal_conductivity=thermal_conductivity)
        c, relative, alpha, _ = self._online(mu)
        temperature = _full_temperature(self.problem, self._xb.V @ c)
        table = MappingProxyType(dict(zip(self.problem.parameter_keys, map(float, mu))))
        return ReducedSteadyHeatSolution(temperature=temperature, coefficients=c, thermal_conductivity=table,
                                         relative_error_bound=float(relative), coercivity_lower_bound=alpha)

    def relative_error_bounds(self, training):
        """The relative error bound at each row of a training set (no full solves)."""
        return np.array([self._online(mu)[1] for mu in _training(self.problem, training)])

    def check(self, *, thermal_conductivity):
        """Run the full (direct) solve and compare: a ``ReducedBasisCheck``."""
        mu = self.problem.parameter_values(thermal_conductivity=thermal_conductivity)
        c, relative, _, bound = self._online(mu)
        exact = _free_solution(self.problem, mu)
        error = exact - self._xb.V @ c
        X = self.problem.inner_product
        e = float(np.sqrt(max(error @ (X @ error), 0.0)))
        u = float(np.sqrt(max(exact @ (X @ exact), 0.0)))
        full = _full_temperature(self.problem, exact)
        reduced = _full_temperature(self.problem, self._xb.V @ c)
        return ReducedBasisCheck(relative_error=e/u if u > 0 else (0.0 if e == 0 else np.inf),
                                 relative_error_bound=float(relative),
                                 effectivity=bound/e if e > 0 else float("nan"),
                                 maximum_temperature_difference=float(np.max(np.abs(full - reduced))),
                                 temperature=full)


def _training(problem, training):
    if isinstance(training, np.ndarray) and training.ndim == 2:
        rows = list(training)
    elif isinstance(training, (Sequence, np.ndarray)) and not isinstance(training, (str, bytes)):
        rows = list(training)
    else:
        raise ValueError("training must be a sequence of parameter tables or an (M, Q) array")
    if not rows:
        raise ValueError("training is empty")
    return np.array([problem.parameter_values(thermal_conductivity=row) for row in rows])


def reduce_steady_heat(problem, training, *, method="greedy", relative_tolerance=1e-4, iteration_limit=50):
    """Build a ``ReducedSteadyHeat`` of an ``AffineSteadyHeat`` from a training set.

    training: parameter tables ({parameter key: W/(m K)}) or an (M, Q) array in the order of
        ``problem.parameter_keys``, all within the bounds.
    method "greedy" (weak greedy): start from no basis, and while the largest relative error
        bound over the training set exceeds relative_tolerance and fewer than iteration_limit
        columns are kept, solve the full problem at the training row with the largest bound and
        add it, X-orthogonalized. A row whose solution is already in the span (less than 1e-10 of
        its norm remains) ends the loop. greedy_bounds records the largest bound before each
        addition and the final one.
    method "pod": solve the full problem at every training row and keep the X-orthonormal POD
        modes whose singular value exceeds relative_tolerance times the largest, at most
        iteration_limit of them. The modes and singular values come from an X-orthonormal QR of the
        snapshots (a snapshot with less than 1e-10 of its X norm outside the span of the earlier ones
        adds no column) and the SVD of its R; singular_values has one value per column of that QR.
    relative_tolerance in (0, 1]; iteration_limit is the most basis columns (>= 1).
    """
    if not isinstance(problem, AffineSteadyHeat):
        raise TypeError("problem must be an AffineSteadyHeat")
    refuse_text("relative_tolerance", relative_tolerance)
    refuse_text("iteration_limit", iteration_limit)
    tol = _real(relative_tolerance, "relative_tolerance")
    if not 0 < tol <= 1:
        raise ValueError("relative_tolerance must lie in (0, 1]")
    if isinstance(iteration_limit, (bool, np.bool_)) or not isinstance(iteration_limit, (int, np.integer)) \
            or iteration_limit < 1:
        raise ValueError("iteration_limit must be an integer >= 1")
    if method not in ("greedy", "pod"):
        raise ValueError("method must be 'greedy' or 'pod'")
    return ReducedSteadyHeat(problem, _training(problem, training), method, tol, int(iteration_limit))
