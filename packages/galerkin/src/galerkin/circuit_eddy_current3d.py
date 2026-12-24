# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Lumped circuits coupled to 3D transient eddy currents on lowest-order Nedelec tetrahedra.

Internal module, consistent units (SI here), like the engine galerkin.transient_eddy_current3d whose field model it
takes: the modified vector potential A with E = -dA/dt - sum_k v_k grad phi0_k, the tree-cotree gauge, linear
materials. The circuit is a galerkin.circuit_eddy_current.Circuit and the time loop is that module's. Its FieldBranch
elements are

- stranded coils:   v = d(b^T A)/dt, b the load of the coil's current density per ampere;
- solid conductors: i = G v - q^T dA/dt, q = -M_sigma d, G = d^T M_sigma d, d the edge values of grad phi0.

A step solves K + c M_sigma on the cotree edges. The factorization for backward Euler, c = 1/dt, is always kept; that
for BDF2, c = 1.5/dt, is kept too or replaced by conjugate gradients preconditioned with the first one. The trial step
of the interruption rule, c = 100/dt, is always solved that way, so no circuit needs a third factorization.

The gradients in the conductors, which K does not see, are checked by themselves after every solve and solved for by
themselves where c M_sigma is too small for the factorization to hold them (_Gradients).

A mesh with a hole (a void shaped like a ring) makes that matrix singular. A coil whose current goes through the hole is
refused before anything is factorized; other problems on such a mesh are solved (galerkin._mesh_holes3d).
See docs/packages/galerkin/circuit_eddy_current_3d.md. NumPy and SciPy only.
"""
from __future__ import annotations

import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import LinearOperator, cg, splu

from . import _mesh_holes3d
from . import circuit_eddy_current as _circuit
from . import transient_eddy_current3d as _engine
from ._coincident_faces3d import warn_coincident_boundary_faces
from ._magnetostatics3d_common import check_driven_metal, current_load, curls, reluctivity, region_mask, wall_faces
from ._magnetostatics3d_common import gauge as _gauge
from .core.backend import is_live
from .core.checks import readonly_copy, real_array
from .core.solve import spd_factor
from .core.spaces import EdgeSpace3D
from .core.tets import tet_gradients
from .eddy_current3d import Conductor, StrandedCoil
from .edge3d import assemble_curlcurl_3d, assemble_edge_mass_3d
from .magnetostatics3d import compatibility_residual, conduction_current_density
from .mesh3d import Mesh3D

__all__ = ["CircuitEddyCurrent3DResult", "CircuitFieldSolveError", "ConductorPotentialWarning", "solve_circuit_eddy_current_3d"]

_FACTORIZATIONS = ("two", "one")
#: conjugate gradients: relative residual and most iterations, for BDF2 (at most 12 needed: the spectrum lies in
#: [1, 1.5]) and for the trial step of the interruption rule (spectrum in [1, 100])
_BDF2 = (1e-12, 60)
_TRIAL = (1e-10, 500)
#: the most the gradient part of a solution may miss, of the largest term it is summed from (_Gradients)
_GRADIENT = 1e-10
#: and what of a coil's load at a node is rounding, of the largest sum of its terms at one
_ROUNDING = 1e-10
#: the rounding of a product of the matrix and a solution, in units of the sum of its terms
_PRODUCT = 8
#: the rounding of the vector potential over the largest flux density above which the flux density is not given without a word
_FLUX_ROUNDING = 1e-6
#: and of the terms the vector potential is summed from, over the potential
_SUM_ROUNDING = 1e-9
#: test hooks for the registered injection checks (never set outside tests)
INJECT = {"coil_reaction": 1.0, "conductance": 1.0, "iterations": None, "unchecked": False, "trial_factorized": False,
          "holes": True, "residual": True, "local_scale": False}


class CircuitFieldSolveError(ValueError):
    """The field system of a step could not be solved to its tolerance."""


@dataclass(frozen=True, eq=False)
class CircuitEddyCurrent3DResult:
    """A 3D transient eddy-current solve coupled to a circuit; index 0 is the state before the sources act.

    time (S+1,) s; vector_potential (S+1, E) edge dofs of A in Wb; electric_field (S+1, E) edge dofs of E in V;
    magnetic_flux_density (S+1, T, 3) T per tetrahedron. Per element of the circuit, dicts of (S+1,): current A,
    electric_potential V, electric_power W absorbed; node_electric_potential {node: V}; flux_linkage {coil: Wb};
    stored_energy {inductor or capacitor: J}. joule_power (S+1,) W, int sigma |E|^2 of every conducting body, with or
    without a branch; magnetic_energy (S+1,) J, 1/2 a^T K a; numerical_dissipation (S+1,) J per step, conducting,
    state_change_count and backward_euler_step as in galerkin.circuit_eddy_current. factorization_count: sparse LU
    factorizations made; iteration_count: the most conjugate-gradient iterations of one solve (0: none).
    mesh, space, gauge: for post-processing. Arrays are read-only.
    """
    mesh: Mesh3D
    space: EdgeSpace3D
    gauge: object
    time: np.ndarray
    vector_potential: np.ndarray
    electric_field: np.ndarray
    magnetic_flux_density: np.ndarray
    current: Mapping
    electric_potential: Mapping
    node_electric_potential: Mapping
    flux_linkage: Mapping
    electric_power: Mapping
    stored_energy: Mapping
    joule_power: np.ndarray
    magnetic_energy: np.ndarray
    numerical_dissipation: np.ndarray
    conducting: Mapping
    state_change_count: Mapping
    backward_euler_step: np.ndarray
    factorization_count: int
    iteration_count: int


# -- the field -----------------------------------------------------------------------------------------------------

def _checked(matrix, x, b, c, corrected=False):
    """x if matrix @ x = b to the residual limit of galerkin._mesh_holes3d. A solution ``corrected`` by a gradient may miss it by
    the rounding of ``matrix @ x`` besides: the gradient has no curl, but one far larger than the rest is rounded there."""
    if not INJECT["residual"]:
        return x
    if corrected and np.all(np.isfinite(x)):
        left, size = np.linalg.norm(matrix @ x - b, axis=0), np.linalg.norm(b, axis=0)
        rounding = _PRODUCT*np.finfo(float).eps*np.linalg.norm(abs(matrix) @ np.abs(x), axis=0)
        if np.all(left <= _mesh_holes3d.RESIDUAL*size + rounding):
            return x
    return _mesh_holes3d.checked(matrix, x, b, CircuitFieldSolveError,
                                 f"the field system of the step coefficient {c:.6g} 1/s")


class ConductorPotentialWarning(UserWarning):
    """The electric field in a conductor, or the flux density beside a potential that is almost only a gradient there, could not
    be computed to its digits."""


def _warn_rounding(potential, summed, curl, density):
    """Say when the rounding of the terms that the ``potential`` is summed from (``summed``, on the edges of each tetrahedron, as
    ``curl``) reaches the potential or the flux ``density``."""
    eps = np.finfo(float).eps
    largest, field = np.max(np.abs(potential), initial=0.0), np.max(np.abs(density), initial=0.0)
    lost = eps*np.max(summed, initial=0.0)
    if lost > _SUM_ROUNDING*largest:
        warnings.warn(
            f"the fields of the branches nearly cancel, as those of coils that lead each other's current back beside a poor conductor: "
            f"their rounding is {lost/largest if largest else np.inf:.1g} of the vector potential, and the potential, the electric "
            "field, the voltages and the Joule power can be wrong by up to a thousand times that. Give coils in series as one coil "
            "with the sum of their current densities", ConductorPotentialWarning, stacklevel=3)
    rounding = eps*np.max(np.einsum("te,ted->td", summed, np.abs(curl)), initial=0.0)
    if rounding > _FLUX_ROUNDING*field:
        warnings.warn(
            f"the vector potential is almost only a gradient in the conductors, as after long steps under a voltage, and its rounding is "
            f"{rounding/field if field else np.inf:.1g} of the largest flux density: the flux density and the magnetic energy "
            "can be wrong by up to a thousand times that. Take shorter steps, or conductors of one conductivity",
            ConductorPotentialWarning, stacklevel=3)


class _Gradients:
    """The part of the edge values that only ``c M`` determines: gradients inside the conductors.

    A gradient that is 0 on the held edges has no curl, so ``K`` times it is 0 and the equation ``(K + c M) a = b`` tested with
    it reads ``c G^T M a = G^T b``. Where ``c M`` is smaller than the rounding of ``K`` the solve of the whole matrix leaves
    this part to rounding. ``corrected`` measures it without ``K`` and, where it is off, solves for it alone: a potential
    problem on the conductors' nodes, with one factor for every ``c``."""

    def __init__(self, space, mass, free):
        held = np.setdiff1d(np.arange(space.num_edges), free)
        n = space.mesh.num_nodes
        ends = space.edges[held]
        _, group = connected_components(sp.coo_array((np.ones(len(held)), (ends[:, 0], ends[:, 1])), shape=(n, n)), directed=False)
        count, rows = int(group.max()) + 1, np.arange(len(free))
        start, end = group[space.edges[free, 0]], group[space.edges[free, 1]]
        gradient = sp.coo_array((np.r_[np.ones(len(free)), -np.ones(len(free))], (np.r_[rows, rows], np.r_[end, start])),
                                shape=(len(free), count)).tocsr()
        gradient.sum_duplicates()
        gradient.eliminate_zeros()
        block = mass[free][:, free]
        conductance = (gradient.T @ block @ gradient).tocsr()
        used = np.flatnonzero(conductance.diagonal() > 0)
        _, part = connected_components(conductance[used][:, used], directed=False)
        # A potential is free up to one constant per part. The group left out is the one of the largest conductance: its net
        # current is what the others leave, and beside its own terms that of a poor conductor in the part would not be seen.
        order = np.argsort(-conductance.diagonal()[used], kind="stable")
        _, first = np.unique(part[order], return_index=True)
        self.kept = np.delete(used, order[first])
        self.gradient = gradient[:, self.kept]
        self.block, self.size = block, abs(block)
        self.test, self.test_size = self.gradient.T.tocsr(), abs(self.gradient).T.tocsr()
        self.matrix, self.lu = conductance[self.kept][:, self.kept].tocsc(), None
        self.unresolved = 0.0

    def _left(self, c, x, load):
        """``G^T b - c G^T M x`` and the largest share it has, at a node, of the terms it is summed from there. By node,
        since a poor conductor beside a good one is as wrong as it would be alone."""
        left = load - c*(self.test @ (self.block @ x))
        size = c*(self.test_size @ (self.size @ np.abs(x))) + np.abs(load)
        return left, float(np.max(np.abs(left)/np.maximum(size, np.finfo(float).tiny)))

    def corrected(self, c, x, load):
        """``x`` with the gradients in the conductors that ``load``, ``G^T b``, asks for; ``x`` itself where it has them."""
        if not len(self.kept) or not np.all(np.isfinite(x)):
            return x
        for _ in range(4):
            left, share = self._left(c, x, load)
            if share <= _GRADIENT:
                return x
            if self.lu is None:
                self.lu = spd_factor(splu, self.matrix)
            x = x + self.gradient @ (self.lu.solve(left)/c)
        self.unresolved = max(self.unresolved, self._left(c, x, load)[1])
        return x


class _Factorized:
    """Checked solves with a sparse LU of the symmetric positive definite matrix."""

    def __init__(self, matrix, c, gradients):
        self.matrix, self.c, self.gradients = matrix, c, gradients
        self.lu = spd_factor(splu, matrix.tocsc())

    def solve(self, b, gradient_load):
        """``gradient_load``: ``G^T b`` without the terms that are 0 but for rounding (``_Gradients``)."""
        solved = self.lu.solve(b)
        x = self.gradients.corrected(self.c, solved, gradient_load)
        return _checked(self.matrix, x, b, self.c, x is not solved)


class _Preconditioned:
    """Solves with one step matrix by conjugate gradients, preconditioned with the factorization of another."""

    def __init__(self, matrix, factorization, c, control, field):
        self.matrix, self.c, self.field, self.gradients = matrix, c, field, field.gradients
        self.tolerance, self.limit = control
        self.preconditioner = LinearOperator(matrix.shape, factorization.solve)

    def solve(self, b, gradient_load):
        if b.ndim == 2:
            return np.stack([self.solve(v, g) for v, g in zip(b.T, gradient_load.T)], axis=1)
        if not np.any(b):
            return np.zeros(len(b))
        count = 0

        def counted(_):
            nonlocal count
            count += 1
        limit = INJECT["iterations"] or self.limit
        x, failed = cg(self.matrix, b, rtol=self.tolerance, atol=0.0, maxiter=limit, M=self.preconditioner,
                       callback=counted)
        self.field.iterations = max(self.field.iterations, count)
        if (failed or not np.all(np.isfinite(x))) and not INJECT["unchecked"]:
            left = np.linalg.norm(b - self.matrix @ x)/np.linalg.norm(b)
            raise CircuitFieldSolveError(
                f"the conjugate gradients of the step coefficient {self.c:.6g} 1/s stopped after {count} iterations at "
                f"a relative residual of {left:.3g} (needed: {self.tolerance:g}); use factorizations='two', a "
                "different step, or a mesh without extreme element sizes")
        solved, x = x, self.gradients.corrected(self.c, x, gradient_load)
        return x if INJECT["unchecked"] else _checked(self.matrix, x, b, self.c, x is not solved)


class _Field3D(_circuit.FixedField):
    """The edge field: ``free`` are the cotree edges; tree edges are held at 0, wall edges at their values."""

    def __init__(self, stiffness, mass, cotree, load, scale, held, base, factorizations, reaction, gradients, coil):
        super().__init__(stiffness, mass, cotree, load, scale, 1.0, held)
        self.reaction, self.gradients, self.summed = reaction, gradients, np.zeros(stiffness.shape[0])
        # The current of a stranded coil flows outside the conductors: what its load has of their gradients is rounding, but
        # where the coil runs from one flux wall to another and the conductors between these walls lead its current back.
        drive = reaction*load[cotree]
        self.gradient_response = gradients.test @ drive
        terms = np.max(gradients.test_size @ np.abs(drive), axis=0, initial=0.0)
        self.gradient_response[coil & (np.abs(self.gradient_response) <= _ROUNDING*terms)] = 0.0
        self.base, self.factorizations = base, factorizations
        self.factorized = self.iterations = 0

    def _factor(self, c):
        if c not in self.factors:
            matrix = (self.stiffness + c*self.mass).tocsr()
            block = matrix[self.free][:, self.free]
            if not np.all(np.isfinite(block.data)):
                raise ValueError("transient eddy-current step matrix exceeds floating-point range")
            trial = c > 2*self.base
            if c == self.base or (INJECT["trial_factorized"] if trial else self.factorizations == "two"):
                try:
                    solver = _Factorized(block, c, self.gradients)
                except RuntimeError:
                    raise ValueError("the cotree block is singular: the domain is not topologically trivial") from None
                self.factorized += 1
            else:
                solver = _Preconditioned(block, self._factor(self.base).lu.lu, c, _TRIAL if trial else _BDF2, self)
            response = solver.solve(np.ascontiguousarray(self.reaction*self.load[self.free]), self.gradient_response)
            if not np.all(np.isfinite(response)):
                raise ValueError("the cotree block is singular: the domain is not topologically trivial")
            self.factors[c] = SimpleNamespace(kc=matrix, lu=solver, response=response)
        return self.factors[c]

    def begin(self, c, k, t, history):
        factor = self._factor(c)
        start = np.zeros(self.size)
        start[self.walls] = self.held(t, self.walls)
        driven = self.mass @ history
        load = self.gradients.test @ (driven - c*(self.mass @ start))[self.free]          # K start is 0 against gradients
        start[self.free] = factor.lu.solve((driven - factor.kc @ start)[self.free], load)
        return start, self.scale*(self.load.T @ (c*start - history))

    def finish(self, c, start, k, drive):
        # what the potential is summed from: coils that lead each other back have responses that cancel
        terms = np.abs(start)
        terms[self.free] += np.abs(self._factor(c).response) @ np.abs(drive)
        self.summed = np.maximum(self.summed, terms)
        return super().finish(c, start, k, drive)


# -- inputs --------------------------------------------------------------------------------------------------------

def _named(value, name, kind):
    if value is None:
        return {}
    if not isinstance(value, Mapping) or not all(isinstance(k, str) and isinstance(v, kind)
                                                 for k, v in value.items()):
        raise TypeError(f"{name} must map names to galerkin.eddy_current3d.{kind.__name__} entries")
    return dict(value)


def _coil_loads(space, coils, gauge, conducting):
    loads = {}
    for name, coil in coils.items():
        density = real_array(coil.current_density, f"current_density of {name!r}")
        if density.shape != (space.mesh.num_tets, 3):
            raise ValueError(f"current_density of {name!r} must have shape ({space.mesh.num_tets}, 3)")
        if np.abs(density[conducting]).max(initial=0.0) > 1e-9*np.abs(density).max(initial=0.0):
            raise ValueError(f"current_density of {name!r} must vanish where sigma > 0")
        _engine.refuse_text_value(f"resistance of {name!r}", coil.resistance)
        if float(real_array(coil.resistance, f"resistance of {name!r}")) != 0.0:
            raise ValueError(f"the coil {name!r} has a resistance; put a Resistor in series with its FieldBranch "
                             "instead")
        loads[name] = current_load(space, density)[:, 0]
        left = compatibility_residual(gauge, loads[name])
        if left > 1e-10:
            raise ValueError(f"current_density of {name!r} is not divergence free on the mesh (compatibility "
                             f"{left:.2e}); galerkin.magnetostatics3d.curl_current_density gives one that is")
    return loads


def _regular_edges(space, gauge, conducting, loads):
    """The cotree edges less one per hole through the mesh; refuses a coil whose current goes through a hole."""
    if not INJECT["holes"]:
        return gauge.cotree_edges
    local = (lambda load, fields: np.abs(load) @ np.abs(fields)) if INJECT["local_scale"] else None
    return _mesh_holes3d.regular_edges(space, gauge, {f"the coil {name!r}": load for name, load in loads.items()},
                                       conducting=conducting, measure=local)


def _conductor_potentials(mesh, conductors, sigma, wall_nodes, walls):
    potentials, driven, owner = {}, {}, np.full(mesh.num_nodes, -1)
    names = list(conductors)
    for k, (name, conductor) in enumerate(conductors.items()):
        mask = region_mask(mesh, conductor.regions)
        if not np.all(sigma[mask] > 0):
            raise ValueError(f"the conductor {name!r} has tetrahedra with zero conductivity")
        nodes = np.unique(mesh.tets[mask])
        shared = owner[nodes][owner[nodes] >= 0]
        if len(shared):
            raise ValueError(f"the conductors {names[shared[0]]!r} and {name!r} share {len(shared)} nodes: they are "
                             "one body, whose conductance is no longer one number per conductor; join them into one "
                             "Conductor or leave a gap of at least one element")
        owner[nodes] = k
        for faces in conductor.terminals:
            if not np.isin(np.unique(np.asarray(faces, dtype=int)), wall_nodes).all():
                raise ValueError(f"the terminals of the conductor {name!r} must lie on flux walls")
        driven[f"the conductor {name!r}"] = (mask, conductor.terminals)
        _, info = conduction_current_density(mesh, conductor.regions, current=1.0, terminals=conductor.terminals)
        potentials[name] = info["potential"]
    if driven:
        check_driven_metal(mesh, sigma, walls, driven)
    return potentials


# -- the solve -----------------------------------------------------------------------------------------------------

def solve_circuit_eddy_current_3d(mesh: Mesh3D, *, time, circuit, coils=None, conductors=None,
                                  electrical_conductivity=0.0, relative_permeability=1.0, flux_walls=(),
                                  wall_vector_potential=None, time_integration="bdf2", factorizations="two",
                                  tree="bfs", space: EdgeSpace3D | None = None) -> CircuitEddyCurrent3DResult:
    """3D transient eddy currents coupled to a circuit, from rest; returns a CircuitEddyCurrent3DResult.

    time: (S+1,) instants in s, uniform; Switch instants lie on it. Compare the period 2 pi sqrt(L C) of a capacitor
        and the coils with the step before trusting a ripple.
    circuit: a galerkin.circuit_eddy_current.Circuit whose FieldBranch elements name every coil and conductor once.
    coils: {name: galerkin.eddy_current3d.StrandedCoil}: a divergence-free current density per ampere where sigma = 0.
        Its own resistance must be 0: put a Resistor in series.
    conductors: {name: galerkin.eddy_current3d.Conductor}: regions and two terminals on flux walls. Conductors that
        share a node are refused. Conducting bodies that are not named carry eddy currents and need no branch.
    electrical_conductivity, relative_permeability, flux_walls, wall_vector_potential, tree, space: as in
        galerkin.transient_eddy_current3d.solve_transient_eddy_current_3d.
    time_integration: "bdf2" (one backward-Euler step, then BDF2; the default) or "backward_euler".
    factorizations: "two" (the default) keeps a sparse LU for backward Euler and one for BDF2. "one" keeps only the
        first and takes about ten solves with it per BDF2 step.
    """
    if not isinstance(mesh, Mesh3D):
        raise TypeError("mesh must be a galerkin Mesh3D")
    _engine.refuse_text_value("time", time)
    warn_coincident_boundary_faces(mesh)
    if is_live(time):
        raise TypeError("time: galerkin.circuit_eddy_current3d takes NumPy values only")
    t, dt = _circuit.checked_times(time)
    scheme = _engine.scheme_name(time_integration)
    if not isinstance(factorizations, str) or factorizations not in _FACTORIZATIONS:
        raise ValueError(f"factorizations must be one of {_FACTORIZATIONS}, not {factorizations!r}")
    sigma = _engine.checked_conductivity(mesh, electrical_conductivity)
    _engine.refuse_text_value("relative_permeability", relative_permeability)
    _, nu = reluctivity(mesh, relative_permeability)
    if wall_vector_potential is not None and not callable(wall_vector_potential):
        raise TypeError("wall_vector_potential must be a callable (points, t) -> (P, 3), or None")
    coils, conductors = _named(coils, "coils", StrandedCoil), _named(conductors, "conductors", Conductor)
    both = sorted(set(coils) & set(conductors))
    if both:
        raise ValueError(f"{both} name both a coil and a conductor")
    _circuit.check_branches(circuit, list(coils) + list(conductors))

    space = space or EdgeSpace3D(mesh)
    walls = wall_faces(mesh, flux_walls)
    conducting = sigma > 0
    merged = np.unique(space.tet_edges[conducting]) if conducting.any() else None
    gauge = _gauge(space, walls, tree, merged_edges=merged)
    wall_edges = gauge.wall_edges
    wall_nodes = np.unique(walls) if len(wall_edges) else np.zeros(0, dtype=int)
    stiffness = assemble_curlcurl_3d(space, nu).tocsr()
    mass = assemble_edge_mass_3d(space, sigma).tocsr()
    loads = _coil_loads(space, coils, gauge, conducting)
    edges = _regular_edges(space, gauge, conducting, loads)
    branches = {name: _circuit.Branch(load, 1.0) for name, load in loads.items()}
    gradients = {}
    for name, phi in _conductor_potentials(mesh, conductors, sigma, wall_nodes, walls).items():
        d = gradients[name] = phi[space.edges[:, 1]] - phi[space.edges[:, 0]]
        branches[name] = _circuit.Branch(-(mass @ d), 1.0, INJECT["conductance"]*float(d @ (mass @ d)))

    gradient_part = _Gradients(space, mass, edges)

    def held(at, edges):
        values = np.zeros(space.num_edges)
        if wall_vector_potential is not None and len(wall_edges):
            values[wall_edges] = _engine.wall_dof_values(space, wall_edges, wall_vector_potential, at)
        return values[edges]
    reaction = np.array([INJECT["coil_reaction"] if e.name in coils else 1.0
                         for e in circuit.elements if isinstance(e, _circuit.FieldBranch)])
    system = _circuit.CircuitSystem(circuit, branches, lambda load, scale: _Field3D(
        stiffness, mass, edges, load, scale, held, 1.0/dt, factorizations, reaction, gradient_part,
        np.array([e.name in coils for e in circuit.elements if isinstance(e, _circuit.FieldBranch)])))
    a, rate, x, volts, amps, record = _circuit.march_circuit(system, t, dt, scheme)

    if gradient_part.unresolved > _GRADIENT:
        warnings.warn(f"the electric field in the conductors is only good to about {gradient_part.unresolved:.2g} of itself, and the "
                      "vector potential and the Joule power with it: their conductivity spans too many decades, or the mesh has "
                      "extreme element sizes",
                      ConductorPotentialWarning, stacklevel=2)

    e = -rate
    for name, d in gradients.items():
        e -= np.outer(volts[name], d)
    joule = np.einsum("se,se->s", e, (mass @ e.T).T)
    energy = 0.5*np.einsum("se,se->s", a, (stiffness @ a.T).T)
    g, _ = tet_gradients(mesh)
    curl = curls(g, space.signs)
    density = np.einsum("ste,ted->std", a[:, space.tet_edges], curl)
    _warn_rounding(a, system.model.summed[space.tet_edges], curl, density)
    return CircuitEddyCurrent3DResult(
        mesh=mesh, space=space, gauge=gauge, time=readonly_copy(t), vector_potential=readonly_copy(a),
        electric_field=readonly_copy(e), magnetic_flux_density=readonly_copy(density), joule_power=readonly_copy(joule),
        magnetic_energy=readonly_copy(energy), factorization_count=system.model.factorized,
        iteration_count=system.model.iterations,
        **_circuit.circuit_fields(system, t, a, x, volts, amps, record, joule, energy))
