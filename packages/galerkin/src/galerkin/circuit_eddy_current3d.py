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
themselves where c M_sigma is too small for the factorization to hold them (galerkin._conductor_gradients).

A mesh with a hole (a void shaped like a ring) makes that matrix singular. A coil whose current goes through the hole is
refused before anything is factorized; other problems on such a mesh are solved (galerkin._mesh_holes3d).
See docs/packages/galerkin/circuit_eddy_current_3d.md. NumPy and SciPy only.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np
from scipy.linalg import null_space
from scipy.sparse.linalg import LinearOperator, cg
from .core.solve import splu

from . import _conductor_gradients, _mesh_holes3d, _return_path
from . import circuit_eddy_current as _circuit
from . import transient_eddy_current3d as _engine
from ._coincident_faces3d import warn_coincident_boundary_faces
from ._conductor_gradients import ConductorPotentialWarning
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
from .transient_eddy_current import signal_function

__all__ = ["CircuitEddyCurrent3DResult", "CircuitFieldSolveError", "ConductorPotentialWarning", "solve_circuit_eddy_current_3d"]

_FACTORIZATIONS = ("two", "one")
#: conjugate gradients: relative residual and most iterations, for BDF2 (at most 12 needed: the spectrum lies in
#: [1, 1.5]) and for the trial step of the interruption rule (spectrum in [1, 100])
_BDF2 = (1e-12, 60)
_TRIAL = (1e-10, 500)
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
    without a branch; magnetic_energy (S+1,) J, 1/2 int nu |B|^2; numerical_dissipation (S+1,) J per step, conducting,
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
    """x if matrix @ x = b to the residual limit of galerkin._mesh_holes3d, or, where x is ``corrected`` by a gradient, of
    galerkin._conductor_gradients.residual_share."""
    if not INJECT["residual"] or corrected and _conductor_gradients.residual_share(matrix, x, b) <= 1:
        return x
    return _mesh_holes3d.checked(matrix, x, b, CircuitFieldSolveError,
                                 f"the field system of the step coefficient {c:.6g} 1/s")


class _Factorized:
    """Checked solves with a sparse LU of the symmetric positive definite matrix."""

    def __init__(self, matrix, c, gradients):
        self.matrix, self.c, self.gradients = matrix, c, gradients
        self.lu = spd_factor(splu, matrix.tocsc())

    def solve(self, b, gradient_load):
        """``gradient_load``: ``G^T b`` without the terms that are 0 but for rounding (``_conductor_gradients``)."""
        return _conductor_gradients.settled(
            b, self.matrix, self.lu.solve, lambda x: self.gradients.corrected(self.c, x, gradient_load), self.gradients.clean,
            lambda x: _checked(self.matrix, x, b, self.c))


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
        drive = reaction*load[cotree]
        self.gradient_response = np.where(coil, gradients.coil_flow(drive), gradients.flow(drive))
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

    def base_solve(self, b):
        """The factor of the backward-Euler matrix, which is always kept, applied to ``b``."""
        return self._factor(self.base).lu.lu.solve(b)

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


def _refuse_forced_currents(system, ways, coils, times):
    """Refuse current sources that drive a conductor which has no way back (galerkin._return_path): the laws of the circuit's
    nodes and of the flux walls together leave no currents."""
    sources = [e for e in system.elements if isinstance(e, _circuit.CurrentSource)]
    if not sources or not ways.one_way:
        return
    others = [e.name for e in system.elements if not isinstance(e, _circuit.CurrentSource)]
    nodes = len(system.nodes)
    laws = np.zeros((nodes + len(ways.leaving), len(others)))
    for k, name in enumerate(others):
        laws[:nodes, k] = system.incidence[name][:nodes]
    for table, names in ((ways.leaving, ways.names), (ways.crossing, coils)):
        for j, name in enumerate(names):
            laws[nodes:, others.index(name)] = table[:, j]
    forced = np.zeros((len(laws), len(sources)))
    for k, e in enumerate(sources):
        forced[:nodes, k] = system.incidence[e.name][:nodes]
    left = forced - laws @ np.linalg.lstsq(laws, forced, rcond=None)[0]         # what no currents of the others can take up
    left[np.abs(left) < 1e-9] = 0.0
    if not np.any(left):
        return
    signals = [signal_function(e.current, f"current of {e.name!r}") for e in sources]
    for at in times[1:]:
        values = np.array([float(signal(at)) for signal in signals])
        if np.max(np.abs(left @ values)) > _return_path.BALANCE*np.max(np.abs(values), initial=0.0):
            raise ValueError(f"at t = {at:.6g} s the current source {' and '.join(repr(e.name) for e in sources)} asks for a "
                             f"current without a solution: {_return_path.words([repr(n) for n in ways.one_way])}")


def _hold_common_voltage(system, ways, coils):
    """Hold at 0 the part that the voltages of conductors between separate flux walls have in common, where neither the field nor
    the circuit fixes it: every one of them is on a current source (galerkin._return_path), and only differences have a value.

    A gradient that is constant on each group of flux walls changes no field and no current. It changes the voltages of the
    conductors and coils by ``leaving`` and ``crossing`` of the groups. Where potentials of the circuit's nodes follow it without a
    change of any other voltage, the step matrix is singular: the sum of the node laws, weighted with these potentials, is
    empty. One node of each, that of the best conductor, is held at 0 for the solve, so that no large potential hides the small field in
    it. What the voltages have in common is taken out of the results afterwards (``without_common``)."""
    nodes, field = len(system.nodes), [e.name for e in system.field]
    change = np.zeros((len(ways.leaving), len(field)))
    for table, names in ((ways.leaving, ways.names), (ways.crossing, coils)):
        for j, name in enumerate(names):
            change[:, field.index(name)] = table[:, j]
    if not np.any(change):
        return
    fixed = [e.name for e in system.elements if not isinstance(e, _circuit.CurrentSource)]
    laws = np.array([np.append(system.incidence[name][:nodes], -change[:, field.index(name)] if name in field else np.zeros(len(change)))
                     for name in fixed])
    free = null_space(laws, rcond=1e-10)                                        # (node potentials, groups), one per column
    shifts = change.T @ free[nodes:]                                            # what each does to the branch voltages
    size, directions = np.linalg.svd(shifts, full_matrices=False)[1:]
    best = np.zeros(nodes)                                                      # the largest conductance at each node
    for name, branch in zip(field, system.branches):
        if branch.conductance is not None:
            best = np.maximum(best, branch.conductance*np.abs(system.incidence[name][:nodes]))
    for combination in directions[size > 1e-9]:                                 # entries of both tables and of the basis are near 1
        potentials, shift = np.zeros(system.size), shifts @ combination
        potentials[:nodes] = free[:nodes] @ combination
        voltage = sum(s*system.incidence[name] for s, name in zip(shift, field))
        system.common.append((potentials/float(voltage @ potentials), voltage))
    left = [potentials[:nodes] for potentials, _ in system.common]
    while left:                                                                 # a node for each, 0 in those that are left
        one = left.pop()
        node = int(np.argmax(np.where(np.abs(one) > 0.1*np.max(np.abs(one)), best, -1.0)))
        system.held[node, node] += best[node] or 1.0
        left = [other - other[node]/one[node]*one for other in left]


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

    gradient_part = _conductor_gradients.Gradients(space, mass, edges)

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
    ways = _return_path.Walls(mesh, sigma, walls, {
        name: (region_mask(mesh, conductor.regions), conductor.terminals) for name, conductor in conductors.items()},
        space.edges, np.stack(list(loads.values()), axis=1) if loads else None)
    _refuse_forced_currents(system, ways, list(loads), t)
    _hold_common_voltage(system, ways, list(loads))
    a, rate, x, volts, amps, record = _circuit.march_circuit(system, t, dt, scheme)

    gradient_part.warn(mesh, sigma, 3)

    e = -rate
    for name, d in gradients.items():
        e -= np.outer(volts[name], d)
    joule = np.einsum("se,se->s", e, (mass @ e.T).T)
    g, volume = tet_gradients(mesh)
    curl = curls(g, space.signs)
    density, rounding = _conductor_gradients.flux_density(
        a, e, system.model.summed, 1.5/dt, lambda k: sum((load*amps[name][k] for name, load in loads.items()), np.zeros(a.shape[1])),
        space.tet_edges, curl, lambda: _conductor_gradients.Density(
            gradient_part, stiffness, mass, edges, system.model.base_solve, space.tet_edges, curl))
    _conductor_gradients.warn_rounding(a, system.model.summed, rounding, 3)
    energy = 0.5*np.einsum("std,std,t->s", density, density, nu*volume)   # a^T K a would cancel where a is mostly a gradient
    x, volts = system.without_common(x, volts)                                  # the field above belongs to the voltages of the solve
    return CircuitEddyCurrent3DResult(
        mesh=mesh, space=space, gauge=gauge, time=readonly_copy(t), vector_potential=readonly_copy(a),
        electric_field=readonly_copy(e), magnetic_flux_density=readonly_copy(density), joule_power=readonly_copy(joule),
        magnetic_energy=readonly_copy(energy), factorization_count=system.model.factorized,
        iteration_count=system.model.iterations,
        **_circuit.circuit_fields(system, t, a, x, volts, amps, record, joule, energy))
