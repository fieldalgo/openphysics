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

A mesh with a hole (a void shaped like a ring) makes that matrix singular. A coil whose current goes through the hole is
refused before anything is factorized; other problems on such a mesh are solved (galerkin._mesh_holes3d).
See docs/packages/galerkin/circuit_eddy_current_3d.md. NumPy and SciPy only.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np
from scipy.sparse.linalg import LinearOperator, cg, splu

from . import circuit_eddy_current as _circuit
from . import transient_eddy_current3d as _engine
from ._magnetostatics3d_common import current_load, curls, reluctivity, region_mask, wall_faces
from ._magnetostatics3d_common import gauge as _gauge
from ._mesh_holes3d import held_edges, hole_fields, net_currents
from .core.backend import is_live
from .core.checks import readonly_copy, real_array
from .core.spaces import EdgeSpace3D
from .core.tets import tet_gradients
from .eddy_current3d import Conductor, StrandedCoil
from .edge3d import assemble_curlcurl_3d, assemble_edge_mass_3d
from .magnetostatics3d import compatibility_residual, conduction_current_density
from .mesh3d import Mesh3D

__all__ = ["CircuitEddyCurrent3DResult", "CircuitFieldSolveError", "solve_circuit_eddy_current_3d"]

_FACTORIZATIONS = ("two", "one")
#: conjugate gradients: relative residual and most iterations, for BDF2 (at most 12 needed: the spectrum lies in
#: [1, 1.5]) and for the trial step of the interruption rule (spectrum in [1, 100])
_BDF2 = (1e-12, 60)
_TRIAL = (1e-10, 500)
#: every solve of a step must reach this relative residual; sound models stay below 4e-12, a singular matrix gives 0.3
_RESIDUAL = 1e-8
#: a coil links a hole when its net current through it exceeds this part of its largest edge load: rounding stays below
#: 3e-14, one turn through the hole gives about 6 and still 1e-6 beside 1e8 turns elsewhere
_LINKED = 1e-8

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

def _checked(matrix, x, b, c):
    """x if matrix @ x = b to _RESIDUAL, column by column; a sparse LU of a singular matrix need not fail."""
    size = np.linalg.norm(b, axis=0)
    left = np.linalg.norm(matrix @ x - b, axis=0)
    if INJECT["residual"] and not np.all(left <= _RESIDUAL*size):
        worst = float(np.max(left/np.where(size > 0, size, 1.0)))
        raise CircuitFieldSolveError(
            f"the field system of the step coefficient {c:.6g} 1/s was solved to a relative residual of {worst:.3g} "
            f"only (needed: {_RESIDUAL:g}): the matrix is singular or nearly so; check the mesh for extreme element "
            "sizes and the model for a part without a unique solution")
    return x


class _Factorized:
    """Checked solves with a sparse LU."""

    def __init__(self, matrix, c):
        self.matrix, self.c = matrix, c
        self.lu = splu(matrix.tocsc(), permc_spec="MMD_AT_PLUS_A")

    def solve(self, b):
        return _checked(self.matrix, self.lu.solve(b), b, self.c)


class _Preconditioned:
    """Solves with one step matrix by conjugate gradients, preconditioned with the factorization of another."""

    def __init__(self, matrix, factorization, c, control, field):
        self.matrix, self.c, self.field = matrix, c, field
        self.tolerance, self.limit = control
        self.preconditioner = LinearOperator(matrix.shape, factorization.solve)

    def solve(self, b):
        if b.ndim == 2:
            return np.stack([self.solve(v) for v in b.T], axis=1)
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
        return x if INJECT["unchecked"] else _checked(self.matrix, x, b, self.c)


class _Field3D(_circuit._FixedField):
    """The edge field: ``free`` are the cotree edges; tree edges are held at 0, wall edges at their values."""

    def __init__(self, stiffness, mass, cotree, load, scale, held, base, factorizations, reaction):
        super().__init__(stiffness, mass, cotree, load, scale, 1.0, held)
        self.reaction = reaction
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
                    solver = _Factorized(block, c)
                except RuntimeError:
                    raise ValueError("the cotree block is singular: the domain is not topologically trivial") from None
                self.factorized += 1
            else:
                solver = _Preconditioned(block, self._factor(self.base).lu.lu, c, _TRIAL if trial else _BDF2, self)
            response = solver.solve(np.ascontiguousarray(self.reaction*self.load[self.free]))
            if not np.all(np.isfinite(response)):
                raise ValueError("the cotree block is singular: the domain is not topologically trivial")
            self.factors[c] = SimpleNamespace(kc=matrix, lu=solver, response=response)
        return self.factors[c]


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
        _engine._refuse_text(f"resistance of {name!r}", coil.resistance)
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
    edges = gauge.cotree_edges
    if not INJECT["holes"]:
        return edges
    metal = np.unique(space.tet_edges[conducting])
    fields = hole_fields(space, np.concatenate([gauge.wall_edges, gauge.tree_edges, metal]))
    for name, load in loads.items():
        net = net_currents(fields, load)
        size = np.abs(load) @ np.abs(fields) if INJECT["local_scale"] else np.max(np.abs(load))
        linked = np.flatnonzero(np.abs(net) > _LINKED*size)
        if len(linked):
            raise ValueError(
                f"the coil {name!r} links a hole through the mesh: {abs(net[linked[0]]):.4g} ampere-turns per ampere "
                "go through a void shaped like a ring, whose surface no flux wall closes. Its inductance would be "
                "infinite, as around a core of infinite permeability. Mesh the void with its material; or, if coils in "
                "series cancel there, give them as one coil with the sum of their current densities")
    return np.setdiff1d(edges, held_edges(fields, edges)) if fields.shape[1] else edges


def _conductor_potentials(mesh, conductors, sigma, wall_nodes):
    potentials, owner = {}, np.full(mesh.num_nodes, -1)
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
        _, info = conduction_current_density(mesh, conductor.regions, current=1.0, terminals=conductor.terminals)
        potentials[name] = info["potential"]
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
    _engine._refuse_text("time", time)
    if is_live(time):
        raise TypeError("time: galerkin.circuit_eddy_current3d takes NumPy values only")
    t, dt = _circuit._times(time)
    scheme = _engine._scheme(time_integration)
    if not isinstance(factorizations, str) or factorizations not in _FACTORIZATIONS:
        raise ValueError(f"factorizations must be one of {_FACTORIZATIONS}, not {factorizations!r}")
    sigma = _engine._conductivity(mesh, electrical_conductivity)
    _engine._refuse_text("relative_permeability", relative_permeability)
    _, nu = reluctivity(mesh, relative_permeability)
    if wall_vector_potential is not None and not callable(wall_vector_potential):
        raise TypeError("wall_vector_potential must be a callable (points, t) -> (P, 3), or None")
    coils, conductors = _named(coils, "coils", StrandedCoil), _named(conductors, "conductors", Conductor)
    both = sorted(set(coils) & set(conductors))
    if both:
        raise ValueError(f"{both} name both a coil and a conductor")
    _circuit._check_branches(circuit, list(coils) + list(conductors))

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
    branches = {name: _circuit._Branch(load, 1.0) for name, load in loads.items()}
    gradients = {}
    for name, phi in _conductor_potentials(mesh, conductors, sigma, wall_nodes).items():
        d = gradients[name] = phi[space.edges[:, 1]] - phi[space.edges[:, 0]]
        branches[name] = _circuit._Branch(-(mass @ d), 1.0, INJECT["conductance"]*float(d @ (mass @ d)))

    def held(at, edges):
        values = np.zeros(space.num_edges)
        if wall_vector_potential is not None and len(wall_edges):
            values[wall_edges] = _engine._wall_dofs(space, wall_edges, wall_vector_potential, at)
        return values[edges]
    reaction = np.array([INJECT["coil_reaction"] if e.name in coils else 1.0
                         for e in circuit.elements if isinstance(e, _circuit.FieldBranch)])
    system = _circuit._System(circuit, branches, lambda load, scale: _Field3D(
        stiffness, mass, edges, load, scale, held, 1.0/dt, factorizations, reaction))
    a, rate, x, volts, amps, record = _circuit._march(system, t, dt, scheme)

    e = -rate
    for name, d in gradients.items():
        e -= np.outer(volts[name], d)
    joule = np.einsum("se,se->s", e, (mass @ e.T).T)
    energy = 0.5*np.einsum("se,se->s", a, (stiffness @ a.T).T)
    g, _ = tet_gradients(mesh)
    density = np.einsum("ste,ted->std", a[:, space.tet_edges], curls(g, space.signs))
    return CircuitEddyCurrent3DResult(
        mesh=mesh, space=space, gauge=gauge, time=readonly_copy(t), vector_potential=readonly_copy(a),
        electric_field=readonly_copy(e), magnetic_flux_density=readonly_copy(density), joule_power=readonly_copy(joule),
        magnetic_energy=readonly_copy(energy), factorization_count=system.model.factorized,
        iteration_count=system.model.iterations,
        **_circuit._circuit_fields(system, t, a, x, volts, amps, record, joule, energy))
