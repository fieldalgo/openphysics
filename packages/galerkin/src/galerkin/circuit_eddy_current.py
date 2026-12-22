# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Lumped circuits coupled to 2D transient eddy currents (planar A_z, axisymmetric A_phi), P1 triangles, SI units.

A ``Circuit`` joins linear resistors, inductors, capacitors, voltage and current sources and the windings, coils and
solid conductors of a field model (``FieldBranch``) at named nodes. The field is that of
galerkin.transient_eddy_current:

    K A + M_sigma dA/dt = W i + (Q/l) v,

with ``W`` the load per ampere of the stranded branches (windings, coils) and ``Q/l`` the load per volt of the solid
conductors over the model length l. A stranded branch adds ``v = dPsi/dt``, ``Psi = l W^T A`` (axisymmetric: ``W^T A``)
to the circuit, a solid conductor ``i = (G/l) v - Q^T dA/dt``. The circuit is written by modified nodal analysis
(node potentials, and the currents of field branches, voltage sources and inductors). Every time derivative, of the
field, the capacitors and the inductors, is the same difference quotient (backward Euler, or BDF2 after one
backward-Euler step), so each step is one linear system for the field and the circuit together. It is solved by exact
block elimination: per step coefficient one sparse LU of the field matrix and one small dense circuit system.

Signs: an element's voltage is v(positive) - v(negative) and its current is positive when it flows through the element
from its positive to its negative node, so every element absorbs v i and a source that supplies power has v i < 0.
See docs/packages/galerkin/circuit_eddy_current.md. NumPy and SciPy only.
"""
from collections.abc import Mapping
from dataclasses import KW_ONLY, dataclass
from types import MappingProxyType, SimpleNamespace

import numpy as np
from scipy.constants import mu_0
from scipy.sparse.linalg import splu

from . import _magnetostatics_common as _common
from . import assembly as _assembly
from . import eddy_current as _planar
from . import eddy_current_axisymmetric as _axisymmetric
from . import transient_eddy_current as _transient
from ._public import ResultSurface, refuse_text
from .core.backend import is_live
from .core.checks import readonly_copy
from .core.triangles import triangle_geometry
from .mesh import Mesh

__all__ = ["Capacitor", "Circuit", "CircuitAxisymmetricEddyCurrentResult", "CircuitEddyCurrentResult", "CurrentSource",
           "FieldBranch", "Inductor", "Resistor", "VoltageSource", "solve_circuit_axisymmetric_eddy_current",
           "solve_circuit_eddy_current"]

#: the equilibrated circuit matrix is singular when its smallest singular value is at most this part of the largest
_SINGULAR = 64*2.0**-52
#: the largest accepted residual of an equilibrated circuit solve, relative to its largest term
_RESIDUAL = 1e-9

#: test hooks for the registered injection checks (never set outside tests)
INJECT = {"linkage_sign": 1.0, "linkage_length": True, "capacitor_history": 1.0, "inductor_history": 1.0,
          "solid_induced_current": 1.0}


# -- elements ------------------------------------------------------------------------------------------------------

def _label(value, what):
    if not isinstance(value, str) or not value:
        raise ValueError(f"{what} must be a nonempty string, not {value!r}")
    return value


def _number(value, name, *, positive):
    refuse_text(name, value)
    if is_live(value):
        raise TypeError(f"{name}: galerkin.circuit_eddy_current takes NumPy values only")
    if isinstance(value, (bool, np.bool_)) or np.ndim(value) != 0 or np.asarray(value).dtype.kind not in "iuf" \
            or not np.isfinite(value) or (positive and value <= 0):
        raise ValueError(f"{name} must be a finite number{' > 0' if positive else ''}")
    return float(value)


class _Element:
    """The checks every element shares: a name and two node names."""

    def _terminals(self, *, distinct=True):
        _label(self.name, "an element name")
        for node in (self.positive, self.negative):
            _label(node, f"the nodes of {self.name!r}")
        if distinct and self.positive == self.negative:
            raise ValueError(f"{self.name!r} has both terminals on node {self.positive!r}")

    def _store(self, field, value):
        object.__setattr__(self, field, value)


@dataclass(frozen=True)
class Resistor(_Element):
    """A linear resistor between two nodes: ``resistance`` in Ohm, > 0."""
    name: str
    positive: str
    negative: str
    _: KW_ONLY
    resistance: float

    def __post_init__(self):
        self._terminals()
        self._store("resistance", _number(self.resistance, f"resistance of {self.name!r}", positive=True))


@dataclass(frozen=True)
class Inductor(_Element):
    """A linear lumped inductor between two nodes: ``inductance`` in H, > 0; its current starts at 0."""
    name: str
    positive: str
    negative: str
    _: KW_ONLY
    inductance: float

    def __post_init__(self):
        self._terminals()
        self._store("inductance", _number(self.inductance, f"inductance of {self.name!r}", positive=True))


@dataclass(frozen=True)
class Capacitor(_Element):
    """A linear capacitor between two nodes: ``capacitance`` in F, > 0; ``electric_potential`` in V is its voltage
    v(positive) - v(negative) at time[0] (None: 0 V)."""
    name: str
    positive: str
    negative: str
    _: KW_ONLY
    capacitance: float
    electric_potential: float | None = None

    def __post_init__(self):
        self._terminals()
        self._store("capacitance", _number(self.capacitance, f"capacitance of {self.name!r}", positive=True))
        if self.electric_potential is not None:
            self._store("electric_potential", _number(self.electric_potential, f"electric_potential of {self.name!r}",
                                                      positive=False))


@dataclass(frozen=True)
class VoltageSource(_Element):
    """An ideal voltage source: v(positive) - v(negative) = ``electric_potential``, a number in V or a callback
    t -> V."""
    name: str
    positive: str
    negative: str
    _: KW_ONLY
    electric_potential: object

    def __post_init__(self):
        self._terminals()
        _transient._signal(self.electric_potential, f"electric_potential of {self.name!r}")


@dataclass(frozen=True)
class CurrentSource(_Element):
    """An ideal current source: ``current``, a number in A or a callback t -> A, flows through it from ``positive`` to
    ``negative`` (so it is driven into the rest of the circuit at ``negative``)."""
    name: str
    positive: str
    negative: str
    _: KW_ONLY
    current: object

    def __post_init__(self):
        self._terminals()
        _transient._signal(self.current, f"current of {self.name!r}")


@dataclass(frozen=True)
class FieldBranch(_Element):
    """The winding, coil or solid conductor ``name`` of the field model, between two nodes.

    A positive current is one along +z (planar) or +phi (axisymmetric) for positive turns. Both terminals on one node
    are a short circuit."""
    name: str
    positive: str
    negative: str

    def __post_init__(self):
        self._terminals(distinct=False)


_KINDS = (Resistor, Inductor, Capacitor, VoltageSource, CurrentSource, FieldBranch)


def _components(nodes, edges):
    """{node: representative} of the graph."""
    parent = {n: n for n in nodes}

    def find(n):
        while parent[n] != n:
            parent[n] = parent[parent[n]]
            n = parent[n]
        return n
    for a, b in edges:
        parent[find(a)] = find(b)
    return {n: find(n) for n in nodes}


def _path(edges, start, end):
    """Names of the edges [(name, a, b)] on a path from start to end."""
    reached, front = {start: None}, [start]
    while front:
        node = front.pop()
        for name, a, b in edges:
            for u, v in ((a, b), (b, a)):
                if u == node and v not in reached:
                    reached[v] = (name, u)
                    front.append(v)
    names = []
    while end != start:
        name, end = reached[end]
        names.append(name)
    return names


@dataclass(frozen=True)
class Circuit:
    """A lumped circuit: ``elements``, an iterable of the element classes of this module, and ``ground``, the name of
    the node at 0 V.

    Refused on construction, by name: repeated element names, a node without a path to ``ground``, a loop of voltage
    sources only and a cut set of current sources only."""
    elements: tuple
    _: KW_ONLY
    ground: str = "0"

    def __post_init__(self):
        if isinstance(self.elements, (str, bytes, Mapping)):
            raise ValueError("elements must be a sequence of circuit elements")
        elements = tuple(self.elements)
        if not elements or not all(isinstance(e, _KINDS) for e in elements):
            raise ValueError("elements must be a nonempty sequence of Resistor, Inductor, Capacitor, VoltageSource, "
                             "CurrentSource and FieldBranch")
        object.__setattr__(self, "elements", elements)
        _label(self.ground, "ground")
        names = [e.name for e in elements]
        repeated = sorted({n for n in names if names.count(n) > 1})
        if repeated:
            raise ValueError(f"element names must be unique; {repeated} are repeated")
        nodes = self.nodes
        if self.ground not in nodes:
            raise ValueError(f"no element is connected to the ground node {self.ground!r}")
        every = _components(nodes, [(e.positive, e.negative) for e in elements])
        lost = [n for n in nodes if every[n] != every[self.ground]]
        if lost:
            raise ValueError(f"nodes {lost} have no path to the ground node {self.ground!r}; magnetic coupling between "
                             "windings is not a path. Connect one node of that part to ground (for an isolated "
                             "secondary this single connection carries no current)")
        held = _components(nodes, [(e.positive, e.negative) for e in elements if not isinstance(e, CurrentSource)])
        floating = [n for n in nodes if held[n] != held[self.ground]]
        if floating:
            part = held[floating[0]]
            cut = [e.name for e in elements if (held[e.positive] == part) != (held[e.negative] == part)]
            raise ValueError(f"only the current sources {cut} connect nodes {[n for n in nodes if held[n] == part]} to "
                             "the rest of the circuit, so their potentials are undefined")
        fixed = []
        for e in elements:
            if isinstance(e, VoltageSource):
                joined = _components(nodes, [(a, b) for _, a, b in fixed])
                if joined[e.positive] == joined[e.negative]:
                    loop = [e.name] + _path(fixed, e.positive, e.negative)
                    raise ValueError(f"the voltage sources {loop} form a loop")
                fixed.append((e.name, e.positive, e.negative))

    @property
    def nodes(self):
        """The node names in order of first use."""
        return tuple(dict.fromkeys(n for e in self.elements for n in (e.positive, e.negative)))


# -- results -------------------------------------------------------------------------------------------------------

_UNITS = {
    "time": "s", "magnetic_vector_potential": "Wb/m", "magnetic_flux_density": "T", "current_density": "A/m^2",
    "current": "A", "electric_potential": "V", "node_electric_potential": "V", "flux_linkage": "Wb",
    "electric_power": "W", "stored_energy": "J", "joule_power": "W", "magnetic_energy": "J"}


@dataclass(frozen=True, eq=False)
class CircuitEddyCurrentResult(ResultSurface):
    """A planar transient eddy-current solve coupled to a circuit, over the model length.

    time (S+1,) s; magnetic_vector_potential (S+1, N) A_z in Wb/m; magnetic_flux_density (S+1, M, 2) T per element;
    current_density (S+1, M) the element mean of J_z in A/m^2 (windings' N i / S and sigma (v/l - dA/dt)); per element
    of the circuit current {name: (S+1,) A}, electric_potential {name: (S+1,) V} v(positive) - v(negative) and
    electric_power {name: (S+1,) W} the power it absorbs (negative for a source that supplies);
    node_electric_potential {node: (S+1,) V}; flux_linkage {winding: (S+1,) Wb}; stored_energy {inductor or capacitor:
    (S+1,) J}; joule_power (S+1,) W the loss in the solid conductors; magnetic_energy (S+1,) J of the field. Index 0 is
    the state before the sources act: capacitors at their given voltage, everything else 0 (the node potentials there
    are not a solution). Arrays are read-only.
    """
    time: np.ndarray
    magnetic_vector_potential: np.ndarray
    magnetic_flux_density: np.ndarray
    current_density: np.ndarray
    current: dict
    electric_potential: dict
    node_electric_potential: dict
    flux_linkage: dict
    electric_power: dict
    stored_energy: dict
    joule_power: np.ndarray
    magnetic_energy: np.ndarray

    coordinate_system = "cartesian"
    BASIS = "3d"
    PER_DEPTH_KIND = "powers and energies"
    UNITS = MappingProxyType(_UNITS)


@dataclass(frozen=True, eq=False)
class CircuitAxisymmetricEddyCurrentResult(ResultSurface):
    """An axisymmetric transient eddy-current solve coupled to a circuit, over the full revolution.

    The fields of CircuitEddyCurrentResult: A_phi in Wb/m, (B_r, B_z) in T, the hoop current density, flux_linkage of
    every coil and joule_power, the induced loss int sigma (dA/dt)^2 dV. Arrays are read-only.
    """
    time: np.ndarray
    magnetic_vector_potential: np.ndarray
    magnetic_flux_density: np.ndarray
    current_density: np.ndarray
    current: dict
    electric_potential: dict
    node_electric_potential: dict
    flux_linkage: dict
    electric_power: dict
    stored_energy: dict
    joule_power: np.ndarray
    magnetic_energy: np.ndarray

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    UNITS = MappingProxyType(_UNITS)


# -- the coupled system --------------------------------------------------------------------------------------------

class _Branch:
    """One field branch: the nodal load per unit drive (per A stranded, per V solid), the scale s of its flux
    ``s load^T A`` and, for a solid conductor, its conductance in S (None: stranded)."""

    def __init__(self, load, scale, conductance=None):
        self.load, self.scale, self.conductance = load, scale, conductance


class _System:
    """The unknowns of the circuit (node potentials, then the currents of field branches, voltage sources and
    inductors) and, per step coefficient, the factorized field and the small dense matrix."""

    def __init__(self, circuit, branches, stiffness, mass, free):
        self.stiffness, self.mass, self.free = stiffness, mass, free
        self.elements, self.ground = circuit.elements, circuit.ground
        self.nodes = [n for n in circuit.nodes if n != circuit.ground]
        row = {n: k for k, n in enumerate(self.nodes)}
        self.field = [e for e in self.elements if isinstance(e, FieldBranch)]
        self.capacitors = [e for e in self.elements if isinstance(e, Capacitor)]
        self.inductors = [e for e in self.elements if isinstance(e, Inductor)]
        self.voltages = [e for e in self.elements if isinstance(e, VoltageSource)]
        carriers = self.field + self.voltages + self.inductors
        self.at = {e.name: len(self.nodes) + k for k, e in enumerate(carriers)}
        self.size = len(self.nodes) + len(carriers)
        self.labels = [f"node {n!r}" for n in self.nodes] + [repr(e.name) for e in carriers]
        self.incidence = {}
        for e in self.elements:
            d = np.zeros(self.size)
            if e.positive != self.ground:
                d[row[e.positive]] += 1.0
            if e.negative != self.ground:
                d[row[e.negative]] -= 1.0
            self.incidence[e.name] = d
        self.branches = [branches[e.name] for e in self.field]
        self.load = np.stack([b.load for b in self.branches], axis=1)
        self.scale = np.array([b.scale for b in self.branches])
        # drive of each branch as a row on the unknowns: its current (stranded) or its voltage (solid)
        self.drive = np.zeros((len(self.field), self.size))
        for k, (e, b) in enumerate(zip(self.field, self.branches)):
            if b.conductance is None:
                self.drive[k, self.at[e.name]] = 1.0
            else:
                self.drive[k] = self.incidence[e.name]
        self.steps = {}

    def step(self, c):
        if c not in self.steps:
            self.steps[c] = self._factorize(c)
        return self.steps[c]

    def _factorize(self, c):
        free = self.free
        kc = (self.stiffness + c*self.mass).tocsr()
        block = kc[free][:, free].tocsc()
        if not np.all(np.isfinite(block.data)):
            raise ValueError("transient eddy-current step matrix exceeds floating-point range")
        lu = splu(block)
        response = lu.solve(np.ascontiguousarray(self.load[free]))              # A per unit drive of each branch
        rate = c*self.scale[:, None]*(self.load[free].T @ response)             # flux rate per unit drive
        s = np.zeros((self.size, self.size))
        for e in self.elements:
            d = self.incidence[e.name]
            if isinstance(e, Resistor):
                s += np.outer(d, d)/e.resistance
            elif isinstance(e, Capacitor):
                s += c*e.capacitance*np.outer(d, d)
            elif not isinstance(e, CurrentSource):
                j = self.at[e.name]
                s[:, j] += d                                                   # its current leaves the positive node
                if not isinstance(e, FieldBranch):
                    s[j] += d                                                  # v = V(t), or v - L di/dt = 0
                if isinstance(e, Inductor):
                    s[j, j] -= c*e.inductance
        for k, (e, b) in enumerate(zip(self.field, self.branches)):
            j = self.at[e.name]
            if b.conductance is None:                                          # v - dPsi/dt = 0
                s[j] += self.incidence[e.name] - INJECT["linkage_sign"]*(rate[k] @ self.drive)
            else:                                                              # i - G v + d(q^T A)/dt = 0
                s[j, j] += 1.0
                s[j] += INJECT["solid_induced_current"]*(rate[k] @ self.drive) - b.conductance*self.incidence[e.name]
        return SimpleNamespace(kc=kc, lu=lu, response=response, small=self._small(s))

    def _small(self, s):
        """The equilibrated circuit matrix, its scalings and inverse; refused when it is singular."""
        if not np.all(np.isfinite(s)):
            raise ValueError("the circuit matrix exceeds floating-point range")
        rows, cols = np.ones(self.size), np.ones(self.size)
        m = s
        for _ in range(8):
            r, k = np.max(np.abs(m), axis=1), np.max(np.abs(m), axis=0)
            rows /= np.sqrt(np.where(r > 0, r, 1.0))
            cols /= np.sqrt(np.where(k > 0, k, 1.0))
            m = rows[:, None]*s*cols
        u, w, vt = np.linalg.svd(m)
        if not np.all(np.isfinite(w)) or w[-1] <= _SINGULAR*w[0]:
            involved = [self.labels[i] for i in np.flatnonzero(np.abs(vt[-1]) > 1e-3*np.max(np.abs(vt[-1])))]
            raise ValueError("the coupled circuit has no unique solution; it is singular in " + ", ".join(involved)
                             + ". Perfectly coupled windings in a loop without resistance do this: add a resistance "
                               "to that loop")
        return SimpleNamespace(matrix=m, rows=rows, cols=cols, inverse=(vt.T/w) @ u.T)

    def solve_small(self, small, rhs, number):
        b = small.rows*rhs
        y = small.inverse @ b
        y += small.inverse @ (b - small.matrix @ y)                            # one step of iterative refinement
        size = max(np.max(np.abs(small.matrix) @ np.abs(y)), np.max(np.abs(b)))
        if not np.all(np.isfinite(y)) or not np.max(np.abs(small.matrix @ y - b)) <= _RESIDUAL*size:
            raise ValueError(f"time step {number}: the circuit system could not be solved to {_RESIDUAL:g} of its "
                             "largest term")
        return small.cols*y


def _wall_values(mesh, walls, walls_at, axisymmetric):
    """The function (t, dofs) -> wall values; constant walls are evaluated once."""
    if any(callable(v) for v in (walls or {}).values()):
        return lambda at, dofs: _transient._held(mesh, walls_at, at, axisymmetric, dofs)
    kept = {}

    def held(at, dofs):
        if "values" not in kept:
            kept["values"] = _transient._held(mesh, walls_at, at, axisymmetric, dofs)
        return kept["values"]
    return held


def _march(system, t, dt, scheme, held):
    """The time loop; returns the field, its rate, the circuit unknowns and the element voltages and currents."""
    steps = len(t)
    n = system.stiffness.shape[0]
    free, walls = system.free, np.setdiff1d(np.arange(n), system.free)
    a, rate = np.zeros((steps, n)), np.zeros((steps, n))
    x = np.zeros((steps, system.size))
    volts = {e.name: np.zeros(steps) for e in system.elements}
    amps = {e.name: np.zeros(steps) for e in system.elements}
    for e in system.capacitors:
        volts[e.name][0] = e.electric_potential or 0.0
    signals = {e.name: _transient._signal(e.electric_potential, f"electric_potential of {e.name!r}")
               for e in system.voltages}
    signals |= {e.name: _transient._signal(e.current, f"current of {e.name!r}")
                for e in system.elements if isinstance(e, CurrentSource)}
    for k, (c, (w1, w2)) in enumerate(_transient._steps(t, dt, scheme), start=1):
        step = system.step(c)

        def past(values):
            return w1*values[k - 1] + (w2*values[k - 2] if k >= 2 else 0.0)
        history = past(a)
        start = np.zeros(n)                                                    # the field with every drive at 0
        start[walls] = held(t[k], walls)
        start[free] = step.lu.solve((system.mass @ history - step.kc @ start)[free])
        flux_rate = system.scale*(system.load.T @ (c*start - history))
        rhs = np.zeros(system.size)
        for e in system.capacitors:
            rhs += INJECT["capacitor_history"]*e.capacitance*past(volts[e.name])*system.incidence[e.name]
        for e in system.elements:
            if isinstance(e, CurrentSource):
                amps[e.name][k] = signals[e.name](t[k])
                rhs -= amps[e.name][k]*system.incidence[e.name]
        for m, (e, b) in enumerate(zip(system.field, system.branches)):
            rhs[system.at[e.name]] = (INJECT["linkage_sign"] if b.conductance is None
                                      else -INJECT["solid_induced_current"])*flux_rate[m]
        for e in system.voltages:
            rhs[system.at[e.name]] = signals[e.name](t[k])
        for e in system.inductors:
            rhs[system.at[e.name]] = -INJECT["inductor_history"]*e.inductance*past(x[:, system.at[e.name]])
        x[k] = system.solve_small(step.small, rhs, k)
        a[k] = start
        a[k, free] += step.response @ (system.drive @ x[k])
        if not np.all(np.isfinite(a[k])):
            raise ValueError(f"time step {k}: the step system is singular or the solution is not finite")
        rate[k] = c*a[k] - history
        for e in system.elements:
            v = volts[e.name][k] = system.incidence[e.name] @ x[k]
            if isinstance(e, Resistor):
                amps[e.name][k] = v/e.resistance
            elif isinstance(e, Capacitor):
                amps[e.name][k] = e.capacitance*(c*v - past(volts[e.name]))
            elif not isinstance(e, CurrentSource):
                amps[e.name][k] = x[k, system.at[e.name]]
    return a, rate, x, volts, amps


def _circuit_fields(system, a, x, volts, amps):
    """The circuit part of a result, read-only."""
    def frozen(table):
        return MappingProxyType({name: readonly_copy(values) for name, values in table.items()})
    nodes = {system.ground: np.zeros(len(x))} | {n: x[:, k] for k, n in enumerate(system.nodes)}
    linkage = {e.name: b.scale*(a @ b.load) for e, b in zip(system.field, system.branches) if b.conductance is None}
    energy = {e.name: 0.5*e.inductance*amps[e.name]**2 for e in system.inductors}
    energy |= {e.name: 0.5*e.capacitance*volts[e.name]**2 for e in system.capacitors}
    return dict(current=frozen(amps), electric_potential=frozen(volts), node_electric_potential=frozen(nodes),
                flux_linkage=frozen(linkage), electric_power=frozen({n: volts[n]*amps[n] for n in volts}),
                stored_energy=frozen(energy))


def _check_branches(circuit, names):
    if not isinstance(circuit, Circuit):
        raise ValueError("circuit must be a galerkin.circuit_eddy_current.Circuit")
    named = [e.name for e in circuit.elements if isinstance(e, FieldBranch)]
    unknown, missing = [n for n in named if n not in names], [n for n in names if n not in named]
    if unknown:
        raise ValueError(f"the FieldBranch elements {unknown} name no winding, coil or conductor of the field model")
    if missing:
        raise ValueError(f"{missing} of the field model have no FieldBranch in the circuit; connect each one (a branch "
                         "to an otherwise unused node is open, one with both terminals on one node is shorted)")
    if not named:
        raise ValueError("the field model has no winding, coil or conductor to connect to the circuit")


# -- planar --------------------------------------------------------------------------------------------------------

def _planar_problem(mesh, conductivity, permeability, conductors, zero):
    """galerkin.eddy_current's checked setup, or the same matrices when there is no solid conductor."""
    if conductors is not None and not isinstance(conductors, Mapping):
        raise ValueError("conductors must map conductor names to region names or element ids")
    if conductors:
        if conductivity is None:
            raise ValueError("electrical_conductivity is required with conductors")
        return _planar.Problem(mesh, conductivity, permeability, conductors, zero, None)
    if conductivity is not None:
        raise ValueError("electrical_conductivity is for the solid conductors; none is given (a passive conducting "
                         "body is a conductor whose FieldBranch ends on an otherwise unused node)")
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    _p, tri, area, _boundary, components, node_component = triangle_geometry(mesh)
    mu_r = _common.relative_permeability(mesh, permeability)
    fixed = np.array(sorted(_common.prescribed_potential(mesh, zero, False)), dtype=int)
    if len(np.unique(node_component[fixed])) != components:
        raise ValueError("every connected part of the mesh needs a flux wall node")
    n = len(mesh.nodes)
    sigma = np.zeros(len(tri))
    stiffness = _assembly.assemble_stiffness(mesh, 1.0/(mu_0*mu_r)).tocsr()
    if not np.all(np.isfinite(stiffness.data)):
        raise ValueError("assembled eddy-current matrices exceed floating-point range")
    return SimpleNamespace(
        mesh=mesh, t=tri, area=area, names=[], labels=np.full(len(tri), -1), mu_r=mu_r, sigma=sigma, fixed=fixed,
        free=np.setdiff1d(np.arange(n), fixed), stiffness=stiffness,
        mass=_assembly.assemble_mass(mesh, sigma).tocsr(), load=np.zeros((n, 0)), conductance=np.zeros(0))


def _winding_densities(mesh, windings, area, metal):
    """{winding: (M,) turns per m^2} from {winding: {region: signed turns}}."""
    if windings is None:
        return {}
    if not isinstance(windings, Mapping):
        raise ValueError("windings must map winding names to {region name: signed turns}")
    regions, names = _common.region_ids(mesh)
    names = list(names)
    out = {}
    for name, spec in windings.items():
        _label(name, "a winding name")
        if not isinstance(spec, Mapping) or not spec:
            raise ValueError(f"windings[{name!r}] must map region names to signed turns")
        density = np.zeros(len(area))
        for region, turns in spec.items():
            if region not in names:
                raise ValueError(f"windings[{name!r}] names region {region!r} that is not in mesh.region_names")
            count = _number(turns, f"windings[{name!r}][{region!r}]", positive=False)
            if count == 0:
                raise ValueError(f"windings[{name!r}][{region!r}] must be a nonzero number of turns")
            cells = regions == names.index(region)
            if not np.any(cells):
                raise ValueError(f"windings[{name!r}]: region {region!r} has no elements")
            if np.any(metal[cells]):
                raise ValueError(f"windings[{name!r}]: region {region!r} belongs to a solid conductor")
            density[cells] += count/float(np.sum(area[cells]))
        out[name] = density
    return out


def solve_circuit_eddy_current(mesh, *, time, length, circuit, windings=None, conductors=None,
                               electrical_conductivity=None, relative_permeability=1.0,
                               prescribed_magnetic_vector_potential=None,
                               time_integration="bdf2") -> CircuitEddyCurrentResult:
    """Planar transient eddy currents coupled to a circuit, from rest, in SI; returns a CircuitEddyCurrentResult.

    time: (S+1,) instants in s, strictly increasing and uniformly spaced (1e-12 relative), S >= 1.
    length: the model length along z in m; currents, voltages, powers and energies are over it.
    circuit: a Circuit whose FieldBranch elements name every winding and conductor exactly once.
    windings: {winding: {region name: signed turns}}, stranded (uniform current density, no eddy currents in the
        winding, no resistance: put a Resistor in series); windings may share a region.
    conductors: {conductor: region names or element ids}, solid, with ``electrical_conductivity`` (S/m) as in
        galerkin.eddy_current.solve_eddy_current. relative_permeability: likewise.
    prescribed_magnetic_vector_potential: flux walls {tag: Wb/m, a number or a callback (x, y, t) -> Wb/m}; required.
    time_integration: "bdf2" (one backward-Euler step, then BDF2; the default) or "backward_euler".

    The state at time[0] is rest (A = 0, no currents) with the capacitors at their given voltages; every source and wall
    value acts from the first step.
    """
    _transient._check_text(time=time, electrical_conductivity=electrical_conductivity,
                           relative_permeability=relative_permeability,
                           prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential)
    _transient._refuse_live(electrical_conductivity=electrical_conductivity,
                            relative_permeability=relative_permeability)
    t, dt = _transient._times(time)
    scheme = _transient._scheme(time_integration)
    length = _number(length, "length", positive=True)
    zero, walls_at = _transient._walls(prescribed_magnetic_vector_potential)
    if not zero:
        raise ValueError("a return path is required: flux walls (prescribed_magnetic_vector_potential)")
    problem = _planar_problem(mesh, electrical_conductivity, relative_permeability, conductors, zero)
    densities = _winding_densities(mesh, windings, problem.area, problem.labels >= 0)
    both = sorted(set(densities) & set(problem.names))
    if both:
        raise ValueError(f"{both} name both a winding and a conductor")
    _check_branches(circuit, list(densities) + problem.names)
    flux = length if INJECT["linkage_length"] else 1.0
    branches = {name: _Branch(np.asarray(_assembly.assemble_load(mesh, density)), flux)
                for name, density in densities.items()}
    for k, name in enumerate(problem.names):
        branches[name] = _Branch(problem.load[:, k]/length, length, problem.conductance[k]/length)
    system = _System(circuit, branches, problem.stiffness, problem.mass, problem.free)
    a, rate, x, volts, amps = _march(system, t, dt, scheme,
                                     _wall_values(mesh, prescribed_magnetic_vector_potential, walls_at, False))
    shape = (len(t), len(problem.names))
    field = np.stack([volts[n] for n in problem.names], axis=1)/length if problem.names else np.zeros(shape)
    current = np.stack([amps[n] for n in problem.names], axis=1) if problem.names else np.zeros(shape)
    plane = _transient._planar_result(problem, t, a, field, current, rate)
    density = plane.current_density + sum(np.outer(amps[n], d) for n, d in densities.items())
    return CircuitEddyCurrentResult(
        time=plane.time, magnetic_vector_potential=plane.magnetic_vector_potential,
        magnetic_flux_density=plane.magnetic_flux_density, current_density=readonly_copy(density),
        joule_power=readonly_copy(length*plane.joule_power_per_depth),
        magnetic_energy=readonly_copy(length*plane.magnetic_energy_per_depth),
        **_circuit_fields(system, a, x, volts, amps))


# -- axisymmetric --------------------------------------------------------------------------------------------------

def solve_circuit_axisymmetric_eddy_current(mesh, *, time, electrical_conductivity, coils, circuit,
                                            relative_permeability=1.0, prescribed_magnetic_vector_potential=None,
                                            time_integration="bdf2") -> CircuitAxisymmetricEddyCurrentResult:
    """Axisymmetric transient eddy currents coupled to a circuit, from rest, in SI; returns a
    CircuitAxisymmetricEddyCurrentResult.

    time, time_integration: as in solve_circuit_eddy_current. electrical_conductivity, coils, relative_permeability: as
        in galerkin.eddy_current_axisymmetric.solve_axisymmetric_eddy_current; the coils have no resistance of their
        own (put a Resistor in series).
    circuit: a Circuit whose FieldBranch elements name every coil exactly once.
    prescribed_magnetic_vector_potential: {tag: Wb/m, a number or a callback (r, z, t) -> Wb/m} on boundaries with
        r > 0; A_phi = 0 on the axis always.
    """
    _transient._check_text(time=time, electrical_conductivity=electrical_conductivity,
                           relative_permeability=relative_permeability,
                           prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential)
    t, dt = _transient._times(time)
    scheme = _transient._scheme(time_integration)
    zero, walls_at = _transient._walls(prescribed_magnetic_vector_potential)
    problem = _axisymmetric.Problem(mesh, electrical_conductivity, relative_permeability, coils, zero)
    _check_branches(circuit, problem.names)
    branches = {name: _Branch(problem.loads[:, k], 1.0) for k, name in enumerate(problem.names)}
    system = _System(circuit, branches, problem.system.K, problem.mass, problem.free)
    radius = problem.system.nodes[:, 0]
    walls = _wall_values(mesh, prescribed_magnetic_vector_potential, walls_at, True)

    def held(at, dofs):
        return np.where(radius[dofs] == 0, 0.0, walls(at, dofs))
    a, rate, x, volts, amps = _march(system, t, dt, scheme, held)
    current = np.stack([amps[n] for n in problem.names], axis=1)
    ring = _transient._axisymmetric_result(problem, t, a, current, np.zeros_like(current), rate)
    return CircuitAxisymmetricEddyCurrentResult(
        time=ring.time, magnetic_vector_potential=ring.magnetic_vector_potential,
        magnetic_flux_density=ring.magnetic_flux_density, current_density=ring.current_density,
        joule_power=ring.joule_power, magnetic_energy=ring.magnetic_energy,
        **_circuit_fields(system, a, x, volts, amps))
