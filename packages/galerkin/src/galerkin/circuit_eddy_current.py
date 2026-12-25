# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Lumped circuits coupled to 2D transient eddy currents (planar A_z, axisymmetric A_phi), P1 triangles, SI units.

A ``Circuit`` joins linear resistors, inductors, capacitors, voltage and current sources, piecewise-linear diodes, timed
switches and the windings, coils and solid conductors of a field model (``FieldBranch``) at named nodes. The field is
that of galerkin.transient_eddy_current:

    K A + M_sigma dA/dt = W i + (Q/l) v,

with ``W`` the load per ampere of the stranded branches (windings, coils) and ``Q/l`` the load per volt of the solid
conductors over the model length l. A stranded branch adds ``v = dPsi/dt``, ``Psi = l W^T A`` (axisymmetric: ``W^T A``)
to the circuit, a solid conductor ``i = (G/l) v - Q^T dA/dt``. The circuit is written by modified nodal analysis
(node potentials, and the currents of field branches, voltage sources and inductors). Every time derivative, of the
field, the capacitors and the inductors, is the same difference quotient (backward Euler, or BDF2 after one
backward-Euler step), so each step is one linear system for the field and the circuit together. It is solved by exact
block elimination: per step coefficient one sparse LU of the field matrix and one small dense circuit system.

The states of the diodes in a step solve a linear complementarity problem on the small system. Its matrix is positive
definite (both resistances of a diode are finite), so the states are unique; least-index pivoting finds them in finitely
many steps. A change of state restarts BDF2 with backward Euler; field factorizations are never repeated for it.

Signs: an element's voltage is v(positive) - v(negative) and its current is positive when it flows through the element
from its positive to its negative node, so every element absorbs v i and a source that supplies power has v i < 0.
See docs/packages/galerkin/circuit_eddy_current.md. NumPy and SciPy only.
"""
from collections.abc import Mapping
from dataclasses import KW_ONLY, dataclass
import warnings
from types import MappingProxyType, SimpleNamespace

import numpy as np
from scipy.constants import mu_0
from scipy.linalg import eig
from scipy.signal import lfilter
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

__all__ = ["Capacitor", "Circuit", "CircuitAxisymmetricEddyCurrentResult", "CircuitChatterWarning",
           "CircuitEddyCurrentResult", "CircuitInterruptionError", "CircuitStateError", "CircuitStepWarning",
           "CurrentSource", "Diode", "FieldBranch", "Inductor", "Resistor", "Switch", "VoltageSource",
           "solve_circuit_axisymmetric_eddy_current",
           "solve_circuit_eddy_current"]

#: the equilibrated circuit matrix is singular when its smallest singular value is at most this part of the largest
_SINGULAR = 64*2.0**-52
#: the largest accepted residual of an equilibrated circuit solve, relative to its largest term
_RESIDUAL = 1e-9
#: the error of a current, over its largest value, from which the ringing of a capacitor is reported
RINGING_ERROR = 0.05
#: BDF2 leaves about 2 % at this many steps per ringing period when the damping ratio is 0.1
STEPS_PER_RINGING = 50
#: faster eigenvalues, in 1/step, are rounding of the infinite ones of the algebraic equations
_FASTEST = 1e4
#: a switch instant lies on the time grid when it is this close to a grid point, in steps
_ON_GRID = 1e-9
#: opening a switch may take at most this part of an inductive group's energy (a convention, not a law) ...
_INTERRUPTED = 0.5
#: ... of groups that hold more than this part of the largest energy stored so far ...
_NEGLIGIBLE = 1e-6
#: ... in a trial step shorter than the step by this factor: a current without a path is gone in any step
_TRIAL = 100.0
#: a diode that changes state in this many consecutive steps alternates with the time step
_ALTERNATING = 4

#: test hooks for the registered injection checks (never set outside tests)
INJECT = {"linkage_sign": 1.0, "linkage_length": True, "capacitor_history": 1.0, "inductor_history": 1.0,
          "solid_induced_current": 1.0, "restart": True, "threshold": 1.0, "leakage": 1.0, "frozen_states": False,
          "interruption": True, "interruption_trial": True, "pivots": 100}


class CircuitStateError(ValueError):
    """The diode states of a time step could not be determined."""


class CircuitInterruptionError(ValueError):
    """A switch opened while an inductive current had no other path."""


class CircuitChatterWarning(UserWarning):
    """A diode changes state in every step, so its state follows the time step and not the circuit."""


class CircuitStepWarning(UserWarning):
    """The time step does not resolve the ringing of a capacitor with the windings and inductors."""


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


def _store(element, field, value):
    object.__setattr__(element, field, value)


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
        _store(self, "resistance", _number(self.resistance, f"resistance of {self.name!r}", positive=True))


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
        _store(self, "inductance", _number(self.inductance, f"inductance of {self.name!r}", positive=True))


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
        _store(self, "capacitance", _number(self.capacitance, f"capacitance of {self.name!r}", positive=True))
        if self.electric_potential is not None:
            _store(self, "electric_potential", _number(self.electric_potential, f"electric_potential of {self.name!r}",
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
        _transient.signal_function(self.electric_potential, f"electric_potential of {self.name!r}")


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
        _transient.signal_function(self.current, f"current of {self.name!r}")


@dataclass(frozen=True)
class Diode(_Element):
    """A piecewise-linear diode that conducts from ``positive`` to ``negative``.

    Blocking, i = v/blocking_resistance; conducting, i = (v - electric_potential)/resistance, with v(positive) -
    v(negative) = v; the two lines meet. ``resistance`` and ``blocking_resistance`` in Ohm, 0 < resistance <
    blocking_resistance; ``electric_potential`` is the forward threshold in V, >= 0 (None: 0). Keep
    ``blocking_resistance`` at about 1e8 Ohm or less: voltages lose digits above (see the documentation)."""
    name: str
    positive: str
    negative: str
    _: KW_ONLY
    resistance: float
    blocking_resistance: float
    electric_potential: float | None = None

    def __post_init__(self):
        self._terminals()
        _two_resistances(self)
        if self.electric_potential is not None:
            value = _number(self.electric_potential, f"electric_potential of {self.name!r}", positive=False)
            if value < 0:
                raise ValueError(f"electric_potential of {self.name!r} must be a finite number >= 0")
            _store(self, "electric_potential", value)


@dataclass(frozen=True)
class Switch(_Element):
    """A switch that toggles at given instants: ``resistance`` when closed, ``blocking_resistance`` when open (Ohm,
    0 < resistance < blocking_resistance).

    ``time`` holds the instants in s, strictly increasing, each a point of the solve's time grid; the new state acts
    from the step after the instant. ``closed`` is the state before the first one."""
    name: str
    positive: str
    negative: str
    _: KW_ONLY
    resistance: float
    blocking_resistance: float
    time: tuple
    closed: bool = False

    def __post_init__(self):
        self._terminals()
        _two_resistances(self)
        refuse_text(f"time of {self.name!r}", self.time)
        if is_live(self.time):
            raise TypeError(f"time of {self.name!r}: galerkin.circuit_eddy_current takes NumPy values only")
        instants = np.asarray(self.time if isinstance(self.time, np.ndarray) else list(self.time))
        if instants.ndim != 1 or (instants.size and instants.dtype.kind not in "iuf") \
                or not np.all(np.isfinite(instants.astype(float))) or np.any(np.diff(instants) <= 0):
            raise ValueError(f"time of {self.name!r} must be a strictly increasing sequence of finite instants (s)")
        _store(self, "time", tuple(float(v) for v in instants))
        if not isinstance(self.closed, (bool, np.bool_)):
            raise ValueError(f"closed of {self.name!r} must be True or False")
        _store(self, "closed", bool(self.closed))


def _two_resistances(element):
    for field in ("resistance", "blocking_resistance"):
        _store(element, field, _number(getattr(element, field), f"{field} of {element.name!r}", positive=True))
    if element.resistance >= element.blocking_resistance:
        raise ValueError(f"resistance of {element.name!r} must be smaller than its blocking_resistance")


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


_KINDS = (Resistor, Inductor, Capacitor, VoltageSource, CurrentSource, FieldBranch, Diode, Switch)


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
                             "CurrentSource, Diode, Switch and FieldBranch")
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
    "electric_power": "W", "stored_energy": "J", "joule_power": "W", "magnetic_energy": "J",
    "numerical_dissipation": "J"}


@dataclass(frozen=True, eq=False)
class CircuitEddyCurrentResult(ResultSurface):
    """A planar transient eddy-current solve coupled to a circuit, over the model length.

    time (S+1,) s; magnetic_vector_potential (S+1, N) A_z in Wb/m; magnetic_flux_density (S+1, M, 2) T per element;
    current_density (S+1, M) the element mean of J_z in A/m^2 (windings' N i / S and sigma (v/l - dA/dt)); per element
    of the circuit current {name: (S+1,) A}, electric_potential {name: (S+1,) V} v(positive) - v(negative) and
    electric_power {name: (S+1,) W} the power it absorbs (negative for a source that supplies);
    node_electric_potential {node: (S+1,) V}; flux_linkage {winding: (S+1,) Wb}; stored_energy {inductor or capacitor:
    (S+1,) J}; joule_power (S+1,) W the loss in the solid conductors; magnetic_energy (S+1,) J of the field;
    numerical_dissipation (S+1,) J, per step, the supplied energy that neither a loss (dt times the powers at its end)
    nor the change of the stored energies accounts for: the time discretization's own, and what an ideal commutation
    destroys. conducting {diode or switch: (S+1,) bool} and state_change_count {diode or switch: int};
    backward_euler_step (S+1,) bool, the steps taken with backward Euler. Index 0 is the state before the sources act:
    capacitors at their given voltage, everything else 0 (the node potentials there are not a solution). Arrays are
    read-only.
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
    numerical_dissipation: np.ndarray
    conducting: dict
    state_change_count: dict
    backward_euler_step: np.ndarray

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
    numerical_dissipation: np.ndarray
    conducting: dict
    state_change_count: dict
    backward_euler_step: np.ndarray

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    UNITS = MappingProxyType(_UNITS)


# -- the coupled system --------------------------------------------------------------------------------------------

class Branch:
    """One field branch: the nodal load per unit drive (per A stranded, per V solid), the scale s of its flux
    ``s load^T A`` and, for a solid conductor, its conductance in S (None: stranded)."""

    def __init__(self, load, scale, conductance=None):
        self.load, self.scale, self.conductance = load, scale, conductance


checked_times = _transient.checked_times


class FixedField:
    """The field operations of the time loop for a mesh that does not move: K A + c M A = M h + load drive.

    The loop and the circuit know a field only through this interface (galerkin.circuit_rotating_machine has the other
    implementation): ``size``; ``position(k)``, a key of what the branch responses of step k depend on; ``initial()``
    nodal values at time[0]; ``rates(c, k)`` the flux rate of each branch per unit drive; ``begin(c, k, t, history)``
    the field with every drive at 0, as (state, flux rates); ``finish(c, state, k, drive)`` the nodal values; and
    ``interruption(k, change, drives, before, earlier, largest)``: at the position of step k, the energy of a ``change``
    of the field with ``drives`` of the stranded branches, the energy of the field ``before`` it with the ``earlier``
    drives (one column per grid point), and the energy these are small against."""

    def __init__(self, stiffness, mass, free, load, scale, depth, held, summed=None):
        """``summed(a)``: ``a^T K a / 2`` without the rounding of a constant in ``a``, where a constant has no field."""
        self.stiffness, self.mass, self.free, self.depth, self.held = stiffness, mass, free, depth, held
        self.energy_sum = summed
        self.load, self.scale = load, scale
        self.size = stiffness.shape[0]
        self.walls = np.setdiff1d(np.arange(self.size), free)
        self.factors = {}

    def position(self, k):
        return 0

    def initial(self):
        return np.zeros(self.size)

    def _factor(self, c):
        if c not in self.factors:
            free = self.free
            kc = (self.stiffness + c*self.mass).tocsr()
            block = kc[free][:, free].tocsc()
            if not np.all(np.isfinite(block.data)):
                raise ValueError("transient eddy-current step matrix exceeds floating-point range")
            lu = splu(block)
            response = lu.solve(np.ascontiguousarray(self.load[free]))          # A per unit drive of each branch
            self.factors[c] = SimpleNamespace(kc=kc, lu=lu, response=response)
        return self.factors[c]

    def rates(self, c, k):
        return c*self.scale[:, None]*(self.load[self.free].T @ self._factor(c).response)

    def begin(self, c, k, t, history):
        factor = self._factor(c)
        start = np.zeros(self.size)
        start[self.walls] = self.held(t, self.walls)
        start[self.free] = factor.lu.solve((self.mass @ history - factor.kc @ start)[self.free])
        return start, self.scale*(self.load.T @ (c*start - history))

    def finish(self, c, start, k, drive):
        start[self.free] += self._factor(c).response @ drive
        return start

    def energy(self, a):
        if self.energy_sum is not None:
            return self.depth*float(self.energy_sum(a))
        return 0.5*self.depth*float(a @ (self.stiffness @ a))

    def interruption(self, k, change, drives, before, earlier, largest):
        return self.energy(change), self.energy(before), largest


def _equilibrate(s):
    """The row and column scalings that bring the largest entries of a square matrix near 1."""
    rows, cols = np.ones(len(s)), np.ones(len(s))
    m = s
    for _ in range(8):
        r, k = np.max(np.abs(m), axis=1), np.max(np.abs(m), axis=0)
        rows /= np.sqrt(np.where(r > 0, r, 1.0))
        cols /= np.sqrt(np.where(k > 0, k, 1.0))
        m = rows[:, None]*s*cols
    return rows, cols


class CircuitSystem:
    """The unknowns of the circuit (node potentials, then the currents of field branches, voltage sources and
    inductors) and, per step coefficient and position of the field, the small dense matrix."""

    def __init__(self, circuit, branches, make_field):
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
        self.model = make_field(np.stack([b.load for b in self.branches], axis=1),
                                np.array([b.scale for b in self.branches]))
        # drive of each branch as a row on the unknowns: its current (stranded) or its voltage (solid)
        self.drive = np.zeros((len(self.field), self.size))
        for k, (e, b) in enumerate(zip(self.field, self.branches)):
            if b.conductance is None:
                self.drive[k, self.at[e.name]] = 1.0
            else:
                self.drive[k] = self.incidence[e.name]
        self.steps, self.held, self.common = {}, np.zeros((self.size, self.size)), []
        self.diodes = [e for e in self.elements if isinstance(e, Diode)]
        self.switches = [e for e in self.elements if isinstance(e, Switch)]
        # a diode is its blocking resistance beside an ideal diode in series with a threshold and a resistance
        off = np.array([e.blocking_resistance for e in self.diodes])
        on = np.array([e.resistance for e in self.diodes])
        self.threshold = INJECT["threshold"]*np.array([e.electric_potential or 0.0 for e in self.diodes])*off/(off - on)
        self.extra = on*off/(off - on)
        self.ports = np.array([self.incidence[e.name] for e in self.diodes]).reshape(len(self.diodes), self.size)

    def step(self, c, k):
        key = (c, self.model.position(k))
        if key not in self.steps:
            self.steps[key] = self._matrix(c, self.model.rates(c, k))
        return self.steps[key]

    def _matrix(self, c, rate):
        s = self.held.copy()
        for e in self.elements:
            d = self.incidence[e.name]
            if isinstance(e, Resistor):
                s += np.outer(d, d)/e.resistance
            elif isinstance(e, Capacitor):
                s += c*e.capacitance*np.outer(d, d)
            elif isinstance(e, Diode):
                s += np.outer(d, d)/e.blocking_resistance
            elif not isinstance(e, (CurrentSource, Switch)):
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
        return SimpleNamespace(matrix=s, rate=rate, circuits={})

    def circuit(self, step, closed):
        """The equilibrated circuit system of a step coefficient for the states ``closed`` of the switches, with the
        response to the diodes' ideal currents."""
        if closed not in step.circuits:
            s = step.matrix
            for e, shut in zip(self.switches, closed):
                d = self.incidence[e.name]
                s = s + np.outer(d, d)/(e.resistance if shut else e.blocking_resistance)
            small = self._small(s)
            if self.diodes:
                small.reply = np.stack([self.solve_small(small, d, 0) for d in self.ports], axis=1)
                small.port = self.ports @ small.reply + np.diag(self.extra)
            step.circuits[closed] = small
        return step.circuits[closed]

    def ringing(self, c, k, conducting, closed, dt):
        """The oscillations of the circuit and the windings with the given states and the field's response to the step
        coefficient c at the position of step k: (S0, S1, [(s, w, v, name of its capacitor)]), with w S1 v = 1.

        The step matrix is S0 + c S1; x exp(s t) solves the circuit without sources when (S0 + s S1) x = 0."""
        fixed = self._matrix(0.0, 0.0*self.step(c, k).rate).matrix
        moving = self._matrix(1.0, self.step(c, k).rate/c).matrix - fixed
        for d, on, extra in zip(self.ports, conducting, self.extra):
            if on:
                fixed = fixed + np.outer(d, d)/extra
        for e, shut in zip(self.switches, closed):
            d = self.incidence[e.name]
            fixed = fixed + np.outer(d, d)/(e.resistance if shut else e.blocking_resistance)
        rows, cols = _equilibrate(np.abs(fixed) + np.abs(moving)/dt)
        k0, k1 = rows[:, None]*fixed*cols, rows[:, None]*moving/dt*cols

        def finite(a, b):
            (above, below), vectors = eig(-a, b, homogeneous_eigvals=True)
            kept = np.abs(above) < _FASTEST*np.abs(below)
            return above[kept]/below[kept], vectors[:, kept]
        values, right = finite(k0, k1)
        _, left = finite(k0.T, k1.T)
        if left.shape != right.shape or not len(values):
            return fixed, moving, []
        # the rows dual to the right vectors: also for equal eigenvalues, as three equal phases have
        overlap = left.T @ k1 @ right
        if np.linalg.cond(overlap) > 1/_RESIDUAL:
            return fixed, moving, []
        dual = np.linalg.solve(overlap, left.T)*rows/dt
        found = []
        for value, w, v in zip(values, dual, (cols[:, None]*right).T):
            if value.imag > _RESIDUAL*abs(value):
                energy = [e.capacitance*abs(self.incidence[e.name] @ v)**2 for e in self.capacitors]
                found.append((value/dt, w, v, self.capacitors[int(np.argmax(energy))].name))
        return fixed, moving, found

    def _small(self, s):
        """The equilibrated circuit matrix, its scalings and inverse; refused when it is singular."""
        if not np.all(np.isfinite(s)):
            raise ValueError("the circuit matrix exceeds floating-point range")
        rows, cols = _equilibrate(s)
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

    def without_common(self, x, volts):
        """The unknowns and the voltages of a run without the common part of voltages that nothing fixes (``common``)."""
        for potentials, voltage in self.common:
            x = x - np.outer(x @ voltage, potentials)
        return x, {name: x @ self.incidence[name] for name in volts} if self.common else volts

    def solve_circuit(self, small, rhs, states, k, at):
        """(unknowns, currents of the ideal diodes, states) of one step."""
        x = self.solve_small(small, rhs, k)
        if not self.diodes:
            return x, np.zeros(0), states
        q = self.threshold - self.ports @ x
        if INJECT["frozen_states"]:
            z = np.zeros(len(q))
        else:
            z, states = _complementary(small.port, q, states, [e.name for e in self.diodes], k, at)
        return x - small.reply @ z, z, states


def _complementary(m, q, states, names, k, at):
    """z >= 0 and w = m z + q >= 0 with w z = 0, for a positive definite m: (z, z's basic set).

    Murty's principal pivoting: change the state of the violating diode of least index. It is finite for such a
    matrix and visits no basic set twice."""
    on = np.array(states, dtype=bool)
    limit = INJECT["pivots"]*len(q)
    slack = 1e-13*float(np.max(np.abs(q)))
    for count in range(limit + 1):
        z = np.zeros(len(q))
        if np.any(on):
            z[on] = np.linalg.solve(m[np.ix_(on, on)], -q[on])
        w = m @ z + q
        wrong = np.flatnonzero(np.where(on, z < 0, w < -slack))
        if not len(wrong):
            size = float(np.max(np.abs(m) @ z + np.abs(q)))
            if np.all(np.isfinite(z)) and (not np.any(on) or np.max(np.abs(w[on])) <= _RESIDUAL*size):
                return z, tuple(bool(v) for v in on)
            break
        if count < limit:
            on[wrong[0]] = not on[wrong[0]]
    concerned = [names[i] for i in (wrong if len(wrong) else np.flatnonzero(on))]
    raise CircuitStateError(f"time step {k} (t = {at:.6g} s): the states of the diodes {concerned} could not be "
                            f"determined within {limit} changes to {_RESIDUAL:g} of the largest term")


def _switch_states(switches, t, dt):
    """Per step k (1, 2, ...) the states of the switches; each instant must be a grid point."""
    rows = np.zeros((len(t), len(switches)), dtype=bool)
    for m, e in enumerate(switches):
        rows[:, m] = e.closed
        for instant in e.time:
            k = int(np.rint((instant - t[0])/dt))
            if not 0 <= k < len(t) or abs(instant - t[k]) > _ON_GRID*dt:
                raise ValueError(f"time of {e.name!r}: the instant {instant:.9g} s is not a point of the time grid; a "
                                 "switch acts from a grid point on, so choose the step to divide its instants")
            rows[k + 1:, m] ^= True
    return rows


def _wall_values(mesh, walls, walls_at, axisymmetric):
    """The function (t, dofs) -> wall values; constant walls are evaluated once."""
    if any(callable(v) for v in (walls or {}).values()):
        return lambda at, dofs: _transient.held_values(mesh, walls_at, at, axisymmetric, dofs)
    kept = {}

    def held(at, dofs):
        if "values" not in kept:
            kept["values"] = _transient.held_values(mesh, walls_at, at, axisymmetric, dofs)
        return kept["values"]
    return held


def march_circuit(system, t, dt, scheme):
    """The time loop; returns the field, its rate, the circuit unknowns, the element voltages and currents and the
    record of the states."""
    steps = len(t)
    model = system.model
    a, rate = np.zeros((steps, model.size)), np.zeros((steps, model.size))
    a[0] = model.initial()
    x = np.zeros((steps, system.size))
    volts = {e.name: np.zeros(steps) for e in system.elements}
    amps = {e.name: np.zeros(steps) for e in system.elements}
    for e in system.capacitors:
        volts[e.name][0] = e.electric_potential or 0.0
    signals = {e.name: _transient.signal_function(e.electric_potential, f"electric_potential of {e.name!r}")
               for e in system.voltages}
    signals |= {e.name: _transient.signal_function(e.current, f"current of {e.name!r}")
                for e in system.elements if isinstance(e, CurrentSource)}
    plan = _transient.time_steps(t, dt, scheme)
    closed = _switch_states(system.switches, t, dt)
    states = np.zeros((steps, len(system.diodes)), dtype=bool)
    coefficients = np.zeros(steps)
    euler = np.zeros(steps, dtype=bool)
    wait = 0                                                       # backward-Euler steps still due after an event
    largest = max([0.0] + [0.5*e.capacitance*volts[e.name][0]**2 for e in system.capacitors])

    def advance(k, coefficient, source, at=None, shut=None):
        """One implicit step: (dA/dt coefficient, A, dA/dt, circuit unknowns, ideal diode currents, diode states).

        ``at`` is the grid point of its walls and rotor position and ``shut`` the states of the switches,
        those of step k by default."""
        at, shut = k if at is None else at, closed[k] if shut is None else shut
        c, (w1, w2) = coefficient
        step = system.step(c, at)

        def past(values):
            return w1*values[k - 1] + (w2*values[k - 2] if k >= 2 else 0.0)
        history = past(a)
        start, flux_rate = model.begin(c, at, t[at], history)
        rhs = np.zeros(system.size)
        for e in system.capacitors:
            rhs += INJECT["capacitor_history"]*e.capacitance*past(volts[e.name])*system.incidence[e.name]
        for e in system.elements:
            if isinstance(e, CurrentSource):
                rhs -= source[e.name]*system.incidence[e.name]
        for m, (e, b) in enumerate(zip(system.field, system.branches)):
            rhs[system.at[e.name]] = (INJECT["linkage_sign"] if b.conductance is None
                                      else -INJECT["solid_induced_current"])*flux_rate[m]
        for e in system.voltages:
            rhs[system.at[e.name]] = source[e.name]
        for e in system.inductors:
            rhs[system.at[e.name]] = -INJECT["inductor_history"]*e.inductance*past(x[:, system.at[e.name]])
        small = system.circuit(step, tuple(bool(v) for v in shut))
        solution, ideal, found = system.solve_circuit(small, rhs, tuple(states[k - 1]), k, t[k])
        start = model.finish(c, start, at, system.drive @ solution)
        if not np.all(np.isfinite(start)):
            raise ValueError(f"time step {k}: the step system is singular or the solution is not finite")
        return c, start, c*start - history, solution, ideal, found, past

    def trial(k):
        """(A, circuit unknowns) after a much shorter step from grid point k - 1 on, sources, walls and rotor
        as they are there: with the switches of step k, and with those that open held closed."""
        c = _TRIAL/dt
        source = {name: signal(t[k - 1]) for name, signal in signals.items()}
        both = [advance(k, (c, (c, 0.0)), source, k - 1, shut) for shut in (closed[k], closed[k] | closed[k - 1])]
        return [(taken[1], taken[3]) for taken in both]

    for k in range(1, steps):
        source = {name: signal(t[k]) for name, signal in signals.items()}
        toggled = k > 1 and np.any(closed[k] != closed[k - 1])
        due = INJECT["restart"] and (toggled or wait > 0)
        euler[k] = due or plan[k - 1][0] == plan[0][0]
        taken = advance(k, plan[0] if euler[k] else plan[k - 1], source)
        wait = max(wait - 1, 0)
        if taken[5] != tuple(states[k - 1]) and INJECT["restart"]:
            if not euler[k]:
                euler[k] = True
                taken = advance(k, plan[0], source)
            wait = 1
        c, a[k], rate[k], x[k], ideal, states[k], past = taken
        coefficients[k] = c
        for e in system.elements:
            v = volts[e.name][k] = system.incidence[e.name] @ x[k]
            if isinstance(e, Resistor):
                amps[e.name][k] = v/e.resistance
            elif isinstance(e, Capacitor):
                amps[e.name][k] = e.capacitance*(c*v - past(volts[e.name]))
            elif isinstance(e, CurrentSource):
                amps[e.name][k] = source[e.name]
            elif not isinstance(e, (Diode, Switch)):
                amps[e.name][k] = x[k, system.at[e.name]]
        for e, z in zip(system.diodes, ideal):
            amps[e.name][k] = INJECT["leakage"]*volts[e.name][k]/e.blocking_resistance + z
        for e, shut in zip(system.switches, closed[k]):
            amps[e.name][k] = volts[e.name][k]/(e.resistance if shut else e.blocking_resistance)
        if system.switches:
            opened = [e.name for e, new, old in zip(system.switches, closed[k], closed[k - 1]) if old and not new]
            if opened and k > 1 and INJECT["interruption"]:
                _check_interruption(system, opened, a, x, k, t[k - 1], largest, trial)
            largest = max(largest, model.energy(a[k])
                          + sum(0.5*e.inductance*amps[e.name][k]**2 for e in system.inductors)
                          + sum(0.5*e.capacitance*volts[e.name][k]**2 for e in system.capacitors))
    if system.switches:
        closed[0] = [e.closed for e in system.switches]
    _warn_alternating(system.diodes, states, t)
    _warn_ringing(system, coefficients, states, closed, x, volts, dt)
    record = SimpleNamespace(
        conducting={e.name: states[:, m] for m, e in enumerate(system.diodes)}
        | {e.name: closed[:, m] for m, e in enumerate(system.switches)}, euler=euler)
    return a, rate, x, volts, amps, record


def _check_interruption(system, opened, a, x, k, instant, largest, trial):
    """Refuse a step whose opened switches left the current of an inductive group without a path.

    A step in which a group's energy changes by more than half is only suspect: a source or a diode may have done it.
    The opening is then repeated in a much shorter step, with the switches open and held closed. A current that has a
    path, and whatever the switches have nothing to do with, is nearly the same in both; an interrupted current is gone
    in one."""
    earlier = np.array([x[:k, system.at[e.name]] if b.conductance is None else np.zeros(k)
                        for e, b in zip(system.field, system.branches)])

    def changed(at, field, unknowns, other_field, other_unknowns):
        change = unknowns - other_unknowns
        drives = np.array([change[system.at[e.name]] if b.conductance is None else 0.0
                           for e, b in zip(system.field, system.branches)])
        energy, held, reference = system.model.interruption(at, field - other_field, drives, a[k - 1], earlier, largest)
        groups = [("the field of the windings", energy, held)]
        for e in system.inductors:
            j = system.at[e.name]
            groups.append((f"the inductor {e.name!r}", 0.5*e.inductance*change[j]**2, 0.5*e.inductance*x[k - 1, j]**2))
        return {label: energy/held for label, energy, held in groups
                if held > _NEGLIGIBLE*max(largest, reference) and energy > _INTERRUPTED*held}
    found = changed(k, a[k], x[k], a[k - 1], x[k - 1])
    if found and INJECT["interruption_trial"]:
        opened_step, closed_step = trial(k)
        again = changed(k - 1, *opened_step, *closed_step)
    else:
        again = found
    for label in [label for label in found if label in again]:
        raise CircuitInterruptionError(
            f"opening {opened} at t = {instant:.6g} s interrupts a current that has no other path: {label} loses "
            f"q = {found[label]:.3g} of its energy in the step and {again[label]:.3g} at once (accepted up to "
            f"{_INTERRUPTED} in {1/_TRIAL:g} of a step, a convention of this solver, not a physical law). Give the "
            "current a path: a freewheeling diode, a resistance across the winding or along the leakage path, or a "
            "snubber (a resistor and a capacitor in series); or use a smaller step")


def _warn_alternating(diodes, states, t):
    changes = states[1:] != states[:-1]
    for m, e in enumerate(diodes):
        run = np.zeros(len(changes), dtype=int)
        for k, changed in enumerate(changes[:, m]):
            run[k] = (run[k - 1] + 1 if k else 1) if changed else 0
        hit = np.flatnonzero(run >= _ALTERNATING)
        if len(hit):
            first = t[hit[0] - _ALTERNATING + 2]
            warnings.warn(f"the diode {e.name!r} changes state in every step from t = {first:.6g} s on for "
                          f"{_ALTERNATING} steps or more: its state follows the time step, not the circuit; reduce the "
                          "step or add a snubber",
                          CircuitChatterWarning, stacklevel=4)


def _ringing_error(s, left, right, stored, force, dt):
    """(steps, unknowns) the part of the computed unknowns x that a mode s has wrong over steps with one set of states.

    The mode's own equation z' = s z + left force, with the force linear within a step, is solved exactly from the first
    of ``stored`` = S1 x (charges and flux linkages) on and compared with z = left stored."""
    computed = stored @ left
    f = force @ left
    m = s*dt
    whole = (np.exp(m) - 1)/m
    ahead = (whole - 1)/m
    drive = dt*(f[:-1]*(whole - ahead) + f[1:]*ahead)
    exact, _ = lfilter([1.0], [1.0, -np.exp(m)], drive, zi=np.array([np.exp(m)*computed[0]]))
    return 2*np.real(np.outer(computed[1:] - exact, right))


def _warn_ringing(system, coefficients, states, closed, x, volts, dt):
    """Warn when the ringing of a capacitor makes a current wrong by RINGING_ERROR of its largest value.

    Within every run of steps with the same diode and switch states the ringing part of the currents is integrated
    exactly from the force that the computed solution satisfies. A ringing that nothing excites has no error."""
    if not system.capacitors or not any(np.any(volts[e.name]) for e in system.capacitors):
        return
    steps = len(x)
    # index 0 holds no solution: the charges are those of the given capacitor voltages, the currents 0
    begin = sum(e.capacitance*volts[e.name][0]*system.incidence[e.name] for e in system.capacitors)
    second = np.flatnonzero(coefficients > 1.25/dt)
    state = np.concatenate([states, closed], axis=1)
    ends = np.flatnonzero(np.any(state[2:] != state[1:-1], axis=1)) + 2 if state.shape[1] else np.zeros(0, dtype=int)
    limits = np.concatenate([[1], ends, [steps]])
    carriers = np.array(sorted(system.at.values()))
    largest = np.max(np.abs(x[:, carriers]), axis=0)
    largest[largest == 0] = np.inf
    kept, worst = {}, None
    for start, stop in zip(limits[:-1], limits[1:]):
        if stop - start < (1 if start == 1 else 2):
            continue
        key = states[start].tobytes(), closed[start].tobytes()
        if key not in kept:
            kept[key] = system.ringing(coefficients[stop - 1], start, states[start], closed[start], dt)
        fixed, moving, modes = kept[key]
        if not modes:
            continue
        stored = x[:stop] @ moving.T
        stored[0] = begin
        rate = np.zeros_like(stored)                       # as the scheme forms it: Euler, or BDF2 where it was used
        rate[1:] = (stored[1:] - stored[:-1])/dt
        used = second[second < stop]
        rate[used] = (1.5*stored[used] - 2*stored[used - 1] + 0.5*stored[used - 2])/dt
        force = x[start:stop] @ fixed.T + rate[start:]
        stored = stored[start:]
        if start == 1:                                     # the instant after the sources began, extrapolated
            before = 2*force[0] - force[1] if len(force) > 1 else force[0]
            force, stored = np.vstack([before, force]), np.vstack([begin, stored])
        for s, left, right, name in modes:
            wrong = _ringing_error(s, left, right, stored, force, dt)
            part = np.max(np.abs(wrong[:, carriers]), axis=0)/largest
            if part.size and (worst is None or np.max(part) > worst[0]):
                worst = float(np.max(part)), name, 2*np.pi/s.imag
    if worst and worst[0] >= RINGING_ERROR:
        error, name, period = worst
        step = min(dt*np.sqrt(0.02/error), period/STEPS_PER_RINGING) if len(second) else dt*0.02/error
        warnings.warn(f"the capacitor {name!r} rings with the windings and inductors at a period of {period:.3g} s, "
                      f"{period/dt:.3g} time steps, and the step makes a current wrong by about {100*min(error, 1):.0f} % of "
                      f"its largest value. Steps of {step:.2g} s or less leave about 2 %", CircuitStepWarning, stacklevel=4)


def circuit_fields(system, t, a, x, volts, amps, record, joule_power, magnetic_energy, work=None):
    """The circuit part of a result and the step energies, read-only; a turning rotor takes ``work`` (S+1,) J out."""
    def frozen(table):
        return MappingProxyType({name: readonly_copy(values) for name, values in table.items()})
    nodes = {system.ground: np.zeros(len(x))} | {n: x[:, k] for k, n in enumerate(system.nodes)}
    linkage = {e.name: b.scale*(a @ b.load) for e, b in zip(system.field, system.branches) if b.conductance is None}
    energy = {e.name: 0.5*e.inductance*amps[e.name]**2 for e in system.inductors}
    energy |= {e.name: 0.5*e.capacitance*volts[e.name]**2 for e in system.capacitors}
    power = {n: volts[n]*amps[n] for n in volts}
    kept = {e.name for e in system.field + system.inductors + system.capacitors}
    absorbed = joule_power + sum((p for n, p in power.items() if n not in kept), np.zeros(len(t)))
    stored = magnetic_energy + sum(energy.values(), np.zeros(len(t)))
    dissipation = np.zeros(len(t))
    dissipation[1:] = -(t[1] - t[0])*absorbed[1:] - np.diff(stored)
    if work is not None:
        dissipation -= work
    return dict(current=frozen(amps), electric_potential=frozen(volts), node_electric_potential=frozen(nodes),
                flux_linkage=frozen(linkage), electric_power=frozen(power), stored_energy=frozen(energy),
                numerical_dissipation=readonly_copy(dissipation), conducting=frozen(record.conducting),
                state_change_count=MappingProxyType({n: int(np.sum(v[1:] != v[:-1]))
                                                     for n, v in record.conducting.items()}),
                backward_euler_step=readonly_copy(record.euler))


def check_branches(circuit, names):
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
        mesh=mesh, t=tri, area=area, space=None, names=[], labels=np.full(len(tri), -1), mu_r=mu_r, sigma=sigma, fixed=fixed,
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

    time: (S+1,) instants in s, strictly increasing and uniformly spaced (to rounding), S >= 1.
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
    _transient.refuse_text_values(time=time, electrical_conductivity=electrical_conductivity,
                           relative_permeability=relative_permeability,
                           prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential)
    _transient.refuse_live_values(electrical_conductivity=electrical_conductivity,
                            relative_permeability=relative_permeability)
    t, dt = checked_times(time)
    scheme = _transient.scheme_name(time_integration)
    length = _number(length, "length", positive=True)
    zero, walls_at = _transient.wall_entries(prescribed_magnetic_vector_potential)
    if not zero:
        raise ValueError("a return path is required: flux walls (prescribed_magnetic_vector_potential)")
    problem = _planar_problem(mesh, electrical_conductivity, relative_permeability, conductors, zero)
    densities = _winding_densities(mesh, windings, problem.area, problem.labels >= 0)
    both = sorted(set(densities) & set(problem.names))
    if both:
        raise ValueError(f"{both} name both a winding and a conductor")
    check_branches(circuit, list(densities) + problem.names)
    flux = length if INJECT["linkage_length"] else 1.0
    branches = {name: Branch(np.asarray(_assembly.assemble_load(mesh, density)), flux)
                for name, density in densities.items()}
    for k, name in enumerate(problem.names):
        branches[name] = Branch(problem.load[:, k]/length, length, problem.conductance[k]/length)
    held = _wall_values(mesh, prescribed_magnetic_vector_potential, walls_at, False)
    system = CircuitSystem(circuit, branches, lambda load, scale: FixedField(
        problem.stiffness, problem.mass, problem.free, load, scale, length, held,
        lambda nodal: _planar.field_energy(problem, nodal)))
    a, rate, x, volts, amps, record = march_circuit(system, t, dt, scheme)
    shape = (len(t), len(problem.names))
    field = np.stack([volts[n] for n in problem.names], axis=1)/length if problem.names else np.zeros(shape)
    current = np.stack([amps[n] for n in problem.names], axis=1) if problem.names else np.zeros(shape)
    plane = _transient.planar_result(problem, t, a, field, current, rate)
    density = plane.current_density + sum(np.outer(amps[n], d) for n, d in densities.items())
    joule, energy = length*plane.joule_power_per_depth, length*plane.magnetic_energy_per_depth
    return CircuitEddyCurrentResult(
        time=plane.time, magnetic_vector_potential=plane.magnetic_vector_potential,
        magnetic_flux_density=plane.magnetic_flux_density, current_density=readonly_copy(density),
        joule_power=readonly_copy(joule), magnetic_energy=readonly_copy(energy),
        **circuit_fields(system, t, a, x, volts, amps, record, joule, energy))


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
    _transient.refuse_text_values(time=time, electrical_conductivity=electrical_conductivity,
                           relative_permeability=relative_permeability,
                           prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential)
    t, dt = checked_times(time)
    scheme = _transient.scheme_name(time_integration)
    zero, walls_at = _transient.wall_entries(prescribed_magnetic_vector_potential)
    problem = _axisymmetric.Problem(mesh, electrical_conductivity, relative_permeability, coils, zero)
    check_branches(circuit, problem.names)
    branches = {name: Branch(problem.loads[:, k], 1.0) for k, name in enumerate(problem.names)}
    radius = problem.system.nodes[:, 0]
    walls = _wall_values(mesh, prescribed_magnetic_vector_potential, walls_at, True)

    def held(at, dofs):
        return np.where(radius[dofs] == 0, 0.0, walls(at, dofs))
    system = CircuitSystem(circuit, branches, lambda load, scale: FixedField(
        problem.system.K, problem.mass, problem.free, load, scale, 1.0, held))
    a, rate, x, volts, amps, record = march_circuit(system, t, dt, scheme)
    current = np.stack([amps[n] for n in problem.names], axis=1)
    ring = _transient.axisymmetric_result(problem, t, a, current, np.zeros_like(current), rate)
    return CircuitAxisymmetricEddyCurrentResult(
        time=ring.time, magnetic_vector_potential=ring.magnetic_vector_potential,
        magnetic_flux_density=ring.magnetic_flux_density, current_density=ring.current_density,
        joule_power=ring.joule_power, magnetic_energy=ring.magnetic_energy,
        **circuit_fields(system, t, a, x, volts, amps, record, ring.joule_power, ring.magnetic_energy))
