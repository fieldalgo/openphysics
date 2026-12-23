# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Lumped circuits coupled to a 2D machine with a turning rotor, on P1 triangles, SI units.

The machine is that of galerkin.rotating_machine (two meshes meeting on a sliding circle, whole pitches per step, linear
materials and magnets); the circuit is a galerkin.circuit_eddy_current.Circuit, diodes and switches included, whose
FieldBranch elements are the windings of either side and, where wanted, solid conductors. A conducting region WITHOUT a
branch is shorted (its longitudinal field is 0).

Each side's interior is factorized once per step coefficient. A step solves the dense system of the circle at the
rotor's position for the history and for a unit drive of every branch, which gives the small circuit system of
galerkin.circuit_eddy_current at that position; from there the step is the same as for a mesh at rest.

Signs: angle, speed and torque are counter-clockwise positive; a branch's current is along +z where its turns are
positive, and it absorbs v i (motor operation: v i > 0, torque times speed > 0).
See docs/packages/galerkin/circuit_rotating_machine.md. NumPy and SciPy only.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType, SimpleNamespace
import warnings

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp

from . import circuit_eddy_current as _circuit
from . import rotating_machine as _machine
from . import transient_eddy_current as _transient
from ._public import ResultSurface
from .core.checks import readonly_copy

__all__ = ["CircuitRotatingMachineResult", "CircuitRotorStepWarning", "solve_circuit_rotating_machine"]

#: test hooks for the registered injection checks (never set outside tests)
INJECT = {"stale_position": False, "rotor_branches_turn": True, "linkage_length": True, "start_magnet": 1.0,
          "reaction_sign": 1.0}


class CircuitRotorStepWarning(UserWarning):
    """The rotor turns by a changing number of pitches per step."""


@dataclass(frozen=True, eq=False)
class CircuitRotatingMachineResult(ResultSurface):
    """A machine with a turning rotor coupled to a circuit, over the axial length.

    time (S+1,) s; rotor_angle (S+1,) rad; rotor_ and stator_magnetic_vector_potential (S+1, N) Wb/m, rotor_ and
    stator_magnetic_flux_density (S+1, M, 2) T, each in its own frame; torque (S+1,) N m on the rotor (Arkkio,
    counter-clockwise positive); current, electric_potential, electric_power, node_electric_potential, flux_linkage,
    stored_energy, conducting, state_change_count and backward_euler_step as in CircuitEddyCurrentResult; joule_power
    (S+1,) W in the solid conductors; magnetic_energy (S+1,) J, ``L int nu/2 |B - B_r|^2``.

    coupling_work (S+1,) J, per step, the work done through the sliding circle in the DISCRETE equations. IT IS NOT THE
    WORK OF THE PHYSICAL TORQUE: it holds the time scheme's own damping of a field that turns through the mesh. In the
    documented example it is -0.650 J with backward Euler and -0.0616 J with BDF2, where torque times angle gives
    -0.0556 J. Use ``torque`` for mechanics.

    numerical_dissipation (S+1,) J, per step: supplied energy - losses - change of the stored energies - torque times
    the angle turned. Index 0 is the state at time[0]. Arrays are read-only.
    """
    time: np.ndarray
    rotor_angle: np.ndarray
    rotor_magnetic_vector_potential: np.ndarray
    stator_magnetic_vector_potential: np.ndarray
    rotor_magnetic_flux_density: np.ndarray
    stator_magnetic_flux_density: np.ndarray
    torque: np.ndarray
    coupling_work: np.ndarray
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
    PER_DEPTH_KIND = "torques, powers and energies"
    UNITS = MappingProxyType({
        "time": "s", "rotor_angle": "rad", "rotor_magnetic_vector_potential": "Wb/m",
        "stator_magnetic_vector_potential": "Wb/m", "rotor_magnetic_flux_density": "T",
        "stator_magnetic_flux_density": "T", "torque": "N m", "coupling_work": "J", "current": "A",
        "electric_potential": "V", "node_electric_potential": "V", "flux_linkage": "Wb", "electric_power": "W",
        "stored_energy": "J", "joule_power": "W", "magnetic_energy": "J", "numerical_dissipation": "J"})


def _check_rotor_steps(shifts, pitch):
    """Refuse a rotor held between steps that turn the same way; warn once about a changing number of pitches."""
    turned = np.diff(shifts)
    moving = np.flatnonzero(turned)
    if not len(moving):
        return
    for first, second in zip(moving[:-1], moving[1:]):
        if second > first + 1 and turned[first]*turned[second] > 0:
            raise ValueError(
                f"rotor_angle stands still in steps {first + 2} to {second} and turns on in the same direction: the "
                "whole change of flux falls into the steps that turn, and currents and voltages are wrong by multiples "
                f"of their size. The finest step of this mesh is one pitch ({pitch:.6g} rad) in every step; use more "
                "nodes on the sliding circle for a finer one. A slow start from rest is refused for the same reason. A "
                "run cannot be continued in a second one: every run starts with all winding currents 0")
    change = int(np.max(np.abs(np.diff(turned[moving[0]:moving[-1] + 1])))) if moving[-1] > moving[0] else 0
    if change:
        warnings.warn(f"the rotor turns by a number of pitches per step that changes by up to {change}: the speed is "
                      "stepped, and so is the induced voltage; use more nodes on the sliding circle or a longer step",
                      CircuitRotorStepWarning, stacklevel=3)


class _TurningField:
    """The field interface of galerkin.circuit_eddy_current for the two sides: nodal values are the stator's, then the
    rotor's, each with its own copy of the circle nodes."""

    def __init__(self, rotor, stator, shifts, length, load, scale, held, static_start):
        self.sides = (stator, rotor)
        self.split = len(stator.mesh.nodes)
        self.size = self.split + len(rotor.mesh.nodes)
        self.nodes = len(stator.circle)
        self.shifts, self.depth, self.held, self.static_start = shifts, length, held, static_start
        self.load, self.scale = load, scale
        self.stiffness = sp.block_diag([stator.stiffness, rotor.stiffness], format="csr")
        self.magnet = np.concatenate([stator.magnet, rotor.magnet])
        self.factors, self.positions = {}, {}
        self.current = None                                    # the factorized circle system of the step at hand
        self.coefficient = 0.0

    def part(self, side, values):
        return values[:self.split] if side == 0 else values[self.split:]

    def position(self, k):
        return int(self.shifts[k - 1 if INJECT["stale_position"] and k > 1 else k]) % self.nodes

    def _factor(self, c):
        """Per side: the interior factorization, the interior response to unit drives and its circle right-hand side."""
        if c not in self.factors:
            rows = []
            for m, side in enumerate(self.sides):
                step = _machine.SideStep(side, c, [], [], self.depth)
                inner = self.part(m, self.load)[step.inner]
                y = step.lu.solve(np.ascontiguousarray(inner))
                rows.append(SimpleNamespace(step=step, load=inner, y=y, g=-(step.bx @ y)))
            self.factors[c] = rows
        return self.factors[c]

    def _circle(self, c, position):
        if self.current is None or self.current[0] != (c, position):
            stator, rotor = self._factor(c)
            turned = (np.arange(self.nodes) + position) % self.nodes  # rotor circle node j is stator node turned[j]
            total = stator.step.schur.copy()
            total[np.ix_(turned, turned)] += rotor.step.schur
            self.current = ((c, position), la.lu_factor(total, overwrite_a=True, check_finite=False), turned)
        return self.current[1], self.current[2]

    def _response(self, c, k):
        """(circle values of a unit drive of each branch, flux rate per unit drive) at the position of step k."""
        key = (c, self.position(k))
        if key not in self.positions:
            lu, turned = self._circle(*key)
            stator, rotor = self._factor(c)
            g = stator.g.copy()
            g[turned if INJECT["rotor_branches_turn"] else slice(None)] += rotor.g
            b = la.lu_solve(lu, g, check_finite=False)
            linkage = stator.load.T @ stator.y + rotor.load.T @ rotor.y + stator.g.T @ b + rotor.g.T @ b[turned]
            self.positions[key] = b, linkage
        return self.positions[key]

    def rates(self, c, k):
        return c*self.scale[:, None]*self._response(c, k)[1]

    def _solve(self, c, k, t, history, magnet=1.0):
        """The interior and circle solution with every drive at 0, as (per side interior without the circle, b)."""
        rows = self._factor(c)
        lu, turned = self._circle(c, self.position(k))
        walls = self.held(t)
        inner, rhs = [], np.zeros(self.nodes)
        for m, (side, row) in enumerate(zip(self.sides, rows)):
            f = side.mass @ self.part(m, history) + magnet*side.magnet
            if len(side.walls):
                f = f - row.step.kc[:, side.walls] @ walls
            y = row.step.lu.solve(f[row.step.inner])
            inner.append(y)
            rhs[slice(None) if m == 0 else turned] += f[side.circle] - row.step.bx @ y
        return inner, la.lu_solve(lu, rhs, check_finite=False), walls

    def _values(self, c, k, state, drive):
        inner, b, walls = state
        rows = self._factor(c)
        turned = (np.arange(self.nodes) + self.position(k)) % self.nodes
        if drive is not None:
            b = b + self._response(c, k)[0] @ drive
        out = np.zeros(self.size)
        for m, (side, row) in enumerate(zip(self.sides, rows)):
            values = self.part(m, out)
            circle = b if m == 0 else b[turned]
            x = inner[m] - row.step.lu.solve(row.step.xb @ circle)
            values[row.step.inner] = x if drive is None else x + row.y @ drive
            values[side.circle] = circle
            if len(side.walls):
                values[side.walls] = walls
        return out

    def initial(self):
        if not self.static_start:
            return np.zeros(self.size)
        state = self._solve(0.0, 0, None, np.zeros(self.size), INJECT["start_magnet"])
        return self._values(0.0, 0, state, None)

    def begin(self, c, k, t, history):
        self.coefficient = c
        state = self._solve(c, k, t, history)
        inner, b, walls = state
        turned = (np.arange(self.nodes) + self.position(k)) % self.nodes
        flux = np.zeros(len(self.scale))
        for m, (side, row) in enumerate(zip(self.sides, self._factor(c))):
            flux += row.load.T @ inner[m] + row.g.T @ (b if m == 0 else b[turned])
            if len(side.walls):
                flux += self.part(m, self.load)[side.walls].T @ walls
        return state, self.scale*(c*flux - self.load.T @ history)

    def finish(self, c, state, k, drive):
        return self._values(c, k, state, drive)

    def energy(self, a):
        """No part of the lower bound of the interruption rule: with magnets it is no measure of the currents, whose
        energy ``interruption`` gives instead."""
        return 0.0

    def _unit_energy(self, c, k):
        """(n, n) E of unit drives at the position of step k: E(Y d) = d^T E d / 2."""
        none = [np.zeros(len(row.step.inner)) for row in self._factor(c)], np.zeros(self.nodes), 0.0
        y = np.stack([self._values(c, k, none, d) for d in np.eye(len(self.scale))], axis=1)
        return self.depth*(y.T @ (self.stiffness @ y))

    def interruption(self, k, change, drives, before, earlier, largest):
        """The winding currents alone, with their energies at the position of step k: the magnets keep theirs."""
        response, static = self._unit_energy(self.coefficient, k), self._unit_energy(0.0, k)

        def energy(matrix, i):
            return 0.5*float(i @ matrix @ i)
        past = [energy(static, i) for i in earlier.T]
        return energy(response, drives), past[-1], max(past)


def _coupling_work(field, a, rate, shifts, dt):
    """Per step the work through the circle, and the largest mismatch of the two sides' reactions there."""
    stator, rotor = field.sides
    force = (field.stiffness @ a.T).T
    fs, fr = force[:, :field.split][:, stator.circle], force[:, field.split:][:, rotor.circle]
    vs, vr = rate[:, :field.split][:, stator.circle], rate[:, field.split:][:, rotor.circle]
    work = -field.depth*dt*(np.sum(fs*vs, axis=1) + INJECT["reaction_sign"]*np.sum(fr*vr, axis=1))
    work[0] = 0.0
    turned = (np.arange(field.nodes)[None] + np.asarray(shifts)[:, None]) % field.nodes
    mismatch = np.max(np.abs(np.take_along_axis(fs, turned, axis=1) + fr), axis=1)
    return work, float(np.max(mismatch)/max(np.max(np.abs(fs)), np.finfo(float).tiny))


def solve_circuit_rotating_machine(rotor_mesh, stator_mesh, *, time, rotor_angle, relative_permeability, length,
                                   integration_annulus_radii, circuit, windings=None, permanent_magnet=None,
                                   electrical_conductivity=None, prescribed_magnetic_vector_potential=None,
                                   initial_state="rest", time_integration="bdf2") -> CircuitRotatingMachineResult:
    """Transient 2D machine with a turning rotor coupled to a circuit, in SI; returns a CircuitRotatingMachineResult.

    rotor_mesh, stator_mesh, relative_permeability, length, integration_annulus_radii, permanent_magnet, windings,
        prescribed_magnetic_vector_potential: as in galerkin.rotating_machine.solve_rotating_machine. The meshes hold
        the whole machine; there is no part model and no scaling factor.
    circuit: a galerkin.circuit_eddy_current.Circuit. Every winding is exactly one FieldBranch; it has no resistance of
        its own (put a Resistor in series). A rotor winding in the circuit stands for ideal slip rings.
    electrical_conductivity: {region: S/m}, each conducting region one solid conductor. A region named by a FieldBranch
        belongs to the circuit; EVERY OTHER ONE IS SHORTED (longitudinal field 0).
    time: (S+1,) s, uniform; Switch instants lie on it.
        Compare the period 2 pi sqrt(L C) of a capacitor and the windings with the step before trusting a ripple.
    rotor_angle: (S+1,) rad or a callback t -> rad, whole pitches 2 pi / N. A rotor held between steps that
        turn the same way is refused, a slow start from rest included: the step cannot be finer than one pitch.
    initial_state: "rest" (A = 0; with magnets their field then rises in the first step) or "magnetostatic" (the field
        of the magnets and walls at time[0] with every winding current 0: a machine at open terminals until then).
        No run takes over the currents of another.
    time_integration: "bdf2" (one backward-Euler step, then BDF2; the default) or "backward_euler".
    """
    _machine.refuse_text_values(time=time, relative_permeability=relative_permeability, length=length,
                         electrical_conductivity=electrical_conductivity,
                         prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential)
    _machine.refuse_live_values(relative_permeability=relative_permeability, length=length,
                          electrical_conductivity=electrical_conductivity)
    length = _machine.checked_length(length)
    t, dt = _circuit.checked_times(time)
    scheme = _transient.scheme_name(time_integration)
    if not isinstance(initial_state, str) or initial_state not in _machine.STARTS:
        raise ValueError(f"initial_state must be one of {_machine.STARTS}, not {initial_state!r}")
    angles = _machine.rotor_angles(rotor_angle, t, "rotor_angle")
    walls = prescribed_magnetic_vector_potential
    rotor, stator, order, band = _machine.machine_setup(
        rotor_mesh, stator_mesh, relative_permeability, permanent_magnet, electrical_conductivity, windings, walls,
        integration_annulus_radii)
    shifts = np.array(_machine.band_shift(angles, len(stator.circle)))
    _check_rotor_steps(shifts, 2*np.pi/len(stator.circle))
    split, size = len(stator.mesh.nodes), len(stator.mesh.nodes) + len(rotor.mesh.nodes)
    flux = length if INJECT["linkage_length"] else 1.0
    branches, conductors = {}, {}
    for side, offset in ((stator, 0), (rotor, split)):
        def column(values, offset=offset):
            load = np.zeros(size)
            load[offset:offset + len(values)] = values
            return load
        for w, name in enumerate(side.windings):
            branches[name] = _circuit.Branch(column(side.winding_load[:, w]), flux)
        for m, name in enumerate(side.conductors):
            cells = side.conductor_of == m
            conductors[name] = _circuit.Branch(column(side.conductor_load[:, m]/length), length,
                                                float(np.sum(side.sigma[cells]*side.area[cells]))/length)
    both = sorted(set(branches) & set(conductors))
    if both:
        raise ValueError(f"{both} name both a winding and a conducting region")
    named = [e.name for e in circuit.elements if isinstance(e, _circuit.FieldBranch)] \
        if isinstance(circuit, _circuit.Circuit) else []
    branches |= {name: conductors[name] for name in named if name in conductors}
    _circuit.check_branches(circuit, order + [n for n in conductors if n in named])
    constant = not isinstance(walls, Mapping) or not any(callable(v) for v in walls.values())
    kept = _machine.wall_values_at(stator, walls, t[0]) if constant else None

    def held(at):
        return kept if constant else _machine.wall_values_at(stator, walls, t[0] if at is None else at)
    system = _circuit.CircuitSystem(circuit, branches, lambda load, scale: _TurningField(
        rotor, stator, shifts, length, load, scale, held, initial_state == "magnetostatic"))
    a, rate, x, volts, amps, record = _circuit.march_circuit(system, t, dt, scheme)
    work, _ = _coupling_work(system.model, a, rate, shifts, dt)
    values = {"stator": a[:, :split], "rotor": a[:, split:]}
    rates = {"stator": rate[:, :split], "rotor": rate[:, split:]}
    density = {side.label: side.flux_density(values[side.label]) for side in (rotor, stator)}
    torque = _machine.machine_torque((rotor, stator), (values["rotor"], values["stator"]), band, length)
    loss = np.zeros(len(t))
    for side in (rotor, stator):
        if side.conductors:
            cells = np.flatnonzero(side.conductor_of >= 0)
            drive = np.stack([volts[n]/length if n in volts else np.zeros(len(t)) for n in side.conductors], axis=1)
            local = drive[:, side.conductor_of[cells], None] - rates[side.label][:, side.mesh.triangles[cells]]
            loss += length*np.sum(side.sigma[cells]*side.area[cells]/12
                                  * (np.sum(local**2, axis=2) + local.sum(axis=2)**2), axis=1)
    energy = sum(_machine.side_energy(side, density[side.label], length) for side in (rotor, stator))
    turned = np.concatenate([[0.0], torque[1:]*np.diff(angles)])
    return CircuitRotatingMachineResult(
        time=readonly_copy(t), rotor_angle=readonly_copy(angles),
        rotor_magnetic_vector_potential=readonly_copy(values["rotor"]),
        stator_magnetic_vector_potential=readonly_copy(values["stator"]),
        rotor_magnetic_flux_density=readonly_copy(density["rotor"]),
        stator_magnetic_flux_density=readonly_copy(density["stator"]), torque=readonly_copy(torque),
        coupling_work=readonly_copy(work), joule_power=readonly_copy(loss), magnetic_energy=readonly_copy(energy),
        **_circuit.circuit_fields(system, t, a, x, volts, amps, record, loss, energy, turned))
