# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady thermoelectric conduction on tetrahedra: Seebeck, Peltier and Thomson effects, SI units.

    J = -sigma (grad V + S grad T),   q = -k grad T + S T J,   div J = 0,   div q = -J . grad V

on P1 tetrahedra for the potential V and the absolute temperature T together, by a damped Newton method
with one sparse direct solve per step. sigma, k and S may depend on the temperature. The Thomson heat and
the Peltier heat of a junction are both contained in S T J; neither is added again. External leads have
S = 0. See docs/packages/galerkin/thermoelectric3d.md for the contract.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from ._conductivity_law import ThermalConductivityModel
from ._heat_balance import BALANCE_TOLERANCE, balance_accepted
from ._matched_faces3d import matched_surface_pairs
from ._public import ResultSurface, refuse_text
from ._tetra_materials import refuse_live_3d
from ._thermal3d import boundary_system, natural_faces, prescribed_nodes
from .core.checks import finite_scalar, positive_integer, positive_real, readonly_copy, real_array
from .core.solve import DEFAULT_ORDERING, spd_options
from .core.tets import refuse_subnormal_volumes as _refuse_subnormal_volumes, tet_gradients as _tet_gradients
from .mesh3d import Mesh3D
from .temperature_joule_heating import ConductivityModel

__all__ = ["SeebeckModel", "SteadyThermoelectric3DResult", "ThermoelectricConvergenceError",
           "ThermoelectricIteration3D", "solve_steady_thermoelectric_3d"]

#: step halvings of one Newton step
_HALVINGS = 30
#: free residuals accepted, relative to the sum of the absolute element terms of the row
_RESIDUAL_TOLERANCE = 1e-10
#: central-difference step of a property without ``derivative``, relative to max(1 K, T)
_DIFFERENCE_STEP = np.finfo(float).eps**(1/3)


@dataclass(frozen=True)
class SeebeckModel:
    """Vector S(T) callback in V/K and its inclusive valid Kelvin interval.

    ``evaluate`` takes a read-only one-dimensional array of element-mean temperatures (K) and returns S of
    that shape, of either sign; ``derivative`` (optional) returns dS/dT in V/K^2 on the same array and only
    shapes the Newton step (differences of ``evaluate`` inside the range otherwise). Every node must lie in
    ``temperature_range``: nothing is clipped or extrapolated. The Thomson coefficient is T dS/dT.
    """
    evaluate: object
    temperature_range: tuple
    derivative: object = None

    def __post_init__(self):
        if not callable(self.evaluate):
            raise ValueError("evaluate must be a deterministic vector callback")
        if self.derivative is not None and not callable(self.derivative):
            raise ValueError("derivative must be None or a deterministic vector callback")
        bounds = real_array(self.temperature_range, "temperature_range")
        if bounds.shape != (2,) or not 0 <= bounds[0] < bounds[1]:
            raise ValueError("temperature_range requires 0 <= min < max in K")
        object.__setattr__(self, "temperature_range", tuple(map(float, bounds)))


@dataclass(frozen=True)
class ThermoelectricIteration3D(ResultSurface):
    """One accepted Newton step: its number (1-based), the fraction of the step taken, the largest nodal
    temperature change (K), the temperature bounds after it (K) and the largest free residual relative to
    the absolute element terms of its row."""
    iteration_count: int
    step_fraction: float
    temperature_change: float
    minimum_temperature: float
    maximum_temperature: float
    relative_residual: float

    BASIS = "3d"
    UNITS = MappingProxyType({"iteration_count": "1", "step_fraction": "1", "temperature_change": "K",
                              "minimum_temperature": "K", "maximum_temperature": "K", "relative_residual": "1"})


class ThermoelectricConvergenceError(RuntimeError):
    """No steady state was found; there is no result.

    ``reason`` is the message, ``history`` the accepted ThermoelectricIteration3D records and
    ``last_temperature`` a read-only copy of the last accepted nodal temperature (K), which is not a solution.
    """

    def __init__(self, reason, history, *, temperature):
        refuse_text("temperature", temperature)
        super().__init__(reason)
        self.reason = reason
        self.history = tuple(history)
        self.last_temperature = readonly_copy(temperature)


@dataclass(frozen=True, eq=False)
class SteadyThermoelectric3DResult(ResultSurface):
    """The converged state, in SI.

    electric_potential (N,) V and temperature (N,) K; current_density and heat_flux (T, 3) in A/m^2 and
    W/m^2, the heat flux with its Peltier part S T J; the per-tetrahedron electrical_conductivity,
    thermal_conductivity and seebeck_coefficient used. terminal_electric_potential and inward_current map
    each terminal tag to V and A. reaction_heat_rate (N,) W is the heat entering through the prescribed
    temperatures (zero elsewhere), outward_convective_heat_rate and outward_prescribed_heat_rate (N,) W
    the boundary rates. inward_electric_power (W) is the sum of V I over the terminals, negative for a
    generator, and resistor_power (W) what the external resistor takes. contact_heat_rate (N,) W is the total
    heat leaving each side through the contacts, contact_current maps each electrical pair to the current (A)
    from its first to its second tag and contact_joule_power (W) is the Joule heat of the contacts.
    heat_rate_imbalance (W) is the total of the heat rates entering plus the inward electric power, and
    relative_conservation_residual that divided by the sum of the absolute rates. history holds the Newton records.
    """
    mesh: Mesh3D
    electric_potential: np.ndarray
    temperature: np.ndarray
    current_density: np.ndarray
    heat_flux: np.ndarray
    electrical_conductivity: np.ndarray
    thermal_conductivity: np.ndarray
    seebeck_coefficient: np.ndarray
    terminal_electric_potential: Mapping
    inward_current: Mapping
    reaction_heat_rate: np.ndarray
    outward_convective_heat_rate: np.ndarray
    outward_prescribed_heat_rate: np.ndarray
    inward_electric_power: float
    resistor_power: float
    contact_heat_rate: np.ndarray
    contact_current: Mapping
    contact_joule_power: float
    heat_rate_imbalance: float
    relative_conservation_residual: float
    history: tuple

    BASIS = "3d"
    UNITS = MappingProxyType({
        "electric_potential": "V", "temperature": "K", "current_density": "A/m^2", "heat_flux": "W/m^2",
        "electrical_conductivity": "S/m", "thermal_conductivity": "W/(m K)", "seebeck_coefficient": "V/K",
        "terminal_electric_potential": "V", "inward_current": "A", "reaction_heat_rate": "W",
        "outward_convective_heat_rate": "W", "outward_prescribed_heat_rate": "W", "inward_electric_power": "W",
        "resistor_power": "W", "contact_heat_rate": "W", "contact_current": "A", "contact_joule_power": "W",
        "heat_rate_imbalance": "W", "relative_conservation_residual": "1"})

    def reaction_heat_rate_on(self, tags):
        """Heat (W) entering through the prescribed temperatures of the nodes of a face tag, or of several
        (a node they share counts once): the cooling rate of a cold face held at its temperature."""
        names = [tags] if isinstance(tags, str) else list(tags)
        faces = [self.mesh.tagged_faces.get(tag) for tag in names]
        if not names or any(f is None or not len(f) for f in faces):
            raise ValueError(f"{tags!r} must name nonempty face tags of the mesh")
        return float(self.reaction_heat_rate[np.unique(np.concatenate(faces))].sum())


class _Property:
    """A property per tetrahedron (constant, model or region table) at the mean nodal temperature."""

    def __init__(self, mesh, value, label, model, positive):
        refuse_live_3d(value, label)
        self.mesh, self.label, self.model, self.positive = mesh, label, model, positive
        if isinstance(value, Mapping):
            names = list(mesh.region_names or ())
            if mesh.regions is None or not names:
                raise ValueError(f"{label} per region needs mesh.regions and mesh.region_names")
            unknown, missing = [n for n in value if n not in names], [n for n in names if n not in value]
            if unknown or missing:
                raise ValueError(f"{label} regions must match mesh.region_names exactly; "
                                 f"missing {missing}, unknown {unknown}")
            regions = np.asarray(mesh.regions)
            groups = [(f"{label}[{n!r}]", np.flatnonzero(regions == i), value[n]) for i, n in enumerate(names)]
        else:
            groups = [(label, np.arange(mesh.num_tets), value)]
        self.groups = []
        for name, cells, law in groups:
            if not isinstance(law, model):
                law = finite_scalar(law, name)
                if positive and law <= 0:
                    raise ValueError(f"{name} must be a finite scalar > 0")
            self.groups.append((name, cells, law))

    def _checked(self, values, shape, name):
        out = real_array(values, name)
        if out.shape != shape:
            raise ValueError(f"{name} must return shape {shape}")
        return out

    def evaluate(self, temperature):
        """(values, d/dT) per tetrahedron; ValueError outside a model's range."""
        out, slope = np.empty(self.mesh.num_tets), np.zeros(self.mesh.num_tets)
        for name, cells, law in self.groups:
            if not isinstance(law, self.model):
                out[cells] = law
                continue
            if not len(cells):
                continue
            nodal = temperature[self.mesh.tets[cells]]
            lo, hi = law.temperature_range
            if np.any((nodal < lo) | (nodal > hi)):
                raise ValueError(f"{name}: temperature [{nodal.min()}, {nodal.max()}] K outside [{lo}, {hi}] K")
            mean = np.clip(nodal.mean(axis=1), lo, hi)      # the mean may round past an end
            values = self._checked(law.evaluate(readonly_copy(mean)), mean.shape, name)
            if self.positive and np.any(values <= 0):
                raise ValueError(f"{name} must be > 0")
            out[cells] = values
            if law.derivative is not None:
                slope[cells] = self._checked(law.derivative(readonly_copy(mean)), mean.shape, f"d/dT of {name}")
            else:
                step = _DIFFERENCE_STEP*np.maximum(1., mean)
                up, down = np.minimum(mean + step, hi), np.maximum(mean - step, lo)
                slope[cells] = (self._checked(law.evaluate(readonly_copy(up)), mean.shape, name)
                                - self._checked(law.evaluate(readonly_copy(down)), mean.shape, name))/(up - down)
        return out, slope


def _terminals(mesh, potentials, currents, resistors):
    """Validated ({tag: nodes}, {tag: V}, {tag: A}, (tag, tag, ohm) or None)."""
    for name, data in (("prescribed_electric_potential", potentials), ("inward_current", currents),
                       ("external_resistor", resistors)):
        if data is not None and not isinstance(data, Mapping):
            raise ValueError(f"{name} must be a mapping")
        refuse_live_3d(data, name)
    volts = {t: finite_scalar(v, f"prescribed_electric_potential[{t!r}]") for t, v in (potentials or {}).items()}
    amperes = {t: finite_scalar(v, f"inward_current[{t!r}]") for t, v in (currents or {}).items()}
    both = [t for t in volts if t in amperes]
    if both:
        raise ValueError(f"terminal {both[0]!r} has both a prescribed potential and a prescribed current")
    resistor = None
    if resistors:
        if len(resistors) != 1:
            raise ValueError("external_resistor takes one resistor, {(tag, tag): ohm}")
        (pair, value), = resistors.items()
        if not isinstance(pair, tuple) or len(pair) != 2 or pair[0] == pair[1]:
            raise ValueError("external_resistor maps a pair of two different terminal tags to ohm")
        resistor = (*pair, positive_real(value, f"external_resistor[{pair!r}]"))
        if all(t in volts for t in pair):
            raise ValueError("external_resistor joins two terminals of prescribed potential: it changes nothing")
        for tag in pair:
            if tag in amperes:
                raise ValueError(f"terminal {tag!r} has both a prescribed current and the external resistor")
    tags = list(dict.fromkeys([*volts, *amperes, *(resistor[:2] if resistor else ())]))
    exterior = {tuple(face) for face in np.sort(mesh.boundary_faces(), axis=1).tolist()}
    occupied, terminals = np.zeros(mesh.num_nodes, dtype=bool), {}
    for tag in tags:
        faces = mesh.tagged_faces.get(tag)
        if faces is None or not len(faces) or any(tuple(f) not in exterior for f in np.sort(faces, axis=1).tolist()):
            raise ValueError(f"terminal {tag!r} needs a nonempty exterior face tag")
        nodes = np.unique(faces)
        if np.any(occupied[nodes]):
            raise ValueError(f"terminal {tag!r} shares nodes with another terminal")
        occupied[nodes] = True
        terminals[tag] = nodes
    return terminals, volts, amperes, resistor


#: integral over a triangle of area 1 of three P1 shape functions
_TRIPLE = np.array([[[{1: 6., 2: 2., 3: 1.}[len({i, j, k})]/60. for k in range(3)] for j in range(3)]
                    for i in range(3)])
_MASS = (np.ones((3, 3)) + np.eye(3))/12.


class _Contacts:
    """Matched faces a|b with an electrical (g, S/m^2) and a thermal (h, W/(m^2 K)) conductance per area.

    A contact is a layer of zero thickness with S = 0, the limit of a uniform thin layer:

        j = g (V_a - V_b),   heat leaving a = h (T_a - T_b) - g (V_a - V_b)^2/2,
        heat entering b = h (T_a - T_b) + g (V_a - V_b)^2/2,

    so half of the contact's Joule heat g (V_a - V_b)^2 enters each side, whether or not heat is conducted
    across. These are total heat rates: the Peltier heats S_a T_a j and S_b T_b j follow from the bodies' own
    flux at their own temperatures. The integrals over the P1 traces are exact.
    """

    def __init__(self, mesh, electrical, thermal, excluded):
        self.n, self.pairs = mesh.num_nodes, []
        for name, data in (("electrical_contact_conductance", electrical), ("thermal_contact_conductance", thermal)):
            if data is not None and not isinstance(data, Mapping):
                raise ValueError(f"{name} must map pairs of exterior face tags to a conductance per area")
            refuse_live_3d(data, name)
            for pair, a, b in matched_surface_pairs(mesh, data or {}, excluded, name.replace("_conductance", "")
                                                    .replace("_", " ")):
                value = finite_scalar(data[pair], f"{name}[{pair!r}]")
                if value < 0:
                    raise ValueError(f"{name}[{pair!r}] must be >= 0")
                p = mesh.nodes[a]
                area = .5*np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
                self.pairs.append((name.startswith("electrical"), tuple(pair), a, b, value*area))

    def links(self, electrical):
        """Node pairs joined by a positive conductance of one kind."""
        joined = [np.column_stack([a.ravel(), b.ravel()]) for kind, _, a, b, w in self.pairs
                  if kind == electrical and np.all(w > 0)]
        return np.concatenate(joined) if joined else np.empty((0, 2), dtype=int)

    def rates(self, potential, temperature):
        """(current leaving each node into the contacts, heat leaving it, their absolute terms, the current of
        each electrical pair from its first to its second tag, the contacts' Joule power)."""
        out = np.zeros((4, self.n))
        currents, power = {}, 0.
        for electrical, pair, a, b, w in self.pairs:
            nodal = potential if electrical else temperature
            jump = nodal[a] - nodal[b]
            flow, size = w[:, None]*(jump@_MASS), w[:, None]*(np.abs(jump)@_MASS)
            row = 0 if electrical else 1
            for nodes, sign in ((a, 1.), (b, -1.)):
                np.add.at(out[row], nodes, sign*flow)
                np.add.at(out[row + 2], nodes, size)
            if electrical:
                currents[pair] = float(flow.sum())
                heat = w[:, None]*np.einsum("ijk,fj,fk->fi", _TRIPLE, jump, jump)
                power += float(heat.sum())
                for nodes in (a, b):
                    np.add.at(out[1], nodes, -heat/2.)
                    np.add.at(out[3], nodes, heat/2.)
        return out[0], out[1], out[2], out[3], currents, power

    def rounding(self, potential, temperature):
        """The scales w |u| of the two rates, for the rounding of their sums."""
        out = np.zeros((2, self.n))
        for electrical, _, a, b, w in self.pairs:
            nodal = np.abs(potential if electrical else temperature)
            size = w[:, None]*(nodal[a] + nodal[b])/3.
            for nodes in (a, b):
                np.add.at(out[0 if electrical else 1], nodes, size)
        return out

    def jacobian(self, potential):
        """d(current, heat leaving)/d(V, T) as a (2N, 2N) COO matrix."""
        rows, cols, data = [], [], []

        def add(i, j, block):
            rows.append(np.repeat(i, 3, axis=1).ravel())
            cols.append(np.tile(j, (1, 3)).ravel())
            data.append(block.ravel())

        for electrical, _, a, b, w in self.pairs:
            shift = 0 if electrical else self.n
            mass = w[:, None, None]*_MASS
            for i, si in ((a, 1.), (b, -1.)):
                for j, sj in ((a, 1.), (b, -1.)):
                    add(shift + i, shift + j, si*sj*mass)
            if electrical:
                slope = -w[:, None, None]*np.einsum("ijk,fk->fij", _TRIPLE, potential[a] - potential[b])
                for i in (a, b):
                    for j, sj in ((a, 1.), (b, -1.)):
                        add(self.n + i, j, sj*slope)
        shape = (2*self.n, 2*self.n)
        if not rows:
            return sp.coo_matrix(shape)
        return sp.coo_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))), shape=shape)


def _describe(mesh, cells, terminals, nodes):
    """How an error names a connected part: its regions and its terminals, or one node when it has neither."""
    words = []
    if mesh.regions is not None and mesh.region_names is not None:
        names = [mesh.region_names[i] for i in np.unique(np.asarray(mesh.regions)[cells])]
        words.append("made of region" + ("s " if len(names) > 1 else " ") + ", ".join(map(repr, names)))
    tags = [t for t, own in terminals.items() if np.any(np.isin(own, nodes))]
    if tags:
        words.append("with terminal" + ("s " if len(tags) > 1 else " ") + ", ".join(map(repr, tags)))
    return "the part " + (" ".join(words) or f"containing node {int(nodes[0])}")


def _joined(count, labels, links):
    """The components merged along node pairs: a group number per component."""
    if not len(links):
        return np.arange(count)
    ends = labels[links]
    return connected_components(sp.coo_matrix((np.ones(len(ends)), ends.T), shape=(count, count)), directed=False)[1]


def _refuse_floating(mesh, labels, count, terminals, volts, electric, thermal, thermal_nodes):
    """ValueError naming a connected part without a potential reference or without a temperature reference;
    ``electric`` and ``thermal`` group the parts that contacts and the resistor join."""
    grounded = {electric[c] for t in volts for c in np.unique(labels[terminals[t]])}
    warm = {thermal[c] for c in np.unique(labels[thermal_nodes])}
    for part in range(count):
        missing = []
        if electric[part] not in grounded:
            missing.append("electric potential (a terminal with a prescribed_electric_potential; currents and "
                           "a resistor alone leave it undetermined)")
        if thermal[part] not in warm:
            missing.append("temperature (a prescribed_temperature node or convection with a positive coefficient)")
        if missing:
            nodes = np.flatnonzero(labels == part)
            cells = np.flatnonzero(labels[mesh.tets[:, 0]] == part)
            raise ValueError(f"{_describe(mesh, cells, terminals, nodes)} floats: it has no reference for its "
                             + " and no reference for its ".join(missing))


def _lengths(vectors):
    """The norms along the last axis, of three components."""
    x, y, z = vectors[..., 0], vectors[..., 1], vectors[..., 2]
    return np.sqrt(x*x + y*y + z*z)


def _largest(local):
    """The largest magnitude of each tetrahedron's four nodal values (T, 4)."""
    a, b, c, d = np.abs(local).T
    return np.maximum(np.maximum(a, b), np.maximum(c, d))


class _System:
    """Residuals and Jacobian of the discrete equations.

    ``R_V`` (N,) is the current entering each node from outside, ``R_T`` (N,) the heat entering it: with J and q
    constant on a tetrahedron but for T in S T J (linear, integrated exactly), R_V = -int J . grad N and
    R_T = -int q . grad N + int J . grad V N, plus the convection and minus the prescribed flux. The rows of
    R_T sum to -(the electric power V . R_V), so the global energy balance holds in the discrete equations.
    """

    def __init__(self, mesh, laws, robin, load, convected, contacts):
        self.mesh, self.tets, self.n = mesh, np.asarray(mesh.tets), mesh.num_nodes
        self.gradients, self.volumes = _tet_gradients(mesh)
        if np.any(self.volumes <= 0) or not np.all(np.isfinite(self.volumes)):
            raise ValueError("the mesh must have positive finite tetrahedron volumes")
        _refuse_subnormal_volumes(self.volumes)
        self.laws, self.robin, self.load, self.convected = laws, robin.tocsr(), load, convected
        self.contacts, self.robin_size = contacts, abs(self.robin)
        lengths = _lengths(self.gradients)
        self.sizes = lengths*self.volumes[:, None]
        self.spread = self.volumes[:, None]*lengths*lengths.sum(axis=1)[:, None]
        dofs = np.concatenate([self.tets, self.n + self.tets], axis=1)
        self.rows, self.cols = np.repeat(dofs, 8, axis=1).ravel(), np.tile(dofs, (1, 8)).ravel()
        coo = robin.tocoo()
        self.robin_block = sp.coo_matrix((coo.data, (self.n + coo.row, self.n + coo.col)), shape=(2*self.n, 2*self.n))

    def _gradient(self, nodal):
        local = nodal[self.tets]
        return np.einsum("ta,tad->td", local[:, 1:] - local[:, :1], self.gradients[:, 1:])

    def fields(self, potential, temperature):
        """The element fields at a state; ValueError outside a material range."""
        (sigma, dsigma), (k, dk), (seebeck, dseebeck) = (law.evaluate(temperature) for law in self.laws)
        a, b, c, d = temperature[self.tets].T
        mean = (a + b + c + d)/4.
        grad_v, grad_t = self._gradient(potential), self._gradient(temperature)
        driving = grad_v + seebeck[:, None]*grad_t
        current = -sigma[:, None]*driving
        heat = -k[:, None]*grad_t + (seebeck*mean)[:, None]*current
        return dict(sigma=sigma, dsigma=dsigma, k=k, dk=dk, seebeck=seebeck, dseebeck=dseebeck, mean=mean,
                    grad_v=grad_v, grad_t=grad_t, driving=driving, current=current, heat=heat)

    def _scatter(self, values):
        return np.bincount(self.tets.ravel(), weights=values.ravel(), minlength=self.n)

    def residual(self, f, potential, temperature):
        """(R_V, R_T, scale_V, scale_T): the inward nodal rates and the absolute element terms in them."""
        volume, g = self.volumes[:, None], self.gradients
        into_v = -volume*np.einsum("td,tad->ta", f["current"], g)
        dissipated = np.einsum("td,td->t", f["current"], f["grad_v"])
        into_t = -volume*np.einsum("td,tad->ta", f["heat"], g) + volume*dissipated[:, None]/4.
        size, slope_v, slope_t = self.sizes, _lengths(f["grad_v"]), _lengths(f["grad_t"])
        conductance = f["sigma"]*slope_v, f["sigma"]*np.abs(f["seebeck"])*slope_t
        flow = conductance[0] + conductance[1]
        scale_v = size*flow[:, None]
        heat = f["k"]*slope_t + np.abs(f["seebeck"])*f["mean"]*flow
        scale_t = size*heat[:, None] + volume*(flow*slope_v)[:, None]/4.
        convective = self.robin@temperature
        across_v, across_t, size_v, size_t, _, _ = self.contacts.rates(potential, temperature)
        return (self._scatter(into_v) + across_v,
                self._scatter(into_t) + across_t + convective - self.load - self.convected,
                self._scatter(scale_v) + size_v,
                self._scatter(scale_t) + size_t + self.robin_size@np.abs(temperature) + np.abs(self.load)
                + np.abs(self.convected))

    def rounding(self, f, potential, temperature):
        """Nodal scales |K| |u| of the currents (A) and the heat rates (W), for the rounding of their sums."""
        spread = self.spread
        v, t = _largest(potential[self.tets]), _largest(temperature[self.tets])
        amperes = f["sigma"]*(v + np.abs(f["seebeck"])*t)
        watts = f["k"]*t + np.abs(f["seebeck"])*t*amperes
        contact_v, contact_t = self.contacts.rounding(potential, temperature)
        return self._scatter(spread*amperes[:, None]) + contact_v, self._scatter(spread*watts[:, None]) + contact_t

    def jacobian(self, f, potential):
        """d(R_V, R_T)/d(V, T) as a (2N, 2N) COO matrix."""
        g, volume = self.gradients, self.volumes
        blocks = np.empty((len(self.tets), 8, 8))
        stiffness = np.einsum("tad,tbd->tab", g, g)*volume[:, None, None]
        sigma, seebeck, mean = f["sigma"], f["seebeck"], f["mean"]
        # dJ/dV_b = -sigma g_b;  dJ/dT_b = -sigma S g_b - (dsigma driving + sigma dS grad T)/4
        blocks[:, :4, :4] = sigma[:, None, None]*stiffness
        drift = -(f["dsigma"][:, None]*f["driving"] + (sigma*f["dseebeck"])[:, None]*f["grad_t"])/4.
        along = np.einsum("td,tad->ta", drift, g)*volume[:, None]
        blocks[:, :4, 4:] = (sigma*seebeck)[:, None, None]*stiffness - along[:, :, None]
        # R_T = V [ k grad T . g_a - S Tm J . g_a + J . grad V / 4 ]
        peltier = seebeck*mean
        ohm_v = -sigma[:, None]*np.einsum("tbd,td->tb", g, f["grad_v"]) + np.einsum("td,tbd->tb", f["current"], g)
        blocks[:, 4:, :4] = peltier[:, None, None]*blocks[:, :4, :4] + (volume[:, None]*ohm_v/4.)[:, None, :]
        ohm_t = (-(sigma*seebeck)[:, None]*np.einsum("tbd,td->tb", g, f["grad_v"])
                 + np.einsum("td,td->t", drift, f["grad_v"])[:, None])
        carried = np.einsum("td,tad->ta", f["current"], g)*volume[:, None]
        warm = np.einsum("td,tad->ta", f["grad_t"], g)*volume[:, None]
        blocks[:, 4:, 4:] = (f["k"][:, None, None]*stiffness + (f["dk"]/4.)[:, None, None]*warm[:, :, None]
                             + peltier[:, None, None]*blocks[:, :4, 4:]
                             - ((seebeck + mean*f["dseebeck"])/4.)[:, None, None]*carried[:, :, None]
                             + (volume[:, None]*ohm_t/4.)[:, None, :])
        return sp.coo_matrix((blocks.ravel(), (self.rows, self.cols)), shape=(2*self.n, 2*self.n)) \
            + self.robin_block + self.contacts.jacobian(potential)


class _LinearSolver:
    """A factored Newton matrix: the symmetric ordering with the diagonal as pivots, checked by the residual of each
    solve; refactored with threshold pivoting, then with SciPy's default ordering, when that check fails."""

    def __init__(self, matrix):
        self.matrix, self.factor = matrix, None
        self.options = [spd_options(), {**spd_options(), "diag_pivot_thresh": .1}, {"permc_spec": DEFAULT_ORDERING}]

    def __call__(self, rhs):
        while True:
            if self.factor is None:
                if not self.options:
                    raise ValueError("singular or ill-conditioned Newton system")
                try:
                    self.factor = splu(self.matrix, **self.options.pop(0))
                except RuntimeError:
                    continue
            x = self.factor.solve(rhs)
            x = x + self.factor.solve(rhs - self.matrix@x)
            if np.all(np.isfinite(x)) and np.max(np.abs(rhs - self.matrix@x)) <= 1e-8*max(np.max(np.abs(rhs)), 1e-300):
                return x
            self.factor = None


class ThermoelectricProblem3D:
    """The checked inputs of a solve, its unknowns and its Newton iteration; the steady and the transient solves
    share it. ``drive`` sets the terminal values, ``newton`` solves for one state."""

    def __init__(self, mesh, *, electrical_conductivity, thermal_conductivity, seebeck_coefficient,
                 prescribed_temperature, initial_temperature, prescribed_electric_potential, inward_current,
                 external_resistor, inward_heat_flux, convection, electrical_contact_conductance,
                 thermal_contact_conductance, temperature_tolerance, iteration_limit, stores_heat=False):
        for name, value in (("electrical_conductivity", electrical_conductivity),
                            ("thermal_conductivity", thermal_conductivity),
                            ("seebeck_coefficient", seebeck_coefficient),
                            ("prescribed_temperature", prescribed_temperature),
                            ("initial_temperature", initial_temperature),
                            ("prescribed_electric_potential", prescribed_electric_potential),
                            ("inward_current", inward_current), ("external_resistor", external_resistor),
                            ("inward_heat_flux", inward_heat_flux), ("convection", convection),
                            ("electrical_contact_conductance", electrical_contact_conductance),
                            ("thermal_contact_conductance", thermal_contact_conductance),
                            ("temperature_tolerance", temperature_tolerance), ("iteration_limit", iteration_limit)):
            refuse_text(name, value)
        if not isinstance(mesh, Mesh3D):
            raise TypeError("mesh takes a galerkin.Mesh3D")
        mesh.check()
        if not mesh.num_tets or not np.all(np.isfinite(mesh.nodes)):
            raise ValueError("the thermoelectric solve requires a nonempty mesh with finite coordinates")
        self.mesh, self.limit = mesh, positive_integer(iteration_limit, "iteration_limit")
        n = self.n = mesh.num_nodes
        laws = (_Property(mesh, electrical_conductivity, "electrical_conductivity", ConductivityModel, True),
                _Property(mesh, thermal_conductivity, "thermal_conductivity", ThermalConductivityModel, True),
                _Property(mesh, seebeck_coefficient, "seebeck_coefficient", SeebeckModel, False))
        exterior = mesh.boundary_faces()
        self.fixed = fixed = prescribed_nodes(mesh, exterior, prescribed_temperature)
        samples = list(natural_faces(mesh, exterior, fixed, inward_heat_flux, convection))
        absolute = [("prescribed_temperature", v) for v in fixed.values()]
        absolute += [("convection ambient temperature", v[1]) for kind, _, _, v in samples if kind == "convection"]
        refuse_live_3d(initial_temperature, "initial_temperature")
        start = real_array(initial_temperature, "initial_temperature")
        if start.shape not in ((), (n,)):
            raise ValueError("initial_temperature must be a scalar or an (N,) array in K")
        absolute.append(("initial_temperature", float(start.min())))
        for name, value in absolute:
            if value <= 0:
                raise ValueError(f"{name} is an absolute temperature in K and must be > 0, got {value!r}")
        self.start = np.array(np.broadcast_to(start, (n,)), dtype=float)
        self.held = np.array(sorted(fixed), dtype=int)
        self.start[self.held] = [fixed[int(i)] for i in self.held]
        if temperature_tolerance is not None:
            refuse_live_3d(temperature_tolerance, "temperature_tolerance")
            temperature_tolerance = positive_real(temperature_tolerance, "temperature_tolerance")
        self.tolerance = temperature_tolerance

        self.terminals, volts, amperes, self.resistor = _terminals(mesh, prescribed_electric_potential,
                                                                   inward_current, external_resistor)
        terminals, resistor = self.terminals, self.resistor
        tets = np.asarray(mesh.tets)
        graph = sp.coo_matrix((np.ones(3*len(tets)), (np.repeat(tets[:, 0], 3), tets[:, 1:].ravel())), shape=(n, n))
        count, self.labels = connected_components(graph, directed=False)
        warm = [f.ravel() for kind, f, _, v in samples if kind == "convection" and v[0] > 0]
        self.contacts = _Contacts(
            mesh, electrical_contact_conductance, thermal_contact_conductance,
            [f for _, f, _, _ in samples] + [np.asarray(mesh.tagged_faces[tag]) for tag in terminals])
        wires = [[terminals[resistor[0]][0], terminals[resistor[1]][0]]] if resistor else []
        self.electric = _joined(count, self.labels, np.concatenate(
            [self.contacts.links(True), np.array(wires, dtype=int).reshape(-1, 2)]))
        thermal = _joined(count, self.labels, self.contacts.links(False))
        # a body that stores heat keeps its temperature without a reference
        warm_nodes = np.arange(n) if stores_heat else np.concatenate([self.held, *warm]).astype(int)
        _refuse_floating(mesh, self.labels, count, terminals, volts, self.electric, thermal, warm_nodes)

        robin, self.outward, self.ambient = boundary_system(samples, np.zeros(n, dtype=int), np.zeros(1))
        self.system = _System(mesh, laws, robin, -self.outward, self.ambient, self.contacts)

        # Unknowns: a potential per free node, one per floating terminal, a temperature per free node.
        column = np.full(2*n, -1)
        for tag in volts:
            column[terminals[tag]] = -2
        self.floating = [t for t in terminals if t not in volts]
        for tag in self.floating:
            column[terminals[tag]] = -3
        column[n + self.held] = -2
        free = np.flatnonzero(column == -1)
        column[free] = np.arange(len(free))
        for i, tag in enumerate(self.floating):
            column[terminals[tag]] = len(free) + i
        self.first, self.size = len(free), len(free) + len(self.floating)
        member = np.flatnonzero(column >= 0)
        self.reduce = sp.csr_matrix((np.ones(len(member)), (member, column[member])), shape=(2*n, self.size))
        self.circuit = sp.csr_matrix((self.size, self.size))
        if resistor:
            siemens = 1./resistor[2]
            ends = [(self.first + self.floating.index(t) if t in self.floating else None) for t in resistor[:2]]
            entries = [(r, c, siemens*(1. if r == c else -1.)) for r in ends for c in ends
                       if r is not None and c is not None]
            self.circuit = sp.csr_matrix(([e[2] for e in entries], ([e[0] for e in entries], [e[1] for e in entries])),
                                         shape=(self.size, self.size))
        self.factor = None              # (solver, weight) kept between the steps of a transient
        self.drive(volts, amperes)

    def drive(self, volts, amperes):
        """Set the terminal potentials (V) and currents (A). The potential is solved from a datum per
        electrically joined part, so a common offset costs no digits; returns the potential it starts from."""
        self.volts = volts
        datum = np.zeros(len(self.electric))
        seen = set()
        for tag, value in volts.items():
            for part in np.unique(self.electric[self.labels[self.terminals[tag]]]):
                if part not in seen:
                    seen.add(part)
                    datum[self.electric == part] = value
        self.offset = datum[self.labels]
        self.supplied = np.zeros(self.size)
        for i, tag in enumerate(self.floating):
            self.supplied[self.first + i] = amperes.get(tag, 0.)

    def held_potential(self, potential):
        """``potential`` with the prescribed terminal values, measured from the datum."""
        out = potential.copy()
        for tag, value in self.volts.items():
            out[self.terminals[tag]] = value - self.offset[self.terminals[tag]]
        return out

    def terminal_volts(self, tag, v):
        return float(v[self.terminals[tag][0]])

    def across_resistor(self, v):
        a, b, _ = self.resistor
        return (self.terminal_volts(a, v) - self.terminal_volts(b, v)
                + self.offset[self.terminals[a][0]] - self.offset[self.terminals[b][0]])

    def evaluate(self, v, t, storage=None):
        """(fields, R_V, R_T, reduced residual, reduced scale) at a state; ValueError outside a range.
        ``storage`` is (M/dt, the previous temperature): the heat stored per second joins R_T's equation."""
        if not (np.all(np.isfinite(t)) and np.all(np.isfinite(v))) or t.min() <= 0:
            raise ValueError("the temperature must stay finite and > 0 K")
        f = self.system.fields(v, t)
        r_v, r_t, s_v, s_t = self.system.residual(f, v, t)
        if storage is not None:
            r_t = r_t + storage[0]@(t - storage[1])
            s_t = s_t + storage[0]@np.abs(t - storage[1])
        r = self.reduce.T@np.concatenate([r_v, r_t]) - self.supplied
        s = self.reduce.T@np.concatenate([s_v, s_t]) + np.abs(self.supplied)
        if self.resistor:
            # the circuit from terminal voltages, so that a fixed end enters as well
            a, b, ohm = self.resistor
            flow = self.across_resistor(v)/ohm
            for tag, sign in ((a, 1.), (b, -1.)):
                if tag in self.floating:
                    r[self.first + self.floating.index(tag)] += sign*flow
                    s[self.first + self.floating.index(tag)] += abs(flow)
        if not np.all(np.isfinite(r)):
            raise ValueError("the residual exceeds floating-point range")
        return f, r_v, r_t, r, s

    def balance(self, state, v, t, storage=None, sizes=None):
        """The global rates at a state and whether they balance; ``sizes``: ``_System.rounding`` there, if known."""
        f, r_v, r_t, r, s = state
        terminals, system = self.terminals, self.system
        currents = {tag: float(r_v[nodes].sum()) for tag, nodes in terminals.items()}
        power = float(sum(currents[tag]*self.terminal_volts(tag, v) for tag in terminals))
        reaction = np.zeros(self.n)
        reaction[self.held] = r_t[self.held]
        convected = system.robin@t - self.ambient
        imbalance = float(reaction.sum() - convected.sum() - self.outward.sum() + power)
        throughput = float(np.abs(reaction).sum() + np.abs(convected).sum() + np.abs(self.outward).sum()
                           + sum(abs(currents[tag]*self.terminal_volts(tag, v)) for tag in terminals))
        size_v, size_t = system.rounding(f, v, t) if sizes is None else sizes
        rounding = float(size_t.sum() + size_v@np.abs(v) + (system.robin_size@t).sum())
        stored = None
        if storage is not None:
            stored = storage[0]@(t - storage[1])
            imbalance -= float(stored.sum())
            throughput += float(np.abs(stored).sum())
            rounding += float((storage[0]@t).sum())
        return dict(currents=currents, power=power, reaction=reaction, convected=convected, stored=stored,
                    imbalance=imbalance, throughput=throughput,
                    balanced=balance_accepted(imbalance, throughput, rounding))

    def _factorize(self, potential, state, storage):
        """(solver of the Newton system, its weight) at a state."""
        jacobian = self.system.jacobian(state[0], potential).tocsr()
        if storage is not None:
            coo = storage[0].tocoo()
            jacobian = jacobian + sp.csr_matrix((coo.data, (self.n + coo.row, self.n + coo.col)), shape=jacobian.shape)
        matrix = (self.reduce.T@jacobian@self.reduce + self.circuit).tocsc()
        # Row and column scales from the conductances alone (sigma for V, k for T), the same for every state
        # up to the material laws: the scaled system does not depend on the unit of length.
        diagonal = np.abs(matrix.diagonal())
        largest = np.asarray(abs(matrix).max(axis=0).todense()).ravel()
        weight = 1./np.sqrt(np.where(diagonal > 0, diagonal, np.where(largest > 0, largest, 1.)))
        return _LinearSolver((sp.diags(weight)@matrix@sp.diags(weight)).tocsc()), weight

    @staticmethod
    def _closer(solver, weight, step, residual, alpha):
        """Whether the correction that a trial state still asks for, with the same factor, is below 1 - alpha/2 of the
        Newton step. A residual where the body conducts well weighs little beside an equal one elsewhere, so a step that
        carries the current out of a metal plate can raise the residual although it all but solves the problem."""
        try:
            left = solver(-weight*residual)
        except ValueError:
            return False
        return bool(np.linalg.norm(left) <= (1 - .5*alpha)*np.linalg.norm(step/weight))

    def newton(self, potential, temperature, storage=None, what="steady state", reuse=False):
        """(potential, temperature, fields, rates, history) of the converged state from a start.

        With ``reuse`` a step first tries the factorization kept from an earlier state. It is taken only when it
        cuts the residual tenfold or is below the tolerance; the acceptance of the state is the same either way.
        Such steps converge linearly and would stop just inside the balance tolerance, so an accepted state takes up
        to three more while its imbalance exceeds a hundredth of that tolerance."""
        n, system, reduce = self.n, self.system, self.reduce
        history, polished = [], 0
        import sys as _sys
        def _trace(*words):
            print("K4TRACE", what, f"it={len(history)}", *words, file=_sys.stderr, flush=True)
        try:
            state = self.evaluate(potential, temperature, storage)
        except ValueError as exc:
            raise ThermoelectricConvergenceError(f"the initial state cannot be evaluated: {exc}", history,
                                                 temperature=temperature) from exc
        eps = np.finfo(float).eps
        while True:
            r = state[3]
            tolerance = self.tolerance or 1e-9*float(temperature.max())
            accepted = None
            if reuse and self.factor is not None:
                solver, weight = self.factor
                try:
                    update = reduce@(weight*solver(-weight*r))
                    change = float(np.max(np.abs(update[n:]), initial=0.))
                    trial = self.evaluate(potential + update[:n], temperature + update[n:], storage)
                    if change <= tolerance or np.linalg.norm(weight*trial[3]) <= .1*np.linalg.norm(weight*r):
                        accepted = 1., potential + update[:n], temperature + update[n:], trial
                except ValueError as exc:
                    _trace("reuse left a range:", str(exc)[:160])
            if accepted is None:
                try:
                    if self.size:
                        self.factor = self._factorize(potential, state, storage)
                        solver, weight = self.factor
                        step = weight*solver(-weight*r)
                    else:
                        weight, step = np.zeros(0), np.zeros(0)
                except ValueError as exc:
                    raise ThermoelectricConvergenceError(
                        f"no {what} found: Newton step {len(history) + 1}: {exc}", history,
                        temperature=temperature) from exc
                update = reduce@step
                change = float(np.max(np.abs(update[n:]), initial=0.))
                merit = float(np.linalg.norm(weight*r))
                failure = None
                for halving in range(_HALVINGS + 1):
                    alpha = .5**halving
                    v, t = potential + alpha*update[:n], temperature + alpha*update[n:]
                    try:
                        trial = self.evaluate(v, t, storage)
                    except ValueError as exc:
                        failure = exc
                        _trace(f"halving {halving} left a range:", str(exc)[:160])
                        continue
                    # at the rounding level the residual no longer falls: a full step below the tolerance is taken
                    if ((halving == 0 and change <= tolerance)
                            or np.linalg.norm(weight*trial[3]) <= (1 - 1e-4*alpha)*merit
                            or self._closer(solver, weight, step, trial[3], alpha)):
                        accepted = alpha, v, t, trial
                        break
                if accepted is None:
                    _trace("no halving reduces the residual; failure kept:", repr(failure)[:160])
                    reason = "no step along the Newton direction reduces the residual"
                    if failure is not None:
                        reason += f" ({failure})"
                    raise ThermoelectricConvergenceError(
                        f"no {what} found: {reason}; the prescribed current, voltage or heat may have no "
                        f"{what} at a positive temperature", history, temperature=temperature)
            alpha, potential, temperature, state = accepted
            _trace(f"accepted alpha={alpha:g} change={change:.4g} Tmax={float(temperature.max()):.6g}")
            f, _, _, r, s = state
            sizes = size_v, size_t = system.rounding(f, potential, temperature)
            size_t = size_t + system.robin_size@temperature
            if storage is not None:
                size_t = size_t + storage[0]@temperature
            floor = reduce.T@np.concatenate([size_v, size_t])
            relative = float(np.max(np.abs(r)/np.maximum(s, np.finfo(float).tiny), initial=0.))
            history.append(ThermoelectricIteration3D(len(history) + 1, alpha, alpha*change, float(temperature.min()),
                                                     float(temperature.max()), relative))
            rates = self.balance(state, potential, temperature, storage, sizes)
            settled = np.all(np.abs(r) <= _RESIDUAL_TOLERANCE*s + 16*eps*floor)
            if alpha == 1. and change <= tolerance and settled and rates["balanced"]:
                if (reuse and polished < 3 and len(history) < self.limit
                        and abs(rates["imbalance"]) > .01*BALANCE_TOLERANCE*rates["throughput"]):
                    polished += 1
                    continue
                return potential, temperature, f, rates, tuple(history)
            if len(history) >= self.limit:
                _trace("iteration limit")
                raise ThermoelectricConvergenceError(
                    f"no {what} found in {self.limit} Newton steps (last temperature change {alpha*change:.3g} K, "
                    f"largest relative residual {relative:.3g}, energy imbalance {rates['imbalance']:.3g} W of "
                    f"{rates['throughput']:.3g} W)", history, temperature=temperature)

    def outputs(self, potential, temperature):
        """(absolute potential, {tag: V}, power of the resistor, heat leaving into contacts, contact currents,
        contact Joule power) of a converged state."""
        absolute_v = potential + self.offset
        terminal = {}
        for tag, nodes in self.terminals.items():
            terminal[tag] = self.volts.get(tag, float(absolute_v[nodes[0]]))
            absolute_v[nodes] = terminal[tag]
        taken = self.across_resistor(potential)**2/self.resistor[2] if self.resistor else 0.
        _, crossing, _, _, passed, dissipated = self.contacts.rates(potential, temperature)
        return absolute_v, terminal, taken, crossing, passed, dissipated


def solve_steady_thermoelectric_3d(
        mesh, *, electrical_conductivity, thermal_conductivity, seebeck_coefficient,
        prescribed_temperature, initial_temperature, prescribed_electric_potential=None, inward_current=None,
        external_resistor=None, inward_heat_flux=None, convection=None, electrical_contact_conductance=None,
        thermal_contact_conductance=None, temperature_tolerance=None,
        iteration_limit=50):
    """Steady potential and temperature of a thermoelectric body on a metre-based ``Mesh3D``.

    ``electrical_conductivity`` (S/m), ``thermal_conductivity`` (W/(m K)) and ``seebeck_coefficient`` (V/K, of
    either sign) are each a constant, a model (``ConductivityModel``, ``ThermalConductivityModel``,
    ``SeebeckModel``) or {region name: either}, evaluated at each tetrahedron's mean nodal temperature.

    Every temperature is absolute (K) and must be > 0; a value in degrees Celsius cannot be recognized.
    ``prescribed_temperature`` maps exterior nodes to K; ``inward_heat_flux`` maps face tags to the total
    normal heat flux entering (W/m^2, its Peltier part included) and ``convection`` to (h, ambient K). Other
    faces pass no heat. ``initial_temperature`` (K, a scalar or (N,)) is required.

    Terminals are exterior face tags, each an equipotential joined to a lead with S = 0:
    ``prescribed_electric_potential`` {tag: V}, ``inward_current`` {tag: total A, positive into the body} and
    ``external_resistor`` {(tag, tag): ohm}, one resistor outside the body. Other faces are insulated. Every
    connected part needs a prescribed potential (the resistor connects parts) and a temperature reference.

    ``electrical_contact_conductance`` (S/m^2, the inverse of a specific contact resistance) and
    ``thermal_contact_conductance`` (W/(m^2 K)) map pairs of matching coincident face tags of bodies with their
    own nodes, as in ``solve_steady_heat_3d``; the two are independent, and a pair in only one of them passes only
    that. Half of a contact's Joule heat enters each side. A positive conductance carries the reference across.

    Newton stops when the full step changes no temperature by more than ``temperature_tolerance`` (default
    1e-9 of the largest temperature), every free residual is at most 1e-10 of its row's absolute terms (or
    rounding) and the energy balance holds to 1e-10 of the absolute rates (or rounding). Otherwise, and
    when no positive temperature solves the equations, ``ThermoelectricConvergenceError``: no result.
    """
    problem = ThermoelectricProblem3D(
        mesh, electrical_conductivity=electrical_conductivity, thermal_conductivity=thermal_conductivity,
        seebeck_coefficient=seebeck_coefficient, prescribed_temperature=prescribed_temperature,
        initial_temperature=initial_temperature, prescribed_electric_potential=prescribed_electric_potential,
        inward_current=inward_current, external_resistor=external_resistor, inward_heat_flux=inward_heat_flux,
        convection=convection, electrical_contact_conductance=electrical_contact_conductance,
        thermal_contact_conductance=thermal_contact_conductance, temperature_tolerance=temperature_tolerance,
        iteration_limit=iteration_limit)
    potential, temperature, f, rates, history = problem.newton(problem.held_potential(np.zeros(problem.n)),
                                                               problem.start)
    absolute_v, terminal, taken, crossing, passed, dissipated = problem.outputs(potential, temperature)
    # Each electrically joined part carries no net current, so the datum does not enter the power.
    return SteadyThermoelectric3DResult(
        mesh, *map(readonly_copy, (absolute_v, temperature, f["current"], f["heat"], f["sigma"], f["k"], f["seebeck"])),
        MappingProxyType(terminal), MappingProxyType(rates["currents"]), readonly_copy(rates["reaction"]),
        readonly_copy(rates["convected"]), readonly_copy(problem.outward), rates["power"], taken,
        readonly_copy(crossing), MappingProxyType(passed), dissipated, rates["imbalance"],
        abs(rates["imbalance"])/max(rates["throughput"], np.finfo(float).tiny), history)
