# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Temperature in a long straight duct with a liquid-metal flow, where velocity and temperature are fully developed.

With a heat input that does not change along the duct the temperature is T = G z + T'(x, y) far from the inlet. Its
rise G per metre follows from the heat input and the flow rate, and T' solves on the section

    rho_c u G - div(k grad T') = Q.

The flow is a ``galerkin.mhd_duct`` result and is not changed by the heat. Q is its Joule and viscous heat and any
other source; solid walls conduct and make Joule heat too. P2 temperature on the flow's mesh, one linear solve.
``solve_duct_heat_entry`` gives the temperature from the inlet on, before it is developed, with heat that may change
along the duct and walls of given temperature; it leaves out conduction along the duct.
Not covered: buoyancy, turbulence. Equations, limits and measured errors: docs/packages/galerkin/duct_heat.md.

SI units, NumPy values only.
"""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.sparse import coo_array, csr_array
from scipy.sparse.linalg import splu

from . import _p2_geometry as _p2
from ._conjugate_heat_common import source_values
from ._mhd_heat import EDGE_SHAPES, EDGE_WEIGHTS, refuse_non_flags
from ._public import ResultSurface, refuse_text
from .core.checks import finite_scalar, positive_real, readonly_copy, real_array, refuse_live
from .core.quadrature import triangle_symmetric_rule
from .materials import region_property
from .mesh import Mesh
from .mhd_duct import MhdDuctResult

__all__ = ["AxialConductionWarning", "DuctHeatEntryResult", "DuctHeatResult", "HeatingSamplingWarning",
           "solve_duct_heat", "solve_duct_heat_entry"]

#: a net flow below this share of int rho_c |u| cannot carry the heat away
NET_FLOW = 1e-9
#: a heat below this share of all heats, or a temperature difference below it of the largest, is rounding
ROUNDING = 1e-11
#: the same behind many steps of a march
MARCHED_ROUNDING = 1e-8
_SIMPSON = np.array([1.0, 1.0, 4.0])/6
_BOOLE = np.array([7.0, 32.0, 12.0, 32.0, 7.0])/90
#: ``solve_duct_heat_entry``: a speed against the net flow above this share of the largest speed is refused
BACKWARD = 1e-6
#: below this Peclet number, or where a wall's heating changes between steps by more than JUMP of its largest value,
#: conduction along the duct is warned of
LEAST_PECLET, JUMP = 50.0, 0.5
#: the last step over the first in the interval behind the inlet or behind a jump of the heating
GRADING = 32.0
#: ``developed_length``: the share of the developed wall temperature above the bulk
DEVELOPED = 0.05
#: a callback is integrated in this many parts of an interval, by 4 Gauss points each, and compared with what the
#: steps put in; a difference above MISSED of the whole is warned of
PARTS, MISSED = 16, 0.01
#: where that finds more than half of MISSED, the parts are halved, the worst first, until the integral is known to this
#: share of the whole, at most HALVINGS times: a jump inside a part is found, not guessed
INTEGRAL, HALVINGS = 1e-4, 200
#: the two-stage SDIRK method of order 2 whose last stage is the step's end
_GAMMA = 1-np.sqrt(0.5)


@dataclass(frozen=True)
class DuctHeatResult(ResultSurface):
    """The temperature of ``solve_duct_heat``; heat rates are per metre of duct length (``_per_depth``).

    ``temperature_rise`` (N + E,) K above the bulk temperature at the nodes, then at the midpoints of ``edges``. The
    bulk temperature is the mean over the section weighted with rho_c u; it grows by ``axial_temperature_gradient``
    K/m along +z. ``wall_temperature_rise`` {wall: K} is the mean along each exterior tag and along each interface of
    the liquid with a solid region ("interface with <region>"). ``maximum_wall_temperature_rise`` is the largest value
    where the liquid touches a wall, ``maximum_temperature_rise`` the largest of the section, both over the nodes and
    midpoints. ``nusselt_number`` is q D/(k dT): the mean heat flux q into the liquid through all its walls, the
    hydraulic diameter D of the flow, the liquid's mean k and the walls' mean temperature above the bulk;
    ``wall_nusselt_number`` {tag: value} is that of each exterior wall of the liquid that has a heat flux. Volume heat
    raises the wall too, so both can be negative or without meaning where it dominates; None where no net heat enters
    through the walls or dT is 0.
    ``heat_rate_per_depth`` {"walls", "source", "joule", "viscous", "thin walls": W/m} are the heat inputs, "joule"
    that of the solid walls included. ``relative_energy_balance`` is the gap between their sum and the heat the flow
    carries away, over the sum of the sizes of all heats, wall by wall.
    """

    mesh: Mesh
    edges: np.ndarray
    temperature_rise: np.ndarray
    axial_temperature_gradient: float
    wall_temperature_rise: Mapping
    maximum_wall_temperature_rise: float
    maximum_temperature_rise: float
    nusselt_number: float | None
    wall_nusselt_number: Mapping
    heat_rate_per_depth: Mapping
    relative_energy_balance: float

    BASIS = "planar"
    PER_DEPTH_KIND = "heat rates"
    UNITS = MappingProxyType({
        "temperature_rise": "K", "axial_temperature_gradient": "K/m", "wall_temperature_rise": "K",
        "maximum_wall_temperature_rise": "K", "maximum_temperature_rise": "K", "nusselt_number": "1",
        "wall_nusselt_number": "1", "heat_rate_per_depth": "W/m", "relative_energy_balance": "1"})


def _number(value, name):
    refuse_live(value, name)
    return finite_scalar(value, name)


def _number_or_callback(value, name):
    """A function of z in m."""
    if not callable(value):
        constant = _number(value, name)
        return lambda z: constant
    return lambda z: _number(value(z), f"{name}, the callback's value at z = {z:.6g} m,")


def wall_conditions(boundary, known, flux, uniform, fixed=None, read=_number):
    """({tag: W/m^2}, [(tags, W/m)], {tag: K}) after the checks: known walls, one condition an edge.
    ``known`` are the mesh's tags."""
    for name, value in (("inward_heat_flux", flux), ("axially_uniform_heat", uniform),
                        ("prescribed_temperature", fixed)):
        refuse_text(name, value)
        if value is not None and not isinstance(value, Mapping):
            raise ValueError(f"{name} must map boundary edge tags to values")
    owner = {}

    def claim(tag, name, group=()):
        if group.count(tag) > 1:
            raise ValueError(f"{name}: {tag!r} stands twice in one group")
        if tag not in boundary.members:
            raise ValueError(f"{name}: the tag {tag!r} must hold exterior edges only, at least one" if tag in known else
                             f"{name}: unknown boundary edge tag {tag!r}")
        rows = boundary.members[tag]
        if not np.all(boundary.no_slip[rows]):
            raise ValueError(f"{name}: {tag!r} " + ("is" if not np.any(boundary.no_slip[rows]) else "holds a part of")
                             + " a symmetry side of the flow; no heat crosses it")
        if tag in owner:
            raise ValueError(f"the tag {tag!r} has two thermal conditions: {owner[tag]} and {name}")
        shared = next((other for other in owner
                       if other not in group and len(np.intersect1d(boundary.members[other], rows))), None)
        if shared is not None:
            raise ValueError(f"the tags {shared!r} and {tag!r} share an edge and both have a thermal condition")
        owner[tag] = name
    fluxes, groups, temperatures = {}, [], {}
    for name, given, out in (("inward_heat_flux", flux, fluxes), ("prescribed_temperature", fixed, temperatures)):
        for tag, value in (given or {}).items():
            claim(tag, name)
            out[tag] = read(value, f"{name}[{tag!r}]")
    for key, value in (uniform or {}).items():
        tags = (key,) if isinstance(key, str) else key
        if not isinstance(tags, tuple) or not tags or not all(isinstance(tag, str) for tag in tags):
            raise ValueError("axially_uniform_heat must map a boundary edge tag, or a tuple of them that share one "
                             "temperature, to W/m")
        for tag in tags:
            claim(tag, "axially_uniform_heat", tags)
        groups.append((tags, read(value, f"axially_uniform_heat[{key!r}]")))
    return fluxes, groups, temperatures


def _solve(matrix, load, index, size):
    """The solution of the singular system with the first unknown of the reduced set at 0."""
    reduce = csr_array((np.ones(len(index)), (np.arange(len(index)), index)), shape=(len(index), size))
    small, right = (reduce.T@matrix@reduce).tocsc()[1:, 1:], (reduce.T@load)[1:]
    factor = splu(small)
    value = factor.solve(right)
    value += factor.solve(right-small@value)
    return np.concatenate([[0.0], value])[index]


class AxialConductionWarning(UserWarning):
    """``solve_duct_heat_entry`` leaves out the conduction along the duct, and here it may matter.

    ``peclet`` is the Peclet number of the flow and ``jump`` the place in m of a jump of a wall's heating, or None.
    """

    def __init__(self, message, peclet=None, jump=None):
        super().__init__(message)
        self.peclet, self.jump = peclet, jump


class HeatingSamplingWarning(UserWarning):
    """The steps of ``solve_duct_heat_entry`` missed a part of a heating, or of a wall temperature, given as a callback.

    ``name`` is the argument and its tag, ``interval`` the two places in m between which most is missing, and
    ``missed`` that part, signed, over the whole (what was put in minus what the callback holds). For a source it is the
    sum of the absolute differences over the section, so heat in the wrong place counts too.
    """

    def __init__(self, message, name=None, interval=None, missed=None):
        super().__init__(message)
        self.name, self.interval, self.missed = name, interval, missed


@dataclass(frozen=True)
class DuctHeatEntryResult(ResultSurface):
    """The temperature of ``solve_duct_heat_entry`` at P positions downstream of the inlet.

    ``positions`` (P,) m from the inlet, in the direction of the net flow. ``temperature`` (P, N + E) K at the nodes,
    then at the midpoints of ``edges``; ``bulk_temperature`` (P,) its mean weighted with rho_c u. ``wall_temperature``
    {wall: (P,) K} is the mean along each exterior tag and each interface of liquid and solid,
    ``maximum_wall_temperature`` (P,) the largest where the liquid touches a wall and ``maximum_temperature`` (P,) that
    of the section, over the nodes and midpoints. ``nusselt_number`` (P,) and ``wall_nusselt_number`` {tag: (P,)} are
    local, defined as in ``DuctHeatResult``; NaN at the inlet and where a wall is as warm as the bulk, to
    1e-11 of the absolute temperature. Of a corner between two walls of given temperature each takes half the heat.
    ``peclet_number`` is rho_c U D/k on the mean velocity and the hydraulic diameter. ``developed_length`` is the first
    of the positions from which on every heated wall's mean temperature above the bulk, and that of the hottest wall
    point, stay within 5 % of their developed values, those of ``solve_duct_heat``; without a heated wall the mean of
    all walls stands in. It is None where they do not get there, where the heating changes along the duct or where a
    wall temperature is given. ``relative_energy_balance`` is the largest gap, over the positions, between the heat put
    in since the inlet and the heat the flow carries, over the sum of their sizes.
    """

    mesh: Mesh
    edges: np.ndarray
    positions: np.ndarray
    temperature: np.ndarray
    bulk_temperature: np.ndarray
    wall_temperature: Mapping
    maximum_wall_temperature: np.ndarray
    maximum_temperature: np.ndarray
    nusselt_number: np.ndarray
    wall_nusselt_number: Mapping
    peclet_number: float
    developed_length: float | None
    relative_energy_balance: float

    BASIS = "planar"
    PER_DEPTH_KIND = "heat rates"
    UNITS = MappingProxyType({
        "positions": "m", "temperature": "K", "bulk_temperature": "K", "wall_temperature": "K",
        "maximum_wall_temperature": "K", "maximum_temperature": "K", "nusselt_number": "1", "wall_nusselt_number": "1",
        "peclet_number": "1", "developed_length": "m", "relative_energy_balance": "1"})


class HeatSection:
    """The section's geometry, properties and matrices, and the flow's own heat, for both solvers."""

    def __init__(self, flow, thermal_conductivity, volumetric_heat_capacity, joule_heating, viscous_heating):
        if not isinstance(flow, MhdDuctResult):
            raise TypeError("flow must be the MhdDuctResult of galerkin.mhd_duct.solve_mhd_duct")
        for name, value in (("thermal_conductivity", thermal_conductivity),
                            ("volumetric_heat_capacity", volumetric_heat_capacity)):
            refuse_text(name, value)
            refuse_live(value, name)
        refuse_non_flags(joule_heating=joule_heating, viscous_heating=viscous_heating)
        record, mesh = flow.heat_record, flow.mesh
        self.flow, self.mesh, self.record = flow, mesh, record
        self.boundary, self.liquid = record.boundary, record.liquid
        if isinstance(volumetric_heat_capacity, Mapping) and mesh.region_names is not None:
            solid = {mesh.region_names[k] for k in np.unique(np.asarray(mesh.regions)[~self.liquid]).tolist()}
            volumetric_heat_capacity = {**volumetric_heat_capacity, **dict.fromkeys(solid, 1.0)}
        self.conduction, capacity = (
            np.broadcast_to(np.asarray(region_property(mesh, value, name, positive=True), dtype=float),
                            (len(self.liquid),))
            for value, name in ((thermal_conductivity, "thermal_conductivity"),
                                (volumetric_heat_capacity, "volumetric_heat_capacity")))

        self.space = _p2.space(mesh)
        self.cells, self.size = self.space.cells, self.space.size
        gradient, self.area, *_rest = _p2.affine_geometry(mesh)
        bary, rule = triangle_symmetric_rule(6)
        self.weights, self.shapes = self.area[:, None]*rule, _p2.basis(bary)
        self.slopes = _p2.basis_gradients(gradient, bary)
        self.points = np.einsum("qa,tad->tqd", bary,
                                np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.triangles)])
        self.carried = capacity[:, None]*np.where(self.liquid[:, None],
                                                  flow.axial_velocity[self.cells]@self.shapes.T, 0.0)
        self.advection = self.assemble(self.carried)
        gross, self.net = float(np.sum(self.weights*abs(self.carried))), float(np.sum(self.weights*self.carried))
        if not abs(self.net) > NET_FLOW*gross:
            raise ValueError("the flow has no net flow rate: it cannot carry the heat away, and no temperature is "
                             "fully developed")
        joule, viscous = record.densities(flow, own=True)
        self.joule_heating, self.viscous_heating = bool(joule_heating), bool(viscous_heating)
        self.joule, self.viscous = joule, viscous
        self.sheet = record.sheet_heat(flow)
        self.wetted = float(record.wall_length.sum())

    def assemble(self, density):
        """int density N_i over the section."""
        return np.bincount(self.cells.ravel(),
                           np.einsum("tq,qi->ti", self.weights*density, self.shapes).ravel(), self.size)

    def on_edges(self, density):
        """int density N_i along the exterior edges, of (E, 3) values at the Gauss points."""
        local = self.boundary.length[:, None]*((density*EDGE_WEIGHTS)@EDGE_SHAPES)
        return np.bincount(self.boundary.edges.ravel(), local.ravel(), self.size)

    def flux_load(self, fluxes):
        """The load of {tag: W/m^2}."""
        given = np.zeros(len(self.boundary.edges))
        for tag, value in fluxes.items():
            given[self.boundary.members[tag]] = value
        return self.on_edges(np.repeat(given[:, None], 3, axis=1))

    def own_loads(self):
        return {"joule": self.assemble(self.joule)*self.joule_heating,
                "viscous": self.assemble(self.viscous)*self.viscous_heating,
                "thin walls": self.on_edges(self.sheet)*self.joule_heating}

    def group(self, groups):
        """(index, [first unknown of each group]): the unknowns of one group share one number."""
        index, taken, first = np.arange(self.size), np.zeros(self.size, dtype=bool), []
        for tags in groups:
            dofs = np.unique(self.boundary.edges[np.concatenate([self.boundary.members[tag] for tag in tags])])
            if np.any(taken[dofs]):
                raise ValueError(f"axially_uniform_heat: {tags} touches another group, which would then have the same "
                                 "temperature; put the tags into one group with the heat of both")
            index[dofs], taken[dofs] = dofs[0], True
            first.append(dofs[0])
        return index, first

    def square(self, local):
        return coo_array((local.ravel(), (np.repeat(self.cells, 6, axis=1).ravel(),
                                          np.tile(self.cells, (1, 6)).ravel())), shape=(self.size, self.size)).tocsr()

    def stiffness(self):
        return self.square(np.einsum("tqia,tqja,tq->tij", self.slopes, self.slopes,
                                      self.conduction[:, None]*self.weights, optimize=True))

    def transport(self):
        """int rho_c u N_i N_j, the matrix in front of dT/dz."""
        return self.square(np.einsum("qi,qj,tq->tij", self.shapes, self.shapes, self.weights*self.carried,
                                      optimize=True))

    def sides(self):
        """{exterior tag or interface with a solid region: (edges (W, 3), their lengths)}, each edge once a name."""
        boundary, record = self.boundary, self.record
        out = {}
        for tag, rows in [*boundary.members.items(),
                          *((tag, boundary.of(tag)) for tag in boundary.tags if tag not in boundary.members)]:
            rows = rows[boundary.no_slip[rows]]
            if len(rows):
                out[tag] = boundary.edges[rows], boundary.length[rows]
        inner = np.asarray(record.wall_labels[record.exterior_walls:], dtype=object)
        for name in dict.fromkeys(inner.tolist()):
            rows = record.exterior_walls+np.flatnonzero(inner == name)
            out[name] = record.wall_edges[rows], record.wall_length[rows]
        return out

    def wall_means(self, values):
        """{name of ``sides``: mean of the (N + E,) values along it}."""
        return {name: float(length@(values[edges]@_SIMPSON)/length.sum())
                for name, (edges, length) in self.sides().items()}

    def mean_wall(self, values):
        """The mean along every wall of the liquid."""
        return float(self.record.wall_length@(values[self.record.wall_edges]@_SIMPSON))/self.wetted

    def mean_conductivity(self):
        liquid, area = self.liquid, self.area
        return float(self.conduction[liquid]@area[liquid])/float(area[liquid].sum())

    def source(self, value):
        """(int Q N_i, W/m in the liquid) of a table, a callback, or an array at ``conjugate_heat``'s points."""
        if isinstance(value, np.ndarray) and value.ndim == 2:
            *_rest, places, rule, points = _p2.affine_geometry(self.mesh)
            measure, basis = self.area[:, None]*rule, _p2.basis(places)
        else:
            measure, basis, points = self.weights, self.shapes, self.points
        heat = measure*source_values(self.mesh, value, points)
        load = np.bincount(self.cells.ravel(), np.einsum("tq,qi->ti", heat, basis).ravel(), self.size)
        return load, float(heat[self.liquid].sum())

    def own_volume_heat(self):
        """W/m that the flow itself makes in the liquid."""
        liquid = self.liquid
        return float((self.weights[liquid]*(self.joule[liquid]*self.joule_heating
                                            + self.viscous[liquid]*self.viscous_heating)).sum())

    def nusselt(self, heat, perimeter, over, gross, largest, rounding=ROUNDING):
        """None where the heat, of ``gross`` in all, or the difference ``over``, of ``largest``, is mere rounding."""
        if abs(heat) <= rounding*gross or abs(over) <= ROUNDING*largest:
            return None
        return float(heat/perimeter*self.flow.hydraulic_diameter/(self.mean_conductivity()*over))

    def rows(self, tags):
        """(edges of the tags, their length, the thin walls' heat there in W/m, whether the liquid touches them all)."""
        rows = np.unique(np.concatenate([self.boundary.members[tag] for tag in tags]))
        sheet = self.boundary.length*(self.sheet@EDGE_WEIGHTS)*self.joule_heating
        return (rows, float(self.boundary.length[rows].sum()), float(sheet[rows].sum()),
                bool(np.all(self.liquid[self.boundary.owner][rows])))

    def mean_on(self, rows, values):
        length = self.boundary.length[rows]
        return float(length@(values[self.boundary.edges[rows]]@_SIMPSON))/float(length.sum())


def solve_duct_heat(flow, *, thermal_conductivity, volumetric_heat_capacity, inward_heat_flux=None,
                    axially_uniform_heat=None, heat_source_density=None, joule_heating=True,
                    viscous_heating=True) -> DuctHeatResult:
    """Solve the fully developed temperature on the section of ``flow``, in SI.

    flow: an ``MhdDuctResult`` of ``galerkin.mhd_duct.solve_mhd_duct`` with a net flow rate.
    thermal_conductivity: W/(m K) > 0, a scalar or an exact region table, of the solid walls too.
    volumetric_heat_capacity: rho_c in J/(m^3 K) > 0 of the liquid, a scalar or a region table; one of a solid region
        is not used and may be left out.
    inward_heat_flux: {edge tag: W/m^2} entering the section, the same at every point of the tag. Negative cools.
    axially_uniform_heat: {edge tag or tuple of tags: W/m} entering per metre of duct through walls that have one
        temperature round the section, as a well conducting wall gives; the flux along them is a result.
    heat_source_density: W/m^3 besides the flow's own heat, as in ``galerkin.conjugate_heat``.
    joule_heating, viscous_heating: whether the flow's own heat counts; that of its thin and solid walls is Joule heat.

    Any other exterior edge is insulated, and so is a symmetry side of the flow. Raises TypeError for text and for JAX
    or PyTorch values and ValueError for other bad input. A wall whose temperature is the same all along the duct is
    another problem, in which T' decays along z: ``solve_duct_heat_entry`` takes it.
    """
    refuse_text("heat_source_density", heat_source_density)
    refuse_live(heat_source_density, "heat_source_density")
    section = HeatSection(flow, thermal_conductivity, volumetric_heat_capacity, joule_heating, viscous_heating)
    mesh, record, net = section.mesh, section.record, section.net
    fluxes, groups, _none = wall_conditions(section.boundary, mesh.boundary_edges, inward_heat_flux,
                                             axially_uniform_heat)
    source, liquid_source = section.source(heat_source_density)
    loads = {"source": source, **section.own_loads(), "walls": section.flux_load(fluxes)}
    index, first = section.group([tags for tags, _value in groups])
    for unknown, (_tags, value) in zip(first, groups, strict=True):
        loads["walls"][unknown] += value
    rates = {name: float(loads[name].sum()) for name in ("walls", "source", "joule", "viscous", "thin walls")}
    axial = sum(rates.values())/net

    matrix = section.stiffness()
    _names, index = np.unique(index, return_inverse=True)
    load = sum(loads.values())-axial*section.advection
    rise = _solve(matrix, load, index, int(index.max())+1)
    rise -= float(section.advection@rise)/net

    scale = sum(float(abs(load).sum()) for load in loads.values())     # one wall heated and one cooled do not cancel
    size = scale, float(abs(rise).max())
    overall = section.nusselt(axial*net-(liquid_source+section.own_volume_heat()), section.wetted,
                              section.mean_wall(rise), *size)
    wall_nusselt = {}
    for tags, heat in [((tag,), value*float(section.boundary.length[section.boundary.members[tag]].sum()))
                       for tag, value in fluxes.items()]+groups:
        rows, total, sheet, wet = section.rows(tags)
        heat = heat+sheet
        if heat != 0 and wet:
            wall_nusselt.update(dict.fromkeys(tags, section.nusselt(heat, total, section.mean_on(rows, rise), *size)))
    residual = float(np.sum(matrix@rise-load))
    return DuctHeatResult(
        mesh, readonly_copy(section.space.edges), readonly_copy(rise), float(axial),
        MappingProxyType(section.wall_means(rise)), float(rise[record.wall_edges].max()), float(rise.max()), overall,
        MappingProxyType(wall_nusselt), MappingProxyType(rates), abs(residual)/scale if scale > 0 else 0.0)


def _positions(value):
    refuse_text("positions", value)
    refuse_live(value, "positions")
    out = np.atleast_1d(real_array(value, "positions")).astype(float)
    if out.ndim != 1 or not len(out) or not np.all(np.isfinite(out)) or out[0] < 0 or np.any(np.diff(out) <= 0):
        raise ValueError("positions must be increasing distances from the inlet in m, >= 0")
    if out[-1] == 0:
        raise ValueError("positions must hold a place behind the inlet")
    return out


class _March:
    """M dT/dz = -K T + F(z) with the unknowns of a group tied and those of the walls of given temperature held."""

    def __init__(self, section, index, held):
        self.stiffness, self.transport = section.stiffness(), section.transport()*np.sign(section.net)
        self.held = held
        free = np.setdiff1d(np.unique(index), np.unique(index[held]))
        row = np.full(section.size, -1)
        row[free] = np.arange(len(free))
        kept = np.flatnonzero(row[index] >= 0)
        self.reduce = csr_array((np.ones(len(kept)), (kept, row[index[kept]])), shape=(section.size, len(free)))
        self._factors = {}

    def stage(self, step, right, held):
        """T of (M/step + K) T = right, with the held unknowns at ``held``."""
        full = self.transport/step+self.stiffness
        if step not in self._factors:
            self._factors[step] = splu((self.reduce.T@full@self.reduce).tocsc())
        fixed = np.zeros(full.shape[0])
        fixed[self.held] = held
        load = self.reduce.T@(right-full@fixed)
        small = self._factors[step].solve(load)
        value = self.reduce@small+fixed
        return value+self.reduce@self._factors[step].solve(self.reduce.T@(right-full@value))

    def forget(self):
        self._factors.clear()


def _steps(length, count, graded):
    """The steps that fill an interval: equal, or growing from its start by GRADING in all."""
    if not graded:
        return np.full(count, length/count)
    sizes = GRADING**(np.arange(2*count)/(2*count-1))
    return length*sizes/sizes.sum()


def solve_duct_heat_entry(flow, *, positions, inlet_temperature, thermal_conductivity, volumetric_heat_capacity,
                          inward_heat_flux=None, axially_uniform_heat=None, prescribed_temperature=None,
                          heat_source_density=None, joule_heating=True, viscous_heating=True,
                          steps_per_interval=4) -> DuctHeatEntryResult:
    """March the temperature of a developed flow downstream from the inlet, in SI.

    flow, thermal_conductivity, volumetric_heat_capacity, joule_heating, viscous_heating: as in ``solve_duct_heat``. The
        flow may run backward nowhere, up to 1e-6 of its largest speed: there the temperature comes from downstream.
    positions: increasing distances from the inlet in m, in the direction of the net flow, at which the result is given.
        **They set the steps**: every interval between two of them is divided into ``steps_per_interval`` equal steps,
        and the first one, like any behind a jump of the heating, into twice as many that grow from its start. Put a
        position at every jump.
    inlet_temperature: K, uniform.
    inward_heat_flux {tag: W/m^2}, axially_uniform_heat {tag or tuple of tags: W/m}: as in ``solve_duct_heat``, or a
        callback(z) of the distance from the inlet in m for each.
    prescribed_temperature: {tag: K or callback(z)}, the same all along the tag at each z.
    heat_source_density: W/m^3 besides the flow's own heat: a scalar, a region table, an array of (triangles, quadrature
        points) as in ``galerkin.conjugate_heat``, or a callback(positions (Q, 2), z) -> (Q,).
    A callback is asked inside the steps only, never at a position, so that a jump there falls between two steps.

    Every other exterior edge is insulated. Conduction along the duct is left out, in the solid walls too;
    ``AxialConductionWarning`` names a Peclet number below 50, and a wall whose heating changes from one step to the
    next by more than half of its largest value; a given temperature or the source counts too.
    ``HeatingSamplingWarning`` appears when the steps put in more than 1 % too much or too little of what a callback
    holds in an interval: a peak between two positions is not seen otherwise, and one narrower than a fiftieth of an
    interval not even so. A source is compared over the section by both, not by its sum.
    ``DuctHeatEntryResult.developed_length`` uses 5 % of the developed temperature above the bulk of every heated wall
    and of the hottest wall point. Raises TypeError for text and for JAX or PyTorch values, ValueError for other bad
    input.
    """
    refuse_text("inlet_temperature", inlet_temperature)
    if not callable(heat_source_density):
        refuse_text("heat_source_density", heat_source_density)
        refuse_live(heat_source_density, "heat_source_density")
    section = HeatSection(flow, thermal_conductivity, volumetric_heat_capacity, joule_heating, viscous_heating)
    places = _positions(positions)
    inlet = _number(inlet_temperature, "inlet_temperature")
    if isinstance(steps_per_interval, (bool, np.bool_)) or not isinstance(steps_per_interval, (int, np.integer)) \
            or steps_per_interval < 1:
        raise ValueError("steps_per_interval must be a whole number >= 1")
    mesh, boundary, size = section.mesh, section.boundary, section.size
    ahead = np.sign(section.net)
    backward = max(-float((ahead*flow.axial_velocity).min()), -float((ahead*section.carried).min())
                   / float(abs(section.carried).max())*float(abs(flow.axial_velocity).max()))
    if backward > BACKWARD*float(abs(flow.axial_velocity).max()):
        raise ValueError(f"the flow runs backward somewhere on the section, up to {backward:.3g} m/s against the net "
                         "flow: its temperature there comes from downstream and cannot be marched from the inlet")
    fluxes, groups, fixed = wall_conditions(boundary, mesh.boundary_edges, inward_heat_flux, axially_uniform_heat,
                                             prescribed_temperature, _number_or_callback)
    index, first = section.group([tags for tags, _value in groups])
    holder = np.full(size, -1)
    for k, tag in enumerate(fixed):
        dofs = np.unique(boundary.edges[boundary.members[tag]])
        if np.any(np.isin(index[dofs], first)):
            raise ValueError(f"the wall {tag!r} of given temperature touches a wall of axially_uniform_heat, which has "
                             "one temperature of its own")
        holder[dofs] = k
    held = np.flatnonzero(holder >= 0)
    march = _March(section, index, held)
    own = section.own_loads()
    constant, own_heat = sum(own.values()), section.own_volume_heat()
    steady_source = None if callable(heat_source_density) else section.source(heat_source_density)

    def source_at(z):
        if steady_source is not None:
            return steady_source
        return section.source(lambda p: heat_source_density(p, z))

    asked = {**{f"inward_heat_flux[{tag!r}]": value for tag, value in fluxes.items()},
             **{f"axially_uniform_heat[{tags if len(tags) > 1 else tags[0]!r}]": value for tags, value in groups},
             **{f"prescribed_temperature[{tag!r}]": lambda z, value=value: value(z)-inlet
                for tag, value in fixed.items()}}
    if steady_source is None:
        asked["heat_source_density"] = lambda z: source_at(z)[0]                 # over the section, not its sum alone

    def heating_at(z):
        """(the walls' heating {name: value}, held temperatures, W/m in the liquid, load, values of ``asked``) at z."""
        walls = {tag: value(z) for tag, value in fluxes.items()}
        uniform = [value(z) for _tags, value in groups]
        source, liquid_source = source_at(z)
        given = [*walls.values(), *uniform, *(value(z)-inlet for value in fixed.values())]
        if steady_source is None:
            given.append(source)
        load = constant+source+section.flux_load(walls)
        for unknown, value in zip(first, uniform, strict=True):
            load[unknown] += value
        levels = np.array([value(z) for value in fixed.values()])
        walls.update({tags: v for (tags, _f), v in zip(groups, uniform, strict=True)})
        return walls, levels[holder[held]] if len(held) else np.zeros(0), own_heat+liquid_source, load, given

    temperature = np.full(size, inlet)
    bulk_row = section.advection/section.net
    shape = len(places)
    out = dict(temperature=np.empty((shape, size)), nusselt=np.full(shape, np.nan))
    wall_nusselt = {tag: np.full(shape, np.nan)
                    for tag in [*fluxes, *(t for tags, _f in groups for t in tags), *fixed]}
    supplied, gross, gap, z = 0.0, 0.0, 0.0, 0.0
    history = _Asked(places, asked)
    last = None
    for k, place in enumerate(places):
        if place > 0:
            length = place-z
            start = heating_at(z+1e-9*length)[0]
            graded = last is None or any(abs(start[name]-last[name]) > 1e-6*max(abs(start[name]), abs(last[name]))
                                         for name in start)
            for step in _steps(length, int(steps_per_interval), graded):
                inner = _GAMMA*step
                _w, level, _s, load, before = heating_at(z+inner)
                right = march.transport@temperature/inner
                stage = march.stage(inner, right+load, level)
                slope = march.transport@(stage-temperature)/inner                                  # M dT/dz
                early = slope+march.stiffness@stage                       # what the walls and sources give
                end = z+step*(1-1e-9)
                last, level, in_liquid, load, now = heating_at(end)
                carried = march.transport@temperature/inner+(1-_GAMMA)/_GAMMA*slope
                new = march.stage(inner, carried+load, level)
                rate = march.transport@(new-temperature)/inner-(1-_GAMMA)/_GAMMA*slope
                late = rate+march.stiffness@new
                heat = step*((1-_GAMMA)*early+_GAMMA*late)
                supplied, gross = supplied+float(heat.sum()), gross+float(abs(heat).sum())
                temperature, z = new, z+step
                history.step(k, step, end, before, now)
            z = float(place)
            march.forget()
            bulk = float(bulk_row@temperature)
            reaction = np.zeros(size)
            reaction[held] = (late-load)[held]
            largest = max(float(abs(temperature-bulk).max()), float(abs(temperature).max()))      # rounding is of T
            scales = float(abs(load).sum()+abs(reaction).sum()), largest, MARCHED_ROUNDING
            total = section.nusselt(float(rate.sum())-in_liquid, section.wetted, section.mean_wall(temperature)-bulk,
                                    *scales)
            out["nusselt"][k] = np.nan if total is None else total
            _local_nusselt(section, wall_nusselt, k, last, fixed, holder, reaction, temperature, bulk, scales)
            carried_away = abs(section.net)*(bulk-inlet)
            if gross > 0:
                gap = max(gap, abs(supplied-carried_away)/(gross+abs(carried_away)))
        out["temperature"][k] = temperature

    area = float(section.area[section.liquid].sum())
    peclet = abs(section.net)/area*flow.hydraulic_diameter/section.mean_conductivity()
    _warn_of_conduction(peclet, history)
    _warn_of_sampling(places, history, asked)
    values = out["temperature"]
    bulk = values@bulk_row
    walls = [section.wall_means(value) for value in values]
    steady = not fixed and steady_source is not None and history.steady
    developed = None
    if steady:
        rise = solve_duct_heat(
            flow, thermal_conductivity=thermal_conductivity, volumetric_heat_capacity=volumetric_heat_capacity,
            inward_heat_flux={tag: last[tag] for tag in fluxes},
            axially_uniform_heat={tags: last[tags] for tags, _f in groups},
            heat_source_density=heat_source_density, joule_heating=bool(joule_heating),
            viscous_heating=bool(viscous_heating)).temperature_rise
        heated = [name if isinstance(name, tuple) else (name,) for name, value in last.items() if value != 0]
        developed = _developed_length(places, values-bulk[:, None], rise, section, heated)
    return DuctHeatEntryResult(
        mesh, readonly_copy(section.space.edges), readonly_copy(places), readonly_copy(values), readonly_copy(bulk),
        MappingProxyType({name: readonly_copy(np.array([w[name] for w in walls])) for name in walls[0]}),
        readonly_copy(values[:, section.record.wall_edges].max(axis=(1, 2))), readonly_copy(values.max(axis=1)),
        readonly_copy(out["nusselt"]), MappingProxyType({tag: readonly_copy(v) for tag, v in wall_nusselt.items()}),
        float(peclet), developed, float(gap))


def _local_nusselt(section, out, k, walls, fixed, holder, reaction, temperature, bulk, scales):
    """Fill the k-th value of every heated wall of the liquid."""
    for name, value in walls.items():
        uniform = isinstance(name, tuple)
        tags = name if uniform else (name,)
        rows, total, sheet, wet = section.rows(tags)
        heat = (value if uniform else value*total)+sheet
        if wet and heat != 0:
            number = section.nusselt(heat, total, section.mean_on(rows, temperature)-bulk, *scales)
            for tag in tags:
                out[tag][k] = np.nan if number is None else number
    if not fixed:
        return
    names = {tag: np.unique(section.boundary.edges[section.boundary.members[tag]]) for tag in fixed}
    sharing = np.bincount(np.concatenate(list(names.values())), minlength=len(holder))
    for tag, dofs in names.items():
        rows, total, sheet, wet = section.rows((tag,))
        if wet:
            heat = float(np.sum(reaction[dofs]/sharing[dofs]))+sheet
            number = section.nusselt(heat, total, section.mean_on(rows, temperature)-bulk, *scales)
            out[tag][k] = np.nan if number is None else number


class _Asked:
    """What the steps read from the callbacks. A value is a number, or the load of the source over the section."""

    def __init__(self, places, names):
        self.names, self.put = list(names), [np.zeros(len(places), dtype=object) for _name in names]
        self.ends, self.sizes, self.changes = [], [], []                   # of every step; sums of absolute values
        self.first = self.last = None
        self.steady = True

    def step(self, k, length, end, before, now):
        for put, early, late in zip(self.put, before, now, strict=True):
            put[k] = put[k]+length*((1-_GAMMA)*early+_GAMMA*late)
        self.ends.append(end)
        self.sizes.append([float(np.sum(abs(value))) for value in now])
        change = [0.0 if self.last is None else float(np.sum(abs(value-old)))
                  for value, old in zip(now, self.last or now, strict=True)]
        self.changes.append(change)
        self.last, self.first = now, self.first or now
        self.steady &= all(np.all(abs(value-old) <= 1e-12*abs(value))
                           for value, old in zip(now, self.first, strict=True))


def _warn_of_conduction(peclet, history):
    reasons, position = [], None
    if peclet < LEAST_PECLET:
        reasons.append(f"the Peclet number is {peclet:.3g}, below {LEAST_PECLET:g}")
    shape = len(history.ends), len(history.names)
    sizes, changes = np.array(history.sizes).reshape(shape), np.array(history.changes).reshape(shape)
    for name, size, change in zip(history.names, sizes.T, changes.T, strict=True):
        jumps = np.flatnonzero(change > JUMP*size.max())
        if len(jumps):
            position = history.ends[jumps[0]-1]
            reasons.append(f"{name} jumps at about {position:.4g} m")
            break
    if reasons:
        warnings.warn(AxialConductionWarning(
            "conduction along the duct is left out, but "+" and ".join(reasons)+": within about one hydraulic diameter "
            "of the inlet and of a jump the temperature is too low upstream of it and its rise too steep",
            peclet, position), stacklevel=3)


def _integral(value, start, end):
    """(the integral, that of the sum of absolute values, the largest such sum) by 4 Gauss points."""
    held, size, largest = 0.0, 0.0, 0.0
    for t, w in zip(*np.polynomial.legendre.leggauss(4), strict=True):
        now = value(start+(end-start)*(1+t)/2)
        whole, share = float(np.sum(abs(now))), (end-start)*w/2
        held, size, largest = held+share*now, size+share*whole, max(largest, whole)
    return held, size, largest


def _known_integral(value, start, end, allowed):
    """The same of [start, end] to ``allowed``. Every piece is known at its ends, its middle and its quarters. A
    parabola through the first three misses the quarters wherever a jump lies in the piece, so none hides."""
    def piece(a, b, at_a, middle, at_b):
        one, other = value((3*a+b)/4), value((a+3*b)/4)
        error = (b-a)*float(np.sum(abs(one-(3*at_a+6*middle-at_b)/8))+np.sum(abs(other-(3*at_b+6*middle-at_a)/8)))
        return error, a, b, (at_a, one, middle, other, at_b)
    inset = 1e-9*(end-start)                                      # the ends are positions, which may hold a jump
    edges = np.linspace(start+inset, end-inset, PARTS+1)
    at = [value(z) for z in edges]
    pieces = [piece(a, b, at[i], value((a+b)/2), at[i+1]) for i, (a, b) in enumerate(zip(edges[:-1], edges[1:],
                                                                                         strict=True))]
    for _halving in range(HALVINGS):
        if sum(one[0] for one in pieces) <= allowed:
            break
        _error, a, b, (at_a, one, middle, other, at_b) = pieces.pop(max(range(len(pieces)), key=lambda i: pieces[i][0]))
        pieces += [piece(a, (a+b)/2, at_a, one, middle), piece((a+b)/2, b, middle, other, at_b)]
    sizes = [[float(np.sum(abs(one))) for one in values] for *_rest, values in pieces]
    return (sum((b-a)*sum(w*one for w, one in zip(_BOOLE, values, strict=True)) for _e, a, b, values in pieces),
            sum((b-a)*float(_BOOLE@size) for (_e, a, b, _v), size in zip(pieces, sizes, strict=True)),
            max(max(size) for size in sizes))


def _warn_of_sampling(places, history, asked):
    """Compare what the steps put in with the callbacks themselves, interval by interval."""
    if not asked:
        return
    starts, ends = np.concatenate([[0.0], places[:-1]]), places
    worst = None
    for (name, value), put in zip(asked.items(), history.put, strict=True):
        held, sizes, tops = {}, np.zeros(len(places)), np.zeros(len(places))
        for k in np.flatnonzero(ends > starts):
            edges = np.linspace(starts[k], ends[k], PARTS+1)
            parts = [_integral(value, a, b) for a, b in zip(edges[:-1], edges[1:], strict=True)]
            held[k] = sum(part[0] for part in parts)
            sizes[k], tops[k] = sum(part[1] for part in parts), max(part[2] for part in parts)

        def whole():
            return tops.max()*ends[-1] if name.startswith("prescribed_temperature") else sizes.sum()

        def missed(k):
            return float(np.sum(abs(put[k]-held[k])))
        first = whole()
        for k in [k for k in held if missed(k) > MISSED/2*first]:
            held[k], sizes[k], tops[k] = _known_integral(value, starts[k], ends[k], INTEGRAL*first)
        if whole() > 0:
            k = max(held, key=missed)
            share = missed(k)/whole()
            if share > MISSED and (worst is None or share > abs(worst[2])):
                net = float(np.sum(put[k]-held[k]))
                worst = name, k, float(np.copysign(share, net)), abs(net) < missed(k)/2
    if worst is not None:
        name, k, missed, moved = worst
        interval = float(starts[k]), float(ends[k])
        how = ("in the wrong part of the section" if moved else f"too {'much' if missed > 0 else 'little'}")
        warnings.warn(HeatingSamplingWarning(
            f"the steps did not follow {name} between {interval[0]:.4g} and {interval[1]:.4g} m: they put in "
            f"about {100*abs(missed):.2f} % of the whole {how}. Give more positions "
            "there, at least four across a peak and one at every jump", name, interval, missed), stacklevel=3)


def _developed_length(places, above, rise, section, heated):
    """The first place from which on every heated wall and the hottest point of all walls are near their targets."""
    def quantities(value):
        means = [section.mean_on(section.rows(tags)[0], value) for tags in heated] or [section.mean_wall(value)]
        return np.array([*means, float(value[section.record.wall_edges].max())])
    target = quantities(rise)
    found = np.array([quantities(value) for value in above])
    far = np.flatnonzero(np.any(abs(found-target) > DEVELOPED*abs(target), axis=1))
    start = far[-1]+1 if len(far) else 0
    return float(places[start]) if start < len(places) else None
