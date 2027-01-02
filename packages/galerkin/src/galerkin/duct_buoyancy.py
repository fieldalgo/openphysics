# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Liquid-metal flow in a long straight vertical duct that its own heating drives or holds back: velocity, potential
and temperature fully developed and solved together.

The temperature is T = G z + T'(x, y) and the density changes in the weight only (Boussinesq), so with the axial
gravity g_z the axial force balance of ``galerkin.mhd_duct`` gains -rho beta g_z (T' - T'_bulk) in the liquid. The flow
rate is given and the heat of the flow itself is left out of the balance, so G follows from the heating alone and the
system is linear. It is solved in the temperature, T' - s P T' = T'_0: P takes a temperature to the flow that its weight
drives, without net flow, and that flow to the temperature it carries. Both steps use a symmetric factorization.

Where heating holds the flow back (heated downward flow, cooled upward flow) P has positive eigenvalues, and at the
heating where the largest reaches 1/s the developed flow is no longer unique: warm liquid turns over from side to side.
Beyond that no solution is given. Equations, limits and measured errors: docs/packages/galerkin/duct_buoyancy.md.

SI units, NumPy values only.
"""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from itertools import product
from types import MappingProxyType

import numpy as np
from scipy.sparse import csr_array
from scipy.sparse.linalg import LinearOperator, eigsh, gmres
from .core.solve import splu

from ._mhd_duct_common import sample_field
from ._public import ResultSurface, refuse_text
from .core.checks import finite_scalar, positive_real, refuse_live
from .core.eigen import arpack_search
from .duct_heat import DuctHeatResult, HeatSection, wall_conditions, solve_duct_heat
from .mhd_duct import DuctFlow, MhdDuctResult, ReducedFactor

__all__ = ["BuoyantDuctResult", "CriticalHeatingError", "NearCriticalHeatingWarning", "OwnHeatWarning",
           "SymmetricOnlyWarning", "solve_buoyant_mhd_duct"]

#: Joule and viscous heat above this share of the heating raise ``OwnHeatWarning``
OWN_HEAT = 0.05
#: heating above this share of the critical one, at which buoyancy doubles what is uneven, raises
#: ``NearCriticalHeatingWarning``
NEAR_CRITICAL = 0.5
#: relative residual that the temperature equation is solved to, and what is accepted of the size of its solution: just
#: before the critical heating the solution is far larger than its right-hand side, and rounding with it
TOLERANCE, ACCEPTED = 1e-12, 1e-10


class OwnHeatWarning(UserWarning):
    """The Joule and viscous heat of the flow, which the buoyancy leaves out, is not small beside the heating.

    ``share`` is their sum over the sum of the sizes of the heatings.
    """

    def __init__(self, message, share=None):
        super().__init__(message)
        self.share = share


class CriticalHeatingError(ValueError):
    """Heating that holds the flow back reaches the critical one of the section: no developed flow is unique there.

    ``share`` is the given heating over the critical one **of the whole duct**, which a half or a quarter stands for and
    which is the lower of the two: 1/share of the heating is what the duct admits.
    """

    def __init__(self, message, share=None):
        super().__init__(message)
        self.share = share


class NearCriticalHeatingWarning(UserWarning):
    """Heating that holds the flow back comes near the critical one, and buoyancy enlarges every unevenness.

    ``share`` is the given heating over the critical one of the whole duct, between 0.5 and 1: a difference between two
    sides in heating, field or shape is up to about 1/(1 - share) times as large in the temperature, and the flow that
    it drives grows with it.
    """

    def __init__(self, message, share=None):
        super().__init__(message)
        self.share = share


class SymmetricOnlyWarning(UserWarning):
    """A half or a quarter was solved, and in the whole duct a flow that is not symmetric takes over at less heating.

    ``share`` is the given heating over that at which the whole duct loses its symmetric flow, above 1.
    """

    def __init__(self, message, share=None):
        super().__init__(message)
        self.share = share


@dataclass(frozen=True)
class BuoyantDuctResult(ResultSurface):
    """The flow and the temperature of ``solve_buoyant_mhd_duct``.

    ``flow`` is a ``galerkin.mhd_duct.MhdDuctResult``. Its ``pressure_gradient`` is -dp/dz without the weight of liquid
    at the bulk temperature: the pressure of the resting column is not in it. Its power balance is that of a flow without
    buoyancy: against the weight at the bulk temperature, a mean weighted with the velocity, the buoyancy does no work.
    ``heat`` is a ``galerkin.duct_heat.DuctHeatResult`` of that flow, without the flow's own heat.
    ``critical_heating_share`` is the given heating over that at which the modelled section loses its unique developed
    flow, 0 where heating helps the flow; ``whole_critical_heating_share`` the same of the whole duct that a half or a
    quarter stands for. Above 1 the solved flow is **not the one that occurs**. ``own_heat_share`` is the
    Joule and viscous heat, left out of the buoyancy, over the sum of the sizes of the heatings.
    ``relative_force_balance`` is the gap between pressure, buoyancy, wall friction and magnetic force on the liquid
    over the largest of them, ``iteration_count`` the steps of the temperature equation.
    """

    flow: MhdDuctResult
    heat: DuctHeatResult
    critical_heating_share: float
    whole_critical_heating_share: float
    own_heat_share: float
    relative_force_balance: float
    iteration_count: int

    BASIS = "planar"
    UNITS = MappingProxyType({
        "critical_heating_share": "1", "whole_critical_heating_share": "1",
        "own_heat_share": "1", "relative_force_balance": "1"})


class _Loop:
    """P and its two steps on one parity of the section: ``odd`` holds the symmetry sides about which it is odd."""

    def __init__(self, duct, section, groups, odd=()):
        self.duct = duct
        size = duct.size
        self.mass = section.square(np.einsum("qi,qj,tq->tij", section.shapes, section.shapes,
                                              section.weights*section.liquid[:, None], optimize=True))
        self.odd = bool(len(odd))
        if self.odd:
            self.flow, still = _odd_flow(duct, odd)
        else:
            self.flow, still = duct.factor(), np.zeros(0, dtype=int)
            self.driven = self.flow.solve(duct.push)
            self.per_gradient = duct.flow_rate(self.driven)
        index, _first = section.group(groups)
        held = np.zeros(size, dtype=bool)
        held[np.unique(index[still])] = True
        self.gauge = None if self.odd else index[0]
        if not self.odd:
            held[self.gauge] = True                                        # the temperature is known up to a constant
        names = np.unique(index[~held[index]])
        self.names = names
        row = np.full(size, -1)
        row[names] = np.arange(len(names))
        kept = np.flatnonzero(row[index] >= 0)
        self.reduce = csr_array((np.ones(len(kept)), (kept, row[index[kept]])), shape=(size, len(names)))
        self.stiffness = (self.reduce.T@section.stiffness()@self.reduce).tocsc()
        self.factor = splu(self.stiffness, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                           options={"SymmetricMode": True})

    def driven_flow(self, temperature):
        """(2 (N + E),) the flow without net flow rate, and its pressure gradient, that a load M T drives."""
        load = np.concatenate([self.mass@temperature, np.zeros(self.duct.size)])
        solution = self.flow.solve(load)
        if self.odd:
            return solution, 0.0
        gradient = -self.duct.flow_rate(solution)/self.per_gradient
        return solution+gradient*self.driven, gradient

    def carried(self, value):
        """K^-1 M W M of a reduced temperature: what the flow that it drives carries, as a temperature."""
        velocity = self.driven_flow(self.reduce@value)[0][:self.duct.size]
        return self.factor.solve(self.reduce.T@(self.mass@velocity))

    def largest(self):
        """The largest eigenvalue of K^-1 M W M, W the driven flow: 1 over it is the critical coupling."""
        count = self.stiffness.shape[0]

        def flow(x):
            velocity = self.driven_flow(self.reduce@np.ravel(x))[0][:self.duct.size]
            return self.reduce.T@(self.mass@velocity)
        start = self.reduce.T@(self.mass@np.sin(1+np.arange(self.duct.size)))
        value = arpack_search(eigsh, LinearOperator((count, count), matvec=flow, dtype=float), k=1, M=self.stiffness,
                              Minv=LinearOperator((count, count), matvec=lambda x: self.factor.solve(np.ravel(x)), dtype=float),
                              which="LA", v0=self.factor.solve(start), return_eigenvectors=False)
        return float(value[0])


def _critical_shares(duct, section, groups, loop, coupling):
    """(share of the modelled section, of the whole duct): the size of ``coupling`` over the critical one."""
    if coupling >= 0:
        return 0.0, 0.0
    share = whole = -coupling*loop.largest()
    lines = _symmetry_lines(duct)
    for chosen in product((False, True), repeat=len(lines)):
        if any(chosen):
            odd = [line for line, taken in zip(lines, chosen, strict=True) if taken]
            whole = max(whole, -coupling*_Loop(duct, section, groups, odd).largest())
    return share, whole


def _symmetry_lines(duct):
    """[(rows of the exterior edges on one straight symmetry side, whether the field lies along it)]."""
    boundary, points = duct.boundary, duct.points
    sides = np.flatnonzero(~boundary.no_slip)
    if not len(sides):
        return []
    normal, size = boundary.normal[sides], np.ptp(points, axis=0).max()
    offset = np.sum(normal*(points[boundary.edges[sides, 2]]-points[0]), axis=1)/size
    _, line = np.unique(np.round(np.column_stack([normal, offset]), 6), axis=0, return_inverse=True)
    out = []
    for k in range(line.max()+1):
        rows = sides[line.ravel() == k]
        n = boundary.normal[rows[0]]
        b = sample_field(duct.field, points[boundary.edges[rows, 2]])
        out.append((rows, bool(abs(b@[-n[1], n[0]]).max() > abs(b@n).max())))
    return out


def _odd_flow(duct, sides):
    """(factorization, unknowns that are 0) of the flow that is odd about the symmetry ``sides``.

    There the velocity is 0 and the potential has the other parity: 0 where the field crosses the side, free where it
    lies along it. Prescribed potentials belong to the even part. An electrode that reaches such a side is 0.
    """
    boundary, size = duct.boundary, duct.size
    still = np.unique(np.concatenate([boundary.edges[rows].ravel() for rows, _along in sides]))
    zero = [boundary.edges[rows].ravel() for rows, along in sides if not along]
    freed = [np.unique(boundary.edges[rows]) for rows, along in sides if along]
    groups = []
    for _label, dofs, value in boundary.electrodes:
        if any(np.all(np.isin(dofs, side)) for side in freed):
            continue                                                       # the side's own potential: free now
        if value is not None or np.any(np.isin(dofs, still)):
            zero.append(dofs)
        else:
            groups.append(dofs)
    index = np.zeros(2*size, dtype=int)
    index[duct.walls.still] = index[still] = -1
    if zero:
        index[size+np.concatenate(zero)] = -1
    elif groups:
        index[size+groups.pop(0)] = -1
    else:
        index[size] = -1
    for dofs in groups:
        index[size+dofs[1:]] = -2
    free = index == 0
    index[free] = np.arange(np.count_nonzero(free))
    for dofs in groups:
        index[size+dofs] = index[size+dofs[0]]
    return ReducedFactor(duct.matrix, duct.apply, index), still


def _rounded_down(value):
    """A positive limit in four significant digits, never above it."""
    unit = 10.0**(np.floor(np.log10(value))-3)
    return f"{np.floor(value/unit*(1+1e-12))*unit:.4g}"


def _one_value(mesh, value, name, liquid, positive=True):
    """The one value of a property in the liquid."""
    from .materials import region_property
    refuse_text(name, value)
    refuse_live(value, name)
    if isinstance(value, Mapping) and mesh.region_names is not None:
        solid = {mesh.region_names[k] for k in np.unique(np.asarray(mesh.regions)[~liquid]).tolist()}
        value = {**value, **dict.fromkeys(solid, 1.0)}
    every = np.broadcast_to(np.asarray(region_property(mesh, value, name, positive=positive), dtype=float),
                            (len(liquid),))[liquid]
    if np.ptp(every) > 1e-12*abs(every).max():
        raise ValueError(f"{name} must be one value in the liquid: buoyancy with several liquids is not covered")
    return float(every[0])


def solve_buoyant_mhd_duct(mesh, *, dynamic_viscosity, electrical_conductivity, magnetic_flux_density,
                           volumetric_flow_rate, mass_density, isobaric_expansion_coefficient,
                           axial_gravitational_acceleration, thermal_conductivity, volumetric_heat_capacity,
                           inward_heat_flux=None, axially_uniform_heat=None, heat_source_density=None,
                           wall_sheet_conductance=None, prescribed_electric_potential=None, floating_electrodes=(),
                           velocity_symmetry=(), solid_regions=()) -> BuoyantDuctResult:
    """Solve the fully developed flow and temperature of a vertical duct with buoyancy, in SI.

    mass_density, isobaric_expansion_coefficient: rho in kg/m^3 > 0 and beta in 1/K >= 0 of the liquid, one value each.
    axial_gravitational_acceleration: g_z in m/s^2, the part of gravity along +z: -9.81 where +z points upwards.
    volumetric_flow_rate: m^3/s along +z, not 0. A pressure gradient cannot be given: what a gauge at two heights reads
        holds the weight of the liquid column too, whose size depends on the temperature it is taken at.
    The other arguments are those of ``galerkin.mhd_duct.solve_mhd_duct`` (the field lies in the section) and of
    ``galerkin.duct_heat.solve_duct_heat``. The liquid has one rho_c.

    Heating that holds the flow back is refused (``CriticalHeatingError``) from the point on at which the developed flow
    is not unique; the message says how much is admissible. On a half or a quarter section that point is the symmetric
    flow's, and
    ``SymmetricOnlyWarning`` appears where the whole duct has lost its symmetric flow before. Above half of the whole
    duct's critical heating ``NearCriticalHeatingWarning`` says how many times buoyancy enlarges a difference
    between two sides: the answer then says little about a duct that is not heated evenly. ``OwnHeatWarning`` names
    Joule and viscous heat above 5 % of the heating: it is not in the buoyancy. Whether the flow is steady is not
    looked at. The length after which a duct is developed is not either: ``solve_duct_heat_entry`` takes a flow that the
    heat does not change. Raises TypeError for text and for JAX or PyTorch values, ValueError for other bad input.
    """
    for name, value in (("volumetric_flow_rate", volumetric_flow_rate),
                        ("axial_gravitational_acceleration", axial_gravitational_acceleration),
                        ("heat_source_density", heat_source_density)):
        refuse_text(name, value)
        refuse_live(value, name)
    rate = finite_scalar(volumetric_flow_rate, "volumetric_flow_rate")
    if rate == 0:
        raise ValueError("volumetric_flow_rate must not be 0: without a net flow no temperature is fully developed")
    gravity = finite_scalar(axial_gravitational_acceleration, "axial_gravitational_acceleration")
    duct = DuctFlow(mesh, dynamic_viscosity, electrical_conductivity, magnetic_flux_density, wall_sheet_conductance,
                    prescribed_electric_potential, floating_electrodes, velocity_symmetry, solid_regions, stacklevel=3)
    liquid = duct.walls.liquid
    density = positive_real(_one_value(mesh, mass_density, "mass_density", liquid), "mass_density")
    expansion = _one_value(mesh, isobaric_expansion_coefficient, "isobaric_expansion_coefficient", liquid, False)
    if expansion < 0:
        raise ValueError("isobaric_expansion_coefficient must be >= 0")
    _one_value(mesh, volumetric_heat_capacity, "volumetric_heat_capacity", liquid)
    buoyancy = -density*expansion*gravity                                       # N/m^3 upwards along +z per K

    factor = duct.factor()
    driven, held = factor.solve(duct.push), factor.solve(-duct.apply(duct.given))+duct.given
    base_gradient = (rate-duct.flow_rate(held))/duct.flow_rate(driven)
    base = base_gradient*driven+held
    forced = duct.result(base, base_gradient, density)
    heating = dict(thermal_conductivity=thermal_conductivity, volumetric_heat_capacity=volumetric_heat_capacity,
                   inward_heat_flux=inward_heat_flux, axially_uniform_heat=axially_uniform_heat,
                   heat_source_density=heat_source_density, joule_heating=False, viscous_heating=False)
    first = solve_duct_heat(forced, **heating)
    section = HeatSection(forced, thermal_conductivity, volumetric_heat_capacity, False, False)
    fluxes, uniform, _none = wall_conditions(section.boundary, mesh.boundary_edges, inward_heat_flux,
                                               axially_uniform_heat)
    groups = [tags for tags, _value in uniform]
    coupling = first.axial_temperature_gradient*section.net/rate*buoyancy        # T' + coupling K^-1 M W M T' = T'_0
    loop = _Loop(duct, section, groups)
    share, whole = _critical_shares(duct, section, groups, loop, coupling)
    if share >= 1:
        raise CriticalHeatingError(
            f"the heating holds the flow back too much: it is {whole:.6g} times that at which the developed flow of "
            "the whole duct stops being unique, and warm liquid turns over from side to side. Give less than "
            f"{_rounded_down(1/whole)} times the heating (an axial_temperature_gradient below "
            f"{_rounded_down(abs(first.axial_temperature_gradient)/whole)} K/m), or a larger flow rate", whole)

    steps, rise = [], first.temperature_rise
    right = (rise-rise[loop.gauge])[loop.names]
    if coupling != 0 and np.any(right):
        count = len(right)
        coupled = LinearOperator((count, count), dtype=float,
                                 matvec=lambda x: np.ravel(x)+coupling*loop.carried(np.ravel(x)))
        value, _stopped = gmres(
            coupled, right, rtol=TOLERANCE, restart=min(count, 200), maxiter=5, callback=steps.append,
            callback_type="pr_norm")
        if not np.linalg.norm(coupled@value-right) <= ACCEPTED*np.linalg.norm(value):
            raise ValueError(f"the coupled temperature did not reach its tolerance in {len(steps)} steps")
        extra, _gradient = loop.driven_flow(loop.reduce@value)
        rise = solve_duct_heat(duct.result(base+buoyancy*extra, base_gradient, density), **heating).temperature_rise
    extra, gradient = loop.driven_flow(rise)                                  # of the rise above the bulk temperature
    solution, gradient = base+buoyancy*extra, base_gradient+buoyancy*gradient
    flow = duct.result(solution, gradient, density)
    heat = solve_duct_heat(flow, **heating)

    size = duct.size
    lift = buoyancy*(loop.mass@heat.temperature_rise)
    inner, load = duct.apply(solution)[:size], gradient*duct.section+lift
    free = np.ones(size, dtype=bool)
    free[duct.walls.still] = False
    terms = (gradient*float(duct.section[free].sum()), float(lift.sum()), float(inner.sum()),
             float((load-inner)[~free].sum()))
    largest = max(map(abs, terms))
    supplied = float(abs(section.flux_load(fluxes)).sum()+sum(abs(value) for _tags, value in uniform)
                     + abs(section.source(heat_source_density)[0]).sum())
    own = flow.joule_power_per_depth+flow.wall_joule_power_per_depth+flow.viscous_dissipation_per_depth
    own_share = own/supplied if supplied > 0 else float("inf")
    if own_share > OWN_HEAT:
        warnings.warn(OwnHeatWarning(
            f"the Joule and viscous heat of the flow is {100*own_share:.3g} % of the heating and is not in the "
            "buoyancy", own_share), stacklevel=2)
    if whole >= 1:
        warnings.warn(SymmetricOnlyWarning(
            f"this is the symmetric flow, which is not the one that occurs: the heating is {whole:.6g} times that at "
            "which the whole duct loses it, and warm liquid turns over from side to side. Solve the whole section, "
            f"which gives the limit, with less than {_rounded_down(1/whole)} times the heating", whole), stacklevel=2)
    elif whole > NEAR_CRITICAL:
        warnings.warn(NearCriticalHeatingWarning(
            f"the heating is {whole:.4g} of that at which the duct loses its unique developed flow: buoyancy enlarges "
            f"a difference between two sides up to about {1/(1-whole):.3g} times in the temperature, and the flow with "
            "it. An uneven heating gives an answer that depends strongly on every input, and an even one an answer that "
            "the small unevenness of a real duct can change much. Give less heating or a larger flow rate", whole),
            stacklevel=2)
    return BuoyantDuctResult(
        flow, heat, float(share), float(whole), float(own_share),
        abs(float((load-inner)[free].sum()))/largest if largest > 0 else 0.0, len(steps))
