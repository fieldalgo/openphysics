# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Time-harmonic sound in a gas with viscous and thermal losses, planar and axisymmetric.

Two models of the same problem, time dependence exp(-i omega t):

- ``solve_thermoviscous_acoustics``: the linearised Navier-Stokes, continuity and energy equations for the velocity,
  the pressure and the temperature change. The mesh must resolve the viscous and thermal boundary layers.
- ``solve_boundary_layer_acoustics``: the Helmholtz equation for the pressure, the layers replaced by a wall
  condition (Berggren, Bernland and Noreland, J. Comput. Phys. 371, 633, 2018). It needs no layer mesh, and holds
  where the wall's radius of curvature and the distance between walls are large compared with the layers.

See docs/packages/galerkin/thermoviscous_acoustics.md.
"""
from dataclasses import dataclass, field
from types import MappingProxyType
import warnings

import numpy as np

from . import _flow_coordinates
from ._acoustics3d_common import complex_value as _complex_value
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._thermoviscous2d import Boundary as _Boundary
from ._thermoviscous2d import Gas as _Gas
from ._thermoviscous2d import solve_full as _solve_full
from ._thermoviscous2d import solve_layer as _solve_layer
from ._thermoviscous2d import tag_mapping as _tag_mapping
from ._thermoviscous2d import warn as _warn
from .core.checks import finite_scalar, readonly_copy
from ._interior_interfaces2d import cut as _cut
from .mesh import Mesh
from .perforated_plates import LARGEST_SPACING, PerforatedPlate, PerforatedPlateWarning, contact_impedance as _contact_impedance, spacing as _hole_spacing
from .perforated_plates import LARGEST_THICKNESS, hole_wavelength as _hole_wavelength
from .porous_acoustics import (GAS_TOLERANCE, SHEET_RATIO, PorousMaterialWarning, lies_on as _lies_on,
                               moving_wall_text as _moving_wall_text, region_fluids as _region_fluids, sheet_text as _sheet_text)

__all__ = ["AxisymmetricBoundaryLayerAcousticResult", "AxisymmetricThermoviscousResult",
           "BoundaryLayerAcousticResult", "ThermoviscousResolutionWarning", "ThermoviscousResult",
           "solve_boundary_layer_acoustics", "solve_thermoviscous_acoustics"]

#: 1 + alpha^2 c^2 T0 / cp above this with the ideal-gas default alpha = 1/T0 means the fluid is not a gas (a
#: monatomic gas has 5/3; the margin lets rounded data of one pass)
LARGEST_GAS_HEAT_CAPACITY_RATIO = 1.70
#: K; below it a value of ambient_temperature may be one in degrees Celsius: refused with a gas that cannot be, else a warning
COLDEST_GAS = 60.0
#: elements per wavelength below which the solves warn: linear pressure, then quadratic pressure
PRESSURE_ELEMENTS_PER_WAVELENGTH = (10.0, 5.0)
#: height over the thinner layer of any element reaching within two layers of a wall above which the full solve warns; a
#: mesh that starts at one layer and grows by 1.5 stays below it
LARGEST_LAYER_STEP = 2.5
#: |K| h along a wall above which the full solve warns, K the wavenumber of a channel as narrow as it is there: at 0.3 the
#: end pressure of a closed 4 um slit, 18 / |K| long, is 0.7 % off, at 0.9 8 %
LONGEST_CHANNEL_STEP = 0.3
#: wall distance and radius of curvature over the thicker layer below which the wall condition warns
LAYER_CLEARANCE = 10.0

_UNITS = {"particle_velocity": "m/s", "acoustic_pressure": "Pa", "temperature_change": "K",
          "viscous_boundary_layer_thickness": "m", "thermal_boundary_layer_thickness": "m",
          "boundary_layer_resolution": "1", "boundary_layer_end_resolution": "1"}
_FLOW = "acoustic_volume_velocity"
_POWERS = ("viscous_dissipation", "thermal_dissipation", "acoustic_input_power", "impedance_absorbed_power")


class ThermoviscousResolutionWarning(UserWarning):
    """The mesh does not resolve the boundary layers or the wavelength, or a wall is outside the range of the
    boundary-layer condition."""


def _units(names, per_depth, porous=False):
    out = {n: _UNITS[n] for n in names}
    out.update({n + ("_per_depth" if per_depth else ""): "W/m" if per_depth else "W" for n in _POWERS})
    if porous:
        for name in ("porous_dissipation", "interior_impedance_dissipation"):
            out[name + ("_per_depth" if per_depth else "")] = "W/m" if per_depth else "W"
        out["interior_transfer_impedance"] = "Pa s/m"
    out[_FLOW + ("_per_depth" if per_depth else "")] = "m^2/s" if per_depth else "m^3/s"
    return MappingProxyType(out)


_FULL = ("particle_velocity", "acoustic_pressure", "temperature_change", "viscous_boundary_layer_thickness",
         "thermal_boundary_layer_thickness", "boundary_layer_resolution", "boundary_layer_end_resolution")
_LAYER = ("acoustic_pressure", "viscous_boundary_layer_thickness", "thermal_boundary_layer_thickness")


@dataclass(frozen=True)
class ThermoviscousResult(ResultSurface):
    """A planar solution of the full model, per metre of depth; complex amplitudes, read-only arrays.

    particle_velocity (N + E, 2) and temperature_change (N + E,) at the P2 degrees of freedom: the N mesh nodes, then
    the midpoint of every mesh edge in the order of ``edges`` (E, 2); acoustic_pressure (N,) at the nodes. The powers
    are time averages: input = viscous + thermal + impedance-absorbed. acoustic_volume_velocity_per_depth is {tag: the
    complex flow int u . n ds out of the gas} of every driven, pressure and impedance tag. boundary_layer_resolution {tag: ratio} is the
    largest element height normal to each no-slip or driven edge tag over the thinner layer ("untagged" for the
    other walls); boundary_layer_end_resolution is the length along each no-slip wall of the elements where it meets a
    driven, pressure or impedance edge, over the same.
    """
    mesh: Mesh
    edges: np.ndarray
    particle_velocity: np.ndarray
    acoustic_pressure: np.ndarray
    temperature_change: np.ndarray
    viscous_dissipation_per_depth: float
    thermal_dissipation_per_depth: float
    acoustic_input_power_per_depth: float
    impedance_absorbed_power_per_depth: float
    acoustic_volume_velocity_per_depth: dict
    viscous_boundary_layer_thickness: float
    thermal_boundary_layer_thickness: float
    boundary_layer_resolution: dict
    boundary_layer_end_resolution: dict

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "powers"
    UNITS = _units(_FULL, True)


@dataclass(frozen=True)
class AxisymmetricThermoviscousResult(ResultSurface):
    """As ``ThermoviscousResult`` in (r, z), with (u_r, u_z) and powers in W over the full revolution."""
    mesh: Mesh
    edges: np.ndarray
    particle_velocity: np.ndarray
    acoustic_pressure: np.ndarray
    temperature_change: np.ndarray
    viscous_dissipation: float
    thermal_dissipation: float
    acoustic_input_power: float
    impedance_absorbed_power: float
    acoustic_volume_velocity: dict
    viscous_boundary_layer_thickness: float
    thermal_boundary_layer_thickness: float
    boundary_layer_resolution: dict
    boundary_layer_end_resolution: dict

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "powers"
    UNITS = _units(_FULL, False)


@dataclass(frozen=True)
class BoundaryLayerAcousticResult(ResultSurface):
    """A planar solution with the wall condition, per metre of depth: acoustic_pressure (N + E,) at the nodes, then
    the midpoints of ``edges``. The powers are time averages: input = viscous + thermal + impedance-absorbed + porous +
    every interior impedance's; interior_transfer_impedance is the {tag: Z} that was solved with;
    acoustic_volume_velocity_per_depth is the complex flow out of the gas through each driven or impedance tag."""
    mesh: Mesh
    edges: np.ndarray
    acoustic_pressure: np.ndarray
    viscous_dissipation_per_depth: float
    thermal_dissipation_per_depth: float
    acoustic_input_power_per_depth: float
    impedance_absorbed_power_per_depth: float
    acoustic_volume_velocity_per_depth: dict
    viscous_boundary_layer_thickness: float
    thermal_boundary_layer_thickness: float
    porous_dissipation_per_depth: float = 0.0
    interior_impedance_dissipation_per_depth: dict = field(default_factory=dict)
    interior_transfer_impedance: dict = field(default_factory=dict)

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "powers"
    UNITS = _units(_LAYER, True, True)


@dataclass(frozen=True)
class AxisymmetricBoundaryLayerAcousticResult(ResultSurface):
    """As ``BoundaryLayerAcousticResult`` in (r, z), with powers in W over the full revolution."""
    mesh: Mesh
    edges: np.ndarray
    acoustic_pressure: np.ndarray
    viscous_dissipation: float
    thermal_dissipation: float
    acoustic_input_power: float
    impedance_absorbed_power: float
    acoustic_volume_velocity: dict
    viscous_boundary_layer_thickness: float
    thermal_boundary_layer_thickness: float
    porous_dissipation: float = 0.0
    interior_impedance_dissipation: dict = field(default_factory=dict)
    interior_transfer_impedance: dict = field(default_factory=dict)

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "powers"
    UNITS = _units(_LAYER, False, True)


def _number(name, value, least=None):
    refuse_text(name, value)
    out = finite_scalar(value, name)
    if (least is None and out <= 0) or (least is not None and out < least):
        raise ValueError(f"{name} must be {'positive' if least is None else 'nonnegative'}")
    return out


def _gas(frequency, mass_density, speed_of_sound, dynamic_viscosity, bulk_viscosity, thermal_conductivity,
         specific_heat_capacity, ambient_temperature, isobaric_expansion_coefficient):
    t0 = _number("ambient_temperature", ambient_temperature)
    given = isobaric_expansion_coefficient is not None
    if given:
        refuse_text("isobaric_expansion_coefficient", isobaric_expansion_coefficient)
    alpha = finite_scalar(isobaric_expansion_coefficient, "isobaric_expansion_coefficient") if given else 1 / t0
    gas = _Gas(2 * np.pi * _number("frequency", frequency), _number("mass_density", mass_density),
               _number("speed_of_sound", speed_of_sound), _number("dynamic_viscosity", dynamic_viscosity),
               0.0 if bulk_viscosity is None else _number("bulk_viscosity", bulk_viscosity, 0.0), _number("thermal_conductivity", thermal_conductivity),
               _number("specific_heat_capacity", specific_heat_capacity), t0, alpha)
    impossible = not given and gas.gamma > LARGEST_GAS_HEAT_CAPACITY_RATIO
    if t0 < COLDEST_GAS:
        if impossible:
            raise ValueError(f"ambient_temperature is an absolute temperature in K; at {t0:g} K the other properties give a ratio of "
                             f"specific heats of {gas.gamma:.3g}, which no gas has: was it given in degrees Celsius?")
        _warn(UserWarning, f"ambient_temperature is {t0:g} K: check that it was not given in degrees Celsius, and that the properties "
                           "are those of a gas that cold")
    if impossible:
        raise ValueError(f"the ideal-gas default 1/ambient_temperature gives a ratio of specific heats of {gas.gamma:.3g}, "
                         "which no gas has: give isobaric_expansion_coefficient (1/K) for this fluid")
    return gas


def _complex_map(name, value):
    return {tag: _complex_value(v, f"{name}[{tag!r}]") for tag, v in _tag_mapping(name, value).items()}


def _impedances(value):
    out = _complex_map("specific_acoustic_impedance", value)
    for tag, z in out.items():
        if z == 0 or z.real < 0:
            raise ValueError(f"specific_acoustic_impedance[{tag!r}] must be nonzero with a nonnegative real part (a "
                             "negative one would feed power in)")
    return out


def _is_zero(value):
    """Whether a drive is a number or numbers, all 0; anything else is left for the solver to judge."""
    if isinstance(value, (list, tuple)):
        return all(_is_zero(v) for v in value)
    return not callable(value) and np.ndim(value) == 0 and value == 0 or (
        isinstance(value, np.ndarray) and value.dtype.kind in "iufc" and not np.any(value))


def _check_drive(*drives):
    """A system without a source has the zero solution, which looks like a result."""
    if all(_is_zero(v) for drive in drives for v in drive.values()):
        _warn(UserWarning, "nothing drives the gas: no nonzero velocity or pressure is prescribed, so the result is zero")


def _check_wavelength(boundary, gas, order):
    needed, longest = PRESSURE_ELEMENTS_PER_WAVELENGTH[order - 1], boundary.longest_edge()
    wavelength = 2 * np.pi * gas.c / gas.omega
    if longest * needed > wavelength:
        _warn(ThermoviscousResolutionWarning, f"the longest edge, {longest:.3g} m, is over 1/{needed:g} of the "
              f"wavelength, {wavelength:.3g} m: refine the mesh")


def _solve(mesh, gas, prescribed_velocity=None, prescribed_acoustic_pressure=None, specific_acoustic_impedance=None,
           slip_walls=(), coordinate_system="cartesian", boundary_temperature_change=None, adiabatic_walls=()):
    axisymmetric = _flow_coordinates.is_axisymmetric(coordinate_system)
    velocity = _tag_mapping("prescribed_velocity", prescribed_velocity)
    pressure = _complex_map("prescribed_acoustic_pressure", prescribed_acoustic_pressure)
    impedance = _impedances(specific_acoustic_impedance)
    _check_drive(velocity, pressure)
    boundary = _Boundary(mesh, axisymmetric, {
        "prescribed_velocity": velocity, "prescribed_acoustic_pressure": pressure,
        "specific_acoustic_impedance": impedance}, slip_walls, adiabatic_walls)
    layered = np.flatnonzero((boundary.kind == "wall") | (boundary.kind == "prescribed_velocity"))
    thinner = min(gas.delta_v, gas.delta_t)
    ratio = boundary.heights(layered) / thinner
    resolution = {tag: float(np.max(ratio[at])) for tag, at in boundary.wall_tags(layered).items()}
    coarse = {tag: value for tag, value in resolution.items() if value > 1 + 1e-9}
    if coarse:
        tag = max(coarse, key=coarse.get)
        _warn(ThermoviscousResolutionWarning, f"the elements on wall {tag!r} are {coarse[tag]:.3g} times as high as the "
              f"thinner boundary layer, {thinner:.3g} m: the wall losses are not resolved (use at most half a layer at "
              "the wall, growing by at most 1.5 out to five layers)")
    elif boundary.layer_steps(layered, thinner) > LARGEST_LAYER_STEP * thinner * (1 + 1e-9):
        step = boundary.layer_steps(layered, thinner) / thinner
        _warn(ThermoviscousResolutionWarning, f"behind the first elements at the walls, elements inside the boundary layer "
              f"are up to {step:.3g} times as high as the thinner layer, {thinner:.3g} m: the wall losses are not resolved "
              "(let heights grow by at most 1.5 from one to the next out to five layers)")
    ends, length = boundary.end_lengths()
    end_ratio = length / thinner
    end_resolution = {tag: float(np.max(end_ratio[at])) for tag, at in boundary.wall_tags(ends).items()}
    coarse = {tag: value for tag, value in end_resolution.items() if value > 1 + 1e-9}
    if coarse:
        tag = max(coarse, key=coarse.get)
        _warn(ThermoviscousResolutionWarning, f"where wall {tag!r} meets a driven or open end, its elements are "
              f"{coarse[tag]:.3g} times as long as the thinner boundary layer, {thinner:.3g} m: the wall losses near "
              "that end are not resolved (use elements at most one layer long there)")
    steps = boundary.channel_steps(gas)
    if np.max(steps, initial=0.0) > LONGEST_CHANNEL_STEP * (1 + 1e-9):
        worst = int(np.argmax(steps))
        length = float(boundary.length[boundary.wall[worst]])
        _warn(ThermoviscousResolutionWarning, f"elements up to {length:.3g} m long lie along a channel so narrow that the "
              f"sound in it changes over 1/|K| = {length / steps[worst]:.3g} m (|K| times the length is {steps[worst]:.3g}, "
              f"above {LONGEST_CHANNEL_STEP:g}): use elements of at most {length * LONGEST_CHANNEL_STEP / steps[worst]:.3g} m "
              "along it")
    _check_wavelength(boundary, gas, 1)
    fields = _solve_full(boundary, gas, velocity, pressure, impedance, boundary_temperature_change)
    return boundary, (resolution, end_resolution), fields


def _snapshot(mesh):
    return Mesh(mesh.nodes.copy(), mesh.triangles.copy(), {k: v.copy() for k, v in mesh.boundary.items()},
                {k: v.copy() for k, v in mesh.boundary_edges.items()},
                None if mesh.regions is None else mesh.regions.copy(), mesh.region_names)


def solve_thermoviscous_acoustics(mesh, *, frequency, mass_density, speed_of_sound, dynamic_viscosity,
                                  thermal_conductivity, specific_heat_capacity, ambient_temperature,
                                  bulk_viscosity=None, isobaric_expansion_coefficient=None, prescribed_velocity=None,
                                  prescribed_acoustic_pressure=None, specific_acoustic_impedance=None, slip_walls=(),
                                  adiabatic_walls=(), coordinate_system="cartesian"):
    """Solve the linearised Navier-Stokes, continuity and energy equations of a gas at rest, in SI.

    An exterior edge that no argument names is a rigid, no-slip, isothermal wall. A tag of mesh.boundary_edges or
    mesh.boundary takes one condition:

    prescribed_velocity: {tag: (u_x, u_y)} complex, or a callback (x, y) -> (..., 2), in m/s; isothermal.
    prescribed_acoustic_pressure: {tag: p}, the normal stress -p n, no shear, adiabatic.
    specific_acoustic_impedance: {tag: Z}, the normal stress -Z (u . n) n, no shear, adiabatic; Re Z >= 0.
    slip_walls: tags of rigid walls without shear or heat flux (symmetry lines, lossless walls), each parallel to a
        coordinate axis.
    adiabatic_walls: tags of rigid no-slip walls without heat flux (a wall of poor thermal conductivity).

    bulk_viscosity is 0 when omitted, and isobaric_expansion_coefficient the ideal gas's 1/ambient_temperature,
    which is refused where it gives a ratio of specific heats no gas has. coordinate_system is "cartesian" (per metre of
    depth) or "axisymmetric" (r, z). ThermoviscousResolutionWarning says when a wall element is higher than the
    thinner boundary layer, or longer than it where the wall meets a driven or open end. Returns a ThermoviscousResult or an AxisymmetricThermoviscousResult.
    """
    gas = _gas(frequency, mass_density, speed_of_sound, dynamic_viscosity, bulk_viscosity, thermal_conductivity,
               specific_heat_capacity, ambient_temperature, isobaric_expansion_coefficient)
    boundary, resolution, (u, p, temperature, powers, flow) = _solve(
        mesh, gas, prescribed_velocity, prescribed_acoustic_pressure, specific_acoustic_impedance, slip_walls,
        coordinate_system, adiabatic_walls=adiabatic_walls)
    cls = AxisymmetricThermoviscousResult if boundary.axisymmetric else ThermoviscousResult
    return cls(_snapshot(mesh), readonly_copy(boundary.space.edges), readonly_copy(u), readonly_copy(p),
               readonly_copy(temperature), *(powers[name] for name in _POWERS), flow, gas.delta_v, gas.delta_t, *resolution)


def _interior(value, gas):
    """{tag: Z} of ``interior_impedances`` at the solve's frequency."""
    out, frequency = {}, gas.omega / (2 * np.pi)
    for tag, given in _tag_mapping("interior_impedances", value).items():
        where = f"interior_impedances[{tag!r}]"
        if isinstance(given, PerforatedPlate):
            if abs(given.dynamic_viscosity / gas.eta - 1) > GAS_TOLERANCE:
                warnings.warn(f"{where} was made with dynamic_viscosity={given.dynamic_viscosity:.6g} and the solve has {gas.eta:.6g}: the "
                              "holes hold the same gas", PerforatedPlateWarning, stacklevel=3)
            if _hole_spacing(given) > LARGEST_SPACING * gas.c / frequency:
                warnings.warn(f"{where}: the holes are {_hole_spacing(given):.3g} m apart, over {LARGEST_SPACING:g} wavelengths: the plate is no "
                              "uniform surface for the sound", PerforatedPlateWarning, stacklevel=3)
            wave = _hole_wavelength(given, gas.omega, gas.rho, gas.c)
            if given.plate_thickness > LARGEST_THICKNESS * wave * (1 + 1e-9):
                warnings.warn(f"{where}: the plate is {given.plate_thickness:.3g} m thick, {given.plate_thickness / wave:.3g} times the wavelength of the "
                              f"sound in its holes, {wave:.3g} m (at most {LARGEST_THICKNESS:g}): the model lets the gas in a hole move as one piece. "
                              "Is plate_thickness in metres?", PerforatedPlateWarning, stacklevel=3)
            given = given.transfer_impedance(frequency=frequency, mass_density=gas.rho)
        z = _complex_value(given, where)
        if z == 0 or z.real < 0:
            raise ValueError(f"{where} must be nonzero with a nonnegative real part (a negative one would feed power in; "
                             "without a jump leave it out)")
        out[tag] = z
    return out


def _touch_absorbers(given, interior, interfaces, triangles, porous, gas):
    """Add to ``interior`` {tag: Z} what the absorbers that touch a PerforatedPlate do to it, by its ``porous_contact``."""
    density = np.full(len(triangles), gas.rho, dtype=complex)
    for cells, rho, _bulk in porous.values():
        density[cells] = rho
    plates = {tag: plate for tag, plate in _tag_mapping("interior_impedances", given).items() if isinstance(plate, PerforatedPlate)}
    wanted = {frozenset(pair) for tag in plates for side in interfaces[tag] for pair in side.tolist()}
    beside = {pair: density[i] for i, t in enumerate(triangles.tolist()) for k in range(3)
              if (pair := frozenset((t[k], t[k - 1]))) in wanted}
    for tag, plate in plates.items():
        where, excess = f"interior_impedances[{tag!r}]", np.array(
            [[beside[frozenset(pair)] - gas.rho for pair in side.tolist()] for side in interfaces[tag]])
        touching = bool(np.any(excess))
        if touching and plate.porous_contact is None:
            raise ValueError(f"{where}: the plate lies on a porous region. Give PerforatedPlate porous_contact=True when the absorber touches "
                             "it, which can multiply its resistance, or False when a gap of about a hole diameter or more is between them")
        if plate.porous_contact:
            if not touching:
                raise ValueError(f"{where} has porous_contact=True, and no porous region lies beside the plate")
            total, sides = excess.sum(axis=0), np.count_nonzero(excess, axis=0)         # Z is the same from both sides
            if np.any(np.abs(total - total[0]) > 1e-12 * np.abs(total).max()) or np.ptp(sides):
                raise ValueError(f"{where}: the absorbers beside the plate change along it, so it has no single impedance: give each part "
                                 "a tag of its own")
            interior[tag] += _contact_impedance(plate, gas.omega, gas.rho, total[0], int(sides[0]))


def _check_frames(velocity, given, interfaces, boundary, porous):
    """Warn where a frame that is rigid or limp would have to follow a wall or carry a sheet."""
    triangles = np.asarray(boundary.mesh.triangles)
    for name, (cells, _rho, _bulk) in porous.items():
        for tag, v in velocity.items():
            if v != 0 and np.isin(boundary.owner[boundary.groups["outward_normal_velocity", tag]], cells).any():
                warnings.warn(f"outward_normal_velocity[{tag!r}]: {_moving_wall_text(name)}", PorousMaterialWarning, stacklevel=3)
        for tag, z in _tag_mapping("interior_impedances", given).items():
            if not isinstance(z, PerforatedPlate) and complex(z).imag < -SHEET_RATIO * complex(z).real and any(
                    _lies_on(side, triangles[cells]) for side in interfaces[tag]):
                warnings.warn(f"interior_impedances[{tag!r}]: {_sheet_text(name)}", PorousMaterialWarning, stacklevel=3)


def _check_pore_gas(porous_regions, gas):
    """Warn where a material was made with another gas than the solver's, which fills the pores too."""
    for name, material in porous_regions.items():
        for key, value in (("dynamic_viscosity", gas.eta), ("thermal_conductivity", gas.k), ("specific_heat_capacity", gas.cp),
                           ("ambient_temperature", gas.t0)):
            own = getattr(material, key, value)
            if abs(own / value - 1) > GAS_TOLERANCE:
                warnings.warn(f"porous_regions[{name!r}] was made with {key}={own:.6g} and the solve has {value:.6g}: the pores hold the "
                              "same gas", PorousMaterialWarning, stacklevel=3)


def solve_boundary_layer_acoustics(mesh, *, frequency, mass_density, speed_of_sound, dynamic_viscosity,
                                   thermal_conductivity, specific_heat_capacity, ambient_temperature,
                                   isobaric_expansion_coefficient=None, outward_normal_velocity=None,
                                   prescribed_acoustic_pressure=None, specific_acoustic_impedance=None,
                                   slip_walls=(), adiabatic_walls=(), coordinate_system="cartesian",
                                   porous_regions=None, interior_impedances=None):
    """Solve the Helmholtz equation for the pressure with viscous and thermal wall losses as a boundary condition.

    On every exterior edge that no argument names (n outward, lap_t the Laplacian along the wall)

        dp/dn = -(1 + i)/2 [delta_v lap_t p - (gamma - 1) delta_t k^2 p].

    outward_normal_velocity {tag: v_n} (m/s, positive out of the fluid), prescribed_acoustic_pressure {tag: p} and
    specific_acoustic_impedance {tag: Z = p/v_n} drive and end the domain; slip_walls are lossless rigid walls, and
    adiabatic_walls keep the viscous part of the condition only. porous_regions {region name: material of
    galerkin.porous_acoustics} fills mesh regions with sound absorbers; a wall beside one is plain rigid. interior_impedances
    {tag of edges inside the mesh: a PerforatedPlate, or a complex Z = (p1 - p2) / v_n, v_n from side 1 to side 2} puts a
    thin layer there across which the pressure jumps; the result's mesh has its nodes doubled. A PerforatedPlate beside
    one of ``porous_regions`` needs its ``porous_contact``. The losses at
    corners and edges are not covered. ThermoviscousResolutionWarning says when two walls, or the radius of curvature of
    one, are within ten layer thicknesses. Returns a BoundaryLayerAcousticResult or an
    AxisymmetricBoundaryLayerAcousticResult.
    """
    gas = _gas(frequency, mass_density, speed_of_sound, dynamic_viscosity, None, thermal_conductivity,
               specific_heat_capacity, ambient_temperature, isobaric_expansion_coefficient)
    axisymmetric = _flow_coordinates.is_axisymmetric(coordinate_system)
    velocity = _complex_map("outward_normal_velocity", outward_normal_velocity)
    pressure = _complex_map("prescribed_acoustic_pressure", prescribed_acoustic_pressure)
    impedance = _impedances(specific_acoustic_impedance)
    _check_drive(velocity, pressure)
    interior, interfaces = _interior(interior_impedances, gas), None
    if interior:
        mesh, interfaces = _cut(mesh, interior, "interior_impedances")
    boundary = _Boundary(mesh, axisymmetric, {
        "outward_normal_velocity": velocity, "prescribed_acoustic_pressure": pressure,
        "specific_acoustic_impedance": impedance}, slip_walls, adiabatic_walls, interfaces)
    porous = None
    if porous_regions is not None:
        refuse_tagged_text("porous_regions", porous_regions)
        porous = _region_fluids(porous_regions, mesh.regions, mesh.region_names, boundary.longest_edge_of,
                                gas.omega / (2 * np.pi), lambda cells: (gas.rho, gas.c), 2, 3)
        _check_pore_gas(porous_regions, gas)
        for cells, _rho, _bulk in porous.values():
            boundary.back_with(cells)
    if interior:
        _touch_absorbers(interior_impedances, interior, interfaces, np.asarray(mesh.triangles), porous or {}, gas)
    if porous:
        _check_frames(velocity, interior_impedances, interfaces, boundary, porous)
    limit = LAYER_CLEARANCE * max(gas.delta_v, gas.delta_t)
    for what, size in (("distance between walls", boundary.least_wall_distance()),
                       ("radius of curvature of a wall", boundary.least_curvature_radius())):
        if size < limit * (1 - 1e-9):
            _warn(ThermoviscousResolutionWarning, f"the {what}, {size:.3g} m, is under {LAYER_CLEARANCE:g} boundary-layer "
                  "thicknesses, where the wall condition loses accuracy: use solve_thermoviscous_acoustics")
    _check_wavelength(boundary, gas, 2)
    p, powers, flow = _solve_layer(boundary, gas, velocity, pressure, impedance, porous, interior)
    cls = AxisymmetricBoundaryLayerAcousticResult if axisymmetric else BoundaryLayerAcousticResult
    return cls(_snapshot(mesh), readonly_copy(boundary.space.edges), readonly_copy(p),
               *(powers[name] for name in _POWERS), flow, gas.delta_v, gas.delta_t, powers["porous_dissipation"],
               powers["interior_impedance_dissipation"], interior)
