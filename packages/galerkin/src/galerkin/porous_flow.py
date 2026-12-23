# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D Darcy flow in a rigid porous medium, steady and storage-driven transient, per metre of depth.

    S dp/dt + div q = Q_f,        q = -(kappa/mu)(grad p - rho_f g)

for the pore pressure p (Pa) on one conforming triangle mesh in metres, with the permeability kappa (m^2, a
scalar or a symmetric positive definite (2, 2) tensor, per region), the dynamic viscosity mu (Pa s), the storage
coefficient S (1/Pa; ``solve_transient_darcy`` only), the fluid source density Q_f (1/s), and optional gravity
(fluid mass density rho_f in kg/m^3 with the gravitational acceleration g in m/s^2). P1 or P2 pressure. Prescribed
pressures and inward volumetric fluxes are given per tag of ``mesh.boundary_edges``; untagged exterior edges are
impermeable. NumPy only. See docs/packages/galerkin/porous_flow.md.
"""
import math
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _double_double as dd
from . import _porous_common as pc
from .core.checks import readonly_copy
from .mesh import Mesh
from ._shared_edges import refuse_shared_edges
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._rigid_parts import separate_parts_2d, where_2d

__all__ = ["DarcyResult", "TransientDarcyResult", "solve_darcy", "solve_transient_darcy"]

_MODULE = "galerkin.porous_flow"


@dataclass(frozen=True)
class DarcyResult(ResultSurface):
    """A steady Darcy flow, per metre of depth. Arrays are read-only.

    pore_pressure (n,) Pa at the pressure dofs: the N nodes (element_order 1), or the nodes then the midpoints of
    ``edges`` (element_order 2; None for 1); darcy_velocity (M, 2) m/s, the flux q = -(kappa/mu)(grad p - rho_f g)
    at each triangle's centroid; outward_volumetric_flow_rate_per_depth {tag: m^2/s}: for a prescribed-pressure
    tag minus the residual of its rows (a row shared by several prescribing tags is split equally among them), for
    a flux tag minus the integral of its given inward flux; fluid_source_rate_per_depth (m^2/s) the integral of
    Q_f; balance_residual, (sum of the tag flow rates - source rate) / (sum of their absolute values). When
    nothing flows (a hydrostatic state) every term is rounding and the ratio is not small: read it with the flows.
    """
    pore_pressure: np.ndarray
    edges: np.ndarray | None
    element_order: int
    darcy_velocity: np.ndarray
    outward_volumetric_flow_rate_per_depth: dict
    fluid_source_rate_per_depth: float
    balance_residual: float

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "flow rates"
    UNITS = MappingProxyType({"pore_pressure": "Pa", "darcy_velocity": "m/s",
                              "outward_volumetric_flow_rate_per_depth": "m^2/s",
                              "fluid_source_rate_per_depth": "m^2/s", "balance_residual": "1"})


#: largest error of a pressure level that only storage carries on, over the size of the pressure
LEVEL_ERROR = 1e-6


@dataclass(frozen=True)
class TransientDarcyResult(ResultSurface):
    """A transient Darcy flow, per metre of depth; index 0 is the initial state. Arrays are read-only.

    time (S+1,) s; pore_pressure (S+1, n) Pa; darcy_velocity (S+1, M, 2) m/s; outward_volumetric_flow_rate_per_depth
    {tag: (S+1,) m^2/s} (index 0 is 0) as DarcyResult's, from the step's rate-form residual;
    fluid_source_rate_per_depth (S+1,) m^2/s; fluid_volume_per_depth (S+1,) m^2, the stored fluid int S p;
    fluid_balance_residual (S+1,), the scheme's own balance (a0 Z^{n+1} + a1 Z^n + a2 Z^{n-1})/dt + Q_out - Q_src
    over the largest sum of the absolute values of its terms at any step of the run, so a step at which nothing
    flows any more reads rounding, not 1 (BE a = (1, -1, 0); BDF2 (3/2, -2, 1/2) from the second step).
    Under BDF2 a plain difference of fluid_volume_per_depth differs from it by (Z^{n+1} - 2 Z^n + Z^{n-1})/(2 dt).
    """
    time: np.ndarray
    pore_pressure: np.ndarray
    edges: np.ndarray | None
    element_order: int
    time_integration: str
    darcy_velocity: np.ndarray
    outward_volumetric_flow_rate_per_depth: dict
    fluid_source_rate_per_depth: np.ndarray
    fluid_volume_per_depth: np.ndarray
    fluid_balance_residual: np.ndarray

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "flow rates and volumes"
    UNITS = MappingProxyType({"time": "s", "pore_pressure": "Pa", "darcy_velocity": "m/s",
                              "outward_volumetric_flow_rate_per_depth": "m^2/s",
                              "fluid_source_rate_per_depth": "m^2/s", "fluid_volume_per_depth": "m^2",
                              "fluid_balance_residual": "1"})


# -- shared pieces ----------------------------------------------------------------------------------------------

def element_order_of(value):
    if isinstance(value, (bool, np.bool_)) or value not in (1, 2):
        raise ValueError("element_order must be 1 (P1) or 2 (P2)")
    return int(value)


def _mapping(value, name):
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        raise ValueError(f"{name} must map tags of mesh.boundary_edges to values")
    for key in value:
        if not isinstance(key, str):
            raise ValueError(f"{name} keys must be tags of mesh.boundary_edges (str)")
    return value


class PressureBoundary:
    """Prescribed-pressure rows and given inward fluxes of one pressure space."""

    def __init__(self, mesh, scalar, boundary, prescribed, flux, transient):
        prescribed = _mapping(prescribed, "prescribed_pore_pressure")
        flux = _mapping(flux, "inward_volumetric_flux")
        both = sorted(set(prescribed) & set(flux))
        if both:
            raise ValueError(f"tag {both[0]!r} has both a prescribed_pore_pressure and an inward_volumetric_flux")
        refuse_shared_edges(lambda tag: boundary.edges(tag, "inward_volumetric_flux"), "inward_volumetric_flux", tuple(flux))
        refuse_shared_edges(lambda tag: boundary.edges(tag, "prescribed_pore_pressure"), "prescribed_pore_pressure", tuple(prescribed),
                            why="the reported flow would be split between them")
        refuse_shared_edges(lambda tag: boundary.tags.get(tag, ()), "inward_volumetric_flux", tuple(flux),
                            [("prescribed_pore_pressure", tuple(prescribed))])
        self.rows = pc.Rows()
        for tag, value in prescribed.items():
            pc.numpy_only(value, "prescribed_pore_pressure", _MODULE)
            fn = pc.sampler(value, "prescribed_pore_pressure", (), "value", transient)
            for dof in boundary.dofs(tag, "prescribed_pore_pressure", scalar.order):
                self.rows.put(dof, fn, scalar.points[dof], f"tag {tag!r}", tag)
        self.fluxes = {}
        shapes = pc.edge_shapes(scalar.order)
        for tag, value in flux.items():
            pc.numpy_only(value, "inward_volumetric_flux", _MODULE)
            fn = pc.sampler(value, "inward_volumetric_flux", (), "boundary", transient)
            points, weights, normals, dofs = boundary.edge_rule(tag, "inward_volumetric_flux")
            dofs = dofs[:, :2] if scalar.order == 1 else dofs
            self.fluxes[tag] = (fn, points, weights, normals, dofs, shapes)
        self.size = scalar.size

    def flux_load(self, t):
        """(load vector of int q_in w, {tag: int q_in ds})."""
        load = np.zeros(self.size)
        given = {}
        for tag, (fn, points, weights, normals, dofs, shapes) in self.fluxes.items():
            E, G = weights.shape
            q = fn(points.reshape(-1, 2), np.repeat(normals, G, axis=0), t).reshape(E, G)
            np.add.at(load, dofs, np.einsum("eg,eg,gi->ei", q, weights, shapes))
            given[tag] = float(np.sum(q * weights))
        return load, given

    def flows(self, residual, given):
        """{tag: outward volumetric flow rate per depth} by the sharing rule."""
        out = {tag: -value for tag, value in pc.share(residual, self.rows).items()}
        for tag, value in given.items():
            out[tag] = -value
        return out


def source_sampler(mesh, value, transient):
    """(T, Q) points, t -> Q_f at the quadrature points; None is 0."""
    if value is None:
        return None
    pc.numpy_only(value, "fluid_source_density", _MODULE)
    if callable(value):
        fn = pc.sampler(value, "fluid_source_density", (), "value", transient)
        return lambda points, t: fn(points.reshape(-1, 2), None, t).reshape(points.shape[:2])
    table = pc.per_triangle(mesh, value, "fluid_source_density")
    return lambda points, t: np.broadcast_to(table[:, None], points.shape[:2])


def source_load(scalar, fn, t):
    if fn is None:
        return np.zeros(scalar.size), 0.0
    q = fn(scalar.quadrature, t)
    return scalar.scatter(np.einsum("tq,qi,tq->ti", scalar.wq, scalar.values, q)), float(np.sum(scalar.wq * q))


def velocity(scalar, mob, rho_g, pressure):
    grad = scalar.centroid_gradient(pressure)
    if rho_g is not None:
        grad = grad - rho_g
    return -np.einsum("tde,te->td", mob, grad)


def parts_without_pressure_level(mesh, scalar, rows, storage=None):
    """(numbers of the separate parts of the mesh whose pressure level nothing sets, the part of each triangle).

    rows: the prescribed pressure rows. storage: (T,) 1/Pa in a transient flow, where the stored fluid carries the
    level on from the initial state."""
    part = separate_parts_2d(mesh.triangles, len(mesh.nodes))
    held = np.zeros(scalar.size, dtype=bool)
    held[list(rows)] = True
    sets = held[scalar.cells].any(axis=1)
    if storage is not None:
        sets |= storage > 0
    return np.setdiff1d(np.arange(part.max() + 1), part[sets]), part


def _refuse_parts_without_pressure_level(mesh, scalar, rows, storage=None):
    loose, part = parts_without_pressure_level(mesh, scalar, rows, storage)
    if len(loose):
        more = f" (and of {len(loose) - 1} more)" if len(loose) > 1 else ""
        where = where_2d(mesh, part == loose[0])
        raise ValueError(f"nothing sets the pressure level of {where}{more}: prescribe a pressure on a tag of every separate "
                         "part (prescribed_pore_pressure)" + ("" if storage is None else " or give it a storage_coefficient above 0"))


class StoredLevels:
    """Refuses a step whose storage is lost in rounding, in the parts where it alone carries the pressure level on.

    The rows of such a part add up to its stored fluid, for diffusion adds up to zero. The sum of the residual, over the
    storage of the part, is therefore the error of its pressure level."""

    def __init__(self, mesh, scalar, rows, mass, what, skeleton=None):
        self.levels, part = parts_without_pressure_level(mesh, scalar, rows)
        self.mesh, self.triangle_part, self.what = mesh, part, what
        self.off = np.zeros((2, int(part.max()) + 2))                  # errors of the levels at the last two instants
        self.judged = np.ones(scalar.size, dtype=bool)                 # the other parts: ``constrained_solve`` judges them
        self.judged[scalar.cells[np.isin(part, self.levels)]] = False
        if not len(self.levels):
            return
        count = int(part.max()) + 1
        self.part = np.full(scalar.size, count)                        # a node of no triangle is in no part
        self.part[scalar.cells] = part[:, None]
        self.count, ones = count + 1, np.ones(scalar.size)
        self.capacity = np.bincount(self.part, mass @ ones, self.count)
        if skeleton is not None:                                       # a uniform pressure also compresses the skeleton:
            stiffness, coupling, held = skeleton                       # g K^-1 g >= (g g)^2 / (g K g)
            push = coupling @ ones
            push[held] = 0.0
            owner = np.full(len(push), count)
            entries = coupling.tocoo()
            owner[entries.row] = self.part[entries.col]
            square, energy = np.bincount(owner, push ** 2, self.count), np.bincount(owner, push * (stiffness @ push), self.count)
            self.capacity += np.divide(square ** 2, energy, out=np.zeros(self.count), where=energy > 0)

    def check(self, residual, pressure, previous, coefficients, step):
        """residual: of the pressure rows, as flow rates; coefficients: (a0, a1, a2) of the time scheme.

        The level error of a step stays in the stored fluid, so the errors follow the scheme and add up with their signs."""
        if not len(self.levels):
            return
        size = np.zeros(self.count)
        np.maximum.at(size, self.part, np.maximum(np.abs(pressure), np.abs(previous)))
        a0, a1, a2 = coefficients
        new = np.divide(step * np.bincount(self.part, residual, self.count), self.capacity, out=np.zeros(self.count),
                        where=self.capacity > 0)
        self.off = np.stack([(new - a1 * self.off[0] - a2 * self.off[1]) / a0, self.off[0]])
        error = np.abs(self.off[0])
        lost = self.levels[error[self.levels] > LEVEL_ERROR * size[self.levels]]
        if len(lost):
            first = lost[0]
            off = error[first] / size[first]
            raise ValueError(f"{self.what}: the pressure level of {where_2d(self.mesh, self.triangle_part == first)} is lost in rounding "
                             f"(off by about {off:.1g} of the pressure, all steps together): the fluid that a time step of {step:.4g} s stores there is too "
                             "small against what could flow. Take shorter time steps, check storage_coefficient, or prescribe a pressure on "
                             "the part")


def _check_mesh(mesh):
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")


def _frozen(value):
    return readonly_copy(np.asarray(value))


def _balance(flows, source):
    terms = list(flows.values()) + [-source]
    scale = sum(abs(v) for v in terms)
    return float(sum(terms) / scale) if scale > 0 else 0.0


# -- steady ------------------------------------------------------------------------------------------------------

def solve_darcy(mesh, *, permeability, dynamic_viscosity, prescribed_pore_pressure, inward_volumetric_flux=None,
                fluid_source_density=None, fluid_mass_density=None, gravitational_acceleration=None,
                element_order=1):
    """Solve -div((kappa/mu)(grad p - rho_f g)) = Q_f for the steady pore pressure p; returns a DarcyResult.

    permeability: kappa in m^2, a scalar > 0 or a symmetric positive definite (2, 2) array, or {region name: one
        of them}; dynamic_viscosity: mu in Pa s > 0, a scalar or region table.
    prescribed_pore_pressure: {tag of mesh.boundary_edges: Pa, or a callback (points (Q, 2)) -> (Q,)}, held at every
        pressure dof on the tag's edges (nodes and, with P2, edge midpoints).
    inward_volumetric_flux: {tag: m/s entering the body, or a callback (points, outward_normals) -> (Q,)}.
        A tag may not have both. Untagged exterior edges are impermeable.
    fluid_source_density: Q_f in 1/s (volume of fluid per volume per second), a scalar, region table or callback
        (points (Q, 2)) -> (Q,); None is 0.
    fluid_mass_density (kg/m^3, scalar or region table) with gravitational_acceleration ((2,) m/s^2): together,
        the gravity part of the flux; give both or neither.
    element_order: 1 (P1) or 2 (P2).
    Raises ValueError for invalid input or a separate part of the mesh without a prescribed pressure.
    """
    for name, value in (("permeability", permeability), ("dynamic_viscosity", dynamic_viscosity),
                        ("fluid_source_density", fluid_source_density), ("fluid_mass_density", fluid_mass_density),
                        ("gravitational_acceleration", gravitational_acceleration)):
        refuse_text(name, value)
    for name, value in (("prescribed_pore_pressure", prescribed_pore_pressure),
                        ("inward_volumetric_flux", inward_volumetric_flux)):
        refuse_tagged_text(name, value)
    for name, value in (("permeability", permeability), ("dynamic_viscosity", dynamic_viscosity),
                        ("fluid_mass_density", fluid_mass_density),
                        ("gravitational_acceleration", gravitational_acceleration)):
        pc.numpy_only(value, name, _MODULE)
    _check_mesh(mesh)
    order = element_order_of(element_order)
    mob = pc.mobility(mesh, permeability, dynamic_viscosity)
    rho_g = pc.gravity(mesh, fluid_mass_density, gravitational_acceleration)
    scalar = pc.Scalar(mesh, order)
    boundary = pc.Boundary(mesh, scalar.space)
    data = PressureBoundary(mesh, scalar, boundary, prescribed_pore_pressure, inward_volumetric_flux, transient=False)
    if not data.rows.entries:
        raise ValueError("prescribed_pore_pressure must hold at least one tag: a steady Darcy flow needs a pressure level")
    _refuse_parts_without_pressure_level(mesh, scalar, data.rows.entries)
    H = pc.diffusion(scalar, mob)
    src_fn = source_sampler(mesh, fluid_source_density, transient=False)
    src, source_rate = source_load(scalar, src_fn, None)
    flux, given = data.flux_load(None)
    rhs = src + flux + pc.gravity_load(scalar, mob, rho_g)
    p, residual = pc.constrained_solve(H, rhs, data.rows.values(None), {}, 0, "solve_darcy",
                                       apply=lambda v: pc.level_free_product(H, v),
                                       pressure=(0, np.ones(scalar.size, dtype=bool), scalar.points))
    flows = data.flows(residual, given)
    return DarcyResult(pore_pressure=_frozen(p), edges=_frozen(scalar.space.edges) if order == 2 else None,
                       element_order=order, darcy_velocity=_frozen(velocity(scalar, mob, rho_g, p)),
                       outward_volumetric_flow_rate_per_depth=MappingProxyType(flows),
                       fluid_source_rate_per_depth=source_rate, balance_residual=_balance(flows, source_rate))


# -- transient ---------------------------------------------------------------------------------------------------

def initial_field(value, size, name):
    a = np.asarray(value)
    if isinstance(value, (str, bytes)) or a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be a finite real scalar or ({size},) array")
    if a.shape == ():
        return np.full(size, float(a))
    if a.shape != (size,):
        raise ValueError(f"{name} must be a scalar or a ({size},) array (one value per pressure dof)")
    return a.astype(float)


def solve_transient_darcy(mesh, *, permeability, dynamic_viscosity, storage_coefficient, time, initial_pore_pressure,
                          prescribed_pore_pressure, inward_volumetric_flux=None, fluid_source_density=None,
                          fluid_mass_density=None, gravitational_acceleration=None, element_order=1,
                          time_integration="bdf2"):
    """Solve S dp/dt - div((kappa/mu)(grad p - rho_f g)) = Q_f; returns a TransientDarcyResult.

    The arguments of solve_darcy, plus:
    storage_coefficient: S in 1/Pa >= 0, a scalar or region table (S = 0 makes every step a steady solve;
        a separate part of the mesh with S = 0 needs a prescribed pressure).
    time: increasing nonnegative instants in s (at least two); time_integration "bdf2" (the default: one
        backward-Euler step, then BDF2; a uniform grid, to rounding) or "backward_euler" (any grid).
    initial_pore_pressure: Pa, a scalar or (n,) at the pressure dofs (n = N, or N + E with P2).
    Prescribed pressures and fluxes may also be callbacks in time: (t) -> scalar, or (points, t) for pressures
    and (points, outward_normals, t) for fluxes; a source callback is (t) or (points, t). They are sampled at the
    END of every step (the first step acts on the initial state).
    """
    for name, value in (("permeability", permeability), ("dynamic_viscosity", dynamic_viscosity),
                        ("storage_coefficient", storage_coefficient), ("time", time),
                        ("initial_pore_pressure", initial_pore_pressure), ("fluid_source_density", fluid_source_density),
                        ("fluid_mass_density", fluid_mass_density),
                        ("gravitational_acceleration", gravitational_acceleration)):
        refuse_text(name, value)
    for name, value in (("prescribed_pore_pressure", prescribed_pore_pressure),
                        ("inward_volumetric_flux", inward_volumetric_flux)):
        refuse_tagged_text(name, value)
    for name, value in (("permeability", permeability), ("dynamic_viscosity", dynamic_viscosity),
                        ("storage_coefficient", storage_coefficient), ("time", time),
                        ("initial_pore_pressure", initial_pore_pressure), ("fluid_mass_density", fluid_mass_density),
                        ("gravitational_acceleration", gravitational_acceleration)):
        pc.numpy_only(value, name, _MODULE)
    _check_mesh(mesh)
    order = element_order_of(element_order)
    times, nominal = pc.time_grid(time, time_integration)
    mob = pc.mobility(mesh, permeability, dynamic_viscosity)
    S = pc.per_triangle(mesh, storage_coefficient, "storage_coefficient", lower=0.0)
    rho_g = pc.gravity(mesh, fluid_mass_density, gravitational_acceleration)
    scalar = pc.Scalar(mesh, order)
    boundary = pc.Boundary(mesh, scalar.space)
    data = PressureBoundary(mesh, scalar, boundary, prescribed_pore_pressure, inward_volumetric_flux, transient=True)
    if not data.rows.entries and not np.any(S > 0):
        raise ValueError("with storage_coefficient 0 everywhere every step is a steady flow: prescribe a "
                         "pressure on at least one tag (prescribed_pore_pressure)")
    _refuse_parts_without_pressure_level(mesh, scalar, data.rows.entries, S)
    H = pc.diffusion(scalar, mob)
    Ms = pc.mass(scalar, S)
    gravity_rhs = pc.gravity_load(scalar, mob, rho_g)
    src_fn = source_sampler(mesh, fluid_source_density, transient=True)
    history = [initial_field(initial_pore_pressure, scalar.size, "initial_pore_pressure")]
    tags = list(dict.fromkeys([t for ts in data.rows.tags.values() for t in ts] + list(data.fluxes)))
    flows = {tag: [0.0] for tag in tags}
    _, source0 = source_load(scalar, src_fn, times[0])
    sources, volumes, balances = [source0], [float(np.sum(Ms @ history[0]))], [0.0]
    cache = {}
    levels = StoredLevels(mesh, scalar, data.rows.entries, Ms, "solve_transient_darcy")
    storage_product = dd.Product(Ms)
    for step in range(1, len(times)):
        dt = times[step] - times[step - 1]
        a0, a1, a2 = pc.coefficients(time_integration, step)
        previous = history[-1]
        older = history[-2] if len(history) > 1 else history[-1]
        A = (a0 / dt) * Ms + H
        src, source_rate = source_load(scalar, src_fn, times[step])
        flux, given = data.flux_load(times[step])
        # The last steps' storage as a pair: at a small dt its rounding in doubles, over dt, exceeds the flow rates.
        star = a1 * previous + a2 * older
        rhs = dd.add(dd.scale(storage_product((star, np.zeros_like(star))), -1.0 / dt), (src + flux + gravity_rhs, 0.0))
        p, residual = pc.constrained_solve(A, rhs, data.rows.values(times[step]), cache, pc.step_key(nominal or dt, a0),
                                           "solve_transient_darcy",
                                           apply=lambda v, c=a0 / dt: dd.add(dd.scale(storage_product(v), c),
                                                                                   pc.level_free_product(H, v)),
                                           pressure=(0, levels.judged, scalar.points))
        levels.check(residual, p, previous, (a0, a1, a2), dt)
        history.append(p)
        step_flows = data.flows(residual, given)
        for tag in tags:
            flows[tag].append(step_flows.get(tag, 0.0))
        volume = float(np.sum(Ms @ p))
        volumes.append(volume)
        sources.append(source_rate)
        combo = a0 * p + star                                                        # differenced before summing
        storage = math.fsum(np.concatenate(storage_product((combo, np.zeros_like(combo))))) / dt
        terms = [storage, *step_flows.values(), -source_rate]
        balances.append((float(sum(terms)), sum(abs(v) for v in terms)))
    largest = max((scale for _, scale in balances[1:]), default=0.0)
    balances = [0.0] + [value / largest if largest > 0 else 0.0 for value, _ in balances[1:]]
    pressure = np.array(history)
    vel = np.array([velocity(scalar, mob, rho_g, p) for p in pressure])
    return TransientDarcyResult(
        time=_frozen(times), pore_pressure=_frozen(pressure), edges=_frozen(scalar.space.edges) if order == 2 else None,
        element_order=order, time_integration=time_integration, darcy_velocity=_frozen(vel),
        outward_volumetric_flow_rate_per_depth=MappingProxyType({t: _frozen(v) for t, v in flows.items()}),
        fluid_source_rate_per_depth=_frozen(sources), fluid_volume_per_depth=_frozen(volumes),
        fluid_balance_residual=_frozen(balances))
