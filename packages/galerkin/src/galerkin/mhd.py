# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady laminar flow of a liquid metal in a magnetic field, planar 2D, at low magnetic Reynolds number.

The given field is not changed by the currents. Taylor-Hood velocity and pressure are solved together with the
current. The field lies either in the plane, and the current flows out of the plane under one spanwise electric
field, or it is normal to the plane, and the current closes in the plane; the current is then linear in each
triangle, exactly divergence free in it and continuous across the edges.
Walls insulate, conduct along themselves (thin walls) or are perfect conductors.
Not covered: meshed solid walls (only the fully developed ``galerkin.mhd_duct`` has them), heat, turbulence, time.
Equations, limits and measured errors: docs/packages/galerkin/mhd.md. 3D: ``galerkin.mhd3d``.

SI units per metre of depth, NumPy values only.
"""
from dataclasses import dataclass, field as _record
from types import MappingProxyType

import numpy as np

from . import _navier_stokes_common as _flow
from . import _p2_geometry as _p2
from . import _stokes_common as _stokes
from ._mhd_common import (FlowSystem, MhdConvergenceError, MhdSteadyStatesWarning, MhdWallWarning, PotentialTrace, SpanwiseField, face_table,
                          power_imbalance, read_electrodes, read_walls, solve_coupled, velocity_mass, wall_scale, warn_steady_states,
                          warn_walls)
from ._mhd_free_motion import refuse_unopposed_motion
from ._mhd_heat import HeatOfFlow, PlaneHeat
from ._mhd_layers import MhdLayerWarning, count_layers, impermeable, moves_the_flow, warn_layers
from ._public import ResultSurface, refuse_text
from .core.checks import finite_scalar, readonly_copy, real_array, refuse_live
from .core.triangles import triangle_geometry
from .materials import region_property
from .mesh import Mesh

__all__ = ["MhdConvergenceError", "MhdFlowResult", "MhdLayerWarning", "MhdSteadyStatesWarning", "MhdWallWarning",
           "solve_mhd_flow"]

MAX_UNKNOWNS = 500_000
#: a part of the field, in the plane or normal to it, up to this fraction of its largest component is rounding
ROUNDING = 1e-12


@dataclass(frozen=True)
class MhdFlowResult(HeatOfFlow, ResultSurface):
    """The flow of ``solve_mhd_flow``, per metre of depth.

    ``velocity`` (N + E, 2) m/s at the nodes, then at the midpoints of ``edges``; ``pressure`` (N,) Pa.
    ``current_density`` (M, 3) A/m^2 is the mean in each triangle, (0, 0, Jz) for a field in the plane.
    ``spanwise_electric_field`` in V/m is the one electric field out of the plane, 0 for a field out of the plane;
    ``electric_potential`` (M,) V is the mean in each triangle, of mean zero over the plane when no potential is
    prescribed, and zero for a field in the plane.
    ``reaction_current_per_depth`` {electrode: A/m} is positive into the fluid. ``volumetric_flow_rate_per_depth`` {tag:
    m^2/s} is positive outward and ``wall_shear_stress`` {tag: (E_tag,) Pa} as in ``galerkin.stokes``.
    ``wall_sheet_current_density`` {tag: (E_tag, 3) A/m} is the mean current vector along each edge of a thin wall,
    in the order of the tag's edges, and ``wall_joule_power_per_depth`` the walls' share, not part of
    ``joule_power_per_depth``.
    ``charge_imbalance`` is the largest net current of a triangle over sigma max|u| max|B| times the longest edge, and
    ``power_imbalance`` the gap in the balance of boundary work, supplied electric power, viscous and Joule power and
    convected kinetic energy over the largest of them. ``newton_residuals`` has every step, Picard first.
    ``hartmann_layer_cells`` and ``side_layer_cells`` {tag: cells across the layer} as in ``galerkin.mhd_duct``.
    ``heat_record`` holds what ``heat_source_density`` needs of the solve besides these fields.
    """

    mesh: Mesh
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    current_density: np.ndarray
    electric_potential: np.ndarray
    spanwise_electric_field: float
    reaction_current_per_depth: dict
    volumetric_flow_rate_per_depth: dict
    wall_shear_stress: dict
    viscous_dissipation_per_depth: float
    joule_power_per_depth: float
    wall_sheet_current_density: dict
    wall_joule_power_per_depth: float
    inward_electric_power_per_depth: float
    charge_imbalance: float
    power_imbalance: float
    hartmann_layer_cells: dict
    side_layer_cells: dict
    newton_residuals: tuple
    iteration_count: int
    heat_record: PlaneHeat = _record(repr=False, compare=False)

    BASIS = "planar"
    PER_DEPTH_KIND = "flow rates, currents and powers"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "current_density": "A/m^2", "electric_potential": "V",
        "spanwise_electric_field": "V/m", "reaction_current_per_depth": "A/m",
        "volumetric_flow_rate_per_depth": "m^2/s", "wall_shear_stress": "Pa", "viscous_dissipation_per_depth": "W/m",
        "joule_power_per_depth": "W/m", "wall_sheet_current_density": "A/m", "wall_joule_power_per_depth": "W/m",
        "inward_electric_power_per_depth": "W/m", "iteration_count": "1"})


def _field(value, points):
    """(..., 3) T at (..., 2) points of a constant (Bx, By, Bz) or a callback(x, y) -> (..., 3)."""
    name = "magnetic_flux_density"
    refuse_text(name, value)
    out = real_array(value(points[..., 0], points[..., 1]) if callable(value) else value, name)
    if out.shape != ((*points.shape[:-1], 3) if callable(value) else (3,)):
        raise ValueError(f"{name} must be (Bx, By, Bz), or a callback(x, y) -> (..., 3)")
    return np.broadcast_to(out, (*points.shape[:-1], 3))


def _flow_system(problem, start):
    n2 = problem.n2
    fixed = np.concatenate([problem.fixed, problem.fixed+n2])
    values = np.zeros(2*n2)
    if len(problem.fixed):
        held = np.array([problem.held[k] for k in problem.fixed.tolist()])
        values[problem.fixed], values[problem.fixed+n2] = held[:, 0], held[:, 1]
    enclosed = problem.enclosed()
    if enclosed:
        flux, scale = problem.boundary_flux(values), problem.boundary_flux(values, absolute=True)
        if abs(flux) > max(1e-12*scale, problem.rounding_flux(values)):
            raise ValueError("with velocity prescribed on the whole boundary it must carry zero net flux "
                             f"(it carries {flux:.3e} m^2/s): incompressible flow has nowhere to go"
                             + _stokes.rounded_mesh_hint(flux, problem.swept(values)))
    inertia = bool(np.any(problem.rho > 0))
    flow = FlowSystem(problem.A, problem.B, problem.load, values, np.setdiff1d(np.arange(2*n2), fixed), problem.mean,
                      enclosed, problem.oseen if inertia else None, problem.newton_part if inertia else None,
                      mass=lambda: velocity_mass(problem.space.cells, problem.weights*np.broadcast_to(problem.rho, (len(problem.t),))[:, None],
                                                 problem.p2_values, n2, 2, by_node=False))
    if start is not None:
        start = real_array(start, "initial_velocity")
        if start.shape != (n2, 2):
            raise ValueError(f"initial_velocity must be ({n2}, 2), as MhdFlowResult.velocity")
        start = start.T.ravel()
        start[fixed] = values[fixed]
    return flow, start


def plane_layers(mesh, problem, field, conductivity):
    """The layer counts of the walls, at rest or sliding along themselves, for the part of the field in the plane or,
    without one, for the gradient of the part normal to it: that of its linear interpolant in the cell at the wall.

    ``field`` is a callback of (..., 2) points.
    """
    p = np.asarray(mesh.nodes)
    dofs = np.array([(a, b, problem.space.edge_dof[(min(a, b), max(a, b))]) for a, b in problem.exterior.tolist()])
    dofs = dofs[np.isin(dofs, problem.fixed).all(axis=1)]
    tangent = p[dofs[:, 1]]-p[dofs[:, 0]]
    normal = np.column_stack([tangent[:, 1], -tangent[:, 0]])/np.hypot(*tangent.T)[:, None]
    velocity = np.array([problem.held[k] for k in dofs.ravel().tolist()]).reshape(-1, 3, 2)
    wall = impermeable(velocity, normal)
    edges, normal = dofs[wall, :2], normal[wall]
    names = {}
    for tag, pairs in mesh.boundary_edges.items():
        for a, b in np.asarray(pairs).reshape(-1, 2).tolist():
            names.setdefault((min(a, b), max(a, b)), tag)
    table = face_table(np.asarray(mesh.triangles))
    faces = np.array([table.lookup[(min(a, b), max(a, b))] for a, b in edges.tolist()], dtype=int)
    owner = table.owner[faces]
    b, gradient = np.zeros((0, 2)), None
    if len(edges):
        b = field(p[edges].mean(axis=1))[:, :2]
        corners = p[problem.t[owner]]
        samples = field(corners)
        if not np.any(samples[..., :2]):
            z = samples[..., 2]
            gradient = np.linalg.solve(corners[:, 1:]-corners[:, :1], (z[:, 1:]-z[:, :1])[..., None])[..., 0]
            gradient[np.ptp(z, axis=1) <= 1e-12*abs(z).max()] = 0                    # rounding of a uniform field
    return count_layers(p, problem.t, [names.get((min(a, c), max(a, c)), "(untagged)") for a, c in edges.tolist()],
                        edges, normal, owner, b, problem.mu[owner], conductivity[owner], gradient=gradient)


def _sheets(mesh, electric, trace, conductance):
    """{tag: (E, 3) A/m} the sheet current of every thin wall edge in the order of the mesh's tag."""
    out = {}
    for tag in conductance or {}:
        edges = np.sort(np.asarray(mesh.boundary_edges[tag]).reshape(-1, 2), axis=1)
        out[tag] = np.zeros((len(edges), 3))
        if isinstance(electric, SpanwiseField):
            out[tag][:, 2] = electric.sheets.get(tag, 0.0)*float(trace[0])
    if not isinstance(electric, SpanwiseField):
        walls = electric.surface.walls if electric.surface else ()
        for wall, current in zip(walls, electric.wall_currents(trace).values()):
            place = {tuple(v): k for k, v in enumerate(electric.faces.vertices[wall.faces].tolist())}
            edges = np.sort(np.asarray(mesh.boundary_edges[wall.tag]).reshape(-1, 2), axis=1)
            out[wall.tag][:, :2] = current[[place[tuple(e)] for e in edges.tolist()]]
    return {tag: readonly_copy(value) for tag, value in out.items()}


def _solve(mesh, *, mass_density, dynamic_viscosity, electrical_conductivity, magnetic_flux_density,
           prescribed_velocity, traction, body_force_density, spanwise_electric_field, prescribed_electric_potential,
           floating_electrodes, initial_velocity, wall_sheet_conductance=None, impressed_field=None, wall_source=None):
    """(problem, flow, electric, field, layers, solution) for ``solve_mhd_flow`` and the tests.

    ``impressed_field``(x, y) -> (..., 2) V/m is a source in Ohm's law, and
    ``wall_source``(tag, points (n, 2)) -> (n,) A/m^2 a current into the thin walls, for the tests.
    """
    _stokes.refuse(mass_density=mass_density, dynamic_viscosity=dynamic_viscosity,
                   prescribed_velocity=prescribed_velocity, traction=traction, body_force_density=body_force_density,
                   initial_velocity=initial_velocity)
    for name, value in (("electrical_conductivity", electrical_conductivity),
                        ("spanwise_electric_field", spanwise_electric_field)):
        refuse_text(name, value)
        refuse_live(value, name)
    p, t, area, _boundary, _components, _labels = triangle_geometry(mesh)
    conductivity = np.broadcast_to(np.asarray(region_property(
        mesh, electrical_conductivity, "electrical_conductivity"), dtype=float), (len(t),))
    if np.any(conductivity < 0):
        raise ValueError("electrical_conductivity must be >= 0")
    problem = _flow.NavierStokes(mesh, mass_density, dynamic_viscosity, prescribed_velocity, traction,
                                  body_force_density)
    field = _field(magnetic_flux_density, problem.points)
    size = [float(np.max(abs(field[..., k]))) for k in range(3)]
    plane_part = max(size[:2]) > ROUNDING*max(size)
    keep = np.array([plane_part, plane_part, size[2] > ROUNDING*max(size)], dtype=float)

    def used(points):
        return _field(magnetic_flux_density, points)*keep
    field = field*keep
    in_plane, normal = bool(np.any(field[..., :2])), bool(np.any(field[..., 2]))
    if in_plane and normal:
        raise ValueError("magnetic_flux_density must lie in the plane or be normal to it: with both, the current "
                         "pushes the fluid out of the plane (use galerkin.mhd3d)")
    faces = face_table(t)

    def faces_of(tag, name):
        if not isinstance(tag, str) or tag not in mesh.boundary_edges:
            raise ValueError(f"{name}: unknown boundary edge tag {tag!r}")
        found = [faces.lookup.get((min(a, b), max(a, b)), -1)
                 for a, b in np.asarray(mesh.boundary_edges[tag]).reshape(-1, 2).tolist()]
        if not found or min(found) < 0:
            raise ValueError(f"{name}: the tag {tag!r} must hold exterior edges only, at least one")
        return np.array(found)

    electrodes = read_electrodes(prescribed_electric_potential, floating_electrodes, faces_of)
    planar_current = (normal or bool(prescribed_electric_potential) or bool(floating_electrodes)
                      or impressed_field is not None) and np.any(conductivity > 0)
    dofs = np.stack([problem.space.cells, problem.space.cells+problem.n2], axis=-1)
    flow, start = _flow_system(problem, initial_velocity)
    walls = read_walls(wall_sheet_conductance, electrodes, faces_of, wall_scale(p, t, conductivity))
    walls = walls if np.any(conductivity > 0) else []
    if planar_current:
        if in_plane or spanwise_electric_field is not None:
            raise ValueError("electrodes on the boundary belong to a field normal to the plane, "
                             "spanwise_electric_field to a field in the plane")
        if np.any(conductivity == 0):
            raise ValueError("electrical_conductivity must be > 0 in every region, or 0 everywhere")
        gradients = _p2.affine_geometry(mesh)[0]
        cross = field[..., 2, None, None]*np.array([[0.0, 1.0], [-1.0, 0.0]])
        source = None if impressed_field is None else impressed_field(problem.points[..., 0], problem.points[..., 1])
        electric = PotentialTrace(p, t, gradients, area, faces, conductivity=conductivity, cross=cross,
                                  basis=problem.p2_values, barycentric=problem.p1_values, weights=problem.weights,
                                  dofs=dofs, size=2*problem.n2, electrodes=electrodes, walls=walls,
                                  source=source, wall_source=wall_source)
    else:
        value = spanwise_electric_field
        if value is not None:
            value = finite_scalar(value, "spanwise_electric_field")
        if not np.any(conductivity > 0):
            value = 0.0
        cross = np.stack([field[..., 1], -field[..., 0]], axis=-1)               # (u x B)_z = ux By - uy Bx
        electric = SpanwiseField(conductivity=conductivity, cross=cross, basis=problem.p2_values,
                                 weights=problem.weights, dofs=dofs, size=2*problem.n2, electric_field=value,
                                 wall=sum(wall.conductance*float(np.sum(np.hypot(*(
                                     p[faces.vertices[wall.faces, 1]]-p[faces.vertices[wall.faces, 0]]).T)))
                                     for wall in walls),
                                 sheets={wall.tag: wall.conductance for wall in walls})
    unknowns = 2*problem.n2+problem.n1+electric.trace_size
    if unknowns > MAX_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the direct-solve limit of {MAX_UNKNOWNS}")
    layers = plane_layers(mesh, problem, used, conductivity)
    warn_walls(electric, stacklevel=3)
    loose = refuse_unopposed_motion(flow, electric, problem.coords, np.arange(2*problem.n2).reshape(2, -1).T)
    try:
        solution = solve_coupled(flow, electric, initial_velocity=start, loose=loose)
    except (ValueError, MhdConvergenceError):
        warn_layers(layers, stacklevel=3)
        raise
    if moves_the_flow(p, electric.current(solution[0], solution[2]), field, solution[0], problem.mu):
        warn_layers(layers, stacklevel=3)
    warn_steady_states(flow, electric, solution, loose, started=start is not None, stacklevel=3)
    return problem, flow, electric, field, layers, solution


def solve_mhd_flow(mesh, *, mass_density, dynamic_viscosity, electrical_conductivity, magnetic_flux_density,
                   prescribed_velocity=None, traction=None, body_force_density=None, spanwise_electric_field=None,
                   wall_sheet_conductance=None, prescribed_electric_potential=None, floating_electrodes=(),
                   initial_velocity=None) -> MhdFlowResult:
    """Solve the steady flow and the current on a triangle mesh in metres, in SI, per metre of depth.

    mass_density (>= 0; 0 leaves out inertia), dynamic_viscosity, prescribed_velocity, traction, body_force_density: as
        in ``galerkin.navier_stokes.solve_navier_stokes``. The Lorentz force is added by the solver.
    electrical_conductivity: S/m, a scalar or an exact region table, >= 0.
    magnetic_flux_density: (Bx, By, Bz) in T, or a callback(x, y) -> (..., 3): in the plane (Bz = 0) or normal to it
        (Bx = By = 0); the smaller of the two parts is left out where it is at most 1e-12 of the largest component. Its
        divergence and curl are not checked.
    spanwise_electric_field: with a field in the plane, the electric field out of the plane in V/m, 0 where the current
        returns through perfect conductors far away; None (the default) finds the field without net current.
    wall_sheet_conductance: {edge tag: S}, wall conductivity times thickness of a thin conducting wall, which carries
        current along itself, round a corner into the next one and into an electrode it touches; 0 insulates. With a
        field in the plane it carries the spanwise current. For a very good conductor use an electrode instead.
    prescribed_electric_potential, floating_electrodes: with a field normal to the plane, {edge tag: V} (or a callback
        of (n, 2) points) and groups of edge tags that are each one perfect conductor without net current. Every other
        exterior edge insulates.
    initial_velocity: (N + E, 2) m/s as ``MhdFlowResult.velocity``, or None to start from the flow without inertia.

    Raises MhdConvergenceError when Picard then Newton do not reach a normalized residual of 1e-12, TypeError for text
    and for JAX or PyTorch values, ValueError for other bad input; ``MhdLayerWarning`` names walls with too few cells,
    ``MhdWallWarning`` one that joins electrodes and conducts too well for the arithmetic, ``MhdSteadyStatesWarning`` a flow
    with inertia that may have several steady states.
    """
    problem, flow, electric, field, layers, (u, p, trace, history) = _solve(
        mesh, mass_density=mass_density, dynamic_viscosity=dynamic_viscosity,
        electrical_conductivity=electrical_conductivity, magnetic_flux_density=magnetic_flux_density,
        prescribed_velocity=prescribed_velocity, traction=traction, body_force_density=body_force_density,
        spanwise_electric_field=spanwise_electric_field, prescribed_electric_potential=prescribed_electric_potential,
        floating_electrodes=floating_electrodes, initial_velocity=initial_velocity,
        wall_sheet_conductance=wall_sheet_conductance)
    area = problem.weights.sum(axis=1)
    current = electric.current(u, trace)
    joule, wall_joule = electric.joule(current), electric.wall_joule(trace)
    sheets = _sheets(mesh, electric, trace, wall_sheet_conductance)
    density, potential, spanwise, imbalance = np.zeros((len(area), 3)), np.zeros(len(area)), 0.0, 0.0
    velocity = np.column_stack([u[:problem.n2], u[problem.n2:]])
    if isinstance(electric, SpanwiseField):
        density[:, 2] = np.sum(problem.weights*current, axis=1)/area
        spanwise, currents = float(trace[0]), {}
        supplied = spanwise*electric.net(current, trace)
    else:
        density[:, :2] = current.mean(axis=1)
        potential = electric.potential(u, trace)
        if not electric.grounded:
            potential = potential-float(area@potential)/float(area.sum())
        currents, supplied = electric.electrode_currents(current, trace)
        imbalance = electric.imbalance(current, np.max(np.hypot(*velocity.T))*np.max(abs(field)))
    rates, shear = _stokes.boundary_summaries(problem, mesh, u)
    return MhdFlowResult(
        mesh, readonly_copy(velocity), readonly_copy(problem.space.edges), readonly_copy(p), readonly_copy(density),
        readonly_copy(potential), spanwise, MappingProxyType(currents), rates, shear, problem.dissipation(u), joule,
        MappingProxyType(sheets), wall_joule, float(supplied), imbalance,
        power_imbalance(flow, electric, u, p, trace, joule+wall_joule, supplied),
        MappingProxyType(layers.hartmann), MappingProxyType(layers.side), tuple(history), len(history),
        PlaneHeat(readonly_copy(problem.mu), readonly_copy(electric.conductivity),
                  *((None, readonly_copy(field if callable(magnetic_flux_density) else field[:1, :1]))
                    if isinstance(electric, SpanwiseField) else (readonly_copy(current), None)),
                  electric.wall_heat(trace)))
