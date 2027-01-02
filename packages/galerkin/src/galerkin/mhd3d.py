# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady laminar flow of a liquid metal in a magnetic field, 3D, at low magnetic Reynolds number.

The given field is not changed by the currents. Taylor-Hood velocity and pressure on tetrahedra are solved
together with the current, which is linear in each tetrahedron, exactly divergence free in it and continuous across
the faces, by one direct solve per step: small meshes only, so Hartmann numbers up to about 100.
Walls insulate, conduct along themselves (thin walls) or are perfect conductors.
Not covered: meshed solid walls (only the fully developed ``galerkin.mhd_duct`` has them), heat, turbulence, time.
Equations, limits and measured errors: docs/packages/galerkin/mhd.md. 2D: ``galerkin.mhd``.

SI units, NumPy values only.
"""
from dataclasses import dataclass
from types import MappingProxyType
import warnings

import numpy as np

from . import _navier_stokes3d_common as _flow
from . import _stokes3d_adapter as _adapter
from . import _stokes3d_common as _stokes
from ._mhd_common import (Electrode, FlowSystem, MhdConvergenceError, MhdSteadyStatesWarning, MhdWallWarning, PotentialTrace, face_table,
                          power_imbalance, read_electrodes, read_walls, solve_coupled, velocity_mass, wall_scale, warn_steady_states,
                          warn_walls)
from ._mhd_free_motion import refuse_unopposed_motion
from ._mhd_ordering import MhdFactorizationWarning, Ordering
from ._mhd_layers import THROUGH, MhdLayerWarning, count_layers, impermeable, moves_the_flow, warn_layers
from ._public import ResultSurface, refuse_text
from ._tetra_materials import region_property
from .core.checks import readonly_copy, real_array, refuse_live
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["MhdConvergenceError", "MhdFactorizationWarning", "MhdFlow3DResult", "MhdLayerWarning", "MhdSizeWarning",
           "MhdSteadyStatesWarning", "MhdWallWarning", "solve_mhd_flow_3d"]

#: measured up to 2.86e5: at most 11.8 GB; 3.4e5 did not fit in 14.8 GB
MAX_UNKNOWNS = 280_000
#: from here on ``MhdSizeWarning`` names the memory
LARGE = 120_000
MEMORY = "one solve took 5.1 GB at 151,000 unknowns, 6.3 GB at 192,000 and 11.8 GB at 286,000"
#: the rule of the coupling terms (degree 7): exact for a field that is linear in space
POINTS, WEIGHTS = _stokes.duffy(4)


class MhdSizeWarning(UserWarning):
    """The solve needs several GB of memory; ``unknowns`` is its size. Without them a program may stop unannounced."""

    def __init__(self, message, unknowns=None):
        super().__init__(message)
        self.unknowns = unknowns


@dataclass(frozen=True, eq=False)
class MhdFlow3DResult(ResultSurface):
    """The flow of ``solve_mhd_flow_3d``.

    ``velocity`` (N + E, 3) m/s at the nodes of ``mesh`` (vertices, then midpoints of ``edges``); ``pressure`` (N,) Pa.
    ``current_density`` (T, 3) A/m^2 and ``electric_potential`` (T,) V are means in each tetrahedron; the potential has
    mean zero over the body when none is prescribed. ``reaction_current`` {electrode: A} is positive into the fluid.
    ``volumetric_flow_rate`` {tag: m^3/s} is positive outward and ``wall_shear_stress`` {tag: (F_tag, 3) Pa}, as in
    ``galerkin.stokes3d``. ``wall_sheet_current_density`` {tag: (F_tag, 3) A/m} is the mean
    current vector along each face of a thin wall, in the order of the tag's faces, and ``wall_joule_power`` the walls'
    share, not part of ``joule_power``. ``charge_imbalance`` is the largest net current of a tetrahedron over sigma
    max|u| max|B| times the largest face, and ``power_imbalance`` the gap in the balance of boundary work, supplied
    electric power, viscous and Joule power and convected kinetic energy over the largest of them.
    ``factorization`` tells which direct solve gave it, "nested dissection" or "partial pivoting".
    ``newton_residuals`` has every step, Picard first. ``hartmann_layer_cells`` and ``side_layer_cells`` {tag: cells
    across the layer} as in ``galerkin.mhd_duct``.
    """

    mesh: QuadraticMesh3D
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    current_density: np.ndarray
    electric_potential: np.ndarray
    reaction_current: dict
    volumetric_flow_rate: dict
    wall_shear_stress: dict
    viscous_dissipation: float
    joule_power: float
    wall_sheet_current_density: dict
    wall_joule_power: float
    inward_electric_power: float
    charge_imbalance: float
    power_imbalance: float
    hartmann_layer_cells: dict
    side_layer_cells: dict
    newton_residuals: tuple
    iteration_count: int
    factorization: str

    BASIS = "3d"
    PER_DEPTH_KIND = "flow rates, currents and powers"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "current_density": "A/m^2", "electric_potential": "V",
        "reaction_current": "A", "volumetric_flow_rate": "m^3/s", "wall_shear_stress": "Pa", "viscous_dissipation": "W",
        "joule_power": "W", "wall_sheet_current_density": "A/m", "wall_joule_power": "W",
        "inward_electric_power": "W", "iteration_count": "1"})


def _field(value, points):
    """(..., 3) T at (..., 3) points of a constant or a callback of (n, 3) points."""
    name = "magnetic_flux_density"
    refuse_text(name, value)
    flat = points.reshape(-1, 3)
    out = real_array(value(flat.copy()) if callable(value) else value, name)
    if out.shape != (flat.shape if callable(value) else (3,)):
        raise ValueError(f"{name} must be (Bx, By, Bz), or a callback of (n, 3) points -> (n, 3)")
    return np.broadcast_to(out, flat.shape).reshape(points.shape)


def _rows(faces, triangles):
    """(F,) the rows in ``faces`` of vertex triples (F, 3)."""
    return np.array([faces.lookup[tuple(face)] for face in np.sort(triangles, axis=1).tolist()], dtype=int)


def _layers(mesh, faces, setup, field, conductivity):
    """The layer counts of the walls: exterior faces with the whole velocity prescribed and none through them."""
    linear, problem = mesh.linear_mesh, setup.problem
    triangles = linear.outward_boundary_faces()
    held = np.zeros(3*problem.n2, dtype=bool)
    held[setup.keys] = True
    lifted = mesh.lift_faces(triangles)
    corners = linear.nodes[triangles]
    normal = np.cross(corners[:, 1]-corners[:, 0], corners[:, 2]-corners[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    planes = np.isin(faces.cell_faces, _rows(faces, setup.planes[:, :3]))
    wall = np.flatnonzero(held.reshape(-1, 3).all(axis=1)[lifted].all(axis=1)
                          & ~np.isin(_rows(faces, triangles), _rows(faces, setup.planes[:, :3])))
    wall = wall[impermeable(setup.u.reshape(-1, 3)[lifted[wall]], normal[wall])]
    triangles, corners, normal = triangles[wall], corners[wall], normal[wall]
    names = {}
    for tag, listed in linear.tagged_faces.items():
        for face in np.sort(np.asarray(listed).reshape(-1, 3), axis=1).tolist():
            names.setdefault(tuple(face), tag)
    keys = [tuple(face) for face in np.sort(triangles, axis=1).tolist()]
    owner = faces.owner[np.array([faces.lookup[key] for key in keys], dtype=int)]
    return count_layers(linear.nodes, np.asarray(linear.tets), [names.get(key, "(untagged)") for key in keys],
                        triangles, normal, owner, _field(field, corners.mean(axis=1)),
                        problem.viscosity[owner], conductivity[owner], planes=planes if len(setup.planes) else None)


def _planes(mesh, faces, setup, value, electrodes):
    """The ``electrodes`` and, where it follows from the field, the potential of the symmetry planes.

    On a plane the field must be normal, and then no current crosses it, or lie along it, and then its potential is
    uniform. What contradicts this is refused.
    """
    name, along = "velocity_symmetry", []
    corners, rows = mesh.nodes[setup.planes[:, :3]], _rows(faces, setup.planes[:, :3])
    axis = np.argmin(np.ptp(corners, axis=1), axis=1)
    place = np.round(corners[np.arange(len(rows)), 0, axis], 12)
    for i, at in sorted(set(zip(axis.tolist(), place.tolist()))):
        on = (axis == i) & (place == at)
        b = _field(value, mesh.nodes[np.unique(setup.planes[on])])
        normal, tangential = np.abs(b[:, i]).max(), np.abs(np.delete(b, i, axis=1)).max()
        plane, largest = f"the {name} plane {'xyz'[i]} = {at:g}", max(normal, tangential)
        if min(normal, tangential) > THROUGH*largest:
            raise ValueError(f"magnetic_flux_density has a part through and a part along {plane}, up to {normal:.3g} "
                             f"and {tangential:.3g} T: the flow is not symmetric")
        held = [(e, np.isin(rows[on], e.faces)) for e in electrodes if np.any(np.isin(rows[on], e.faces))]
        if largest == 0 and np.any(_field(value, mesh.linear_mesh.nodes[mesh.linear_mesh.tets].mean(axis=1))):
            taken = "an electrode, as given" if held else "insulated"
            warnings.warn(f"the field is zero on {plane}, which leaves open whether current crosses it: it is {taken}",
                          stacklevel=4)
        elif normal > tangential and held:
            raise ValueError(f"{held[0][0].label!r} is an electrode on {plane}, which the field crosses: by symmetry "
                             "no current does, leave out its potential")
        elif tangential > normal and held:
            values = [e.potential for e, _on in held]
            same = len(held) == 1 or None not in values and not any(map(callable, values)) and len(set(values)) == 1
            if not same or callable(values[0]) or not np.any([part for _e, part in held], axis=0).all():
                raise ValueError(f"{plane} lies along the field: by symmetry all of it has one uniform potential")
        elif tangential > normal:
            along.append((plane, np.unique(rows[on])))
    if not along:
        return electrodes
    if len(along) > 1 or any(e.potential is not None for e in electrodes):
        raise ValueError(f"{along[0][0]} lies along the field and has a uniform potential, which symmetry does not "
                         "give where other potentials are prescribed or other such planes exist: add the plane to "
                         "prescribed_electric_potential or floating_electrodes")
    tags = [tag for tag, listed in mesh.linear_mesh.tagged_faces.items()
            if len(listed) and np.isin(np.sort(listed, axis=1), faces.vertices[along[0][1]]).all()
            and np.isin(_rows(faces, np.asarray(listed)), along[0][1]).all()]
    return [*electrodes, Electrode(tags[0] if tags else along[0][0], along[0][1], 0.0)]


def _sheets(linear, electric, trace, conductance):
    """{tag: (F, 3) A/m} the sheet current of every thin wall face in the order of the mesh's tag."""
    current = electric.wall_currents(trace)
    walls = {} if electric.surface is None else {wall.tag: wall for wall in electric.surface.walls}
    out = {}
    for tag in conductance or {}:
        faces = np.sort(np.asarray(linear.tagged_faces[tag]).reshape(-1, 3), axis=1).tolist()
        out[tag] = np.zeros((len(faces), 3))
        if tag in walls:
            place = {tuple(v): k for k, v in enumerate(electric.faces.vertices[walls[tag].faces].tolist())}
            out[tag] = current[tag][[place[tuple(f)] for f in faces]]
    return {tag: readonly_copy(value) for tag, value in out.items()}


def _solve(mesh, *, mass_density, dynamic_viscosity, electrical_conductivity, magnetic_flux_density,
           prescribed_velocity, traction, body_force_density, prescribed_electric_potential, floating_electrodes,
           initial_velocity, velocity_symmetry=(), wall_sheet_conductance=None, impressed_field=None, wall_source=None):
    """(mesh, setup, flow, electric, field, layers, solution) for ``solve_mhd_flow_3d`` and the tests.

    ``impressed_field``, a callback of (n, 3) points, is a source in Ohm's law in V/m, and
    ``wall_source``(tag, points (n, 3)) -> (n,) A/m^2 a current into the thin walls, for the tests.
    """
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity),
                        ("electrical_conductivity", electrical_conductivity),
                        ("prescribed_velocity", prescribed_velocity), ("traction", traction),
                        ("body_force_density", body_force_density), ("initial_velocity", initial_velocity)):
        if not callable(value):
            refuse_text(name, value)
            refuse_live(value, name)
    mesh = _stokes.quadratic(mesh, "solve_mhd_flow_3d")
    linear = mesh.linear_mesh
    faces = face_table(np.asarray(linear.tets))
    unknowns = 3*mesh.num_nodes+linear.num_nodes+3*len(faces.vertices)
    if unknowns > MAX_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the direct-solve limit of {MAX_UNKNOWNS}: "
                         f"{MEMORY}")
    if unknowns >= LARGE:
        warnings.warn(MhdSizeWarning(f"the system has {unknowns} unknowns: {MEMORY}", unknowns), stacklevel=3)
    density = _flow.density(mesh, mass_density)
    conductivity = region_property(linear, electrical_conductivity, "electrical_conductivity", positive=False)
    if np.any(conductivity < 0) or (np.any(conductivity == 0) and np.any(conductivity > 0)):
        raise ValueError("electrical_conductivity must be > 0 in every region, or 0 everywhere")
    setup = _stokes.Setup(mesh, dynamic_viscosity, prescribed_velocity, traction, body_force_density,
                          velocity_symmetry)
    system, problem = _flow.System(setup, density), setup.problem
    inertia = bool(np.any(density > 0))
    flow = FlowSystem(problem.A, problem.B, setup.load, setup.u, setup.free, problem.mean, setup.enclosed,
                      system.oseen if inertia else None, system.newton_part if inertia else None, Ordering(mesh.nodes),
                      lambda: velocity_mass(system.tets, system.weights, system.values, problem.n2, 3, by_node=True))
    if initial_velocity is not None:
        start = real_array(initial_velocity, "initial_velocity")
        if start.shape != (mesh.num_nodes, 3):
            raise ValueError(f"initial_velocity must be ({mesh.num_nodes}, 3), as MhdFlow3DResult.velocity")
        initial_velocity = start.ravel()
        initial_velocity[setup.keys] = setup.u[setup.keys]

    def faces_of(tag, name):
        if not isinstance(tag, str) or tag not in linear.tagged_faces:
            raise ValueError(f"{name}: unknown boundary face tag {tag!r}")
        found = [faces.lookup.get(tuple(face), -1)
                 for face in np.sort(np.asarray(linear.tagged_faces[tag]).reshape(-1, 3), axis=1).tolist()]
        if not found or min(found) < 0:
            raise ValueError(f"{name}: the tag {tag!r} must hold exterior faces only, at least one")
        return np.array(found)

    electrodes = read_electrodes(prescribed_electric_potential, floating_electrodes, faces_of)
    conducting = np.any(conductivity > 0)
    if conducting and len(setup.planes):
        electrodes = _planes(mesh, faces, setup, magnetic_flux_density, electrodes)
    walls = read_walls(wall_sheet_conductance, electrodes, faces_of,
                       wall_scale(linear.nodes, linear.tets, conductivity))
    planes = _rows(faces, setup.planes[:, :3])
    for tag in wall_sheet_conductance or {}:
        if np.any(np.isin(faces_of(tag, "wall_sheet_conductance"), planes)):
            raise ValueError(f"wall_sheet_conductance {tag!r} has a face on a plane of velocity_symmetry")
    points = np.einsum("qk,tkd->tqd", POINTS, linear.nodes[linear.tets])
    field = _field(magnetic_flux_density, points)
    if not conducting:                                              # no current: any conductivity gives J = 0 at B = 0
        field = np.zeros_like(field)
    x, y, z = np.moveaxis(field, -1, 0)
    zero = np.zeros_like(x)
    cross = np.stack([np.stack([zero, z, -y], axis=-1), np.stack([-z, zero, x], axis=-1),
                      np.stack([y, -x, zero], axis=-1)], axis=-2)                              # cross u = u x B
    basis, _derivative = _adapter.tet10_basis(POINTS)
    dofs = 3*mesh.tets[:, :, None]+np.arange(3)
    source = None if impressed_field is None else impressed_field(points.reshape(-1, 3)).reshape(points.shape)
    electric = PotentialTrace(linear.nodes, np.asarray(linear.tets), problem.gradients, problem.volumes, faces,
                              conductivity=conductivity if conducting else np.ones(linear.num_tets), cross=cross,
                              basis=basis, barycentric=POINTS, weights=6*problem.volumes[:, None]*WEIGHTS, dofs=dofs,
                              size=3*mesh.num_nodes, electrodes=electrodes if conducting else [],
                              walls=walls if conducting else [], source=source, wall_source=wall_source)
    layers = _layers(mesh, faces, setup, magnetic_flux_density, conductivity)
    warn_walls(electric, stacklevel=3)
    loose = refuse_unopposed_motion(flow, electric, mesh.nodes, np.arange(3*mesh.num_nodes).reshape(-1, 3))
    try:
        solution = solve_coupled(flow, electric, initial_velocity=initial_velocity, loose=loose)
    except (ValueError, MhdConvergenceError):
        warn_layers(layers, stacklevel=3)
        raise
    if flow.ordering.failed is not None:
        failed = flow.ordering.failed if np.isfinite(flow.ordering.failed) else None
        reason = "broke down" if failed is None else f"left a residual of {failed:.1e}, above its limit"
        warnings.warn(MhdFactorizationWarning(
            f"the solve without pivoting {reason}, and the slower one with partial pivoting gave this result; check "
            "that every electrode, wall and outlet is as intended", failed), stacklevel=3)
    if moves_the_flow(linear.nodes, electric.current(solution[0], solution[2]), field, solution[0], problem.viscosity):
        warn_layers(layers, stacklevel=3)
    warn_steady_states(flow, electric, solution, loose, started=initial_velocity is not None, stacklevel=3)
    return mesh, setup, flow, electric, field, layers, solution


def solve_mhd_flow_3d(mesh, *, mass_density, dynamic_viscosity, electrical_conductivity, magnetic_flux_density,
                      prescribed_velocity=None, traction=None, body_force_density=None, wall_sheet_conductance=None,
                      prescribed_electric_potential=None, floating_electrodes=(), velocity_symmetry=(),
                      initial_velocity=None) -> MhdFlow3DResult:
    """Solve the steady flow and the current on a Mesh3D (lifted to P2) or a QuadraticMesh3D in metres, in SI.

    mass_density (>= 0; 0 leaves out inertia), dynamic_viscosity, prescribed_velocity, traction, body_force_density: as
        in ``galerkin.navier_stokes3d.solve_navier_stokes_3d``. The Lorentz force is added by the solver.
    electrical_conductivity: S/m, > 0, a scalar or an exact region table; or 0 everywhere, for no current.
    magnetic_flux_density: (Bx, By, Bz) in T, or a callback of (n, 3) points -> (n, 3). Its divergence and curl are not
        checked.
    wall_sheet_conductance: {face tag: S}, wall conductivity times thickness of a thin conducting wall, which carries
        current along itself, round an edge into the next one and into an electrode it touches; 0 insulates. For a very
        good conductor use an electrode instead.
    prescribed_electric_potential: {face tag: V} of perfect conductors, a number or a callback of (n, 3) points.
    floating_electrodes: groups of face tags, each group one perfect conductor without net current. Every other exterior
        face insulates, inlets and outlets included.
    velocity_symmetry: face tags on planes normal to x, y or z where no flow crosses and no tangential traction acts,
        instead of a wall. The field must cross the plane at a right angle or lie along it, everywhere on it.
        Where it crosses, no current does, and the plane takes no potential. Where it lies along the plane, the plane
        has a uniform potential, 0 if not given; give it (or let it float) with other prescribed potentials or other
        such planes. Flow rates, currents and powers are those of the modelled part.
    initial_velocity: (N + E, 3) m/s as ``MhdFlow3DResult.velocity``, or None to start from the flow without inertia.

    Raises MhdConvergenceError when Picard then Newton do not reach a normalized residual of 1e-12, TypeError for text
    and for JAX or PyTorch values, ValueError for other bad input and above 280,000 unknowns (12 GB;
    ``MhdSizeWarning`` names the memory from 120,000 on), or where the
    residual of the linear solve is too large above 120,000 equations; ``MhdLayerWarning`` names
    walls with too few cells, ``MhdWallWarning`` one that joins electrodes and conducts too well for the arithmetic,
    ``MhdSteadyStatesWarning`` a flow with inertia that may have several steady states.
    """
    mesh, setup, flow, electric, field, layers, (u, p, trace, history) = _solve(
        mesh, mass_density=mass_density, dynamic_viscosity=dynamic_viscosity,
        electrical_conductivity=electrical_conductivity, magnetic_flux_density=magnetic_flux_density,
        prescribed_velocity=prescribed_velocity, traction=traction, body_force_density=body_force_density,
        prescribed_electric_potential=prescribed_electric_potential, floating_electrodes=floating_electrodes,
        initial_velocity=initial_velocity, velocity_symmetry=velocity_symmetry,
        wall_sheet_conductance=wall_sheet_conductance)
    volumes = setup.problem.volumes
    current, potential = electric.current(u, trace), electric.potential(u, trace)
    if not electric.grounded:
        potential = potential-float(volumes@potential)/float(volumes.sum())
    currents, supplied = electric.electrode_currents(current, trace)
    joule, wall_joule = electric.joule(current), electric.wall_joule(trace)
    velocity, rates, shear, viscous = _stokes.summaries(setup.problem, mesh, u, p)
    speed = float(np.max(np.linalg.norm(velocity, axis=1)))
    return MhdFlow3DResult(
        mesh, readonly_copy(velocity), readonly_copy(mesh.edges), readonly_copy(p), readonly_copy(current.mean(axis=1)),
        readonly_copy(potential), MappingProxyType(currents), MappingProxyType(rates),
        MappingProxyType({tag: readonly_copy(value) for tag, value in shear.items()}), viscous, joule,
        MappingProxyType(_sheets(mesh.linear_mesh, electric, trace, wall_sheet_conductance)), wall_joule,
        float(supplied), electric.imbalance(current, speed*float(np.max(np.linalg.norm(field, axis=-1)))),
        power_imbalance(flow, electric, u, p, trace, joule+wall_joule, supplied), MappingProxyType(layers.hartmann),
        MappingProxyType(layers.side), tuple(history), len(history), flow.ordering.used)
