# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D quasi-static Biot consolidation, plane strain, fully coupled, per metre of depth.

    -div sigma = f,                 sigma = C eps(u) - alpha p I
    d zeta/dt + div q = Q_f,        zeta = alpha div u + S p,   q = -(kappa/mu)(grad p - rho_f g)

for the displacement u (m) and the pore pressure p (Pa; positive when the fluid is in compression; tension is
positive), with the drained isotropic elasticity C (Young's modulus E, Poisson's ratio nu), the Biot coefficient
alpha, the storage coefficient S = 1/M (1/Pa), the permeability kappa (m^2, scalar or SPD tensor) and the
dynamic viscosity mu, all per region. Taylor-Hood triangles: P2 displacement, P1 pressure (inf-sup stable, also
as S -> 0). Backward Euler, or BDF2 after one backward-Euler step (the default). Every step solves one symmetric
indefinite system (the flow equation multiplied by -dt). Axisymmetric and plane-stress forms are not offered.
NumPy only. See docs/packages/galerkin/poroelasticity.md.
"""
import math
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp

from . import _double_double as dd
from . import _p2_geometry as p2
from . import _porous_common as pc
from ._shared_edges import refuse_shared_edges
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from .mesh import Mesh
from ._rigid_parts import free_motions_2d, separate_parts_2d, where_2d
from .porous_flow import (PressureBoundary, StoredLevels, initial_field, parts_without_pressure_level, source_load,
                          source_sampler)

__all__ = ["PoroelasticityResult", "solve_poroelasticity"]

_MODULE = "galerkin.poroelasticity"
_CENTROID = np.full((1, 3), 1 / 3)


@dataclass(frozen=True)
class PoroelasticityResult(ResultSurface):
    """A Biot consolidation history, per metre of depth; index 0 is the initial state. Arrays are read-only.

    time (S+1,) s; displacement (S+1, N+E, 2) m at the P2 dofs (the nodes, then the midpoints of ``edges``);
    pore_pressure (S+1, N) Pa at the nodes. At each triangle's centroid: darcy_velocity (S+1, M, 2) m/s,
    effective_stress C eps(u) and total_stress (S+1, M, 3) Pa as [xx, yy, xy], volumetric_strain div u and
    fluid_content alpha div u + S p (S+1, M). Per tag of mesh.boundary_edges: reaction_force_per_depth {tag:
    (S+1, 2) N/m}, the residual of the tag's prescribed displacement rows (a row prescribed by several tags is
    split equally among them; the force the support exerts on the body); applied_force_per_depth {tag: (S+1, 2)
    N/m}, the integrated traction of a traction tag; outward_volumetric_flow_rate_per_depth {tag: (S+1,) m^2/s},
    from the rate-form residual of the prescribed-pressure rows by the same rule, or minus the integrated given
    inward flux. applied_body_force_per_depth (S+1, 2) N/m; fluid_source_rate_per_depth (S+1,) m^2/s;
    fluid_volume_per_depth (S+1,) m^2, int zeta. fluid_balance_residual (S+1,): the scheme's balance
    (a0 Z^{n+1} + a1 Z^n + a2 Z^{n-1})/dt + Q_out - Q_src over the largest sum of the absolute values of its
    terms at any step of the run, so a step at which nothing flows any more reads rounding, not 1 (BE
    a = (1, -1, 0), BDF2 (3/2, -2, 1/2) from the second step; a plain difference of fluid_volume_per_depth under
    BDF2 differs from it by (Z^{n+1} - 2 Z^n + Z^{n-1})/(2 dt)); force_balance_residual (S+1,): |sum of the
    reactions + applied forces| (largest component) over the largest sum of their absolute values.
    """
    time: np.ndarray
    displacement: np.ndarray
    pore_pressure: np.ndarray
    edges: np.ndarray
    time_integration: str
    darcy_velocity: np.ndarray
    effective_stress: np.ndarray
    total_stress: np.ndarray
    volumetric_strain: np.ndarray
    fluid_content: np.ndarray
    reaction_force_per_depth: dict
    applied_force_per_depth: dict
    applied_body_force_per_depth: np.ndarray
    outward_volumetric_flow_rate_per_depth: dict
    fluid_source_rate_per_depth: np.ndarray
    fluid_volume_per_depth: np.ndarray
    fluid_balance_residual: np.ndarray
    force_balance_residual: np.ndarray

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "forces, flow rates and volumes"
    UNITS = MappingProxyType({
        "time": "s", "displacement": "m", "pore_pressure": "Pa", "darcy_velocity": "m/s",
        "effective_stress": "Pa", "total_stress": "Pa", "volumetric_strain": "1", "fluid_content": "1",
        "reaction_force_per_depth": "N/m", "applied_force_per_depth": "N/m", "applied_body_force_per_depth": "N/m",
        "outward_volumetric_flow_rate_per_depth": "m^2/s", "fluid_source_rate_per_depth": "m^2/s",
        "fluid_volume_per_depth": "m^2", "fluid_balance_residual": "1", "force_balance_residual": "1"})


def _strain_matrix(grad):
    """(..., 3, 2 n) engineering strain [exx, eyy, gamma_xy] of the element unknowns (2 * local + component) from
    basis gradients (..., n, 2)."""
    n = grad.shape[-2]
    B = np.zeros((*grad.shape[:-2], 3, 2 * n))
    B[..., 0, 0::2] = grad[..., 0]
    B[..., 1, 1::2] = grad[..., 1]
    B[..., 2, 0::2] = grad[..., 1]
    B[..., 2, 1::2] = grad[..., 0]
    return B


def _plane_strain(E, nu):
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    G = E / (2 * (1 + nu))
    D = np.zeros((len(E), 3, 3))
    D[:, 0, 0] = D[:, 1, 1] = lam + 2 * G
    D[:, 0, 1] = D[:, 1, 0] = lam
    D[:, 2, 2] = G
    return D


def _is_zero_component(value, component):
    if callable(value):
        return False
    a = np.asarray(value)
    return a.shape == (2,) and a.dtype.kind in "iuf" and a[component] == 0


def _check_rigid_modes(points, rows):
    """Refuse prescribed displacement rows that leave a plane rigid motion (two shifts, one rotation) free.

    The rows' values of the three modes form G (rows x 3); the motion is held when det(G^T G) is not small
    against the product of its diagonal (coordinates centred and scaled first). Plain sums, no factorization.
    """
    rows = np.asarray(rows, dtype=np.int64)
    dof, component = rows // 2, rows % 2
    xy = points[dof]
    centre = points.mean(axis=0)
    size = float(np.max(np.abs(points - centre))) or 1.0
    x, y = ((xy - centre) / size).T
    G = np.column_stack([component == 0, component == 1, np.where(component == 0, -y, x)]).astype(float)
    M = G.T @ G
    det = (M[0, 0] * (M[1, 1] * M[2, 2] - M[1, 2] * M[2, 1]) - M[0, 1] * (M[1, 0] * M[2, 2] - M[1, 2] * M[2, 0])
           + M[0, 2] * (M[1, 0] * M[2, 1] - M[1, 1] * M[2, 0]))
    if not det > 1e-12 * M[0, 0] * M[1, 1] * M[2, 2]:
        raise ValueError("solve_poroelasticity: prescribed_displacement leaves a rigid motion of the body free "
                         "(the system is singular); hold both shifts and the rotation")


def _refuse_free_parts(mesh, vector, rows):
    """Every part needs its own hold: a separate part, or one that meets the rest at a single node, moves without a force."""
    part = separate_parts_2d(mesh.triangles, len(mesh.nodes))
    rows = np.asarray(rows, dtype=np.int64)
    owner = np.empty(vector.size, dtype=np.int64)
    owner[vector.cells] = np.arange(len(vector.cells))[:, None]
    free, moving = free_motions_2d(mesh.nodes, mesh.triangles, part, (vector.points[rows // 2], rows % 2, owner[rows // 2]))
    if free:
        first = min(free)
        whole = np.array_equal(moving, part == first)
        more = f" (and of {len(free) - 1} more)" if len(free) > 1 else ""
        raise ValueError(f"prescribed_displacement leaves {free[first]} rigid motion{'s' if free[first] > 1 else ''} free in "
                         f"{where_2d(mesh, moving, "the separate part" if whole else "the part")}{more} (the system is singular): hold both shifts and the rotation of every "
                         "separate part, and of every part that meets the rest only at a point")


def _refuse_parts_without_pressure_level(mesh, pressure, flow, mech, coupling, storage):
    """A separate part needs a prescribed pressure, storage, or a skeleton that a uniform pressure would move."""
    loose, part = parts_without_pressure_level(mesh, pressure, flow.rows.entries, storage)
    if not len(loose):
        return
    ones, count = np.ones(pressure.size), int(part.max()) + 1
    row_part = np.zeros(coupling.shape[0], dtype=np.int64)                      # separate parts share no displacement
    row_part[(2 * mech.scalar.cells[:, :, None] + np.arange(2)).reshape(len(part), -1)] = part[:, None]
    push = np.abs(coupling @ ones)
    push[list(mech.rows.entries)] = 0.0
    felt, terms = np.zeros(count), np.zeros(count)
    np.maximum.at(felt, row_part, push)
    np.maximum.at(terms, row_part, abs(coupling) @ ones)
    for number in loose.tolist():
        if felt[number] <= 1e-10 * terms[number]:
            raise ValueError(f"nothing sets the pressure level of {where_2d(mesh, part == number)}: prescribe a pressure on one of "
                             "its tags (prescribed_pore_pressure), give it a storage_coefficient above 0, or leave part of "
                             "its boundary free to move where biot_coefficient is above 0")


class _Mechanics:
    """Prescribed displacement rows, tractions and the body force."""

    def __init__(self, mesh, scalar, boundary, prescribed, traction, body):
        if prescribed is None or not isinstance(prescribed, Mapping) or not prescribed:
            raise ValueError("prescribed_displacement must map (tag of mesh.boundary_edges, component 0|1) to "
                             "displacements in m")
        traction = {} if traction is None else traction
        if not isinstance(traction, Mapping) or any(not isinstance(k, str) for k in traction):
            raise ValueError("traction must map tags of mesh.boundary_edges to tractions in Pa")
        refuse_shared_edges(lambda tag: boundary.edges(tag, "traction"), "traction", tuple(traction))
        for component in (0, 1):
            tags = tuple(key[0] for key in prescribed if isinstance(key, tuple) and len(key) == 2 and isinstance(key[0], str) and key[1] == component)
            refuse_shared_edges(lambda tag: boundary.edges(tag, "prescribed_displacement"), f"prescribed_displacement component {component}", tags,
                                why="the reported reaction force would be split between them")
        self.rows = pc.Rows()
        for key, value in prescribed.items():
            if (not isinstance(key, tuple) or len(key) != 2 or not isinstance(key[0], str)
                    or isinstance(key[1], (bool, np.bool_)) or key[1] not in (0, 1)):
                raise ValueError("prescribed_displacement keys must be (tag of mesh.boundary_edges, component 0|1)")
            tag, component = key[0], int(key[1])
            if tag in traction and not _is_zero_component(traction[tag], component):
                raise ValueError(f"tag {tag!r} prescribes displacement component {component} and gives a traction "
                                 "with that component (only a constant zero component may share the tag)")
            loaded = tuple(t for t in traction if t != tag and not _is_zero_component(traction[t], component))
            refuse_shared_edges(lambda tag: boundary.tags.get(tag, ()), "traction", loaded, [(f"prescribed_displacement component {component}", (tag,))])
            pc.numpy_only(value, "prescribed_displacement", _MODULE)
            fn = pc.sampler(value, "prescribed_displacement", (), "value", True)
            for dof in boundary.dofs(tag, "prescribed_displacement", 2):
                self.rows.put(2 * dof + component, fn, scalar.points[dof], f"({tag!r}, {component})",
                              f"{tag}")
        _check_rigid_modes(scalar.points, list(self.rows.tags))
        _refuse_free_parts(mesh, scalar, list(self.rows.tags))
        self.tractions = {}
        shapes = pc.edge_shapes(2)
        for tag, value in traction.items():
            pc.numpy_only(value, "traction", _MODULE)
            fn = pc.sampler(value, "traction", (2,), "boundary", True)
            points, weights, normals, dofs = boundary.edge_rule(tag, "traction")
            self.tractions[tag] = (fn, points, weights, normals, dofs, shapes)
        self.body = None
        if body is not None:
            pc.numpy_only(body, "body_force_density", _MODULE)
            self.body = pc.sampler(body, "body_force_density", (2,), "value", True)
        self.scalar = scalar

    def loads(self, t, size):
        load = np.zeros(size)
        applied = {}
        for tag, (fn, points, weights, normals, dofs, shapes) in self.tractions.items():
            E, G = weights.shape
            tr = fn(points.reshape(-1, 2), np.repeat(normals, G, axis=0), t).reshape(E, G, 2)
            local = np.einsum("egc,eg,gi->eic", tr, weights, shapes)
            for c in (0, 1):
                np.add.at(load, 2 * dofs + c, local[..., c])
            applied[tag] = np.einsum("egc,eg->c", tr, weights)
        body = np.zeros(2)
        if self.body is not None:
            s = self.scalar
            f = self.body(s.quadrature.reshape(-1, 2), None, t).reshape(*s.quadrature.shape[:2], 2)
            local = np.einsum("tq,qi,tqc->tic", s.wq, s.values, f)
            cells = s.cells
            for c in (0, 1):
                np.add.at(load, 2 * cells + c, local[..., c])
            body = np.einsum("tq,tqc->c", s.wq, f)
        return load, applied, body


def _apply(blocks, H, x, offset, a0, dt):
    """The step matrix times the double-double pair x, with -dt H p in its level-free form."""
    K, C, CT, Ms = blocks
    u, p = tuple(v[:offset] for v in x), tuple(v[offset:] for v in x)
    top = dd.add(K(u), dd.scale(C(p), -1.0))
    storage = dd.scale(dd.add(CT(u), Ms(p)), -a0)
    return dd.concatenate([top, dd.add(storage, dd.scale(pc.level_free_product(H, p), -dt))])


def _storage(blocks, x, offset):
    """C^T u + Ms p of the doubles x = (u, p), as a double-double pair."""
    _, _, CT, Ms = blocks
    return dd.add(CT((x[:offset], np.zeros(offset))), Ms((x[offset:], np.zeros(len(x) - offset))))


def _normalized(pairs):
    """Per-step sums over the largest sum of absolute values of the run; the initial state reads 0."""
    largest = max((scale for _, scale in pairs[1:]), default=0.0)
    return [0.0] + [value / largest if largest > 0 else 0.0 for value, _ in pairs[1:]]


def _check_material(mesh, youngs_modulus, poisson_ratio, biot_coefficient, storage_coefficient):
    E = pc.per_triangle(mesh, youngs_modulus, "youngs_modulus", positive=True)
    nu = pc.per_triangle(mesh, poisson_ratio, "poisson_ratio", upper=0.5)
    if np.any(nu <= -1):
        raise ValueError("poisson_ratio must be > -1")
    alpha = pc.per_triangle(mesh, biot_coefficient, "biot_coefficient", lower=0.0, closed_upper=1.0)
    S = pc.per_triangle(mesh, storage_coefficient, "storage_coefficient", lower=0.0)
    return E, nu, alpha, S


def solve_poroelasticity(mesh, *, youngs_modulus, poisson_ratio, biot_coefficient, storage_coefficient,
                         permeability, dynamic_viscosity, time, prescribed_displacement, prescribed_pore_pressure,
                         traction=None, inward_volumetric_flux=None, body_force_density=None,
                         fluid_source_density=None, fluid_mass_density=None, gravitational_acceleration=None,
                         initial_displacement=None, initial_pore_pressure=None, time_integration="bdf2",
                         plane="strain"):
    """Solve quasi-static Biot consolidation in plane strain; returns a PoroelasticityResult.

    youngs_modulus (Pa > 0), poisson_ratio (-1 < nu < 0.5; drained), biot_coefficient (0 <= alpha <= 1),
        storage_coefficient (S = 1/M >= 0, 1/Pa), permeability (m^2: scalar > 0 or SPD (2, 2)), dynamic_viscosity
        (Pa s > 0): scalars or {region name: value}.
    time: increasing nonnegative instants in s (at least two); time_integration "bdf2" (default; uniform grid) or
        "backward_euler" (any grid). From rest unless initial_displacement ((N+E, 2) m at the P2 dofs) and
        initial_pore_pressure (scalar or (N,) Pa) are given; loads and prescribed values act from the first step, so a
        load applied at time[0] is a step load and the first step is the undrained response.
    prescribed_displacement: {(tag, component 0|1): m, or a callback (t) or (points (Q, 2), t) -> (Q,)}, held at
        every P2 dof on the tag's edges; prescribed_pore_pressure: {tag: Pa or callback} at the tag's nodes.
    traction: {tag: (2,) Pa, or a callback (t) -> (2,) or (points, outward_normals, t) -> (Q, 2)}; zero elsewhere.
        A tag may not prescribe a displacement component and give a traction with that component (a constant
        zero component may share the tag). inward_volumetric_flux: {tag: m/s or callback (t) or
        (points, outward_normals, t)}; a tag may not also have a prescribed pressure; untagged edges are
        impermeable. body_force_density: (2,) N/m^3 or a callback (t) or (points, t) -> (Q, 2);
        fluid_source_density: 1/s, scalar, region table or callback (t) or (points, t); fluid_mass_density with
        gravitational_acceleration ((2,) m/s^2): the gravity part of the Darcy flux (the body force is separate).
    plane: "strain" only (plane stress and axisymmetric forms are refused).
    Raises ValueError for invalid input or a singular step: a part of the mesh that can move as a rigid
    body, or S = 0 in a separate part with no prescribed pressure and no skeleton that can move.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("biot_coefficient", biot_coefficient), ("storage_coefficient", storage_coefficient),
                        ("permeability", permeability), ("dynamic_viscosity", dynamic_viscosity), ("time", time),
                        ("body_force_density", body_force_density), ("fluid_source_density", fluid_source_density),
                        ("fluid_mass_density", fluid_mass_density),
                        ("gravitational_acceleration", gravitational_acceleration),
                        ("initial_displacement", initial_displacement), ("initial_pore_pressure", initial_pore_pressure)):
        refuse_text(name, value)
    for name, value in (("prescribed_displacement", prescribed_displacement),
                        ("prescribed_pore_pressure", prescribed_pore_pressure), ("traction", traction),
                        ("inward_volumetric_flux", inward_volumetric_flux)):
        refuse_tagged_text(name, value)
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("biot_coefficient", biot_coefficient), ("storage_coefficient", storage_coefficient),
                        ("permeability", permeability), ("dynamic_viscosity", dynamic_viscosity), ("time", time),
                        ("fluid_mass_density", fluid_mass_density),
                        ("gravitational_acceleration", gravitational_acceleration),
                        ("initial_displacement", initial_displacement), ("initial_pore_pressure", initial_pore_pressure)):
        pc.numpy_only(value, name, _MODULE)
    if plane != "strain":
        raise ValueError("plane must be 'strain': galerkin.poroelasticity offers plane strain only (plane stress "
                         "and axisymmetric forms are not part of this version)")
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    times, nominal = pc.time_grid(time, time_integration)
    E, nu, alpha, S = _check_material(mesh, youngs_modulus, poisson_ratio, biot_coefficient, storage_coefficient)
    mob = pc.mobility(mesh, permeability, dynamic_viscosity)
    rho_g = pc.gravity(mesh, fluid_mass_density, gravitational_acceleration)

    vector = pc.Scalar(mesh, 2)
    pressure = pc.Scalar(mesh, 1, space=vector.space)
    boundary = pc.Boundary(mesh, vector.space)
    nu_dof, np_dof = 2 * vector.size, pressure.size
    mech = _Mechanics(mesh, vector, boundary, prescribed_displacement, traction, body_force_density)
    flow = PressureBoundary(mesh, pressure, boundary, prescribed_pore_pressure, inward_volumetric_flux, transient=True)

    T = len(mesh.triangles)
    udof = (2 * vector.cells[:, :, None] + np.arange(2)).reshape(T, -1)      # local order 2 a + c
    B = _strain_matrix(vector.gradients)                                       # (T, Q, 3, 12)
    D = _plane_strain(E, nu)
    K = pc.assemble(udof, udof, np.einsum("tq,tqai,tab,tqbj->tij", vector.wq, B, D, B), (nu_dof, nu_dof))
    div = B[..., 0, :] + B[..., 1, :]
    C = pc.assemble(udof, pressure.cells,
                    np.einsum("t,tq,tqi,qj->tij", alpha, vector.wq, div, pressure.values), (nu_dof, np_dof))
    _refuse_parts_without_pressure_level(mesh, pressure, flow, mech, C, S)
    Ms = pc.mass(pressure, S)
    levels = StoredLevels(mesh, pressure, flow.rows.entries, Ms, "solve_poroelasticity", (K, C, list(mech.rows.entries)))
    H = pc.diffusion(pressure, mob)
    gravity_rhs = pc.gravity_load(pressure, mob, rho_g)
    src_fn = source_sampler(mesh, fluid_source_density, transient=True)

    u0 = np.zeros((vector.size, 2)) if initial_displacement is None else np.asarray(initial_displacement, float)
    if u0.shape != (vector.size, 2) or not np.all(np.isfinite(u0)):
        raise ValueError(f"initial_displacement must be a finite ({vector.size}, 2) array at the P2 dofs")
    p0 = np.zeros(np_dof) if initial_pore_pressure is None else initial_field(initial_pore_pressure, np_dof, "initial_pore_pressure")
    states = [np.concatenate([u0.ravel(), p0])]

    disp_tags = sorted({t for ts in mech.rows.tags.values() for t in ts})
    flow_tags = list(dict.fromkeys([t for ts in flow.rows.tags.values() for t in ts] + list(flow.fluxes)))
    reactions = {tag: [np.zeros(2)] for tag in disp_tags}
    applied = {tag: [np.zeros(2)] for tag in mech.tractions}
    flows = {tag: [0.0] for tag in flow_tags}
    bodies, sources, volumes = [np.zeros(2)], [0.0], [float(np.sum(C.T @ states[0][:nu_dof] + Ms @ p0))]
    fluid_bal, force_bal = [0.0], [0.0]
    cache = {}
    offset = nu_dof
    products = tuple(dd.Product(m) for m in (K, C, C.T, Ms))
    for step in range(1, len(times)):
        dt = times[step] - times[step - 1]
        a0, a1, a2 = pc.coefficients(time_integration, step)
        prev = states[-1]
        older = states[-2] if len(states) > 1 else states[-1]
        A = sp.bmat([[K, -C], [-a0 * C.T, -(a0 * Ms + dt * H)]], format="csr")
        star = a1 * prev + a2 * older
        mech_load, step_applied, body = mech.loads(times[step], nu_dof)
        src, source_rate = source_load(pressure, src_fn, times[step])
        flux, given = flow.flux_load(times[step])
        # The last steps' storage as a pair: at a small dt its rounding in doubles, over dt, exceeds the flow rates.
        stored = _storage(products, star, nu_dof)
        rhs = dd.concatenate([(mech_load, np.zeros(nu_dof)), dd.add(stored, (-dt * (src + flux + gravity_rhs), 0.0))])
        fixed = dict(mech.rows.values(times[step]))
        fixed.update({offset + row: value for row, value in flow.rows.values(times[step]).items()})
        x, residual = pc.constrained_solve(A, rhs, fixed, cache, pc.step_key(nominal or dt, a0), "solve_poroelasticity",
                                           apply=lambda v, a0=a0, dt=dt: _apply(products, H, v, nu_dof, a0, dt),
                                           pressure=(offset, levels.judged, pressure.points))
        levels.check(-residual[nu_dof:] / dt, x[nu_dof:], prev[nu_dof:], (a0, a1, a2), dt)
        states.append(x)
        mech_res = residual[:nu_dof]
        flow_res = -residual[nu_dof:] / dt                                    # rate form: the inflow at fixed rows
        per_tag = {tag: np.zeros(2) for tag in disp_tags}
        for row, tags in mech.rows.tags.items():
            for tag in tags:
                per_tag[tag][row % 2] += mech_res[row] / len(tags)
        for tag in disp_tags:
            reactions[tag].append(per_tag[tag])
        for tag in mech.tractions:
            applied[tag].append(np.asarray(step_applied[tag], float))
        bodies.append(np.asarray(body, float))
        step_flows = flow.flows(flow_res, given)
        for tag in flow_tags:
            flows[tag].append(step_flows.get(tag, 0.0))
        sources.append(source_rate)
        u, p = x[:nu_dof], x[nu_dof:]
        volumes.append(float(np.sum(C.T @ u + Ms @ p)))
        combo = a0 * x + star
        storage = math.fsum(np.concatenate(_storage(products, combo, nu_dof))) / dt
        terms = [storage, *step_flows.values(), -source_rate]
        fluid_bal.append((float(sum(terms)), sum(abs(v) for v in terms)))
        forces = [*per_tag.values(), *(np.asarray(v, float) for v in step_applied.values()), np.asarray(body, float)]
        total = np.sum(forces, axis=0)
        magnitude = np.sum(np.abs(forces), axis=0)
        largest = float(np.max(magnitude))
        force_bal.append(float(np.max(np.abs(total)) / largest) if largest > 0 else 0.0)

    fluid_bal = _normalized(fluid_bal)
    states = np.array(states)
    displacement = states[:, :nu_dof].reshape(len(times), vector.size, 2)
    pore = states[:, nu_dof:]
    centre_grad = p2.basis_gradients(vector.grad, _CENTROID)[:, 0]                 # (T, 6, 2)
    Bc = _strain_matrix(centre_grad)                                             # (T, 3, 12)
    local_u = displacement[:, vector.cells].reshape(len(times), T, 12)
    strain = np.einsum("tai,sti->sta", Bc, local_u)
    effective = np.einsum("tab,stb->sta", D, strain)
    p_centre = pore[:, pressure.cells].mean(axis=2)
    total_stress = effective - (alpha[None, :] * p_centre)[..., None] * np.array([1.0, 1.0, 0.0])
    vol = strain[..., 0] + strain[..., 1]
    content = alpha[None, :] * vol + S[None, :] * p_centre
    grad_p = np.einsum("tid,sti->std", pressure.grad, pore[:, pressure.cells])
    if rho_g is not None:
        grad_p = grad_p - rho_g[None]
    darcy = -np.einsum("tde,ste->std", mob, grad_p)
    frozen = lambda v: pc.readonly_copy(np.asarray(v))                          # noqa: E731
    return PoroelasticityResult(
        time=frozen(times), displacement=frozen(displacement), pore_pressure=frozen(pore),
        edges=frozen(vector.space.edges), time_integration=time_integration, darcy_velocity=frozen(darcy),
        effective_stress=frozen(effective), total_stress=frozen(total_stress), volumetric_strain=frozen(vol),
        fluid_content=frozen(content),
        reaction_force_per_depth=MappingProxyType({t: frozen(v) for t, v in reactions.items()}),
        applied_force_per_depth=MappingProxyType({t: frozen(v) for t, v in applied.items()}),
        applied_body_force_per_depth=frozen(bodies),
        outward_volumetric_flow_rate_per_depth=MappingProxyType({t: frozen(v) for t, v in flows.items()}),
        fluid_source_rate_per_depth=frozen(sources), fluid_volume_per_depth=frozen(volumes),
        fluid_balance_residual=frozen(fluid_bal), force_balance_residual=frozen(force_bal))
