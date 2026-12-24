# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D conjugate heat pieces shared by galerkin.conjugate_heat and galerkin.buoyant_flow: the edge rule, the
exterior edges, the per-triangle properties and sources, the tagged edges, the prescribed temperatures, the
SUPG parameter, the enthalpy-flow terms of the heat rates and the velocity at the P2 points (also used by
galerkin.transient_conjugate_heat).

Package-private: both solvers import these names so that neither reads the other's private helpers. Moved unchanged
from galerkin.conjugate_heat (only the names lost their leading underscore).
"""
from collections.abc import Mapping

import numpy as np
from scipy.spatial import cKDTree

from . import _electrostatics_p2 as _p2
from .core.backend import is_live
from .core.checks import finite_scalar, readonly_copy
from .core.materials import region_property
from .mhd import MhdFlowResult
from .navier_stokes import NavierStokesResult
from .stokes import StokesResult
from ._shared_edges import refuse_dropped, refuse_shared_edges

EDGE_POINTS, EDGE_WEIGHTS = np.polynomial.legendre.leggauss(5)
EDGE_POINTS, EDGE_WEIGHTS = (EDGE_POINTS + 1) / 2, EDGE_WEIGHTS / 2
SERIES = 1e-3                     # below this cell Peclet number, coth(Pe) - 1/Pe by its series


def local_edges(triangles):
    """(T, 3, 2) local edges (v0 v1), (v1 v2), (v2 v0), oriented as the triangle."""
    return np.stack([triangles[:, list(pair)] for pair in _p2.LOCAL_EDGES], axis=1)


def exterior_mask(triangles):
    """(T, 3) True where a triangle's local edge is on the exterior (belongs to no other triangle)."""
    key = np.sort(local_edges(triangles), axis=2).reshape(-1, 2)
    _uniq, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    return (counts[inverse.ravel()] == 1).reshape(-1, 3)


def per_triangle(mesh, value, label, positive):
    if is_live(value) or (isinstance(value, Mapping) and any(is_live(v) for v in value.values())):
        raise TypeError(f"{label}: galerkin.conjugate_heat takes NumPy values only")
    out = region_property(mesh, value, label, positive=positive)
    out = np.broadcast_to(np.asarray(out, dtype=float), (len(mesh.triangles),)).copy()
    if np.any(out < 0):
        raise ValueError(f"{label} must be >= 0")
    return out


def source_values(mesh, value, points):
    """Q at the quadrature points (T, Q)."""
    shape = points.shape[:2]
    if value is None:
        return np.zeros(shape)
    if callable(value):
        raw = value(readonly_copy(points.reshape(-1, 2)))
        if is_live(raw):
            raise TypeError("heat_source_density: galerkin.conjugate_heat takes NumPy values only")
        array = np.asarray(raw)
        if array.dtype.kind not in "iuf" or array.shape != (points.shape[0] * points.shape[1],):
            raise ValueError("a heat_source_density callback must return a real (Q,) array for (Q, 2) positions")
        array = array.astype(float).reshape(shape)
        if not np.all(np.isfinite(array)):
            raise ValueError("heat_source_density must be finite")
        return array
    if isinstance(value, np.ndarray) and value.ndim == 2:
        if value.dtype.kind not in "iuf" or value.shape != shape or not np.all(np.isfinite(value)):
            raise ValueError(f"heat_source_density as an array must be finite and {shape}: one value per triangle and "
                             "quadrature point, as heat_source_density() of a liquid-metal flow on this mesh gives. "
                             "For a flow on a region_submesh put its rows at the kept triangles, zero elsewhere")
        return value.astype(float)
    return np.broadcast_to(signed_per_triangle(mesh, value, "heat_source_density")[:, None], shape).copy()


def signed_per_triangle(mesh, value, label):
    if is_live(value) or (isinstance(value, Mapping) and any(is_live(v) for v in value.values())):
        raise TypeError(f"{label}: galerkin.conjugate_heat takes NumPy values only")
    out = region_property(mesh, value, label)
    return np.broadcast_to(np.asarray(out, dtype=float), (len(mesh.triangles),)).copy()


def tag_edges(mesh, exterior_oriented, exterior_key, tag, name):
    if tag in mesh.boundary_edges:
        out = []
        for a, b in np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2).tolist():
            key = (min(a, b), max(a, b))
            if key not in exterior_key:
                raise ValueError(f"{name} tag {tag!r} holds an edge ({a}, {b}) that is not on the exterior boundary")
            out.append(exterior_key[key])
        return np.array(out, dtype=int).reshape(-1, 3)
    if tag in mesh.boundary:
        nodes = set(np.asarray(mesh.boundary[tag], dtype=int).tolist())
        return np.array([row for row in exterior_oriented.tolist() if row[0] in nodes and row[1] in nodes],
                        dtype=int).reshape(-1, 3)
    raise ValueError(f"{name} tag {tag!r} is not a tag of mesh.boundary_edges or mesh.boundary")


def refuse_overlapping_loads(tag_edges, prescribed, flux, convection):
    """Refuse a heat flux or a convection under two tags that share an edge (it would be applied twice), and one on an
    edge of a prescribed temperature tag (it would have no effect). Temperatures given by dof index take every load:
    the heat balance evaluates the rates at a known temperature that way."""
    held_tags = tuple(key for key in prescribed if isinstance(key, str))
    for name, loads in (("inward_heat_flux", flux), ("convection", convection)):
        def edges(tag, name=name):
            return tag_edges(tag, name)[:, :2]
        refuse_shared_edges(edges, name, tuple(loads or ()))
        refuse_dropped(edges, name, tuple(loads or ()), "prescribed_temperature", held_tags)


def prescribed_temperatures(mesh, prescribed, order, space, n_dof, exterior_edges, tag_edges):
    if not isinstance(prescribed, Mapping):
        raise ValueError("prescribed_temperature must map boundary tags or dof indices to temperatures in K")
    fixed, origin = {}, {}

    def put(dofs, value, source):
        for dof in dofs:
            if fixed.setdefault(dof, value) != value:
                raise ValueError(f"prescribed_temperature gives dof {dof} two temperatures: {fixed[dof]!r} K from "
                                 f"{origin[dof]} and {value!r} K from {source}")
            origin.setdefault(dof, source)

    for key, value in prescribed.items():
        if is_live(value):
            raise TypeError("prescribed_temperature: galerkin.conjugate_heat takes NumPy values only")
        value = finite_scalar(value, "prescribed_temperature value")
        if isinstance(key, str):
            rows = tag_edges(key, "prescribed_temperature")
            if not len(rows):
                raise ValueError(f"prescribed_temperature tag {key!r} holds no exterior edge")
            dofs = rows[:, :2].ravel().tolist()
            if order == 2:
                dofs += [space.edge_dof[(min(a, b), max(a, b))] for a, b in rows[:, :2].tolist()]
            put(sorted(set(dofs)), value, f"tag {key!r}")
            continue
        if isinstance(key, (bool, np.bool_)) or not isinstance(key, (int, np.integer)):
            raise ValueError("prescribed_temperature keys must be boundary tags (str) or dof indices (int)")
        if not 0 <= key < n_dof:
            raise ValueError(f"prescribed_temperature dof {key} is outside the {n_dof} temperature dofs")
        put([int(key)], value, "its own entry")
    if order == 2 and fixed and not any(isinstance(k, str) for k in prescribed) and max(fixed) < space.nodes:
        member = np.zeros(space.nodes, dtype=bool)
        member[list(fixed)] = True
        both = exterior_edges[member[exterior_edges].all(axis=1)]
        if len(both):
            a, b = (int(i) for i in both[0])
            raise ValueError(f"prescribed_temperature names both ends of {len(both)} exterior edge(s) "
                             f"(e.g. ({a}, {b})) "
                             "and no midpoint dof; with element_order=2 give the tag ({'left': 300.0}) or the midpoint "
                             "dofs (N + the edge's index in result.edges) as well")
    return fixed


def prescribed_temperatures_with_walls(mesh, prescribed, order, space, n_dof, exterior_edges, tag_edges,
                                       wall_dofs=None):
    """({dof: K}, wall corners) of prescribed_temperature. With ``wall_dofs`` (a set of temperature dofs where the
    velocity is zero), a dof shared by two tags of different values takes the value of the tag that is a wall (all
    its dofs in wall_dofs) when the other is not: the heated channel's inlet at 300 K meeting its wall at 310 K. The
    dofs so decided are returned sorted. Two walls, two tags that are not walls, or a dof entry of its own that
    disagree are refused, as without wall_dofs."""
    if not isinstance(prescribed, Mapping):
        raise ValueError("prescribed_temperature must map boundary tags or dof indices to temperatures in K")
    fixed, origin, tag_dofs = {}, {}, {}
    walls = set() if wall_dofs is None else set(int(d) for d in wall_dofs)
    corners = set()

    def is_wall(source):
        return wall_dofs is not None and source in tag_dofs and tag_dofs[source] <= walls

    def put(dofs, value, source):
        for dof in dofs:
            if dof not in fixed:
                fixed[dof], origin[dof] = value, source
                continue
            if fixed[dof] == value:
                continue
            first, second = is_wall(origin[dof]), is_wall(source)
            if first != second:                     # exactly one of the two tags is a wall: its value holds the dof
                if second:
                    fixed[dof], origin[dof] = value, source
                corners.add(dof)
                continue
            raise ValueError(f"prescribed_temperature gives dof {dof} two temperatures: {fixed[dof]!r} K from "
                             f"{origin[dof]} and {value!r} K from {source}")

    entries = []
    for key, value in prescribed.items():
        if is_live(value):
            raise TypeError("prescribed_temperature: galerkin.conjugate_heat takes NumPy values only")
        value = finite_scalar(value, "prescribed_temperature value")
        if isinstance(key, str):
            rows = tag_edges(key, "prescribed_temperature")
            if not len(rows):
                raise ValueError(f"prescribed_temperature tag {key!r} holds no exterior edge")
            dofs = rows[:, :2].ravel().tolist()
            if order == 2:
                dofs += [space.edge_dof[(min(a, b), max(a, b))] for a, b in rows[:, :2].tolist()]
            tag_dofs[f"tag {key!r}"] = set(dofs)
            entries.append((sorted(set(dofs)), value, f"tag {key!r}"))
            continue
        if isinstance(key, (bool, np.bool_)) or not isinstance(key, (int, np.integer)):
            raise ValueError("prescribed_temperature keys must be boundary tags (str) or dof indices (int)")
        if not 0 <= key < n_dof:
            raise ValueError(f"prescribed_temperature dof {key} is outside the {n_dof} temperature dofs")
        entries.append(([int(key)], value, "its own entry"))
    for dofs, value, source in entries:
        put(dofs, value, source)
    if order == 2 and fixed and not any(isinstance(k, str) for k in prescribed) and max(fixed) < space.nodes:
        member = np.zeros(space.nodes, dtype=bool)
        member[list(fixed)] = True
        both = exterior_edges[member[exterior_edges].all(axis=1)]
        if len(both):
            a, b = (int(i) for i in both[0])
            raise ValueError(f"prescribed_temperature names both ends of {len(both)} exterior edge(s) "
                             f"(e.g. ({a}, {b})) "
                             "and no midpoint dof; with element_order=2 give the tag ({'left': 300.0}) or the midpoint "
                             "dofs (N + the edge's index in result.edges) as well")
    return fixed, sorted(corners)


def supg_tau(speed, h, rho_c, k, order):
    """The SUPG parameter per triangle."""
    tau = np.zeros_like(speed)
    on = (speed > 0) & (rho_c > 0) & (h > 0)
    pe = rho_c[on] * speed[on] * h[on] / (2 * order * k[on])
    xi = np.where(pe < SERIES, pe / 3 - pe**3 / 45, 1 / np.tanh(np.maximum(pe, SERIES)) - 1 / np.maximum(pe, SERIES))
    tau[on] = h[on] / (2 * order * speed[on]) * xi
    return tau


def enthalpy_terms(mesh, p, t, rho_c, w, div_u, phi, T_local, u_local, order, tag_edges):
    """The terms of int rho_c u . grad T = exterior + divergence + interior jump: (divergence, exterior total,
    interior jump, {tag: outward enthalpy flow}) for the (T, Q) weights ``w``, the velocity divergence ``div_u`` at
    the points, the temperature basis ``phi`` (Q, nb) and the local temperatures and velocities."""
    s = EDGE_POINTS
    exterior_local = exterior_mask(t)
    divergence = -float(np.einsum("t,tq,tq,qi,ti->", rho_c, w, div_u, phi, T_local))
    all_local = local_edges(t)
    edge_flow = np.zeros((len(t), 3))
    vertex_bary = np.eye(3)
    for e, (i, j) in enumerate(_p2.LOCAL_EDGES):
        b = (1 - s)[:, None] * vertex_bary[i] + s[:, None] * vertex_bary[j]        # (5, 3)
        tangent = p[all_local[:, e, 1]] - p[all_local[:, e, 0]]                    # (T, 2), length included
        normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1)                 # outward for ccw, |n| = length
        u_e = np.einsum("qi,tic->tqc", _p2.basis(b), u_local)
        T_e = np.einsum("qi,ti->tq", b if order == 1 else _p2.basis(b), T_local)
        edge_flow[:, e] = rho_c * np.einsum("q,tqc,tc,tq->t", EDGE_WEIGHTS, u_e, normal, T_e)
    exterior_total = float(edge_flow[exterior_local].sum())
    jump = float(edge_flow[~exterior_local].sum())
    by_tag = {}
    for tag in mesh.boundary_edges:
        rows = tag_edges(tag, "outward_enthalpy_flow_per_depth")
        local_of = {(int(a), int(b), int(k_)) for a, b, k_ in rows.tolist()}
        total = 0.0
        for a, b, k_ in local_of:
            e = [tuple(x) for x in all_local[k_].tolist()].index((a, b))
            total += float(edge_flow[k_, e])
        by_tag[tag] = total
    return divergence, exterior_total, jump, by_tag


def advected_regions(mesh, u_local, carries):
    """The names of the regions where the velocity (T, P, dim) at the elements' P2 points is not zero and ``carries``
    (T,) is true (rho_c > 0), when that is every region with rho_c > 0: one velocity then moves the whole body, a
    solid included. Empty when some region with rho_c > 0 rests, as a flow confined to the fluid leaves the solid;
    two fluid regions beside a wall at rest are then not a solid carried with the flow (the rule stood for any two
    moved regions and fired on buoyant_double_glazing's inner and outer gaps; review, 2026-12-23)."""
    names = getattr(mesh, "region_names", None)
    if not names or getattr(mesh, "regions", None) is None:
        return []
    speed = np.max(np.linalg.norm(u_local, axis=2), axis=1)
    top = float(speed.max()) if speed.size else 0.0
    if top == 0.0:
        return []
    moving = (speed > 1e-12 * top) & np.asarray(carries, dtype=bool)
    regions = np.asarray(mesh.regions)
    carries = np.asarray(carries, dtype=bool)
    moved = [name for i, name in enumerate(names) if np.any(moving & (regions == i))]
    resting = [name for i, name in enumerate(names) if name not in moved and np.any(carries & (regions == i))]
    return [] if resting else moved


def on_a_submesh(velocity, elements):
    """True when ``velocity`` is a flow result (steady or transient, 2D or 3D) solved on a sub-mesh with fewer than
    ``elements`` elements: it is zero outside the regions it was solved on, which the user chose as the fluid, so it
    carries no solid (simcase's steady conjugate kinds give every solid rho_c = 0 and pass such a flow; review,
    2026-12-23)."""
    sub = getattr(velocity, "mesh", None)
    if sub is None or callable(velocity):
        return False
    cells = getattr(sub, "triangles", None)
    if cells is None:
        cells = getattr(sub, "tets", None)
    return cells is not None and len(cells) < elements


REGION_VELOCITY_REMEDY = ("give {region name: velocity} for the fluid (the others rest), or a velocity that is zero "
                          "in the solid")
#: the 3D engine takes no {region: velocity}; a flow result on a sub-mesh is zero outside it
SUBMESH_REMEDY = ("give a flow result solved on the fluid's sub-mesh (region_submesh_3d), which is zero outside it, "
                  "or a velocity that is zero in the solid")


def advected_regions_message(names, remedy=REGION_VELOCITY_REMEDY):
    return (f"one prescribed_velocity moves the regions {names}, every one with rho_c > 0: a solid among them is "
            f"carried with the flow; {remedy}")


# -- the velocity at the P2 points (moved unchanged from galerkin.conjugate_heat) ---------------------------------

MATCH = 1e-12                     # coordinate match of a sub-mesh, relative to the mesh extent
NO_SLIP = 1e-12                   # interface speed, relative to the largest speed of the sub-mesh result


def local_points(p, t):
    """(T, 6, 2) the P2 points of every triangle: the vertices, then the local edge midpoints."""
    vertices = p[t]
    mids = np.stack([(vertices[:, i] + vertices[:, j]) / 2 for i, j in _p2.LOCAL_EDGES], axis=1)
    return np.concatenate([vertices, mids], axis=1)


def check_velocity_array(array, shape, name):
    if is_live(array):
        raise TypeError(f"{name}: galerkin.conjugate_heat takes NumPy values only")
    array = np.asarray(array)
    if array.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be real")
    array = np.broadcast_to(array.astype(float), shape)
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must be finite")
    return array


def velocity_values(mesh, velocity, p, t, space):
    """The velocity as (T, 6, 2) values at every triangle's P2 points."""
    if isinstance(velocity, (StokesResult, NavierStokesResult, MhdFlowResult)):
        return from_flow_result(mesh, velocity, p, t, space)
    if callable(velocity):
        points = local_points(p, t)
        raw = velocity(readonly_copy(points[..., 0]), readonly_copy(points[..., 1]))
        return check_velocity_array(raw, points.shape, "prescribed_velocity").copy()
    array = np.asarray(velocity) if not is_live(velocity) else velocity
    if getattr(array, "shape", None) == (space.size, 2):
        return check_velocity_array(array, (space.size, 2), "prescribed_velocity")[space.cells].copy()
    if getattr(array, "shape", None) == (2,):
        return np.broadcast_to(check_velocity_array(array, (2,), "prescribed_velocity"), (len(t), 6, 2)).copy()
    raise ValueError(f"prescribed_velocity must be a StokesResult, a NavierStokesResult or an MhdFlowResult, a "
                     f"({space.size}, 2) array at the P2 dofs of the mesh (the nodes, then the edge midpoints), a "
                     "callable (x, y) -> (..., 2) or a constant 2-vector")


def from_flow_result(mesh, result, p, t, space):
    """Map a planar flow result on ``mesh`` or on a sub-mesh of it to (T, 6, 2); zero outside it."""
    if getattr(result, "coordinate_system", "cartesian") != "cartesian":
        raise ValueError("prescribed_velocity must be a planar (cartesian) flow result")
    sub = result.mesh
    extent = max(float(np.ptp(p, axis=0).max()), np.finfo(float).tiny)
    distance, parent = cKDTree(p).query(np.asarray(sub.nodes, dtype=float))
    if np.any(distance > MATCH * extent):
        raise ValueError("the prescribed_velocity result's mesh is not a sub-mesh of this mesh: a node of it "
                         "matches no node "
                         f"(largest distance {float(distance.max()):.3e} m)")
    lookup = {tuple(sorted(tri)): k for k, tri in enumerate(t.tolist())}
    matched = np.full(len(t), False)
    for tri in parent[np.asarray(sub.triangles)].tolist():
        k = lookup.get(tuple(sorted(tri)))
        if k is None:
            raise ValueError("the prescribed_velocity result's mesh is not a sub-mesh of this mesh: a triangle of "
                             "it is not a "
                             "triangle of this mesh")
        matched[k] = True
    values = np.zeros((space.size, 2))
    held = np.zeros(space.size, dtype=bool)
    sub_u = np.asarray(result.velocity, dtype=float)
    n_sub = len(sub.nodes)
    values[parent] = sub_u[:n_sub]
    held[parent] = True
    for k, (a, b) in enumerate(np.asarray(result.edges, dtype=int).tolist()):
        dof = space.edge_dof[tuple(sorted((int(parent[a]), int(parent[b]))))]
        values[dof] = sub_u[n_sub + k]
        held[dof] = True
    inside = np.zeros(space.size, dtype=bool)
    inside[space.cells[matched].ravel()] = True
    outside = np.zeros(space.size, dtype=bool)
    outside[space.cells[~matched].ravel()] = True
    shared = inside & outside
    speed = np.linalg.norm(values, axis=1)
    top = float(speed.max()) if len(speed) else 0.0
    if np.any(speed[shared] > NO_SLIP * top):
        raise ValueError("the velocity is not zero on the interface between the flow result's mesh and the rest of "
                         f"this mesh (largest interface speed {float(speed[shared].max()):.3e} m/s): the "
                         "fluid–solid interface must be a no-slip wall")
    local = values[space.cells]
    local[~matched] = 0.0
    return local
