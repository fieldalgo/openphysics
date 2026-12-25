# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D conjugate heat pieces shared by galerkin.conjugate_heat and galerkin.buoyant_flow: the edge rule, the
exterior edges, the per-triangle properties and sources, the tagged edges, the prescribed temperatures and the
SUPG parameter and the enthalpy-flow terms of the heat rates.

Package-private: both solvers import these names so that neither reads the other's private helpers. Moved unchanged
from galerkin.conjugate_heat (only the names lost their leading underscore).
"""
from collections.abc import Mapping

import numpy as np

from . import _electrostatics_p2 as _p2
from .core.backend import is_live
from .core.checks import finite_scalar, readonly_copy
from .core.materials import region_property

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


def prescribed_temperatures(mesh, prescribed, order, space, n_dof, exterior_edges, tag_edges):
    """{dof: K} of prescribed_temperature; a dof that two entries give different values is refused."""
    return prescribed_temperatures_with_walls(mesh, prescribed, order, space, n_dof, exterior_edges, tag_edges)[0]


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
