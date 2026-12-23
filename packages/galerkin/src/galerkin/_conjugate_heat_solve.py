# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D conjugate heat solve on checked inputs and the mapping of a flow result's P2 fields, shared by
galerkin.conjugate_heat and galerkin.turbulent_heat.

Package-private: both modules import these names so that neither reads the other's private helpers. Moved unchanged
from galerkin.conjugate_heat (only the names lost their leading underscore).
"""
import warnings
from collections.abc import Mapping
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from . import _electrostatics_p2 as _p2
from .core.backend import is_live
from .core.checks import finite_scalar, readonly_copy
from .core.triangles import triangle_geometry
from ._shared_edges import refuse_dropped, refuse_shared_edges
from ._conjugate_heat_common import (EDGE_POINTS as _EDGE_POINTS, EDGE_WEIGHTS as _EDGE_WEIGHTS,
                                     exterior_mask as _exterior_mask, local_edges as _local_edges,
                                     prescribed_temperatures_with_walls as _prescribed, source_values as _source,
                                     tag_edges as _tag_edges, supg_tau as _tau)

_RESIDUAL_TOLERANCE = 1e-10       # normalized free residual, as galerkin.thermal
_MATCH = 1e-12                    # coordinate match of a sub-mesh, relative to the mesh extent
_NO_SLIP = 1e-12                  # interface speed, relative to the largest speed of the sub-mesh result
class TemperatureBoundsWarning(UserWarning):
    """The steady temperature leaves the range of its prescribed values with nothing to explain it."""


GRAD_K_TERM = True                # the grad k . grad T term of the SUPG residual (a test switches it off)


def map_flow_fields(mesh, result, fields, p, t, space, name="the prescribed_velocity result"):
    """Map P2-dof fields of a flow result on ``mesh`` or on a sub-mesh of it to per-triangle values (T, 6, ...)
    (zero outside it); fields[0] is the velocity, checked for no slip on the interface. Returns the mapped fields
    and the (T,) mask of the triangles inside the result's mesh. ``name`` names the result in the refusals."""
    sub = result.mesh
    extent = max(float(np.ptp(p, axis=0).max()), np.finfo(float).tiny)
    distance, parent = cKDTree(p).query(np.asarray(sub.nodes, dtype=float))
    if np.any(distance > _MATCH * extent):
        raise ValueError(f"{name}'s mesh is not a sub-mesh of this mesh: a node of it "
                         "matches no node "
                         f"(largest distance {float(distance.max()):.3e} m)")
    lookup = {tuple(sorted(tri)): k for k, tri in enumerate(t.tolist())}
    matched = np.full(len(t), False)
    for tri in parent[np.asarray(sub.triangles)].tolist():
        k = lookup.get(tuple(sorted(tri)))
        if k is None:
            raise ValueError(f"{name}'s mesh is not a sub-mesh of this mesh: a triangle of "
                             "it is not a "
                             "triangle of this mesh")
        matched[k] = True
    n_sub = len(sub.nodes)
    edge_dofs = np.array([space.edge_dof[tuple(sorted((int(parent[a]), int(parent[b]))))]
                          for a, b in np.asarray(result.edges, dtype=int).tolist()], dtype=int)
    mapped = []
    for field in fields:
        field = np.asarray(field, dtype=float)
        full = np.zeros((space.size,) + field.shape[1:])
        full[parent] = field[:n_sub]
        full[edge_dofs] = field[n_sub:n_sub + len(edge_dofs)]
        mapped.append(full)
    values = mapped[0]
    inside = np.zeros(space.size, dtype=bool)
    inside[space.cells[matched].ravel()] = True
    outside = np.zeros(space.size, dtype=bool)
    outside[space.cells[~matched].ravel()] = True
    shared = inside & outside
    speed = np.linalg.norm(values, axis=1)
    top = float(speed.max()) if len(speed) else 0.0
    if np.any(speed[shared] > _NO_SLIP * top):
        raise ValueError(f"the velocity is not zero on the interface between {name}'s mesh and the rest of "
                         f"this mesh (largest interface speed {float(speed[shared].max()):.3e} m/s): the "
                         "fluid–solid interface must be a no-slip wall")
    out = []
    for full in mapped:
        local = full[space.cells]
        local[~matched] = 0.0
        out.append(local)
    return out, matched


def solve(mesh, k, rho_c, u_local, order, stabilization, prescribed_temperature, heat_source_density,
           inward_heat_flux, convection, added_conductivity=None, wall_corners=False, inflow_needs_temperature=False,
           metric_tau=True):
    """The conjugate heat solve on checked inputs: k and rho_c (T,), u_local (T, 6, 2). added_conductivity
    (T, 6) is an optional conductivity field (W/(m K)) at every triangle's P2 points added to k (galerkin.turbulent_heat:
    c_p mu_t / Pr_t); the diffusion, the SUPG residual (with its grad k . grad T term) and the heat flux then use
    k + added. Without it the solve is the conjugate heat solve of solve_conjugate_heat. With wall_corners a dof that
    two tags give different temperatures takes the wall's value (prescribed_temperatures_with_walls, the walls being
    where the velocity is zero) and the solve returns (result, those dofs); with inflow_needs_temperature an exterior
    edge through which the velocity enters without a prescribed temperature at all its dofs is refused. With
    metric_tau the P2 SUPG parameter is the metric form [2 u.G u + 2 alpha^2 G:G]^(-1/2) (P1 keeps the 1D form: the
    metric form lowers P1's manufactured order to 1.7).
    Warns TemperatureBoundsWarning when, with no heat source, heat flux or convection, the temperature leaves the range of
    the prescribed values by more than 1 % of that range."""
    from .conjugate_heat import ConjugateHeatResult   # here, not at the top: conjugate_heat imports this module
    p, t, _area, _boundary, components, labels = triangle_geometry(mesh)
    space = _p2.space(mesh)
    grad, area, bary, weights, points = _p2.affine_geometry(mesh)
    w = area[:, None] * weights[None, :]                                           # (T, Q)
    q_source = _source(mesh, heat_source_density, points)                         # (T, Q)

    p2_values = _p2.basis(bary)                                                    # (Q, 6)
    p2_grads = _p2.basis_gradients(grad, bary)                                     # (T, Q, 6, 2)
    u_q = np.einsum("qi,tic->tqc", p2_values, u_local)                             # (T, Q, 2)
    div_u = np.einsum("tqid,tid->tq", p2_grads, u_local)                           # (T, Q)
    if order == 1:
        cells, n_dof, phi = t, len(p), bary                                        # phi (Q, 3)
        dphi = np.broadcast_to(grad[:, None], (len(t), len(bary), 3, 2))           # (T, Q, 3, 2)
        lap = np.zeros((len(t), 3))
    else:
        cells, n_dof, phi, dphi = space.cells, space.size, p2_values, p2_grads
        gg = np.einsum("tad,tbd->tab", grad, grad)                                 # grad lambda_a . grad lambda_b
        lap = np.concatenate([4 * np.einsum("taa->ta", gg),
                              np.stack([8 * gg[:, i, j] for i, j in _p2.LOCAL_EDGES], axis=1)], axis=1)
    nb = cells.shape[1]

    # Galerkin terms
    diffusion = np.einsum("t,tq,tqid,tqjd->tij", k, w, dphi, dphi)
    if added_conductivity is not None:
        k_added = np.einsum("qi,ti->tq", p2_values, added_conductivity)                # (T, Q)
        grad_k_added = np.einsum("tqid,ti->tqd", p2_grads, added_conductivity)         # (T, Q, 2)
        # the quadratic interpolant of values >= 0 undershoots where the field rises steeply (the edge of a
        # boundary layer's eddy viscosity): a negative total conductivity there made the solve unbounded. Below 0
        # the added field is cut, its value and its gradient together
        below = k_added < 0
        k_added = np.where(below, 0.0, k_added)
        grad_k_added = np.where(below[..., None], 0.0, grad_k_added)
        diffusion = diffusion + np.einsum("tq,tq,tqid,tqjd->tij", k_added, w, dphi, dphi)
        k_mean = k + np.einsum("tq,tq->t", k_added, w) / area                     # for tau, Peclet and the flux
    else:
        k_mean = k
    stream = np.einsum("tqc,tqjc->tqj", u_q, dphi)                                 # u . grad phi_j
    advection = np.einsum("t,tq,qi,tqj->tij", rho_c, w, phi, stream)
    load = np.einsum("tq,qi,tq->ti", w, phi, q_source)
    # SUPG
    centroid = _p2.basis(np.full((1, 3), 1.0 / 3.0))[0]
    u_c = np.einsum("i,tic->tc", centroid, u_local)
    speed = np.linalg.norm(u_c, axis=1)
    projected = np.abs(np.einsum("tc,tac->ta", u_c, grad)).sum(axis=1)
    h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
    peclet = np.where(k_mean > 0, rho_c * speed * h_stream / (2 * k_mean), 0.0)
    if stabilization == "supg":
        if metric_tau and order == 2:
            # tau = [2 u.G u + 2 alpha^2 G:G]^(-1/2), G = p^2 sum_a grad lambda_a grad lambda_a^T (as galerkin.rans):
            # its diffusive limit takes the cell's shortest length, where the streamwise length of the 1D formula
            # made tau far too large in flat wall cells (a heated channel's inlet corner rose 6.4 K above the walls)
            G = order ** 2 * np.einsum("tad,tae->tde", grad, grad)
            alpha = np.where(rho_c > 0, k_mean / np.where(rho_c > 0, rho_c, 1.0), 0.0)
            total = 2 * np.einsum("tc,tcd,td->t", u_c, G, u_c) + 2 * alpha ** 2 * np.einsum("tde,tde->t", G, G)
            tau = np.where((total > 0) & (rho_c > 0) & (speed > 0), 1.0 / np.sqrt(np.where(total > 0, total, 1.0)), 0.0)
        else:
            tau = _tau(speed, h_stream, rho_c, k_mean, order)
        operator = rho_c[:, None, None] * stream - (k[:, None] * lap)[:, None, :]  # (T, Q, nb)
        if added_conductivity is not None:
            # the strong form of -div((k + k_added) grad T): the added field's Laplacian part and grad k . grad T
            operator = operator - k_added[:, :, None] * lap[:, None, :]
            if GRAD_K_TERM:
                operator = operator - np.einsum("tqd,tqjd->tqj", grad_k_added, dphi)
        supg = np.einsum("t,tq,tqi,tqj->tij", tau, w, stream, operator)
        supg_load = np.einsum("t,tq,tqi,tq->ti", tau, w, stream, q_source)
    else:
        supg = np.zeros_like(advection)
        supg_load = np.zeros_like(load)

    def matrix(local):
        rows = np.repeat(cells, nb, axis=1).ravel()
        cols = np.tile(cells, (1, nb)).ravel()
        return sp.csr_matrix((local.ravel(), (rows, cols)), (n_dof, n_dof))

    def vector(local):
        return np.bincount(cells.ravel(), weights=local.ravel(), minlength=n_dof)

    K, C, S = matrix(diffusion), matrix(advection), matrix(supg)
    F, F_supg = vector(load), vector(supg_load)

    # exterior edges: (a, b, owning triangle), oriented counterclockwise
    exterior_local = _exterior_mask(t)
    tri_index, local_index = np.nonzero(exterior_local)
    ab = _local_edges(t)[tri_index, local_index]
    exterior_oriented = np.concatenate([ab, tri_index[:, None]], axis=1)
    exterior_key = {(min(a, b), max(a, b)): (a, b, k_) for a, b, k_ in exterior_oriented.tolist()}

    def tag_edges(tag, name):
        return _tag_edges(mesh, exterior_oriented, exterior_key, tag, name)

    s = _EDGE_POINTS
    if order == 1:
        edge_shape = np.stack([1 - s, s], axis=1)                                  # (5, 2)
    else:
        edge_shape = np.stack([(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)], axis=1)

    def edge_dofs(rows):
        if order == 1:
            return rows[:, :2]
        return np.concatenate([rows[:, :2], np.array([[space.edge_dof[(min(a, b), max(a, b))]]
                                                      for a, b in rows[:, :2].tolist()], dtype=int).reshape(-1, 1)],
                              axis=1)

    def lengths(rows):
        return np.linalg.norm(p[rows[:, 1]] - p[rows[:, 0]], axis=1)

    G = None
    if inward_heat_flux is not None:
        if not isinstance(inward_heat_flux, Mapping):
            raise ValueError("inward_heat_flux must map boundary edge tags to W/m^2")
        G = np.zeros(n_dof)
        for tag, value in inward_heat_flux.items():
            if is_live(value):
                raise TypeError("inward_heat_flux: galerkin.conjugate_heat takes NumPy values only")
            q_in = finite_scalar(value, f"inward_heat_flux[{tag!r}]")
            rows = tag_edges(tag, "inward_heat_flux")
            local = -q_in * lengths(rows)[:, None] * (_EDGE_WEIGHTS @ edge_shape)[None, :]
            G += np.bincount(edge_dofs(rows).ravel(), weights=local.ravel(), minlength=n_dof)
    H = sp.csr_matrix((n_dof, n_dof))
    B = None
    if convection is not None:
        if not isinstance(convection, Mapping):
            raise ValueError("convection must map boundary edge tags to (h, ambient_temperature) pairs")
        B = np.zeros(n_dof)
        mass = np.einsum("q,qi,qj->ij", _EDGE_WEIGHTS, edge_shape, edge_shape)
        for tag, pair in convection.items():
            if is_live(pair) or (isinstance(pair, (tuple, list)) and any(is_live(v) for v in pair)):
                raise TypeError("convection: galerkin.conjugate_heat takes NumPy values only")
            if not isinstance(pair, (tuple, list)) or len(pair) != 2:
                raise ValueError(f"convection[{tag!r}] must be an (h, ambient_temperature) pair")
            h = finite_scalar(pair[0], f"convection[{tag!r}] heat_transfer_coefficient")
            ambient = finite_scalar(pair[1], f"convection[{tag!r}] ambient_temperature")
            if h < 0:
                raise ValueError(f"convection[{tag!r}] heat_transfer_coefficient must be >= 0")
            rows = tag_edges(tag, "convection")
            dofs = edge_dofs(rows)
            length = lengths(rows)
            local = h * length[:, None, None] * mass[None]
            H = H + sp.csr_matrix((local.ravel(), (np.repeat(dofs, dofs.shape[1], axis=1).ravel(),
                                                   np.tile(dofs, (1, dofs.shape[1])).ravel())), (n_dof, n_dof))
            B += np.bincount(dofs.ravel(), weights=(h * ambient * length[:, None]
                                                    * (_EDGE_WEIGHTS @ edge_shape)[None, :]).ravel(), minlength=n_dof)

    wall_dofs = None
    if wall_corners:
        speed = np.zeros(n_dof)
        np.maximum.at(speed, cells.ravel(), np.linalg.norm(u_local[:, :nb], axis=2).ravel())
        wall_dofs = np.flatnonzero(speed <= _NO_SLIP * float(speed.max(initial=0.0)))      # 1e-12 of the largest
    fixed_values, corner_dofs = _prescribed(mesh, prescribed_temperature, order, space, n_dof,
                                            exterior_oriented[:, :2], tag_edges, wall_dofs)
    if inflow_needs_temperature:
        _refuse_open_inflow(mesh, p, t, u_local, order, cells, tri_index, local_index, fixed_values)
    held_tags = tuple(key for key in prescribed_temperature if isinstance(key, str))
    for name, loads in (("inward_heat_flux", inward_heat_flux), ("convection", convection)):
        edges = lambda tag: tag_edges(tag, name)[:, :2]
        refuse_shared_edges(edges, name, tuple(loads or ()))
        refuse_dropped(edges, name, tuple(loads or ()), "prescribed_temperature", held_tags)
    # every connected part needs a prescribed temperature or a positive convection coefficient
    dof_labels = labels if order == 1 else _p2.labels(space, labels)
    supported = np.zeros(components, dtype=bool)
    for dof in fixed_values:
        supported[dof_labels[dof]] = True
    robin_rows = np.flatnonzero(np.asarray(abs(H).sum(axis=1)).ravel() > 0)
    supported[np.unique(dof_labels[robin_rows])] = True
    if not supported.all():
        raise ValueError("each connected component requires prescribed_temperature or a positive convection "
                         "heat_transfer_coefficient")

    A = (K + C + S + H).tocsr()
    # Solve for the increment over one anchor temperature (the mean prescribed value, else the mean ambient), as
    # galerkin.thermal does: K, C and S annihilate constants, so the rows then carry increments, not absolute
    # temperatures, and their rounding is relative to the temperature rise.
    ambients = [float(pair[1]) for pair in (convection or {}).values()]
    anchor = (float(np.mean(list(fixed_values.values()))) if fixed_values
              else float(np.mean(ambients)) if ambients else 0.0)
    held = H @ np.full(n_dof, anchor)
    rhs = F + F_supg + (0.0 if B is None else B - held) - (0.0 if G is None else G)
    if not (np.all(np.isfinite(A.data)) and np.all(np.isfinite(rhs))):
        raise ValueError("assembled conjugate heat system exceeds floating-point range")
    fixed = np.array(sorted(fixed_values), dtype=int)
    free = np.setdiff1d(np.arange(n_dof), fixed)
    increment = np.zeros(n_dof)
    increment[fixed] = [fixed_values[d] - anchor for d in fixed.tolist()]
    if len(free):
        A_ff = A[free][:, free].tocsc()
        try:
            increment[free] = splu(A_ff).solve(rhs[free] - A[free][:, fixed] @ increment[fixed])
        except RuntimeError as exc:
            raise ValueError("singular conjugate heat system") from exc
    residual = A @ increment - rhs
    scale = max(float(np.max(abs(A) @ np.abs(increment) + np.abs(rhs))), np.finfo(float).tiny)
    if not np.all(np.isfinite(increment)) or (
            len(free) and float(np.max(np.abs(residual[free]))) > _RESIDUAL_TOLERANCE * scale):
        raise ValueError("conjugate heat solve failed the normalized free residual tolerance")
    temperature = increment + anchor
    reaction = np.zeros(n_dof)
    reaction[fixed] = residual[fixed]
    advective = (C + S) @ increment - F_supg
    convective = None if B is None else H @ increment - (B - held)

    # enthalpy flow and the terms of int rho_c u . grad T = exterior + divergence + interior jump
    T_local = temperature[cells]                                                   # (T, nb)
    divergence = -float(np.einsum("t,tq,tq,qi,ti->", rho_c, w, div_u, phi, T_local))
    all_local = _local_edges(t)
    edge_flow = np.zeros((len(t), 3))
    vertex_bary = np.eye(3)
    for e, (i, j) in enumerate(_p2.LOCAL_EDGES):
        b = (1 - s)[:, None] * vertex_bary[i] + s[:, None] * vertex_bary[j]        # (5, 3)
        tangent = p[all_local[:, e, 1]] - p[all_local[:, e, 0]]                    # (T, 2), length included
        normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1)                 # outward for ccw, |n| = length
        u_e = np.einsum("qi,tic->tqc", _p2.basis(b), u_local)
        T_e = np.einsum("qi,ti->tq", b if order == 1 else _p2.basis(b), T_local)
        edge_flow[:, e] = rho_c * np.einsum("q,tqc,tc,tq->t", _EDGE_WEIGHTS, u_e, normal, T_e)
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

    if order == 1:
        gradient = np.einsum("tad,ta->td", grad, T_local)
    else:
        gradient = np.einsum("tad,ta->td", _p2.basis_gradients(grad, np.full((1, 3), 1 / 3))[:, 0], T_local)
    heat_flux = -k_mean[:, None] * gradient

    def ro(a):
        return None if a is None else readonly_copy(a)

    if heat_source_density is None and not inward_heat_flux and not convection and fixed_values:
        held_values = np.array(list(fixed_values.values()), dtype=float)
        low, high = float(held_values.min()), float(held_values.max())
        spread = high - low
        if spread > 0:
            excess = max(low - float(np.min(temperature)), float(np.max(temperature)) - high)
            if excess > 0.01 * spread:
                where = int(np.argmax(np.maximum(low - temperature, temperature - high)))
                coords = np.asarray(mesh.nodes, dtype=float) if order == 1 else np.concatenate(
                    [p, 0.5 * (p[space.edges[:, 0]] + p[space.edges[:, 1]])])
                warnings.warn(f"the temperature leaves the range {low:g} to {high:g} K of the prescribed values by "
                              f"{excess:.3g} K ({100 * excess / spread:.2g} % of that range) at {coords[where].tolist()} "
                              "with no heat source, heat flux or convection to explain it: the discretization "
                              "overshoots; refine or grade the mesh there", TemperatureBoundsWarning, stacklevel=3)
    result = ConjugateHeatResult(
        temperature=ro(temperature), edges=ro(space.edges) if order == 2 else None, element_order=order,
        stabilization=stabilization, heat_flux=ro(heat_flux), generated_heat_rate_per_depth=ro(F),
        residual_heat_rate_per_depth=ro(residual), reaction_heat_rate_per_depth=ro(reaction),
        outward_prescribed_heat_rate_per_depth=ro(G), ambient_convective_heat_rate_per_depth=ro(B),
        outward_convective_heat_rate_per_depth=ro(convective), advective_heat_rate_per_depth=ro(advective),
        outward_enthalpy_flow_per_depth=MappingProxyType(by_tag), exterior_enthalpy_outflow_per_depth=exterior_total,
        velocity_divergence_heat_rate_per_depth=divergence, interior_jump_heat_rate_per_depth=jump,
        peclet_number=ro(peclet))
    return (result, corner_dofs) if wall_corners else result


def _refuse_open_inflow(mesh, p, t, u_local, order, cells, tri_index, local_index, fixed_values):
    """Exterior edges through which the velocity enters (int u . n ds below -1e-9 of the exterior's int |u . n| ds,
    5-point Gauss) without a prescribed temperature at all their dofs leave the inflowing temperature undetermined
    (a reversed flow gave 2.7e12 K, an outlet cutting a recirculation 625 K with P1 for 305 K). A tag whose edges all
    let the flow in (an inlet without a temperature) is refused; a tag through which part of the flow enters warns
    with InflowWithoutInletValueWarning (the rule of galerkin.species_transport), naming the tag and its share of the
    inflow."""
    from .species_transport import InflowWithoutInletValueWarning
    s = _EDGE_POINTS
    vertex_bary = np.eye(3)
    flux = np.zeros(len(tri_index))
    for n_, (k_, e) in enumerate(zip(tri_index.tolist(), local_index.tolist())):
        i, j = _p2.LOCAL_EDGES[e]
        b = (1 - s)[:, None] * vertex_bary[i] + s[:, None] * vertex_bary[j]
        a_, b_ = t[k_, i], t[k_, j]
        tangent = p[b_] - p[a_]
        normal = np.array([tangent[1], -tangent[0]])                                # outward, |n| = length
        flux[n_] = float(_EDGE_WEIGHTS @ (np.einsum("qi,ic->qc", _p2.basis(b), u_local[k_]) @ normal))
    scale = float(np.sum(np.abs(flux)))
    if scale == 0.0:
        return
    held = set(fixed_values)
    edge_tags = {}
    for tag, edges in mesh.boundary_edges.items():
        for a, b in np.asarray(edges, dtype=int).reshape(-1, 2).tolist():
            edge_tags.setdefault((min(a, b), max(a, b)), []).append(tag)
    total_in = float(-np.sum(flux[flux < -1e-9 * scale]))
    per_tag = {}                                    # tag: [inflow without a temperature, outflow, edges in, edges]
    for n_, (k_, e) in enumerate(zip(tri_index.tolist(), local_index.tolist())):
        i, j = _p2.LOCAL_EDGES[e]
        a_, b_ = int(t[k_, i]), int(t[k_, j])
        dofs = [a_, b_] + ([int(cells[k_, 3 + e])] if order == 2 else [])
        entering = flux[n_] < -1e-9 * scale
        for tag in edge_tags.get((min(a_, b_), max(a_, b_)), ["(untagged)"]):
            rec = per_tag.setdefault(tag, [0.0, 0.0, 0, 0])
            rec[3] += 1
            if entering and not set(dofs) <= held:
                rec[0] -= flux[n_]
                rec[2] += 1
            elif flux[n_] > 1e-9 * scale:
                rec[1] += flux[n_]
    open_tags = {tag: rec for tag, rec in per_tag.items() if rec[0] > 0}
    if not open_tags:
        return
    whole = sorted(tag for tag, rec in open_tags.items() if rec[1] == 0.0 and tag != "(untagged)")
    if whole:
        raise ValueError(f"the flow enters through {', '.join(map(repr, whole))} without a prescribed temperature: "
                         "the temperature of the inflow is undetermined; prescribe it on that inlet")
    warnings.warn("the velocity enters through "
                  + "; ".join(f"{tag!r} ({100 * rec[0] / total_in:.3g} % of the inflow, on {rec[2]} of its {rec[3]} "
                              "edges, without a prescribed temperature)" for tag, rec in sorted(open_tags.items()))
                  + ": an inflow boundary needs its inlet value in the advective form, and the temperature entering "
                    "there is undetermined; prescribe it, or move the outlet past any recirculation",
                  InflowWithoutInletValueWarning, stacklevel=4)
