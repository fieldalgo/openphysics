# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady conjugate heat transfer: advection–diffusion of heat through solid and fluid regions together.

Solves, per metre of depth, on one conforming triangle mesh in metres,

    rho_c u . grad T - div(k grad T) = Q,

for the temperature T (K), with the thermal conductivity k (W/(m K)) and the volumetric heat capacity rho_c
(J/(m^3 K), 0 allowed, e.g. in solids) constant or per region, a given velocity u (m/s; one-way coupling: the
flow is not changed by the temperature) and the heat source density Q (W/m^3). T is one continuous field over
every region, so the fluid–solid interface needs no data: temperature and normal heat flux are continuous
there. The temperature is continuous Lagrange P1 (``element_order=1``) or P2 (``element_order=2``). The
velocity is held as a P2 field on every triangle; it can come from galerkin.navier_stokes or galerkin.stokes
solved on the fluid part (``region_submesh``). The default ``stabilization="supg"`` adds the streamline
upwind Petrov–Galerkin term; ``"none"`` is the plain Galerkin form. NumPy only. See
docs/packages/galerkin/conjugate_heat.md.
"""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from . import _conjugate_resolution as _resolution
from . import _electrostatics_p2 as _p2
from .core.backend import is_live
from .core.checks import finite_scalar, readonly_copy
from .core.materials import region_property
from .core.triangles import triangle_geometry
from .mesh import Mesh
from .navier_stokes import NavierStokesResult
from .stokes import StokesResult
from ._public import ResultSurface, refuse_tagged_text, refuse_text

__all__ = ["ConjugateHeatResolutionWarning", "ConjugateHeatResult", "region_submesh", "solve_conjugate_heat"]

_EDGE_POINTS, _EDGE_WEIGHTS = np.polynomial.legendre.leggauss(5)
_EDGE_POINTS, _EDGE_WEIGHTS = (_EDGE_POINTS + 1) / 2, _EDGE_WEIGHTS / 2
_RESIDUAL_TOLERANCE = 1e-10       # normalized free residual, as galerkin.thermal
_MATCH = 1e-12                    # coordinate match of a sub-mesh, relative to the mesh extent
_NO_SLIP = 1e-12                  # interface speed, relative to the largest speed of the sub-mesh result
_SERIES = 1e-3                    # below this cell Peclet number, coth(Pe) - 1/Pe by its series


class ConjugateHeatResolutionWarning(UserWarning):
    """The mesh does not resolve the temperature: linear elements above cell Peclet number 1 across a change of
    temperature, or a temperature outside the range its data allow. The result is unchanged."""


@dataclass(frozen=True)
class ConjugateHeatResult(ResultSurface):
    """A steady conjugate heat solution, per metre of depth. Arrays are read-only.

    temperature (n,) K at the temperature dofs: the N mesh nodes (element_order 1), or the nodes then the
    midpoints of ``edges`` (element_order 2; ``edges`` (E, 2) node pairs (low, high), as
    NavierStokesResult.edges for the same mesh; None for element_order 1); heat_flux (M, 2) W/m^2, the
    conductive flux -k grad T at each triangle's centroid. Heat rates per dof, W/m, named as
    galerkin.thermal's: generated (the source load int Q phi), residual (the full system residual: the
    heat each dof would need to inject), reaction (the residual at prescribed dofs, zero elsewhere: the heat
    the prescribed temperature injects), outward_prescribed (G = -int q_in phi; None without
    inward_heat_flux), ambient_convective (B = int h T_amb phi) and outward_convective (C = H T - B; both
    None without convection), and advective (the rows of the advection and SUPG terms: they sum to
    int rho_c u . grad T). So sum(generated) + sum(reaction) - sum(G) - sum(C) = sum(advective).
    outward_enthalpy_flow_per_depth {tag: int rho_c T u . n} (W/m) over the exterior edges of each tag of
    mesh.boundary_edges; exterior_enthalpy_outflow_per_depth the same over the whole exterior;
    velocity_divergence_heat_rate_per_depth = -int rho_c T div u; interior_jump_heat_rate_per_depth, the
    interior edges' int [rho_c u . n] T (nonzero only where rho_c or the velocity jumps across an edge):
    sum(advective) = exterior + divergence + interior jump. peclet_number (M,) the cell Peclet number
    rho_c |u_K| h_K / (2 k) at each centroid (h_K the streamline length).
    """
    temperature: np.ndarray
    edges: np.ndarray | None
    element_order: int
    stabilization: str
    heat_flux: np.ndarray
    generated_heat_rate_per_depth: np.ndarray
    residual_heat_rate_per_depth: np.ndarray
    reaction_heat_rate_per_depth: np.ndarray
    outward_prescribed_heat_rate_per_depth: np.ndarray | None
    ambient_convective_heat_rate_per_depth: np.ndarray | None
    outward_convective_heat_rate_per_depth: np.ndarray | None
    advective_heat_rate_per_depth: np.ndarray
    outward_enthalpy_flow_per_depth: dict
    exterior_enthalpy_outflow_per_depth: float
    velocity_divergence_heat_rate_per_depth: float
    interior_jump_heat_rate_per_depth: float
    peclet_number: np.ndarray

    coordinate_system = "cartesian"
    BASIS = "planar"
    UNITS = MappingProxyType({
        "temperature": "K", "heat_flux": "W/m^2",
        **{name: "W/m" for name in (
            "generated_heat_rate_per_depth", "residual_heat_rate_per_depth", "reaction_heat_rate_per_depth",
            "outward_prescribed_heat_rate_per_depth", "ambient_convective_heat_rate_per_depth",
            "outward_convective_heat_rate_per_depth", "advective_heat_rate_per_depth",
            "outward_enthalpy_flow_per_depth", "exterior_enthalpy_outflow_per_depth",
            "velocity_divergence_heat_rate_per_depth", "interior_jump_heat_rate_per_depth")},
        "peclet_number": "1"})


# -- sub-mesh --------------------------------------------------------------------------------

def _local_edges(triangles):
    """(T, 3, 2) local edges (v0 v1), (v1 v2), (v2 v0), oriented as the triangle."""
    return np.stack([triangles[:, list(pair)] for pair in _p2.LOCAL_EDGES], axis=1)


def _exterior_mask(triangles):
    """(T, 3) True where a triangle's local edge is on the exterior (belongs to no other triangle)."""
    key = np.sort(_local_edges(triangles), axis=2).reshape(-1, 2)
    _uniq, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    return (counts[inverse.ravel()] == 1).reshape(-1, 3)


def region_submesh(mesh, kept_regions, interface_tag="interface"):
    """The mesh of the triangles in the regions named by ``kept_regions`` (for example the fluid, to solve the flow on).

    Nodes are renumbered in their original order. Every ``mesh.boundary_edges`` tag keeps the edges that are
    still on the exterior of the sub-mesh; the edges on its exterior that are interior to ``mesh`` (the
    interface with the other regions) are tagged ``interface_tag``. ``boundary`` holds, for every edge tag, its
    nodes. The regions keep their names. A tag left with no edge is dropped.
    """
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("region_submesh needs a mesh with named regions")
    names = [kept_regions] if isinstance(kept_regions, str) else list(kept_regions)
    unknown = [n for n in names if n not in mesh.region_names]
    if not names or unknown:
        raise ValueError(f"kept_regions must name regions of the mesh {mesh.region_names}; unknown {unknown}")
    if not isinstance(interface_tag, str) or interface_tag in mesh.boundary_edges:
        raise ValueError("interface_tag must be a str that is not already a boundary_edges tag")
    chosen = np.isin(mesh.regions, [mesh.region_names.index(n) for n in names])
    if not chosen.any():
        raise ValueError(f"the regions {names} hold no triangle")
    tri = mesh.triangles[chosen]
    used = np.unique(tri)
    renumber = np.full(len(mesh.nodes), -1)
    renumber[used] = np.arange(len(used))
    parent_exterior = _exterior_mask(mesh.triangles)[chosen]
    sub_exterior = _exterior_mask(tri)
    sub_edges = _local_edges(tri)
    outer = {tuple(sorted(e)) for e in sub_edges[sub_exterior & parent_exterior].tolist()}
    boundary_edges = {}
    for tag, edges in mesh.boundary_edges.items():
        kept = np.array([e for e in np.asarray(edges, dtype=int).reshape(-1, 2).tolist()
                         if tuple(sorted(e)) in outer], dtype=int).reshape(-1, 2)
        if len(kept):
            boundary_edges[tag] = renumber[kept]
    interface = sub_edges[sub_exterior & ~parent_exterior]
    if len(interface):
        boundary_edges[interface_tag] = renumber[interface]
    boundary = {tag: np.unique(edges) for tag, edges in boundary_edges.items()}
    region_ids = sorted(set(mesh.regions[chosen].tolist()))
    region_index = {old: new for new, old in enumerate(region_ids)}
    regions = np.array([region_index[r] for r in mesh.regions[chosen].tolist()], dtype=int)
    return Mesh(mesh.nodes[used].copy(), renumber[tri], boundary, boundary_edges, regions,
                [mesh.region_names[r] for r in region_ids])


# -- inputs ----------------------------------------------------------------------------------

def _per_triangle(mesh, value, label, positive):
    if is_live(value) or (isinstance(value, Mapping) and any(is_live(v) for v in value.values())):
        raise TypeError(f"{label}: galerkin.conjugate_heat takes NumPy values only")
    out = region_property(mesh, value, label, positive=positive)
    out = np.broadcast_to(np.asarray(out, dtype=float), (len(mesh.triangles),)).copy()
    if np.any(out < 0):
        raise ValueError(f"{label} must be >= 0")
    return out


def _source(mesh, value, points):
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
    return np.broadcast_to(_signed_per_triangle(mesh, value, "heat_source_density")[:, None], shape).copy()


def _signed_per_triangle(mesh, value, label):
    if is_live(value) or (isinstance(value, Mapping) and any(is_live(v) for v in value.values())):
        raise TypeError(f"{label}: galerkin.conjugate_heat takes NumPy values only")
    out = region_property(mesh, value, label)
    return np.broadcast_to(np.asarray(out, dtype=float), (len(mesh.triangles),)).copy()


def _local_points(p, t):
    """(T, 6, 2) the P2 points of every triangle: the vertices, then the local edge midpoints."""
    vertices = p[t]
    mids = np.stack([(vertices[:, i] + vertices[:, j]) / 2 for i, j in _p2.LOCAL_EDGES], axis=1)
    return np.concatenate([vertices, mids], axis=1)


def _check_velocity_array(array, shape, name):
    if is_live(array):
        raise TypeError(f"{name}: galerkin.conjugate_heat takes NumPy values only")
    array = np.asarray(array)
    if array.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be real")
    array = np.broadcast_to(array.astype(float), shape)
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must be finite")
    return array


def _velocity(mesh, velocity, p, t, space):
    """The velocity as (T, 6, 2) values at every triangle's P2 points."""
    if isinstance(velocity, (StokesResult, NavierStokesResult)):
        return _from_flow_result(mesh, velocity, p, t, space)
    if callable(velocity):
        points = _local_points(p, t)
        raw = velocity(readonly_copy(points[..., 0]), readonly_copy(points[..., 1]))
        return _check_velocity_array(raw, points.shape, "prescribed_velocity").copy()
    array = np.asarray(velocity) if not is_live(velocity) else velocity
    if getattr(array, "shape", None) == (space.size, 2):
        return _check_velocity_array(array, (space.size, 2), "prescribed_velocity")[space.cells].copy()
    if getattr(array, "shape", None) == (2,):
        return np.broadcast_to(_check_velocity_array(array, (2,), "prescribed_velocity"), (len(t), 6, 2)).copy()
    raise ValueError(f"prescribed_velocity must be a galerkin.stokes or galerkin.navier_stokes result, a "
                     f"({space.size}, 2) "
                     "array at the P2 dofs of the mesh (the nodes, then the edge midpoints), a callable "
                     "(x, y) -> (..., 2) or a constant 2-vector")


def _from_flow_result(mesh, result, p, t, space):
    """Map a planar flow result on ``mesh`` or on a sub-mesh of it to (T, 6, 2); zero outside it."""
    if getattr(result, "coordinate_system", "cartesian") != "cartesian":
        raise ValueError("prescribed_velocity must be a planar (cartesian) flow result")
    sub = result.mesh
    extent = max(float(np.ptp(p, axis=0).max()), np.finfo(float).tiny)
    distance, parent = cKDTree(p).query(np.asarray(sub.nodes, dtype=float))
    if np.any(distance > _MATCH * extent):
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
    if np.any(speed[shared] > _NO_SLIP * top):
        raise ValueError("the velocity is not zero on the interface between the flow result's mesh and the rest of "
                         f"this mesh (largest interface speed {float(speed[shared].max()):.3e} m/s): the "
                         "fluid–solid interface must be a no-slip wall")
    local = values[space.cells]
    local[~matched] = 0.0
    return local


# -- boundary data ---------------------------------------------------------------------------

def _tag_edges(mesh, exterior_oriented, exterior_key, tag, name):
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


def _prescribed(mesh, prescribed, order, space, n_dof, exterior_edges, tag_edges):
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


# -- the solve -------------------------------------------------------------------------------

def _tau(speed, h, rho_c, k, order):
    """The SUPG parameter per triangle."""
    tau = np.zeros_like(speed)
    on = (speed > 0) & (rho_c > 0) & (h > 0)
    pe = rho_c[on] * speed[on] * h[on] / (2 * order * k[on])
    xi = np.where(pe < _SERIES, pe / 3 - pe**3 / 45, 1 / np.tanh(np.maximum(pe, _SERIES)) - 1 / np.maximum(pe, _SERIES))
    tau[on] = h[on] / (2 * order * speed[on]) * xi
    return tau


def solve_conjugate_heat(mesh, *, thermal_conductivity, volumetric_heat_capacity, prescribed_velocity,
                         prescribed_temperature,
                         heat_source_density=None, inward_heat_flux=None, convection=None, element_order=1,
                         stabilization="supg"):
    """Solve rho_c u . grad T - div(k grad T) = Q on every region of ``mesh``; returns a ConjugateHeatResult.

    thermal_conductivity: k > 0 W/(m K), a scalar or {region name: k}.
    volumetric_heat_capacity: rho_c >= 0 J/(m^3 K), a scalar or {region name: rho_c} (0 in a solid is fine:
        the velocity is zero there anyway).
    prescribed_velocity (m/s): the given flow field everywhere (not boundary values, as it is in galerkin.stokes):
        a galerkin.stokes StokesResult or galerkin.navier_stokes NavierStokesResult, planar, solved
        on ``mesh`` or on a sub-mesh of it (for example ``region_submesh(mesh, ["fluid"])``; nodes matched by
        coordinates to 1e-12 of the mesh extent; the velocity is zero on the triangles outside it, and a
        nonzero velocity at a dof shared with them is refused: the interface must be a no-slip wall); a
        (N + E, 2) array at the P2 dofs of ``mesh`` (the nodes, then the edge midpoints in the order of
        result.edges with element_order=2); a callable (x, y) -> (..., 2) evaluated at every triangle's six
        P2 points; or a constant 2-vector. Inside every triangle the velocity is the P2 field of those values.
    prescribed_temperature: {boundary tag: K} (every temperature dof on the tag's exterior edges) and
        {dof index: K} (a node, or with element_order=2 a midpoint N + e). With element_order=2, naming both
        ends of an exterior edge by index and not its midpoint is refused.
    heat_source_density: Q W/m^3, a scalar, {region name: Q} or a callback (Q, 2) positions -> (Q,); None is 0.
    inward_heat_flux: {tag: q W/m^2 entering the body}; convection: {tag: (h W/(m^2 K) >= 0, ambient K)};
        scalars. Untagged exterior edges have zero conductive flux (an insulated wall; at an outlet the usual
        outflow condition).
    element_order: 1 (P1 temperature) or 2 (P2).
    stabilization: "supg" (the default; zero where u = 0 or rho_c = 0) or "none".

    Every connected part of the mesh needs a prescribed temperature or a positive convection coefficient.
    Raises ValueError for invalid input, a singular system, or a normalized free residual above 1e-10. Issues one
    ConjugateHeatResolutionWarning when the mesh does not resolve the temperature (see the Limits of the page).
    """
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("heat_source_density", heat_source_density)):
        refuse_text(name, value)
    if not isinstance(prescribed_velocity, (StokesResult, NavierStokesResult)):
        refuse_text("prescribed_velocity", prescribed_velocity)
    for name, value in (("prescribed_temperature", prescribed_temperature), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_tagged_text(name, value)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    if isinstance(element_order, (bool, np.bool_)) or element_order not in (1, 2):
        raise ValueError("element_order must be 1 or 2")
    order = int(element_order)
    if not isinstance(stabilization, str) or stabilization not in ("supg", "none"):
        raise ValueError('stabilization must be "supg" or "none"')
    p, t, _area, _boundary, components, labels = triangle_geometry(mesh)
    space = _p2.space(mesh)
    k = _per_triangle(mesh, thermal_conductivity, "thermal_conductivity", positive=True)
    rho_c = _per_triangle(mesh, volumetric_heat_capacity, "volumetric_heat_capacity", positive=False)
    grad, area, bary, weights, points = _p2.affine_geometry(mesh)
    w = area[:, None] * weights[None, :]                                           # (T, Q)
    q_source = _source(mesh, heat_source_density, points)                         # (T, Q)
    source_range = [float(q_source.min()), float(q_source.max())]
    u_local = _velocity(mesh, prescribed_velocity, p, t, space)                               # (T, 6, 2)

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
    stream = np.einsum("tqc,tqjc->tqj", u_q, dphi)                                 # u . grad phi_j
    advection = np.einsum("t,tq,qi,tqj->tij", rho_c, w, phi, stream)
    load = np.einsum("tq,qi,tq->ti", w, phi, q_source)
    # SUPG
    centroid = _p2.basis(np.full((1, 3), 1.0 / 3.0))[0]
    u_c = np.einsum("i,tic->tc", centroid, u_local)
    speed = np.linalg.norm(u_c, axis=1)
    projected = np.abs(np.einsum("tc,tac->ta", u_c, grad)).sum(axis=1)
    h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
    peclet = np.where(k > 0, rho_c * speed * h_stream / (2 * k), 0.0)
    if stabilization == "supg":
        tau = _tau(speed, h_stream, rho_c, k, order)
        operator = rho_c[:, None, None] * stream - (k[:, None] * lap)[:, None, :]  # (T, Q, nb)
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

    fixed_values = _prescribed(mesh, prescribed_temperature, order, space, n_dof, exterior_oriented[:, :2], tag_edges)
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
    sources = source_range + [float(q) for q in (inward_heat_flux or {}).values()]
    found = _resolution.finding(
        cells, temperature, order, peclet, h_stream,
        list(fixed_values.values()) + [float(pair[1]) for pair in (convection or {}).values() if pair[0] > 0],
        (min(sources), max(sources)))
    if found:
        warnings.warn(found, ConjugateHeatResolutionWarning, stacklevel=2)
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
    heat_flux = -k[:, None] * gradient

    def ro(a):
        return None if a is None else readonly_copy(a)

    return ConjugateHeatResult(
        temperature=ro(temperature), edges=ro(space.edges) if order == 2 else None, element_order=order,
        stabilization=stabilization, heat_flux=ro(heat_flux), generated_heat_rate_per_depth=ro(F),
        residual_heat_rate_per_depth=ro(residual), reaction_heat_rate_per_depth=ro(reaction),
        outward_prescribed_heat_rate_per_depth=ro(G), ambient_convective_heat_rate_per_depth=ro(B),
        outward_convective_heat_rate_per_depth=ro(convective), advective_heat_rate_per_depth=ro(advective),
        outward_enthalpy_flow_per_depth=MappingProxyType(by_tag), exterior_enthalpy_outflow_per_depth=exterior_total,
        velocity_divergence_heat_rate_per_depth=divergence, interior_jump_heat_rate_per_depth=jump,
        peclet_number=ro(peclet))
