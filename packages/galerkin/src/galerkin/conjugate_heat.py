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
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _conjugate_heat_solve as _chs
from . import _conjugate_resolution as _resolution
from . import _electrostatics_p2 as _p2
from .core.backend import is_live
from .core.checks import readonly_copy
from .core.triangles import triangle_geometry
from .mesh import Mesh, refuse_untagged
from .mhd import MhdFlowResult
from .navier_stokes import NavierStokesResult
from .stokes import StokesResult
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._conjugate_heat_common import (exterior_mask as _exterior_mask, local_edges as _local_edges,
                                     per_triangle as _per_triangle)

__all__ = ["ConjugateHeatResolutionWarning", "ConjugateHeatResult", "region_submesh", "solve_conjugate_heat"]

_RESIDUAL_TOLERANCE = 1e-10       # normalized free residual, as galerkin.thermal
_MATCH = 1e-12                    # coordinate match of a sub-mesh, relative to the mesh extent
_NO_SLIP = 1e-12                  # interface speed, relative to the largest speed of the sub-mesh result


class ConjugateHeatResolutionWarning(_resolution.ResolutionWarning):
    """The mesh does not resolve the temperature: linear elements above cell Peclet number 1 across a change of
    temperature (``coarse``), or a temperature outside the range its data allow (``outside``). The result is unchanged."""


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
    refuse_untagged(mesh.regions)                          # they would be left out and the rim of the hole taken for the interface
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
    if isinstance(velocity, (StokesResult, NavierStokesResult, MhdFlowResult)):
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
    raise ValueError(f"prescribed_velocity must be a StokesResult, a NavierStokesResult or an MhdFlowResult, a "
                     f"({space.size}, 2) array at the P2 dofs of the mesh (the nodes, then the edge midpoints), a "
                     "callable (x, y) -> (..., 2) or a constant 2-vector")


def _from_flow_result(mesh, result, p, t, space):
    """Map a planar flow result on ``mesh`` or on a sub-mesh of it to (T, 6, 2); zero outside it."""
    return _chs.map_flow_fields(mesh, result, (result.velocity,), p, t, space)[0][0]


def solve_conjugate_heat(mesh, *, thermal_conductivity, volumetric_heat_capacity, prescribed_velocity,
                         prescribed_temperature,
                         heat_source_density=None, inward_heat_flux=None, convection=None, element_order=1,
                         stabilization="supg"):
    """Solve rho_c u . grad T - div(k grad T) = Q on every region of ``mesh``; returns a ConjugateHeatResult.

    thermal_conductivity: k > 0 W/(m K), a scalar or {region name: k}.
    volumetric_heat_capacity: rho_c >= 0 J/(m^3 K), a scalar or {region name: rho_c} (0 in a solid is fine:
        the velocity is zero there anyway).
    prescribed_velocity (m/s): the given flow field everywhere (not boundary values, as it is in galerkin.stokes):
        a galerkin.stokes StokesResult, galerkin.navier_stokes NavierStokesResult or galerkin.mhd MhdFlowResult,
        planar, solved
        on ``mesh`` or on a sub-mesh of it (for example ``region_submesh(mesh, ["fluid"])``; nodes matched by
        coordinates to 1e-12 of the mesh extent; the velocity is zero on the triangles outside it, and a
        nonzero velocity at a dof shared with them is refused: the interface must be a no-slip wall); a
        (N + E, 2) array at the P2 dofs of ``mesh`` (the nodes, then the edge midpoints in the order of
        result.edges with element_order=2); a callable (x, y) -> (..., 2) evaluated at every triangle's six
        P2 points; or a constant 2-vector. Inside every triangle the velocity is the P2 field of those values.
    prescribed_temperature: {boundary tag: K} (every temperature dof on the tag's exterior edges) and
        {dof index: K} (a node, or with element_order=2 a midpoint N + e). With element_order=2, naming both
        ends of an exterior edge by index and not its midpoint is refused.
    heat_source_density: Q W/m^3, a scalar, {region name: Q}, a callback (Q, 2) positions -> (Q,), or a (triangles,
        quadrature points) array such as MhdFlowResult.heat_source_density() gives; None is 0.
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
    if not isinstance(prescribed_velocity, (StokesResult, NavierStokesResult, MhdFlowResult)):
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
    u_local = _velocity(mesh, prescribed_velocity, p, t, space)                               # (T, 6, 2)
    return _chs.solve(mesh, k, rho_c, u_local, order, stabilization, prescribed_temperature, heat_source_density,
                      inward_heat_flux, convection)
