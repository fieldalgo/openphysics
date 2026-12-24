# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady Stokes flow on Taylor–Hood (P2 velocity, P1 pressure) triangles.

Solves, per metre of depth,

    -div(2 mu eps(u)) + grad p = f,     div u = 0,     eps(u) = (grad u + grad u^T)/2,

on a conforming triangle mesh in metres, for the velocity u (m/s) and the pressure p (Pa). The
symmetric-gradient form makes the natural boundary condition the physical traction
``sigma n = (-p I + 2 mu eps(u)) n``: a stress-free boundary is zero traction and a pressure
outlet is ``-p_out n``. Velocity is prescribed on Dirichlet tags; when no traction boundary is
the velocity is prescribed on the whole boundary the pressure is fixed by a zero mean (one
Lagrange multiplier); any natural (traction or stress-free) boundary fixes it otherwise. mu is a positive real
constant or a region table. See docs/packages/galerkin/stokes.md.

Taylor–Hood P2–P1 is the only element: an equal-order P1–P1 pair fails the discrete inf-sup
condition and is refused, and so is a triangle whose three vertices all carry prescribed
velocity (a local loss of inf-sup stability that leaves a spurious pressure mode). The P2 space,
its basis and the exact 6x6 product quadrature are those of galerkin's quadratic electrostatics.
NumPy only; the saddle-point system is solved by sparse LU.
"""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from .core.checks import readonly_copy
from .mesh import Mesh
from ._public import ResultSurface
from . import _flow_coordinates
from ._stokes_common import Stokes as _Stokes
from ._stokes_common import boundary_summaries as _boundary_summaries
from ._stokes_common import refuse as _refuse

__all__ = ["AxisymmetricStokesResult", "StokesResult", "solve_stokes"]


@dataclass(frozen=True)
class StokesResult(ResultSurface):
    """A planar Stokes solution per metre of depth.

    Fields: velocity (N + E, 2) in m/s at the P2 degrees of freedom: the N mesh nodes, then
    the midpoint of every mesh edge in the order of ``edges``; edges (E, 2), the node pairs
    (low, high) of those midpoints; pressure (N,) in Pa at the nodes;
    volumetric_flow_rate_per_depth, {tag: m^2/s} the outward flux ``int u . n ds`` through every
    boundary edge tag; wall_shear_stress, {tag: (E_tag,) Pa} the shear the fluid exerts on the
    wall, the component of the wall traction ``-sigma n`` (n the fluid's outward normal) along each
    edge as listed in ``mesh.boundary_edges[tag]`` (from its first node to its second), at the
    edge midpoints in that order: with edges listed in +x, +mu du/dy on a lower wall and
    -mu du/dy on an upper one (the drag along +x);
    viscous_dissipation_per_depth, ``int 2 mu eps(u):eps(u)`` in W/m; pressure_error_estimate (N,) Pa, the
    estimated error of the pressure, computed minus exact: an estimate, not a bound, mostly too large. Arrays are
    read-only.
    """
    mesh: Mesh
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    volumetric_flow_rate_per_depth: dict
    wall_shear_stress: dict
    viscous_dissipation_per_depth: float
    pressure_error_estimate: np.ndarray = None

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "flow rates and powers"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "volumetric_flow_rate_per_depth": "m^2/s", "wall_shear_stress": "Pa",
        "viscous_dissipation_per_depth": "W/m", "pressure_error_estimate": "Pa"})


@dataclass(frozen=True)
class AxisymmetricStokesResult(ResultSurface):
    """An axisymmetric Stokes solution over the full revolution, in (r, z) coordinates.

    Fields: velocity (N + E, 2) in m/s, (u_r, u_z) at the P2 degrees of freedom (the N nodes, then the midpoints
    of ``edges``); edges (E, 2); pressure (N,) in Pa at the nodes; volumetric_flow_rate {tag: m^3/s}, the outward
    flux ``int u . n 2 pi r ds`` through every boundary edge tag; wall_shear_stress {tag: (E_tag,) Pa}, as in
    StokesResult (the meridional component along each listed edge); viscous_dissipation, ``int 2 mu eps:eps 2 pi r``
    in W, the hoop strain u_r / r included; reaction_force {tag: N}, the axial (z) component of the consistent
    reaction at the tag's prescribed degrees of freedom summed over the revolution: the force the boundary exerts on
    the fluid, so the fluid's drag on a body held by that tag is its negative; pressure_error_estimate as in
    StokesResult. Arrays are read-only.
    """
    mesh: Mesh
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    volumetric_flow_rate: dict
    wall_shear_stress: dict
    viscous_dissipation: float
    reaction_force: dict
    pressure_error_estimate: np.ndarray = None

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "flow rates, powers and forces"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "volumetric_flow_rate": "m^3/s", "wall_shear_stress": "Pa",
        "viscous_dissipation": "W", "reaction_force": "N", "pressure_error_estimate": "Pa"})


def _solve(mesh, *, dynamic_viscosity, prescribed_velocity=None, traction=None, body_force_density=None,
           element_order=2, coordinate_system="cartesian"):
    """The solve and its raw outputs: (problem, velocity, pressure, mean-pressure multiplier, reactions)."""
    _refuse(dynamic_viscosity=dynamic_viscosity, prescribed_velocity=prescribed_velocity, traction=traction,
            body_force_density=body_force_density)
    if isinstance(element_order, (bool, np.bool_)) or element_order != 2:
        raise ValueError("element_order must be 2 (Taylor–Hood P2 velocity, P1 pressure): equal-order P1–P1 "
                         "violates the discrete inf-sup condition and is not offered")
    axisymmetric = _flow_coordinates.is_axisymmetric(coordinate_system)
    problem = _Stokes(mesh, dynamic_viscosity, prescribed_velocity, traction, body_force_density, axisymmetric)
    problem.keep_factors = True
    problem.refuse_free_motion()
    return (problem, *problem.solve())


def solve_stokes(mesh, *, dynamic_viscosity, prescribed_velocity=None, traction=None, body_force_density=None,
                 element_order=2, coordinate_system="cartesian"):
    """Solve 2D steady Stokes flow on Taylor–Hood triangles, per metre of depth, in SI.

    dynamic_viscosity: mu in Pa s, a positive real scalar or an exact region table.
    prescribed_velocity: {tag: velocity} in m/s on tags of mesh.boundary_edges (their nodes and
        edge midpoints) or mesh.boundary (the nodes, and the midpoints of exterior edges between
        two of them): a constant (u_x, u_y) or a callback (x, y) -> (..., 2) evaluated at those
        points. A point on two tags keeps its first value; values that differ by more than 1e-12 of
        the larger of the two (or of the largest speed prescribed on the tags so far, this one
        included) are refused.
    traction: {tag: traction} in Pa on exterior boundary tags, sigma n with n outward: a constant
        or a callback (x, y) -> (..., 2). Zero is a stress-free boundary, -p_out n a pressure
        outlet. Boundaries in neither mapping are stress-free as well.
    body_force_density: f in N/m^3, a constant 2-vector or a callback (x, y) -> (..., 2).
    element_order: 2, Taylor–Hood (the only element offered).
    coordinate_system: "cartesian" (planar, per metre of depth; a StokesResult) or "axisymmetric": the mesh
        is the (r, z) half plane, r >= 0, the velocity (u_r, u_z) without swirl, the measure 2 pi r and the
        hoop strain u_r / r included, u_r = 0 imposed on every degree of freedom on the axis r = 0 (which is
        not a boundary: no traction there); an AxisymmetricStokesResult over the full revolution.

    With velocity prescribed on the whole boundary (the axis aside) the pressure has zero mean (int p = 0,
    with the measure of the coordinate system) and the prescribed velocity must carry zero net flux.
    """
    problem, u, pressure, _multiplier, reaction = _solve(
        mesh, dynamic_viscosity=dynamic_viscosity, prescribed_velocity=prescribed_velocity, traction=traction,
        body_force_density=body_force_density, element_order=element_order, coordinate_system=coordinate_system)
    flow, shear = _boundary_summaries(problem, mesh, u)
    error = problem.pressure_error("solve_stokes", u, pressure, reaction)
    snapshot = Mesh(mesh.nodes.copy(), mesh.triangles.copy(), {k: v.copy() for k, v in mesh.boundary.items()},
                    {k: v.copy() for k, v in mesh.boundary_edges.items()},
                    None if mesh.regions is None else mesh.regions.copy(), mesh.region_names)
    if problem.axisymmetric:
        return AxisymmetricStokesResult(
            snapshot, readonly_copy(np.stack([u[:problem.n2], u[problem.n2:]], axis=1)),
            readonly_copy(problem.space.edges), readonly_copy(pressure), flow, shear, problem.dissipation(u),
            problem.axial_reactions(reaction), error)
    return StokesResult(snapshot, readonly_copy(np.stack([u[:problem.n2], u[problem.n2:]], axis=1)),
                        readonly_copy(problem.space.edges), readonly_copy(pressure), flow, shear,
                        problem.dissipation(u), error)
