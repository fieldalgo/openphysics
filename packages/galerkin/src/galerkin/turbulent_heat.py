# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady turbulent forced-convection heat transfer on a RANS flow, conjugate with solid regions.

Solves, per metre of depth, on one conforming triangle mesh in metres,

    rho_c u . grad T - div((k + c_p mu_t / Pr_t) grad T) = Q,

the energy equation of galerkin.conjugate_heat with the turbulent conductivity c_p mu_t / Pr_t added on the fluid:
u and the eddy viscosity mu_t (Pa s) come from a RANS result (galerkin.rans, or any result with P2 ``velocity`` and
``eddy_viscosity`` on ``mesh`` or on a sub-mesh of it, such as ``region_submesh(mesh, ["fluid"])``), c_p is the
fluid's specific heat capacity and Pr_t a constant turbulent Prandtl number (default 0.85). Forced convection only:
the flow does not depend on the temperature and there is no buoyancy. The wall is resolved, not modelled: there is no
thermal wall function, and the solver warns when the first wall node of the flow lies above y+ = WALL_Y_PLUS_LIMIT.
It also warns when the fluid's Prandtl number mu c_p / k lies outside the validated 0.7 to 1, and on every call that
it is experimental while galerkin.rans is (TurbulentHeatExperimentalWarning). NumPy and SciPy only. See
docs/packages/galerkin/turbulent_heat.md.
"""
import warnings
from dataclasses import dataclass, fields
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

from . import _electrostatics_p2 as _p2
from . import _conjugate_heat_solve as _chs
from .conjugate_heat import ConjugateHeatResult
from .rans import CONSTANTS as RANS_CONSTANTS
from .core.checks import finite_scalar, readonly_copy
from .core.triangles import triangle_geometry
from .mesh import Mesh
from ._conjugate_heat_common import per_triangle as _per_triangle
from ._public import refuse_tagged_text, refuse_text

__all__ = ["TurbulentHeatExperimentalWarning", "TurbulentHeatPrandtlWarning", "TurbulentHeatResolutionWarning",
           "TurbulentHeatResult", "solve_turbulent_heat_2d", "WALL_Y_PLUS_LIMIT", "VALIDATED_PRANDTL", "VALIDATED_TURBULENT_PRANDTL",
           "END_CELLS"]

WALL_Y_PLUS_LIMIT = 1.0             # the first wall vertex of the flow mesh; set from the registered check W1
# above this the warning says the wall heat flux is not usable (post hoc, from a review's heated channel: at y+ 22
# Nu was 15 % too high at Pr 7 and 2.7 times at Pr 50, at y+ 41 8 times at Pr 7; at y+ 1.9 to 13 Pr 0.71 and 7 were
# within 0.3 %)
WALL_Y_PLUS_UNUSABLE = 20.0
VALIDATED_PRANDTL = (0.7, 1.0)      # the fluid Prandtl numbers the checks cover (they run at 0.71)
VALIDATED_TURBULENT_PRANDTL = (0.5, 2.0)   # outside this Pr_t the solve warns (the checks run at 0.85 and 0.9)
END_CELLS = 3                       # edges from an open end of a heated wall whose recovered flux is marked

EXPERIMENTAL_NOTE = ("galerkin.turbulent_heat is experimental, as galerkin.rans is: the heat transfer follows the RANS "
                     "flow's wall friction, which on the turbulent flat plate is 13 to 17 % above the Coles-Fernholz "
                     "correlation at the registered momentum-thickness Reynolds number (2.6 to 6.6 % with the "
                     "momentum thickness integrated only to the edge of the layer), and the Stanton number moves "
                     "about one-to-one with it (docs/packages/galerkin/turbulent_heat.md#validation)")


class TurbulentHeatExperimentalWarning(UserWarning):
    """Issued by every solve while the RANS flow it uses is experimental."""


class TurbulentHeatResolutionWarning(UserWarning):
    """The first wall node of the flow lies above y+ = WALL_Y_PLUS_LIMIT: the wall heat flux loses accuracy, and above
    WALL_Y_PLUS_UNUSABLE it is not usable. The message names the wall tag and place of the largest y+."""


class TurbulentHeatPrandtlWarning(UserWarning):
    """The fluid's Prandtl number lies outside VALIDATED_PRANDTL, or Pr_t outside VALIDATED_TURBULENT_PRANDTL: a constant Pr_t is wrong for liquid metals (Pr << 1)
    and not validated for liquids such as water or oils (Pr >> 1)."""


@dataclass(frozen=True, eq=False)
class TurbulentHeatResult(ConjugateHeatResult):
    """A steady turbulent conjugate heat solution: every field of galerkin.conjugate_heat.ConjugateHeatResult (with
    heat_flux the flux -(k + c_p mu_t / Pr_t) grad T at each centroid, the conductivity averaged over the triangle),
    and turbulent_prandtl_number, turbulent_conductivity (M, 6) W/(m K) c_p mu_t / Pr_t at each triangle's P2 points
    (0 outside the flow), fluid_prandtl_number (the largest mu c_p / k over the flow's triangles) and
    largest_wall_y_plus, the largest y+ of the first wall vertex over the flow's wall edges (nan without walls).
    wall_heat_flux {tag: (D,) W/m^2} is the heat flux into the domain at the temperature dofs of every tag of
    prescribed_temperature, recovered consistently from the reactions (the tag's boundary mass matrix solved against
    them), at wall_heat_flux_points {tag: (D, 2) m}. wall_heat_flux_near_an_end {tag: (D,) bool} marks the values
    within END_CELLS edges of either end of the tag, where it meets another boundary: there the recovered flux
    oscillates (at a heated channel's inlet corner it changes sign with P1) (on the validation plate's finest mesh P1 is 0.03 to 2.5 and P2 0.81 to 1.12 of a
    power-law fit within three cells of the end), so do not read it there. wall_corner_dofs (C,) are the temperature
    dofs that two tags of prescribed_temperature gave different values and that took the value of the tag that is a
    wall (zero velocity at all its dofs), such as the corner of a channel's inlet and its heated wall.
    flow_density_checked is False when the flow's density could not be recovered (a laminar flow: mu_t = 0, or a flow
    without the Spalart-Allmaras working variable): rho_c / c_p was then not compared with the flow's density."""
    turbulent_prandtl_number: float
    turbulent_conductivity: np.ndarray
    fluid_prandtl_number: float
    largest_wall_y_plus: float
    wall_heat_flux: dict
    wall_heat_flux_points: dict
    wall_heat_flux_near_an_end: dict
    wall_corner_dofs: np.ndarray
    flow_density_checked: bool

    UNITS = MappingProxyType({**ConjugateHeatResult.UNITS, "turbulent_prandtl_number": "1",
                              "turbulent_conductivity": "W/(m K)", "fluid_prandtl_number": "1",
                              "largest_wall_y_plus": "1", "wall_heat_flux": "W/m^2", "wall_heat_flux_points": "m",
                              "wall_heat_flux_near_an_end": "1", "wall_corner_dofs": "1",
                              "flow_density_checked": "1"})


def _wall_y_plus(flow, density, viscosity):
    """(largest y+ of the first wall vertex, its wall tag, the midpoint of its wall edge in m): for each wall edge of
    the flow, the wall distance of the third vertex of its triangle with u_tau = sqrt(|tau_w| / rho)."""
    sub = flow.mesh
    tris = np.asarray(sub.triangles)
    owner = {}
    for k, tri in enumerate(tris.tolist()):
        for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            owner.setdefault((min(a, b), max(a, b)), k)
    distance = np.asarray(flow.wall_distance, dtype=float)
    largest, where = np.nan, (None, None)
    nodes = np.asarray(sub.nodes, dtype=float)
    for tag, shear in flow.wall_shear_stress.items():
        edges = np.asarray(sub.boundary_edges[tag], dtype=int).reshape(-1, 2)
        for (a, b), tau in zip(edges.tolist(), np.asarray(shear, dtype=float).tolist()):
            k = owner[(min(a, b), max(a, b))]
            third = [v for v in tris[k].tolist() if v not in (a, b)][0]
            y_plus = distance[third] * np.sqrt(abs(tau) / density) / (viscosity / density)
            if not np.isfinite(largest) or y_plus > largest:
                largest, where = y_plus, (tag, (nodes[a] + nodes[b]) / 2)
    return float(largest), where[0], where[1]


def _wall_heat_flux(mesh, heat, prescribed_temperature, order):
    """({tag: q}, {tag: points}, {tag: near an end}) for the tags of prescribed_temperature: the consistent flux into
    the domain from the reactions at the tag's dofs, and the dofs within END_CELLS edges of an end of the tag where
    the boundary goes on without a prescribed temperature."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    space = _p2.space(mesh)
    coords = np.concatenate([nodes, 0.5 * (nodes[space.edges[:, 0]] + nodes[space.edges[:, 1]])])
    held = [tag for tag in prescribed_temperature if isinstance(tag, str)]
    reaction = np.asarray(heat.reaction_heat_rate_per_depth, dtype=float)
    fluxes, points, ends = {}, {}, {}
    for tag in held:
        edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        if order == 1:
            dofs, local = edges, np.array([[2.0, 1.0], [1.0, 2.0]]) / 6.0
        else:
            mids = np.array([space.edge_dof[(min(a, b), max(a, b))] for a, b in edges.tolist()], dtype=int)
            dofs = np.concatenate([edges, mids[:, None]], axis=1)
            local = np.array([[4.0, -1.0, 2.0], [-1.0, 4.0, 2.0], [2.0, 2.0, 16.0]]) / 30.0
        length = np.linalg.norm(nodes[edges[:, 1]] - nodes[edges[:, 0]], axis=1)
        used = np.unique(dofs)
        index = np.full(int(used.max()) + 1, -1)
        index[used] = np.arange(len(used))
        rows = np.repeat(index[dofs], dofs.shape[1], axis=1).ravel()
        cols = np.tile(index[dofs], (1, dofs.shape[1])).ravel()
        vals = (length[:, None, None] * local[None]).ravel()
        mass = sp.csc_matrix((vals, (rows, cols)), shape=(len(used), len(used)))
        q = spsolve(mass, reaction[used])
        # the ends: vertices of one edge of the tag, where it meets another boundary (an inlet, an outlet, an
        # insulated or another wall); the recovered flux oscillates at both kinds of end
        count = np.bincount(edges.ravel(), minlength=len(nodes))
        open_ends = np.flatnonzero(count == 1).tolist()
        near = np.zeros(len(used), dtype=bool)
        for start in open_ends:
            frontier, seen = {start}, set()
            for _step in range(END_CELLS):
                step = [k for k in range(len(edges)) if k not in seen and (set(edges[k].tolist()) & frontier)]
                seen.update(step)
                frontier = {v for k in step for v in edges[k].tolist()}
            for k in seen:
                near[index[dofs[k]]] = True
        fluxes[tag], points[tag], ends[tag] = q, coords[used], near
    return fluxes, points, ends


def _flow_density(flow, viscosity):
    """The flow's density from its eddy viscosity mu_t = rho nt f_v1(rho nt / mu) and its working variable nt (the
    Spalart-Allmaras form of galerkin.rans), at the dof of the largest mu_t; nan without nt or without mu_t > 0."""
    nt = np.asarray(getattr(flow, "spalart_allmaras_working_variable", np.zeros(0)), dtype=float)
    mu_t = np.asarray(flow.eddy_viscosity, dtype=float)
    if nt.shape != mu_t.shape or not len(mu_t) or float(np.max(mu_t)) <= 0:
        return np.nan
    i = int(np.argmax(mu_t))
    cv1 = RANS_CONSTANTS["c_v1"]

    def mu_t_of(rho):
        chi3 = (rho * nt[i] / viscosity) ** 3
        return rho * nt[i] * chi3 / (chi3 + cv1 ** 3)
    low, high = 0.0, 1.0
    while mu_t_of(high) < mu_t[i]:
        high *= 2.0
    for _step in range(200):                                  # bisection: mu_t_of increases with rho
        mid = 0.5 * (low + high)
        low, high = (mid, high) if mu_t_of(mid) < mu_t[i] else (low, mid)
        if high - low <= 4 * np.finfo(float).eps * high:
            break
    return 0.5 * (low + high)


def _flow_viscosity_ratio(flow, viscosity):
    """The flow's own viscosity over ``viscosity``: its wall_shear_stress against viscosity times the same P2 velocity
    gradient (-(sigma n) . t at the wall edge midpoints, sigma = mu (grad u + grad u^T), t along the edge as listed),
    the median over the edges whose shear is above 1e-6 of the largest; nan without wall shear."""
    sub = flow.mesh
    nodes = np.asarray(sub.nodes, dtype=float)
    tris = np.asarray(sub.triangles)
    space = _p2.space(sub)
    if not np.array_equal(np.asarray(space.edges), np.asarray(flow.edges)):
        return np.nan
    owner = {}
    for k, tri in enumerate(tris.tolist()):
        for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            owner.setdefault((min(a, b), max(a, b)), k)
    velocity = np.asarray(flow.velocity, dtype=float)
    ratios, weights = [], []
    for tag, shear in flow.wall_shear_stress.items():
        edges = np.asarray(sub.boundary_edges[tag], dtype=int).reshape(-1, 2)
        for (a, b), tau in zip(edges.tolist(), np.asarray(shear, dtype=float).tolist()):
            k = owner[(min(a, b), max(a, b))]
            corner = nodes[tris[k]]
            jac = np.array([corner[1] - corner[0], corner[2] - corner[0]])
            grad = np.linalg.solve(jac, np.array([[-1.0, 1.0, 0.0], [-1.0, 0.0, 1.0]])).T     # (3, 2) grad lambda
            lam = np.zeros(3)
            lam[[tris[k].tolist().index(a), tris[k].tolist().index(b)]] = 0.5
            basis = np.concatenate([(4 * lam[:, None] - 1) * grad,
                                    np.stack([4 * (lam[i] * grad[j] + lam[j] * grad[i]) for i, j in _p2.LOCAL_EDGES])])
            gu = np.einsum("id,ic->cd", basis, velocity[space.cells[k]])
            tangent = (nodes[b] - nodes[a]) / np.linalg.norm(nodes[b] - nodes[a])
            c = [v for v in tris[k].tolist() if v not in (a, b)][0]
            normal = np.array([tangent[1], -tangent[0]])
            if normal @ (nodes[c] - nodes[a]) > 0:
                normal = -normal                                                     # outward of the fluid
            ours = float(-(viscosity * (gu + gu.T) @ normal) @ tangent)
            ratios.append(tau / ours if ours != 0 else np.nan)
            weights.append(abs(tau))
    ratios, weights = np.asarray(ratios), np.asarray(weights)
    keep = np.isfinite(ratios) & (weights > 1e-6 * (weights.max() if len(weights) else 0.0))
    return float(np.median(ratios[keep])) if np.any(keep) else np.nan


def solve_turbulent_heat_2d(mesh, *, flow, thermal_conductivity, volumetric_heat_capacity, specific_heat_capacity,
                            dynamic_viscosity, prescribed_temperature, turbulent_prandtl_number=0.85,
                            heat_source_density=None, inward_heat_flux=None, convection=None, element_order=2,
                            stabilization="supg"):
    """Solve rho_c u . grad T - div((k + c_p mu_t / Pr_t) grad T) = Q; returns a TurbulentHeatResult.

    flow: a galerkin.rans result (or any planar result with ``mesh``, ``edges``, P2 ``velocity`` (m/s) and
        ``eddy_viscosity`` (Pa s), and, for the y+ check, ``wall_distance`` and ``wall_shear_stress``) solved on
        ``mesh`` or on a sub-mesh of it; the velocity and mu_t are zero outside it, and the fluid–solid interface must
        be a no-slip wall.
    thermal_conductivity k > 0 W/(m K) and volumetric_heat_capacity rho_c >= 0 J/(m^3 K): scalars or
        {region name: value}, as galerkin.conjugate_heat (rho_c of the fluid is rho c_p of the flow).
    specific_heat_capacity c_p > 0 J/(kg K) and dynamic_viscosity mu > 0 Pa s: the fluid's, for the turbulent
        conductivity c_p mu_t / Pr_t, the Prandtl number mu c_p / k and the wall y+.
    turbulent_prandtl_number Pr_t > 0 (default 0.85).
    prescribed_temperature, heat_source_density, inward_heat_flux, convection, element_order, stabilization: as
        galerkin.conjugate_heat.solve_conjugate_heat, except that element_order defaults to 2: on the validation plate
        M2 the wall heat flux of P1 departs from a smooth fit by up to 31 % away from the ends, P2's by 1 % (on M3 both
        alternate, P1 by 5 % and P2 by 10 %).

    Warns TurbulentHeatExperimentalWarning on every call, TurbulentHeatPrandtlWarning for a fluid Pr outside
    VALIDATED_PRANDTL and TurbulentHeatResolutionWarning when largest_wall_y_plus exceeds WALL_Y_PLUS_LIMIT. Raises
    ValueError for invalid input, as galerkin.conjugate_heat does.
    """
    warnings.warn(EXPERIMENTAL_NOTE, TurbulentHeatExperimentalWarning, stacklevel=2)
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("specific_heat_capacity", specific_heat_capacity), ("dynamic_viscosity", dynamic_viscosity),
                        ("turbulent_prandtl_number", turbulent_prandtl_number),
                        ("heat_source_density", heat_source_density)):
        refuse_text(name, value)
    for name, value in (("prescribed_temperature", prescribed_temperature), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_tagged_text(name, value)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    for name in ("mesh", "edges", "velocity", "eddy_viscosity"):
        if not hasattr(flow, name):
            raise ValueError(f"flow must be a RANS result with {name!r} (for example from galerkin.rans)")
    if getattr(flow, "coordinate_system", "cartesian") != "cartesian":
        raise ValueError("flow must be a planar (cartesian) result")
    c_p = finite_scalar(specific_heat_capacity, "specific_heat_capacity")
    mu = finite_scalar(dynamic_viscosity, "dynamic_viscosity")
    pr_t = finite_scalar(turbulent_prandtl_number, "turbulent_prandtl_number")
    for name, value in (("specific_heat_capacity", c_p), ("dynamic_viscosity", mu), ("turbulent_prandtl_number", pr_t)):
        if value <= 0:
            raise ValueError(f"{name} must be > 0")
    if isinstance(element_order, (bool, np.bool_)) or element_order not in (1, 2):
        raise ValueError("element_order must be 1 or 2")
    if not isinstance(stabilization, str) or stabilization not in ("supg", "none"):
        raise ValueError('stabilization must be "supg" or "none"')
    mu_t = np.asarray(flow.eddy_viscosity, dtype=float)
    if mu_t.ndim != 1 or not np.all(np.isfinite(mu_t)) or np.any(mu_t < 0):
        raise ValueError("flow.eddy_viscosity must be finite and >= 0 at the flow's P2 dofs")

    p, t, *_ = triangle_geometry(mesh)
    space = _p2.space(mesh)
    k = _per_triangle(mesh, thermal_conductivity, "thermal_conductivity", positive=True)
    rho_c = _per_triangle(mesh, volumetric_heat_capacity, "volumetric_heat_capacity", positive=False)
    (u_local, mu_t_local), inside = _chs.map_flow_fields(mesh, flow, (flow.velocity, mu_t), p, t, space,
                                                         name="flow")
    if not np.any(inside):
        raise ValueError("flow covers no triangle of mesh")
    added = c_p * mu_t_local / pr_t                                                   # (T, 6) W/(m K)

    if not VALIDATED_TURBULENT_PRANDTL[0] <= pr_t <= VALIDATED_TURBULENT_PRANDTL[1]:
        warnings.warn(f"turbulent_prandtl_number {pr_t:.3g} lies outside {VALIDATED_TURBULENT_PRANDTL[0]:g} to "
                      f"{VALIDATED_TURBULENT_PRANDTL[1]:g}, the range of measured values for gases and liquids away "
                      "from liquid metals; the checks run at 0.85 and 0.9", TurbulentHeatPrandtlWarning, stacklevel=2)
    fluid_pr = mu * c_p / k[inside]
    fluid_prandtl = float(np.max(fluid_pr))
    if np.any(fluid_pr < VALIDATED_PRANDTL[0]) or np.any(fluid_pr > VALIDATED_PRANDTL[1]):
        low = bool(np.any(fluid_pr < VALIDATED_PRANDTL[0]))
        reason = ("a constant turbulent Prandtl number is wrong for liquid metals (Pr << 1)" if low else
                  "a constant turbulent Prandtl number is not validated for liquids such as water or oils, whose "
                  "thermal sublayer is thinner than the viscous one")
        warnings.warn(f"the fluid Prandtl number mu c_p / k is {float(np.min(fluid_pr)):.3g} to {fluid_prandtl:.3g}, "
                      f"outside the validated {VALIDATED_PRANDTL[0]:g} to {VALIDATED_PRANDTL[1]:g}; {reason}",
                      TurbulentHeatPrandtlWarning, stacklevel=2)
    rho_fluid = rho_c[inside] / c_p
    if np.ptp(rho_fluid) > 1e-12 * np.max(rho_fluid) or np.max(rho_fluid) <= 0:
        raise ValueError("volumetric_heat_capacity / specific_heat_capacity (the fluid density) must be one positive "
                         "value over the flow's triangles")
    y_plus, y_tag, y_at = np.nan, None, None
    if hasattr(flow, "wall_shear_stress") and hasattr(flow, "wall_distance") and len(flow.wall_shear_stress):
        ratio = _flow_viscosity_ratio(flow, mu)
        if np.isfinite(ratio) and abs(ratio - 1) > 1e-6:
            raise ValueError(f"dynamic_viscosity {mu:.6g} Pa s is not the flow's: its wall shear stress gives "
                             f"{ratio * mu:.6g} Pa s; give the viscosity the flow was solved with")
        y_plus, y_tag, y_at = _wall_y_plus(flow, float(rho_fluid[0]), mu)
    rho_flow = _flow_density(flow, mu)
    if np.isfinite(rho_flow) and abs(rho_flow / float(rho_fluid[0]) - 1) > 1e-6:
        raise ValueError(f"the fluid density volumetric_heat_capacity / specific_heat_capacity = "
                         f"{float(rho_fluid[0]):.6g} kg/m^3 is not the flow's: its eddy viscosity and working "
                         f"variable give {rho_flow:.6g} kg/m^3; give rho c_p of the flow's fluid")
    if np.isfinite(y_plus) and y_plus > WALL_Y_PLUS_LIMIT:
        place = f"on {y_tag!r} at ({y_at[0]:.4g}, {y_at[1]:.4g}) m"
        if y_plus > WALL_Y_PLUS_UNUSABLE:
            effect = (f"above {WALL_Y_PLUS_UNUSABLE:g} the wall heat flux is not usable (in a heated channel at y+ 22 to "
                      "41 the Nusselt number at Pr 7 was 15 % to 8 times too high)")
        else:
            effect = ("the wall heat flux there may lose accuracy (at y+ 1.9 to 13 within 0.3 % in a heated channel at Pr "
                      "0.71 and 7, up to 10 % at Pr 50; on the flat plate at Pr 0.71 St was 4 to 7 % low at y+ 3 to "
                      "11)")
        warnings.warn(f"the first wall vertex of the flow lies at y+ up to {y_plus:.3g} (largest {place}), above "
                      f"{WALL_Y_PLUS_LIMIT:g}: the wall is resolved, not modelled, and {effect}; refine the mesh at "
                      "the wall there, or judge the flux elsewhere on the wall by its own y+",
                      TurbulentHeatResolutionWarning, stacklevel=2)

    heat, corners = _chs.solve(mesh, k, rho_c, u_local, int(element_order), stabilization, prescribed_temperature,
                               heat_source_density, inward_heat_flux, convection, added_conductivity=added,
                               wall_corners=True, inflow_needs_temperature=True)
    added.setflags(write=False)
    q, q_points, q_ends = _wall_heat_flux(mesh, heat, prescribed_temperature, int(element_order))
    frozen = lambda d: MappingProxyType({k: readonly_copy(v) for k, v in d.items()})          # noqa: E731
    return TurbulentHeatResult(**{f.name: getattr(heat, f.name) for f in fields(heat)},
                               turbulent_prandtl_number=pr_t, turbulent_conductivity=added,
                               fluid_prandtl_number=fluid_prandtl, largest_wall_y_plus=y_plus,
                               wall_heat_flux=frozen(q), wall_heat_flux_points=frozen(q_points),
                               wall_heat_flux_near_an_end=frozen(q_ends),
                               wall_corner_dofs=readonly_copy(np.asarray(corners, dtype=int)),
                               flow_density_checked=bool(np.isfinite(rho_flow)))
