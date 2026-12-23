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

from . import _electrostatics_p2 as _p2
from . import _conjugate_heat_solve as _chs
from .conjugate_heat import ConjugateHeatResult
from .core.checks import finite_scalar
from .core.triangles import triangle_geometry
from .mesh import Mesh
from ._conjugate_heat_common import per_triangle as _per_triangle
from ._public import refuse_tagged_text, refuse_text

__all__ = ["TurbulentHeatExperimentalWarning", "TurbulentHeatPrandtlWarning", "TurbulentHeatResolutionWarning",
           "TurbulentHeatResult", "solve_turbulent_heat_2d", "WALL_Y_PLUS_LIMIT", "VALIDATED_PRANDTL"]

WALL_Y_PLUS_LIMIT = 1.0             # the first wall vertex of the flow mesh; set from the registered check W1
VALIDATED_PRANDTL = (0.7, 1.0)      # the fluid Prandtl numbers the checks cover (they run at 0.71)

EXPERIMENTAL_NOTE = ("galerkin.turbulent_heat is experimental, as galerkin.rans is: the heat transfer follows the RANS "
                     "flow's wall friction, which on the turbulent flat plate is 13 to 17 % above the Coles-Fernholz "
                     "correlation at the registered momentum-thickness Reynolds number (2.6 to 6.6 % with the "
                     "momentum thickness integrated only to the edge of the layer), and the Stanton number moves "
                     "about one-to-one with it (docs/packages/galerkin/turbulent_heat.md#validation)")


class TurbulentHeatExperimentalWarning(UserWarning):
    """Issued by every solve while the RANS flow it uses is experimental."""


class TurbulentHeatResolutionWarning(UserWarning):
    """The first wall node of the flow lies above y+ = WALL_Y_PLUS_LIMIT: the wall heat flux loses accuracy."""


class TurbulentHeatPrandtlWarning(UserWarning):
    """The fluid's Prandtl number lies outside VALIDATED_PRANDTL; a constant Pr_t is wrong for liquid metals."""


@dataclass(frozen=True, eq=False)
class TurbulentHeatResult(ConjugateHeatResult):
    """A steady turbulent conjugate heat solution: every field of galerkin.conjugate_heat.ConjugateHeatResult (with
    heat_flux the flux -(k + c_p mu_t / Pr_t) grad T at each centroid, the conductivity averaged over the triangle),
    and turbulent_prandtl_number, turbulent_conductivity (M, 6) W/(m K) c_p mu_t / Pr_t at each triangle's P2 points
    (0 outside the flow), fluid_prandtl_number (the largest mu c_p / k over the flow's triangles) and
    largest_wall_y_plus, the largest y+ of the first wall vertex over the flow's wall edges (nan without walls)."""
    turbulent_prandtl_number: float
    turbulent_conductivity: np.ndarray
    fluid_prandtl_number: float
    largest_wall_y_plus: float

    UNITS = MappingProxyType({**ConjugateHeatResult.UNITS, "turbulent_prandtl_number": "1",
                              "turbulent_conductivity": "W/(m K)", "fluid_prandtl_number": "1",
                              "largest_wall_y_plus": "1"})


def _wall_y_plus(flow, density, viscosity):
    """The largest y+ of the first wall vertex: for each wall edge of the flow, the wall distance of the third vertex
    of its triangle with u_tau = sqrt(|tau_w| / rho)."""
    sub = flow.mesh
    tris = np.asarray(sub.triangles)
    owner = {}
    for k, tri in enumerate(tris.tolist()):
        for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            owner.setdefault((min(a, b), max(a, b)), k)
    distance = np.asarray(flow.wall_distance, dtype=float)
    largest = np.nan
    for tag, shear in flow.wall_shear_stress.items():
        edges = np.asarray(sub.boundary_edges[tag], dtype=int).reshape(-1, 2)
        for (a, b), tau in zip(edges.tolist(), np.asarray(shear, dtype=float).tolist()):
            k = owner[(min(a, b), max(a, b))]
            third = [v for v in tris[k].tolist() if v not in (a, b)][0]
            y_plus = distance[third] * np.sqrt(abs(tau) / density) / (viscosity / density)
            largest = y_plus if not np.isfinite(largest) else max(largest, y_plus)
    return float(largest)


def solve_turbulent_heat_2d(mesh, *, flow, thermal_conductivity, volumetric_heat_capacity, specific_heat_capacity,
                            dynamic_viscosity, prescribed_temperature, turbulent_prandtl_number=0.85,
                            heat_source_density=None, inward_heat_flux=None, convection=None, element_order=1,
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
        galerkin.conjugate_heat.solve_conjugate_heat.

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
    (u_local, mu_t_local), inside = _chs.map_flow_fields(mesh, flow, (flow.velocity, mu_t), p, t, space)
    if not np.any(inside):
        raise ValueError("flow covers no triangle of mesh")
    added = c_p * mu_t_local / pr_t                                                   # (T, 6) W/(m K)

    fluid_pr = mu * c_p / k[inside]
    fluid_prandtl = float(np.max(fluid_pr))
    if np.any(fluid_pr < VALIDATED_PRANDTL[0]) or np.any(fluid_pr > VALIDATED_PRANDTL[1]):
        warnings.warn(f"the fluid Prandtl number mu c_p / k is {float(np.min(fluid_pr)):.3g} to {fluid_prandtl:.3g}, "
                      f"outside the validated {VALIDATED_PRANDTL[0]:g} to {VALIDATED_PRANDTL[1]:g}; a constant "
                      "turbulent Prandtl number is wrong for liquid metals (Pr << 1)", TurbulentHeatPrandtlWarning,
                      stacklevel=2)
    rho_fluid = rho_c[inside] / c_p
    if np.ptp(rho_fluid) > 1e-12 * np.max(rho_fluid) or np.max(rho_fluid) <= 0:
        raise ValueError("volumetric_heat_capacity / specific_heat_capacity (the fluid density) must be one positive "
                         "value over the flow's triangles")
    y_plus = np.nan
    if hasattr(flow, "wall_shear_stress") and hasattr(flow, "wall_distance") and len(flow.wall_shear_stress):
        y_plus = _wall_y_plus(flow, float(rho_fluid[0]), mu)
        if np.isfinite(y_plus) and y_plus > WALL_Y_PLUS_LIMIT:
            warnings.warn(f"the first wall vertex of the flow lies at y+ up to {y_plus:.3g}, above "
                          f"{WALL_Y_PLUS_LIMIT:g}: the wall is resolved, not modelled, and the wall heat flux loses "
                          "accuracy; refine the mesh at the wall", TurbulentHeatResolutionWarning, stacklevel=2)

    heat = _chs.solve(mesh, k, rho_c, u_local, int(element_order), stabilization, prescribed_temperature,
                  heat_source_density, inward_heat_flux, convection, added_conductivity=added)
    added.setflags(write=False)
    return TurbulentHeatResult(**{f.name: getattr(heat, f.name) for f in fields(heat)},
                               turbulent_prandtl_number=pr_t, turbulent_conductivity=added,
                               fluid_prandtl_number=fluid_prandtl, largest_wall_y_plus=y_plus)
