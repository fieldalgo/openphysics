# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady incompressible RANS flow with the Spalart–Allmaras one-equation model (SA-neg, noft2).

Experimental: the turbulent flat plate converges on its validation meshes, but its skin friction is not yet
grid-converged within the registered 2 % and no separated flow has been validated; use for verification and method
development only.

Solves, per metre of depth, on straight-sided triangles in metres:

    rho (u . grad) u - div(2 (mu + mu_t) eps(u)) + grad p = f,     div u = 0,
    u . grad nt = P - D + (1/sigma) [div((nu + nt f_n) grad nt) + c_b2 |grad nt|^2] + s,

for the velocity u (Taylor–Hood P2), the pressure p (P1) and the Spalart–Allmaras working variable nt (P2),
with nu = mu/rho and mu_t = rho nt f_v1 for nt >= 0, 0 otherwise. The model is the standard one of Spalart and
Allmaras (La Recherche Aerospatiale 1, 1994) without the trip and f_t2 terms, with the negative-nt branch and the
S-tilde limiting of Allmaras, Johnson and Spalart (ICCFD7-1902, 2012); the constants are fixed (``CONSTANTS``).
The flow is fully turbulent; there is no transition model.

Discretization: Galerkin with SUPG on the momentum and nt equations; the strong residuals include the P2 second
derivatives, so the stabilization is consistent. The SUPG parameters use the element metric
G = p^2 sum_a grad lambda_a (x) grad lambda_a (lambda_a the barycentric coordinates, p = 2):
tau_m = [2 u.G u + 2 nu_eff^2 G:G]^(-1/2) for the momentum and tau_s = [2 u.G u + 2 nu_s^2 G:G + s^2]^(-1/2) for nt,
s = |d(D - P)/d nt| the reaction rate of the source. On a thin wall cell the advective part takes the length along u
and the viscous part the wall-normal length.
A gradient-jump penalty gamma int_e nu_eff h_perp [d_n phi][d_n psi] over the interior edges (gamma = 1, h_perp the
mean height of the two triangles across the edge, phi = u, v, nt) damps the vertex-to-midpoint oscillation of the P2
fields along thin wall cells; it vanishes for fields with a continuous gradient.
The wall distance d is the exact distance to the wall edges (straight segments).

Solution: Newton's method on the coupled system with pseudo-transient continuation. The element Jacobians are the
exact derivatives of the element residuals, computed by complex-step differentiation; a local pseudo time step,
whose CFL number grows as the residual falls (switched evolution relaxation), adds the mass of the velocity and nt
equations. A step that raises the residual more than tenfold is undone with a smaller CFL number. The iteration
stops when the normalized residual of the momentum, the continuity and the nt equations, each against its own
largest term, is at most 1e-8; otherwise
RansConvergenceError carries the history. NumPy and SciPy only. See docs/packages/galerkin/rans.md.
"""
import warnings
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _p2_geometry as _p2
from . import _rans_common as _common
from ._rans_common import CONSTANTS, CV1, RansConvergenceError
from .core.checks import readonly_copy
from .mesh import Mesh
from ._public import ResultSurface, refuse_tagged_text, refuse_text

__all__ = ["CONSTANTS", "RansConvergenceError", "RansExperimentalWarning", "RansInflowWarning",
           "RansResolutionWarning", "RansSpalartAllmarasResult", "solve_rans_spalart_allmaras_2d", "wall_distance",
           "WALL_Y_PLUS_LIMIT"]


class RansExperimentalWarning(UserWarning):
    """Issued by every solve: the turbulent results are not validated (docs/packages/galerkin/rans.md#validation)."""


EXPERIMENTAL_NOTE = ("galerkin.rans is experimental: on the turbulent flat plate the skin friction is 13 to 17 % above "
                     "the Coles-Fernholz correlation at the registered momentum-thickness Reynolds number (2.6 to "
                     "6.6 % with the momentum thickness integrated only to the edge of the layer, post hoc) and not "
                     "grid-converged within the registered 2 %; use it for "
                     "verification and method development, not for engineering results "
                     "(docs/packages/galerkin/rans.md#validation)")


class RansInflowWarning(UserWarning):
    """The velocity enters through a boundary tag that prescribed_spalart_allmaras_working_variable gives no value."""


class RansResolutionWarning(UserWarning):
    """The first wall vertex lies above y+ = WALL_Y_PLUS_LIMIT (the wall is resolved, not modelled), or the wall shear
    alternates from one wall edge to the next (see _rans_common.ALTERNATION_T)."""


# the largest first-vertex y+ before the solve warns. Measured (post hoc, 2026-12-23) on the flat plate M3 with its
# first wall spacing stretched 2.7 to 10.8 times (largest first-vertex y+ 3.0 to 11.3) c_f(0.97) is within 1.4 % of
# an independent marching solution of the same model, and 6.5 % above it at 21.6 times (y+ 20.9); 5 leaves a factor
# of two. At nu = 2e-9 on the same plate meshes (largest first-vertex y+ 71, 48, 36 on M1-M3) c_f(0.97) was 2.12e-4,
# 5.90e-4, 1.28e-3: more than doubled with each halving of the mesh (post hoc, 2027-01-02). Nothing was measured
# between y+ 11.3 and 20.9 nor between 20.9 and 36; the warning's text says what was measured nearest to its y+.
WALL_Y_PLUS_LIMIT = 5.0


def _y_plus_measured(largest):
    """What was measured on the turbulent flat plate nearest to a largest first-vertex y+ above WALL_Y_PLUS_LIMIT.
    Measured in a turbulent boundary layer only: a laminar flow can have its wall shear right at a larger y+."""
    if largest <= 11.3:
        return "on the turbulent flat plate with the first vertex up to y+ 11.3, c_f was within 1.4 % of a reference"
    if largest < 20.9:
        return ("on the turbulent flat plate c_f was within 1.4 % of a reference up to y+ 11.3 and 6.5 % high at y+ 21; nothing "
                "was measured between them")
    if largest < 36:
        return ("on the turbulent flat plate c_f was 6.5 % high at y+ 21, and at y+ 36 to 71 it more than doubled each time the "
                "mesh was halved; nothing was measured between y+ 21 and 36")
    return ("on the turbulent flat plate at y+ 36 to 71, c_f more than doubled each time the mesh was halved: in a "
            "turbulent boundary layer such a wall shear is not usable as an answer")


@dataclass(frozen=True, eq=False)
class RansSpalartAllmarasResult(ResultSurface):
    """A steady RANS–SA flow, per metre of depth.

    velocity (N + E, 2) m/s, spalart_allmaras_working_variable (N + E,) m^2/s, eddy_viscosity (N + E,) Pa s
    (rho nt f_v1, 0 where nt < 0) and wall_distance (N + E,) m at the P2 degrees of freedom (the nodes, then the
    midpoints of ``edges``); pressure (N,) Pa. On each wall tag, at its edge midpoints (``wall_points``
    {tag: (E_tag, 2)}): wall_shear_stress {tag: (E_tag,) Pa}, the shear the fluid exerts on the wall along the
    edge tangent as listed in the mesh, and skin_friction_coefficient {tag: (E_tag,)} = wall shear / (rho U_ref^2
    / 2) when ``characteristic_velocity`` was given (else empty). residual_history holds the normalized residual of
    every pseudo-time step; iteration_count their number. negative_working_variable_count is the number of P2
    degrees of freedom where nt < 0 (the model's negative branch, where mu_t = 0) and working_variable_min_over_nu
    the smallest nt / nu (reported, not a warning: a negative nt is allowed by the model; the count
    also takes in round-off below zero, such as -1e-14 nu, so read it with the smallest value). Arrays are read-only.
    ``evaluate(points)`` interpolates the fields at points of the mesh.
    """
    mesh: Mesh
    edges: np.ndarray
    velocity: np.ndarray
    pressure: np.ndarray
    spalart_allmaras_working_variable: np.ndarray
    eddy_viscosity: np.ndarray
    wall_distance: np.ndarray
    wall_points: dict
    wall_shear_stress: dict
    skin_friction_coefficient: dict
    wall_y_plus: dict
    residual_history: tuple
    iteration_count: int
    negative_working_variable_count: int
    working_variable_min_over_nu: float

    BASIS = "planar"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "spalart_allmaras_working_variable": "m^2/s", "eddy_viscosity": "Pa s",
        "wall_distance": "m", "wall_points": "m", "wall_shear_stress": "Pa", "skin_friction_coefficient": "1",
        "wall_y_plus": "1", "iteration_count": "1", "negative_working_variable_count": "1",
        "working_variable_min_over_nu": "1"})

    def evaluate(self, points):
        """{"velocity": (M, 2), "pressure": (M,), "spalart_allmaras_working_variable": (M,)} at points (M, 2) in
        the mesh; a point outside every triangle raises ValueError."""
        pts = np.asarray(points, dtype=float).reshape(-1, 2)
        tri, bary = _common.locate(self.mesh, pts)
        space = _p2.space(self.mesh)
        cells = space.cells[tri]                                              # (M, 6)
        lam = bary
        vertex = lam * (2 * lam - 1)
        edge = np.stack([4 * lam[:, i] * lam[:, j] for i, j in _p2.LOCAL_EDGES], axis=1)
        n6 = np.concatenate([vertex, edge], axis=1)
        t = np.asarray(self.mesh.triangles)[tri]
        return {"velocity": np.einsum("mi,mic->mc", n6, self.velocity[cells]),
                "pressure": np.einsum("mi,mi->m", lam, self.pressure[t]),
                "spalart_allmaras_working_variable": np.einsum("mi,mi->m", n6,
                                                               self.spalart_allmaras_working_variable[cells])}


# ============================================================================= wall distance


def wall_distance(mesh, wall_tags, points):
    """The exact Euclidean distance (M,) from points (M, 2) to the union of the straight edges of the
    ``wall_tags`` tags of ``mesh.boundary_edges``."""
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    if isinstance(wall_tags, str):
        wall_tags = (wall_tags,)
    pts = np.asarray(points, dtype=float).reshape(-1, 2)
    return _common.distance_to_segments(pts, _common.wall_segments(mesh, wall_tags))


# ============================================================================= the model at points


# ============================================================================= the model at points


# ============================================================================= the problem


def solve_rans_spalart_allmaras_2d(mesh, *, mass_density, dynamic_viscosity, wall_tags, prescribed_velocity=None,
                                   prescribed_spalart_allmaras_working_variable=None, body_force_density=None, spalart_allmaras_source=None,
                                   wall_distance=None, initial_velocity=None, initial_spalart_allmaras_working_variable=None,
                                   characteristic_velocity=None, max_steps=_common.MAX_STEPS):
    """Steady 2D RANS with the Spalart–Allmaras model; returns a :class:`RansSpalartAllmarasResult`.

    Experimental: the turbulent flat plate converges on its validation meshes, but its skin friction is not yet
    grid-converged within the registered 2 % and no separated flow has been validated; use for verification and
    method development only.

    mesh: a galerkin.mesh.Mesh in metres (straight-sided triangles). mass_density (kg/m^3) and dynamic_viscosity
    (Pa s): constant scalars > 0. wall_tags: boundary_edges tags (a tag or a sequence) with no-slip, nt = 0, from
    which the wall distance is measured. prescribed_velocity {tag: (u, v)}: a constant 2-vector, a callable
    (x, y) -> (..., 2), or a pair whose None component is free (a symmetry or slip line). prescribed_spalart_allmaras_working_variable
    {tag: value or callable} (m^2/s, >= 0), for example 3 nu at an inflow. Other boundaries are natural: the
    do-nothing traction and zero nt flux. body_force_density (N/m^3; constant or callable) and spalart_allmaras_source (m^2/s^2;
    callable) are for verification. wall_distance: an optional callable (x, y) -> d replacing the computed distance
    (verification; wall_tags may then be empty). initial_velocity and initial_spalart_allmaras_working_variable: constants or callables
    (default: the Stokes flow with the boundary velocities, and the largest prescribed nt). characteristic_velocity U_ref (m/s) gives the skin-friction
    coefficient. Raises RansConvergenceError when the normalized residual does not reach 1e-8 in ``max_steps``.
    """
    warnings.warn(EXPERIMENTAL_NOTE, RansExperimentalWarning, stacklevel=2)
    refuse_text("mass_density", mass_density)
    refuse_text("dynamic_viscosity", dynamic_viscosity)
    rho = _common.positive_scalar(mass_density, "mass_density")
    mu = _common.positive_scalar(dynamic_viscosity, "dynamic_viscosity")
    if characteristic_velocity is not None:
        characteristic_velocity = _common.positive_scalar(characteristic_velocity, "characteristic_velocity")
    refuse_tagged_text("prescribed_velocity", prescribed_velocity)
    refuse_tagged_text("prescribed_spalart_allmaras_working_variable", prescribed_spalart_allmaras_working_variable)
    if isinstance(wall_tags, str):
        wall_tags = (wall_tags,)
    wall_tags = tuple(wall_tags)
    if not wall_tags and wall_distance is None:
        raise ValueError("wall_tags must name at least one boundary_edges tag (or give a wall_distance callable)")
    problem = _common.RansProblem(mesh, rho, mu, prescribed_velocity, prescribed_spalart_allmaras_working_variable, wall_tags, wall_distance,
                       body_force_density, spalart_allmaras_source)
    if len(problem.held_nt_values) and np.any(problem.held_nt_values < 0):
        raise ValueError("prescribed_spalart_allmaras_working_variable must be >= 0")
    for tag, inflow in problem.inflow_without_nt(prescribed_spalart_allmaras_working_variable).items():
        warnings.warn(f"the velocity enters through {tag!r} ({inflow:.3g} m^2/s per metre of depth) but "
                      "prescribed_spalart_allmaras_working_variable gives it no value: nt has a natural (zero-flux) "
                      "condition there, the inflow brings no turbulence and the flow can stay laminar (on the flat "
                      "plate M1 c_f(0.97) is then the laminar 3.1e-4, 9 times too small); give the free-stream value, "
                      "for example 3 nu",
                      RansInflowWarning, stacklevel=2)
    if problem.gauge:
        problem.refuse_net_flux()
    n1, n2 = problem.n1, problem.n2
    base = 3 * n2 + n1
    size = base + (1 if problem.gauge else 0)
    x = np.zeros(size)
    if initial_velocity is not None:
        v0 = _common.field_values(initial_velocity, problem.coords[:, 0], problem.coords[:, 1], (2,), "initial_velocity")
        x[:n2], x[n2:2 * n2] = v0[:, 0], v0[:, 1]
    nt0 = float(np.max(problem.held_nt_values)) if len(problem.held_nt_values) else 0.0
    x[2 * n2 + n1:base] = (_common.field_values(initial_spalart_allmaras_working_variable, problem.coords[:, 0], problem.coords[:, 1], (),
                                         "initial_spalart_allmaras_working_variable") if initial_spalart_allmaras_working_variable is not None else nt0)
    held = np.concatenate([problem.held_u[0], problem.held_u[1] + n2, problem.held_nt + 2 * n2 + n1])
    x[held] = np.concatenate([*problem.held_u_values, problem.held_nt_values])
    x, history = _common.march(problem, x, held, label="RANS-SA", max_steps=max_steps, stokes_start=initial_velocity is None,
                               dissection=True, stall_rule=True)
    u = x[:2 * n2]
    velocity = np.stack([u[:n2], u[n2:]], axis=1)
    pressure = x[2 * n2:2 * n2 + n1]
    nt = x[2 * n2 + n1:base]
    chi = nt / problem.nu
    fv1 = np.where(nt >= 0, chi ** 3 / (chi ** 3 + CV1 ** 3), 0.0)
    pts, shear, cf = _common.wall_shear(problem, u, wall_tags, rho, characteristic_velocity)
    for text in _common.alternating_wall_shear(problem.mesh, pts, shear, wall_tags):
        warnings.warn(text, RansResolutionWarning, stacklevel=2)
    y_plus = _common.wall_y_plus(problem, shear, wall_tags)
    largest = max((float(np.max(v)) for v in y_plus.values() if len(v)), default=0.0)
    if largest > WALL_Y_PLUS_LIMIT:
        warnings.warn(f"the first wall vertex lies at y+ up to {largest:.3g}, above {WALL_Y_PLUS_LIMIT:g}: the wall is "
                      f"resolved, not modelled, and the wall shear loses accuracy ({_y_plus_measured(largest)}); refine "
                      "the mesh at the wall (wall_y_plus gives y+ per wall edge)",
                      RansResolutionWarning, stacklevel=2)
    return RansSpalartAllmarasResult(
        mesh=mesh, edges=readonly_copy(problem.space.edges), velocity=readonly_copy(velocity),
        pressure=readonly_copy(pressure), spalart_allmaras_working_variable=readonly_copy(nt),
        eddy_viscosity=readonly_copy(rho * nt * fv1), wall_distance=readonly_copy(problem.dofs_distance),
        wall_points=MappingProxyType(pts), wall_shear_stress=MappingProxyType(shear),
        skin_friction_coefficient=MappingProxyType(cf), wall_y_plus=MappingProxyType(y_plus),
        residual_history=tuple(history),
        iteration_count=len(history) - 1, negative_working_variable_count=int(np.sum(nt < 0)),
        working_variable_min_over_nu=float(np.min(nt) / problem.nu))
