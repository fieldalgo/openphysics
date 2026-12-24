# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Stokes flow on Taylor-Hood (P2 velocity, P1 pressure) tetrahedra.

Solves

    -div(2 mu eps(u)) + grad p = f,     div u = 0,     eps(u) = (grad u + grad u^T)/2,

on a conforming straight-sided tetrahedral mesh in metres, for the velocity u (m/s) and the pressure p (Pa),
as galerkin.stokes does in 2D. The symmetric-gradient form makes the natural condition the physical traction
sigma n = (-p I + 2 mu eps(u)) n. Velocity components are prescribed per face tag; a component given as None
stays free (its traction component natural), which gives slip walls on axis-aligned faces. With the normal
velocity held on the whole boundary (every component prescribed, or slip walls) the pressure has a zero mean (one
Lagrange multiplier) and a non-zero net boundary flux is refused; a free component with a normal part fixes the
pressure otherwise.

Taylor-Hood P2-P1 is the only element: equal-order P1-P1 fails the discrete inf-sup condition and is
refused, and so is a tetrahedron whose four vertices all carry a fully prescribed velocity (a local loss of
inf-sup stability). The P2 space is galerkin.QuadraticMesh3D's. The saddle-point system is solved by sparse
LU, refused above 300,000 unknowns; solver="minres" and "minres-amg" are block-preconditioned MINRES options. See
docs/packages/galerkin/stokes3d.md.
"""
import warnings
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _blocked_passages
from . import _stokes3d_adapter as adapter
from . import _stokes3d_common as common
from ._public import ResultSurface, refuse_text
from ._saddle_point import refusal, unresolved
from .core.dissection import OrderedFactor
from .core.factor_notes import note as _note
from .quadratic_mesh3d import QuadraticMesh3D
from ._stokes3d_common import tri6_basis  # noqa: F401  (public name kept here)

__all__ = ["CellsAcrossWarning", "Stokes3DResult", "solve_stokes_3d"]

MAX_UNKNOWNS = 300_000
MAX_ITERATIVE_UNKNOWNS = 250_000
MAX_AMG_UNKNOWNS = 1_071_949        # the largest size measured within 13 GiB and 1,800 s (channel C, n = 30)
_ORDERING = "COLAMD"
_REFINEMENT_STEPS = 2
#: on meshes of at least this many (P2) nodes the saddle system is factored in the nested-dissection order of
#: _stokes3d_common.dissection_order (velocity by position, pressures last, no pivoting); on smaller ones, and
#: whenever that factor raises or its solution fails the residual check, as before. Measured (Poiseuille
#: channel, whole call): 15,625 nodes (44,172 unknowns) 168 -> 24 s and 1.97 -> 1.03 GiB; 29,791 nodes (85,905
#: unknowns) 836 -> 104 s and 5.80 -> 2.46 GiB; the solutions differ by at most 3.7e-14 relative.
DISSECTION_ABOVE = 15_625

# The shared system lives in galerkin._stokes3d_common (also used by galerkin.navier_stokes3d); these names are
# kept for the tests that read them here.
_duffy = common.duffy
_GAUSS2 = common.GAUSS2
_Problem = common.Problem
_viscosity = common.viscosity
_boundary_flux = common.boundary_flux
_wall_shear = common.wall_shear


class CellsAcrossWarning(UserWarning):
    """The mesh does not resolve a passage: it blocks the passage altogether, fewer than 1.5 cells lie between its facing
    no-slip walls, or its whole flow crosses a section with fewer than 4 free velocity nodes. The flow rate or the
    pressure drop can be wrong by tens of per cent. Given by solve_stokes_3d, galerkin.navier_stokes3d and
    galerkin.transient_navier_stokes3d; the result does not change. No warning does not mean an accurate result."""


@dataclass(frozen=True, eq=False)
class Stokes3DResult(ResultSurface):
    """A 3D Stokes solution.

    velocity (N + E, 3) m/s at the P2 nodes of ``mesh`` (vertices, then edge midpoints in the order of
    ``edges``); edges (E, 2), the vertex pairs of those midpoints; pressure (N,) Pa at the vertices;
    volumetric_flow_rate {tag: m^3/s}, the outward flux int u . n dS through each face tag;
    wall_shear_stress {tag: (F_tag, 3) Pa}, the tangential part of the traction -sigma n that the fluid exerts
    on the wall (n the fluid's outward normal) at the centroid of each face of the tag, in the order of
    mesh.tagged_faces[tag]; viscous_dissipation, int 2 mu eps(u):eps(u) in W; linear_iterations and
    linear_relative_residual, the MINRES iteration count and the true relative residual of solver="minres" and
    "minres-amg" (None for "direct"). Arrays are read-only.
    """

    mesh: QuadraticMesh3D
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    volumetric_flow_rate: dict
    wall_shear_stress: dict
    viscous_dissipation: float
    linear_iterations: int | None = None
    linear_relative_residual: float | None = None

    coordinate_system = "cartesian"
    BASIS = "3d"
    UNITS = MappingProxyType({"velocity": "m/s", "pressure": "Pa", "volumetric_flow_rate": "m^3/s",
                              "wall_shear_stress": "Pa", "viscous_dissipation": "W", "linear_iterations": "1",
                              "linear_relative_residual": "1"})


def solve_stokes_3d(mesh, *, dynamic_viscosity, prescribed_velocity=None, traction=None, body_force_density=None,
                    element_order=2, solver="direct", relative_tolerance=1e-10) -> Stokes3DResult:
    """Steady Stokes flow on a Mesh3D (lifted to P2) or a QuadraticMesh3D, in SI.

    dynamic_viscosity: mu > 0 in Pa s, or {region: mu}.
    prescribed_velocity: {exterior face tag: (ux, uy, uz) in m/s, a component None to leave it free, or a
        callable of the (n, 3) node points returning (n, 3)}; it fixes every P2 node of the tag's faces.
    traction: {exterior face tag: (3,) Pa or a callable of (n, 3) points}; faces without data are stress free.
    body_force_density: (3,) N/m^3 or a callable of (n, 3) points.
    element_order: 2 (Taylor-Hood); anything else is refused.
    solver: "direct" (sparse LU, the default), "minres" (block-preconditioned MINRES, for systems whose direct
        factor does not fit in memory; up to 250,000 unknowns) or "minres-amg" (the same MINRES with one PyAMG
        V-cycle per velocity component as velocity block; up to 1,071,949 unknowns; needs the optional PyAMG extra,
        otherwise galerkin's AMGUnavailableError). relative_tolerance: MINRES's stopping tolerance (0 < value < 1);
        the result is accepted when the recomputed residual ||b - K x|| <= 10 relative_tolerance ||b||, refused
        otherwise. Ignored by "direct".

    Returns a Stokes3DResult. Refuses: P1-P1, a tetrahedron whose four vertices carry a fully prescribed
    velocity, a non-zero net flux with every component prescribed on the whole boundary, more than 300,000
    unknowns (direct), a disconnected mesh, and text for a quantity (TypeError). Warns (CellsAcrossWarning) when a
    passage is blocked by the mesh or has too few cells across.
    """
    for name, value in (("dynamic_viscosity", dynamic_viscosity), ("prescribed_velocity", prescribed_velocity),
                        ("traction", traction), ("body_force_density", body_force_density)):
        if not callable(value):
            refuse_text(name, value)
    if element_order != 2 or isinstance(element_order, bool):
        raise ValueError("element_order must be 2 (Taylor-Hood P2 velocity, P1 pressure): equal-order P1-P1 "
                         "fails the discrete inf-sup condition")
    if not isinstance(solver, str) or solver not in ("direct", "minres", "minres-amg"):
        raise ValueError(f"solver must be 'direct', 'minres' or 'minres-amg', not {solver!r}")
    refuse_text("relative_tolerance", relative_tolerance)
    tolerance = float(relative_tolerance)
    if not 0 < tolerance < 1:
        raise ValueError("relative_tolerance must lie strictly between 0 and 1")
    mesh = common.quadratic(mesh, "solve_stokes_3d")
    unknowns = 3*mesh.num_nodes + mesh.linear_mesh.num_nodes
    if solver == "direct" and unknowns > MAX_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the direct-solve limit of {MAX_UNKNOWNS}")
    if solver == "minres" and unknowns > MAX_ITERATIVE_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the iterative-solve limit of "
                         f"{MAX_ITERATIVE_UNKNOWNS}")
    if solver == "minres-amg" and unknowns > MAX_AMG_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the minres-amg limit of {MAX_AMG_UNKNOWNS}")
    if solver == "minres-amg":
        from . import _amg
        _amg.require('solver="minres-amg"')
    setup = common.Setup(mesh, dynamic_viscosity, prescribed_velocity, traction, body_force_density)
    found = _blocked_passages.notice(mesh, setup.keys, list(prescribed_velocity or ()), [setup.u])
    if found:
        warnings.warn(found, CellsAcrossWarning, stacklevel=2)
    problem, u, free, enclosed, load = setup.problem, setup.u, setup.free, setup.enclosed, setup.load
    A, B = problem.A, problem.B
    blocks = [[A[free][:, free], B[:, free].T], [B[:, free], None]]
    rhs = [(load - A @ u)[free], -(B @ u)]
    if solver != "direct":
        block = "amg" if solver == "minres-amg" else "ilu"
        velocity_free, pressure, iterations, residual = _iterate(problem, mesh, blocks, rhs, free, enclosed, tolerance,
                                                                 block)
        return _finish(problem, mesh, u, free, velocity_free, pressure, int(iterations), float(residual))
    if enclosed:
        c = sp.csr_matrix(problem.mean[None, :])
        blocks = [[blocks[0][0], blocks[0][1], None], [blocks[1][0], None, c.T], [None, c, None]]
        rhs.append(np.zeros(1))
    system = sp.bmat(blocks, format="csc")
    b = np.concatenate(rhs)
    x = _dissection_solve(system, b, mesh.nodes, free, problem.nv, enclosed) \
        if mesh.num_nodes >= DISSECTION_ABOVE else None
    if x is None:
        lu = _note(splu(system, permc_spec=_ORDERING), ordering=_ORDERING)
        x = lu.solve(b)
        for _ in range(_REFINEMENT_STEPS):
            x += lu.solve(b - system @ x)
        part = unresolved(system, x, b, len(free), problem.nv)
        if part is not None:
            raise ValueError(refusal(part))
    u[free] = x[:len(free)]
    pressure = x[len(free):len(free) + problem.nv]
    return _result(problem, mesh, u, pressure)


def _dissection_solve(system, b, nodes, free, nv, enclosed):
    """The direct solve in the dissection order, or None (the caller then makes today's COLAMD solve, whose
    answer is bitwise that of a solve without this step) when the factor raises or the residual check rejects."""
    order = common.dissection_order(system, nodes, free, nv, enclosed)
    try:
        lu = _note(OrderedFactor(splu(system[order][:, order].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.0,
                                      options={"SymmetricMode": True}), order), ordering="dissection")
    except RuntimeError as exc:
        warnings.warn(f"the nested-dissection factor of the Stokes system failed ({exc}); solving with COLAMD",
                      RuntimeWarning, stacklevel=3)
        return None
    x = lu.solve(b)
    for _ in range(_REFINEMENT_STEPS):
        x += lu.solve(b - system @ x)
    if unresolved(system, x, b, len(free), nv) is not None:
        warnings.warn("the nested-dissection solve of the Stokes system failed the residual check; solving with "
                      "COLAMD", RuntimeWarning, stacklevel=3)
        return None
    return x


def _iterate(problem, mesh, blocks, rhs, free, enclosed, tolerance, velocity_block="ilu"):
    """MINRES on the saddle-point system; the zero-mean pressure shift when enclosed."""
    from . import _stokes3d_iterative as iterative
    system = sp.bmat(blocks, format="csr")
    b = np.concatenate(rhs)
    _, deriv = adapter.tet10_basis(common.GAUSS2)
    stiffness = iterative.scalar_stiffness(mesh, problem.gradients, problem.volumes, problem.viscosity, deriv)
    lumped = np.bincount(mesh.linear_mesh.tets.ravel(), weights=np.repeat(problem.volumes/(4*problem.viscosity), 4),
                         minlength=problem.nv)
    x, iterations, residual, _ = iterative.solve(system, b, free, problem.n2, stiffness, lumped, tolerance,
                                                    velocity_block)
    if not np.all(np.isfinite(x)) or residual > 10*tolerance:
        raise ValueError(f"MINRES stopped after {iterations} iterations at a relative residual of {residual:.3e}, "
                         f"above 10 relative_tolerance ({10*tolerance:.1e})")
    pressure = x[len(free):]
    if enclosed:
        pressure = pressure - (problem.mean @ pressure)/np.sum(problem.mean)
    return x[:len(free)], pressure, iterations, residual


def _finish(problem, mesh, u, free, velocity_free, pressure, iterations, residual):
    u[free] = velocity_free
    return _result(problem, mesh, u, np.array(pressure), iterations, residual)


def _result(problem, mesh, u, pressure, iterations=None, residual=None):
    velocity, flow, shear, dissipation = common.summaries(problem, mesh, u, pressure)
    for array in (velocity, pressure, *shear.values()):
        array.setflags(write=False)
    return Stokes3DResult(mesh, velocity, mesh.edges, pressure, MappingProxyType(flow), MappingProxyType(shear),
                          dissipation, iterations, residual)
