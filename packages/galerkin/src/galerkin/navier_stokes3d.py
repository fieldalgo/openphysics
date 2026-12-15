# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady incompressible Navier-Stokes flow on Taylor-Hood (P2 velocity, P1 pressure) tetrahedra.

Solves

    rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0,

on a conforming straight-sided tetrahedral mesh in metres, for the velocity u (m/s) and the pressure p (Pa), with
the element, boundary conditions, pressure gauge and refusals of galerkin.stokes3d. The convective term is taken
in the convective form ``c(w; u, v) = int rho (w . grad) u . v``, integrated exactly (degree 5) by the collapsed
4 x 4 x 4 Gauss rule; the natural boundary condition is the traction ``sigma n`` (do-nothing), without backflow
stabilization. The nonlinear system is solved as galerkin.navier_stokes does in 2D: from the Stokes solution
(or ``initial_velocity``) by Picard (Oseen) steps, until the update is below 1e-2 of the velocity or for at most
5 steps, then by Newton's method with the exact Jacobian until the normalized residual is at most 1e-10 (at most
25 steps). No convergence raises galerkin.navier_stokes.NavierStokesConvergenceError with the residual history.
Every linear system (non-symmetric) is solved by sparse LU, refused above 300,000 unknowns. See
docs/packages/galerkin/navier_stokes3d.md.
"""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _navier_stokes3d_krylov as _krylov
from . import _stokes3d_adapter as adapter
from . import _stokes3d_common as common
from ._public import ResultSurface, refuse_text
from ._tetra_materials import region_property
from .navier_stokes import NavierStokesConvergenceError
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["NavierStokes3DResult", "solve_navier_stokes_3d"]

MAX_UNKNOWNS = 300_000
MAX_ITERATIVE_UNKNOWNS = 1_000_000
_PICARD_STEPS = 5               # at most; Picard stops earlier once the update is below _PICARD_UPDATE
_PICARD_UPDATE = 1e-2           # relative (max norm) velocity update that ends the Picard phase
_NEWTON_STEPS = 25              # at most
_TOLERANCE = 1e-10              # normalized residual
_STAGNATION = (5, 0.9)          # this many consecutive Newton steps each reducing the residual by less than this
_ORDERING = "COLAMD"
_REFINEMENT_STEPS = 2
_START_FORCING = 1e-8        # relative residual of the iterative Stokes start
_SCHUR = ("lsc", "pressure_mass")
_CHUNK = 2048                   # tetrahedra per block of the convection assembly (bounds the work arrays)

_POINTS, _WEIGHTS = common.duffy(4)                   # exact for degree 5 (P2 . grad P2 . P2) on affine tetrahedra

#: test hook for the registered discrimination check: False drops the Newton part from the Jacobian
INJECT = {"newton_part": True}
#: the last solve's number of Picard steps and, with solver="gmres", the GMRES iterations of the start and of every
#: later linear solve (read by tests)
LAST = {}


@dataclass(frozen=True, eq=False)
class NavierStokes3DResult(ResultSurface):
    """A 3D steady Navier-Stokes solution.

    The fields of galerkin.stokes3d.Stokes3DResult: velocity (N + E, 3) m/s at the P2 nodes of ``mesh``
    (vertices, then edge midpoints in the order of ``edges``), edges (E, 2), pressure (N,) Pa at the vertices,
    volumetric_flow_rate {tag: m^3/s} (outward flux), wall_shear_stress {tag: (F_tag, 3) Pa} and
    viscous_dissipation (W, ``int 2 mu eps:eps``); plus newton_residuals, the normalized residuals after every
    nonlinear step (Picard, then Newton), and iteration_count, the number of those steps. Arrays are read-only.
    """

    mesh: QuadraticMesh3D
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    volumetric_flow_rate: dict
    wall_shear_stress: dict
    viscous_dissipation: float
    newton_residuals: tuple
    iteration_count: int

    coordinate_system = "cartesian"
    BASIS = "3d"
    UNITS = MappingProxyType({"velocity": "m/s", "pressure": "Pa", "volumetric_flow_rate": "m^3/s",
                              "wall_shear_stress": "Pa", "viscous_dissipation": "W", "iteration_count": "1"})


class _System:
    """The Taylor-Hood Navier-Stokes system on a common.Setup: the convection operator C(w), its Newton part N(u)
    (C(w) u = N(u) w), the linear solves and the normalized residual. Velocity vectors are node-major (3 n2,)."""

    def __init__(self, setup, density):
        self.setup = setup
        problem = setup.problem
        self.problem, self.n2, self.nv = problem, problem.n2, problem.nv
        mesh = problem.mesh
        self.tets = mesh.tets
        values, deriv = adapter.tet10_basis(_POINTS)                             # (Q, 10), (Q, 10, 4)
        self.values = values
        self.deriv = deriv
        self.weights = _WEIGHTS[None, :]*(6*problem.volumes*density)[:, None]   # (T, Q)
        self.density = density
        self.pairs = None

    def _blocks(self, u, newton):
        """COO triples of C(u) (newton False) or N(u) (newton True), assembled per block of tetrahedra."""
        U = u.reshape(-1, 3)
        rows, cols, vals = [], [], []
        comp = np.arange(3)
        for start in range(0, len(self.tets), _CHUNK):
            sl = slice(start, start + _CHUNK)
            tets = self.tets[sl]
            weights = self.weights[sl]
            grad = np.einsum("qnk,tki->tqni", self.deriv, self.problem.gradients[sl])     # (t, Q, 10, 3)
            local_u = U[tets]                                                              # (t, 10, 3)
            if newton:
                g = np.einsum("tqnj,tni->tqij", grad, local_u)                            # du_i/dx_j
                local = np.einsum("tq,qa,qb,tqij->taibj", weights, self.values, self.values, g)
                r = 3*tets[:, :, None, None, None] + comp[None, None, :, None, None]
                c = 3*tets[:, None, None, :, None] + comp[None, None, None, None, :]
            else:                                                     # the same scalar block on each component
                w = np.einsum("qn,tnd->tqd", self.values, local_u)
                scalar = np.einsum("tq,qa,tqd,tqbd->tab", weights, self.values, w, grad)
                local = np.broadcast_to(scalar[:, :, :, None], scalar.shape + (3,))
                r = 3*tets[:, :, None, None] + comp[None, None, None, :]
                c = 3*tets[:, None, :, None] + comp[None, None, None, :]
            shape = local.shape
            rows.append(np.broadcast_to(r, shape).ravel())
            cols.append(np.broadcast_to(c, shape).ravel())
            vals.append(local.ravel())
        n = 3*self.n2
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))

    def oseen(self, u):
        """C(u): entries int rho N_a (u . grad N_b) on matching components."""
        return self._blocks(u, newton=False)

    def newton_part(self, u):
        """N(u): entries int rho N_a N_b du_i/dx_j at row (a, i), column (b, j)."""
        return self._blocks(u, newton=True)

    def solve(self, matrix, rhs):
        """Velocity (with the prescribed values), pressure and multiplier of [[matrix, B^T], [B, 0]] x = [rhs, 0]."""
        setup, problem = self.setup, self.problem
        u, free = setup.u.copy(), setup.free
        B = problem.B
        blocks = [[matrix[free][:, free], B[:, free].T], [B[:, free], None]]
        parts = [(rhs - matrix @ u)[free], -(B @ u)]
        if setup.enclosed:
            c = sp.csr_matrix(problem.mean[None, :])
            blocks = [[blocks[0][0], blocks[0][1], None], [blocks[1][0], None, c.T], [None, c, None]]
            parts.append(np.zeros(1))
        system = sp.bmat(blocks, format="csc")
        b = np.concatenate(parts)
        lu = splu(system, permc_spec=_ORDERING)
        x = lu.solve(b)
        for _ in range(_REFINEMENT_STEPS):
            x += lu.solve(b - system @ x)
        residual = system @ x - b
        scale = max(np.max(abs(system) @ np.abs(x) + np.abs(b)), np.finfo(float).tiny)
        if not np.all(np.isfinite(x)) or np.max(np.abs(residual)) > 1e-10*scale:
            raise ValueError("Navier-Stokes linear solve failed the normalized residual tolerance (singular or "
                             "ill-conditioned)")
        u[free] = x[:len(free)]
        pressure = x[len(free):len(free) + self.nv]
        multiplier = float(x[-1]) if setup.enclosed else 0.0
        return u, pressure, multiplier

    def residual(self, u, pressure, multiplier):
        """The normalized residual of the nonlinear system: momentum at the free velocity components, continuity
        and (enclosed) the gauge, each relative to the largest magnitude of the terms that make it up."""
        setup, problem = self.setup, self.problem
        A, B, load, free = problem.A, problem.B, setup.load, setup.free
        C = self.oseen(u)
        momentum = A @ u + C @ u + B.T @ pressure - load
        scale = abs(A) @ np.abs(u) + abs(C) @ np.abs(u) + abs(B.T) @ np.abs(pressure) + np.abs(load)
        gauge = setup.enclosed
        parts = [momentum[free], B @ u + (multiplier*problem.mean if gauge else 0.0)]
        scales = [scale[free], abs(B) @ np.abs(u) + (abs(multiplier)*problem.mean if gauge else 0.0)]
        if gauge:
            parts.append(np.array([problem.mean @ pressure]))
            scales.append(np.array([problem.mean @ np.abs(pressure)]))
        bound = max(max(float(np.max(s)) if len(s) else 0.0 for s in scales), np.finfo(float).tiny)
        return max(float(np.max(np.abs(r))) if len(r) else 0.0 for r in parts)/bound


def _density(mesh, value):
    refuse_text("mass_density", value)
    try:
        rho = region_property(mesh.linear_mesh, value, "mass_density", positive=False)
    except TypeError as exc:
        raise ValueError(str(exc)) from exc
    if np.any(rho < 0) or not np.all(np.isfinite(rho)):
        raise ValueError("mass_density must be finite and >= 0 (0 is Stokes flow)")
    return rho


def _forcing(r):
    """The relative residual asked of an iterative linear solve after a nonlinear residual r (inexact Newton)."""
    return max(1e-12, min(1e-4, 1e-2*r))


def _iterate(system, initial_velocity, krylov=None):
    """Picard then Newton; the velocity, pressure, multiplier and residual history. ``krylov`` (solver="gmres")
    replaces the direct linear solves; their GMRES iteration counts go to LAST."""
    setup, problem = system.setup, system.problem
    A, load = problem.A, setup.load
    history = []
    iterations = []

    def solve(matrix, rhs, eta):
        if krylov is None:
            return system.solve(matrix, rhs)
        try:
            u, pressure, multiplier, count = krylov.solve(matrix, rhs, eta)
        except _krylov.LinearStall as exc:
            raise NavierStokesConvergenceError(
                f"the iterative linear solve did not converge: {exc}; use solver=\"direct\" or raise the Reynolds "
                "number gradually through initial_velocity", history) from exc
        iterations.append(count)
        return u, pressure, multiplier

    if initial_velocity is None:
        u, pressure, multiplier = solve(A, load, _START_FORCING)
        LAST["gmres_start_iterations"] = iterations.pop() if iterations else None
    else:
        start = np.asarray(initial_velocity, dtype=float)
        if start.shape != (system.n2, 3) or not np.all(np.isfinite(start)):
            raise ValueError(f"initial_velocity must be a finite ({system.n2}, 3) array at the P2 nodes (vertices, "
                             "then edge midpoints), as NavierStokes3DResult.velocity")
        u = start.ravel().copy()
        u[setup.keys] = setup.u[setup.keys]                    # the prescribed values replace the start's
        pressure, multiplier = np.zeros(system.nv), 0.0
        LAST["gmres_start_iterations"] = None
    LAST["gmres_iterations"] = iterations
    r = system.residual(u, pressure, multiplier)
    if initial_velocity is None and r <= _TOLERANCE:
        LAST["picard_steps"] = 0
        return u, pressure, history
    for _ in range(_PICARD_STEPS):
        u_next, pressure, multiplier = solve(A + system.oseen(u), load, _forcing(r))
        update = np.max(np.abs(u_next - u))/max(np.max(np.abs(u_next)), np.finfo(float).tiny)
        u = u_next
        r = system.residual(u, pressure, multiplier)
        history.append(r)
        if r <= _TOLERANCE or update < _PICARD_UPDATE:
            break
    LAST["picard_steps"] = len(history)
    slow = 0
    for _ in range(_NEWTON_STEPS):
        if r <= _TOLERANCE:
            break
        C = system.oseen(u)
        jacobian = A + C + system.newton_part(u) if INJECT["newton_part"] else A + C
        rhs = load + C @ u if INJECT["newton_part"] else load
        u, pressure, multiplier = solve(jacobian, rhs, _forcing(r))
        r_next = system.residual(u, pressure, multiplier)
        history.append(r_next)
        slow = slow + 1 if r_next > _STAGNATION[1]*r else 0
        r = r_next
        if slow >= _STAGNATION[0]:
            raise NavierStokesConvergenceError(
                f"Newton stagnated: {_STAGNATION[0]} consecutive steps each reduced the residual by less than "
                f"{_STAGNATION[1]} (last normalized residual {r:.3e})", history)
    if r > _TOLERANCE:
        raise NavierStokesConvergenceError(
            f"no convergence in {_PICARD_STEPS} Picard and {_NEWTON_STEPS} Newton steps (normalized residual "
            f"{r:.3e} > {_TOLERANCE:g}); a Reynolds-number continuation through initial_velocity may help", history)
    return u, pressure, history


def solve_navier_stokes_3d(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity=None, traction=None,
                           body_force_density=None, initial_velocity=None, element_order=2, solver="direct",
                           schur_complement=None) -> NavierStokes3DResult:
    """Steady incompressible Navier-Stokes flow on a Mesh3D (lifted to P2) or a QuadraticMesh3D, in SI.

    mass_density: rho >= 0 in kg/m^3, or {region: rho} (0 is Stokes flow).
    dynamic_viscosity, prescribed_velocity, traction, body_force_density, element_order: as in
        galerkin.stokes3d.solve_stokes_3d (traction is sigma n, the do-nothing condition of the convective form).
    initial_velocity: None (start from the Stokes solution) or an (N + E, 3) array at the P2 nodes, as
        NavierStokes3DResult.velocity (for example the solution at a lower Reynolds number); its values at
        prescribed components are replaced by the prescribed ones.
    solver: "direct" (sparse LU, the default; up to 300,000 unknowns) or "gmres" (right-preconditioned GMRES with a
        block upper-triangular preconditioner, a smoothed-aggregation V-cycle on the velocity block; up to 1,000,000
        unknowns; needs the optional PyAMG extra, galerkin[amg]). Every linear solve of "gmres" stops at a relative
        residual tied to the nonlinear one (inexact Newton); the nonlinear stopping rule is the same for both.
    schur_complement: with "gmres", the pressure Schur-complement approximation: "lsc" (least-squares commutator,
        the default when None) or "pressure_mass" (the pressure mass over the viscosity, which degrades as the
        Reynolds number grows). Refused with "direct".

    Returns a NavierStokes3DResult. Raises galerkin.navier_stokes.NavierStokesConvergenceError when Picard then
    Newton do not reach a normalized residual of 1e-10, or when a "gmres" linear solve does not reach its tolerance
    in 1,000 iterations (validated for Reynolds numbers up to about 100). Refuses what solve_stokes_3d refuses (direct
    solve), a negative mass density, an initial_velocity of the wrong shape, an unknown solver or Schur complement,
    and more unknowns than the solver's limit; raises galerkin's AMGUnavailableError for "gmres" without PyAMG.
    """
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity),
                        ("prescribed_velocity", prescribed_velocity), ("traction", traction),
                        ("body_force_density", body_force_density), ("initial_velocity", initial_velocity)):
        if not callable(value):
            refuse_text(name, value)
    if element_order != 2 or isinstance(element_order, (bool, np.bool_)):
        raise ValueError("element_order must be 2 (Taylor-Hood P2 velocity, P1 pressure): equal-order P1-P1 "
                         "fails the discrete inf-sup condition")
    if not isinstance(solver, str) or solver not in ("direct", "gmres"):
        raise ValueError(f"solver must be 'direct' or 'gmres', not {solver!r}")
    if schur_complement is not None:
        if solver == "direct":
            raise ValueError("schur_complement applies to solver='gmres' only")
        if not isinstance(schur_complement, str) or schur_complement not in _SCHUR:
            raise ValueError(f"schur_complement must be 'lsc' or 'pressure_mass', not {schur_complement!r}")
    mesh = common.quadratic(mesh, "solve_navier_stokes_3d")
    unknowns = 3*mesh.num_nodes + mesh.linear_mesh.num_nodes
    if solver == "direct" and unknowns > MAX_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the direct-solve limit of {MAX_UNKNOWNS}")
    if solver == "gmres" and unknowns > MAX_ITERATIVE_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the iterative-solve limit of "
                         f"{MAX_ITERATIVE_UNKNOWNS}")
    density = _density(mesh, mass_density)
    setup = common.Setup(mesh, dynamic_viscosity, prescribed_velocity, traction, body_force_density)
    system = _System(setup, density)
    krylov = None if solver == "direct" else _krylov.Krylov(system, schur_complement or "lsc")
    u, pressure, history = _iterate(system, initial_velocity, krylov)
    pressure = np.array(pressure)
    velocity, flow, shear, dissipation = common.summaries(system.problem, mesh, u, pressure)
    for array in (velocity, pressure, *shear.values()):
        array.setflags(write=False)
    return NavierStokes3DResult(mesh, velocity, mesh.edges, pressure, MappingProxyType(flow),
                                MappingProxyType(shear), dissipation, tuple(float(r) for r in history), len(history))
