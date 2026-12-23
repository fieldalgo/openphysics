# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady incompressible Navier-Stokes flow on Taylor-Hood (P2 velocity, P1 pressure) tetrahedra, or on
stabilised equal-order P1/P1 tetrahedra.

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
Every linear system (non-symmetric) is solved by sparse LU, refused above 300,000 unknowns.

``element_order=1`` solves on a Mesh3D with linear velocity and pressure, stabilised by SUPG, PSPG and grad-div
(LSIC) with element parameters from the centroid velocity (galerkin._navier_stokes3d_p1): Picard then Newton with
the parameters frozen, at most 40 Newton steps, the same stopping rule; solver="gmres" uses a block preconditioner
with the PSPG pressure block (galerkin._navier_stokes3d_p1_krylov). ``section_flow_rate`` gives the flow rate
through an interior plane of either element, ``flow_rate_spread`` how much it varies along an axis. See
docs/packages/galerkin/navier_stokes3d.md.
"""
import warnings
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _navier_stokes3d_common as ns_common
from . import _navier_stokes3d_krylov as _krylov
from . import _navier_stokes3d_p1 as p1
from . import _navier_stokes3d_p1_krylov as p1_krylov
from . import _stokes3d_common as common
from ._public import ResultSurface, refuse_text
from .mesh3d import Mesh3D
from .navier_stokes import NavierStokesConvergenceError
from .quadratic_mesh3d import TET10_EDGES, QuadraticMesh3D

__all__ = ["NavierStokes3DResult", "flow_rate_spread", "section_flow_rate", "solve_navier_stokes_3d"]

MAX_UNKNOWNS = 300_000
MAX_ITERATIVE_UNKNOWNS = 1_000_000
_PICARD_STEPS = 5               # at most; Picard stops earlier once the update is below _PICARD_UPDATE
_PICARD_UPDATE = 1e-2           # relative (max norm) velocity update that ends the Picard phase
_NEWTON_STEPS = 25              # at most
_P1_NEWTON_STEPS = 40           # at most, element_order=1 (the parameters are frozen: not quadratic)
_TOLERANCE = 1e-10              # normalized residual
_STAGNATION = (5, 0.9)          # this many consecutive Newton steps each reducing the residual by less than this
_START_FORCING = 1e-8        # relative residual of the iterative Stokes start
_SCHUR = ("lsc", "pressure_mass")
#: the flow-rate spread (a fraction) above which flow_rate_spread warns; None: no warning. The value is fixed by the
#: calibration rule registered for it: the coarsest square-duct mesh whose element_order=1 flow rate is within 1 % of
#: the series sets it, its spread rounded up to two significant digits (no value if that spread is above 5 %)
FLOW_RATE_SPREAD_WARNING = None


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

    With element_order=1, ``mesh`` is the linear Mesh3D, velocity (N, 3) and pressure (N,) are at its vertices,
    edges is empty (0, 2), and the flow rates, wall shear stress (first order) and dissipation are those of the
    P1 fields.
    """

    mesh: Mesh3D | QuadraticMesh3D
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
            advice = _krylov.stall_advice(system.problem.mesh, "use solver=\"direct\" or raise the Reynolds number "
                                                                "gradually through initial_velocity")
            raise NavierStokesConvergenceError(
                f"the iterative linear solve did not converge: {exc}; {advice}", history) from exc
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
    dynamic_viscosity, prescribed_velocity, traction, body_force_density: as in
        galerkin.stokes3d.solve_stokes_3d (traction is sigma n, the do-nothing condition of the convective form).
    element_order: 2 (the default) is Taylor-Hood, P2 velocity and P1 pressure, as in solve_stokes_3d. 1 is
        equal-order P1 velocity and P1 pressure on the vertices of a Mesh3D (a QuadraticMesh3D is refused),
        stabilised by SUPG, PSPG and grad-div (LSIC) terms with element parameters from the centroid velocity;
        about 8 times fewer unknowns on the same mesh. Its forces and wall shear stress are
        first order in the mesh size, mass is not conserved element by element (see section_flow_rate), and
        tetrahedra with four vertices on the fully prescribed boundary are accepted.
    initial_velocity: None (start from the Stokes solution) or an (N + E, 3) array at the P2 nodes, as
        NavierStokes3DResult.velocity (for example the solution at a lower Reynolds number); its values at
        prescribed components are replaced by the prescribed ones. With element_order=1 an (N, 3) array at the
        vertices.
    solver: "direct" (sparse LU, the default; up to 300,000 unknowns) or "gmres" (right-preconditioned GMRES with a
        block upper-triangular preconditioner, a smoothed-aggregation V-cycle on the velocity block; up to 1,000,000
        unknowns; needs the optional PyAMG extra, galerkin[amg]). Every linear solve of "gmres" stops at a relative
        residual tied to the nonlinear one (inexact Newton); the nonlinear stopping rule is the same for both. With
        element_order=1 the pressure block of the preconditioner is the PSPG pressure block plus the lumped pressure
        mass weighted by 1/(mu + rho tau_C), by sparse LU.
    schur_complement: with "gmres", the pressure Schur-complement approximation: "lsc" (least-squares commutator,
        the default when None) or "pressure_mass" (the pressure mass over the viscosity, which degrades as the
        Reynolds number grows). Refused with "direct" and with element_order=1.

    Returns a NavierStokes3DResult. Raises galerkin.navier_stokes.NavierStokesConvergenceError when Picard then
    Newton do not reach a normalized residual of 1e-10, or when a "gmres" linear solve does not reach its tolerance
    in 1,000 iterations (validated for Reynolds numbers up to about 100). Refuses what solve_stokes_3d refuses (direct
    solve), a negative mass density, an initial_velocity of the wrong shape, an unknown solver or Schur complement,
    and more unknowns than the solver's limit; raises galerkin's AMGUnavailableError for "gmres" without PyAMG.
    With element_order=1 a QuadraticMesh3D is refused.
    """
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity),
                        ("prescribed_velocity", prescribed_velocity), ("traction", traction),
                        ("body_force_density", body_force_density), ("initial_velocity", initial_velocity)):
        if not callable(value):
            refuse_text(name, value)
    if isinstance(element_order, (bool, np.bool_)) or element_order not in (1, 2):
        raise ValueError("element_order must be 2 (Taylor-Hood P2 velocity, P1 pressure) or 1 (equal-order P1/P1 "
                         "stabilised by SUPG, PSPG and grad-div)")
    if not isinstance(solver, str) or solver not in ("direct", "gmres"):
        raise ValueError(f"solver must be 'direct' or 'gmres', not {solver!r}")
    if schur_complement is not None:
        if element_order == 1:
            raise ValueError("schur_complement applies to element_order=2 only: the stabilised P1/P1 element's "
                             "Schur-complement approximation is fixed")
        if solver == "direct":
            raise ValueError("schur_complement applies to solver='gmres' only")
        if not isinstance(schur_complement, str) or schur_complement not in _SCHUR:
            raise ValueError(f"schur_complement must be 'lsc' or 'pressure_mass', not {schur_complement!r}")
    if element_order == 1:
        return _solve_p1(mesh, mass_density, dynamic_viscosity, prescribed_velocity, traction, body_force_density,
                         initial_velocity, solver)
    mesh = common.quadratic(mesh, "solve_navier_stokes_3d")
    unknowns = 3*mesh.num_nodes + mesh.linear_mesh.num_nodes
    if solver == "direct" and unknowns > MAX_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the direct-solve limit of {MAX_UNKNOWNS}")
    if solver == "gmres" and unknowns > MAX_ITERATIVE_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the iterative-solve limit of "
                         f"{MAX_ITERATIVE_UNKNOWNS}")
    density = ns_common.density(mesh, mass_density)
    setup = common.Setup(mesh, dynamic_viscosity, prescribed_velocity, traction, body_force_density)
    system = ns_common.System(setup, density)
    krylov = None if solver == "direct" else _krylov.Krylov(system, schur_complement or "lsc")
    u, pressure, history = _iterate(system, initial_velocity, krylov)
    pressure = np.array(pressure)
    velocity, flow, shear, dissipation = common.summaries(system.problem, mesh, u, pressure)
    for array in (velocity, pressure, *shear.values()):
        array.setflags(write=False)
    return NavierStokes3DResult(mesh, velocity, mesh.edges, pressure, MappingProxyType(flow),
                                MappingProxyType(shear), dissipation, tuple(float(r) for r in history), len(history))


def _solve_p1(mesh, mass_density, dynamic_viscosity, prescribed_velocity, traction, body_force_density,
              initial_velocity, solver):
    """solve_navier_stokes_3d with element_order=1 (stabilised P1/P1, direct solves)."""
    if isinstance(mesh, QuadraticMesh3D):
        raise ValueError("element_order=1 takes a galerkin.Mesh3D (linear tetrahedra); a QuadraticMesh3D is for "
                         "element_order=2 (Taylor-Hood)")
    if not isinstance(mesh, Mesh3D):
        raise TypeError("solve_navier_stokes_3d takes a galerkin.Mesh3D or a galerkin.QuadraticMesh3D")
    unknowns = 4*mesh.num_nodes
    if solver == "direct" and unknowns > MAX_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the direct-solve limit of {MAX_UNKNOWNS}")
    if solver == "gmres" and unknowns > MAX_ITERATIVE_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the iterative-solve limit of "
                         f"{MAX_ITERATIVE_UNKNOWNS}")
    density = p1.density(mesh, mass_density)
    setup = p1.Setup(mesh, dynamic_viscosity, prescribed_velocity, traction, body_force_density)
    system = p1.System(setup, density)
    krylov = None if solver == "direct" else p1_krylov.Krylov(system)
    LAST.clear()
    x, _, history = p1.iterate(system, initial_velocity, picard_steps=_PICARD_STEPS, picard_update=_PICARD_UPDATE,
                               newton_steps=_P1_NEWTON_STEPS, tolerance=_TOLERANCE, stagnation=_STAGNATION,
                               last=LAST, krylov=krylov, forcing=_forcing, start_forcing=_START_FORCING)
    fields = x.reshape(-1, 4)
    velocity, pressure = np.array(fields[:, :3]), np.array(fields[:, 3])
    flow, shear, dissipation = p1.summaries(setup.problem, velocity, pressure)
    edges = np.zeros((0, 2), dtype=int)
    for array in (velocity, pressure, edges, *shear.values()):
        array.setflags(write=False)
    return NavierStokes3DResult(mesh, velocity, edges, pressure, MappingProxyType(flow), MappingProxyType(shear),
                                dissipation, tuple(float(r) for r in history), len(history))


def _tet10_values(bary):
    """P2 values (P, 10) at barycentric points (P, 4): vertices, then the edges of TET10_EDGES."""
    start, end = TET10_EDGES.T
    return np.column_stack((bary*(2*bary - 1), 4*bary[:, start]*bary[:, end]))


def _cut_triangles(d):
    """The plane d = 0 through tetrahedra with signed vertex distances d (T, 4): for each cut tetrahedron, the
    triangles of its section as barycentric vertices. Returns (owner (K,), bary (K, 3, 4)). Vertices with d = 0
    count on the side d >= 0, so a face lying in the plane belongs to the tetrahedron on its side d < 0 only."""
    negative = d < 0
    count = negative.sum(axis=1)
    owners, triangles = [], []

    def point(rows, a, b):
        da, db = d[rows, a], d[rows, b]
        s = da/(da - db)
        bary = np.zeros((len(rows), 4))
        np.add.at(bary, (np.arange(len(rows)), a), 1 - s)
        np.add.at(bary, (np.arange(len(rows)), b), s)
        return bary

    for k in (1, 3):
        rows = np.flatnonzero(count == k)
        if not len(rows):
            continue
        lone_side = negative[rows] if k == 1 else ~negative[rows]
        order = np.argsort(~lone_side, axis=1, kind="stable")          # the lone vertex first
        lone = order[:, 0]
        corners = [point(rows, lone, order[:, j]) for j in (1, 2, 3)]
        owners.append(rows)
        triangles.append(np.stack(corners, axis=1))
    rows = np.flatnonzero(count == 2)
    if len(rows):
        order = np.argsort(~negative[rows], axis=1, kind="stable")       # the two d < 0 first
        a, b, c, e = order.T
        ac, ae, be, bc = point(rows, a, c), point(rows, a, e), point(rows, b, e), point(rows, b, c)
        owners += [rows, rows]
        triangles += [np.stack([ac, ae, be], axis=1), np.stack([ac, be, bc], axis=1)]
    if not owners:
        return np.zeros(0, dtype=int), np.zeros((0, 3, 4))
    return np.concatenate(owners), np.concatenate(triangles)


def section_flow_rate(result, axis, *, offset):
    """The volumetric flow rate (m^3/s) of a 3D flow result through the plane x[axis] = offset, positive along +axis.

    result: a NavierStokes3DResult (either element order) or a galerkin.stokes3d.Stokes3DResult.
    axis: 0, 1 or 2 (x, y or z).
    offset: the plane's coordinate in m, strictly between the smallest and largest coordinate of the mesh's
        vertices along axis.

    The velocity is integrated exactly over the plane's section of every tetrahedron (a triangle or a
    quadrilateral): linear velocity by the triangles' edge-midpoint rule, which is exact for degree 2 and so also
    for the quadratic Taylor-Hood velocity. A face lying in the plane is counted once. For element_order=1 the
    interior sections show the mass that the stabilised element does not conserve.
    """
    refuse_text("offset", offset)
    mesh = getattr(result, "mesh", None)
    if isinstance(mesh, QuadraticMesh3D):
        linear, nodes_of = mesh.linear_mesh, mesh.tets
    elif isinstance(mesh, Mesh3D):
        linear, nodes_of = mesh, mesh.tets
    else:
        raise TypeError("section_flow_rate takes a 3D flow result whose mesh is a galerkin.Mesh3D or "
                        "QuadraticMesh3D (NavierStokes3DResult, Stokes3DResult)")
    velocity = np.asarray(result.velocity, dtype=float)
    if velocity.shape != (mesh.num_nodes, 3):
        raise ValueError(f"the result's velocity must be ({mesh.num_nodes}, 3) at the nodes of its mesh")
    if isinstance(axis, (bool, np.bool_)) or not isinstance(axis, (int, np.integer)) or axis not in (0, 1, 2):
        raise ValueError(f"axis must be 0, 1 or 2 (x, y or z), not {axis!r}")
    if isinstance(offset, (bool, np.bool_)) or not isinstance(offset, (int, float, np.integer, np.floating)):
        raise ValueError(f"offset must be a finite number in m, not {offset!r}")
    offset = float(offset)
    coordinate = linear.nodes[:, axis]
    low, high = float(coordinate.min()), float(coordinate.max())
    if not np.isfinite(offset) or not low < offset < high:
        raise ValueError(f"offset {offset!r} must lie strictly inside the mesh along axis {axis}: ({low!r}, {high!r})")
    owner, bary = _cut_triangles(coordinate[linear.tets] - offset)
    if not len(owner):
        return 0.0
    corners = np.einsum("kvc,kcd->kvd", bary, linear.nodes[linear.tets[owner]])           # (K, 3, 3)
    area = np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1)/2
    midpoints = (bary[:, [0, 1, 2]] + bary[:, [1, 2, 0]])/2                                 # (K, 3, 4)
    local = velocity[nodes_of[owner], axis]                                                 # (K, 4) or (K, 10)
    flat = midpoints.reshape(-1, 4)
    values = flat if isinstance(mesh, Mesh3D) else _tet10_values(flat)
    normal_velocity = np.einsum("kqn,kn->kq", values.reshape(len(owner), 3, -1), local)
    return float(np.sum(area*normal_velocity.mean(axis=1)))


def flow_rate_spread(result, axis, *, section_count=21):
    """The spread (max Q - min Q) / max |Q| of the flow rates Q_k = section_flow_rate(result, axis, offset=x_k) through
    ``section_count`` planes equally spaced along axis, x_k = a + (k + 1/2)(b - a)/section_count (k = 0 .. section_count - 1), a and
    b the smallest and largest coordinate of the mesh's vertices along axis.

    In a flow that enters and leaves through the ends of a channel along axis every section carries the same flow
    rate, so the spread measures the mass the discrete field loses inside the domain (element_order=1 does not
    conserve mass element by element). result and axis are as in section_flow_rate; section_count is an int >= 2.
    Refuses a flow whose sections all carry zero flow rate (an enclosed flow, for example). Warns (UserWarning) when
    the spread is above FLOW_RATE_SPREAD_WARNING, when that is set.
    """
    if isinstance(section_count, (bool, np.bool_)) or not isinstance(section_count, (int, np.integer)) \
            or section_count < 2:
        raise ValueError(f"section_count must be an int >= 2, not {section_count!r}")
    mesh = getattr(result, "mesh", None)
    if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
        raise TypeError("flow_rate_spread takes a 3D flow result whose mesh is a galerkin.Mesh3D or "
                        "QuadraticMesh3D (NavierStokes3DResult, Stokes3DResult)")
    if isinstance(axis, (bool, np.bool_)) or not isinstance(axis, (int, np.integer)) or axis not in (0, 1, 2):
        raise ValueError(f"axis must be 0, 1 or 2 (x, y or z), not {axis!r}")
    linear = mesh.linear_mesh if isinstance(mesh, QuadraticMesh3D) else mesh
    low, high = float(linear.nodes[:, axis].min()), float(linear.nodes[:, axis].max())
    flows = np.array([section_flow_rate(result, axis, offset=low + (k + 0.5)*(high - low)/section_count)
                      for k in range(int(section_count))])
    largest = float(np.max(np.abs(flows)))
    if largest == 0.0:
        raise ValueError(f"every section along axis {axis} carries zero flow rate: the spread is undefined")
    spread = float((flows.max() - flows.min())/largest)
    if FLOW_RATE_SPREAD_WARNING is not None and spread > FLOW_RATE_SPREAD_WARNING:
        warnings.warn(f"the flow rate varies by {spread:.1%} between sections along axis {axis}: the field loses mass "
                      "through the domain; refine the mesh or use element_order=2", UserWarning, stacklevel=2)
    return spread
