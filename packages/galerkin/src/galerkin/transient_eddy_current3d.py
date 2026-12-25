# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D transient (time-domain) eddy currents (A*) on lowest-order Nedelec tetrahedra.

Internal module, consistent units (SI here: metres, siemens per metre, volts, amperes, seconds), like the 3D
time-harmonic engine galerkin.eddy_current3d: not part of galerkin's public API. See
docs/packages/galerkin/transient_eddy_current_3d.md.

Equation, for the modified vector potential A (E = -dA/dt - sum_k V_k grad phi0_k):

    curl(nu curl A) + sigma dA/dt = -sigma sum_k V_k(t) grad phi0_k + sum_c I_c(t) w_c,     nu = 1/(mu0 mu_r)

- phi0_k is the unit-voltage DC potential of solid conductor k between its terminal faces on flux walls
  (galerkin.magnetostatics3d.conduction_current_density); V_k its terminal voltage; its current is the variationally
  consistent I_k = -int sigma E . grad phi0_k. Each conductor is driven by V_k(t) (``conductor_voltage``; the
  default is 0 V, shorted through its walls) or by I_k(t) (``conductor_current``; V_k is then an unknown).
- w_c is the divergence-free current density per ampere of stranded coil c (sigma = 0 in its region), its flux
  linkage lambda_c = int w_c . A and terminal voltage V_c = R_c I_c + d lambda_c/dt. Each coil is driven by I_c(t)
  (``coil_current``; the default is 0 A, open) or by V_c(t) with R_c > 0 (``coil_voltage``; I_c is an unknown).
- Flux walls carry n x A = n x A_wall(x, t) (``wall_vector_potential(points, t) -> (P, 3)``, or zero); every other
  exterior face is natural (n x H = 0).
- Gauge: the tree-cotree gauge of galerkin.eddy_current3d, with the conducting tetrahedra's edges joined into super
  nodes, so the tree runs through air only and every conductor edge is an unknown (sigma M / dt removes the gradient
  kernel there). The step matrix K + c M_sigma on the cotree is symmetric positive definite; the driven circuits
  border it with one row and column each. A coil through a hole of the mesh is refused (_mesh_holes3d).

Time integration on a uniform grid from rest (A = 0 at time[0]; sources and wall values act from the first step):
backward Euler, or BDF2 (3 A^{n+1} - 4 A^n + A^{n-1}) / (2 dt) after ``backward_euler_steps`` backward-Euler steps
(the default: BDF2 after one, as galerkin.transient_eddy_current; 2 for a current step from rest, so that
BDF2's first difference does not span the jump at t = 0+). dA/dt in E, the currents, the loss and the coil voltages
is the scheme's own difference quotient. The work of the sources, ``source_work``, is the running sum over steps and
ports of 1/2 (I_{k-1} + I_k) (psi_k - psi_{k-1}), psi the scheme's own integral of the port voltage (its step
coefficients applied to psi): V_k dt on a backward-Euler step, the flux-linkage increment plus the resistive part for
a coil; second order under BDF2, and exact for the jump of a linear inductance. Each distinct step coefficient is
factorized once (sparse LU; from a certain mesh size on, a larger one with driven circuits, in the nested-dissection order
of core.dissection), and only the current one is held. The gradients in the conductors, which K does not see, are
checked by themselves after every step and solved for by themselves where the step's solve lost them
(_conductor_gradients). Displacement current is absent; sigma and mu_r are real,
linear and constant per tetrahedron. NumPy and SciPy only.
"""
from __future__ import annotations

import dataclasses
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, cg, splu

from . import _conductor_gradients
from . import _magnetostatics3d_common as _common
from . import _mesh_holes3d, _return_path
from ._coincident_faces3d import warn_coincident_boundary_faces
from ._magnetostatics3d_common import check_driven_metal as _check_driven_metal
from ._magnetostatics3d_common import curls as _curls
from ._magnetostatics3d_common import current_load as _load
from ._magnetostatics3d_common import gauge as _gauge
from ._magnetostatics3d_common import region_mask as _region_mask
from ._magnetostatics3d_common import reluctivity as _nu
from ._magnetostatics3d_common import wall_faces as _wall_faces
from ._pivot_check import clearly_regular as _clearly_regular
from .core.backend import is_live
from .core.checks import real_array, uniform_step
from .core.dissection import OrderedFactor, backward_error, cross_section, dissected_factor, nested_dissection
from .core.solve import factored
from .core.spaces import EdgeSpace3D
from .core.tets import tet_gradients
from .eddy_current3d import Conductor, StrandedCoil
from .edge3d import assemble_curlcurl_3d, assemble_edge_mass_3d
from .magnetostatics3d import compatibility_residual, conduction_current_density
from .mesh3d import Mesh3D

__all__ = ["TransientEddyCurrent3DConvergenceError", "TransientEddyCurrent3DResult",
           "solve_transient_eddy_current_3d"]

_SCHEMES = ("bdf2", "backward_euler")

#: A step matrix is factored in a nested-dissection order when the mesh has at least this many layers of
#: unknown edges and this many couplings in a section (``core.dissection.cross_section``). Below, making the order
#: takes longer than it saves. Set on 20 meshes and judged on 14 others, flat, long and graded cells among them: none
#: above lost time, and none below would have gained 0.4 s in one factorization.
DISSECTION_LAYERS, DISSECTION_COUPLINGS = 14, 10500

#: So many first steps with a coefficient of their own, the backward-Euler ones before BDF2, are solved with BDF2's factor instead of
#: one of their own on such a mesh. One takes about 20 solves with it, a factorization the time of 30 (13,000 unknowns) to 200 (230,000).
STEPS_WITHOUT_FACTOR = 2
#: The limits with circuit rows: layers and unknowns. On smaller meshes and thinner plates partial pivoting, whose fill
#: then varies severalfold between similar meshes, was at times faster than the dissected factor with its checks.
CIRCUIT_LAYERS, CIRCUIT_UNKNOWNS = 20, 12000


def _same(a, b):
    """Whether two CSC matrices store the same entries and values."""
    return all(np.array_equal(getattr(a, part), getattr(b, part)) for part in ("indptr", "indices", "data"))


def _off(matrix, x, b):
    """The backward error of ``matrix x = b`` in the 2-norm."""
    size = np.linalg.norm(abs(matrix) @ np.abs(x)) + np.linalg.norm(b)
    return np.linalg.norm(b - matrix @ x)/size if size else 0.0


class _Neighbour:
    """Solves with the symmetric positive definite ``matrix`` ``K + c M`` by conjugate gradients, with the factor ``lu`` of the matrix
    ``other`` of a later step, ``K + 1.5 c M``, as the preconditioner. On any mesh and for any conductivity the eigenvalues lie between
    2/3 and 1, so that each iteration takes a digit. The backward error is at most twice that of ``other`` with its factor;
    otherwise ``factorized()`` makes the matrix's own."""

    def __init__(self, matrix, other, lu, factorized):
        self.matrix, self.other, self.lu, self.factorized, self.own = matrix, other, lu, factorized, None

    def solve(self, b):
        if self.own is None:
            x, inverse = np.zeros(len(b)), LinearOperator(self.matrix.shape, self.lu.solve, dtype=float)
            for _ in range(2):                                  # the second time from the residual, as a refinement
                x = x + cg(self.matrix, b - self.matrix @ x, rtol=1e-8, atol=0.0, maxiter=40, M=inverse)[0]
            if _off(self.matrix, x, b) <= 2*_off(self.other, self.lu.solve(b), b):
                return x
            self.lu = self.other = inverse = None               # at most one factor is held
            self.own = self.factorized()
        return self.own.solve(b)


def _dissects(matrix, points, circuit=False):
    if circuit and matrix.shape[0] < CIRCUIT_UNKNOWNS:
        return False
    layers, couplings = cross_section(matrix, points)
    return layers >= (CIRCUIT_LAYERS if circuit else DISSECTION_LAYERS) and couplings >= DISSECTION_COUPLINGS


class _BorderScaled:
    """The factor of a matrix from that of the matrix with its circuit rows and columns scaled."""

    def __init__(self, lu, rows, columns):
        self.lu, self.rows, self.columns = lu, rows, columns

    def solve(self, b):
        return self.columns * self.lu.solve(self.rows * b)


def _border_scales(system, edges):
    """(row, column) scales that bring the entries by which the circuit unknowns, those after the first ``edges``, couple
    to the edges to the size of the edge block's diagonal, or their own diagonal entries if those would grow larger. In
    SI units a coil's resistance can lie many decades from an edge's entry, which the checks of a factor would take for a
    singular system."""
    diagonal = np.abs(system.diagonal())
    size = np.max(diagonal[:edges], initial=0.0)
    scales = []
    for part in (system.tocsr()[edges:, :edges], system[:edges, edges:].T):
        largest = abs(part).max(axis=1).toarray().ravel()
        scales.append(size / np.where(largest > 0, largest, size))
    grown = diagonal[edges:] * scales[0] * scales[1]
    less = np.sqrt(size / np.maximum(grown, size))
    return [np.append(np.ones(edges), scale * less) for scale in scales]


def _circuit_factor(system, edges, order):
    """The LU, in ``order``, of a step or Newton matrix whose first ``edges`` unknowns are edges and the others circuit
    unknowns, with its diagonal as the pivots; None when the system is nearly singular, a pivot is at rounding level or a
    check solve has a backward error above 1e-10.

    The edge block S is positive definite, and what a circuit row keeps once the edges are eliminated is positive: a
    coil's resistance and c b^T S^-1 b add up, and a conductor's G - c d^T M S^-1 M d is positive because S holds c M. So
    no pivot needs to be exchanged."""
    scales = _border_scales(system, edges)
    system = (sp.diags(scales[0]) @ system @ sp.diags(scales[1])).tocsc()
    try:
        lu = OrderedFactor(factored(splu, system[order][:, order].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.0,
                                    options={"SymmetricMode": True}), order)
    except RuntimeError:
        return None
    if not _clearly_regular(system, lu) or backward_error(system, lu) > 1e-10:
        return None
    return _BorderScaled(lu, *scales)


#: test hooks for the registered injection checks (never set outside tests)
INJECT = {"mass": 1.0, "bdf2": 1.5, "current_sign": 1.0, "resistance": 1.0, "wall_time": True, "merge": True,
          "secant_tangent": False, "nonlinear_mass": 1.0, "linear_energy": False, "coil_term": 1.0,
          "start_steps": True, "work_current": "trapezoid", "work_voltage": "scheme",
          "hx_gradient": True, "hx_schur_sign": 1.0, "hx_projection": True}

#: saturable iron: Newton also stops when the free residual is at most this (the round-off floor; see the docs)
NEWTON_FLOOR = 1e-13
#: diagnostics for the registered check N5b (never set outside tests): after a step stopped by the floor clause,
#: this many further full Newton iterates are taken and the largest relative change of B is recorded
POST_STOP_ITERATIONS = 0


@dataclass(frozen=True, eq=False)
class TransientEddyCurrent3DResult:
    """A 3D transient eddy-current solve; index 0 of every series is the rest state at time[0].

    time (S+1,) s; vector_potential (S+1, E) edge dofs of A in Wb; magnetic_flux_density (S+1, T, 3) T per
    tetrahedron; electric_field (S+1, E) edge dofs of E in V; conductor_voltage, conductor_current (S+1, n) V and A
    of the solid conductors; coil_current, coil_voltage (S+1, m) A and V of the stranded coils; joule_power (S+1,) W,
    int sigma |E|^2 plus sum R_c I_c^2; magnetic_energy (S+1,) J, 1/2 int nu |B|^2; source_work (S+1,) J, the work of
    the conductor and coil sources from rest (see the module docstring). potentials (N, n) the unit DC
    potentials, coil_load (E, m) the coil loads b_c, conductance (E, E) the sigma edge mass and stiffness K (for
    post-processing). Arrays are read-only.
    """

    mesh: Mesh3D
    space: EdgeSpace3D
    gauge: object
    time: np.ndarray
    vector_potential: np.ndarray
    magnetic_flux_density: np.ndarray
    electric_field: np.ndarray
    conductor_voltage: np.ndarray
    conductor_current: np.ndarray
    coil_current: np.ndarray
    coil_voltage: np.ndarray
    joule_power: np.ndarray
    magnetic_energy: np.ndarray
    potentials: np.ndarray
    coil_load: np.ndarray
    conductance: sp.csr_array
    stiffness: sp.csr_array
    time_integration: str
    source_work: np.ndarray
    backward_euler_steps: int
    magnetic_coenergy: np.ndarray | None = None
    newton_iterations: np.ndarray | None = None
    newton_stop: np.ndarray | None = None
    post_stop_change: np.ndarray | None = None
    solver_info: dict | None = None


# -- inputs --------------------------------------------------------------------------------------------------------

def refuse_text_value(name, value):
    if isinstance(value, (str, bytes)):
        raise TypeError(f"{name} must be a number, not text ({value!r})")


def _times(time):
    refuse_text_value("time", time)
    if is_live(time):
        raise TypeError("time: galerkin.transient_eddy_current3d takes NumPy values only")
    t = np.array(time, dtype=float)
    if t.ndim != 1 or len(t) < 2 or not np.all(np.isfinite(t)):
        raise ValueError("time must be a finite 1D array of at least two instants (s)")
    if np.any(np.diff(t) <= 0):
        raise ValueError("time must be strictly increasing")
    return t, uniform_step(t)


def scheme_name(value):
    if not isinstance(value, str) or value not in _SCHEMES:
        raise ValueError(f"time_integration must be one of {_SCHEMES}, not {value!r}")
    return value


def _signal(value, name):
    """A source of time: a finite real number (constant) or a callback t -> number."""
    if callable(value):
        def at(t):
            out = value(t)
            if is_live(out) or isinstance(out, (str, bytes, bool, np.bool_)) or np.ndim(out) != 0 \
                    or np.asarray(out).dtype.kind not in "iuf" or not np.isfinite(out):
                raise ValueError(f"{name} must return a finite real number at t = {t:.6g} s")
            return float(out)
        return at
    refuse_text_value(name, value)
    if is_live(value) or isinstance(value, (bool, np.bool_)) or np.ndim(value) != 0 \
            or np.asarray(value).dtype.kind not in "iuf" or not np.isfinite(value):
        raise ValueError(f"{name} must be a finite real number or a callback t -> number")
    constant = float(value)
    return lambda t: constant


def _drives(count, current, voltage, what, current_name, voltage_name, default):
    """Per port (kind, signal): kind 'current' or 'voltage'; ports not named take ``default`` at zero."""
    for label, data in ((current_name, current), (voltage_name, voltage)):
        if data is None:
            continue
        if not isinstance(data, Mapping):
            raise TypeError(f"{label} must map {what} indices (0 to {count - 1}) to numbers or callbacks t -> number")
        bad = [k for k in data if isinstance(k, bool) or not isinstance(k, (int, np.integer)) or not 0 <= k < count]
        if bad:
            raise ValueError(f"{label} names unknown {what} indices {bad} (there are {count})")
    both = sorted(set(current or {}) & set(voltage or {}))
    if both:
        raise ValueError(f"{what}s {both} are given both a current and a voltage")
    out = []
    for k in range(count):
        if voltage is not None and k in voltage:
            out.append(("voltage", _signal(voltage[k], f"{voltage_name}[{k}]")))
        elif current is not None and k in current:
            out.append(("current", _signal(current[k], f"{current_name}[{k}]")))
        else:
            out.append((default, _signal(0.0, what)))
    return out


def checked_conductivity(mesh, value):
    if isinstance(value, Mapping):
        raise TypeError("electrical_conductivity: a scalar or a per-tetrahedron array "
                        "(galerkin.eddy_current3d.region_conductivity builds one from region names)")
    refuse_text_value("electrical_conductivity", value)
    sigma = real_array(value, "electrical_conductivity")
    if sigma.ndim == 0:
        sigma = np.full(mesh.num_tets, float(sigma))
    if sigma.shape != (mesh.num_tets,):
        raise ValueError(f"electrical_conductivity must be a scalar or shape ({mesh.num_tets},), got {sigma.shape}")
    if not np.all(np.isfinite(sigma)) or np.any(sigma < 0):
        raise ValueError("electrical_conductivity must be finite and >= 0")
    return sigma


def wall_dof_values(space, edges, field, t):
    """Line integrals of field(points, t) along the given edges (6-point Gauss)."""
    p = space.mesh.nodes
    lo, hi = p[space.edges[edges, 0]], p[space.edges[edges, 1]]
    dofs = np.zeros(len(edges))
    x, wq = np.polynomial.legendre.leggauss(6)
    for ti, wi in zip(0.5 * (x + 1.0), wq):
        F = np.asarray(field(lo + ti * (hi - lo), t))
        if F.shape != lo.shape or np.iscomplexobj(F) or not np.all(np.isfinite(F)):
            raise ValueError(f"wall_vector_potential must return finite real values of shape (P, 3) at t = {t:.6g} s")
        dofs += 0.5 * wi * np.einsum("ed,ed->e", F.astype(float), hi - lo)
    return dofs


# -- the solve -----------------------------------------------------------------------------------------------------

def _start_steps(value, steps):
    if isinstance(value, bool) or not isinstance(value, (int, np.integer)):
        raise TypeError(f"backward_euler_steps must be an integer, not {value!r}")
    if not 1 <= value <= steps:
        raise ValueError(f"backward_euler_steps must be between 1 and the number of steps ({steps}), not {value}")
    return int(value)


def _steps(t, dt, scheme, backward_euler_steps=1):
    """Per step: (coefficient c, weights (w1, w2) of A^n, A^{n-1}) so that dA/dt ~ c A^{n+1} - (w1 A^n + w2 A^{n-1})."""
    start = backward_euler_steps if INJECT["start_steps"] else 1
    out = []
    for k in range(1, len(t)):
        if scheme == "backward_euler" or k <= start:
            out.append((1.0 / dt, (1.0 / dt, 0.0)))
        else:
            out.append((INJECT["bdf2"] / dt, (2.0 / dt, -0.5 / dt)))
    return out


_SOLVERS = ("direct", "hx-pcg")
_FALLBACKS = ("auto", "direct", "raise")
#: the direct solve's peak memory in GiB, about DIRECT_MEMORY[0] * N^DIRECT_MEMORY[1] for N cotree unknowns: the fit
#: to the one-factorization ladder of a conducting cube in a box (n = 16-36); other geometries fill differently
DIRECT_MEMORY = (2.88e-6, 1.20)


class TransientEddyCurrent3DConvergenceError(RuntimeError):
    """solver="hx-pcg": a step solve was not accepted and the run was not solved directly instead (fallback "raise",
    or "auto" with the direct solve's estimated memory above the memory available)."""


#: cgroup limits at or above this are "no limit" (cgroup v1 writes a huge number for it)
_NO_LIMIT = 2 ** 60


def _read_text(path):
    """The stripped text of a file, or None if it cannot be read (the memory probes read through this)."""
    try:
        with open(path, encoding="ascii") as f:
            return f.read().strip()
    except (OSError, UnicodeDecodeError):
        return None


def _cgroup_dirs():
    """The cgroup directories whose memory limits bind this process, innermost first, from /proc/self/cgroup:
    (v2 dirs, v1 memory dirs). Each list runs from the process's own group up to the mount's root; a nested group
    (a systemd slice, a batch job, a container) is limited by every ancestor. The roots alone without the file."""
    v2, v1 = [], []
    own = _read_text("/proc/self/cgroup")
    for line in (own.splitlines() if own else []):
        parts = line.split(":", 2)
        if len(parts) != 3:
            continue
        hierarchy, controllers, path = parts
        if hierarchy == "0" and controllers == "":
            root, out = "/sys/fs/cgroup", v2
        elif "memory" in controllers.split(","):
            root, out = "/sys/fs/cgroup/memory", v1
        else:
            continue
        rel = path.strip("/")
        steps = rel.split("/") if rel else []
        for k in range(len(steps), -1, -1):
            out.append("/".join([root] + steps[:k]))
    return (v2 or ["/sys/fs/cgroup"]), (v1 or ["/sys/fs/cgroup/memory"])


def _available_memory():
    """Bytes available to this process: the smallest of Linux MemAvailable and the room left under every cgroup v2
    (memory.max - memory.current) or v1 (memory.limit_in_bytes - memory.usage_in_bytes) limit of the process's group
    and its ancestors (/proc/self/cgroup); None if none of them can be read (then fallback="auto" re-solves
    directly)."""
    found = []
    meminfo = _read_text("/proc/meminfo")
    if meminfo:
        for line in meminfo.splitlines():
            if line.startswith("MemAvailable:"):
                try:
                    found.append(int(line.split()[1]) * 1024)
                except (IndexError, ValueError):
                    pass
    v2, v1 = _cgroup_dirs()
    pairs = ([(f"{d}/memory.max", f"{d}/memory.current") for d in v2]
             + [(f"{d}/memory.limit_in_bytes", f"{d}/memory.usage_in_bytes") for d in v1])
    for limit_path, usage_path in pairs:
        limit, usage = _read_text(limit_path), _read_text(usage_path)
        if limit is None or usage is None or limit == "max":
            continue
        try:
            limit_bytes, used = int(limit), int(usage)
        except ValueError:
            continue
        if limit_bytes < _NO_LIMIT:
            found.append(max(limit_bytes - used, 0))
    return min(found) if found else None


def solve_transient_eddy_current_3d(mesh: Mesh3D, *, time, electrical_conductivity, relative_permeability=1.0,
                                    flux_walls=(), conductors=(), conductor_voltage=None, conductor_current=None,
                                    stranded_coils=(), coil_current=None, coil_voltage=None,
                                    wall_vector_potential=None, time_integration="bdf2", tree="bfs",
                                    space: EdgeSpace3D | None = None, magnetic_material=None,
                                    iteration_limit=50, backward_euler_steps=1, solver="direct",
                                    fallback="auto") -> TransientEddyCurrent3DResult:
    """3D transient eddy currents from rest; see the module docstring.

    solver: "direct" (default: the tree-cotree gauge and sparse LU, unchanged) or "hx-pcg" (conjugate gradients on
    every edge off the flux walls with the auxiliary-space preconditioner, galerkin._transient_eddy3d_iterative; needs
    the optional PyAMG dependency, galerkin[amg]; linear materials only). fallback, on the hx-pcg path when a step
    solve is not accepted: "auto" (default) solves the whole run directly unless the direct solve's estimated peak
    memory (a fit on box meshes) exceeds the memory available (the smaller of MemAvailable and the cgroup's room;
    when neither can be read it solves directly), then raises TransientEddyCurrent3DConvergenceError naming both;
    "direct" always solves directly; "raise" raises TransientEddyCurrent3DConvergenceError naming the step.
    ``solver_info`` says which path ran.

    conductors: galerkin.eddy_current3d.Conductor entries; conductor_voltage / conductor_current map their indices to
    numbers (constant) or callbacks t -> number (V, A); a conductor named in neither is held at 0 V. stranded_coils:
    StrandedCoil entries (current density per ampere, winding resistance); coil_current / coil_voltage likewise, a coil
    named in neither carries 0 A; a voltage-driven coil needs a resistance > 0. wall_vector_potential: callable
    (points (P, 3), t) -> (P, 3) Wb/m imposed (tangentially) on the flux walls, or None for zero.

    magnetic_material: {region: galerkin.magnetostatics.FrohlichBH or BHCurve}, saturable iron as
    galerkin.magnetostatics3d takes it (the same laws; a curve region keeps relative_permeability 1); each step is then
    a Newton solve with the consistent tangent and magnetostatics3d's line search, at most ``iteration_limit``
    iterates (a step that does not converge raises ValueError naming it). None (the default) is the linear engine,
    unchanged.

    backward_euler_steps: under BDF2, the number of backward-Euler steps before BDF2 starts (an integer from 1, the
    default, to the number of steps). Use 2 for a current step from rest: with 1, BDF2's second step
    differences across the jump at t = 0+ and the port voltage undershoots. Ignored by time_integration =
    "backward_euler".
    """
    if isinstance(solver, bool) or solver not in _SOLVERS:
        raise ValueError(f"solver must be one of {_SOLVERS}, not {solver!r}")
    if isinstance(fallback, bool) or fallback not in _FALLBACKS:
        raise ValueError(f"fallback must be one of {_FALLBACKS}, not {fallback!r}")
    if solver == "direct" and fallback != "auto":
        raise ValueError(f'fallback={fallback!r} applies to solver="hx-pcg" only; the direct solve has no fallback')
    args = {"time": time, "electrical_conductivity": electrical_conductivity,
            "relative_permeability": relative_permeability, "flux_walls": flux_walls, "conductors": conductors,
            "conductor_voltage": conductor_voltage, "conductor_current": conductor_current,
            "stranded_coils": stranded_coils, "coil_current": coil_current, "coil_voltage": coil_voltage,
            "wall_vector_potential": wall_vector_potential, "time_integration": time_integration, "tree": tree,
            "space": space, "magnetic_material": magnetic_material, "iteration_limit": iteration_limit,
            "backward_euler_steps": backward_euler_steps}
    if isinstance(mesh, Mesh3D):
        warn_coincident_boundary_faces(mesh)
    if solver == "direct":
        return _solve(mesh, hx=False, **args)
    if magnetic_material is not None:
        raise ValueError('solver="hx-pcg" takes linear materials only; saturable iron (magnetic_material) is solved '
                         'with solver="direct"')
    from . import _amg
    _amg.require('solver="hx-pcg"')
    from ._transient_eddy3d_iterative import SolveFailed
    try:
        return _solve(mesh, hx=True, **args)
    except SolveFailed as failed:
        where = f"step {failed.step} (t = {failed.time:.6g} s): {failed.what}"
        if fallback == "raise":
            raise TransientEddyCurrent3DConvergenceError(
                f'solver="hx-pcg": a step solve was not accepted at {where}') from None
        estimate = DIRECT_MEMORY[0] * failed.cotree ** DIRECT_MEMORY[1] * 1024 ** 3
        available = _available_memory()
        if fallback == "auto" and available is not None and estimate > available:
            raise TransientEddyCurrent3DConvergenceError(
                f'solver="hx-pcg": a step solve was not accepted at {where}; the direct solve was not run: its '
                f"estimated peak memory {estimate / 1024 ** 3:.3g} GiB ({failed.cotree} cotree unknowns, a fit on box "
                f"meshes) exceeds the {available / 1024 ** 3:.3g} GiB available") from None
        result = _solve(mesh, hx=False, **args)
        info = {"path": "direct-fallback", "failed": where, "estimated_direct_memory": estimate,
                "available_memory": available, "hx": failed.info}
        return dataclasses.replace(result, solver_info=info)


def _solve(mesh, *, time, electrical_conductivity, relative_permeability, flux_walls, conductors, conductor_voltage,
           conductor_current, stranded_coils, coil_current, coil_voltage, wall_vector_potential, time_integration,
           tree, space, magnetic_material, iteration_limit, backward_euler_steps, hx):
    """The solve of solve_transient_eddy_current_3d (hx: the hx-pcg step solve instead of sparse LU)."""
    if not isinstance(mesh, Mesh3D):
        raise TypeError("mesh must be a galerkin Mesh3D")
    t, dt = _times(time)
    scheme = scheme_name(time_integration)
    start = _start_steps(backward_euler_steps, len(t) - 1)
    sigma = checked_conductivity(mesh, electrical_conductivity)
    refuse_text_value("relative_permeability", relative_permeability)
    mur, nu = _nu(mesh, relative_permeability)
    if magnetic_material is not None and (isinstance(iteration_limit, bool) or
                                          not isinstance(iteration_limit, (int, np.integer)) or iteration_limit < 1):
        raise ValueError("iteration_limit must be a positive integer")
    conductors, stranded = list(conductors), list(stranded_coils)
    if wall_vector_potential is not None and not callable(wall_vector_potential):
        raise TypeError("wall_vector_potential must be a callable (points, t) -> (P, 3), or None")
    cdrive = _drives(len(conductors), conductor_current, conductor_voltage, "conductor", "conductor_current",
                     "conductor_voltage", "voltage")
    kdrive = _drives(len(stranded), coil_current, coil_voltage, "coil", "coil_current", "coil_voltage", "current")

    space = space or EdgeSpace3D(mesh)
    walls = _wall_faces(mesh, flux_walls)
    conducting = sigma > 0
    merged = np.unique(space.tet_edges[conducting]) if conducting.any() and INJECT["merge"] else None
    gauge = _gauge(space, walls, tree, merged_edges=merged)
    wall_nodes = np.unique(walls) if len(gauge.wall_edges) else np.zeros(0, dtype=int)

    potentials, driven = [], {}
    for k, c in enumerate(conductors):
        if not isinstance(c, Conductor):
            raise TypeError("conductors must be galerkin.eddy_current3d.Conductor(regions, terminals) entries")
        mask = _region_mask(mesh, c.regions)
        if not np.all(sigma[mask] > 0):
            raise ValueError(f"conductor {c.regions!r} has tetrahedra with zero conductivity")
        for f in c.terminals:
            if not np.isin(np.unique(np.asarray(f, dtype=int)), wall_nodes).all():
                raise ValueError("a driven conductor's terminals must lie on flux walls")
        driven[f"conductor {k} (region {c.regions!r})"] = (mask, c.terminals)
        _, info = conduction_current_density(mesh, c.regions, current=1.0, terminals=c.terminals)
        potentials.append(info["potential"])
    if driven:
        _check_driven_metal(mesh, sigma, walls, driven)
    n, m = len(conductors), len(stranded)
    phi = np.stack(potentials, axis=1) if potentials else np.zeros((mesh.num_nodes, 0))
    d = phi[space.edges[:, 1]] - phi[space.edges[:, 0]]          # (E, n): grad phi0 as edge dofs

    bw = np.zeros((space.num_edges, m))
    res = np.zeros(m)
    for k, c in enumerate(stranded):
        if not isinstance(c, StrandedCoil):
            raise TypeError("stranded_coils must be galerkin.eddy_current3d.StrandedCoil entries")
        J = real_array(c.current_density, "current_density")
        if J.shape != (mesh.num_tets, 3):
            raise ValueError(f"a stranded coil's current_density must be ({mesh.num_tets}, 3)")
        if np.abs(J[conducting]).max(initial=0.0) > 1e-9 * np.abs(J).max(initial=0.0):
            raise ValueError("a stranded coil's current density must vanish where sigma > 0")
        refuse_text_value("resistance", c.resistance)
        res[k] = float(real_array(c.resistance, "resistance"))
        if not np.isfinite(res[k]) or res[k] < 0:
            raise ValueError("a stranded coil's resistance must be finite and >= 0")
        if kdrive[k][0] == "voltage" and not res[k] > 0:
            raise ValueError(f"coil {k} is voltage-driven: it needs a resistance > 0")
        bw[:, k] = _load(space, J)[:, 0]
    compat = max((compatibility_residual(gauge, bw[:, k]) for k in range(m)), default=0.0)
    if compat > 1e-10:
        raise ValueError(f"a stranded coil's current density is not divergence free on the mesh "
                         f"(compatibility {compat:.2e})")

    material = None
    if magnetic_material is not None:
        curves, iron = _common.material_tets(mesh, magnetic_material, mur)
        g0, vol0 = tet_gradients(mesh)
        material_curls = _curls(g0, space.signs)
        material = _common.NonlinearMaterial3D(space, curves, iron, vol0, material_curls)
        nu = nu.copy()
        nu[iron] = material.nu0                                   # K0: the curves' initial reluctivity on iron
    K = assemble_curlcurl_3d(space, nu).tocsr()
    M = assemble_edge_mass_3d(space, sigma).tocsr()
    cot = _mesh_holes3d.regular_edges(space, gauge, {f"stranded coil {k}": bw[:, k] for k in range(m)},
                                      conducting=conducting)
    we = gauge.wall_edges
    vc = [k for k in range(n) if cdrive[k][0] == "voltage"]        # known conductor voltages
    cc = [k for k in range(n) if cdrive[k][0] == "current"]        # unknown conductor voltages
    kc = [k for k in range(m) if kdrive[k][0] == "current"]        # known coil currents
    kv = [k for k in range(m) if kdrive[k][0] == "voltage"]        # unknown coil currents
    Md = M @ d                                                     # (E, n)
    G = d.T @ Md                                                   # (n, n) DC conductance matrix

    ways = _return_path.Walls(mesh, sigma, walls, driven, space.edges, bw) if cc else None
    port_block = G[np.ix_(cc, cc)]                                      # with the common part of voltages that have none held at 0
    shared = np.zeros_like(port_block)
    if cc:
        rows, alone = ways.common(vc, kv)
        if alone:
            raise ValueError(f"the current of {' and '.join(alone)} returns through a stranded coil whose current is prescribed "
                             "as well: only the sum of the two voltages has a value. Drive one of them by its voltage")
        if len(rows):
            shared = np.max(np.diag(port_block))*rows[:, cc].T @ rows[:, cc]
            port_block = port_block + shared

    symmetric = not cc and not kv        # else the circuit rows make the matrix unsymmetric
    midpoints = space.mesh.nodes[space.edges[cot]].mean(axis=1)
    order = []                           # made once: every step and Newton matrix has the same pattern

    def factorized(system):
        """The LU of a step or Newton matrix: when the mesh is large enough to gain by it, in the nested-dissection order of
        ``core.dissection``, the circuit rows last, with diagonal pivots; otherwise, and when that factor fails its
        checks, in SuperLU's minimum-degree order with partial pivoting."""
        edges = system if symmetric else system[:len(cot), :len(cot)]
        lu = None
        if _dissects(edges, midpoints, not symmetric):
            if not order:
                order.append(np.append(nested_dissection(edges, midpoints), np.arange(len(cot), system.shape[0])))
            lu = (dissected_factor(splu, system, midpoints, order=order[0], accepted=_clearly_regular) if symmetric
                  else _circuit_factor(system, len(cot), order[0]))
        if lu is not None:
            return lu
        try:
            return splu(system, permc_spec="MMD_AT_PLUS_A")
        except RuntimeError:                                  # SuperLU's "Factor is exactly singular"
            raise ValueError("the matrix of the time step is singular: a conductor whose conductivity over the time step is below the "
                             "rounding of the rest, a conductor driven by a current that nothing leads back, or an extreme mesh") from None

    tangent = []                         # the last Newton matrix and its LU
    lus = {}

    def factor(c):
        """The step matrix and its LU for coefficient c. The schedule's coefficients come in runs (the backward-Euler
        steps, then BDF2), so a new coefficient never needs an earlier one again: its factorization is released
        before the next one is built, and at most one is held. One or two backward-Euler steps on a mesh large enough for the
        dissection order make none: BDF2's is made first and serves them too (``_Neighbour``)."""
        if c in lus:
            return lus[c]
        last = schedule[-1][0]
        near = symmetric and c != last and sum(step[0] != last for step in schedule) <= STEPS_WITHOUT_FACTOR
        if near:
            near = _dissects((K + last * INJECT["mass"] * M).tocsr()[cot][:, cot].tocsc(), midpoints)
        if near:
            _, other_lu, other = factor(last)
        else:
            lus.clear()
        S = (K + c * INJECT["mass"] * M).tocsr()
        Scc = S[cot][:, cot]
        blocks = [[Scc, sp.csr_matrix(Md[cot][:, cc]), sp.csr_matrix(-bw[cot][:, kv])],
                  [sp.csr_matrix(INJECT["current_sign"] * c * Md[cot][:, cc].T), sp.csr_matrix(port_block),
                   None],
                  [sp.csr_matrix(c * bw[cot][:, kv].T), None,
                   sp.diags(INJECT["resistance"] * res[kv]) if kv else None]]
        rows = [b for b, keep in zip(blocks, (True, bool(cc), bool(kv))) if keep]
        rows = [[b for b, keep in zip(r, (True, bool(cc), bool(kv))) if keep] for r in rows]
        system = sp.bmat(rows, format="csc") if (cc or kv) else Scc.tocsc()
        if not np.all(np.isfinite(system.data)):
            raise ValueError("transient eddy-current step matrix exceeds floating-point range")
        if near:
            def own():
                lus.pop(last, None)
                return factorized(system)
            lu = _Neighbour(system, other, other_lu, own)
        else:
            lu = factorized(system)
        lus[c] = (S, lu, system)
        return lus[c]

    S_steps = len(t)
    E = space.num_edges
    gradient_part = _conductor_gradients.Steps(space, M, cot, d, cc, bw, kv, res, shared)
    newton = np.zeros(S_steps, dtype=int)
    stop = np.zeros(S_steps, dtype=int)
    post = np.full(S_steps, np.nan)
    Gcc_inv = np.linalg.inv(port_block) if cc else np.zeros((0, 0))

    def nonlinear_step(k, tk, c, hist, x, start, Vk, Ick, Vck, Ik):
        """(a, V on cc, I on kv, iterates, stop clause 1 or 2, post-stop change) of step k: Newton on the convex
        step functional (the circuit unknowns eliminated) with the bordered consistent tangent."""
        A = (K + c * INJECT["mass"] * INJECT["nonlinear_mass"] * M).tocsr()
        absA = abs(A)
        rc = res[kv] * INJECT["resistance"]
        kb = c / rc if kv else np.zeros(0)                      # (c/R) per voltage-driven coil
        # the terms of the step equations that do not depend on a (the conductor voltages through G^-1)
        lin = M @ hist - Md[:, vc] @ Vk[vc] + bw[:, kc] @ Ick[kc]
        rhs0 = Ik[cc] + Md[:, cc].T @ hist - G[np.ix_(cc, vc)] @ Vk[vc] if cc else np.zeros(0)
        coil0 = (Vck[kv] + bw[:, kv].T @ hist) / rc if kv else np.zeros(0)
        P = Md[:, cc] @ Gcc_inv if cc else np.zeros((E, 0))      # M d G^-1
        load = lin - P @ rhs0 + (bw[:, kv] @ coil0 if kv else 0.0)
        history_scale = float(np.max(np.abs(M @ hist), initial=0.0))

        def gradient(y, st):
            out = A @ y + material.force(st) - load
            if cc:
                out = out - c * (P @ (Md[:, cc].T @ y))
            if kv:
                out = out + bw[:, kv] @ (kb * (bw[:, kv].T @ y))
            return out

        def functional(y, st):
            v = 0.5 * float(y @ (A @ y)) + material.energy(st) - float(load @ y)
            if cc:
                q = Md[:, cc].T @ y
                v -= 0.5 * c * float(q @ (Gcc_inv @ q))
            if kv:
                q = bw[:, kv].T @ y
                v += 0.5 * float(np.sum(kb * q * q))
            return v

        def scale_of(y, st):
            fnl = material.force(st)
            return max(float(np.max(absA @ np.abs(y) + np.abs(fnl))), float(np.max(np.abs(load), initial=0.0)),
                       history_scale, np.finfo(float).tiny)

        def held(y, sol):
            """``sol`` with the gradients in the conductors that the corrected state ``y + sol`` must have."""
            whole, volts = y.copy(), Vk.copy()
            whole[cot] += sol[:len(cot)]
            before = Gcc_inv @ (rhs0 - c * (Md[:, cc].T @ y)) if cc else np.zeros(0)
            volts[cc] = before + sol[len(cot):len(cot) + len(cc)]
            amps, own = Ick.copy(), coil0 - kb * (bw[:, kv].T @ y) if kv else np.zeros(0)
            amps[kv] = own + sol[len(cot) + len(cc):]
            fixed, volts, amps = gradient_part.step(c, whole, hist, volts, Ik, amps, Vck)
            sol = sol.copy()
            sol[len(cot) + len(cc):] = amps[kv] - own
            sol[:len(cot)], sol[len(cot):len(cot) + len(cc)] = (fixed - y)[cot], volts[cc] - before
            return sol

        def correction(y, st, grad, scale):
            """The Newton correction on the cotree edges, by the bordered tangent; its residual is checked. One that is
            refused is tried again with its gradients in the conductors solved for alone: right to the check's limit, or
            to the round-off floor, below which ``grad`` is the rounding of its terms."""
            T = material.tangent(st if not INJECT["secant_tangent"] else (*st[:3], st[5], *st[4:]))
            Tc = (A + T).tocsr()[cot][:, cot]
            blocks = [[Tc, sp.csr_matrix(Md[cot][:, cc]), sp.csr_matrix(-bw[cot][:, kv])],
                      [sp.csr_matrix(c * Md[cot][:, cc].T), sp.csr_matrix(port_block), None],
                      [sp.csr_matrix(c * INJECT["coil_term"] * bw[cot][:, kv].T), None,
                       sp.diags(rc) if kv else None]]
            rows = [b for b, keep in zip(blocks, (True, bool(cc), bool(kv))) if keep]
            rows = [[b for b, keep in zip(r, (True, bool(cc), bool(kv))) if keep] for r in rows]
            system = sp.bmat(rows, format="csc") if (cc or kv) else Tc.tocsc()
            rhs = np.concatenate([-grad[cot], np.zeros(len(cc) + len(kv))])
            # a step starts from the last state of the step before, whose tangent was factored last: with the same
            # step coefficient its first tangent is that one, and in a steady state so is every other
            if not tangent or not _same(tangent[0], system):
                tangent.clear()                          # released before the next one is built: at most one is held
                tangent.extend((system, factorized(system)))
            sol = tangent[1].solve(rhs)
            try:
                return _mesh_holes3d.checked(system, sol, rhs)[:len(cot)]
            except ValueError:
                if not np.all(np.isfinite(sol)):
                    raise
                sol = held(y, sol)
                if np.max(np.abs(system @ sol - rhs)) <= NEWTON_FLOOR * scale:
                    return sol[:len(cot)]
                return _mesh_holes3d.checked(system, sol, rhs)[:len(cot)]

        y = start.copy()
        y[we] = x[we]
        tiny = np.finfo(float).tiny
        for count in range(1, iteration_limit + 1):
            st = material.state(y)
            grad = gradient(y, st)
            scale = scale_of(y, st)
            relative = float(np.max(np.abs(grad[cot])) / scale) if len(cot) else 0.0
            if not np.isfinite(relative):
                raise ValueError(f"step {k} (t = {tk:.6g} s): nonfinite residual at Newton iteration {count}")
            step = np.zeros(E)
            step[cot] = correction(y, st, grad, scale)
            update = float(np.max(np.abs(step)) / max(float(np.max(np.abs(y))), tiny))
            clause = 1 if relative <= _common.NEWTON_TOLERANCE and update <= _common.NEWTON_TOLERANCE else (
                2 if relative <= NEWTON_FLOOR else 0)
            if clause:
                change = np.nan
                if clause == 2 and POST_STOP_ITERATIONS:
                    z = y.copy()
                    for _ in range(POST_STOP_ITERATIONS):
                        sz = material.state(z)
                        z[cot] += correction(z, sz, gradient(z, sz), scale)
                    B0 = np.einsum("te,ted->td", y[space.tet_edges], material_curls)
                    B1 = np.einsum("te,ted->td", z[space.tet_edges], material_curls)
                    change = float(np.max(np.abs(B1 - B0)) / max(float(np.max(np.abs(B0))), tiny))
                Vcc = Gcc_inv @ (rhs0 - c * (Md[:, cc].T @ y)) if cc else np.zeros(0)
                Ikv = coil0 - kb * (bw[:, kv].T @ y) if kv else np.zeros(0)
                return y, Vcc, Ikv, count, clause, change
            current = functional(y, st)
            y, _fraction = _common.line_search(
                y, step, slope=float(grad @ step), current=current, relative=relative, count=count,
                energy=lambda z: functional(z, material.state(z)),
                free_residual=lambda z, s=scale: float(np.max(np.abs(gradient(z, material.state(z))[cot])) / s),
                scale=lambda y=y, st=st: abs(0.5 * float(y @ (A @ y))) + abs(material.energy(st)) + abs(float(load @ y)))
        raise ValueError(f"step {k} (t = {tk:.6g} s): Newton did not reach a free residual of "
                         f"{_common.NEWTON_TOLERANCE:g} (with a correction of {_common.NEWTON_TOLERANCE:g}) or of "
                         f"{NEWTON_FLOOR:g} within iteration_limit = {iteration_limit} iterates (last residual "
                         f"{relative:.3e}, correction {update:.3e})")
    a = np.zeros((S_steps, E))
    dadt = np.zeros((S_steps, E))
    V = np.zeros((S_steps, n))
    I = np.zeros((S_steps, n))
    Ic = np.zeros((S_steps, m))
    Vc = np.zeros((S_steps, m))
    schedule = _steps(t, dt, scheme, start)
    stepper = magnitude = None
    if hx:
        from . import _transient_eddy3d_iterative as _hx
        stepper = _hx.Stepper(space, gauge, K, M, Md, bw, res, cc, kv, conducting, wall_nodes, INJECT)
        free = gauge.free_edges
        hx_c = None
    for k, (c, (w1, w2)) in enumerate(schedule, start=1):
        tk = t[k]
        if hx:
            if c != hx_c:
                S = (K + c * INJECT["mass"] * M).tocsr()
                S_wall = S[free][:, we]
                hx_c = c
        else:
            if material is None and c not in lus:
                S = lu = system = magnitude = None    # drop this loop's reference to the previous factorization first
            S, lu, system = factor(c) if material is None else ((K + c * INJECT["mass"] * M).tocsr(), None, None)
        hist = w1 * a[k - 1] + (w2 * a[k - 2] if k >= 2 and w2 else 0.0)
        x = np.zeros(E)
        if wall_vector_potential is not None and len(we):
            x[we] = wall_dof_values(space, we, wall_vector_potential, tk if INJECT["wall_time"] else t[1])
        for j in vc:
            V[k, j] = cdrive[j][1](tk)
        for j in cc:
            I[k, j] = cdrive[j][1](tk)
        for j in kc:
            Ic[k, j] = kdrive[j][1](tk)
        for j in kv:
            Vc[k, j] = kdrive[j][1](tk)
        if cc:
            unbalanced = ways.unbalanced(I[k], Ic[k], vc, kv)
            if unbalanced:
                raise ValueError(f"at t = {tk:.6g} s {_return_path.words(unbalanced)}")
        rhs_full = M @ hist - Md[:, vc] @ V[k, vc] + bw[:, kc] @ Ic[k, kc]
        rhs = [None if hx else rhs_full[cot] - S[cot][:, we] @ x[we]]
        if cc:
            # I_j = d_j^T M (c a - hist) + sum_i G_ji V_i, the voltage-driven V_i known
            r = I[k, cc] + Md[:, cc].T @ hist - INJECT["current_sign"] * c * (Md[we][:, cc].T @ x[we]) \
                - G[np.ix_(cc, vc)] @ V[k, vc]
            rhs.append(r)
        if kv:
            rhs.append(Vc[k, kv] + bw[:, kv].T @ hist - c * (bw[we][:, kv].T @ x[we]))
        if material is not None:          # saturable iron: Newton from the previous state
            x, V[k, cc], Ic[k, kv], newton[k], stop[k], post[k] = nonlinear_step(
                k, tk, c, hist, x, a[k - 1], V[k], Ic[k], Vc[k], I[k])
        elif hx:                          # the hx-pcg step solve (ports by a Schur complement)
            f = rhs_full[free] - S_wall @ x[we]
            try:
                x[free], V[k, cc], Ic[k, kv] = stepper.step(
                    c, f, rhs[1] if cc else np.zeros(0), rhs[-1] if kv else np.zeros(0), port_block)
            except _hx.SolveFailed as failed:
                failed.step, failed.time, failed.cotree = k, float(tk), len(cot)
                failed.info = stepper.finish()
                raise
        else:
            rhs = np.concatenate(rhs)
            ports = slice(len(cot), len(cot) + len(cc))

            def held(sol, x=x, hist=hist, k=k, c=c):
                """``sol`` with the gradients in the conductors that the step's equations ask for."""
                whole, volts, amps = x.copy(), V[k].copy(), Ic[k].copy()
                whole[cot], volts[cc], amps[kv] = sol[:len(cot)], sol[ports], sol[ports.stop:]
                fixed, volts, amps = gradient_part.step(c, whole, hist, volts, I[k], amps, Vc[k])
                if fixed is whole:
                    return sol
                sol = sol.copy()
                sol[:len(cot)], sol[ports], sol[ports.stop:] = fixed[cot], volts[cc], amps[kv]
                return sol

            def checked(sol, system=system, rhs=rhs):
                if not np.all(np.isfinite(sol)):
                    raise ValueError("the cotree block is singular: the domain is not topologically trivial")
                return _mesh_holes3d.checked(system, sol, rhs)

            sol = _conductor_gradients.settled(rhs, system, lu.solve, held, gradient_part.clean, checked, len(cot))
            if cc or kv:
                if magnitude is None:
                    magnitude = abs(system)
                sol = _conductor_gradients.refined(system, magnitude, sol, rhs, lu.solve, held, len(cot))
            x[cot], V[k, cc] = sol[:len(cot)], sol[ports]
            if kv:
                Ic[k, kv] = sol[len(cot) + len(cc):]
        if hx or material is not None:
            x, V[k], Ic[k] = gradient_part.step(c, x, hist, V[k], I[k], Ic[k], Vc[k])
        a[k] = x
        dadt[k] = c * x - hist
        I[k, vc] = Md[:, vc].T @ dadt[k] + G[np.ix_(vc, range(n))] @ V[k]
        Vc[k, kc] = res[kc] * Ic[k, kc] + bw[:, kc].T @ dadt[k]
    gradient_part.warn(mesh, sigma, 4)
    work = _source_work(schedule, np.hstack([V, Vc]), np.hstack([I, Ic]))
    e = -dadt - V @ d.T
    power = np.einsum("se,se->s", e, (M @ e.T).T) + (Ic ** 2) @ res
    g, vol = tet_gradients(mesh)
    curl = _curls(g, space.signs)
    summed, again = np.max(np.abs(a), axis=0), None
    if lus:
        border, last = np.zeros(len(cc) + len(kv)), next(iter(lus.values()))[1]

        def again():
            return _conductor_gradients.Density(gradient_part, K, M, cot, lambda r: last.solve(np.concatenate([r, border]))[:len(cot)],
                                                space.tet_edges, curl)
    B, rounding = _conductor_gradients.flux_density(a, e, summed, 1.5/dt, lambda k: bw @ Ic[k], space.tet_edges, curl, again)
    _conductor_gradients.warn_rounding(a, summed, rounding, 4)
    driven = 0.0
    if kv:
        ohmic, linked = Ic[:, kv]*res[kv], dadt @ bw[:, kv]
        driven = float(np.max(np.abs(Vc[:, kv] - ohmic - linked)/np.maximum(
            np.abs(Vc[:, kv]) + np.abs(ohmic) + np.abs(linked), np.finfo(float).tiny)))
    gradient_part.warn_rounding(1.5/dt, a, e, np.unique(space.tet_edges[conducting]), Vc, Ic, driven, 5)
    energy = 0.5 * np.einsum("std,std,t->s", B, B, nu * vol)      # a^T K a would cancel where a is mostly a gradient
    extra = {}
    if material is not None:
        # W = 1/2 int nu |B|^2 with nu0 on iron + sum_iron V (w(|B|) - nu0 |B|^2/2): int H dB on iron, 1/2 nu |B|^2 elsewhere
        lin = np.ones(mesh.num_tets, dtype=bool)
        lin[material.tets] = False
        nu_lin = nu[lin]
        co = np.zeros(S_steps)
        for k in range(S_steps):
            st = material.state(a[k])
            if not INJECT["linear_energy"]:
                energy[k] += material.energy(st)
            else:                         # injection: 1/2 nu |B|^2 with the secant nu instead of int H dB
                energy[k] += float(np.sum(material.vol * 0.5 * (st[5] - material.nu0) * st[1] ** 2))
            co[k] = material.coenergy(st) + 0.5 * float(np.sum(vol[lin] * nu_lin * np.sum(B[k][lin] ** 2, axis=1)))
        extra = {"magnetic_coenergy": co, "newton_iterations": newton, "newton_stop": stop, "post_stop_change": post}
        for arr in extra.values():
            arr.flags.writeable = False
    for arr in (t, a, B, e, V, I, Ic, Vc, power, energy, phi, bw, work):
        arr.flags.writeable = False
    if hx:
        extra["solver_info"] = stepper.finish()
    return TransientEddyCurrent3DResult(mesh, space, gauge, t, a, B, e, V, I, Ic, Vc, power, energy, phi, bw, M, K,
                                        scheme, work, start, **extra)


def _source_work(schedule, V, I):
    """Running sum of sum_ports 1/2 (I_{k-1} + I_k) (psi_k - psi_{k-1}), with c psi_k - w1 psi_{k-1} - w2 psi_{k-2}
    = V_k the scheme's own integral of the port voltages (psi_0 = 0)."""
    psi = np.zeros_like(V)
    work = np.zeros(len(V))
    for k, (c, (w1, w2)) in enumerate(schedule, start=1):
        psi[k] = (V[k] + w1 * psi[k - 1] + (w2 * psi[k - 2] if k >= 2 and w2 else 0.0)) / c
        # (the injection "point": V_k dt, a right-end rule on BDF2 steps; schedule[0][0] = 1/dt, a backward-Euler step)
        dpsi = psi[k] - psi[k - 1] if INJECT["work_voltage"] == "scheme" else V[k] / schedule[0][0]
        current = 0.5 * (I[k - 1] + I[k]) if INJECT["work_current"] == "trapezoid" else I[k]
        work[k] = work[k - 1] + float(np.sum(current * dpsi))
    return work
