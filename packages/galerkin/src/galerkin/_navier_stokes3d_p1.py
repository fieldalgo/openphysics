# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The stabilised equal-order P1/P1 system behind galerkin.navier_stokes3d's ``element_order=1``.

Package-private. Velocity and pressure are both linear on the tetrahedra of a galerkin.Mesh3D. With test
functions (v, q) the discrete residual is the Galerkin form

    int rho (u . grad u) . v + int 2 mu eps(u) : eps(v) - int p div v + int q div u - int f . v - tractions

plus, on every tetrahedron T,

    SUPG  int_T tau_M (u . grad v) . R_M,     PSPG  int_T tau_P grad q . R_M,     LSIC  int_T tau_C rho div v div u,

with the strong momentum residual R_M = rho (u . grad) u + grad p - f, whose viscous term is zero inside a linear
element and is left out. The parameters are constants per tetrahedron, from the velocity at its centroid:

    tau_P = ((2 rho |u| / h_UGN)^2 + (4 mu / h_e^2)^2)^(-1/2)
          = ((rho sum_a |u . grad N_a|)^2 + (4 mu / h_e^2)^2)^(-1/2),
    tau_M = rho tau_P,      tau_C = (h_UGN / 2) |u| min(Re_UGN / 3, 1),      Re_UGN = rho |u| h_UGN / (2 mu),

with h_UGN = 2 |u| / sum_a |u . grad N_a| and h_e = 2 (3 V / (4 pi))^(1/3), the diameter of the sphere of the
tetrahedron's volume; at |u| = 0 the advective part drops (tau_M = rho h_e^2 / (4 mu)) and tau_C = 0. At rho = 0
only PSPG remains (tau_P = h_e^2 / (4 mu)).

The polynomial terms (every integrand is a product of at most two linear functions) are integrated exactly by the
moments int N_a N_b = V (1 + delta_ab) / 20; the body force enters only through its moments int f N_a, taken once by
the collapsed Gauss rule galerkin._stokes3d_common.VOLUME_POINTS (exact for degree 7). The parameters are frozen
during a linear solve: the start is the stabilised Stokes solve (zero advecting velocity), then Picard steps with
the parameters and the advecting velocity of the previous iterate, then Newton steps on the residual with the
parameters frozen at the current iterate (the Jacobian of every term except the parameters).

Unknowns are interleaved per vertex: 4 n + i is velocity component i (i < 3) and 4 n + 3 the pressure of vertex n.
The matrices are assembled a chunk of tetrahedra at a time straight into the CSR data of the vertex-pair pattern
(galerkin.core.p1csr.NodePattern), so the peak is the matrices plus one chunk.
"""
from types import SimpleNamespace

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from . import _flow_residual
from . import _navier_stokes3d_krylov as krylov_module
from . import _stokes3d_adapter as adapter
from . import _stokes3d_common as common
from . import _navier_stokes3d_common as ns_common
from .core.p1csr import NodePattern
from .mesh3d import OUTWARD_FACES
from .navier_stokes import NavierStokesConvergenceError

_ORDERING = "COLAMD"
_REFINEMENT_STEPS = 2
_CHUNK = 2048                   # tetrahedra per block of the assembly (bounds the work arrays)
_EYE3 = np.eye(3)
_MASS = (np.ones((4, 4)) + np.eye(4))/20                        # int N_a N_b / V

#: test hooks for the registered injections (S14): drop PSPG, SUPG or LSIC, scale tau_M (and so tau_P), or give
#: SUPG and PSPG an extra factor rho (a form whose terms do not have the units of the Galerkin terms)
INJECT = {"pspg": True, "supg": True, "lsic": True, "tau_m_factor": 1.0, "extra_density": False}


class Problem(common.Problem):
    """The P1 counterpart of galerkin._stokes3d_common.Problem on a Mesh3D: geometry, viscosity, the vertex mean
    and the face rule with linear face values, so that prescribe, traction_load and the flux helpers of
    _stokes3d_common apply unchanged."""

    def __init__(self, mesh, viscosity):           # noqa: D107 - does not build the Taylor-Hood matrices
        self.mesh = mesh
        self.nv = self.n2 = mesh.num_nodes
        pairs = mesh.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
        graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(self.nv,)*2)
        if connected_components(graph, directed=False)[0] != 1:
            raise ValueError("the mesh must be connected")
        self.gradients, self.volumes = adapter.geometry(mesh)
        self.viscosity = viscosity
        self.mean = np.bincount(mesh.tets.ravel(), weights=np.repeat(self.volumes/4, 4), minlength=self.nv)

    def face_rule(self, faces):
        """Quadrature points (F, Q, 3), linear values (Q, 3), area weights (F, Q) and unit normals (F, 3)."""
        corners = self.mesh.nodes[faces[:, :3]]
        cross = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
        area2 = np.linalg.norm(cross, axis=1)
        points = np.einsum("qk,fkd->fqd", common.FACE_POINTS, corners)
        return points, common.FACE_POINTS, area2[:, None]*common.FACE_WEIGHTS[None, :], cross/area2[:, None]

    def body_moments(self, body):
        """(T, 4, 3): int f N_a over each tetrahedron."""
        mesh = self.mesh
        if body is None:
            return np.zeros((mesh.num_tets, 4, 3))
        points = np.einsum("qk,tkd->tqd", common.VOLUME_POINTS, mesh.nodes[mesh.tets])
        force = common.field(body, points.reshape(-1, 3), "body_force_density").reshape(points.shape)
        return np.einsum("q,qk,tqd,t->tkd", common.VOLUME_WEIGHTS, common.VOLUME_POINTS, force, 6*self.volumes)


class Setup:
    """The P1 problem with its prescribed velocities, as galerkin._stokes3d_common.Setup but on interleaved
    unknowns: ``x`` holds the prescribed values (zero elsewhere), ``keys`` the prescribed and ``free`` the free
    unknowns, ``enclosed`` whether every component is prescribed on the whole boundary (zero-mean pressure),
    ``moments`` the body-force moments (T, 4, 3) and ``traction`` the traction load (N, 3). Tetrahedra with all
    four vertices on the fully prescribed boundary are not refused: PSPG does not need it."""

    def __init__(self, mesh, dynamic_viscosity, prescribed_velocity, traction, body_force_density):
        shim = SimpleNamespace(linear_mesh=mesh)
        problem = Problem(mesh, common.viscosity(shim, dynamic_viscosity))
        held = problem.prescribe(prescribed_velocity)
        keys3 = np.array(sorted(held), dtype=int)
        n = problem.nv
        counts = np.bincount(keys3//3, minlength=n) if len(keys3) else np.zeros(n, dtype=int)
        full = counts == 3
        u3 = np.zeros(3*n)
        u3[keys3] = [held[k] for k in keys3.tolist()]
        faces = mesh.outward_boundary_faces()
        enclosed = bool(np.all(full[np.unique(faces)]))
        if enclosed:
            flux = common.net_flux(problem, faces, u3)
            if flux:
                raise ValueError("with velocity prescribed on the whole boundary it must carry zero net flux "
                                 f"(it carries {flux:.3e} m^3/s): incompressible flow has nowhere to go"
                                 + common.net_flux_hint(problem, faces, u3, flux))
        self.keys = 4*(keys3//3) + keys3 % 3
        self.x = np.zeros(4*n)
        self.x[self.keys] = u3[keys3]
        self.free = np.setdiff1d(np.arange(4*n), self.keys)
        self.free_velocity = self.free[self.free % 4 != 3]
        self.problem, self.enclosed = problem, enclosed
        self.moments = problem.body_moments(body_force_density)
        self.traction = problem.traction_load(traction).reshape(n, 3)
        self.prescribed_tags = {}
        keyset = set(self.keys.tolist())
        for tag in (prescribed_velocity or {}):
            nodes = np.unique(np.asarray(mesh.tagged_faces[tag]))
            candidates = (4*nodes[:, None] + np.arange(3)).ravel().tolist()
            self.prescribed_tags[tag] = np.array(sorted(k for k in candidates if k in keyset), dtype=int)


def _layout(pattern):
    """(indptr, indices) of the interleaved 4-unknown matrix on the vertex-pair pattern: row 4 n + i holds, for each
    neighbour m of vertex n in column order, the columns 4 m .. 4 m + 3 (galerkin.core.p1csr.vector_csr with four
    unknowns per vertex)."""
    n, nptr = pattern.num_nodes, pattern.indptr
    degree = np.diff(nptr)
    component = np.arange(4)
    indptr = np.empty(4*n + 1, dtype=np.int64)
    indptr[:-1] = (16*nptr[:-1, None] + 4*degree[:, None]*component).reshape(-1)
    indptr[-1] = 16*pattern.nnz
    indices = np.empty(16*pattern.nnz, dtype=np.int64)
    row_node = np.repeat(np.arange(n, dtype=np.int64), degree)
    first = 16*nptr[row_node] + 4*(np.arange(pattern.nnz, dtype=np.int64) - nptr[row_node])
    for i in range(4):
        at = first + 4*i*degree[row_node]
        for j in range(4):
            indices[at + j] = 4*pattern.indices + j
    return indptr, indices


class State:
    """The system at one iterate: the Picard matrix ``picard`` and right side ``load`` (advecting velocity and
    parameters of the iterate, so that the residual is picard @ x - load), the Newton part ``newton`` (the
    Jacobian is picard + newton) and the parameters ``tau`` = (tau_M, tau_P, tau_C) per tetrahedron."""

    def __init__(self, picard, newton, load, tau):
        self.picard, self.newton, self.load, self.tau = picard, newton, load, tau


class System:
    """The stabilised P1/P1 Navier-Stokes system on a Setup: assembly, the linear solves and the normalized
    residual. Vectors are interleaved (4 N,)."""

    def __init__(self, setup, density):
        self.setup = setup
        problem = setup.problem
        self.problem = problem
        mesh = problem.mesh
        self.n = problem.nv
        self.tets = np.asarray(mesh.tets, dtype=np.int64)
        self.density = np.asarray(density, dtype=float)
        self.viscosity = np.asarray(problem.viscosity, dtype=float)
        self.sphere = 2*(3*problem.volumes/(4*np.pi))**(1/3)                       # h_e
        self.pattern = NodePattern(self.tets, self.n)
        self.indptr, self.indices = _layout(self.pattern)
        load = np.zeros((self.n, 4))
        load[:, :3] = setup.traction
        self.traction = load.ravel()
        self.mean = np.zeros(4*self.n)
        self.mean[3::4] = problem.mean

    # -- parameters ---------------------------------------------------------------------------------------------

    def tau(self, x):
        """(tau_M, tau_P, tau_C), each (T,), from the centroid velocity of the iterate x."""
        velocity = x.reshape(-1, 4)[:, :3]
        centre = velocity[self.tets].mean(axis=1)                                     # (T, 3)
        g = self.problem.gradients
        speed = np.linalg.norm(centre, axis=1)
        advective = np.sum(np.abs(np.einsum("ti,tai->ta", centre, g)), axis=1)          # 2 |u| / h_UGN
        rho, mu = self.density, self.viscosity
        tau_p = 1/np.hypot(rho*advective, 4*mu/self.sphere**2)
        moving = speed > 0
        h_ugn = np.where(moving, 2*speed/np.where(moving, advective, 1.0), 0.0)
        reynolds = rho*speed*h_ugn/(2*mu)
        tau_c = h_ugn/2*speed*np.minimum(reynolds/3, 1.0)
        factor = float(INJECT["tau_m_factor"])
        tau_p = tau_p*factor
        tau_m = rho*tau_p
        if not INJECT["pspg"]:
            tau_p = np.zeros_like(tau_p)
        if not INJECT["supg"]:
            tau_m = np.zeros_like(tau_m)
        if not INJECT["lsic"]:
            tau_c = np.zeros_like(tau_c)
        if INJECT["extra_density"]:
            tau_m, tau_p = rho*tau_m, rho*tau_p
        return tau_m, tau_p, tau_c

    # -- assembly -----------------------------------------------------------------------------------------------

    def _positions(self, t):
        """(C, 4, 4, 4, 4) positions [t, a, i, b, j] in the CSR data of the interleaved matrix."""
        pattern = self.pattern
        nptr = pattern.indptr
        degree = np.diff(nptr)
        r = np.repeat(t[:, :, None], 4, axis=2)
        q = pattern.position(r.ravel(), np.tile(t, (1, 4)).ravel()).reshape(r.shape)
        base = 16*nptr[r] + 4*(q - nptr[r])
        width = 4*degree[t]
        component = np.arange(4)
        return (base[:, :, None, :, None] + (width[:, :, None]*component)[:, :, :, None, None]
                + component[None, None, None, None, :])

    def _local(self, sl, X, w, tau, newton):
        """Element matrices (C, 4, 4, 4, 4) of the Picard system and of the Newton part, and the element loads
        (C, 4, 4), of the tetrahedra sl, at the iterate X (N, 4) with advecting velocity w (N, 3)."""
        tets = self.tets[sl]
        g = self.problem.gradients[sl]                                           # (C, 4, 3)
        V = self.problem.volumes[sl]
        rho, mu = self.density[sl], self.viscosity[sl]
        tau_m, tau_p, tau_c = (a[sl] for a in tau)
        F = self.setup.moments[sl]                                               # (C, 4, 3)
        W = w[tets]                                                              # (C, 4, 3)
        M = V[:, None, None]*_MASS
        wg = np.einsum("tci,tai->tca", W, g)                                     # w_c . g_a
        wbar_g = np.einsum("ti,tai->ta", W.mean(axis=1), g)                      # w_bar . g_a
        gg = np.einsum("tai,tbi->tab", g, g)
        count = len(tets)
        picard = np.zeros((count, 4, 4, 4, 4))
        # momentum rows, velocity columns: viscous, convection, SUPG (scalar on matching components), LSIC
        viscous = (gg[:, :, None, :, None]*_EYE3[None, None, :, None, :]
                   + np.einsum("taj,tbi->taibj", g, g))*(mu*V)[:, None, None, None, None]
        scalar = rho[:, None, None]*(np.einsum("tad,tdb->tab", M, wg)
                                     + tau_m[:, None, None]*np.einsum("tca,tcd,tdb->tab", wg, M, wg))
        lsic = np.einsum("tai,tbj->taibj", g, g)*(tau_c*rho*V)[:, None, None, None, None]
        picard[:, :, :3, :, :3] = viscous + scalar[:, :, None, :, None]*_EYE3[None, None, :, None, :] + lsic
        # momentum rows, pressure columns: -int p div v and SUPG grad p
        picard[:, :, :3, :, 3] = (-(V/4)[:, None, None, None]*g[:, :, :, None]
                                  + (tau_m*V)[:, None, None, None]*wbar_g[:, :, None, None]
                                  * np.transpose(g, (0, 2, 1))[:, None, :, :])
        # continuity rows: int q div u, PSPG rho (w . grad) u and grad p
        picard[:, :, 3, :, :3] = ((V/4)[:, None, None, None]*g[:, None, :, :]
                                  + (tau_p*rho*V)[:, None, None, None]*g[:, :, None, :]*wbar_g[:, None, :, None])
        picard[:, :, 3, :, 3] = (tau_p*V)[:, None, None]*gg
        load = np.zeros((count, 4, 4))
        load[:, :, :3] = F + tau_m[:, None, None]*np.einsum("tca,tci->tai", wg, F)
        load[:, :, 3] = tau_p[:, None]*np.einsum("tai,ti->ta", g, F.sum(axis=1))
        if not newton:
            return picard, None, load
        U = X[tets, :3]
        G = np.einsum("tci,tcj->tij", U, g)                                      # du_i/dx_j
        grad_p = np.einsum("tc,tci->ti", X[tets, 3], g)
        part = np.zeros_like(picard)
        wM = np.einsum("tca,tcb->tab", wg, M)
        MGU = np.einsum("tbd,tij,tdj->tbi", M, G, U)                              # int N_b (u . grad) u
        part[:, :, :3, :, :3] = (
            np.einsum("tab,tij->taibj", rho[:, None, None]*(M + tau_m[:, None, None]*wM), G)
            + tau_m[:, None, None, None, None]*np.einsum(
                "taj,tbi->taibj", g, rho[:, None, None]*MGU + (V/4)[:, None, None]*grad_p[:, None, :] - F))
        part[:, :, 3, :, :3] = ((tau_p*rho*V/4)[:, None, None]*np.einsum("tij,tai->taj", G, g))[:, :, None, :]
        return picard, part, load

    def state(self, x, advecting=None, newton=True):
        """The State at the iterate x; ``advecting`` (4 N,) replaces x as the advecting velocity and the source of
        the parameters (the Stokes start passes zeros)."""
        X = x.reshape(-1, 4)
        source = x if advecting is None else advecting
        w = source.reshape(-1, 4)[:, :3]
        tau = self.tau(source)
        nnz = 16*self.pattern.nnz
        picard_data = np.zeros(nnz)
        newton_data = np.zeros(nnz) if newton else None
        load = np.zeros((self.n, 4))
        for start in range(0, len(self.tets), _CHUNK):
            sl = slice(start, start + _CHUNK)
            t = self.tets[sl]
            picard, part, local_load = self._local(sl, X, w, tau, newton)
            positions = self._positions(t).reshape(-1)
            np.add.at(picard_data, positions, picard.reshape(-1))
            if newton:
                np.add.at(newton_data, positions, part.reshape(-1))
            np.add.at(load, t, local_load)
        shape = (4*self.n, 4*self.n)
        picard = sp.csr_matrix((picard_data, self.indices, self.indptr), shape=shape)
        newton_matrix = sp.csr_matrix((newton_data, self.indices, self.indptr), shape=shape) if newton else None
        return State(picard, newton_matrix, load.ravel() + self.traction, tau)

    # -- solves and residual ------------------------------------------------------------------------------------

    def solve(self, matrix, rhs, x):
        """The iterate with the prescribed values of x and the free unknowns of matrix @ y = rhs (rows of the free
        unknowns), and the gauge multiplier."""
        setup = self.setup
        free = setup.free
        y = x.copy()
        y[free] = 0.0
        y[setup.keys] = setup.x[setup.keys]
        block = matrix[free][:, free]
        b = (rhs - matrix @ y)[free]
        if setup.enclosed:
            c = sp.csr_matrix(self.mean[free][None, :])
            block = sp.bmat([[block, c.T], [c, None]])
            b = np.concatenate([b, np.zeros(1)])
        system = sp.csc_matrix(block)
        try:
            lu = splu(system, permc_spec=_ORDERING)
        except RuntimeError as exc:
            raise ValueError(f"Navier-Stokes linear solve failed: the matrix is singular ({exc})") from exc
        z = lu.solve(b)
        for _ in range(_REFINEMENT_STEPS):
            z += lu.solve(b - system @ z)
        residual = system @ z - b
        scale = max(np.max(abs(system) @ np.abs(z) + np.abs(b)), np.finfo(float).tiny)
        if not np.all(np.isfinite(z)) or np.max(np.abs(residual)) > 1e-10*scale:
            raise ValueError("Navier-Stokes linear solve failed the normalized residual tolerance (singular or "
                             "ill-conditioned)")
        y[free] = z[:len(free)]
        multiplier = float(z[-1]) if setup.enclosed else 0.0
        return y, multiplier

    def residual_vector(self, state, x, multiplier):
        """The discrete residual picard @ x - load (with the gauge multiplier on the continuity rows)."""
        return state.picard @ x - state.load + (multiplier*self.mean if self.setup.enclosed else 0.0)

    def residual(self, state, x, multiplier):
        """The normalized residual: momentum at the free velocity components, continuity and (enclosed) the gauge,
        each relative to the largest magnitude of the terms that make it up (galerkin._flow_residual)."""
        setup = self.setup
        r = self.residual_vector(state, x, multiplier)
        scale = abs(state.picard) @ np.abs(x) + np.abs(state.load)
        if setup.enclosed:
            scale = scale + abs(multiplier)*self.mean
        momentum = setup.free_velocity
        parts, scales = [r[momentum], r[3::4]], [scale[momentum], scale[3::4]]
        if setup.enclosed:
            parts.append(np.array([self.mean @ x]))
            scales.append(np.array([self.mean @ np.abs(x)]))
        return _flow_residual.normalized(parts, scales)


def density(mesh, value):
    """Mass density per tetrahedron of a Mesh3D (galerkin._navier_stokes3d_common.density)."""
    return ns_common.density(SimpleNamespace(linear_mesh=mesh), value)


def iterate(system, initial_velocity, *, picard_steps, picard_update, newton_steps, tolerance, stagnation, last,
            krylov=None, forcing=None, start_forcing=None):
    """Stokes start (or initial_velocity), Picard, then Newton; the iterate (4 N,), the multiplier and the
    residual history. The Picard and Newton rules are galerkin.navier_stokes3d's. ``krylov`` (solver="gmres", a
    galerkin._navier_stokes3d_p1_krylov.Krylov) replaces the direct linear solves, each to the relative residual
    forcing(r) after a nonlinear residual r (start_forcing for the Stokes start); their GMRES iteration counts go
    to last."""
    setup = system.setup
    n = system.n
    history = []
    iterations = []

    def solve(state, matrix, rhs, x, eta):
        if krylov is None:
            return system.solve(matrix, rhs, x)
        try:
            y, multiplier, count = krylov.solve(matrix, rhs, eta, state.tau)
        except krylov_module.LinearStall as exc:
            advice = krylov_module.stall_advice(system.problem.mesh, "use solver=\"direct\" or raise the Reynolds "
                                                                     "number gradually through initial_velocity")
            raise NavierStokesConvergenceError(
                f"the iterative linear solve did not converge: {exc}; {advice}", history) from exc
        iterations.append(count)
        return y, multiplier

    if initial_velocity is None:
        zero = np.zeros(4*n)
        start = system.state(zero, advecting=zero, newton=False)
        x, multiplier = solve(start, start.picard, start.load, setup.x, start_forcing)
        last["gmres_start_iterations"] = iterations.pop() if iterations else None
    else:
        given = np.asarray(initial_velocity, dtype=float)
        if given.shape != (n, 3) or not np.all(np.isfinite(given)):
            raise ValueError(f"initial_velocity must be a finite ({n}, 3) array at the vertices, as "
                             "NavierStokes3DResult.velocity with element_order=1")
        x = np.zeros((n, 4))
        x[:, :3] = given
        x = x.ravel()
        x[setup.keys] = setup.x[setup.keys]                    # the prescribed values replace the start's
        multiplier = 0.0
        last["gmres_start_iterations"] = None
    last["gmres_iterations"] = iterations
    state = system.state(x)
    r = system.residual(state, x, multiplier)
    if initial_velocity is None and r <= tolerance:
        last["picard_steps"] = 0
        return x, multiplier, history
    velocity = np.ones(4*n, dtype=bool)
    velocity[3::4] = False
    for _ in range(picard_steps):
        eta = None if forcing is None else forcing(r)
        x_next, multiplier = solve(state, state.picard, state.load, x, eta)
        update = (np.max(np.abs(x_next[velocity] - x[velocity]))
                  / max(np.max(np.abs(x_next[velocity])), np.finfo(float).tiny))
        x = x_next
        state = system.state(x)
        r = system.residual(state, x, multiplier)
        history.append(r)
        if r <= tolerance or update < picard_update:
            break
    last["picard_steps"] = len(history)
    slow = 0
    for _ in range(newton_steps):
        if r <= tolerance:
            break
        # J x_new = J x - R(x), with R(x) = picard @ x - load (the multiplier is solved for afresh)
        eta = None if forcing is None else forcing(r)
        x, multiplier = solve(state, state.picard + state.newton, state.newton @ x + state.load, x, eta)
        state = system.state(x)
        r_next = system.residual(state, x, multiplier)
        history.append(r_next)
        slow = slow + 1 if r_next > stagnation[1]*r else 0
        r = r_next
        if slow >= stagnation[0]:
            raise NavierStokesConvergenceError(
                f"Newton stagnated: {stagnation[0]} consecutive steps each reduced the residual by less than "
                f"{stagnation[1]} (last normalized residual {r:.3e})", history)
    if r > tolerance:
        raise NavierStokesConvergenceError(
            f"no convergence in {picard_steps} Picard and {newton_steps} Newton steps (normalized residual "
            f"{r:.3e} > {tolerance:g}); a Reynolds-number continuation through initial_velocity may help", history)
    return x, multiplier, history


# -- summaries ------------------------------------------------------------------------------------------------

def _owners(mesh, faces):
    """(F,) the tetrahedron that owns each exterior face (F, 3)."""
    on = np.zeros(mesh.num_nodes, dtype=bool)
    on[faces.ravel()] = True
    candidates = np.flatnonzero(on[mesh.tets].sum(axis=1) >= 3)
    local = np.sort(mesh.tets[candidates][:, OUTWARD_FACES].reshape(-1, 3), axis=1)
    query = np.sort(faces, axis=1)
    _, inverse = np.unique(np.vstack([local, query]), axis=0, return_inverse=True)
    inverse = inverse.ravel()
    owner = np.full(inverse.max() + 1, -1)
    owner[inverse[:len(local)]] = np.repeat(candidates, 4)
    found = owner[inverse[len(local):]]
    if np.any(found < 0):
        raise ValueError("a tagged face belongs to no tetrahedron of the mesh")
    return found


def wall_shear(problem, faces, velocity, pressure):
    """Tangential part of -sigma n on each face, from the constant velocity gradient of the tetrahedron that owns
    it and the mean pressure of the face's vertices (first order)."""
    mesh = problem.mesh
    owner = _owners(mesh, faces)
    corners = mesh.nodes[faces]
    cross = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    normals = cross/np.linalg.norm(cross, axis=1)[:, None]
    G = np.einsum("fci,fcj->fij", velocity[mesh.tets[owner]], problem.gradients[owner])
    p = pressure[faces].mean(axis=1)
    stress = (-p[:, None, None]*_EYE3 + problem.viscosity[owner][:, None, None]*(G + G.swapaxes(1, 2)))
    traction = -np.einsum("fij,fj->fi", stress, normals)
    return traction - np.sum(traction*normals, axis=1)[:, None]*normals


def summaries(problem, velocity, pressure):
    """The flow rate and wall shear stress of every nonempty face tag, and the viscous dissipation int 2 mu eps:eps
    of the P1 fields."""
    mesh = problem.mesh
    flow, shear = {}, {}
    u = velocity.ravel()
    for tag, faces in mesh.tagged_faces.items():
        if len(faces):
            flow[tag], _ = common.boundary_flux(problem, np.asarray(faces), u)
            shear[tag] = wall_shear(problem, np.asarray(faces), velocity, pressure)
    G = np.einsum("tci,tcj->tij", velocity[mesh.tets], problem.gradients)
    dissipation = float(np.sum(problem.viscosity*problem.volumes*np.sum((G + G.swapaxes(1, 2))**2, axis=(1, 2))/2))
    return flow, shear, dissipation


# -- residual forces ------------------------------------------------------------------------------------------

def residual_forces(mesh, velocity, pressure, *, mass_density, dynamic_viscosity, prescribed_velocity=None,
                    traction=None, body_force_density=None):
    """The force of the fluid on each prescribed_velocity tag (N), from the consistent stabilised residual at the
    P1/P1 solution (velocity (N, 3), pressure (N,), as solve_navier_stokes_3d(element_order=1) returns them):
    minus the sum of the momentum residual rows of the tag's prescribed velocity components (a vertex shared by
    two tags counts in both, as galerkin.transient_navier_stokes3d's wall_force).

    Returns a dict: ``forces`` {tag: (3,)}; ``prescribed`` (3,), the same sum over the union of the prescribed
    components (each once); ``traction`` (3,), the applied traction load; ``body`` (3,), int f; ``convection``
    (3,), int rho (u . grad) u; ``free`` (3,), the sum of the residual rows of the free velocity components. With
    constant test functions SUPG, PSPG and LSIC vanish, so prescribed + convection - body - traction = - free
    (zero up to the stopping residual)."""
    setup = Setup(mesh, dynamic_viscosity, prescribed_velocity, traction, body_force_density)
    system = System(setup, density(mesh, mass_density))
    x = np.zeros((mesh.num_nodes, 4))
    x[:, :3] = velocity
    x[:, 3] = pressure
    x = x.ravel()
    state = system.state(x, newton=False)
    r = state.picard @ x - state.load                  # momentum rows hold no gauge multiplier
    forces = {}
    for tag, keys in setup.prescribed_tags.items():
        force = np.zeros(3)
        np.add.at(force, keys % 4, -r[keys])
        forces[tag] = force
    prescribed = np.zeros(3)
    np.add.at(prescribed, setup.keys % 4, -r[setup.keys])
    free = np.zeros(3)
    np.add.at(free, setup.free_velocity % 4, r[setup.free_velocity])
    problem = setup.problem
    G = np.einsum("tci,tcj->tij", np.asarray(velocity)[mesh.tets], problem.gradients)
    mean_u = np.asarray(velocity)[mesh.tets].mean(axis=1)
    convection = np.einsum("t,tij,tj->i", system.density*problem.volumes, G, mean_u)
    return {"forces": forces, "prescribed": prescribed, "traction": setup.traction.sum(axis=0),
            "body": setup.moments.sum(axis=(0, 1)), "convection": convection, "free": free}
