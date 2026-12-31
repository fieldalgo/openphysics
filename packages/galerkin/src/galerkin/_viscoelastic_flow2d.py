# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The discrete steady viscoelastic flow system behind galerkin.viscoelastic_flow2d: assembly of the residual and its exact
Newton matrix, Newton's method with line search, and the continuation in the relaxation time.

Unknowns: the Taylor–Hood P2 velocity u and P1 pressure p of galerkin._stokes_common; the log-conformation
Psi = log c, continuous P1, three components (xx, xy, yy); the DEVSS-G velocity-gradient projection G, continuous
P1, four components G_cd ~ du_c/dx_d (00, 01, 10, 11); and the mean-pressure multiplier when the velocity is
prescribed on the whole boundary. With eta_a = eta_p the DEVSS-G added viscosity, the residuals are, for every test
function (36-point rule of galerkin.stokes on every triangle):

    momentum     int 2 (eta_s + eta_a) eps(u):eps(v) - int eta_a (G + G^T):grad v + int tau_p(Psi):grad v
                 + int rho (u . grad u) . v - int p div v - (body force and traction loads)
    continuity   -int q div u (+ the multiplier times int q, and the gauge row int p = 0, when enclosed)
    projection   int (G - grad u) : H
    constitutive int [lambda u . grad Psi - lambda Dlog(c)[G c + c G^T] + S(Psi)] (phi + tau_s u . grad phi)

with c = exp(Psi), tau_p = (eta_p / lambda)(exp(Psi) - I) and S(Psi) = Dlog(c)[P(c)]: Oldroyd-B I - exp(-Psi),
Giesekus adds alpha (exp(Psi) - 2 I + exp(-Psi)) (since Dlog(c)[c^k] = c^(k-1) for the commuting powers of c). The
constitutive row is the steady log-conformation equation u . grad Psi = Dlog(c)[L c + c L^T] - Dlog(c)[P(c)] / lambda
times lambda, with G in place of L = grad u (DEVSS-G). Nothing eigen-decomposes grad u: Dlog(exp Psi)[.] is the
closed form galerkin._log_conformation.log_derivative_at_exp. SUPG: tau_s = ((2 |u| / h)^2 + lambda^-2)^(-1/2) per
triangle, |u| the speed at its centroid and h its longest edge, frozen within a Newton step (the Newton matrix is
exact for the residual with that tau_s). Psi is held strongly (Dirichlet; the held rows and columns leave the Newton
system, so neither the constitutive row nor SUPG acts there) at every P1 vertex of the inflow edges (net inflow) of the
inflow tags, the corners shared with walls included, at the given inflow conformation; nothing is imposed on walls
or outflow, also when they share a tag with the inflow. The
DEVSS-G term is the symmetric form eta_a (2 eps(u) - G - G^T) : grad v; the deformation term of the constitutive
row uses L = G. Natural boundaries carry the total stress (-p I + 2 eta_s eps(u) + tau_p + the DEVSS-G term).

Newton matrix: the analytic blocks of the linear and bilinear terms, and the derivatives of the pointwise matrix
functions of Psi by complex steps (exact to rounding: the functions of galerkin._log_conformation are analytic and
complex-safe); the Giesekus and Oldroyd-B sources are linear in G, so their G derivatives are direct evaluations.

Its factorization: SuperLU in its own column order with partial pivoting, or, for DISSECTION_FROM unknowns or more, by
nested dissection of the mesh (galerkin.core.dissection), each part ending with its pressures, whose diagonal is zero.
That order is kept without exchanging rows, so the factor has the same size, about half of the other's, for every
state; an exchange allowed by the size of a pivot filled it five times as much at a small relaxation time, where
the stress couples to Psi by eta_p / lambda. Nothing proves that its pivots suffice, so the refined step counts only if its
backward error is at most DEFECT in every row; otherwise the first way answers. Near convergence the matrix hardly
changes, and the factor of an earlier step solves the new system by iterative refinement (REUSE) or is replaced.

Normalized residual: one part each for momentum (free velocity dofs), continuity, gauge, constitutive (free Psi dofs)
and the G projection, each divided by its own scale (the sum of the absolute values of its terms), the largest
ratio. Newton stops at TOLERANCE.

Module-level settings: TOLERANCE (the hook of amendment A4: tests of V1 (a) and V4 set it to 1e-13; the default
stays 1e-10). The test switches of the registered injections, always at their defaults otherwise: ROTATION_TERMS
(j1: False keeps only the symmetric part of G in the upper-convected term, which drops the rotation terms
W Psi - Psi W = Dlog(c)[W c - c W]), POLYMER_STRESS_FACTOR (j2: 0.5), EXPM1 (j3: False evaluates exp(-Psi) - I and
exp(Psi) - I by plain exp), GIESEKUS_FACTOR (j4: 0.5), MATRIX_FUNCTION_TANGENT (j7: False drops the Psi derivative
of the matrix-function part Dlog(c)[G c + c G^T] from the Newton matrix), RAISE_ON_FAILURE (j11: False returns the
last iterate instead of raising), CONTINUATION (j10: False solves one stage at the target relaxation time),
STEP_HALVING (j13: False gives up after the first failed stage).
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _electrostatics_p2 as _p2
from . import _log_conformation as lc
from ._navier_stokes_common import summed_pattern
from .core.dissection import nested_dissection

TOLERANCE = 1e-10               # normalized residual (amendment A4: the tests of V1 (a) and V4 set 1e-13)
NEWTON_STEPS = 30               # at most, per continuation stage
STAGNATION = (5, 0.9)           # this many consecutive steps each reducing the residual by less than this factor
LINE_SEARCH = 10                # at most this many step halvings
ARMIJO = 1e-4                   # a step s is accepted when the residual falls by the factor (1 - ARMIJO s)
STAGES = 4                      # continuation: lambda k / STAGES from the Stokes start
SMALLEST_STEP = 1.0 / 64        # the step is halved on failure down to lambda / 64
COMPLEX_STEP = 1e-30            # complex-step size for the pointwise matrix functions
ORDERING = "COLAMD"             # SuperLU column ordering of the Newton system
REFINEMENT_STEPS = 2            # iterative-refinement steps after each LU solve
DISSECTION_FROM = 20000         # free unknowns from which the Newton system is eliminated by nested dissection
DEFECT = 1e-13                  # there: the largest backward error, by rows, of a refined step; above it ORDERING answers
REUSE = (12, 0.3)               # there: the last factor serves again if at most so many refinements, each reducing the
#                                 backward error by this factor or more, bring it to DEFECT
BATCH = 128                     # triangles whose element values are computed together, so that they stay in the cache
# test switches of the registered injections (module docstring)
ROTATION_TERMS = True
POLYMER_STRESS_FACTOR = 1.0
EXPM1 = True
GIESEKUS_FACTOR = 1.0
MATRIX_FUNCTION_TANGENT = True
RAISE_ON_FAILURE = True
CONTINUATION = True
STEP_HALVING = True

def _einsum(*operands):
    return np.einsum(*operands, optimize=True)


_PSI = ((0, 0), (0, 1), (1, 1))                       # the three Psi components
_G = ((0, 0), (0, 1), (1, 0), (1, 1))                 # the four G components [c, d] = du_c/dx_d


def symmetric(P3):
    """(..., 2, 2) from the three components (xx, xy, yy) (..., 3)."""
    P3 = np.asarray(P3)
    out = np.empty(P3.shape[:-1] + (2, 2), dtype=P3.dtype)
    out[..., 0, 0], out[..., 1, 1] = P3[..., 0], P3[..., 2]
    out[..., 0, 1] = out[..., 1, 0] = P3[..., 1]
    return out


def components(M):
    """(..., 3) components (xx, xy, yy) of symmetric (..., 2, 2)."""
    return np.stack([M[..., 0, 0], 0.5 * (M[..., 0, 1] + M[..., 1, 0]), M[..., 1, 1]], axis=-1)


def _unit_psi():
    E = np.zeros((3, 2, 2))
    E[0, 0, 0] = E[2, 1, 1] = 1.0
    E[1, 0, 1] = E[1, 1, 0] = 1.0
    return E


def _stack3(parts):
    return np.stack(np.broadcast_arrays(*parts), axis=-1)


class Model:
    """The model constants of one stage: eta_p (Pa s), lambda (s), alpha (1, 0 for Oldroyd-B). Its functions take
    a galerkin._log_conformation.Exponential X of Psi and return the components (xx, xy, yy) in the last axis."""

    def __init__(self, eta_p, lam, alpha):
        self.eta_p, self.lam, self.alpha = float(eta_p), float(lam), float(alpha)

    @staticmethod
    def exp_minus_identity(X):
        """exp(Psi) - I (expm1 form unless the j3 switch is off)."""
        if EXPM1:
            return _stack3(X.minus_identity3())
        c = X.exp3()
        return _stack3((c[0] - 1.0, c[1], c[2] - 1.0))

    @staticmethod
    def exp_negative_minus_identity(X):
        if EXPM1:
            return _stack3(X.negative_minus_identity3())
        c = lc.Exponential(-X.P).exp3()
        return _stack3((c[0] - 1.0, c[1], c[2] - 1.0))

    def polymer_stress(self, X):
        """tau_p = (eta_p / lambda)(exp(Psi) - I), Pa."""
        return POLYMER_STRESS_FACTOR * (self.eta_p / self.lam) * self.exp_minus_identity(X)

    def relaxation(self, X):
        """S(Psi) = Dlog(c)[P(c)]: I - exp(-Psi), plus alpha (exp(Psi) - 2 I + exp(-Psi)) for Giesekus."""
        neg = self.exp_negative_minus_identity(X)
        out = -neg
        if self.alpha:
            out = out + GIESEKUS_FACTOR * self.alpha * (self.exp_minus_identity(X) + neg)
        return out

    @staticmethod
    def stretch(X, G):
        """Dlog(c)[G c + c G^T] with c = exp(Psi), G (..., 4) components (00, 01, 10, 11) (only sym(G) with the
        j1 switch off)."""
        g00, g01, g10, g11 = G[..., 0], G[..., 1], G[..., 2], G[..., 3]
        if not ROTATION_TERMS:
            g01 = g10 = 0.5 * (g01 + g10)
        c0, c1, c2 = X.exp3()
        # H = G c + (G c)^T
        hx = 2.0 * (g00 * c0 + g01 * c1)
        hy = g00 * c1 + g01 * c2 + g10 * c0 + g11 * c1
        hz = 2.0 * (g10 * c1 + g11 * c2)
        return _stack3(X.log_derivative3(hx, hy, hz))

    def source(self, X, G):
        """-lambda Dlog(c)[G c + c G^T] + S(Psi)."""
        return -self.lam * self.stretch(X, G) + self.relaxation(X)


class System:
    """The discrete system on one mesh: ``flow`` is the galerkin._navier_stokes_common.NavierStokes problem built
    with unit viscosity (its A is int 2 eps(u):eps(v)), ``eta_s`` the solvent viscosity, ``eta_p`` and ``alpha`` the
    model's, ``inflow`` {tag: (vertices, (K, 2, 2) conformations)}."""

    def __init__(self, flow, eta_s, eta_p, alpha, inflow, symmetry=()):
        self.flow = flow
        self.eta_s, self.eta_p, self.alpha = float(eta_s), float(eta_p), float(alpha)
        self.eta_a = float(eta_p)
        n1, n2 = flow.n1, flow.n2
        self.n1, self.n2 = n1, n2
        self.tri = np.asarray(flow.t)
        self.cells = flow.space.cells
        self.gauge = flow.enclosed()
        self.o_p = 2 * n2
        self.o_s = self.o_p + n1
        self.o_g = self.o_s + 3 * n1
        self.o_m = self.o_g + 4 * n1
        self.size = self.o_m + (1 if self.gauge else 0)
        grad, _area, _bary, _w, _pts = _p2.affine_geometry(flow.mesh)
        self.g1 = grad                                          # (T, 3, 2) P1 gradients
        self.w = flow.weights                                   # (T, Q)
        self.p1 = flow.p1_values                                # (Q, 3)
        self.p2 = flow.p2_values                                # (Q, 6)
        self.dN = flow.gradients                                # (T, Q, 6, 2)
        p = flow.mesh.nodes[self.tri]
        self.h = np.max(np.linalg.norm(p - np.roll(p, 1, axis=1), axis=2), axis=1)     # longest edge (T,)
        centre = np.full((1, 3), 1.0 / 3.0)
        self.p2_centre = _p2.basis(centre)[0]                   # (6,)
        self._fixed_pattern = None                              # of the Newton matrix, made with the first one
        self._elimination = None                                # its order, made with the first large system
        self.last_factor = None                                # and the last factor in that order, see _dissected_step
        self._index()
        self._constant()
        self._boundary(inflow, symmetry)

    # dof maps ---------------------------------------------------------------------------------------------
    def _index(self):
        n1, n2, tri, cells = self.n1, self.n2, self.tri, self.cells
        self.idx_u = np.stack([cells + c * n2 for c in range(2)], axis=1)                       # (T, 2, 6)
        self.idx_s = np.stack([tri + self.o_s + k * n1 for k in range(3)], axis=2)              # (T, 3a, 3k)
        self.idx_g = np.stack([tri + self.o_g + m * n1 for m in range(4)], axis=2)              # (T, 3a, 4m)
        self.idx_p = tri + self.o_p

    def _coo(self, rows, cols, vals):
        T = len(self.tri)
        r = np.broadcast_to(rows.reshape(T, -1, 1), vals.reshape(T, rows.reshape(T, -1).shape[1], -1).shape)
        c = np.broadcast_to(cols.reshape(T, 1, -1), r.shape)
        return r.ravel(), c.ravel(), vals.reshape(r.shape).ravel()

    def _matrix(self, parts):
        rows = np.concatenate([p[0] for p in parts])
        cols = np.concatenate([p[1] for p in parts])
        vals = np.concatenate([p[2] for p in parts])
        return sp.csr_matrix((vals, (rows, cols)), shape=(self.size, self.size))

    def _place(self, block, row0, col0):
        """A sparse block placed at (row0, col0) of the full system, as COO triplets."""
        block = sp.coo_matrix(block)
        return block.row + row0, block.col + col0, block.data

    # constant blocks ----------------------------------------------------------------------------------------
    def _constant(self):
        flow, w, p1, dN = self.flow, self.w, self.p1, self.dN
        n1, T = self.n1, len(self.tri)
        self.A1 = flow.A                                       # int 2 eps(u):eps(v) (unit viscosity)
        mass = _einsum("tq,qa,qb->tab", w, p1, p1)
        self.M1 = sp.csr_matrix((mass.ravel(), (np.repeat(self.tri, 3, axis=1).ravel(),
                                                np.tile(self.tri, (1, 3)).ravel())), shape=(n1, n1))
        # int phi_a dN_j/dx_f: the G-projection coupling, component (e, f) of G against u_e
        phi_dN = _einsum("tq,qa,tqjf->tajf", w, p1, dN)                   # (T, 3, 6, 2)
        self.phi_dN = phi_dN
        parts = []
        # momentum: (eta_s + eta_a) A1, B^T; continuity B; gauge
        parts.append(self._place((self.eta_s + self.eta_a) * self.A1, 0, 0))
        parts.append(self._place(flow.B.T, 0, self.o_p))
        parts.append(self._place(flow.B, self.o_p, 0))
        if self.gauge:
            mean = sp.csr_matrix(flow.mean[None, :])
            parts.append(self._place(mean.T, self.o_p, self.o_m))
            parts.append(self._place(mean, self.o_m, self.o_p))
        # momentum against G: -eta_a int (G + G^T)_cd dN_i/dx_d; G (e, f) enters (c, d) = (e, f) and (f, e)
        dev = np.zeros((T, 2, 6, 4, 3))
        Nphi = _einsum("tq,tqid,qb->tidb", w, dN, p1)                     # (T, 6, 2, 3)
        for m, (e, f) in enumerate(_G):
            dev[:, e, :, m, :] -= self.eta_a * Nphi[:, :, f, :]
            dev[:, f, :, m, :] -= self.eta_a * Nphi[:, :, e, :]
        self.dev_local = dev
        rows = self.idx_u                                                  # (T, 2, 6)
        cols = np.swapaxes(self.idx_g, 1, 2)                               # (T, 4m, 3b)
        parts.append(self._coo(rows, cols, dev))
        # projection: int G_m phi_a phi_b and -int phi_a du_e/dx_f
        for m, (e, f) in enumerate(_G):
            parts.append(self._place(self.M1, self.o_g + m * n1, self.o_g + m * n1))
            parts.append(self._coo(self.idx_g[:, :, m], self.idx_u[:, e, :], -phi_dN[..., f]))
        self.J_constant = self._matrix(parts)
        self.abs_constant = abs(self.J_constant)

    # boundary data ------------------------------------------------------------------------------------------
    def _boundary(self, inflow, symmetry):
        flow, n1, n2 = self.flow, self.n1, self.n2
        held = np.array(sorted(flow.held), dtype=int)
        fixed_u = np.concatenate([held, held + n2]) if len(held) else np.zeros(0, dtype=int)
        # symmetry tags (private, for the half-domain gates): u_y = 0 held, u_x and the shear traction free
        mirror = set()
        for tag in symmetry:
            for a, b in flow.tag_edges(tag, "symmetry").tolist():
                mirror.update((a, b, flow.space.edge_dof[(min(a, b), max(a, b))]))
        self.symmetry_dofs = np.array(sorted(d for d in mirror if d not in flow.held), dtype=int)
        fixed_u = np.concatenate([fixed_u, self.symmetry_dofs + n2]).astype(int)
        self.u_values = np.zeros(2 * n2)
        if len(held):
            values = np.array([flow.held[d] for d in held.tolist()])
            self.u_values[held], self.u_values[held + n2] = values[:, 0], values[:, 1]
        vertices, psi = [], []
        seen = set()
        for _tag, (verts, conf) in inflow.items():
            logs = components(lc.logm(conf))
            for v, value in zip(verts.tolist(), logs):
                if v not in seen:
                    seen.add(v)
                    vertices.append(v)
                    psi.append(value)
        self.inflow_vertices = np.array(vertices, dtype=int)
        self.inflow_psi = np.array(psi, dtype=float).reshape(-1, 3)        # (V, 3) components of log c
        fixed_s = (np.concatenate([self.inflow_vertices + self.o_s + k * n1 for k in range(3)])
                   if len(vertices) else np.zeros(0, dtype=int))
        self.fixed = np.concatenate([fixed_u, fixed_s]).astype(int)
        free = np.ones(self.size, dtype=bool)
        free[self.fixed] = False
        self.free = np.flatnonzero(free)
        self.free_mask = free

    def psi_dofs(self):
        """(V, 3) global indices of the held Psi components."""
        return np.stack([self.inflow_vertices + self.o_s + k * self.n1 for k in range(3)], axis=1)

    # fields ---------------------------------------------------------------------------------------------------
    def split(self, x):
        n1, n2 = self.n1, self.n2
        u = x[:2 * n2]
        p = x[self.o_p:self.o_p + n1]
        psi = x[self.o_s:self.o_g].reshape(3, n1).T                       # (n1, 3)
        G = x[self.o_g:self.o_m].reshape(4, n1).T                         # (n1, 4)
        mult = float(x[self.o_m]) if self.gauge else 0.0
        return u, p, psi, G, mult

    def fields(self, x):
        """Quadrature-point fields: u (T,Q,2), grad u (T,Q,2,2), Psi (T,Q,2,2), grad Psi (T,3k,2) (constant per
        triangle), G (T,Q,2,2)."""
        u, _p, psi, G, _m = self.split(x)
        n2 = self.n2
        uc = np.stack([u[:n2][self.cells], u[n2:][self.cells]], axis=-1)      # (T, 6, 2)
        uq = _einsum("qi,tic->tqc", self.p2, uc)
        gradu = _einsum("tqid,tic->tqcd", self.dN, uc)
        pe = psi[self.tri]                                                    # (T, 3a, 3k)
        psiq = symmetric(_einsum("qa,tak->tqk", self.p1, pe))
        gpsi = _einsum("tad,tak->tkd", self.g1, pe)
        Gq = _einsum("qa,tam->tqm", self.p1, G[self.tri]).reshape(len(self.tri), -1, 2, 2)
        return uq, gradu, psiq, gpsi, Gq

    def supg(self, x, lam):
        """tau_s per triangle (s): ((2 |u| / h)^2 + lambda^-2)^(-1/2), |u| at the centroid, h the longest edge."""
        u = x[:2 * self.n2]
        uc = np.stack([u[:self.n2][self.cells] @ self.p2_centre, u[self.n2:][self.cells] @ self.p2_centre], axis=1)
        speed = np.hypot(uc[:, 0], uc[:, 1])
        return 1.0 / np.sqrt((2.0 * speed / self.h) ** 2 + 1.0 / lam ** 2)

    # residual -------------------------------------------------------------------------------------------------
    def residual(self, x, model, tau_s, scales=False):
        """The residual vector (size) and, with ``scales``, the per-row scales (sums of absolute term values)."""
        flow, n2, u = self.flow, self.n2, x[:2 * self.n2]
        velocity, psi, G = self._element_values(x)
        T = len(self.tri)
        local_u, local_s = np.empty((T, 2, 6)), np.empty((T, 3, 3))
        size_u, size_s = (np.empty((T, 2, 6)), np.empty((T, 3, 3))) if scales else (None, None)
        for start in range(0, T, BATCH):
            part = slice(start, start + BATCH)
            w, dN = self.w[part], self.dN[part]
            uq = self.p2 @ velocity[part]                                            # (t, Q, 2)
            X = lc.Exponential(symmetric(self.p1 @ psi[part]))
            tau = symmetric(model.polymer_stress(X))
            local_u[part] = _einsum("tq,tqcd,tqid->tci", w, tau, dN)
            # constitutive
            gpsi = np.swapaxes(psi[part], 1, 2) @ self.g1[part]                      # (t, 3k, 2)
            conv = model.lam * (uq @ np.swapaxes(gpsi, 1, 2))                        # (t, Q, 3k)
            stretch = model.lam * model.stretch(X, self.p1 @ G[part])
            relax = model.relaxation(X)
            W = self._test(uq, self.g1[part], tau_s[part])
            weighted = np.swapaxes(w[..., None] * W, 1, 2)                           # (t, 3a, Q)
            local_s[part] = weighted @ (conv - stretch + relax)
            if scales:
                size_u[part] = _einsum("tq,tqcd,tqid->tci", w, np.abs(tau), np.abs(dN))
                size_s[part] = np.abs(weighted) @ (np.abs(conv) + np.abs(stretch) + np.abs(relax))
        R = self.J_constant @ x
        R[:2 * n2] -= flow.load
        C = flow.oseen(u) if np.any(flow.weights_rho) else None                      # none in creeping flow
        if C is not None:
            R[:2 * n2] += C @ u
        R += self._scatter_u(local_u) + self._scatter_s(local_s)
        if not scales:
            return R
        S = self.abs_constant @ np.abs(x)
        S[:2 * n2] += np.abs(flow.load)
        if C is not None:
            S[:2 * n2] += abs(C) @ np.abs(u)
        S += self._scatter_u(size_u) + self._scatter_s(size_s)
        return R, S

    def _element_values(self, x):
        """u (T, 6, 2), Psi (T, 3a, 3k) and G (T, 3a, 4m) at the triangles' nodes."""
        u, _p, psi, G, _mult = self.split(x)
        return np.stack([u[:self.n2][self.cells], u[self.n2:][self.cells]], axis=-1), psi[self.tri], G[self.tri]

    def _test(self, uq, g1, tau_s):
        """The SUPG test functions phi_a + tau_s u . grad phi_a at the quadrature points (t, Q, 3) of triangles with the
        gradients g1 (t, 3, 2)."""
        return self.p1[None] + tau_s[:, None, None] * (uq @ np.swapaxes(g1, 1, 2))

    def _scatter_u(self, local):
        """Global vector from velocity-row element values (T, 2c, 6i)."""
        return np.bincount(self.idx_u.ravel(), weights=local.ravel(), minlength=self.size)

    def _scatter_s(self, local):
        """Global vector from Psi-row element values (T, 3a, 3k)."""
        return np.bincount(self.idx_s.ravel(), weights=local.ravel(), minlength=self.size)

    def normalized(self, x, model, tau_s, vector=False):
        """The normalized residual: the largest of the parts' max |r| / max scale (and the residual vector, with
        ``vector``)."""
        R, S = self.residual(x, model, tau_s, scales=True)
        if not np.all(np.isfinite(R)):
            return (np.inf, R) if vector else np.inf
        n2 = self.n2
        mask = self.free_mask
        parts = [np.arange(0, 2 * n2), np.arange(self.o_p, self.o_s), np.arange(self.o_s, self.o_g),
                 np.arange(self.o_g, self.o_m)]
        if self.gauge:
            parts.append(np.array([self.o_m]))
        out = 0.0
        for rows in parts:
            rows = rows[mask[rows]]
            if not len(rows):
                continue
            scale = max(float(np.max(S[rows])), np.finfo(float).tiny)
            out = max(out, float(np.max(np.abs(R[rows]))) / scale)
        return (out, R) if vector else out

    # Newton matrix ---------------------------------------------------------------------------------------------
    def jacobian(self, x, model, tau_s):
        """The exact derivative of ``residual`` at x (tau_s frozen), as a CSR matrix (size, size). Its pattern is always
        the same, with the entries that happen to be zero."""
        flow = self.flow
        u = x[:2 * self.n2]
        velocity, psi, G = self._element_values(x)
        T = len(self.tri)
        blocks = np.empty((T, 6 * 2 * 9)), np.empty((T, 81)), np.empty((T, 108)), np.empty((T, 108))
        for start in range(0, T, BATCH):
            part = slice(start, start + BATCH)
            for block, local in zip(blocks, self._element_blocks(
                    part, self.p2 @ velocity[part], symmetric(self.p1 @ psi[part]),
                    np.swapaxes(psi[part], 1, 2) @ self.g1[part], self.p1 @ G[part], model, tau_s[part])):
                block[part] = local.reshape(len(local), -1)
        indices, indptr, constant, gather, elements, flow_entries = self._pattern()
        data = np.zeros(len(indices))
        data[constant] = self.J_constant.data
        data[elements] = gather @ np.concatenate([block.ravel() for block in blocks])
        if np.any(flow.weights_rho):                                          # else creeping flow
            convection = flow.newton_part(u).data
            convection[flow_entries[1]] += flow.oseen(u).data
            data[flow_entries[0]] += convection
        return sp.csr_matrix((data, indices.copy(), indptr.copy()), shape=(self.size, self.size))

    def _pattern(self):
        """(indices, indptr, constant, gather, elements, flow_entries): the pattern of the Newton matrix; the places in it
        of J_constant and of the entries that ``_element_blocks`` add up to with ``gather``; and those of the flow's
        convection, with the places of its oseen part in its newton_part. No entry has values of two of the first two."""
        if self._fixed_pattern is None:
            psi_of = np.swapaxes(self.idx_s, 1, 2)
            pairs = ((self.idx_u, psi_of), (self.idx_s, self.idx_s), (self.idx_s, self.idx_g), (self.idx_s, self.idx_u))
            T = len(self.tri)
            rows, cols = (np.concatenate([np.broadcast_to(k, (T, r.shape[1], c.shape[1])).ravel() for r, c, k in
                                          ((r, c, r[:, :, None] if side == 0 else c[:, None, :]) for r, c in
                                           ((r.reshape(T, -1), c.reshape(T, -1)) for r, c in pairs))])
                          for side in (0, 1))
            at_elements = summed_pattern(rows, cols, self.size)
            still = np.zeros(2 * self.n2)
            newton, oseen = self.flow.newton_part(still), self.flow.oseen(still)

            def ones(indices, indptr):
                rows = len(indptr) - 1
                return sp.csr_matrix((np.ones(len(indices)), indices, np.concatenate(
                    [indptr, np.full(self.size - rows, indptr[-1])])), shape=(self.size, self.size))

            def places(inner, outer):
                """The places in ``outer`` of the entries of ``inner``, whose pattern is a part of its."""
                marked = outer.copy()
                marked.data = np.ones(outer.nnz)
                marked = marked + inner                               # the same sorted pattern, 2 where inner has an entry
                return np.flatnonzero(marked.data == 2.0)

            own = [ones(m.indices, m.indptr) for m in (self.J_constant, newton, oseen)] + [ones(*at_elements[:2])]
            whole = own[0] + own[1] + own[3]
            self._fixed_pattern = (whole.indices, whole.indptr, places(own[0], whole), at_elements[2], places(own[3], whole),
                                   (places(own[1], whole), places(own[2], own[1])))
        return self._fixed_pattern

    def _element_blocks(self, part, uq, psiq, gpsi, G4, model, tau_s):
        """The element matrices of the triangles ``part`` that change with the state: momentum against Psi
        (t, 2c, 6i, 3l, 3b); the constitutive rows against Psi (t, 3a, 3k, 3b, 3l), G (t, 3a, 3k, 3b, 4m) and the velocity
        (t, 3a, 3k, 2c, 6j)."""
        w, dN, p1, p2, g1 = self.w[part], self.dN[part], self.p1, self.p2, self.g1[part]
        h = COMPLEX_STEP
        E = _unit_psi()
        shifted = psiq[None] + 1j * h * E[:, None, None]                    # (3l, t, Q, 2, 2)
        # d tau_p / d Psi_l: (t, Q, 2, 2, 3l)
        Xs = lc.Exponential(shifted)
        dtau = np.moveaxis(symmetric(model.polymer_stress(Xs).imag / h), 0, -1)
        # d source_k / d Psi_l (t, Q, 3k, 3l) and d source_k / d G_m (t, Q, 3k, 4m)
        if MATRIX_FUNCTION_TANGENT:
            dsrc = model.source(Xs, G4[None]).imag / h
        else:
            dsrc = model.relaxation(Xs).imag / h
        dsrc = np.moveaxis(dsrc, 0, -1)
        X = lc.Exponential(psiq)
        dG = -model.lam * model.stretch(X, np.eye(4)[:, None, None, :])
        dG = np.moveaxis(dG, 0, -1)
        W = self._test(uq, g1, tau_s)                                       # (t, Q, 3a)
        ugphi = _einsum("tqd,tbd->tqb", uq, g1)                             # (t, Q, 3b)
        wW = w[..., None] * W
        # momentum rows: Psi (d tau)
        inner = _einsum("tqcdl,tqid->tcilq", w[..., None, None, None] * dtau, dN)    # (t, 2, 6, 3l, Q)
        stress = inner @ p1                                                      # (t, 2, 6, 3l, 3b)
        # constitutive rows (t, a, k, ...)
        conv_kl = model.lam * _einsum("tqa,tqb->tab", wW, ugphi)            # (t, 3a, 3b), times delta_kl
        by_psi = _einsum("tqa,tqkl,qb->takbl", wW, dsrc, p1)
        for k in range(3):
            by_psi[:, :, k, :, k] += conv_kl
        by_gradient = _einsum("tqa,tqkm,qb->takbm", wW, dG, p1)              # (t, 3a, 3k, 3b, 4m)
        conv = model.lam * _einsum("tqd,tkd->tqk", uq, gpsi)
        total = conv + model.source(X, G4)
        by_velocity = model.lam * _einsum("tqa,qj,tkc->takcj", wW, p2, gpsi)  # (t, 3a, 3k, 2c, 6j)
        by_velocity += _einsum("tq,tqk,qj,tac->takcj", w * tau_s[:, None], total, p2, g1)
        return stress, by_psi, by_gradient, by_velocity
    # solve ------------------------------------------------------------------------------------------------------
    def _dissected_step(self, J, b):
        """The solution of J d = b at the free unknowns by the nested-dissection factor, this matrix's or an earlier one's
        (module docstring), or None when its backward error, the largest |b - J d| / (|J| |d| + |b|) over the rows, is above
        DEFECT."""
        if self._elimination is None:
            free, n1, n2 = self.free[:len(self.free) - self.gauge], self.n1, self.n2
            entity = np.concatenate([np.arange(n2)] * 2 + [np.arange(n1)] * 8)[free]           # vertex or edge
            pattern = J[free][:, free]
            pattern.data = np.ones(pattern.nnz)
            order = nested_dissection(pattern + pattern.T, np.column_stack([self.flow.coords[entity], np.zeros(len(free))]),
                                      entity, (free >= self.o_p) & (free < self.o_s))
            if self.gauge:                             # the multiplier couples to every pressure: it goes last
                order = np.append(order, len(free))
            # the places of the entries of the ordered system, by columns
            numbered = J.copy()
            numbered.data = np.arange(J.nnz, dtype=float)
            chosen = self.free[order]
            ordered = numbered[chosen][:, chosen].tocsc()
            ordered.sort_indices()
            self._elimination = order, ordered.indices, ordered.indptr, ordered.data.astype(np.int64)
        order, indices, indptr, places = self._elimination
        n = len(order)
        A = sp.csc_matrix((J.data[places], indices, indptr), shape=(n, n))
        absolute, right = abs(A), b[order]

        def defect(d):
            """(the residual, the backward error) of d."""
            rest = right - A @ d
            size = absolute @ np.abs(d) + np.abs(right)
            if not np.all(np.isfinite(size)):
                return rest, np.inf
            return rest, float(np.max(np.abs(rest) / np.where(size > 0, size, 1.0)))

        d, error = None, np.inf
        if self.last_factor is not None:                       # near convergence the matrix hardly changes
            d = self.last_factor.solve(right)
            rest, error = defect(d)
            for _ in range(REUSE[0]):
                if error <= DEFECT:
                    break
                d += self.last_factor.solve(rest)
                before = error
                rest, error = defect(d)
                if not error <= REUSE[1] * before:
                    break
        if not error <= DEFECT:
            self.last_factor = None                            # its memory is free before the next one
            try:
                lu = splu(A, permc_spec="NATURAL", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
            except RuntimeError:
                return None
            d = lu.solve(right)
            for _ in range(REFINEMENT_STEPS):
                d += lu.solve(right - A @ d)
            if not defect(d)[1] <= DEFECT:
                return None
            self.last_factor = lu
        out = np.empty(n)
        out[order] = d
        return out

    def release(self):
        """Drop what only another Newton step would use again, for a caller that keeps the system after the solve."""
        self._fixed_pattern = self._elimination = self.last_factor = None

    def newton_step(self, x, model, tau_s, R=None):
        """The Newton update (size,) with zero at the held dofs; None if the factorization fails or is not finite.
        R: the residual at x with this tau_s, if already evaluated."""
        if R is None:
            R = self.residual(x, model, tau_s)
        J = self.jacobian(x, model, tau_s)
        free = self.free
        b = -R[free]
        d = self._dissected_step(J, b) if len(free) >= DISSECTION_FROM else None
        if d is None:
            A = J[free][:, free].tocsc()
            A.eliminate_zeros()
            try:
                lu = splu(A, permc_spec=ORDERING)
            except RuntimeError:
                return None
            d = lu.solve(b)
            for _ in range(REFINEMENT_STEPS):
                d += lu.solve(b - A @ d)
        if not np.all(np.isfinite(d)):
            return None
        out = np.zeros(self.size)
        out[free] = d
        return out


def newton(system, model, x, history):
    """Newton with line search for one stage from x; the converged state, or None (history extended either way)."""
    tau_s = system.supg(x, model.lam)
    r, R = system.normalized(x, model, tau_s, vector=True)
    if not np.isfinite(r):
        return None
    if r <= TOLERANCE:
        return x
    slow = 0
    for _ in range(NEWTON_STEPS):
        d = system.newton_step(x, model, tau_s, R)
        if d is None:
            history.append(np.inf)
            return None
        step, accepted = 1.0, False
        r_t = np.inf
        for _halving in range(LINE_SEARCH + 1):
            x_t = x + step * d
            r_t = system.normalized(x_t, model, tau_s)            # tau_s frozen within the step
            if np.isfinite(r_t) and r_t <= (1 - ARMIJO * step) * r:
                accepted = True
                break
            step *= 0.5
        if not accepted:
            history.append(r_t if np.isfinite(r_t) else np.inf)
            return None
        x = x_t
        tau_s = system.supg(x, model.lam)                         # the next step's tau_s
        r_new, R = system.normalized(x, model, tau_s, vector=True)
        if not np.isfinite(r_new):
            history.append(np.inf)
            return None
        history.append(r_new)
        slow = slow + 1 if r_new > STAGNATION[1] * r else 0
        r = r_new
        if r <= TOLERANCE:
            return x
        if slow >= STAGNATION[0]:
            return None
    return None


def continuation(system, eta_p, alpha, lam, start, lam_start, error_class):
    """Continuation in lambda from ``start`` (a full state at lam_start; its held Psi values are those of the start)
    to lam: stages lam_start + s (lam - lam_start), s = k / STAGES, halving the step on failure down to
    SMALLEST_STEP. The held Psi values follow s from the start's to the inflow conformation's logarithm. Returns
    (x, history, tried, converged); raises error_class(message, history, tried, last) on failure."""
    history, tried, converged = [], [], []
    dofs = system.psi_dofs()
    psi_start = start[dofs] if len(dofs) else np.zeros((0, 3))
    x_done, s_done = start.copy(), 0.0
    step = 1.0 / STAGES if CONTINUATION else 1.0
    last_x = start
    while s_done < 1.0:
        s = min(1.0, s_done + step)
        lam_s = lam_start + s * (lam - lam_start)
        tried.append(lam_s)
        x0 = x_done.copy()
        if len(dofs):
            x0[dofs] = psi_start + s * (system.inflow_psi - psi_start)
        before = len(history)
        result = newton(system, Model(eta_p, lam_s, alpha), x0, history)
        system.last_factor = None                                # not kept with the result, nor for another stage
        if result is not None:
            x_done, s_done = result, s
            converged.append(lam_s)
            continue
        last_x = x0
        if STEP_HALVING and step / 2 >= SMALLEST_STEP * (1 - 1e-12):
            step /= 2
            continue
        if not RAISE_ON_FAILURE:
            return last_x, history, tried, converged
        last = converged[-1] if converged else None
        residual = history[-1] if len(history) > before else float("nan")
        if converged:
            message = (f"Newton's method did not converge at the relaxation time {lam_s:.6g} s (normalized residual "
                       f"{residual:.3e}, tolerance {TOLERANCE:g}) with the continuation step down to "
                       f"{SMALLEST_STEP:g} of the target; the last converged relaxation time is {last:.6g} s. This is "
                       "the high-Weissenberg-number problem: a steady solution may not exist or not be resolved on "
                       "this mesh at this Weissenberg number. No partial result is returned.")
        else:
            message = (f"Newton's method did not converge from the Stokes start at the relaxation time {lam_s:.6g} s "
                       f"(normalized residual {residual:.3e}, tolerance {TOLERANCE:g}); no relaxation time "
                       "converged. No partial result is returned.")
        raise error_class(message, history, tried, last)
    system.release()
    return x_done, history, tried, converged
