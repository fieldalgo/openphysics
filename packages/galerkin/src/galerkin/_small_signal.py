# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small-signal AC analysis of the box/Scharfetter–Gummel drift–diffusion solver at a converged bias point.

Complex values are in ``exp(-i omega t)``. The linearised system is ``(J + s M) x = b v`` with ``s = -i omega``:
``J`` is the steady Jacobian of the stacked residual (psi, delta_n, delta_p in V_T units), ``M`` the derivative of
the lumped box charges ``e V_i n_i`` and ``e V_i p_i`` (with their psi columns, the same box volumes as Poisson), and
``ref`` stays at its DC value. A small-signal voltage ``v`` (volts) on an ohmic contact sets ``psi = delta_n =
delta_p = v / V_T`` on its nodes, on a gate ``psi = v / V_T``.

The inward terminal current is the linearised contact carrier residual plus ``-i omega Q``, with ``Q`` the
electrode charge: the Poisson residual summed over the contact's nodes (Gauss's law on their boxes).
"""
import numpy as np
from scipy.constants import e as ELEMENTARY_CHARGE, epsilon_0

from .core.solve import solve as _sparse_solve, spd_options as _symmetric_order
from .core.sparse import CooMatrix

EPS = np.finfo(float).eps
#: amendment 1: the corner-frequency search bracket (Hz), grid density and bisection tolerance
CORNER_BRACKET = (1.0, 1e13)
CORNER_POINTS_PER_DECADE = 20
CORNER_TOLERANCE = 1e-9
#: a sign change is a corner only if -Im Y / Re Y - 1 is within this of 0 at the end of its bisection
CORNER_MATCH = 1e-6
#: amendment 3: the elimination order of the J + s M solves, as the Newton step's ("symmetric": the minimum-degree
#: order of A + A^T with the diagonal as pivots; "default": SciPy's COLAMD with partial pivoting)
ORDER = "symmetric"
#: the rounding scale counts this many roundings per term, as the steady contact currents do
ROUNDING_FACTOR = 64.0


def storage(problem, state):
    """``M`` in the stacked unknowns: the scaled continuity residual gains ``-w dn/dt`` (electrons) and
    ``+w dp/dt`` (holes), ``w = V_i / (V_T mu0)`` in the residual's units, with ``dn = n (dpsi - ddelta_n)`` and
    ``dp = p (ddelta_p - dpsi)``."""
    N, Ns, s = problem.N, problem.Ns, problem.s
    n, p = problem.densities(state)
    w = problem.vol[s] / (problem.vt * problem.mu)
    rn = N + np.arange(Ns)
    rp = N + Ns + np.arange(Ns)
    rows = np.concatenate([rn, rn, rp, rp])
    cols = np.concatenate([s, rn, s, rp])
    vals = np.concatenate([-w * n[s], w * n[s], -w * p[s], w * p[s]])
    return CooMatrix(rows.astype(np.int64), cols.astype(np.int64), vals, (N + 2 * Ns, N + 2 * Ns))


def _matvec(A, x):
    prod = A.values * x[A.cols]
    if not np.iscomplexobj(prod):
        return np.bincount(A.rows, prod, minlength=A.shape[0])
    return (np.bincount(A.rows, prod.real, minlength=A.shape[0])
            + 1j * np.bincount(A.rows, prod.imag, minlength=A.shape[0]))


def _abs_matvec(A, x):
    return np.bincount(A.rows, np.abs(A.values) * np.abs(x[A.cols]), minlength=A.shape[0])


def _factor(A):
    """The SuperLU factor of ``A`` with the elimination order ``ORDER``; an exactly singular symmetric-order factor
    takes the default options (as the Newton step's ``galerkin._drift_diffusion._newton_solve``). The factor also
    serves the transposed solves of the adjoint rounding scale."""
    from scipy.sparse import coo_array
    from scipy.sparse.linalg import splu
    matrix = coo_array((A.values, (A.rows, A.cols)), shape=A.shape).tocsc()
    if ORDER != "default":
        try:
            return splu(matrix, **_symmetric_order())
        except RuntimeError:
            pass
    try:
        return splu(matrix)
    except RuntimeError as exc:
        raise ValueError(f"singular sparse matrix: {exc}") from exc




class Linearisation:
    """The matrices of one converged bias point and the contacts' small-signal boundary values."""

    def __init__(self, problem, state, contacts):
        self.problem = problem
        N, Ns, s_index = problem.N, problem.Ns, problem.d.semi_index
        self.N, self.Ns = N, Ns
        self.jac, self.is_fixed = problem.jacobian(state, dirichlet=True)
        self.raw, _ = problem.jacobian(state, dirichlet=False)
        self.M = storage(problem, state)
        free = ~self.is_fixed[self.M.rows]
        self.M_free = CooMatrix(self.M.rows[free], self.M.cols[free], self.M.values[free], self.M.shape)
        self.unit = ELEMENTARY_CHARGE * problem.vt * problem.c0 * problem.mu     # A/m per scaled current
        self.charge_unit = epsilon_0 * problem.vt                                # C/m per scaled Poisson residual
        self.contacts = {name: (np.asarray(nodes), kind) for name, nodes, kind, _ in problem.d.contacts}
        self.driven = tuple(contacts)
        size = N + 2 * Ns
        self.boundary = {}
        for name in self.contacts:
            nodes, kind = self.contacts[name]
            b = np.zeros(size)
            b[nodes] = 1.0 / problem.vt
            if kind == "ohmic":
                b[N + s_index[nodes]] = 1.0 / problem.vt
                b[N + Ns + s_index[nodes]] = 1.0 / problem.vt
            self.boundary[name] = b

    def solve(self, s, rhs):
        """``x`` with ``(J + s M) x = rhs`` (Dirichlet rows: identity), rows equilibrated by their modulus; ``rhs`` is
        one vector or a matrix of columns, all solved with one factorisation. Returns (x, residual)."""
        values = np.concatenate([self.jac.values.astype(complex), s * self.M_free.values])
        rows = np.concatenate([self.jac.rows, self.M_free.rows])
        cols = np.concatenate([self.jac.cols, self.M_free.cols])
        scale = np.zeros(self.jac.shape[0])
        np.maximum.at(scale, rows, np.abs(values))
        scale[scale == 0.0] = 1.0
        A = CooMatrix(rows, cols, values / scale[rows], self.jac.shape)
        column = rhs.ndim == 1
        B = (rhs[:, None] if column else rhs) / scale[:, None]
        lu = _factor(A)
        x = lu.solve(np.asarray(B, dtype=np.result_type(A.values, B)))
        self._last = (s, lu, scale)
        residual = np.stack([_matvec(A, x[:, k]) - B[:, k] for k in range(B.shape[1])], axis=1) * scale[:, None]
        return (x[:, 0], residual[:, 0]) if column else (x, residual)

    def terminal(self, x, s):
        """{contact: (inward current, real-part rounding scale, imaginary-part rounding scale)} in A/m for the
        small-signal solution ``x`` at ``s = -i omega``."""
        N, Ns, s_index = self.N, self.Ns, self.problem.d.semi_index
        jx = _matvec(self.raw, x)
        jre, jim = _abs_matvec(self.raw, x.real), _abs_matvec(self.raw, x.imag)
        out = {}
        for name, (nodes, kind) in self.contacts.items():
            q = self.charge_unit * complex(np.sum(jx[nodes]))
            q_re = self.charge_unit * float(np.sum(jre[nodes]))
            q_im = self.charge_unit * float(np.sum(jim[nodes]))
            if kind == "ohmic":
                k = s_index[nodes]
                rows = np.concatenate([N + k, N + Ns + k])
                cond = self.unit * complex(np.sum(jx[rows]))
                c_re = self.unit * float(np.sum(jre[rows]))
                c_im = self.unit * float(np.sum(jim[rows]))
            else:
                cond, c_re, c_im = 0.0, 0.0, 0.0
            omega = abs(s)
            current = cond + s * q
            out[name] = (current, ROUNDING_FACTOR * EPS * (c_re + omega * q_im),
                         ROUNDING_FACTOR * EPS * (c_im + omega * q_re))
        return out

    def laplace_weights(self):
        """{contact: u}: the eps-weighted discrete-harmonic weight, 1 on the contact's nodes and 0 on every other
        contact's, for the weighted displacement current."""
        if getattr(self, "_laplace", None) is not None:
            return self._laplace
        p = self.problem
        N = self.N
        fixed = np.zeros(N, dtype=bool)
        fixed[p.psi_fixed] = True
        rows = np.concatenate([p.ei, p.ei, p.ej, p.ej])
        cols = np.concatenate([p.ei, p.ej, p.ej, p.ei])
        vals = np.concatenate([p.b, -p.b, p.b, -p.b])
        keep = ~fixed[rows]
        ident = np.flatnonzero(fixed)
        A = CooMatrix(np.concatenate([rows[keep], ident]).astype(np.int64),
                      np.concatenate([cols[keep], ident]).astype(np.int64),
                      np.concatenate([vals[keep], np.ones(len(ident))]), (N, N))
        out = {}
        for name, (nodes, _) in self.contacts.items():
            rhs = np.zeros(N)
            rhs[nodes] = 1.0
            out[name] = _sparse_solve(A, rhs)
        self._laplace = out
        return out

    def weighted(self, x, s):
        """{contact: inward current} by weighted residuals: the carrier rows of (J + s M) x weighted by the
        contact's harmonic weight, plus -i omega times the Poisson rows weighted by its Laplace weight. At a solved
        state the free rows vanish, so it differs from the contact sum only by the linear solve's residual and by
        rounding: a cross-check."""
        N, Ns, s_index = self.N, self.Ns, self.problem.d.semi_index
        full = _matvec(self.raw, x) + s * _matvec(self.M_free, x)
        size = np.abs(x)
        mag = _abs_matvec(self.raw, size) + abs(s) * _abs_matvec(self.M_free, size)
        weights = self.problem.contact_weights()
        laplace = self.laplace_weights()
        sn = self.problem.s
        out = {}
        for name, (nodes, kind) in self.contacts.items():
            u = np.abs(laplace[name])
            q = self.charge_unit * complex(np.sum(laplace[name] * full[:N]))
            scale = abs(s) * self.charge_unit * float(np.sum(u * mag[:N]))
            if kind == "ohmic":
                w = weights[name][sn]
                cond = self.unit * complex(np.sum(w * (full[N:N + Ns] + full[N + Ns:])))
                scale += self.unit * float(np.sum(np.abs(w) * (mag[N:N + Ns] + mag[N + Ns:])))
            else:
                cond = 0.0
            out[name] = (cond + s * q, ROUNDING_FACTOR * EPS * scale)
        return out

    def _adjoint_shares(self, R):
        """(contacts, columns): the last solve's residual carried to each contact's current through its adjoint,
        ``|mu_k|^T |r_j|`` with ``(J + s M)_eq^T mu_k = c_k``, ``c_k`` the contact's current functional (``terminal``)
        and ``r_j`` the row-equilibrated residual of column j. One transposed solve with the same factor; the
        first-order change of the current is ``mu_k^T r_j``, so this bounds it (the harmonic-weight ``_shares`` it
        replaced did not follow the current's sensitivity and was up to 1e9 times larger on a wide-gap diode)."""
        s, lu, scale = self._last
        N, Ns, s_index = self.N, self.Ns, self.problem.d.semi_index
        names = list(self.contacts)
        size = self.raw.shape[0]
        C = np.zeros((size, len(names)), dtype=complex)
        for k, name in enumerate(names):
            nodes, kind = self.contacts[name]
            w = np.zeros(size, dtype=complex)
            w[nodes] = s * self.charge_unit
            if kind == "ohmic":
                ks = s_index[nodes]
                w[N + ks] += self.unit
                w[N + Ns + ks] += self.unit
            np.add.at(C[:, k], self.raw.cols, self.raw.values * w[self.raw.rows])
        mu = lu.solve(C, trans="T")
        return np.abs(mu).T @ np.abs(R / scale[:, None])

    def _shares(self, residual):
        """Per contact: the linear solve's residual carried to it, unit * sum_i w_i (|r_n,i| + |r_p,i|) with the
        contact's harmonic weight (as the steady currents' residual share)."""
        N, Ns, s_index = self.N, self.Ns, self.problem.d.semi_index
        weights = self.problem.contact_weights()
        left = np.zeros(N)
        left[self.problem.s] = np.abs(residual[N:N + Ns]) + np.abs(residual[N + Ns:])
        left[self.problem.carrier_fixed] = 0.0
        return {name: self.unit * float(np.sum(weights[name] * left)) if name in weights else 0.0
                for name in self.contacts}

    def admittance(self, frequency):
        """(Y, real rounding scale, imaginary rounding scale), each (contacts, driven) at ``frequency`` (Hz).

        Every contact is driven internally. A rigid shift of every unknown is an exact null vector of ``J`` and
        ``M``, so each row of the full matrix sums to zero. An ohmic contact's diagonal entry is taken as minus the
        sum of its row's other entries: that reads its current where the solution is small and avoids the
        cancellation of its own linearised carrier fluxes (each near ``v / V_T`` across its edges). A gate carries
        no carrier flux, and its diagonal is read directly."""
        s = -2j * np.pi * frequency
        names = list(self.contacts)
        n = len(names)
        Y = np.zeros((n, n), dtype=complex)
        W = np.zeros((n, n), dtype=complex)
        WS = np.zeros((n, n))
        sr, si = np.zeros((n, n)), np.zeros((n, n))
        X, R = self.solve(s, np.stack([self.boundary[name] for name in names], axis=1).astype(complex))
        shares = self._adjoint_shares(R)
        for j, name in enumerate(names):
            x = X[:, j]
            terms = self.terminal(x, s)
            weighted = self.weighted(x, s)
            for i, other in enumerate(names):
                W[i, j], WS[i, j] = weighted[other]
                Y[i, j], sr[i, j], si[i, j] = terms[other]
                sr[i, j] += shares[i, j]
                si[i, j] += shares[i, j]
        if n > 1:
            off = ~np.eye(n, dtype=bool)
            for i, name in enumerate(names):
                if self.contacts[name][1] == "ohmic":
                    Y[i, i] = -np.sum(Y[i, off[i]])
                    sr[i, i], si[i, i] = np.sum(sr[i, off[i]]), np.sum(si[i, off[i]])
        cols = [names.index(name) for name in self.driven]
        self.last_weighted = W[:, cols], WS[:, cols]
        return Y[:, cols], sr[:, cols], si[:, cols]

    def diagonal(self, name, frequency):
        """(Y_kk, its real-part rounding scale, its imaginary-part rounding scale) of a driven contact at
        ``frequency`` (Hz)."""
        Y, sr, si = self.admittance(frequency)
        k, j = list(self.contacts).index(name), list(self.driven).index(name)
        return Y[k, j], sr[k, j], si[k, j]

    def corners(self, name):
        """(corners, undecided): every frequency in CORNER_BRACKET where -Im Y_kk = Re Y_kk, found on a logarithmic
        grid of CORNER_POINTS_PER_DECADE points per decade and refined by bisection in log f to CORNER_TOLERANCE.

        A sign change of ``-Im Y_kk / Re Y_kk - 1`` is a corner only if, at the end of the bisection, that value is
        within CORNER_MATCH of 0 and both parts of ``Y_kk`` are above their rounding scales. Where ``Re Y_kk``
        passes through zero the ratio jumps sign without a crossing (a pole), and is not counted; ``undecided``
        counts the sign changes where a part lies below its rounding scale, so no decision is possible."""
        lo, hi = np.log10(CORNER_BRACKET[0]), np.log10(CORNER_BRACKET[1])
        grid = np.logspace(lo, hi, int(round((hi - lo) * CORNER_POINTS_PER_DECADE)) + 1)

        def g(f):
            y = self.diagonal(name, f)[0]
            return -y.imag / y.real - 1.0 if y.real != 0 else np.inf

        values = [g(f) for f in grid]
        found, undecided = [], 0
        for k in range(len(grid) - 1):
            a, b = values[k], values[k + 1]
            if not (np.isfinite(a) and np.isfinite(b)) or (a < 0) == (b < 0):
                continue
            f_lo, f_hi, g_lo = grid[k], grid[k + 1], a
            while f_hi / f_lo - 1.0 > CORNER_TOLERANCE:
                mid = np.sqrt(f_lo * f_hi)
                g_mid = g(mid)
                if (g_mid < 0) == (g_lo < 0):
                    f_lo, g_lo = mid, g_mid
                else:
                    f_hi = mid
            f = float(np.sqrt(f_lo * f_hi))
            y, scale_re, scale_im = self.diagonal(name, f)
            if not (abs(y.real) > scale_re and abs(y.imag) > scale_im):
                undecided += 1
            elif y.real != 0 and abs(y.imag / y.real + 1.0) <= CORNER_MATCH:   # |-Im / Re - 1|
                found.append(f)
        return tuple(found), undecided

    def quasi_static(self):
        """(G, C) at omega -> 0 by the two real solves ``J x0 = b``, ``J x1 = -M x0``: Y = G - i omega C + O(omega^2).
        The diagonal is minus the sum of its row's other entries, as in ``admittance``."""
        names = list(self.contacts)
        n = len(names)
        G = np.zeros((n, n))
        C = np.zeros((n, n))
        X0 = self.solve(0.0, np.stack([self.boundary[name] for name in names], axis=1).astype(complex))[0].real
        X1 = self.solve(0.0, -np.stack([_matvec(self.M_free, X0[:, j]) for j in range(n)], axis=1)
                        .astype(complex))[0].real
        for j, name in enumerate(names):
            x0, x1 = X0[:, j], X1[:, j]
            j0, j1 = _matvec(self.raw, x0), _matvec(self.raw, x1)
            for i, other in enumerate(names):
                nodes, kind = self.contacts[other]
                q0 = self.charge_unit * float(np.sum(j0[nodes]))
                if kind == "ohmic":
                    k = self.problem.d.semi_index[nodes]
                    rows = np.concatenate([self.N + k, self.N + self.Ns + k])
                    G[i, j] = self.unit * float(np.sum(j0[rows]))
                    c1 = self.unit * float(np.sum(j1[rows]))
                else:
                    c1 = 0.0
                # I = I(x0) + s (I_cond(x1) + Q(x0)) with s = -i omega, so C = I_cond(x1) + Q(x0)
                C[i, j] = c1 + q0
        if n > 1:
            off = ~np.eye(n, dtype=bool)
            for i, name in enumerate(names):
                if self.contacts[name][1] == "ohmic":
                    G[i, i], C[i, i] = -np.sum(G[i, off[i]]), -np.sum(C[i, off[i]])
        cols = [names.index(name) for name in self.driven]
        return G[:, cols], C[:, cols]


