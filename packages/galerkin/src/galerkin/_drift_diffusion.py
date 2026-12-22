# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Private numerical core of ``galerkin.semiconductor``: box geometry, Scharfetter–Gummel, Newton, Gummel.

Everything here works on NumPy arrays in SI units; the public module checks and converts the inputs.
The unknowns are scaled: ``psi / V_T`` and ``n / C0``, ``p / C0`` with ``C0 = max(ni, max |N|)``.

Box method on P1 triangles: for an element and its edge ``ij``, the coupling is ``cot(theta_k) / 2``
(``theta_k`` the angle opposite the edge), whose sum over the elements of the edge is the dual Voronoi
edge over the edge length. The node's share of an element is
``(h_ij^2 cot theta_k + h_ik^2 cot theta_j) / 8`` (the Voronoi cell clipped to the element; negative in an
obtuse element, positive in total on a Delaunay mesh).
"""
from dataclasses import dataclass

import numpy as np
from scipy.constants import e as ELEMENTARY_CHARGE, epsilon_0, k as BOLTZMANN

from .core.solve import solve as _sparse_solve
from .core.sparse import CooMatrix

#: the next vertex and the one after it, per local vertex k (the edge opposite k joins them)
_A = np.array([1, 2, 0])
_B = np.array([2, 0, 1])

#: relative coupling below which an edge counts as negative (round-off of a right angle is ~1e-17)
DELAUNAY_TOLERANCE = 1e-12
NEWTON_TOLERANCE = 1e-10
NEWTON_ITERATIONS = 50
GUMMEL_ITERATIONS = 500
HALVINGS = 8
#: amendment A8: the rounding floor (both methods)
FLOOR_UPDATE = 1e-7
FLOOR_WINDOW = 5
FLOOR_RATIO = 100.0
EQUATIONS = ("Poisson", "electron continuity", "hole continuity")


class DriftDiffusionConvergenceError(RuntimeError):
    """A bias step (or the equilibrium) did not converge; the message names the step."""


def thermal_voltage(temperature):
    return BOLTZMANN * temperature / ELEMENTARY_CHARGE


def bernoulli(x):
    """``B(x) = x / (exp(x) - 1)``, 1 at 0."""
    x = np.asarray(x, dtype=float)
    out = np.ones_like(x)
    nz = x != 0.0
    out[nz] = x[nz] / np.expm1(x[nz])
    return out


def bernoulli_derivative(x):
    """``B'(x) = B(x) (1 - B(x) - x) / x``, with its series ``-1/2 + x/6 - x^3/180`` near 0."""
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-3
    xs = x[small]
    out[small] = -0.5 + xs / 6.0 - xs ** 3 / 180.0
    xl = x[~small]
    b = xl / np.expm1(xl)
    out[~small] = b * (1.0 - b - xl) / xl
    return out


@dataclass
class Geometry:
    """Box-method couplings and volumes of one mesh."""
    cot: np.ndarray          # (E, 3) cot of the angle at each vertex
    piece_volume: np.ndarray  # (E, 3) Voronoi share of each vertex
    edges: np.ndarray        # (M, 2) global edges, i < j
    edge_of: np.ndarray      # (E, 3) global edge opposite each vertex


def box_geometry(nodes, triangles):
    p = nodes[triangles]                                     # (E, 3, 2)
    u = p[:, _A] - p                                         # vertex k -> next
    v = p[:, _B] - p                                         # vertex k -> the one after
    cross = u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0]   # 2 area, > 0 (counter-clockwise)
    if np.any(cross <= 0):
        raise ValueError("the mesh has a degenerate (zero-area) triangle")
    cot = np.einsum("ekd,ekd->ek", u, v) / cross
    opposite = p[:, _B] - p[:, _A]                           # the edge opposite k
    length2 = np.einsum("ekd,ekd->ek", opposite, opposite)
    # vertex k: its edges are opposite _B[k] (k-a) and opposite _A[k] (k-b)
    piece_volume = (length2[:, _B] * cot[:, _B] + length2[:, _A] * cot[:, _A]) / 8.0
    pairs = np.sort(np.stack([triangles[:, _A], triangles[:, _B]], axis=-1), axis=-1).reshape(-1, 2)
    edges, inverse = np.unique(pairs, axis=0, return_inverse=True)
    return Geometry(cot, piece_volume, edges, inverse.reshape(-1, 3))


def edge_sum(geometry, weights, element_mask=None):
    """Sum over elements of ``weights[e] * cot_k / 2`` per global edge (``weights``: (E,) array)."""
    w = (np.asarray(weights, dtype=float)[:, None] * geometry.cot / 2.0)
    index = geometry.edge_of
    if element_mask is not None:
        w, index = w[element_mask], index[element_mask]
    return np.bincount(index.ravel(), w.ravel(), minlength=len(geometry.edges))


def delaunay_refusal(geometry, coupling, touched, label):
    """ValueError when a summed coupling is negative beyond round-off (the mesh is not Delaunay)."""
    scale = float(np.max(np.abs(coupling[touched]))) if np.any(touched) else 0.0
    bad = touched & (coupling < -DELAUNAY_TOLERANCE * scale)
    if np.any(bad):
        worst = int(np.argmin(np.where(bad, coupling, np.inf)))
        i, j = geometry.edges[worst]
        raise ValueError(
            f"the mesh is not Delaunay for the box method ({label}): {int(bad.sum())} edge(s) have a negative "
            f"coupling (cot of the opposite angles), the worst between nodes {int(i)} and {int(j)} with "
            f"{coupling[worst]:.6g}; a negative coupling breaks the positivity of the carrier densities. "
            f"Refine or flip those edges (a boundary or region-interface edge must not face an obtuse angle)")


@dataclass
class Device:
    """A checked device: geometry, parameters and contacts, all SI."""
    nodes: np.ndarray
    triangles: np.ndarray
    geometry: Geometry
    temperature: float
    semi_nodes: np.ndarray        # (Ns,) node ids carrying carriers
    semi_index: np.ndarray        # (N,) position in semi_nodes or -1
    eps_edge: np.ndarray          # (M,) sum eps_r cot/2
    an_edge: np.ndarray           # (M,) sum mu_n cot/2 over semiconductor elements
    ap_edge: np.ndarray
    carrier_edges: np.ndarray     # (Mc,) edge ids between two semiconductor nodes with a semiconductor element
    volume: np.ndarray            # (N,) semiconductor box volume (0 off the semiconductor)
    doping_integral: np.ndarray   # (N,) sum of piece volume times net doping
    ni: np.ndarray                # (N,) intrinsic density (nan off the semiconductor)
    pieces: dict                  # recombination pieces: node, volume, tau_n, tau_p, srh, c_n, c_p
    contacts: list                # [(name, node ids, "ohmic" | "gate", phi_ms)]

    @property
    def thermal_voltage(self):
        return thermal_voltage(self.temperature)

    @property
    def net_doping(self):
        """Box-averaged net doping at each semiconductor node (m^-3), 0 elsewhere."""
        out = np.zeros(len(self.nodes))
        s = self.volume > 0
        out[s] = self.doping_integral[s] / self.volume[s]
        return out

    @property
    def scale(self):
        n = self.net_doping
        return float(max(np.nanmax(self.ni), np.max(np.abs(n)) if len(n) else 0.0))

    @property
    def mobility_scale(self):
        return float(max(np.max(np.abs(self.an_edge)), np.max(np.abs(self.ap_edge)), 1e-300))


def build_device(nodes, triangles, *, semi_elements, eps_r, mu_n, mu_p, tau_n, tau_p, c_n, c_p,
                 doping_pieces, ni_elements, temperature, contacts):
    """Assemble a Device; arrays per element (E,), ``doping_pieces`` (E, 3) net doping at each vertex."""
    geometry = box_geometry(nodes, triangles)
    n_nodes = len(nodes)
    all_coupling = edge_sum(geometry, np.ones(len(triangles)))
    touched_all = np.ones(len(geometry.edges), dtype=bool)
    delaunay_refusal(geometry, all_coupling, touched_all, "Poisson, all elements")
    semi_coupling = edge_sum(geometry, np.ones(len(triangles)), semi_elements)
    touched_semi = np.zeros(len(geometry.edges), dtype=bool)
    touched_semi[np.unique(geometry.edge_of[semi_elements])] = True
    delaunay_refusal(geometry, semi_coupling, touched_semi, "carriers, semiconductor elements")

    semi_nodes = np.unique(triangles[semi_elements])
    semi_index = np.full(n_nodes, -1)
    semi_index[semi_nodes] = np.arange(len(semi_nodes))
    tri_s = triangles[semi_elements]
    pv = geometry.piece_volume[semi_elements]
    volume = np.bincount(tri_s.ravel(), pv.ravel(), minlength=n_nodes)
    bad = semi_nodes[volume[semi_nodes] <= 0]
    if len(bad):
        raise ValueError(f"the mesh is not Delaunay for the box method: {len(bad)} semiconductor node(s) have a "
                         f"non-positive box volume, for example node {int(bad[0])} ({volume[bad[0]]:.6g} m^2)")
    doping_integral = np.bincount(tri_s.ravel(), (pv * doping_pieces[semi_elements]).ravel(), minlength=n_nodes)

    ni = np.full(n_nodes, np.nan)
    node_ni = np.repeat(ni_elements[semi_elements], 3)
    flat = tri_s.ravel()
    lo = np.full(n_nodes, np.inf)
    hi = np.full(n_nodes, -np.inf)
    np.minimum.at(lo, flat, node_ni)
    np.maximum.at(hi, flat, node_ni)
    mixed = semi_nodes[hi[semi_nodes] != lo[semi_nodes]]
    if len(mixed):
        raise ValueError(f"intrinsic_carrier_concentration differs between semiconductor regions that share "
                         f"{len(mixed)} node(s), for example node {int(mixed[0])}: heterojunctions are not covered")
    ni[semi_nodes] = lo[semi_nodes]

    an_edge = edge_sum(geometry, mu_n, semi_elements)
    ap_edge = edge_sum(geometry, mu_p, semi_elements)
    carrier_edges = np.flatnonzero(touched_semi)
    eps_edge = edge_sum(geometry, eps_r)

    pieces = dict(node=flat, volume=pv.ravel(),
                  tau_n=np.repeat(tau_n[semi_elements], 3), tau_p=np.repeat(tau_p[semi_elements], 3),
                  c_n=np.repeat(c_n[semi_elements], 3), c_p=np.repeat(c_p[semi_elements], 3))
    pieces["srh"] = np.isfinite(pieces["tau_n"])
    return Device(nodes, triangles, geometry, float(temperature), semi_nodes, semi_index, eps_edge, an_edge,
                  ap_edge, carrier_edges, volume, doping_integral, ni, pieces, contacts)


def recombination(device, n, p, ni):
    """Per piece: rate r (m^-3 s^-1) and its derivatives in n and p, at the piece's node values (SI)."""
    pc = device.pieces
    nn, pp, nii = n[pc["node"]], p[pc["node"]], ni[pc["node"]]
    excess = nn * pp - nii * nii
    r = np.zeros_like(nn)
    dn = np.zeros_like(nn)
    dp = np.zeros_like(nn)
    s = pc["srh"]
    if np.any(s):
        tn, tp = pc["tau_n"][s], pc["tau_p"][s]
        den = tp * (nn[s] + nii[s]) + tn * (pp[s] + nii[s])
        r[s] = excess[s] / den
        dn[s] = (pp[s] * den - excess[s] * tp) / den ** 2
        dp[s] = (nn[s] * den - excess[s] * tn) / den ** 2
    cn, cp = pc["c_n"], pc["c_p"]
    if np.any(cn) or np.any(cp):
        a = cn * nn + cp * pp
        r = r + a * excess
        dn = dn + cn * excess + a * pp
        dp = dp + cp * excess + a * nn
    return r, dn, dp


@dataclass
class State:
    psi: np.ndarray   # (N,) scaled potential psi / V_T
    n: np.ndarray     # (N,) scaled electrons n / C0 (nan off the semiconductor)
    p: np.ndarray


class Problem:
    """Scaled residuals and Jacobians of one device at one set of Dirichlet values."""

    def __init__(self, device):
        self.d = device
        self.vt = device.thermal_voltage
        self.c0 = device.scale
        self.mu = device.mobility_scale
        self.kappa = ELEMENTARY_CHARGE * self.c0 / (epsilon_0 * self.vt)
        self.N = len(device.nodes)
        self.s = device.semi_nodes
        self.Ns = len(self.s)
        e = device.geometry.edges
        self.ei, self.ej = e[:, 0], e[:, 1]
        ce = device.carrier_edges
        self.ci, self.cj = e[ce, 0], e[ce, 1]
        self.an = device.an_edge[ce] / self.mu
        self.ap = device.ap_edge[ce] / self.mu
        self.b = device.eps_edge
        self.ni_hat = device.ni / self.c0
        self.dop_hat = device.doping_integral / self.c0
        self.vol = device.volume
        self.rec_weight = device.pieces["volume"] / (self.vt * self.c0 * self.mu)
        ohmic = [c for c in device.contacts if c[2] == "ohmic"]
        self.psi_fixed = np.unique(np.concatenate([c[1] for c in device.contacts])) if device.contacts \
            else np.zeros(0, dtype=int)
        self.carrier_fixed = (np.unique(np.concatenate([c[1] for c in ohmic])) if ohmic
                              else np.zeros(0, dtype=int))

    # ---- boundary values -------------------------------------------------------------------------
    def dirichlet(self, voltages):
        """Scaled potential and carriers at the contact nodes for {contact name: volts}."""
        d = self.d
        net = d.net_doping
        psi, n, p = {}, {}, {}
        for name, nodes, kind, phi_ms in d.contacts:
            v = voltages[name]
            if kind == "ohmic":
                ni = d.ni[nodes]
                half = net[nodes] / 2.0
                # n = N/2 + sqrt(N^2/4 + ni^2) without cancellation for N < 0
                root = np.hypot(half, ni)
                nn = np.where(half >= 0, half + root, ni * ni / (root - half))
                pp = ni * ni / nn
                psi_val = v / self.vt + np.arcsinh(net[nodes] / (2.0 * ni))
                for k, node in enumerate(nodes):
                    psi[node], n[node], p[node] = psi_val[k], nn[k] / self.c0, pp[k] / self.c0
            else:
                for node in nodes:
                    psi[node] = (v - phi_ms) / self.vt
        return psi, n, p

    def apply_dirichlet(self, state, values):
        psi, n, p = values
        for node, value in psi.items():
            state.psi[node] = value
        for node, value in n.items():
            state.n[node] = value
        for node, value in p.items():
            state.p[node] = value

    # ---- residual -----------------------------------------------------------------------------------
    def fluxes(self, state):
        delta = state.psi[self.cj] - state.psi[self.ci]
        bp, bm = bernoulli(delta), bernoulli(-delta)
        g = self.an * (state.n[self.cj] * bp - state.n[self.ci] * bm)
        h = self.ap * (state.p[self.ci] * bp - state.p[self.cj] * bm)
        return delta, bp, bm, g, h

    def residual(self, state, parts=False):
        N = self.N
        d = self.d
        fpsi = np.bincount(self.ei, self.b * (state.psi[self.ei] - state.psi[self.ej]), minlength=N) \
            + np.bincount(self.ej, self.b * (state.psi[self.ej] - state.psi[self.ei]), minlength=N)
        n = np.where(self.d.semi_index >= 0, state.n, 0.0)
        p = np.where(self.d.semi_index >= 0, state.p, 0.0)
        fpsi -= self.kappa * (self.vol * (p - n) + self.dop_hat)
        _, bp, bm, g, h = self.fluxes(state)
        fn = np.bincount(self.ci, g, minlength=N) - np.bincount(self.cj, g, minlength=N)
        fp = np.bincount(self.ci, h, minlength=N) - np.bincount(self.cj, h, minlength=N)
        r, _, _ = recombination(d, n * self.c0, p * self.c0, d.ni)
        rho = np.bincount(d.pieces["node"], self.rec_weight * r, minlength=N)
        fn -= rho
        fp += rho
        if parts:
            return fpsi, fn, fp, g, h, rho
        return fpsi, fn, fp

    def residual_ratios(self, state):
        """Per equation: (largest |F_i| / (eps M_i), its node) over the free nodes (amendment A8, operands counted)."""
        N = self.N
        d = self.d
        eps = np.finfo(float).eps
        fpsi, fn, fp, g, h, rho = self.residual(state, parts=True)
        lap = np.abs(self.b) * (np.abs(state.psi[self.ei]) + np.abs(state.psi[self.ej]))
        n = np.where(d.semi_index >= 0, state.n, 0.0)
        p = np.where(d.semi_index >= 0, state.p, 0.0)
        mag_psi = (np.bincount(self.ei, lap, minlength=N) + np.bincount(self.ej, lap, minlength=N)
                   + self.kappa * (self.vol * (np.abs(p) + np.abs(n)) + np.abs(self.dop_hat)))
        delta = state.psi[self.cj] - state.psi[self.ci]
        bp, bm = bernoulli(delta), bernoulli(-delta)
        gm = self.an * (np.abs(state.n[self.cj] * bp) + np.abs(state.n[self.ci] * bm))
        hm = self.ap * (np.abs(state.p[self.ci] * bp) + np.abs(state.p[self.cj] * bm))
        mag_n = np.bincount(self.ci, gm, minlength=N) + np.bincount(self.cj, gm, minlength=N) + np.abs(rho)
        mag_p = np.bincount(self.ci, hm, minlength=N) + np.bincount(self.cj, hm, minlength=N) + np.abs(rho)
        free_psi = np.ones(N, dtype=bool)
        free_psi[self.psi_fixed] = False
        free_c = np.zeros(N, dtype=bool)
        free_c[d.semi_nodes] = True
        free_c[self.carrier_fixed] = False
        out = []
        for f, mag, free in ((fpsi, mag_psi, free_psi), (fn, mag_n, free_c), (fp, mag_p, free_c)):
            with np.errstate(invalid="ignore", divide="ignore"):
                ratio = np.where(free, np.abs(f) / (eps * np.where(mag > 0, mag, np.inf)), 0.0)
            ratio = np.where(np.isfinite(ratio), ratio, np.where(free & (f != 0), np.inf, 0.0))
            k = int(np.argmax(ratio))
            out.append((float(ratio[k]), k))
        return out

    def floor_reached(self, state, history):
        """Amendments A8 and 2.1: updates <= FLOOR_UPDATE, each at the registered rule or with a running best that has
        not halved over FLOOR_WINDOW iterations, and every residual at rounding.

        Sets ``self.last_info``; returns whether the step may end at the rounding floor."""
        ratios = self.residual_ratios(state)
        worst = max(range(3), key=lambda q: ratios[q][0])
        self.last_info = dict(rounding_floor=False, update_floor=tuple(history[-1]) if history else None,
                              residual_ratio=ratios[worst][0], residual_equation=EQUATIONS[worst],
                              residual_node=ratios[worst][1])
        if len(history) <= FLOOR_WINDOW or max(history[-1]) > FLOOR_UPDATE:
            return False
        # amendment 2.1: per update, either it meets the registered rule, or its running best has not improved by
        # a factor of 2 or more over the last FLOOR_WINDOW iterations
        h = np.array(history)
        best_now, best_before = h.min(axis=0), h[:-FLOOR_WINDOW].min(axis=0)
        flat = (h[-1] <= NEWTON_TOLERANCE) | (best_now > best_before / 2.0)
        if not np.all(flat):
            return False
        if ratios[worst][0] > FLOOR_RATIO:
            return False
        self.last_info["rounding_floor"] = True
        return True

    def _converged_info(self, state, history):
        ratios = self.residual_ratios(state)
        worst = max(range(3), key=lambda q: ratios[q][0])
        self.last_info = dict(rounding_floor=False, update_floor=tuple(history[-1]), residual_ratio=ratios[worst][0],
                              residual_equation=EQUATIONS[worst], residual_node=ratios[worst][1])

    # ---- Newton -------------------------------------------------------------------------------------
    def jacobian(self, state):
        N, Ns, s_index = self.N, self.Ns, self.d.semi_index
        rows, cols, vals = [], [], []

        def add(r, c, v):
            rows.append(r)
            cols.append(c)
            vals.append(v)

        # Poisson: Laplacian and the charge of the semiconductor nodes
        ei, ej, b = self.ei, self.ej, self.b
        add(ei, ei, b); add(ei, ej, -b); add(ej, ej, b); add(ej, ei, -b)
        sn = self.d.semi_nodes
        kv = self.kappa * self.vol[sn]
        add(sn, N + np.arange(Ns), kv)
        add(sn, N + Ns + np.arange(Ns), -kv)
        # carrier fluxes
        delta, bp, bm, g, h = self.fluxes(state)
        dbp, dbm = bernoulli_derivative(delta), bernoulli_derivative(-delta)
        ci, cj = self.ci, self.cj
        ni_, nj_ = N + s_index[ci], N + s_index[cj]
        pi_, pj_ = N + Ns + s_index[ci], N + Ns + s_index[cj]
        g_nj, g_ni = self.an * bp, -self.an * bm
        g_psij = self.an * (state.n[cj] * dbp + state.n[ci] * dbm)
        h_pi, h_pj = self.ap * bp, -self.ap * bm
        h_psij = self.ap * (state.p[ci] * dbp + state.p[cj] * dbm)
        for row, sign in ((ni_, 1.0), (nj_, -1.0)):
            add(row, nj_, sign * g_nj); add(row, ni_, sign * g_ni)
            add(row, cj, sign * g_psij); add(row, ci, -sign * g_psij)
        for row, sign in ((pi_, 1.0), (pj_, -1.0)):
            add(row, pi_, sign * h_pi); add(row, pj_, sign * h_pj)
            add(row, cj, sign * h_psij); add(row, ci, -sign * h_psij)
        # recombination
        d = self.d
        n_si = np.where(s_index >= 0, state.n, 0.0) * self.c0
        p_si = np.where(s_index >= 0, state.p, 0.0) * self.c0
        _, dr_n, dr_p = recombination(d, n_si, p_si, d.ni)
        node = d.pieces["node"]
        wn = self.rec_weight * dr_n * self.c0
        wp = self.rec_weight * dr_p * self.c0
        nrow, prow = N + s_index[node], N + Ns + s_index[node]
        add(nrow, nrow, -wn); add(nrow, prow, -wp)
        add(prow, nrow, wn); add(prow, prow, wp)
        rows = np.concatenate(rows)
        cols = np.concatenate(cols)
        vals = np.concatenate(vals)
        # Dirichlet rows: identity
        fixed = np.concatenate([self.psi_fixed, N + s_index[self.carrier_fixed],
                                N + Ns + s_index[self.carrier_fixed]])
        is_fixed = np.zeros(N + 2 * Ns, dtype=bool)
        is_fixed[fixed] = True
        keep = ~is_fixed[rows]
        rows = np.concatenate([rows[keep], fixed])
        cols = np.concatenate([cols[keep], fixed])
        vals = np.concatenate([vals[keep], np.ones(len(fixed))])
        return CooMatrix(rows.astype(np.int64), cols.astype(np.int64), vals, (N + 2 * Ns, N + 2 * Ns)), is_fixed

    def stacked_residual(self, state):
        fpsi, fn, fp = self.residual(state)
        s = self.d.semi_nodes
        return np.concatenate([fpsi, fn[s], fp[s]])

    def newton(self, state):
        """Full Newton from ``state`` (Dirichlet values already set). Returns (converged, iterations, norms)."""
        N, s = self.N, self.d.semi_nodes
        norms = (np.inf, np.inf, np.inf)
        history = []
        self.last_info = None
        for it in range(1, NEWTON_ITERATIONS + 1):
            jac, is_fixed = self.jacobian(state)
            rhs = -self.stacked_residual(state)
            rhs[is_fixed] = 0.0
            if not np.all(np.isfinite(rhs)) or not np.all(np.isfinite(jac.values)):
                return False, it, norms
            # Column scaling by the current carriers (the solve returns dn/n, dp/p, so tiny minority
            # densities keep their relative accuracy) and row equilibration by the largest entry.
            col = np.concatenate([np.ones(N), state.n[s], state.p[s]])
            values = jac.values * col[jac.cols]
            row = np.zeros(len(col))
            np.maximum.at(row, jac.rows, np.abs(values))
            row[row == 0.0] = 1.0
            values = values / row[jac.rows]
            try:
                step = _sparse_solve(CooMatrix(jac.rows, jac.cols, values, jac.shape), rhs / row) * col
            except ValueError:
                return False, it, norms
            if not np.all(np.isfinite(step)):
                return False, it, norms
            dpsi = step[:N]
            dn = step[N:N + len(s)]
            dp = step[N + len(s):]
            big = np.abs(dpsi) > 1.0
            dpsi = np.where(big, np.sign(dpsi) * np.log1p(np.abs(dpsi)), dpsi)
            n_old, p_old = state.n[s], state.p[s]
            t = 1.0
            for _ in range(60):
                if np.all(n_old + t * dn > 0) and np.all(p_old + t * dp > 0):
                    break
                t *= 0.5
            else:
                return False, it, norms
            state.psi += dpsi
            state.n[s] = n_old + t * dn
            state.p[s] = p_old + t * dp
            norms = (float(np.max(np.abs(dpsi))),
                     float(np.max(np.abs(t * dn) / state.n[s])) if len(s) else 0.0,
                     float(np.max(np.abs(t * dp) / state.p[s])) if len(s) else 0.0)
            history.append(norms)
            if t == 1.0 and not np.any(big) and max(norms) <= NEWTON_TOLERANCE:
                self._converged_info(state, history)
                return True, it, norms
            if t == 1.0 and not np.any(big) and self.floor_reached(state, history):
                return True, it, norms
        self.floor_reached(state, history)
        return False, NEWTON_ITERATIONS, norms

    # ---- Gummel -------------------------------------------------------------------------------------
    def _poisson_frozen(self, state, phin, phip):
        """Nonlinear Poisson in psi with frozen scaled quasi-Fermi potentials (Newton on psi)."""
        N, s = self.N, self.d.semi_nodes
        ni = self.ni_hat[s]
        fixed = np.zeros(N, dtype=bool)
        fixed[self.psi_fixed] = True
        lap_rows = np.concatenate([self.ei, self.ei, self.ej, self.ej])
        lap_cols = np.concatenate([self.ei, self.ej, self.ej, self.ei])
        lap_vals = np.concatenate([self.b, -self.b, self.b, -self.b])
        for _ in range(NEWTON_ITERATIONS):
            state.n[s] = ni * np.exp(state.psi[s] - phin)
            state.p[s] = ni * np.exp(phip - state.psi[s])
            fpsi, _, _ = self.residual(state)
            diag = self.kappa * self.vol[s] * (state.n[s] + state.p[s])
            rows = np.concatenate([lap_rows, s])
            cols = np.concatenate([lap_cols, s])
            vals = np.concatenate([lap_vals, diag])
            keep = ~fixed[rows]
            rows = np.concatenate([rows[keep], self.psi_fixed])
            cols = np.concatenate([cols[keep], self.psi_fixed])
            vals = np.concatenate([vals[keep], np.ones(len(self.psi_fixed))])
            rhs = -fpsi
            rhs[fixed] = 0.0
            step = _sparse_solve(CooMatrix(rows.astype(np.int64), cols.astype(np.int64), vals, (N, N)), rhs)
            big = np.abs(step) > 1.0
            step = np.where(big, np.sign(step) * np.log1p(np.abs(step)), step)
            state.psi += step
            if not np.any(big) and np.max(np.abs(step)) <= NEWTON_TOLERANCE * 0.1:
                break
        state.n[s] = ni * np.exp(state.psi[s] - phin)
        state.p[s] = ni * np.exp(phip - state.psi[s])

    def _continuity(self, state, carrier):
        """Linear SG solve for one carrier with psi and the other carrier frozen (recombination linearised)."""
        N, Ns, s_index, s = self.N, self.Ns, self.d.semi_index, self.d.semi_nodes
        d = self.d
        delta, bp, bm, _, _ = self.fluxes(state)
        ci, cj = s_index[self.ci], s_index[self.cj]
        if carrier == "n":
            a = self.an
            # g = a (x_j bp - x_i bm): row i +, row j -
            entries = [(ci, cj, a * bp), (ci, ci, -a * bm), (cj, cj, -a * bp), (cj, ci, a * bm)]
        else:
            a = self.ap
            # h = a (x_i bp - x_j bm)
            entries = [(ci, ci, a * bp), (ci, cj, -a * bm), (cj, ci, -a * bp), (cj, cj, a * bm)]
        rows = [r for r, _, _ in entries]
        cols = [c for _, c, _ in entries]
        vals = [v for _, _, v in entries]
        # recombination r = (n p - ni^2) G with G from the current n, p: linear in this carrier
        n_si = np.where(s_index >= 0, state.n, 0.0) * self.c0
        p_si = np.where(s_index >= 0, state.p, 0.0) * self.c0
        pc = d.pieces
        node = pc["node"]
        nn, pp, nii = n_si[node], p_si[node], d.ni[node]
        G = np.zeros_like(nn)
        srh = pc["srh"]
        G[srh] = 1.0 / (pc["tau_p"][srh] * (nn[srh] + nii[srh]) + pc["tau_n"][srh] * (pp[srh] + nii[srh]))
        G += pc["c_n"] * nn + pc["c_p"] * pp
        w = self.rec_weight * G
        other = pp if carrier == "n" else nn
        # residual term for n: - w (n p - ni^2); for p: + w (n p - ni^2)
        sign = -1.0 if carrier == "n" else 1.0
        rows.append(s_index[node]); cols.append(s_index[node]); vals.append(sign * w * other * self.c0)
        rhs = np.bincount(s_index[node], sign * w * nii * nii, minlength=Ns)   # moved to the right side
        rows = np.concatenate(rows)
        cols = np.concatenate(cols)
        vals = np.concatenate(vals)
        fixed_rows = s_index[self.carrier_fixed]
        is_fixed = np.zeros(Ns, dtype=bool)
        is_fixed[fixed_rows] = True
        keep = ~is_fixed[rows]
        current = state.n[s] if carrier == "n" else state.p[s]
        rows = np.concatenate([rows[keep], fixed_rows])
        cols = np.concatenate([cols[keep], fixed_rows])
        vals = np.concatenate([vals[keep], np.ones(len(fixed_rows))])
        rhs = np.where(is_fixed, current, rhs)
        x = _sparse_solve(CooMatrix(rows.astype(np.int64), cols.astype(np.int64), vals, (Ns, Ns)), rhs)
        return x

    def gummel(self, state):
        s = self.d.semi_nodes
        norms = (np.inf, np.inf, np.inf)
        history = []
        self.last_info = None
        for it in range(1, GUMMEL_ITERATIONS + 1):
            psi_old, n_old, p_old = state.psi.copy(), state.n[s].copy(), state.p[s].copy()
            ni = self.ni_hat[s]
            phin = state.psi[s] - np.log(state.n[s] / ni)
            phip = state.psi[s] + np.log(state.p[s] / ni)
            self._poisson_frozen(state, phin, phip)
            n_new = self._continuity(state, "n")
            if not np.all(n_new > 0):
                return False, it, norms
            state.n[s] = n_new
            p_new = self._continuity(state, "p")
            if not np.all(p_new > 0):
                return False, it, norms
            state.p[s] = p_new
            norms = (float(np.max(np.abs(state.psi - psi_old))),
                     float(np.max(np.abs(state.n[s] - n_old) / state.n[s])),
                     float(np.max(np.abs(state.p[s] - p_old) / state.p[s])))
            if not all(np.isfinite(norms)):
                return False, it, norms
            history.append(norms)
            if max(norms) <= NEWTON_TOLERANCE:
                self._converged_info(state, history)
                return True, it, norms
            if self.floor_reached(state, history):
                return True, it, norms
        self.floor_reached(state, history)
        return False, GUMMEL_ITERATIONS, norms

    # ---- start ----------------------------------------------------------------------------------------
    def neutral_guess(self, voltages):
        """Charge-neutral equilibrium guess, then the nonlinear Poisson at zero quasi-Fermi potentials."""
        d = self.d
        s = d.semi_nodes
        psi = np.zeros(self.N)
        net = d.net_doping
        psi[s] = np.arcsinh(net[s] / (2.0 * d.ni[s]))
        n = np.full(self.N, np.nan)
        p = np.full(self.N, np.nan)
        state = State(psi, n, p)
        state.n[s] = self.ni_hat[s] * np.exp(psi[s])
        state.p[s] = self.ni_hat[s] * np.exp(-psi[s])
        self.apply_dirichlet(state, self.dirichlet(voltages))
        self._poisson_frozen(state, np.zeros(len(s)), np.zeros(len(s)))
        self.apply_dirichlet(state, self.dirichlet(voltages))
        return state

    def solve(self, state, method):
        return self.newton(state) if method == "newton" else self.gummel(state)

    # ---- currents -------------------------------------------------------------------------------------
    def contact_currents(self, state):
        """{name: (I_n, I_p, rounding scale)} in A/m (positive enters the device)."""
        _, fn, fp, g, h, rho = self.residual(state, parts=True)
        unit = ELEMENTARY_CHARGE * self.vt * self.c0 * self.mu
        # magnitudes before cancellation, per node
        delta = state.psi[self.cj] - state.psi[self.ci]
        bp, bm = bernoulli(delta), bernoulli(-delta)
        gmag = self.an * (np.abs(state.n[self.cj] * bp) + np.abs(state.n[self.ci] * bm))
        hmag = self.ap * (np.abs(state.p[self.ci] * bp) + np.abs(state.p[self.cj] * bm))
        mag = (np.bincount(self.ci, gmag + hmag, minlength=self.N) + np.bincount(self.cj, gmag + hmag, minlength=self.N)
               + 2.0 * np.abs(rho))
        out = {}
        for name, nodes, kind, _ in self.d.contacts:
            if kind == "gate":
                out[name] = (0.0, 0.0, 0.0)
                continue
            out[name] = (unit * float(np.sum(fn[nodes])), unit * float(np.sum(fp[nodes])),
                         unit * float(np.sum(mag[nodes])))
        total_rec = unit * float(np.sum(rho))
        rec_mag = unit * float(np.sum(np.abs(rho)))
        return out, total_rec, rec_mag
