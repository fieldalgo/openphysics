# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Private numerical core of ``galerkin.semiconductor``: box geometry, Scharfetter–Gummel, Newton, Gummel.

Everything here works on NumPy arrays in SI units; the public module checks and converts the inputs.
The unknowns are ``psi / V_T`` and the quasi-Fermi potentials ``phi / V_T = ref + delta`` (``State``); densities
are scaled by ``C0 = max(ni, max |N|)``.

Box method on P1 triangles: for an element and its edge ``ij``, the coupling is ``cot(theta_k) / 2``
(``theta_k`` the angle opposite the edge), whose sum over the elements of the edge is the dual Voronoi
edge over the edge length. The node's share of an element is
``(h_ij^2 cot theta_k + h_ik^2 cot theta_j) / 8`` (the Voronoi cell clipped to the element; negative in an
obtuse element, positive in total on a Delaunay mesh).
"""
from dataclasses import dataclass

import numpy as np
from scipy.constants import e as ELEMENTARY_CHARGE, epsilon_0, k as BOLTZMANN

from .core.dissection import nested_dissection
from .core.solve import solve as _sparse_solve, spd_options as _symmetric_order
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
#: quasi-Fermi piece: the largest change of psi or delta (V_T) in one Newton update, the largest exponent argument
#: of a trial update, and how often a trial is halved for it
STEP_LIMIT = 5.0
EXPONENT_LIMIT = 700.0
EXPONENT_HALVINGS = 30
EQUATIONS = ("Poisson", "electron continuity", "hole continuity")


#: impact ionisation's generation: "element" (amendment 2, the default) or "edge" (the registered form, kept as the
#: injection that must fail on oblique fields)
IONISATION_FORM = "element"
#: the element form's driving field: "along" (amendment 3) is the component of E along each carrier's current
#: density, max(E . J_c / |J_c|, 0); "magnitude" (amendment 2, kept as the injection M4) is |E| where E . J_c > 0
IONISATION_DRIVE = "along"


class DriftDiffusionConvergenceError(RuntimeError):
    """A bias step (or the equilibrium) did not converge; the message names the step."""


class DriftDiffusionIterationLimitError(DriftDiffusionConvergenceError):
    """With impact ionisation, a bias point used more Newton iterations than ``iteration_limit``. ``points`` holds
    the results solved so far: the equilibrium first, then each bias point before the one that stopped."""

    points = ()


#: from this many unknowns on, the symmetric order is a nested dissection of the mesh, made once per device. At 25,000 it factors
#: in 0.13 s, not 0.29 s; at 6,600 both take 0.02 s and the order alone 0.05 s
_DISSECTED = 12_000


def _newton_solve(A, b, order, dissection=None):
    """The Newton step's solve. ``order="symmetric"``: SuperLU with the minimum-degree order of A + A^T and the
    diagonal as pivots (``galerkin.core.solve.spd_options``); an exactly singular factor takes the default solve.
    ``order="default"``: SciPy's default (COLAMD, partial pivoting), ``galerkin.core.solve.solve``.

    In strong inversion the inversion layer is tied to the body by couplings about 1e-15 of those inside it.
    With partial pivoting a pivot there can be formed by cancelling large entries and keep no correct digit, which
    order decides; the symmetric order eliminates along the device's coupling graph with the (row-equilibrated,
    dominant) diagonal as pivots. ``dissection``: called with a large matrix, it gives that order by the mesh instead."""
    if order == "default":
        return _sparse_solve(A, b)
    from scipy.sparse import coo_array
    from scipy.sparse.linalg import splu
    matrix = coo_array((A.values, (A.rows, A.cols)), shape=A.shape).tocsc()
    try:
        if dissection is not None and matrix.shape[0] >= _DISSECTED:
            place = dissection(matrix)
            lu = splu(matrix[place][:, place], **{**_symmetric_order(), "permc_spec": "NATURAL"})
            step = np.empty(len(place))
            step[place] = lu.solve(np.asarray(b, dtype=float)[place])
            return step
        lu = splu(matrix, **_symmetric_order())
    except RuntimeError:
        return _sparse_solve(A, b)
    return lu.solve(np.asarray(b, dtype=float))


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


def current_fit(points, cot):
    """Per triangle (points (S, 3, 2), cot (S, 3) of the angle at each vertex) the (2, 3) matrix that rebuilds a
    vector from its components along the three edges (local edge k from vertex _A[k] to _B[k], opposite vertex k):
    the least-squares fit ``(T^T W T)^-1 T^T W`` with each edge weighted by its coupling in the triangle,
    max(cot, 0). An edge facing a right or obtuse angle carries no flux in the box method, so continuity does not
    constrain its density (amendment 2, before the gates); two edges of every triangle face acute angles, so the fit
    is always defined, and exact whenever the components come from one vector."""
    opposite = points[:, _B] - points[:, _A]
    tangent = opposite / np.hypot(opposite[..., 0], opposite[..., 1])[..., None]
    weighted = tangent * np.maximum(cot, 0.0)[..., None]
    normal = np.einsum("ekd,ekf->edf", weighted, tangent)                  # T^T W T
    return np.einsum("edf,ekf->edk", np.linalg.inv(normal), weighted)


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
    semi_coupling: np.ndarray     # (M,) sum cot/2 over semiconductor elements (the contact weights' Laplacian)
    semi_elements: np.ndarray = None   # (E,) bool: the semiconductor elements
    mu_n_elements: np.ndarray = None   # (E,) mobilities per element (0 off the semiconductor)
    mu_p_elements: np.ndarray = None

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
                  ap_edge, carrier_edges, volume, doping_integral, ni, pieces, contacts, semi_coupling,
                  np.asarray(semi_elements, bool), np.asarray(mu_n, float), np.asarray(mu_p, float))


def recombination(device, n, p, ni, excess=None):
    """Per piece: rate r (m^-3 s^-1) and its derivatives in n and p, at the piece's node values (SI).

    ``excess`` (per piece, ``n p - ni^2``) may be given in its cancellation-free form; by default it is formed
    from n and p."""
    pc = device.pieces
    nn, pp, nii = n[pc["node"]], p[pc["node"]], ni[pc["node"]]
    if excess is None:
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
    """The unknowns, in ``V_T`` units: ``psi``, and the quasi-Fermi potentials ``phi = ref + delta``.

    ``ref`` is fixed for a bias point: the applied voltage of the ohmic contact on the node's majority region
    (``Problem.reference``); delta is then small where the carrier density is large, so the quasi-Fermi
    difference of an edge keeps its digits. ``delta_n``, ``delta_p`` and ``ref`` are nan off the semiconductor."""
    psi: np.ndarray
    delta_n: np.ndarray
    delta_p: np.ndarray
    ref: np.ndarray

    def copy(self):
        return State(self.psi.copy(), self.delta_n.copy(), self.delta_p.copy(), self.ref.copy())

    def assign(self, other):
        self.psi[:], self.delta_n[:], self.delta_p[:], self.ref[:] = \
            other.psi, other.delta_n, other.delta_p, other.ref


def majority_contacts(device):
    """Per node, the index (in sorted contact-name order) of the ohmic contact that feeds its majority carrier, or -1.

    The majority region of a node is the connected set of semiconductor nodes, along carrier edges, with the same
    sign of net doping. The contact is the nearest one in edge count; a tie goes to the smallest name (code-point
    order), so the result depends neither on the node numbering nor on the order of the contacts. A node with zero
    net doping, or in a region that touches no ohmic contact, gets -1."""
    names = sorted(c[0] for c in device.contacts if c[2] == "ohmic")
    rank = {name: k for k, name in enumerate(names)}
    n_nodes = len(device.nodes)
    sign = np.sign(device.net_doping)
    owner = np.full(n_nodes, -1)
    edges = device.geometry.edges[device.carrier_edges]
    same = sign[edges[:, 0]] == sign[edges[:, 1]]
    same &= sign[edges[:, 0]] != 0
    a, b = edges[same, 0], edges[same, 1]
    src = np.concatenate([a, b])
    dst = np.concatenate([b, a])
    order = np.argsort(src, kind="stable")
    src, dst = src[order], dst[order]
    start = np.searchsorted(src, np.arange(n_nodes + 1))
    frontier_nodes, frontier_rank = [], []
    for name, nodes, kind, _ in device.contacts:
        if kind != "ohmic":
            continue
        nodes = np.asarray(nodes)
        nodes = nodes[sign[nodes] != 0]
        frontier_nodes.append(nodes)
        frontier_rank.append(np.full(len(nodes), rank[name]))
    if not frontier_nodes:
        return owner, names
    nodes = np.concatenate(frontier_nodes)
    ranks = np.concatenate(frontier_rank)
    best = np.full(n_nodes, np.iinfo(np.int64).max)
    np.minimum.at(best, nodes, ranks)
    frontier = np.unique(nodes)
    owner[frontier] = best[frontier]
    while len(frontier):
        counts = start[frontier + 1] - start[frontier]
        if not counts.sum():
            break
        rep = np.repeat(frontier, counts)
        idx = np.concatenate([np.arange(start[f], start[f + 1]) for f in frontier]) if len(frontier) else []
        neighbours = dst[idx]
        fresh = owner[neighbours] < 0
        neighbours, rep = neighbours[fresh], rep[fresh]
        if not len(neighbours):
            break
        cand = np.full(n_nodes, np.iinfo(np.int64).max)
        np.minimum.at(cand, neighbours, owner[rep])
        frontier = np.unique(neighbours)
        owner[frontier] = cand[frontier]
    return owner, names


class Problem:
    """Scaled residuals and Jacobians of one device at one set of Dirichlet values."""

    def __init__(self, device):
        self.d = device
        self.vt = device.thermal_voltage
        self.c0 = device.scale
        self.mu = device.mobility_scale
        self.kappa = ELEMENTARY_CHARGE * self.c0 / (epsilon_0 * self.vt)
        self.N = len(device.nodes)
        self._place = None                                          # the unknowns' elimination order, made when needed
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
        self.semi = device.semi_index >= 0
        self.owner, self.owner_names = majority_contacts(device)
        self._weights = None
        self.ii = None
        self.phase_iterations = [0, 0]

    def set_impact_ionisation(self, a_n, b_n, a_p, b_p):
        """Chynoweth coefficients per semiconductor element (in the order of ``semi_elements``; alpha = a exp(-b / E),
        a in 1/m, b in V/m); None turns it off. Builds the element data of ``element_ionisation`` and, for the edge
        form (``IONISATION_FORM = "edge"``, kept as the injection of amendment 2), each carrier edge's two sides."""
        if a_n is None:
            self.ii = None
            return
        d = self.d
        coeff = [np.asarray(v, float) for v in (a_n, b_n, a_p, b_p)]
        semi = np.flatnonzero(d.semi_elements)
        tri = d.triangles[semi]                                   # (S, 3)
        x = d.nodes[tri]                                          # (S, 3, 2)
        cross = ((x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1])
                 - (x[:, 2, 0] - x[:, 0, 0]) * (x[:, 1, 1] - x[:, 0, 1]))
        opposite = x[:, _B] - x[:, _A]                            # local edge k: from vertex _A[k] to _B[k]
        shape = np.stack([-opposite[..., 1], opposite[..., 0]], axis=-1) / cross[:, None, None]
        # grad of the P1 function of vertex k: its opposite edge turned by -90 deg over twice the area
        length = np.hypot(opposite[..., 0], opposite[..., 1])
        fit = current_fit(x, d.geometry.cot[semi])
        # the carrier edge of each local edge and its orientation (+1 when the carrier edge runs _A[k] -> _B[k])
        lookup = {(int(i), int(j)): c for c, (i, j) in enumerate(zip(self.ci, self.cj))}
        a, b = tri[:, _A], tri[:, _B]
        edge = np.empty(a.shape, dtype=int)
        sign = np.empty(a.shape)
        for e in range(len(tri)):
            for kk in range(3):
                key = (int(a[e, kk]), int(b[e, kk]))
                if key in lookup:
                    edge[e, kk], sign[e, kk] = lookup[key], 1.0
                else:
                    edge[e, kk], sign[e, kk] = lookup[key[::-1]], -1.0
        contact = np.zeros(self.N, dtype=bool)
        contact[self.carrier_fixed] = True
        # no generation in an element with a node on an ohmic contact: a bias step's jump of the contact potential
        # would otherwise put a spurious field there in Newton's first iterates (that cell is neutral but for
        # reach-through, which the contact check warns about)
        live = ~contact[tri].any(axis=1)
        mu_n = d.mu_n_elements[semi] / self.mu
        mu_p = d.mu_p_elements[semi] / self.mu
        self.ii = dict(a_n=coeff[0], b_n=coeff[1], a_p=coeff[2], b_p=coeff[3], tri=tri, shape=shape,
                       length=length, fit=fit, edge=edge, sign=sign, live=live, mu_n=mu_n, mu_p=mu_p,
                       piece=d.geometry.piece_volume[semi], area=cross / 2)
        self.ii.update(self._edge_sides(coeff, semi))

    def _edge_sides(self, coeff, semi):
        """The edge form's data (amendment 2 keeps it as an injection): each carrier edge's two sides' coefficients
        and the edge rule for contacts."""
        geometry = self.d.geometry
        edge_of = geometry.edge_of[semi].ravel()
        owner = np.repeat(np.arange(len(semi)), 3)
        order = np.argsort(edge_of, kind="stable")
        edges, owners = edge_of[order], owner[order]
        first_seen = np.r_[True, edges[1:] != edges[:-1]]
        sides = np.full((2, len(geometry.edges)), -1)
        sides[0, edges[first_seen]] = owners[first_seen]
        sides[1, edges[~first_seen]] = owners[~first_seen]
        sides[1] = np.where(sides[1] < 0, sides[0], sides[1])
        sides = sides[:, self.d.carrier_edges]
        x = self.d.nodes
        contact = np.zeros(self.N, dtype=bool)
        contact[self.carrier_fixed] = True
        return dict(edge_a_n=coeff[0][sides], edge_b_n=coeff[1][sides], edge_a_p=coeff[2][sides],
                    edge_b_p=coeff[3][sides], edge_length=np.hypot(*(x[self.cj] - x[self.ci]).T),
                    edge_live=~(contact[self.ci] | contact[self.cj]))

    def element_ionisation(self, state, f, jacobian=False):
        """Impact ionisation per semiconductor element (amendments 2 and 3): ``G = A alpha(F_c) |J_c| / q`` for each carrier,
        given to the element's nodes by their box pieces, in the residual's scaled units. Returns the generation at
        each node and, with ``jacobian``, per element and local node the derivatives of the generation density in
        psi, delta_n and delta_p (each (S, 3)).

        E is the element's P1 gradient. J_c is the least-squares vector of the element's three edge current densities
        (the Scharfetter-Gummel flux of each edge without the box coupling, over its length), each edge weighted by
        its coupling in the element, max(cot, 0); exact whenever the densities come from one vector. F_c is the
        component of E along the carrier's current density, ``max(E . J_c / |J_c|, 0)`` (amendment 3: under a gate |E|
        is mostly the oxide's field across the channel current); with ``IONISATION_DRIVE = "magnitude"`` it is
        amendment 2's |E| where ``E . J_c > 0``. alpha and its derivatives vanish as F_c -> 0; at J = 0 the term and
        its derivatives are 0."""
        ii = self.ii
        tri, edge, sign, length, fit = ii["tri"], ii["edge"], ii["sign"], ii["length"], ii["fit"]
        n, p = f["n"], f["p"]
        ci = self.ci
        grad = np.einsum("ek,ekd->ed", state.psi[tri], ii["shape"])          # E = -V_T grad
        gmag = np.hypot(grad[:, 0], grad[:, 1])
        field = self.vt * gmag
        dbp, dbm = (bernoulli_derivative(f["delta"]), bernoulli_derivative(-f["delta"])) if jacobian else (0, 0)
        carriers = (
            ("n", ii["a_n"], ii["b_n"], ii["mu_n"], n[ci] * f["bm"] * f["en"],
             lambda X: (X + n[ci] * dbm * f["en"], -n[ci] * dbm * f["en"],
                        -X + n[ci] * f["bm"] * np.exp(-f["dphin"]), -n[ci] * f["bm"] * np.exp(-f["dphin"]))),
            ("p", ii["a_p"], ii["b_p"], ii["mu_p"], -p[ci] * f["bp"] * f["ep"],
             lambda X: (-X + p[ci] * dbp * f["ep"], -p[ci] * dbp * f["ep"],
                        X + p[ci] * f["bp"] * np.exp(f["dphip"]), -p[ci] * f["bp"] * np.exp(f["dphip"]))))
        density = np.zeros(len(tri))
        out = {"psi": np.zeros(tri.shape), "n": np.zeros(tri.shape), "p": np.zeros(tri.shape)}
        with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
            for name, a, b, mu, X, partials in carriers:
                scale = sign * mu[:, None] / length                          # (S, 3)
                d = scale * X[edge]
                J = np.einsum("edk,ek->ed", fit, d)
                jmag = np.hypot(J[:, 0], J[:, 1])
                unit_j = np.where(jmag[:, None] > 0, J / np.where(jmag > 0, jmag, 1.0)[:, None], 0.0)
                along = -(grad * unit_j).sum(axis=1)                             # E . J / |J| over V_T
                if IONISATION_DRIVE == "magnitude":
                    drive = np.where(along > 0, field, 0.0)
                else:
                    drive = np.where(along > 0, self.vt * along, 0.0)
                on = (drive > 0) & (jmag > 0) & ii["live"]
                alpha = np.where(on, a * np.exp(-b / drive), 0.0)
                density += alpha * jmag
                if not jacobian:
                    continue
                slope = np.where(alpha > 0, alpha * (b / drive) / drive, 0.0)     # d alpha / dF
                if IONISATION_DRIVE == "magnitude":
                    unit_g = np.where(gmag[:, None] > 0, grad / np.where(gmag > 0, gmag, 1.0)[:, None], 0.0)
                    dfield = self.vt * np.einsum("ed,ekd->ek", unit_g, ii["shape"])   # d|E| / d psi_k
                    dj = unit_j * alpha[:, None]                                  # alpha d|J| / dJ
                else:
                    dfield = -self.vt * np.einsum("ed,ekd->ek", unit_j, ii["shape"])  # dF / d psi_k through E
                    across = grad - (grad * unit_j).sum(axis=1)[:, None] * unit_j  # grad's part across J
                    # d(alpha(F) |J|) / dJ = alpha J / |J| + alpha'(F) |J| dF/dJ, with dF/dJ = -V_T across / |J|
                    dj = unit_j * alpha[:, None] - (slope * self.vt)[:, None] * across
                out["psi"] += (slope * jmag)[:, None] * dfield
                w = np.einsum("ed,edk->ek", dj, fit)                              # d(alpha |J|) / d d_k
                x_psii, x_psij, x_di, x_dj = partials(X)
                rows = np.arange(len(tri))
                for k in range(3):
                    first = np.where(sign[:, k] > 0, _A[k], _B[k])              # the local node at the edge's i
                    second = np.where(sign[:, k] > 0, _B[k], _A[k])
                    c = edge[:, k]
                    coef = w[:, k] * scale[:, k]
                    np.add.at(out["psi"], (rows, first), coef * x_psii[c])
                    np.add.at(out["psi"], (rows, second), coef * x_psij[c])
                    np.add.at(out[name], (rows, first), coef * x_di[c])
                    np.add.at(out[name], (rows, second), coef * x_dj[c])
        gen = np.bincount(tri.ravel(), (ii["piece"] * density[:, None]).ravel(), minlength=self.N)
        return (gen, out) if jacobian else gen

    def ionisation_checks(self, state):
        """The two resolution checks of the element form (amendment 2, the review's items 3 and 4), from the field:
        ``(contact, cells)``. ``contact`` is the largest ``alpha h`` (h the element's extent along E, alpha the larger
        carrier's at its |E|) over the elements left out next to an ohmic contact: above about 1e-2 the depleted
        region reaches the contact (reach-through) and the multiplication there is not counted. ``cells`` is the
        ionisation length ``1 / alpha`` over that extent at the element of the largest alpha: under about 5 the mesh
        does not resolve the multiplication (inf without ionising field)."""
        ii = self.ii
        x = self.d.nodes[ii["tri"]]
        grad = np.einsum("ek,ekd->ed", state.psi[ii["tri"]], ii["shape"])
        gmag = np.hypot(grad[:, 0], grad[:, 1])
        field = self.vt * gmag
        with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
            alpha = np.maximum(np.where(field > 0, ii["a_n"] * np.exp(-ii["b_n"] / field), 0.0),
                               np.where(field > 0, ii["a_p"] * np.exp(-ii["b_p"] / field), 0.0))
            unit = np.where(gmag[:, None] > 0, grad / np.where(gmag > 0, gmag, 1.0)[:, None], 0.0)
        along = np.einsum("ekd,ed->ek", x, unit)
        extent = along.max(axis=1) - along.min(axis=1)
        dead = ~ii["live"]
        contact = float(np.max(alpha[dead] * extent[dead])) if np.any(dead) else 0.0
        k = int(np.argmax(np.where(ii["live"], alpha, -1.0)))
        cells = float(1.0 / (alpha[k] * extent[k])) if alpha[k] > 0 and extent[k] > 0 else np.inf
        return contact, cells

    def generation(self, state, f):
        """The impact-ionisation generation at each node, in the residual's units (``IONISATION_FORM``)."""
        if IONISATION_FORM == "edge":
            G = self.edge_ionisation(f)["G"] / 2
            return np.bincount(self.ci, G, minlength=self.N) + np.bincount(self.cj, G, minlength=self.N)
        return self.element_ionisation(state, f)

    def edge_ionisation(self, f):
        """Per carrier edge: the impact-ionisation generation ``G_e = L (alpha_n |g| + alpha_p |h|)`` (half to each
        end, in the fluxes' scaled units) and its derivatives in Delta, g and h.

        E is the edge field ``|Delta| V_T / L``. A carrier counts on an edge only where the field drives it along its
        flux there (``flux * Delta < 0``, with g minus the electrons' particle flux i -> j and h the holes'); elsewhere,
        and where its flux is 0, alpha = 0. alpha and its derivatives vanish as E -> 0, and d|J|/dJ at 0 is taken as
        0, so the derivatives stay finite."""
        ii = self.ii
        delta, g, h = f["delta"], f["g"], f["h"]
        length = ii["edge_length"]
        field = np.abs(delta) * self.vt / length
        with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
            def side_mean(a, b):
                # alpha and d alpha / d Delta = alpha b / E^2 * dE/dDelta, dE/dDelta = sign(Delta) V_T / L, as the mean
                # of the edge's two sides; the derivative only where alpha > 0: there E > b / 709, so b / E^2 is
                # finite (alpha = 0 and b / E^2 = inf elsewhere)
                alpha = np.where(field > 0, a * np.exp(-b / field), 0.0)
                slope = np.where(alpha > 0, alpha * (b / field) / field, 0.0)
                return alpha.mean(axis=0), slope.mean(axis=0) * np.sign(delta) * self.vt / length
            an, dan = side_mean(ii["edge_a_n"], ii["edge_b_n"])
            ap, dap = side_mean(ii["edge_a_p"], ii["edge_b_p"])
        on_n = ((g * delta < 0) & ii["edge_live"]).astype(float)
        on_p = ((h * delta < 0) & ii["edge_live"]).astype(float)
        G = length * (on_n * an * np.abs(g) + on_p * ap * np.abs(h))
        return dict(G=G, dG_ddelta=length * (on_n * dan * np.abs(g) + on_p * dap * np.abs(h)),
                    dG_dg=length * on_n * an * np.sign(g), dG_dh=length * on_p * ap * np.sign(h))

    # ---- the reference -------------------------------------------------------------------------------
    def reference(self, voltages):
        """``ref`` in V_T units for {contact name: volts}: the voltage of the node's majority contact, else 0."""
        ref = np.full(self.N, np.nan)
        volts = np.array([voltages[name] / self.vt for name in self.owner_names] + [0.0])
        ref[self.s] = volts[self.owner[self.s]]          # owner -1 picks the trailing 0
        return ref

    def set_bias(self, state, voltages):
        """Move ``state`` to the reference of ``voltages``, keeping every quasi-Fermi potential, then set the
        Dirichlet values."""
        new = self.reference(voltages)
        s = self.s
        shift = state.ref[s] - new[s]
        state.delta_n[s] += shift
        state.delta_p[s] += shift
        state.ref[:] = new
        self.apply_dirichlet(state, self.dirichlet(voltages, new))

    # ---- densities -----------------------------------------------------------------------------------
    def densities(self, state):
        """Scaled n, p (``/C0``): 0 off the semiconductor."""
        n = np.zeros(self.N)
        p = np.zeros(self.N)
        s = self.s
        n[s] = self.ni_hat[s] * np.exp(state.psi[s] - state.ref[s] - state.delta_n[s])
        p[s] = self.ni_hat[s] * np.exp(state.ref[s] + state.delta_p[s] - state.psi[s])
        return n, p

    def exponent_arguments(self, state):
        """The largest |argument| of any exponential the residual takes (amendment: <= EXPONENT_LIMIT)."""
        s = self.s
        args = [np.abs(state.psi[s] - state.ref[s] - state.delta_n[s]),
                np.abs(state.ref[s] + state.delta_p[s] - state.psi[s])]
        if len(self.ci):
            dphin, dphip = self._dphi(state)
            args += [np.abs(dphin), np.abs(dphip)]
        return float(max((np.max(a) for a in args if len(a)), default=0.0))

    # ---- boundary values -------------------------------------------------------------------------
    def dirichlet(self, voltages, ref):
        """Scaled potential and deltas at the contact nodes for {contact name: volts} and the reference ``ref``.

        At an ohmic contact ``phi = V`` for both carriers, so ``delta = V / V_T - ref`` (amendment 1.1: not 0 where
        the node's reference is another contact's voltage or 0)."""
        d = self.d
        net = d.net_doping
        psi, dn, dp = {}, {}, {}
        for name, nodes, kind, phi_ms in d.contacts:
            v = voltages[name]
            if kind == "ohmic":
                ni = d.ni[nodes]
                psi_val = v / self.vt + np.arcsinh(net[nodes] / (2.0 * ni))
                for k, node in enumerate(nodes):
                    psi[node] = psi_val[k]
                    dn[node] = dp[node] = v / self.vt - ref[node]
            else:
                for node in nodes:
                    psi[node] = (v - phi_ms) / self.vt
        return psi, dn, dp

    def apply_dirichlet(self, state, values):
        psi, dn, dp = values
        for node, value in psi.items():
            state.psi[node] = value
        for node, value in dn.items():
            state.delta_n[node] = value
        for node, value in dp.items():
            state.delta_p[node] = value

    # ---- residual -----------------------------------------------------------------------------------
    def _dphi(self, state):
        ci, cj = self.ci, self.cj
        dref = state.ref[cj] - state.ref[ci]
        return (dref + (state.delta_n[cj] - state.delta_n[ci]),
                dref + (state.delta_p[cj] - state.delta_p[ci]))

    def fluxes(self, state):
        """Per carrier edge: Delta, B(Delta), B(-Delta), the scaled fluxes g (electrons) and h (holes) and the
        pieces the Jacobian needs. The Scharfetter–Gummel fluxes without cancellation:
        ``g = a n_i B(-Delta) expm1(-dphi_n)``, ``h = -a p_i B(Delta) expm1(dphi_p)``."""
        n, p = self.densities(state)
        ci, cj = self.ci, self.cj
        delta = state.psi[cj] - state.psi[ci]
        bp, bm = bernoulli(delta), bernoulli(-delta)
        dphin, dphip = self._dphi(state)
        en, ep = np.expm1(-dphin), np.expm1(dphip)
        gn = self.an * n[ci]           # the flux's prefactors before the Bernoulli and the exponential
        hp = self.ap * p[ci]
        g = gn * bm * en
        h = -hp * bp * ep
        return dict(delta=delta, bp=bp, bm=bm, dphin=dphin, dphip=dphip, en=en, ep=ep, gn=gn, hp=hp, g=g, h=h,
                    n=n, p=p)

    def term_magnitudes(self, state, f=None):
        """Per carrier edge, the rounding magnitude of g and h: their relative errors from n_i, B and the products
        (``|psi_i| + |psi_j| + |ref_i| + |delta_i|`` from the exponent and Delta arguments) and the absolute error of
        dphi from its operands ``|ref_j - ref_i| + |delta_i| + |delta_j|``."""
        f = self.fluxes(state) if f is None else f
        ci, cj = self.ci, self.cj
        psi_mag = 1.0 + np.abs(state.psi[ci]) + np.abs(state.psi[cj]) + np.abs(state.ref[ci])
        dref = np.abs(state.ref[cj] - state.ref[ci])
        gm = f["gn"] * f["bm"] * (np.abs(f["en"]) * (psi_mag + np.abs(state.delta_n[ci]))
                                  + np.exp(-f["dphin"]) * (dref + np.abs(state.delta_n[ci]) + np.abs(state.delta_n[cj])))
        hm = f["hp"] * f["bp"] * (np.abs(f["ep"]) * (psi_mag + np.abs(state.delta_p[ci]))
                                  + np.exp(f["dphip"]) * (dref + np.abs(state.delta_p[ci]) + np.abs(state.delta_p[cj])))
        return gm, hm

    def recombination(self, state, n, p):
        """Per piece: r and its derivatives in psi, delta_n and delta_p; ``n p - ni^2 = ni^2 expm1(delta_p - delta_n)``."""
        d = self.d
        node = d.pieces["node"]
        nii = d.ni[node]
        excess = nii * nii * np.expm1(state.delta_p[node] - state.delta_n[node])
        nsi, psi_ = n * self.c0, p * self.c0
        r, dr_n, dr_p = recombination(d, nsi, psi_, d.ni, excess=excess)
        nn, pp = nsi[node], psi_[node]
        # chain rule: dn/dpsi = n, dn/ddelta_n = -n, dp/dpsi = -p, dp/ddelta_p = p
        return r, dr_n * nn - dr_p * pp, -dr_n * nn, dr_p * pp

    def residual(self, state, parts=False):
        N = self.N
        d = self.d
        n, p = self.densities(state)
        fpsi = np.bincount(self.ei, self.b * (state.psi[self.ei] - state.psi[self.ej]), minlength=N) \
            + np.bincount(self.ej, self.b * (state.psi[self.ej] - state.psi[self.ei]), minlength=N)
        fpsi -= self.kappa * (self.vol * (p - n) + self.dop_hat)
        f = self.fluxes(state)
        g, h = f["g"], f["h"]
        fn = np.bincount(self.ci, g, minlength=N) - np.bincount(self.cj, g, minlength=N)
        fp = np.bincount(self.ci, h, minlength=N) - np.bincount(self.cj, h, minlength=N)
        r, _, _, _ = self.recombination(state, n, p)
        rho = np.bincount(d.pieces["node"], self.rec_weight * r, minlength=N)
        fn -= rho
        fp += rho
        if self.ii is not None:                                   # impact ionisation: a pair per event
            gen = self.generation(state, f)
            fn += gen
            fp -= gen
        if parts:
            return fpsi, fn, fp, f, rho
        return fpsi, fn, fp

    def residual_ratios(self, state):
        """Per equation: (largest |F_i| / (eps M_i), its node) over the free nodes (amendment A8, operands counted)."""
        N = self.N
        d = self.d
        eps = np.finfo(float).eps
        fpsi, fn, fp, f, rho = self.residual(state, parts=True)
        n, p = f["n"], f["p"]
        lap = np.abs(self.b) * (np.abs(state.psi[self.ei]) + np.abs(state.psi[self.ej]))
        mag_psi = (np.bincount(self.ei, lap, minlength=N) + np.bincount(self.ej, lap, minlength=N)
                   + self.kappa * (self.vol * (np.abs(p) + np.abs(n)) + np.abs(self.dop_hat)))
        gm, hm = self.term_magnitudes(state, f)
        mag_n = np.bincount(self.ci, gm, minlength=N) + np.bincount(self.cj, gm, minlength=N) + np.abs(rho)
        mag_p = np.bincount(self.ci, hm, minlength=N) + np.bincount(self.cj, hm, minlength=N) + np.abs(rho)
        free_psi = np.ones(N, dtype=bool)
        free_psi[self.psi_fixed] = False
        free_c = np.zeros(N, dtype=bool)
        free_c[d.semi_nodes] = True
        free_c[self.carrier_fixed] = False
        out = []
        for fv, mag, free in ((fpsi, mag_psi, free_psi), (fn, mag_n, free_c), (fp, mag_p, free_c)):
            with np.errstate(invalid="ignore", divide="ignore"):
                ratio = np.where(free, np.abs(fv) / (eps * np.where(mag > 0, mag, np.inf)), 0.0)
            ratio = np.where(np.isfinite(ratio), ratio, np.where(free & (fv != 0), np.inf, 0.0))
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
    def jacobian(self, state, dirichlet=True):
        """Jacobian of the stacked residual in (psi, delta_n, delta_p); carrier rows and columns from N on.

        With ``dirichlet=False`` the rows of the fixed nodes keep their residual derivatives (for the linearised
        contact currents and electrode charges); ``is_fixed`` is returned either way."""
        N, Ns, s_index = self.N, self.Ns, self.d.semi_index
        rows, cols, vals = [], [], []

        def add(r, c, v):
            rows.append(r)
            cols.append(c)
            vals.append(v)

        f = self.fluxes(state)
        n, p = f["n"], f["p"]
        # Poisson: Laplacian and the charge of the semiconductor nodes
        ei, ej, b = self.ei, self.ej, self.b
        add(ei, ei, b); add(ei, ej, -b); add(ej, ej, b); add(ej, ei, -b)
        sn = self.d.semi_nodes
        kv = self.kappa * self.vol[sn]
        add(sn, sn, kv * (n[sn] + p[sn]))
        add(sn, N + np.arange(Ns), -kv * n[sn])
        add(sn, N + Ns + np.arange(Ns), -kv * p[sn])
        # carrier fluxes
        ci, cj = self.ci, self.cj
        dbp, dbm = bernoulli_derivative(f["delta"]), bernoulli_derivative(-f["delta"])
        g, h = f["g"], f["h"]
        ni_, nj_ = N + s_index[ci], N + s_index[cj]
        pi_, pj_ = N + Ns + s_index[ci], N + Ns + s_index[cj]
        g_side = f["gn"] * dbm * f["en"]                    # d g / d psi_i from B(-Delta), minus that for psi_j
        g_psii, g_psij = g + g_side, -g_side
        g_tail = f["gn"] * f["bm"] * np.exp(-f["dphin"])
        g_di, g_dj = -g + g_tail, -g_tail
        h_side = f["hp"] * dbp * f["ep"]
        h_psii, h_psij = -h + h_side, -h_side
        h_tail = f["hp"] * f["bp"] * np.exp(f["dphip"])
        h_di, h_dj = h + h_tail, -h_tail
        for row, sign in ((ni_, 1.0), (nj_, -1.0)):
            add(row, ci, sign * g_psii); add(row, cj, sign * g_psij)
            add(row, ni_, sign * g_di); add(row, nj_, sign * g_dj)
        for row, sign in ((pi_, 1.0), (pj_, -1.0)):
            add(row, ci, sign * h_psii); add(row, cj, sign * h_psij)
            add(row, pi_, sign * h_di); add(row, pj_, sign * h_dj)
        if self.ii is not None and IONISATION_FORM == "element":
            # the generation density of each element goes to its nodes by their pieces: + in the electron rows and
            # - in the hole rows
            _, dg = self.element_ionisation(state, f, jacobian=True)
            ii = self.ii
            tri, piece = ii["tri"], ii["piece"]
            for q in range(3):
                for row_of, sign in ((lambda nodes: N + s_index[nodes], 1.0), (lambda nodes: N + Ns + s_index[nodes], -1.0)):
                    row = row_of(tri[:, q])
                    for m in range(3):
                        col = tri[:, m]
                        add(row, col, sign * piece[:, q] * dg["psi"][:, m])
                        add(row, N + s_index[col], sign * piece[:, q] * dg["n"][:, m])
                        add(row, N + Ns + s_index[col], sign * piece[:, q] * dg["p"][:, m])
        elif self.ii is not None:
            # G_e / 2 at each end, + in the electron rows and - in the hole rows; G_e depends on Delta = psi_j - psi_i,
            # on g (psi_i, psi_j, delta_n i, j) and on h (psi_i, psi_j, delta_p i, j)
            k = self.edge_ionisation(f)
            dd, dg, dh = k["dG_ddelta"] / 2, k["dG_dg"] / 2, k["dG_dh"] / 2
            d_psii = -dd + dg * g_psii + dh * h_psii
            d_psij = dd + dg * g_psij + dh * h_psij
            for end_n, end_p in ((ni_, pi_), (nj_, pj_)):
                for row, sign in ((end_n, 1.0), (end_p, -1.0)):
                    add(row, ci, sign * d_psii); add(row, cj, sign * d_psij)
                    add(row, ni_, sign * dg * g_di); add(row, nj_, sign * dg * g_dj)
                    add(row, pi_, sign * dh * h_di); add(row, pj_, sign * dh * h_dj)
        # recombination: fn -= rho, fp += rho
        d = self.d
        _, dr_psi, dr_dn, dr_dp = self.recombination(state, n, p)
        node = d.pieces["node"]
        w = self.rec_weight
        nrow, prow = N + s_index[node], N + Ns + s_index[node]
        add(nrow, node, -w * dr_psi); add(nrow, nrow, -w * dr_dn); add(nrow, prow, -w * dr_dp)
        add(prow, node, w * dr_psi); add(prow, nrow, w * dr_dn); add(prow, prow, w * dr_dp)
        rows = np.concatenate(rows)
        cols = np.concatenate(cols)
        vals = np.concatenate(vals)
        # Dirichlet rows: identity
        fixed = np.concatenate([self.psi_fixed, N + s_index[self.carrier_fixed],
                                N + Ns + s_index[self.carrier_fixed]])
        is_fixed = np.zeros(N + 2 * Ns, dtype=bool)
        is_fixed[fixed] = True
        if not dirichlet:
            return CooMatrix(rows.astype(np.int64), cols.astype(np.int64), vals, (N + 2 * Ns, N + 2 * Ns)), is_fixed
        keep = ~is_fixed[rows]
        rows = np.concatenate([rows[keep], fixed])
        cols = np.concatenate([cols[keep], fixed])
        vals = np.concatenate([vals[keep], np.ones(len(fixed))])
        return CooMatrix(rows.astype(np.int64), cols.astype(np.int64), vals, (N + 2 * Ns, N + 2 * Ns)), is_fixed

    def stacked_residual(self, state):
        fpsi, fn, fp = self.residual(state)
        s = self.d.semi_nodes
        return np.concatenate([fpsi, fn[s], fp[s]])

    def _limited_update(self, state, dpsi, ddn, ddp):
        """Apply an update with the registered limits; returns (applied scale, psi log-damped) or None on failure.

        The update is scaled so that no psi or delta moves by more than STEP_LIMIT (V_T); then psi keeps the first
        solver's log damping above 1 V_T. A trial whose exponent arguments exceed EXPONENT_LIMIT is halved, at most
        EXPONENT_HALVINGS times."""
        s = self.s
        biggest = max(float(np.max(np.abs(dpsi))) if len(dpsi) else 0.0,
                      float(np.max(np.abs(ddn))) if len(ddn) else 0.0,
                      float(np.max(np.abs(ddp))) if len(ddp) else 0.0)
        t = 1.0 if biggest <= STEP_LIMIT else STEP_LIMIT / biggest
        big = np.abs(t * dpsi) > 1.0
        saved = state.copy()
        for _ in range(EXPONENT_HALVINGS + 1):
            step_psi = t * dpsi
            step_psi = np.where(np.abs(step_psi) > 1.0, np.sign(step_psi) * np.log1p(np.abs(step_psi)), step_psi)
            state.psi += step_psi
            state.delta_n[s] += t * ddn
            state.delta_p[s] += t * ddp
            if self.exponent_arguments(state) <= EXPONENT_LIMIT:
                return t, bool(np.any(big)), step_psi
            state.assign(saved)
            t *= 0.5
        return None

    def newton(self, state):
        """Full Newton from ``state`` (Dirichlet values already set). Returns (converged, iterations, norms).

        With impact ionisation, the call first converges without it, then goes on with it from there: after a bias
        step the potential next to a contact jumps, and the transient field in Newton's first iterates otherwise
        feeds the generation back on itself (a realistic hole coefficient ran away on 0.5 nm cells). The
        iterations of both runs count, and ``self.phase_iterations`` adds them up per phase (without, with); a first
        run that does not converge is dropped and the second starts from the call's state. Without impact
        ionisation the call is as before."""
        if self.ii is None:
            return self._newton_orders(state)
        ii, saved = self.ii, state.copy()
        self.ii = None
        try:
            relaxed, first, _ = self._newton_orders(state)
        finally:
            self.ii = ii
        if not relaxed:
            state.assign(saved)
        converged, more, norms = self._newton_orders(state)
        self.phase_iterations[0] += first
        self.phase_iterations[1] += more
        return converged, first + more, norms

    def avalanche_current(self, state):
        """e times the generation by impact ionisation over the device, in A/m (0 without it)."""
        if self.ii is None:
            return 0.0
        f = self.fluxes(state)
        return ELEMENTARY_CHARGE * self.vt * self.c0 * self.mu * float(np.sum(self.generation(state, f)))

    def _newton_orders(self, state):
        """``newton`` without the impact-ionisation start: the symmetric order, then the default order's rerun.

        The linear solves take the symmetric elimination order first (``_newton_solve``). A call that stops early
        with it (a non-finite residual, Jacobian or step, a singular solve, or no admissible update) is run again
        from the same state with SciPy's default order and partial pivoting, the solve used before; the iterations
        of both runs count, and ``self.fallbacks`` counts the reruns. A call that uses its whole iteration budget is
        not run again (amendment 1, post hoc: such a rerun had never converged, and doubled the cost of every
        halving)."""
        saved = state.copy()
        self.stopped_early = False
        converged, iterations, norms = self._newton(state, "symmetric")
        if converged or not self.stopped_early:
            return converged, iterations, norms
        state.assign(saved)
        self.fallbacks = getattr(self, "fallbacks", 0) + 1
        converged, more, norms = self._newton(state, "default")
        return converged, iterations + more, norms

    def newton_with_default_order(self, state):
        """One Newton call with SciPy's default order and partial pivoting only (the ramp's last try)."""
        self.stopped_early = False
        return self._newton(state, "default")

    def _stop_early(self, it, norms):
        self.stopped_early = True
        return False, it, norms

    def _dissection(self, matrix):
        """The elimination order of the unknowns (psi, then the two carriers) that dissects the mesh; a node's three stay together."""
        if self._place is None:
            node = np.concatenate([np.arange(self.N), self.d.semi_nodes, self.d.semi_nodes])
            plane = np.asarray(self.d.nodes, dtype=float)[node]
            self._place = nested_dissection(matrix, np.column_stack([plane, np.zeros(len(node))]), groups=node)
        return self._place

    def _newton(self, state, order):
        """One Newton run with the linear solves of ``order`` (see ``_newton_solve``)."""
        N, s = self.N, self.d.semi_nodes
        norms = (np.inf, np.inf, np.inf)
        history = []
        self.last_info = None
        for it in range(1, NEWTON_ITERATIONS + 1):
            jac, is_fixed = self.jacobian(state)
            rhs = -self.stacked_residual(state)
            rhs[is_fixed] = 0.0
            if not np.all(np.isfinite(rhs)) or not np.all(np.isfinite(jac.values)):
                return self._stop_early(it, norms)
            # row equilibration by the largest entry (the unknowns are all in V_T units)
            row = np.zeros(jac.shape[0])
            np.maximum.at(row, jac.rows, np.abs(jac.values))
            row[row == 0.0] = 1.0
            values = jac.values / row[jac.rows]
            try:
                step = _newton_solve(CooMatrix(jac.rows, jac.cols, values, jac.shape), rhs / row, order, self._dissection)
            except ValueError:
                return self._stop_early(it, norms)
            if not np.all(np.isfinite(step)):
                return self._stop_early(it, norms)
            applied = self._limited_update(state, step[:N], step[N:N + len(s)], step[N + len(s):])
            if applied is None:
                return self._stop_early(it, norms)
            t, damped, step_psi = applied
            norms = (float(np.max(np.abs(step_psi))),
                     float(np.max(np.abs(t * step[N:N + len(s)]))) if len(s) else 0.0,
                     float(np.max(np.abs(t * step[N + len(s):]))) if len(s) else 0.0)
            history.append(norms)
            if t == 1.0 and not damped and max(norms) <= NEWTON_TOLERANCE:
                self._converged_info(state, history)
                return True, it, norms
            if t == 1.0 and not damped and self.floor_reached(state, history):
                return True, it, norms
        self.floor_reached(state, history)
        return False, NEWTON_ITERATIONS, norms

    # ---- Gummel -------------------------------------------------------------------------------------
    def _poisson_frozen(self, state):
        """Nonlinear Poisson in psi with the quasi-Fermi potentials frozen (Newton on psi)."""
        N, s = self.N, self.d.semi_nodes
        fixed = np.zeros(N, dtype=bool)
        fixed[self.psi_fixed] = True
        lap_rows = np.concatenate([self.ei, self.ei, self.ej, self.ej])
        lap_cols = np.concatenate([self.ei, self.ej, self.ej, self.ei])
        lap_vals = np.concatenate([self.b, -self.b, self.b, -self.b])
        for _ in range(NEWTON_ITERATIONS):
            fpsi, _, _ = self.residual(state)
            n, p = self.densities(state)
            diag = self.kappa * self.vol[s] * (n[s] + p[s])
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

    def _continuity(self, state, carrier):
        """One carrier's continuity in its delta with psi and the other carrier frozen: Newton on that block."""
        N, Ns = self.N, self.Ns
        s = self.s
        lo = N if carrier == "n" else N + Ns
        target = state.delta_n if carrier == "n" else state.delta_p
        for _ in range(NEWTON_ITERATIONS):
            jac, is_fixed = self.jacobian(state)
            sel = (jac.rows >= lo) & (jac.rows < lo + Ns) & (jac.cols >= lo) & (jac.cols < lo + Ns)
            rows, cols, vals = jac.rows[sel] - lo, jac.cols[sel] - lo, jac.values[sel]
            rhs = -self.stacked_residual(state)[lo:lo + Ns]
            rhs[is_fixed[lo:lo + Ns]] = 0.0
            row = np.zeros(Ns)
            np.maximum.at(row, rows, np.abs(vals))
            row[row == 0.0] = 1.0
            step = _sparse_solve(CooMatrix(rows, cols, vals / row[rows], (Ns, Ns)), rhs / row)
            if not np.all(np.isfinite(step)):
                return False
            biggest = float(np.max(np.abs(step))) if Ns else 0.0
            t = 1.0 if biggest <= STEP_LIMIT else STEP_LIMIT / biggest
            target[s] += t * step
            if t == 1.0 and biggest <= NEWTON_TOLERANCE * 0.1:
                break
        return True

    def gummel(self, state):
        s = self.d.semi_nodes
        norms = (np.inf, np.inf, np.inf)
        history = []
        self.last_info = None
        for it in range(1, GUMMEL_ITERATIONS + 1):
            old = state.copy()
            self._poisson_frozen(state)
            if not self._continuity(state, "n") or not self._continuity(state, "p"):
                return False, it, norms
            norms = (float(np.max(np.abs(state.psi - old.psi))),
                     float(np.max(np.abs(state.delta_n[s] - old.delta_n[s]))),
                     float(np.max(np.abs(state.delta_p[s] - old.delta_p[s]))))
            if not all(np.isfinite(norms)) or self.exponent_arguments(state) > EXPONENT_LIMIT:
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
        """Charge-neutral equilibrium guess (phi = 0), then the nonlinear Poisson at frozen quasi-Fermi potentials."""
        d = self.d
        s = d.semi_nodes
        psi = np.zeros(self.N)
        net = d.net_doping
        psi[s] = np.arcsinh(net[s] / (2.0 * d.ni[s]))
        ref = self.reference(voltages)
        dn = np.full(self.N, np.nan)
        dp = np.full(self.N, np.nan)
        dn[s] = -ref[s]
        dp[s] = -ref[s]
        state = State(psi, dn, dp, ref)
        self.apply_dirichlet(state, self.dirichlet(voltages, ref))
        self._poisson_frozen(state)
        self.apply_dirichlet(state, self.dirichlet(voltages, ref))
        return state

    def solve(self, state, method):
        return self.newton(state) if method == "newton" else self.gummel(state)

    # ---- currents -------------------------------------------------------------------------------------
    def contact_weights(self):
        """{ohmic contact name: w} with w = 1 on the contact, 0 on the other ohmic contacts and discrete-harmonic
        (cot couplings of the semiconductor elements) on the other semiconductor nodes; 0 off the semiconductor and
        in parts that touch no ohmic contact."""
        if self._weights is not None:
            return self._weights
        d = self.d
        s, Ns, s_index = self.s, self.Ns, d.semi_index
        coupling = d.semi_coupling[d.carrier_edges]
        ci, cj = s_index[self.ci], s_index[self.cj]
        ohmic = [(name, np.asarray(nodes)) for name, nodes, kind, _ in d.contacts if kind == "ohmic"]
        fixed = np.zeros(Ns, dtype=bool)
        for _, nodes in ohmic:
            fixed[s_index[nodes]] = True
        # nodes connected to some ohmic contact
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        graph = coo_matrix((np.ones(len(ci)), (ci, cj)), shape=(Ns, Ns))
        _, label = connected_components(graph, directed=False)
        live = np.isin(label, np.unique(label[fixed]))
        free = live & ~fixed
        rows = np.concatenate([ci, cj, ci, cj])
        cols = np.concatenate([ci, cj, cj, ci])
        vals = np.concatenate([coupling, coupling, -coupling, -coupling])
        keep = free[rows]
        rows, cols, vals = rows[keep], cols[keep], vals[keep]
        ident = np.flatnonzero(~free)
        rows = np.concatenate([rows, ident])
        cols = np.concatenate([cols, ident])
        vals = np.concatenate([vals, np.ones(len(ident))])
        out = {}
        for name, nodes in ohmic:
            rhs = np.zeros(Ns)
            rhs[s_index[nodes]] = 1.0
            w = _sparse_solve(CooMatrix(rows.astype(np.int64), cols.astype(np.int64), vals, (Ns, Ns)), rhs)
            w = np.where(live, w, 0.0)
            full = np.zeros(self.N)
            full[s] = w
            out[name] = full
        self._weights = out
        return out

    def contact_currents(self, state):
        """{name: (I_n, I_p, flux magnitude, I_weighted, its flux magnitude, residual share)} in A/m (positive enters
        the device), the recombination current and its magnitude.

        I_n and I_p are the contact residual (a); I_weighted is the weighted residual (b),
        ``sum over edges of (g + h)(w_i - w_j)`` with the harmonic weight of ``contact_weights``. The residual share is
        ``sum_i w_i (|F_n,i| + |F_p,i|)`` over the free carrier nodes: the part of the residual the solve left that the
        contact carries. The weights sum to 1 at every node connected to an ohmic contact, so the shares of all contacts
        bound the current imbalance and each carrier's balance with the recombination current."""
        _, fn, fp, f, rho = self.residual(state, parts=True)
        unit = ELEMENTARY_CHARGE * self.vt * self.c0 * self.mu
        gm, hm = self.term_magnitudes(state, f)
        mag = (np.bincount(self.ci, gm + hm, minlength=self.N) + np.bincount(self.cj, gm + hm, minlength=self.N)
               + 2.0 * np.abs(rho))
        weights = self.contact_weights()
        total = f["g"] + f["h"]
        # the residual the solve left at the free carrier nodes, both carriers
        free = np.zeros(self.N, dtype=bool)
        free[self.s] = True
        free[self.carrier_fixed] = False
        left = np.where(free, np.abs(fn) + np.abs(fp), 0.0)
        out = {}
        for name, nodes, kind, _ in self.d.contacts:
            if kind == "gate":
                out[name] = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
                continue
            w = weights[name]
            dw = w[self.ci] - w[self.cj]
            out[name] = (unit * float(np.sum(fn[nodes])), unit * float(np.sum(fp[nodes])),
                         unit * float(np.sum(mag[nodes])),
                         unit * float(np.sum(total * dw)), unit * float(np.sum((gm + hm) * np.abs(dw))),
                         unit * float(np.sum(w * left)))
        total_rec = unit * float(np.sum(rho))
        rec_mag = unit * float(np.sum(np.abs(rho)))
        return out, total_rec, rec_mag
