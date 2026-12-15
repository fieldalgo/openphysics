# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Reissner-Mindlin plate bending on a triangle mesh of the mid-surface, without shear locking.

Import this submodule explicitly; docs/packages/galerkin/mindlin_plate.md holds the contract.
Static, linear, isotropic, one layer. The unknowns are the deflection w (along +z, P1 on the
vertices) and the section rotation beta = (beta_x, beta_y) (P2: vertices and edge midpoints),
defined by the in-plane displacement u_a = -z beta_a, so beta -> grad w for thin plates.

Element (Duran-Liberman type): the transverse shear strain grad w - beta enters the energy only
through its projection onto the lowest-order Nedelec (first kind) space, fixed by the tangential
moments of every edge e, int_e (beta - grad w) . tau ds, which P2 beta and P1 w give exactly
(Simpson's rule on the edge). Because grad P1 lies in that space, the Kirchhoff constraint can be
met exactly by the discrete fields, so thin plates do not lock. Bending
1/2 int D [(1 - nu) kappa : kappa + nu tr(kappa)^2], kappa = sym grad beta, D = E t^3 / (12 (1 - nu^2)),
and shear 1/2 int k G t |gamma_h|^2 are integrated exactly; 15 unknowns per triangle.

SI units, keyword-only registry names. youngs_modulus (Pa), poisson_ratio and thickness (m) are
scalars or {region name: value}; shear_correction_factor k (default 5/6). gauge_pressure p acts on the
top face (outward normal +z): positive p pushes the plate towards -z (load per area q = -p); a scalar,
{region name: value} or callable(points (Q, 2)) -> (Q,). force = {vertex index: N along +z}.
supports = {boundary_edges tag: "clamped" | "simply_supported" | "simply_supported_soft"}; prescribed =
{tag: (deflection(points) -> (n,), rotation(points) -> (n, 2))} sets every node of those edges.
JAX or PyTorch values raise TypeError (no derivatives in this step).
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.sparse.csgraph import connected_components

from .core.checks import contains_live
from ._public import ResultSurface, refuse_text

__all__ = ["SUPPORTS", "MindlinPlateResult", "solve_mindlin_plate"]

#: the support kinds, strongest first (a node on edges of several kinds takes the strongest)
SUPPORTS = ("clamped", "simply_supported", "simply_supported_soft")
#: a vertex whose hard simply supported edges turn by more than this (rad) is a corner: beta = 0 there
_CORNER = np.pi / 6

# three-point edge-midpoint rule (degree 2) and seven-point rule (degree 5), barycentric
_MID = (np.array([[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]]), np.full(3, 1.0 / 3.0))
_a1, _b1 = 0.059715871789770, 0.470142064105115
_a2, _b2 = 0.797426985353087, 0.101286507323456
_SEVEN = (np.array([[1 / 3, 1 / 3, 1 / 3], [_a1, _b1, _b1], [_b1, _a1, _b1], [_b1, _b1, _a1],
                    [_a2, _b2, _b2], [_b2, _a2, _b2], [_b2, _b2, _a2]]),
          np.array([0.225, *[0.132394152788506] * 3, *[0.125939180544827] * 3]))


@dataclass(frozen=True)
class MindlinPlateResult(ResultSurface):
    """Deflection and rotation at the nodes, element curvature, moments and shear forces.

    deflection (N,) m at the vertices. rotation (N + E, 2): beta at the vertices, then at the
    midpoints of ``edges`` (E, 2 vertex indices) in that order. curvature [k_xx, k_yy, k_xy] (1/m),
    moment_per_width [M_xx, M_yy, M_xy] (N m/m) with M = -D [(1 - nu) kappa + nu tr(kappa) I], and
    shear_force_per_width [Q_x, Q_y] (N/m) = k G t transverse_shear_strain, (T, 3) and (T, 2):
    element averages (the curvature and the reduced shear strain are linear on a triangle, so these
    are the values at the centroid). applied_force and reaction_force (N,) are the vertical nodal
    forces in N (reaction nonzero only at vertices whose deflection is held); strain_energy in J.
    """
    UNITS = MappingProxyType({"deflection": "m", "rotation": "rad", "curvature": "1/m",
                              "moment_per_width": "N", "shear_force_per_width": "N/m",
                              "transverse_shear_strain": "1", "applied_force": "N", "reaction_force": "N",
                              "strain_energy": "J"})
    BASIS = "3d"
    PER_DEPTH_KIND = "forces"

    deflection: np.ndarray
    rotation: np.ndarray
    edges: np.ndarray
    curvature: np.ndarray
    moment_per_width: np.ndarray
    shear_force_per_width: np.ndarray
    transverse_shear_strain: np.ndarray
    applied_force: np.ndarray
    reaction_force: np.ndarray
    strain_energy: float


_QUANTITIES = ("youngs_modulus", "poisson_ratio", "thickness", "shear_correction_factor", "gauge_pressure",
               "force", "prescribed")


def _element_values(mesh, value, name, check):
    if isinstance(value, Mapping):
        values = mesh.by_region({k: float(v) for k, v in value.items()})
    else:
        values = np.full(mesh.num_triangles, float(np.asarray(value, dtype=float)))
    values = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(values)) or not check(values):
        raise ValueError(f"{name} out of range")
    return values


class _Geometry:
    """Edges, barycentric gradients and the P2 / Whitney element data of a triangle mesh."""

    def __init__(self, mesh):
        p = np.asarray(mesh.nodes, dtype=float)
        t = np.asarray(mesh.triangles, dtype=int)
        if p.ndim != 2 or p.shape[1] != 2 or t.ndim != 2 or t.shape[1] != 3 or len(t) == 0:
            raise ValueError("mesh must be a 2D triangle mesh")
        x = p[t]                                                   # (T, 3, 2)
        j, l = (1, 2, 0), (2, 0, 1)                                # local edge k joins vertex j[k] -> l[k]
        d = x[:, l] - x[:, j]                                      # (T, 3, 2) edge vectors, opposite vertex k
        area2 = d[:, 2, 0] * (-d[:, 1, 1]) - d[:, 2, 1] * (-d[:, 1, 0])   # (x1 - x0) x (x2 - x0)
        if np.any(area2 <= 0) or not np.all(np.isfinite(area2)):
            raise ValueError("mesh has degenerate triangles")
        self.area = 0.5 * area2
        # grad lambda_k = perp(edge vector opposite k) / (2 A), perp(a) = (-a_y, a_x) rotated outward
        self.grad = np.stack([-d[..., 1], d[..., 0]], axis=-1) / area2[:, None, None]
        pairs = np.sort(np.stack([t[:, j], t[:, l]], axis=-1).reshape(-1, 2), axis=1)
        self.edges, inverse = np.unique(pairs, axis=0, return_inverse=True)
        self.tri_edges = inverse.reshape(-1, 3)
        self.d = d
        self.nodes, self.tri, self.x = p, t, x
        n, e = len(p), len(self.edges)
        self.n_p2 = n + e
        self.ndof = n + 2 * self.n_p2
        p2 = np.concatenate([t, n + self.tri_edges], axis=1)      # (T, 6) P2 node ids
        self.p2 = p2
        self.dofs = np.concatenate([t, n + p2, n + self.n_p2 + p2], axis=1)   # (T, 15)

    def p2_gradients(self, lam):
        """(T, Q, 6, 2) gradients of the six P2 basis functions at barycentric points lam (Q, 3)."""
        g = self.grad
        out = np.empty((len(g), len(lam), 6, 2))
        for i in range(3):
            out[:, :, i] = (4 * lam[:, i] - 1)[None, :, None] * g[:, None, i]
        for k, (a, b) in enumerate(((1, 2), (2, 0), (0, 1))):
            out[:, :, 3 + k] = 4 * (lam[:, a][None, :, None] * g[:, None, b] + lam[:, b][None, :, None] * g[:, None, a])
        return out

    def whitney(self, lam):
        """(T, Q, 3, 2) Whitney basis N_k = lambda_j grad lambda_l - lambda_l grad lambda_j at lam."""
        g = self.grad
        out = np.empty((len(g), len(lam), 3, 2))
        for k, (a, b) in enumerate(((1, 2), (2, 0), (0, 1))):
            out[:, :, k] = lam[:, a][None, :, None] * g[:, None, b] - lam[:, b][None, :, None] * g[:, None, a]
        return out

    def p2_points(self):
        """(N + E, 2) coordinates of the P2 nodes."""
        return np.concatenate([self.nodes, 0.5 * (self.nodes[self.edges[:, 0]] + self.nodes[self.edges[:, 1]])])


def _shear_operator(geo):
    """(T, 3, 15) map from the element unknowns to the edge moments m_k = int beta.tau - (w_l - w_j)."""
    b = np.zeros((len(geo.tri), 3, 15))
    for k, (j, l) in enumerate(((1, 2), (2, 0), (0, 1))):
        b[:, k, j] += 1.0
        b[:, k, l] -= 1.0
        for comp in range(2):
            off = 3 + 6 * comp
            dk = geo.d[:, k, comp] / 6.0
            b[:, k, off + j] += dk
            b[:, k, off + l] += dk
            b[:, k, off + 3 + k] += 4.0 * dk
    return b


def _bending_operator(grads):
    """(T, Q, 3, 12) map from (beta_x[6], beta_y[6]) to [k_xx, k_yy, 2 k_xy]."""
    shape = grads.shape[:2]
    b = np.zeros((*shape, 3, 12))
    b[..., 0, :6] = grads[..., 0]
    b[..., 1, 6:] = grads[..., 1]
    b[..., 2, :6] = grads[..., 1]
    b[..., 2, 6:] = grads[..., 0]
    return b


def _constitutive(nu):
    """(T, 3, 3) dimensionless bending matrix for [k_xx, k_yy, 2 k_xy] (times D)."""
    c = np.zeros((len(nu), 3, 3))
    c[:, 0, 0] = c[:, 1, 1] = 1.0
    c[:, 0, 1] = c[:, 1, 0] = nu
    c[:, 2, 2] = (1.0 - nu) / 2.0
    return c


def _tag_edges(mesh, tag, what):
    if tag not in mesh.boundary_edges:
        raise ValueError(f"{what}: unknown boundary_edges tag {tag!r}")
    return np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)


def _constraints(mesh, geo, supports, prescribed):
    """Fixed dofs with values, and rotated (tangent-only) rotation constraints."""
    n = len(geo.nodes)
    edge_index = {(int(a), int(b)): i for i, (a, b) in enumerate(geo.edges)}

    def mid(a, b):
        key = (min(a, b), max(a, b))
        if key not in edge_index:
            raise ValueError(f"boundary edge {key} is not an edge of the mesh")
        return n + edge_index[key]

    curves = {str(k): np.asarray(c, dtype=float) for k, (c, _) in (getattr(mesh, "boundary_curves", None) or {}).items()}
    p2 = geo.p2_points()
    fixed = {}                   # dof -> value
    w_kind, b_kind = {}, {}      # vertex -> strength, p2 node -> strength (0 prescribed, 1 clamped, 2 hard, 3 soft)
    tangents = {}                # p2 node -> list of unit edge tangents of hard simply supported edges
    for tag, kind in (supports or {}).items():
        if kind not in SUPPORTS:
            raise ValueError(f"supports[{tag!r}] must be one of {SUPPORTS}")
        strength = 1 + SUPPORTS.index(kind)
        for a, b in _tag_edges(mesh, tag, "supports"):
            a, b = int(a), int(b)
            m = mid(a, b)
            for v in (a, b):
                w_kind[v] = min(w_kind.get(v, 9), strength)
            if kind != "simply_supported_soft":
                tau = geo.nodes[b] - geo.nodes[a]
                tau = tau / np.hypot(*tau)
                for node in (a, b, m):
                    b_kind[node] = min(b_kind.get(node, 9), strength)
                    if kind == "simply_supported":
                        if tag in curves:
                            # the edge lies on a recorded circle: the true tangent at the node's angle
                            radial = p2[node] - curves[tag]
                            tangents.setdefault(node, []).append(np.array([-radial[1], radial[0]]) / np.hypot(*radial))
                        else:
                            tangents.setdefault(node, []).append(tau)
    values_w, values_b = {}, {}
    for tag, pair in (prescribed or {}).items():
        if not (isinstance(pair, tuple) and len(pair) == 2 and all(callable(f) for f in pair)):
            raise ValueError(f"prescribed[{tag!r}] must be (deflection callable, rotation callable)")
        e = _tag_edges(mesh, tag, "prescribed")
        verts = np.unique(e)
        mids = np.array([mid(int(a), int(b)) for a, b in e], dtype=int)
        nodes = np.concatenate([verts, mids])
        pts = geo.p2_points()[nodes]
        wv = np.asarray(pair[0](geo.nodes[verts]), dtype=float).reshape(len(verts))
        bv = np.asarray(pair[1](pts), dtype=float).reshape(len(nodes), 2)
        if not (np.all(np.isfinite(wv)) and np.all(np.isfinite(bv))):
            raise ValueError(f"prescribed[{tag!r}] returned non-finite values")
        for v, val in zip(verts, wv):
            w_kind[int(v)] = 0
            values_w[int(v)] = val
        for node, val in zip(nodes, bv):
            b_kind[int(node)] = 0
            values_b[int(node)] = val
    for v, s in w_kind.items():
        fixed[v] = values_w.get(v, 0.0) if s == 0 else 0.0
    rotated = {}                 # p2 node -> unit tangent whose component of beta is held at 0
    for node, s in b_kind.items():
        bx, by = n + node, n + geo.n_p2 + node
        if s == 0:
            fixed[bx], fixed[by] = values_b[node]
        elif s == 1:
            fixed[bx] = fixed[by] = 0.0
        else:
            ts = tangents[node]
            ref = ts[0]
            aligned = [t if t @ ref >= 0 else -t for t in ts]
            corner = any(abs(np.arctan2(ref[0] * t[1] - ref[1] * t[0], ref @ t)) > _CORNER for t in aligned)
            if corner:
                fixed[bx] = fixed[by] = 0.0
            else:
                tau = np.sum(aligned, axis=0)
                rotated[node] = tau / np.hypot(*tau)
    return fixed, rotated


def _check_rigid(geo, fixed, rotated):
    """ValueError when the supports leave a rigid motion (w = c, or w = x with beta = e_x, ...) free."""
    n = len(geo.nodes)
    adj = sp.coo_matrix((np.ones(geo.tri.size), (np.repeat(np.arange(len(geo.tri)), 3), geo.tri.ravel())),
                        shape=(len(geo.tri), n)).tocsr()
    count, label = connected_components(adj.T @ adj, directed=False)
    p2 = geo.p2_points()
    p2_label = np.concatenate([label, label[geo.edges[:, 0]]])
    for comp in range(count):
        rows = []
        for dof, _ in fixed.items():
            if dof < n:
                if label[dof] == comp:
                    rows.append([1.0, p2[dof, 0], p2[dof, 1]])
            else:
                node = (dof - n) % geo.n_p2
                if p2_label[node] == comp:
                    rows.append([0.0, 1.0, 0.0] if dof - n < geo.n_p2 else [0.0, 0.0, 1.0])
        for node, tau in rotated.items():
            if p2_label[node] == comp:
                rows.append([0.0, tau[0], tau[1]])
        if not rows or np.linalg.matrix_rank(np.asarray(rows)) < 3:
            first = int(np.flatnonzero(label == comp)[0])
            raise ValueError(f"supports leave a rigid motion of the plate free (the part containing node {first}): "
                             "hold the deflection at three non-collinear points or clamp or simply support edges")


def _assemble(geo, e, nu, t, k):
    d = e * t**3 / (12.0 * (1.0 - nu**2))
    s = k * e / (2.0 * (1.0 + nu)) * t
    lam, wq = _MID
    bb = _bending_operator(geo.p2_gradients(lam))                       # (T, Q, 3, 12)
    cb = d[:, None, None] * _constitutive(nu)
    kb = np.einsum("q,tqai,tab,tqbj->tij", wq, bb, cb, bb) * geo.area[:, None, None]
    nw = geo.whitney(lam)                                               # (T, Q, 3, 2)
    mw = np.einsum("q,tqac,tqbc->tab", wq, nw, nw) * geo.area[:, None, None]
    bs = _shear_operator(geo)
    ke = np.einsum("tai,tab,tbj->tij", bs, mw, bs) * s[:, None, None]
    ke[:, 3:, 3:] += kb
    rows = np.repeat(geo.dofs, 15, axis=1).ravel()
    cols = np.tile(geo.dofs, (1, 15)).ravel()
    return sp.csr_matrix((ke.ravel(), (rows, cols)), shape=(geo.ndof, geo.ndof)), d, s, bs, mw


def stiffness_matrix(mesh, *, youngs_modulus, poisson_ratio, thickness, shear_correction_factor=5.0 / 6.0):
    """The unconstrained global stiffness (sparse, J per unknown^2) and the P2 node count.

    Unknowns: w at the N vertices, then beta_x and beta_y at the N + E P2 nodes (vertices, then
    the midpoints of the result's ``edges``). Internal helper for checks; not in ``__all__``.
    """
    geo = _Geometry(mesh)
    e, nu, t, k = _materials(mesh, youngs_modulus, poisson_ratio, thickness, shear_correction_factor)
    return _assemble(geo, e, nu, t, k)[0], geo


def _materials(mesh, youngs_modulus, poisson_ratio, thickness, shear_correction_factor):
    e = _element_values(mesh, youngs_modulus, "youngs_modulus", lambda v: np.all(v > 0))
    nu = _element_values(mesh, poisson_ratio, "poisson_ratio", lambda v: np.all((v > -1) & (v < 0.5)))
    t = _element_values(mesh, thickness, "thickness", lambda v: np.all(v > 0))
    k = float(shear_correction_factor)
    if not np.isfinite(k) or k <= 0:
        raise ValueError("shear_correction_factor must be a finite number above zero")
    return e, nu, t, k


def _pressure_load(geo, mesh, gauge_pressure):
    f = np.zeros(len(geo.nodes))
    if gauge_pressure is None:
        return f
    if callable(gauge_pressure):
        lam, wq = _SEVEN
        pts = np.einsum("qa,tac->tqc", lam, geo.x).reshape(-1, 2)
        p = np.asarray(gauge_pressure(pts), dtype=float)
        if p.shape != (len(pts),) or not np.all(np.isfinite(p)):
            raise ValueError("gauge_pressure callable must return finite values of shape (Q,)")
        q = -p.reshape(len(geo.tri), len(wq))
        fe = np.einsum("q,tq,qa->ta", wq, q, lam) * geo.area[:, None]
    else:
        q = -_element_values(mesh, gauge_pressure, "gauge_pressure", lambda v: True)
        fe = np.repeat((q * geo.area / 3.0)[:, None], 3, axis=1)
    np.add.at(f, geo.tri, fe)
    return f


def _solve_refined(matrix, rhs, steps=3):
    """Sparse LU solve with up to ``steps`` rounds of iterative refinement (stops when the residual stops falling).

    The transverse shear strain is a near-cancellation of beta and grad w for thin plates, so its
    rounding error grows like (span/thickness)^2; refinement lowers the solve's share of it.
    """
    lu = spla.splu(matrix)
    x = lu.solve(rhs)
    r = rhs - matrix @ x
    norm = np.linalg.norm(r)
    for _ in range(steps):
        x_new = x + lu.solve(r)
        r_new = rhs - matrix @ x_new
        norm_new = np.linalg.norm(r_new)
        if not norm_new < norm:
            break
        x, r, norm = x_new, r_new, norm_new
    return x


def solve_mindlin_plate(mesh, *, youngs_modulus, poisson_ratio, thickness, shear_correction_factor=5.0 / 6.0,
                        gauge_pressure=None, force=None, supports=None, prescribed=None) -> MindlinPlateResult:
    """Solve the static Reissner-Mindlin plate on ``mesh`` (galerkin.Mesh, coordinates in m).

    See the module docstring for the quantities; docs/packages/galerkin/mindlin_plate.md for the
    element, the support kinds and the validation. A str for a quantity raises TypeError; a JAX or
    PyTorch value raises TypeError.
    """
    for name, value in zip(_QUANTITIES, (youngs_modulus, poisson_ratio, thickness, shear_correction_factor,
                                         gauge_pressure, force, prescribed)):
        refuse_text(name, value)
        inner = list(value.values()) if isinstance(value, Mapping) else [value]
        if any(contains_live(v) for v in inner):
            raise TypeError(f"{name}: solve_mindlin_plate takes NumPy or Python numbers (no JAX or PyTorch values)")
    geo = _Geometry(mesh)
    e, nu, t, k = _materials(mesh, youngs_modulus, poisson_ratio, thickness, shear_correction_factor)
    stiffness, d, s, bs, mw = _assemble(geo, e, nu, t, k)
    n = len(geo.nodes)
    load = np.zeros(geo.ndof)
    load[:n] = _pressure_load(geo, mesh, gauge_pressure)
    for v, value in (force or {}).items():
        if not (isinstance(v, (int, np.integer)) and not isinstance(v, bool) and 0 <= v < n):
            raise ValueError(f"force: {v!r} is not a vertex index of the mesh")
        value = float(value)
        if not np.isfinite(value):
            raise ValueError("force values must be finite")
        load[int(v)] += value
    fixed, rotated = _constraints(mesh, geo, supports, prescribed)
    _check_rigid(geo, fixed, rotated)

    # rotated constraints: beta = n a_n + tau a_tau at those nodes, a_tau held at 0 (stored in the beta_y slot)
    tr = sp.lil_matrix((geo.ndof, geo.ndof))
    tr.setdiag(1.0)
    for node, tau in rotated.items():
        bx, by = n + node, n + geo.n_p2 + node
        normal = np.array([-tau[1], tau[0]])
        tr[bx, bx], tr[bx, by] = normal[0], tau[0]
        tr[by, bx], tr[by, by] = normal[1], tau[1]
        fixed[by] = 0.0
    tr = tr.tocsr()
    kr = (tr.T @ stiffness @ tr).tocsr()
    fr = tr.T @ load
    held = np.fromiter(fixed.keys(), dtype=int, count=len(fixed))
    vals = np.fromiter(fixed.values(), dtype=float, count=len(fixed))
    free = np.setdiff1d(np.arange(geo.ndof), held)
    a = np.zeros(geo.ndof)
    a[held] = vals
    rhs = fr[free] - kr[free][:, held] @ vals
    a[free] = _solve_refined(kr[free][:, free].tocsc(), rhs)
    u = tr @ a
    if not np.all(np.isfinite(u)):
        raise ValueError("the plate solve produced non-finite values")
    residual = stiffness @ u - load
    reaction = np.zeros(n)
    held_w = held[held < n]
    reaction[held_w] = residual[held_w]

    w = u[:n]
    beta = np.stack([u[n:n + geo.n_p2], u[n + geo.n_p2:]], axis=1)
    ue = u[geo.dofs]                                                    # (T, 15)
    centroid = np.full((1, 3), 1.0 / 3.0)
    bb = _bending_operator(geo.p2_gradients(centroid))[:, 0]            # (T, 3, 12)
    kv = np.einsum("tai,ti->ta", bb, ue[:, 3:])                         # [k_xx, k_yy, 2 k_xy]
    curvature = kv * np.array([1.0, 1.0, 0.5])
    trace = curvature[:, 0] + curvature[:, 1]
    moment = -d[:, None] * np.stack([(1 - nu) * curvature[:, 0] + nu * trace,
                                     (1 - nu) * curvature[:, 1] + nu * trace,
                                     (1 - nu) * curvature[:, 2]], axis=1)
    m = np.einsum("tai,ti->ta", bs, ue)                                  # edge moments of beta - grad w
    gamma = -np.einsum("ta,tac->tc", m, geo.whitney(centroid)[:, 0])     # grad w - beta at the centroid
    energy = 0.5 * float(u @ (stiffness @ u))
    return MindlinPlateResult(w, beta, geo.edges.copy(), curvature, moment, s[:, None] * gamma, gamma,
                              load[:n].copy(), reaction, energy)
