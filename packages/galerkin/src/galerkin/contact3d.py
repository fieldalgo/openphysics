# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Frictionless small-strain contact of P1 tetrahedral elastic bodies in SI units.

Two or more linear isotropic elastic bodies (each a ``galerkin.mesh3d.Mesh3D``, nonmatching
meshes allowed) or an elastic body and a rigid triangulated surface touch without friction.
Each contact pair names a slave surface (a ``tagged_faces`` tag of one body) and a master (a
tag of another body, or a ``RigidSurface3D``). The pairs are found once, in the reference
configuration (small sliding), and the non-penetration condition is the linearised one along
the slave face normal. This is the 3D counterpart of ``galerkin.contact2d``.

Discretisation: mortar segment-to-segment with standard P1 multipliers on the slave surface
nodes. Each flat slave triangle (constant outward normal n) is paired with the master
triangles facing it (master normal . n < 0; a rigid triangle's normal is its winding normal):
each is projected along n onto the slave triangle's plane and clipped against it (convex
polygons). On each clipped polygon the master position is affine in the slave plane
coordinates, so the weighted gaps and the coupling matrix are integrated exactly (fan
triangles, three-point degree-2 rule). Projections of several master triangles that overlap
on one slave triangle are refused (ValueError) when their areas add up to more than the
triangle; a partial overlap that does not is not detected. The contact pressure
``p_h = sum lambda_j phi_j`` is compressive positive.

Solution: the primal-dual active-set method (a semismooth Newton method for the
complementarity function ``lambda - max(0, lambda - c g)``), as in contact2d. With
``linear_solver="direct"`` the stiffness of the free degrees of freedom is factored once
(SuperLU); with ``"amg"`` each solve is conjugate gradients preconditioned by a PyAMG
smoothed-aggregation V-cycle (optional dependency ``galerkin[amg]``). Each iteration solves a
dense Schur system on the active multipliers, one stiffness solve per newly active multiplier.
It raises ``ContactConvergenceError`` after 50 iterations or when the active set revisits an
earlier set.

First-stage limits: every body must be held against rigid motion by its own
``prescribed_displacement`` (a body held only through contact is refused with a ValueError
naming it); no friction, large deformation or large sliding, self contact, dynamics, P2,
bonded or spring interfaces, or JAX/PyTorch values. See docs/packages/galerkin/contact3d.md.
"""
from __future__ import annotations

from dataclasses import KW_ONLY, dataclass
from types import MappingProxyType
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from . import _elasticity3d
from .contact2d import MAX_ITERATIONS, ContactConvergenceError
from .core.checks import contains_live, real_array
from .mesh3d import Mesh3D
from ._public import ResultSurface, refuse_tagged_text, refuse_text

__all__ = ["ElasticBody3D", "RigidSurface3D", "ContactPair3D", "ContactSurface3DResult",
           "FrictionlessContact3DResult", "ContactConvergenceError", "solve_frictionless_contact_3d"]

#: the linear solvers of solve_frictionless_contact_3d
LINEAR_SOLVERS = ("direct", "amg")
#: conjugate-gradient tolerance (relative residual) and cap of linear_solver="amg"
CG_TOLERANCE, CG_MAX_ITERATIONS = 1e-12, 1000
# degree-2 rule on a triangle: barycentric points and weights (fractions of the area)
_RULE = (np.array([[2 / 3, 1 / 6, 1 / 6], [1 / 6, 2 / 3, 1 / 6], [1 / 6, 1 / 6, 2 / 3]]), np.full(3, 1 / 3))


def _no_live(name, value):
    if contains_live(value) or (isinstance(value, dict) and any(contains_live(v) for v in value.values())):
        raise TypeError(f"{name}: contact3d takes NumPy numbers only (JAX/PyTorch values are not supported)")


@dataclass(frozen=True)
class ElasticBody3D:
    """One P1 tetrahedral elastic body: the data ``galerkin.elasticity3d.solve_elasticity_3d`` takes.

    youngs_modulus (Pa) and poisson_ratio are scalars or {region name: value} mappings;
    prescribed_displacement maps (node, component) to metres and must hold the body against
    all six rigid motions by itself; body_force_density (3,) N/m^3 and traction
    ({tagged_faces tag: (3,) Pa or callable(points, outward_normals)}) as in solve_elasticity_3d.
    """
    mesh: Mesh3D
    _: KW_ONLY
    youngs_modulus: Any
    poisson_ratio: Any
    prescribed_displacement: Any
    body_force_density: Any = None
    traction: Any = None

    def __post_init__(self):
        for name in ("youngs_modulus", "poisson_ratio", "prescribed_displacement", "body_force_density"):
            refuse_text(name, getattr(self, name))
            _no_live(name, getattr(self, name))
        refuse_tagged_text("traction", self.traction)
        if not isinstance(self.mesh, Mesh3D):
            raise ValueError("mesh must be a galerkin.mesh3d.Mesh3D (P1 tetrahedra)")


@dataclass(frozen=True)
class RigidSurface3D:
    """A rigid master: triangles (F, 3) over nodes (M, 3) in m, translated by prescribed_displacement (3,) m.

    Wind every triangle so that its normal points out of the rigid body, toward the elastic
    body it touches (only triangles facing the slave are paired). A plane is two triangles.
    ``prescribed_displacement`` None means no translation.
    """
    nodes: Any
    triangles: Any
    _: KW_ONLY
    prescribed_displacement: Any = None

    def __post_init__(self):
        refuse_text("prescribed_displacement", self.prescribed_displacement)
        _no_live("prescribed_displacement", self.prescribed_displacement)
        nodes = real_array(self.nodes, "nodes")
        if nodes.ndim != 2 or nodes.shape[1] != 3 or len(nodes) < 3:
            raise ValueError("RigidSurface3D nodes must be an (M, 3) array with M >= 3")
        tri = np.asarray(self.triangles)
        if tri.dtype.kind not in "iu" or tri.ndim != 2 or tri.shape[1] != 3 or not len(tri):
            raise ValueError("RigidSurface3D triangles must be a non-empty (F, 3) integer array")
        if tri.min() < 0 or tri.max() >= len(nodes):
            raise ValueError("RigidSurface3D triangles must index its nodes")
        p = nodes[tri]
        area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        if np.any(area <= 1e-14 * max(float(np.ptp(nodes, axis=0).max()), np.finfo(float).tiny) ** 2):
            raise ValueError("RigidSurface3D triangles must not be degenerate")
        shift = (np.zeros(3) if self.prescribed_displacement is None
                 else real_array(self.prescribed_displacement, "prescribed_displacement"))
        if shift.shape != (3,):
            raise ValueError("RigidSurface3D prescribed_displacement must have shape (3,)")
        object.__setattr__(self, "nodes", nodes)
        object.__setattr__(self, "triangles", tri.astype(int))
        object.__setattr__(self, "prescribed_displacement", shift)


@dataclass(frozen=True)
class ContactPair3D:
    """A contact pair: slave = (body index, tagged_faces tag); master = (body index, tag) or a RigidSurface3D."""
    slave: Any
    master: Any


@dataclass(frozen=True)
class ContactSurface3DResult(ResultSurface):
    """The multipliers of one contact pair, at its slave nodes.

    ``nodes`` are slave-body node indices (those whose support meets a master projection),
    ``coordinates`` their reference positions (m). ``contact_pressure`` (Pa, compressive
    positive) holds the nodal multipliers lambda_j of p_h = sum lambda_j phi_j;
    ``weighted_gap`` is int phi_j g dA (m^3) and ``gap`` = weighted_gap / int phi_j dA (m),
    both after deformation. ``contact_force`` (3,) N is the force the slave body receives;
    ``contact_area`` (m^2) the area of the paired slave surface where p_h > 0 (each paired
    piece cut exactly at the zero line of p_h); ``active`` the slave node indices of the final
    active set.
    """
    UNITS = MappingProxyType({"coordinates": "m", "contact_pressure": "Pa", "weighted_gap": "m^3", "gap": "m",
                              "contact_force": "N", "contact_area": "m^2"})
    BASIS = "3d"

    nodes: np.ndarray
    coordinates: np.ndarray
    contact_pressure: np.ndarray
    weighted_gap: np.ndarray
    gap: np.ndarray
    active: np.ndarray
    contact_force: np.ndarray
    contact_area: float


@dataclass(frozen=True)
class FrictionlessContact3DResult(ResultSurface):
    """Per body (tuples in body order): nodal displacement (N, 3) m, element strain and stress
    (T, 3, 3) (Pa), the applied body and traction load, the Dirichlet reaction (K u - load -
    contact force at the prescribed components, zero elsewhere) and the nodal contact force,
    all (N, 3) in N. Their sum over a body's nodes is zero (equilibrium).

    ``contact`` holds one ContactSurface3DResult per pair; ``active_set_history`` one tuple
    per pair per iteration (the slave node indices of each active set, starting with the
    initial set); ``complementarity_residual`` is max_j |lambda_j g_j| (N m) over all pairs.
    """
    UNITS = MappingProxyType({"displacement": "m", "strain": "1", "stress": "Pa",
                              "applied_force": "N", "reaction_force": "N", "contact_force": "N",
                              "complementarity_residual": "N m"})
    BASIS = "3d"

    displacement: tuple
    strain: tuple
    stress: tuple
    applied_force: tuple
    reaction_force: tuple
    contact_force: tuple
    contact: tuple
    active_set_history: tuple
    iterations: int
    complementarity_residual: float
    linear_solver: str


# ----------------------------------------------------------------------------- geometry

def _surface(mesh, tag, what):
    """Faces (F, 3) of ``tag`` and their outward unit normals (F, 3) (the winding of tagged_faces)."""
    if not isinstance(tag, str) or tag not in mesh.tagged_faces:
        raise ValueError(f"{what}: tagged_faces tag {tag!r} not found")
    faces = np.asarray(mesh.tagged_faces[tag], dtype=int)
    if faces.ndim != 2 or faces.shape[1] != 3 or not len(faces):
        raise ValueError(f"{what}: tag {tag!r} must hold (F, 3) node triples")
    return faces, _normals(mesh.nodes, faces)


def _normals(nodes, faces):
    p = nodes[faces]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    return n / np.linalg.norm(n, axis=1)[:, None]


def _clip(poly, tri):
    """Sutherland-Hodgman: the convex polygon (k, 2) clipped by the counterclockwise triangle (3, 2)."""
    for e in range(3):
        a, b = tri[e], tri[(e + 1) % 3]
        edge = b - a
        side = edge[0] * (poly[:, 1] - a[1]) - edge[1] * (poly[:, 0] - a[0])     # >= 0 inside
        if np.all(side >= 0):
            continue
        if np.all(side <= 0):
            return poly[:0]
        out = []
        k = len(poly)
        for i in range(k):
            j = (i + 1) % k
            si, sj = side[i], side[j]
            if si >= 0:
                out.append(poly[i])
            if (si >= 0) != (sj >= 0) and si != sj:
                out.append(poly[i] + (si / (si - sj)) * (poly[j] - poly[i]))
        poly = np.array(out) if out else poly[:0]
        if len(poly) < 3:
            return poly[:0]
    return poly


def _area2(t):
    """Signed doubled areas of triangles (..., 3, 2)."""
    return ((t[..., 1, 0] - t[..., 0, 0]) * (t[..., 2, 1] - t[..., 0, 1])
            - (t[..., 2, 0] - t[..., 0, 0]) * (t[..., 1, 1] - t[..., 0, 1]))


def _barycentric(tri, pts):
    """Barycentric coordinates (Q, 3) of points (Q, 2) in the triangle (3, 2)."""
    T = np.column_stack([tri[1] - tri[0], tri[2] - tri[0]])
    st = np.linalg.solve(T, (pts - tri[0]).T).T
    return np.column_stack([1 - st[:, 0] - st[:, 1], st[:, 0], st[:, 1]])


def _mortar(xs, faces, normals, master_nodes, master_faces, master_normals):
    """Integrals of every slave face paired with master faces.

    Returns per slave face (index, D (3, 3) = int phi_i phi_j, M (3, 3, mf) = int phi_i psi_m per
    master face, master face indices, G0 (3,) = int phi_i g0, W (3,) = int phi_i, fan triangles in
    the slave face's barycentric coordinates (K, 3, 3) with areas (K,)).
    """
    out = []
    mp = master_nodes[master_faces]                                    # (F, 3, 3)
    for f, tri in enumerate(faces):
        x = xs[tri]
        n = normals[f]
        e1 = x[1] - x[0]
        e1 = e1 / np.linalg.norm(e1)
        e2 = np.cross(n, e1)
        basis = np.column_stack([e1, e2])
        s2 = (x - x[0]) @ basis                                        # (3, 2), counterclockwise
        area = 0.5 * _area2(s2)
        size = float(np.max(np.linalg.norm(s2 - s2.mean(axis=0), axis=1)))
        rel = mp - x[0]
        q = rel @ basis                                                # (F, 3, 2) projections
        g = rel @ n                                                    # (F, 3) normal offsets
        ok = master_normals @ n < 0
        lo, hi = q.min(axis=1), q.max(axis=1)
        ok &= np.all(hi > s2.min(axis=0) + 1e-12 * size, axis=1) & np.all(lo < s2.max(axis=0) - 1e-12 * size, axis=1)
        a2 = _area2(q)
        ok &= np.abs(a2) > 1e-12 * size * size
        cand = np.flatnonzero(ok)
        D = np.zeros((3, 3))
        G0 = np.zeros(3)
        W = np.zeros(3)
        Ms, used, fans, fan_area = [], [], [], []
        covered = 0.0
        for m in cand:
            mq = q[m] if a2[m] > 0 else q[m][[0, 2, 1]]
            mg = g[m] if a2[m] > 0 else g[m][[0, 2, 1]]
            order = (0, 1, 2) if a2[m] > 0 else (0, 2, 1)
            poly = _clip(mq, s2)
            if len(poly) < 3:
                continue
            tris = np.stack([np.broadcast_to(poly[0], (len(poly) - 2, 2)), poly[1:-1], poly[2:]], axis=1)
            ar = 0.5 * _area2(tris)
            keep = ar > 1e-14 * area
            if not np.any(keep):
                continue
            tris, ar = tris[keep], ar[keep]
            covered += float(ar.sum())
            pts = np.einsum("qk,tkd->tqd", _RULE[0], tris).reshape(-1, 2)
            w = (ar[:, None] * _RULE[1][None, :]).ravel()
            phi = _barycentric(s2, pts)
            psi = _barycentric(mq, pts)
            gap = psi @ mg
            D += np.einsum("q,qi,qj->ij", w, phi, phi)
            G0 += (w * gap) @ phi
            W += w @ phi
            M = np.zeros((3, 3))
            M[:, list(order)] = np.einsum("q,qi,qj->ij", w, phi, psi)  # columns in the master face's own order
            Ms.append(M)
            used.append(m)
            fans.append(np.stack([_barycentric(s2, t) for t in tris]))
            fan_area.append(ar)
        if not used:
            continue
        if covered > area * (1 + 1e-9):
            raise ValueError("master projections overlap on a slave face (their areas exceed it): a folded or "
                             "doubled master surface is not supported in this first stage")
        out.append((f, D, np.array(Ms), np.array(used), G0, W, np.concatenate(fans), np.concatenate(fan_area)))
    return out


def _positive_area(values, area):
    """Area of the part of a triangle where an affine function with corner values (3,) is positive."""
    v = np.sort(values)
    if v[0] > 0:
        return area
    if v[2] <= 0:
        return 0.0
    if v[1] <= 0:                                  # one positive corner v[2]
        return area * v[2] ** 2 / ((v[2] - v[0]) * (v[2] - v[1]))
    return area * (1 - v[0] ** 2 / ((v[0] - v[1]) * (v[0] - v[2])))      # one non-positive corner v[0]


# ----------------------------------------------------------------------------- the solve

def _body_system(index, body):
    mesh = body.mesh
    gradients, volumes = _elasticity3d.element_geometry(mesh)
    _, _, shear, lame = _elasticity3d.elastic_moduli(mesh, body.youngs_modulus, body.poisson_ratio)
    k = _elasticity3d.stiffness_matrix(mesh, gradients, volumes, shear, lame).tocsr()
    load = np.asarray(_elasticity3d.applied_load(mesh, volumes, body.body_force_density, body.traction), float)
    try:
        prescribed = _elasticity3d.constrained_dofs(mesh, body.prescribed_displacement)
    except ValueError as exc:
        if "rigid-body modes" in str(exc):
            raise ValueError(f"body {index}: its prescribed_displacement does not hold it against rigid motion; "
                             "a body held only through contact is not supported in this first stage") from exc
        raise
    fixed = np.fromiter(prescribed, dtype=int, count=len(prescribed))
    values = np.fromiter(prescribed.values(), dtype=float, count=len(prescribed))
    order = np.argsort(fixed)
    young = _elasticity3d.elastic_moduli(mesh, body.youngs_modulus, body.poisson_ratio)[0]
    return dict(p=np.asarray(mesh.nodes, float), gradients=gradients, shear=shear, lame=lame, k=k,
                load=load.ravel(), fixed=fixed[order], values=values[order], e_max=float(np.max(young)))


def _pair(index, pair, bodies, systems):
    if not isinstance(pair, ContactPair3D):
        raise ValueError(f"contact pair {index}: must be a ContactPair3D")
    try:
        si, stag = pair.slave
        si = int(si)
    except (TypeError, ValueError):
        raise ValueError(f"contact pair {index}: slave must be (body index, tagged_faces tag)") from None
    if not 0 <= si < len(bodies):
        raise ValueError(f"contact pair {index}: slave body index out of range")
    faces, normals = _surface(bodies[si].mesh, stag, f"contact pair {index} slave")
    if isinstance(pair.master, RigidSurface3D):
        mi, mnodes, mfaces = None, pair.master.nodes, pair.master.triangles
    else:
        try:
            mi, mtag = pair.master
            mi = int(mi)
        except (TypeError, ValueError):
            raise ValueError(f"contact pair {index}: master must be (body index, tag) or a RigidSurface3D") from None
        if not 0 <= mi < len(bodies):
            raise ValueError(f"contact pair {index}: master body index out of range")
        if mi == si:
            raise ValueError(f"contact pair {index}: self contact (slave and master in one body) is not supported")
        mfaces, _ = _surface(bodies[mi].mesh, mtag, f"contact pair {index} master")
        mnodes = systems[mi]["p"]
    pieces = _mortar(systems[si]["p"], faces, normals, mnodes, mfaces, _normals(mnodes, mfaces))
    edges = systems[si]["p"][faces][:, [1, 2, 0]] - systems[si]["p"][faces]
    return dict(si=si, mi=mi, faces=faces, normals=normals, mfaces=mfaces, pieces=pieces,
                shortest=float(np.linalg.norm(edges, axis=2).min()),
                rigid=pair.master if mi is None else None)


def _assemble_pair(pr, offsets, size):
    """Weighted initial gap G0, int phi dA, and the coupling B (rows: slave nodes) of one pair."""
    nodes = np.unique(pr["faces"][[pc[0] for pc in pr["pieces"]]]) if pr["pieces"] else np.zeros(0, int)
    row = {int(v): r for r, v in enumerate(nodes)}
    g0, weight = np.zeros(len(nodes)), np.zeros(len(nodes))
    rows, cols, vals = [], [], []
    so = offsets[pr["si"]]
    mo = None if pr["mi"] is None else offsets[pr["mi"]]
    shift = None if pr["rigid"] is None else pr["rigid"].prescribed_displacement
    for f, D, Ms, used, G0, W, _, _ in pr["pieces"]:
        tri = pr["faces"][f]
        n = pr["normals"][f]
        r = np.array([row[int(v)] for v in tri])
        weight[r] += W
        g0[r] += G0 + (0.0 if shift is None else W * (shift @ n))
        for c in range(3):
            # slave: -int phi_i phi_j n
            rows.append(np.repeat(r, 3))
            cols.append(np.tile(so + 3 * tri + c, 3))
            vals.append(-(D * n[c]).ravel())
        if mo is not None:
            mnodes = pr["mfaces"][used]                                  # (K, 3)
            for c in range(3):
                rows.append(np.repeat(r, 3 * len(used)))
                cols.append(np.tile((mo + 3 * mnodes + c).ravel(), 3))
                vals.append((Ms.transpose(1, 0, 2) * n[c]).reshape(3, -1).ravel())
    if rows:
        B = sp.csr_array((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(nodes), size))
    else:
        B = sp.csr_array((0, size))
    keep = weight > 1e-12 * max(weight.max(initial=0.), np.finfo(float).tiny)
    return nodes, keep, g0, weight, B


class _Solver:
    """K_ff^{-1} by SuperLU (direct) or AMG-preconditioned conjugate gradients (amg)."""

    def __init__(self, K, free, fixed, coordinates, linear_solver):
        self.Kff = K[free][:, free].tocsc()
        self.mode = linear_solver
        if linear_solver == "direct":
            try:
                self.lu = spla.splu(self.Kff, permc_spec="MMD_AT_PLUS_A")
            except RuntimeError as exc:
                raise ValueError("singular stiffness: a body is not held against rigid motion by its "
                                 "prescribed_displacement (contact-only support is not supported)") from exc
        else:
            from . import _amg
            held = np.zeros(K.shape[0], dtype=bool)
            held[fixed] = True
            apply, _ = _amg.elastic_preconditioner(K, held, coordinates)
            self.Kff = self.Kff.tocsr()
            self.M = spla.LinearOperator(self.Kff.shape, matvec=apply, dtype=float)

    def solve(self, rhs):
        if self.mode == "direct":
            return self.lu.solve(rhs)
        if not np.any(rhs):
            return np.zeros_like(rhs)
        x, info = spla.cg(self.Kff, rhs, rtol=CG_TOLERANCE, atol=0.0, maxiter=CG_MAX_ITERATIONS, M=self.M)
        if info != 0:
            raise ValueError(f'linear_solver="amg": conjugate gradients did not reach the relative residual '
                             f"{CG_TOLERANCE:g} within {CG_MAX_ITERATIONS} iterations")
        return x


def solve_frictionless_contact_3d(bodies, contact_pairs, *, linear_solver="direct"):
    """Solve frictionless small-strain contact of P1 tetrahedral elastic bodies (mortar, active set).

    bodies: a sequence of ElasticBody3D; contact_pairs: a sequence of ContactPair3D whose
    indices refer to ``bodies``. linear_solver: "direct" (SuperLU, the default) or "amg"
    (conjugate gradients with a PyAMG V-cycle; pip install "galerkin[amg]"). Returns a
    FrictionlessContact3DResult. Raises ContactConvergenceError when the active set does not
    settle within 50 iterations or revisits an earlier set, and ValueError for a body not held
    against rigid motion by its own prescribed_displacement or for master projections that
    overlap on a slave face.
    """
    if not (isinstance(linear_solver, str) and linear_solver in LINEAR_SOLVERS):
        raise ValueError('linear_solver must be "direct" or "amg"')
    if linear_solver == "amg":
        from . import _amg
        _amg.require('linear_solver="amg"')
    bodies, contact_pairs = tuple(bodies), tuple(contact_pairs)
    if not bodies or not all(isinstance(b, ElasticBody3D) for b in bodies):
        raise ValueError("bodies must be a non-empty sequence of ElasticBody3D")
    if not contact_pairs:
        raise ValueError("contact_pairs must name at least one ContactPair3D")
    systems = [_body_system(i, b) for i, b in enumerate(bodies)]
    sizes = [3 * len(s["p"]) for s in systems]
    offsets = np.concatenate([[0], np.cumsum(sizes)]).astype(int)
    size = int(offsets[-1])
    K = sp.block_diag([s["k"] for s in systems], format="csr")
    f = np.concatenate([s["load"] for s in systems])
    fixed = np.concatenate([s["fixed"] + o for s, o in zip(systems, offsets[:-1])]).astype(int)
    values = np.concatenate([s["values"] for s in systems])
    free = np.setdiff1d(np.arange(size), fixed)

    pairs, blocks = [], []
    for index, pair in enumerate(contact_pairs):
        pr = _pair(index, pair, bodies, systems)
        nodes, keep, g0, weight, B = _assemble_pair(pr, offsets, size)
        pr.update(nodes=nodes, keep=keep, g0=g0, weight=weight, B=B)
        pairs.append(pr)
        blocks.append((B[keep], g0[keep]))
    Ball = sp.vstack([b for b, _ in blocks], format="csr")
    G0 = np.concatenate([g for _, g in blocks])
    m = len(G0)
    c = max(s["e_max"] for s in systems) / min(pr["shortest"] for pr in pairs)

    solver = _Solver(K, free, fixed, np.concatenate([s["p"] for s in systems]), linear_solver)
    u = np.zeros(size)
    u[fixed] = values
    rhs = f[free] - K[free][:, fixed] @ values
    u0 = solver.solve(rhs)
    Bf, Bd = Ball[:, free].tocsc(), Ball[:, fixed]
    gap0 = G0 + Bd @ values + Bf @ u0                 # weighted gaps of the contact-free solution
    cache = {}

    def column(j):
        if j not in cache:
            cache[j] = solver.solve(Bf[[j], :].toarray().ravel())
        return cache[j]

    active = _initial_active(G0)
    history = [active.copy()]
    lam = np.zeros(m)
    gt = gap0.copy()
    for iteration in range(1, MAX_ITERATIONS + 1):
        idx = np.flatnonzero(active)
        lam = np.zeros(m)
        if len(idx):
            Y = np.column_stack([column(int(j)) for j in idx])
            W = Bf @ Y                                    # (m, |A|): weighted-gap change per unit multiplier
            S = W[idx]
            S = (S + S.T) / 2
            try:
                lam_a = sla.solve(S, -gap0[idx], assume_a="sym")
            except (sla.LinAlgError, ValueError) as exc:
                raise ValueError("singular active-set system: redundant contact constraints") from exc
            lam[idx] = lam_a
            gt = gap0 + W @ lam_a
        else:
            gt = gap0.copy()
        new = lam - c * gt > 0
        history.append(new.copy())
        if np.array_equal(new, active):
            break
        if any(np.array_equal(new, old) for old in history[:-2]):
            raise ContactConvergenceError("active set cycles (revisits an earlier set)", _history(pairs, history))
        active = new
    else:
        raise ContactConvergenceError(f"active set did not settle within {MAX_ITERATIONS} iterations",
                                      _history(pairs, history))
    idx = np.flatnonzero(active)
    u[free] = u0 + (np.column_stack([column(int(j)) for j in idx]) @ lam[idx] if len(idx) else 0)
    contact_force = Ball.T @ lam
    residual = K @ u - f - contact_force
    scale = max(np.linalg.norm(abs(K) @ abs(u) + abs(f) + abs(contact_force), np.inf), np.finfo(float).tiny)
    if not np.all(np.isfinite(u)) or np.linalg.norm(residual[free], np.inf) > 1e-9 * scale:
        raise ValueError("contact solve failed its free-DOF residual tolerance")
    reaction = np.zeros(size)
    reaction[fixed] = residual[fixed]

    surfaces, start = [], 0
    for pr in pairs:
        keep = pr["keep"]
        count = int(keep.sum())
        lam_p, gt_p = lam[start:start + count], gt[start:start + count]
        act_p = active[start:start + count]
        start += count
        nodes = pr["nodes"][keep]
        pressure = np.zeros(len(pr["nodes"]))
        pressure[keep] = lam_p
        by_node = dict(zip(pr["nodes"].tolist(), pressure))
        area = 0.0
        for fidx, *_, fans, fan_area in pr["pieces"]:
            corner = np.array([by_node[int(v)] for v in pr["faces"][fidx]])
            if corner.max() <= 0:
                continue
            for bary, ar in zip(fans, fan_area):
                area += _positive_area(bary @ corner, ar)
        si, so = pr["si"], offsets[pr["si"]]
        force = contact_force[so:so + sizes[si]].reshape(-1, 3).sum(axis=0)
        surfaces.append(ContactSurface3DResult(nodes, systems[si]["p"][nodes], lam_p, gt_p,
                                               gt_p / pr["weight"][keep], nodes[act_p], force, float(area)))
    disp, strain, stress, applied, react, cforce = [], [], [], [], [], []
    for s, body, o, n in zip(systems, bodies, offsets[:-1], sizes):
        ub = u[o:o + n].reshape(-1, 3)
        eps, sig = _elasticity3d.strain_stress(body.mesh, ub, s["gradients"], s["shear"], s["lame"])
        disp.append(ub)
        strain.append(eps)
        stress.append(sig)
        applied.append(f[o:o + n].reshape(-1, 3))
        react.append(reaction[o:o + n].reshape(-1, 3))
        cforce.append(contact_force[o:o + n].reshape(-1, 3))
    comp = float(np.max(np.abs(lam * gt), initial=0.)) if m else 0.
    return FrictionlessContact3DResult(tuple(disp), tuple(strain), tuple(stress), tuple(applied), tuple(react),
                                       tuple(cforce), tuple(surfaces), _history(pairs, history), iteration, comp,
                                       linear_solver)


def _initial_active(weighted_gap):
    """The initial active set: the multipliers whose weighted gap at u = 0 is not positive."""
    return weighted_gap <= 0


def _history(pairs, history):
    """Per iteration, a tuple (one per pair) of the active slave node indices."""
    out, bounds, start = [], [], 0
    for pr in pairs:
        count = int(pr["keep"].sum())
        bounds.append((start, start + count, pr["nodes"][pr["keep"]]))
        start += count
    for active in history:
        out.append(tuple(tuple(int(v) for v in nodes[active[a:b]]) for a, b, nodes in bounds))
    return tuple(out)
