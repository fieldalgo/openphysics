# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Frictionless small-strain contact of planar P1 elastic bodies in SI units.

Two or more linear isotropic elastic bodies (each a ``galerkin.mesh.Mesh``, nonmatching
meshes allowed) or an elastic body and a rigid polyline touch without friction. Each
contact pair names a slave boundary (a ``boundary_edges`` tag of one body) and a master
(a tag of another body, or a ``RigidSurface2D``). The pairs are found once, in the
reference configuration (small sliding), and the non-penetration condition is the
linearised one along the slave edge normal.

Discretisation: mortar segment-to-segment with standard P1 multipliers on the slave
boundary nodes. Each straight slave edge is cut where the master edges, projected along
its outward normal, begin and end; on each piece the master position is affine in the
slave coordinate, so the weighted gaps and the coupling matrix are integrated exactly
(three Gauss points). Where projections of several master edges overlap, the one with
the smallest gap magnitude is used. The contact pressure ``p_h = sum lambda_j phi_j`` is
compressive positive.

Solution: the primal-dual active-set method (a semismooth Newton method for the
complementarity function ``lambda - max(0, lambda - c g)``). The stiffness of the free
degrees of freedom is factored once; each iteration solves a dense Schur system on the
active multipliers. It stops when the active set repeats, and raises
``ContactConvergenceError`` after 50 iterations or when it revisits an earlier set.

First-stage limits: every body must be held against rigid motion by its own
``prescribed_displacement`` (a body held only through contact is refused with a
ValueError naming it); no friction, large deformation or large sliding, self contact,
dynamics, 3D, P2 or JAX/PyTorch values. See docs/packages/galerkin/contact2d.md.
"""
from __future__ import annotations

from dataclasses import KW_ONLY, dataclass
from types import MappingProxyType
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .core.boundary import traction_load as _traction_load
from .core.checks import contains_live, one_of, real_array
from .core.constraints import vector_dirichlet
from .core.triangles import triangle_geometry, vector_strain
from .mesh import Mesh
from ._mechanics_kernels import (PLANES, body_load as _body_load, constitutive as _constitutive,
                                 element_materials as _element_materials, stress_of as _stress_of,
                                 vector_stiffness as _vector_stiffness)
from ._public import ResultSurface, refuse_tagged_text, refuse_text

__all__ = ["ElasticBody2D", "RigidSurface2D", "ContactPair2D", "ContactSurface2DResult",
           "FrictionlessContact2DResult", "ContactConvergenceError", "solve_frictionless_contact_2d"]

#: active-set iterations before ContactConvergenceError
MAX_ITERATIONS = 50
_GAUSS = (np.array([(1 - np.sqrt(.6)) / 2, .5, (1 + np.sqrt(.6)) / 2]), np.array([5., 8., 5.]) / 18)


def _no_live(name, value):
    if contains_live(value) or (isinstance(value, dict) and any(contains_live(v) for v in value.values())):
        raise TypeError(f"{name}: contact2d takes NumPy numbers only (JAX/PyTorch values are not supported)")


@dataclass(frozen=True)
class ElasticBody2D:
    """One planar P1 elastic body: the data ``galerkin.elasticity.solve_elasticity`` takes.

    youngs_modulus (Pa) and poisson_ratio are scalars or {region name: value} mappings;
    prescribed_displacement maps (node, component) to metres and must hold the body
    against all rigid motions by itself; body_force_density (N/m^3) and traction
    ({boundary_edges tag: (2,) Pa or callable(points, outward_normals)}) as in
    solve_elasticity.
    """
    mesh: Mesh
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
        if not isinstance(self.mesh, Mesh):
            raise ValueError("mesh must be a galerkin.mesh.Mesh")


@dataclass(frozen=True)
class RigidSurface2D:
    """A rigid master: a polyline through ``nodes`` (M,2) in m, translated by prescribed_displacement (2,) m.

    The polyline need not be oriented; a straight line is two nodes. ``prescribed_displacement``
    None means no translation.
    """
    nodes: Any
    _: KW_ONLY
    prescribed_displacement: Any = None

    def __post_init__(self):
        refuse_text("prescribed_displacement", self.prescribed_displacement)
        _no_live("prescribed_displacement", self.prescribed_displacement)
        nodes = real_array(self.nodes, "nodes")
        if nodes.ndim != 2 or nodes.shape[1] != 2 or len(nodes) < 2:
            raise ValueError("RigidSurface2D nodes must be an (M, 2) array with M >= 2")
        if np.any(np.linalg.norm(np.diff(nodes, axis=0), axis=1) == 0):
            raise ValueError("RigidSurface2D nodes must not repeat consecutively")
        shift = (np.zeros(2) if self.prescribed_displacement is None
                 else real_array(self.prescribed_displacement, "prescribed_displacement"))
        if shift.shape != (2,):
            raise ValueError("RigidSurface2D prescribed_displacement must have shape (2,)")
        object.__setattr__(self, "nodes", nodes)
        object.__setattr__(self, "prescribed_displacement", shift)


@dataclass(frozen=True)
class ContactPair2D:
    """A contact pair: slave = (body index, boundary_edges tag); master = (body index, tag) or a RigidSurface2D."""
    slave: Any
    master: Any


@dataclass(frozen=True)
class ContactSurface2DResult(ResultSurface):
    """The multipliers of one contact pair, at its slave nodes.

    ``nodes`` are slave-body node indices (those whose support meets a master projection),
    ``coordinates`` their reference positions (m). ``contact_pressure`` (Pa, compressive
    positive) holds the nodal multipliers lambda_j of p_h = sum lambda_j phi_j;
    ``weighted_gap`` is int phi_j g ds (m^2) and ``gap`` = weighted_gap / int phi_j ds (m),
    both after deformation. ``contact_force_per_depth`` (2,) N/m is the force the slave body
    receives; ``contact_width`` (m) the paired slave length on edges where p_h > 0;
    ``active`` the slave node indices of the final active set.
    """
    UNITS = MappingProxyType({"coordinates": "m", "contact_pressure": "Pa", "weighted_gap": "m^2", "gap": "m",
                              "contact_force_per_depth": "N/m", "contact_width": "m"})
    BASIS = "planar"
    PER_DEPTH_KIND = "forces"

    nodes: np.ndarray
    coordinates: np.ndarray
    contact_pressure: np.ndarray
    weighted_gap: np.ndarray
    gap: np.ndarray
    active: np.ndarray
    contact_force_per_depth: np.ndarray
    contact_width: float


@dataclass(frozen=True)
class FrictionlessContact2DResult(ResultSurface):
    """Per body (tuples in body order): nodal displacement (m), element strain and stress (Pa),
    the applied body and traction load, the Dirichlet reaction (K u - load - contact force at
    the prescribed DOFs, zero elsewhere) and the nodal contact force, all (N, 2) in N/m per
    metre of depth. Their sum over a body's nodes is zero (equilibrium).

    ``contact`` holds one ContactSurface2DResult per pair; ``active_set_history`` one tuple
    per pair per iteration (the slave node indices of each active set, starting with the
    initial set); ``complementarity_residual`` is max_j |lambda_j g_j| (Pa m) over all pairs.
    """
    UNITS = MappingProxyType({"displacement": "m", "strain": "1", "stress": "Pa",
                              "applied_force_per_depth": "N/m", "reaction_force_per_depth": "N/m",
                              "contact_force_per_depth": "N/m",
                              "complementarity_residual": "Pa m"})
    BASIS = "planar"
    PER_DEPTH_KIND = "forces"

    displacement: tuple
    strain: tuple
    stress: tuple
    applied_force_per_depth: tuple
    reaction_force_per_depth: tuple
    contact_force_per_depth: tuple
    contact: tuple
    active_set_history: tuple
    iterations: int
    complementarity_residual: float
    plane: str


class ContactConvergenceError(RuntimeError):
    """The active set did not settle: ``active_set_history`` as in the result, plus the reason."""

    def __init__(self, message, active_set_history):
        super().__init__(message)
        self.active_set_history = active_set_history


# ----------------------------------------------------------------------------- geometry

def _boundary_edges(p, t, mesh, tag, what):
    """Edges (E,2) of ``tag`` and their outward unit normals (E,2); each must be exterior."""
    if not isinstance(tag, str) or tag not in (mesh.boundary_edges or {}):
        raise ValueError(f"{what}: boundary_edges tag {tag!r} not found")
    edges = np.asarray(mesh.boundary_edges[tag], dtype=int)
    if edges.ndim != 2 or edges.shape[1] != 2 or not len(edges):
        raise ValueError(f"{what}: tag {tag!r} must hold (E, 2) node pairs")
    all_edges = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    third = np.concatenate([t[:, 2], t[:, 0], t[:, 1]])
    key = all_edges[:, 0] * len(p) + all_edges[:, 1]
    order = np.argsort(key, kind="stable")
    key, third = key[order], third[order]
    wanted = np.sort(edges, axis=1)
    wanted = wanted[:, 0] * len(p) + wanted[:, 1]
    lo, hi = np.searchsorted(key, wanted, "left"), np.searchsorted(key, wanted, "right")
    if np.any(hi - lo != 1) or len(np.unique(wanted)) != len(wanted):
        raise ValueError(f"{what}: tag {tag!r} must list distinct exterior edges of the mesh")
    a, b, c = p[edges[:, 0]], p[edges[:, 1]], p[third[lo]]
    d = b - a
    n = np.column_stack([d[:, 1], -d[:, 0]]) / np.linalg.norm(d, axis=1)[:, None]
    n *= -np.sign(np.einsum("ij,ij->i", c - a, n))[:, None]
    return edges, n


def _mortar(xs, slave_edges, normals, master_points, master_normals):
    """Pieces of every slave edge paired with master segments.

    master_points: (S, 2, 2) segment ends; master_normals: (S, 2) outward normals or None (rigid).
    Returns (slave edge index, master segment index, s0, s1, sc, sd, gc, gd) per piece, where s is
    the coordinate along the slave edge from its first node, and the master segment's ends
    project to sc, sd with normal gaps gc, gd.
    """
    pieces = []
    for e, (i, j) in enumerate(slave_edges):
        a = xs[i]
        d = xs[j] - a
        length = np.linalg.norm(d)
        tangent, n = d / length, normals[e]
        rel = master_points - a
        s = rel @ tangent                       # (S, 2)
        g = rel @ n                             # (S, 2)
        lo, hi = s.min(axis=1), s.max(axis=1)
        ok = (np.minimum(hi, length) - np.maximum(lo, 0) > 1e-12 * length) & (hi - lo > 1e-12 * length)
        if master_normals is not None:
            ok &= master_normals @ n < 0
        cand = np.flatnonzero(ok)
        if not len(cand):
            continue
        cuts = np.unique(np.clip(np.concatenate([[0, length], s[cand].ravel()]), 0, length))
        for s0, s1 in zip(cuts[:-1], cuts[1:]):
            if s1 - s0 <= 1e-12 * length:
                continue
            mid = (s0 + s1) / 2
            here = cand[(lo[cand] <= mid) & (hi[cand] >= mid)]
            if not len(here):
                continue
            r = (mid - s[here, 0]) / (s[here, 1] - s[here, 0])
            gap = g[here, 0] + r * (g[here, 1] - g[here, 0])
            m = here[np.argmin(np.abs(gap))]
            pieces.append((e, m, s0, s1, s[m, 0], s[m, 1], g[m, 0], g[m, 1]))
    return pieces


# ----------------------------------------------------------------------------- the solve

def _body_system(index, body, plane):
    mesh = body.mesh
    p, t, area, boundary, count, labels = triangle_geometry(mesh, counterclockwise=False)
    b, dofs = vector_strain(p, t)
    e, nu = _element_materials(mesh, body.youngs_modulus, body.poisson_ratio)
    d = _constitutive(np, np.asarray(e, float), np.asarray(nu, float), plane)
    k = _vector_stiffness(np, b, dofs, d, area, 2 * len(p)).to_scipy_array().tocsr()
    load = _body_load(p, t, area, dofs, (0., 0.) if body.body_force_density is None else body.body_force_density)
    load = np.asarray(load, float) + np.asarray(_traction_load(mesh, p, t, body.traction), float)
    try:
        fixed, values = vector_dirichlet(body.prescribed_displacement, p, boundary, count, labels)
    except ValueError as exc:
        if "rigid modes" in str(exc):
            raise ValueError(f"body {index}: its prescribed_displacement does not hold it against rigid motion; "
                             "a body held only through contact is not supported in this first stage") from exc
        raise
    return dict(p=p, t=t, b=b, dofs=dofs, d=d, k=k, load=load, fixed=fixed, values=values,
                e_max=float(np.max(e)))


def _pair(index, pair, bodies, systems):
    if not isinstance(pair, ContactPair2D):
        raise ValueError(f"contact pair {index}: must be a ContactPair2D")
    try:
        si, stag = pair.slave
        si = int(si)
    except (TypeError, ValueError):
        raise ValueError(f"contact pair {index}: slave must be (body index, boundary_edges tag)") from None
    if not 0 <= si < len(bodies):
        raise ValueError(f"contact pair {index}: slave body index out of range")
    sys_s = systems[si]
    edges, normals = _boundary_edges(sys_s["p"], sys_s["t"], bodies[si].mesh, stag, f"contact pair {index} slave")
    if isinstance(pair.master, RigidSurface2D):
        mi, nodes = None, pair.master.nodes
        mpoints = np.stack([nodes[:-1], nodes[1:]], axis=1)
        medges, mnormals = None, None
    else:
        try:
            mi, mtag = pair.master
            mi = int(mi)
        except (TypeError, ValueError):
            raise ValueError(f"contact pair {index}: master must be (body index, tag) or a RigidSurface2D") from None
        if not 0 <= mi < len(bodies):
            raise ValueError(f"contact pair {index}: master body index out of range")
        if mi == si:
            raise ValueError(f"contact pair {index}: self contact (slave and master in one body) is not supported")
        sys_m = systems[mi]
        medges, mnormals = _boundary_edges(sys_m["p"], sys_m["t"], bodies[mi].mesh, mtag,
                                           f"contact pair {index} master")
        mpoints = sys_m["p"][medges]
    pieces = _mortar(sys_s["p"], edges, normals, mpoints, mnormals)
    return dict(si=si, mi=mi, edges=edges, normals=normals, medges=medges, pieces=pieces,
                rigid=pair.master if mi is None else None)


def _assemble_pair(pr, offsets, size):
    """Weighted initial gap G0, int phi ds, and the coupling B (rows: slave nodes) of one pair."""
    xs_edges, normals = pr["edges"], pr["normals"]
    nodes = np.unique(xs_edges)
    row = {int(v): r for r, v in enumerate(nodes)}
    g0, weight = np.zeros(len(nodes)), np.zeros(len(nodes))
    rows, cols, vals = [], [], []
    so = offsets[pr["si"]]
    mo = None if pr["mi"] is None else offsets[pr["mi"]]
    shift = None if pr["rigid"] is None else pr["rigid"].prescribed_displacement
    for e, m, s0, s1, sc, sd, gc, gd in pr["pieces"]:
        i, j = xs_edges[e]
        n = normals[e]
        q = s0 + (s1 - s0) * _GAUSS[0]                             # Gauss points along the slave edge
        w = (s1 - s0) * _GAUSS[1]
        length = pr["_length"][e]
        ns = np.column_stack([1 - q / length, q / length])        # phi_i, phi_j at q
        r = (q - sc) / (sd - sc)
        nm = np.column_stack([1 - r, r])                           # master shape at the projected point
        gap = gc + r * (gd - gc)
        if shift is not None:
            gap = gap + shift @ n
        for a, node in enumerate((i, j)):
            k = row[int(node)]
            phi = ns[:, a] * w
            weight[k] += phi.sum()
            g0[k] += phi @ gap
            for b2, snode in enumerate((i, j)):
                c = (phi * ns[:, b2]).sum()
                rows += [k, k]
                cols += [so + 2 * snode, so + 2 * snode + 1]
                vals += [-c * n[0], -c * n[1]]
            if mo is not None:
                mnodes = pr["medges"][m]
                for b2, mnode in enumerate(mnodes):
                    c = (phi * nm[:, b2]).sum()
                    rows += [k, k]
                    cols += [mo + 2 * mnode, mo + 2 * mnode + 1]
                    vals += [c * n[0], c * n[1]]
    B = sp.csr_array((vals, (rows, cols)), shape=(len(nodes), size))
    keep = weight > 1e-12 * max(weight.max(initial=0.), np.finfo(float).tiny)
    return nodes, keep, g0, weight, B


def solve_frictionless_contact_2d(bodies, contact_pairs, *, plane):
    """Solve frictionless small-strain contact of planar P1 elastic bodies (mortar, active set).

    bodies: a sequence of ElasticBody2D; contact_pairs: a sequence of ContactPair2D whose
    indices refer to ``bodies``. plane is 'stress' or 'strain'. Returns a
    FrictionlessContact2DResult. Raises ContactConvergenceError when the active set does not
    settle within 50 iterations or revisits an earlier set, and ValueError for a body not held
    against rigid motion by its own prescribed_displacement.
    """
    one_of(plane, PLANES, "plane")
    bodies, contact_pairs = tuple(bodies), tuple(contact_pairs)
    if not bodies or not all(isinstance(b, ElasticBody2D) for b in bodies):
        raise ValueError("bodies must be a non-empty sequence of ElasticBody2D")
    if not contact_pairs:
        raise ValueError("contact_pairs must name at least one ContactPair2D")
    systems = [_body_system(i, b, plane) for i, b in enumerate(bodies)]
    sizes = [2 * len(s["p"]) for s in systems]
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
        xs = systems[pr["si"]]["p"]
        pr["_length"] = np.linalg.norm(xs[pr["edges"][:, 1]] - xs[pr["edges"][:, 0]], axis=1)
        nodes, keep, g0, weight, B = _assemble_pair(pr, offsets, size)
        pr.update(nodes=nodes, keep=keep, g0=g0, weight=weight, B=B)
        pairs.append(pr)
        blocks.append((B[keep], g0[keep]))
    Ball = sp.vstack([b for b, _ in blocks], format="csr") if blocks else sp.csr_array((0, size))
    G0 = np.concatenate([g for _, g in blocks])
    m = len(G0)
    shortest = min(float(pr["_length"].min()) for pr in pairs)
    c = max(s["e_max"] for s in systems) / shortest

    Kff = K[free][:, free].tocsc()
    try:
        lu = spla.splu(Kff)
    except RuntimeError as exc:
        raise ValueError("singular stiffness: a body is not held against rigid motion by its "
                         "prescribed_displacement (contact-only support is not supported)") from exc
    u = np.zeros(size)
    u[fixed] = values
    rhs = f[free] - K[free][:, fixed] @ values
    u0 = lu.solve(rhs)
    Bf, Bd = Ball[:, free].tocsc(), Ball[:, fixed]
    gap0 = G0 + Bd @ values + Bf @ u0                 # weighted gaps of the contact-free solution
    cache = {}

    def column(j):
        if j not in cache:
            cache[j] = lu.solve(Bf[[j], :].toarray().ravel())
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
            raise ContactConvergenceError("active set cycles (revisits an earlier set)",
                                          _history(pairs, history))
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
        paired = np.zeros(len(pr["edges"]))
        for e, _, s0, s1, *_ in pr["pieces"]:
            paired[e] += s1 - s0
        width = float(sum(paired[e] for e, (i, j) in enumerate(pr["edges"])
                          if max(by_node[int(i)], by_node[int(j)]) > 0))
        si, so = pr["si"], offsets[pr["si"]]
        force = contact_force[so:so + sizes[si]].reshape(-1, 2).sum(axis=0)
        surfaces.append(ContactSurface2DResult(nodes, systems[si]["p"][nodes], lam_p, gt_p,
                                               gt_p / pr["weight"][keep], nodes[act_p], force, width))
    disp, strain, stress, applied, react, cforce = [], [], [], [], [], []
    for s, o, n in zip(systems, offsets[:-1], sizes):
        ub = u[o:o + n]
        eps = np.einsum("tij,tj->ti", s["b"], ub[s["dofs"]])
        disp.append(ub.reshape(-1, 2))
        strain.append(eps)
        stress.append(_stress_of(np, s["d"], eps))
        applied.append(f[o:o + n].reshape(-1, 2))
        react.append(reaction[o:o + n].reshape(-1, 2))
        cforce.append(contact_force[o:o + n].reshape(-1, 2))
    comp = float(np.max(np.abs(lam * gt), initial=0.)) if m else 0.
    return FrictionlessContact2DResult(tuple(disp), tuple(strain), tuple(stress), tuple(applied), tuple(react), tuple(cforce),
                                       tuple(surfaces), _history(pairs, history), iteration, comp, plane)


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
