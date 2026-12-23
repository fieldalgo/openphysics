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

Coulomb friction (``solve_frictional_contact_2d``): tangential multipliers on the same slave
nodes, load steps with slip measured from the previous step, and the two-dimensional
Hueber-Stadler-Wohlmuth semismooth Newton method (active, stick and slip sets). The
frictionless solve is unchanged by it.

Large sliding (``solve_large_sliding_contact_2d``, frictionless): the pairing, normals, gaps
and mortar integrals are evaluated in the current configuration and updated by a fixed-point
iteration in every load step; the bulk stays small strain, exact for large rigid translations.
With Coulomb friction (``solve_large_sliding_frictional_contact_2d``) the slip increment is the
mortar-weighted relative motion of slave and master since the previous step, measured with the
coupling of the current geometry, so a rigid translation of all bodies causes no slip.

First-stage limits: every body must be held against rigid motion by its own
``prescribed_displacement`` (a body held only through contact is refused with a
ValueError naming it); no large deformation or large rotations, self contact, dynamics,
3D, P2 or JAX/PyTorch values. See
docs/packages/galerkin/contact2d.md.
"""
from __future__ import annotations

import warnings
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
from ._contact_patch import CoarseContactWarning, MissedContactError, MissedContactWarning, PatchCheck, facet_error, pair_force
from ._mechanics_kernels import (PLANES, body_load as _body_load, constitutive as _constitutive,
                                 element_materials as _element_materials, stress_of as _stress_of,
                                 vector_stiffness as _vector_stiffness)
from ._public import ResultSurface, refuse_tagged_text, refuse_text

__all__ = ["ElasticBody2D", "RigidSurface2D", "ContactPair2D", "ContactSurface2DResult",
           "FrictionlessContact2DResult", "ContactConvergenceError", "solve_frictionless_contact_2d",
           "ContactLoadStep2D", "FrictionalContactSurface2DResult", "FrictionalContactStep2DResult",
           "FrictionalContact2DResult", "solve_frictional_contact_2d", "LargeSlidingContactStep2DResult",
           "LargeSlidingContact2DResult", "solve_large_sliding_contact_2d",
           "LargeSlidingFrictionalContactStep2DResult", "LargeSlidingFrictionalContact2DResult",
           "solve_large_sliding_frictional_contact_2d", "MissedContactError", "MissedContactWarning",
           "CoarseContactWarning"]

#: active-set iterations before ContactConvergenceError
MAX_ITERATIONS = 50
#: the multiplier spaces of solve_frictional_contact_2d
MULTIPLIERS = ("standard", "dual")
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
    receives from this pair; ``contact_width`` (m) the paired slave length on edges where p_h > 0;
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


def _least_gap(pr, systems, offsets, u, free, rigid, current):
    """The least pointwise gap (m) of one pair in the solution ``u``, the approach that the displacements made there,
    its position and the facet error there; the largest overlap of the pair in the contact-free solution ``free`` and the
    facet error there. The gap is affine on every piece, so it is least at an end. current: the pieces are those of the
    current configuration and hold the gap already (large sliding)."""
    si, mi = pr["si"], pr["mi"]
    piece = np.asarray(pr["pieces"], dtype=float).repeat(2, axis=0)
    edge, segment = piece[:, 0].astype(int), piece[:, 1].astype(int)
    s = np.where(np.arange(len(piece)) % 2 == 0, piece[:, 2], piece[:, 3])                        # both ends of each piece
    t, r = s/pr["_length"][edge], (s - piece[:, 4])/(piece[:, 5] - piece[:, 4])
    nodes, xs = np.asarray(pr["edges"])[edge], systems[si]["p"]

    def at(field, ends, share):
        return field[ends[:, 0]]*(1 - share)[:, None] + field[ends[:, 1]]*share[:, None]

    def approach(v):
        slave = at(v[offsets[si]:offsets[si + 1]].reshape(-1, 2), nodes, t)
        master = (rigid.prescribed_displacement if rigid is not None else
                  at(v[offsets[mi]:offsets[mi + 1]].reshape(-1, 2), np.asarray(pr["medges"])[segment], r))
        return np.sum((slave - master)*np.asarray(pr["normals"])[edge], axis=1)
    closing = approach(u)
    gap = piece[:, 6] + r*(piece[:, 7] - piece[:, 6]) - (0.0 if current else closing)
    k = int(np.argmin(gap))
    points, surface = ((systems[mi]["p"], np.asarray(pr["medges"])) if rigid is None else
                       (rigid.nodes, np.c_[np.arange(len(rigid.nodes) - 1), np.arange(1, len(rigid.nodes))]))

    def facets(v):
        side = np.asarray(pr["normals"])[edge[v]]
        return facet_error(xs, np.asarray(pr["edges"]), edge[v], side) + facet_error(points, surface, segment[v], -side)
    apart = approach(free) - closing - gap
    j = int(np.argmax(apart))
    return float(gap[k]), float(closing[k]), at(xs, nodes, t)[k], facets(k), float(apart[j]), facets(j)


def _judge(check, step, d, pairs, u, free, active, multiplier, current=False):
    """Hands every pair of one step to the shared checks. pairs: those of the final geometry; free: the contact-free solution; active and multiplier: over
    their kept nodes."""
    start = 0
    for index, (pr, given) in enumerate(zip(pairs, d["pairs"])):
        keep = pr["keep"]
        part = slice(start, start + int(keep.sum()))
        start = part.stop
        check.add(index, step, nodes=pr["nodes"][keep], active=active[part], force=multiplier[part]*pr["weight"][keep],
                  edges=np.asarray(pr["edges"]), shortest=float(pr["_length"].min()),
                  least_gap=lambda pr=pr, given=given: _least_gap(
                      pr, d["systems"], d["offsets"], u, free, given["rigid"], current))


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


#: a reference gap deeper than BEHIND_FRACTION x the slave body's thickness along its inward normal means the master
#: lies behind the slave (a press fit, an overlap of the bodies in the reference configuration, stays far below it)
BEHIND_FRACTION = 0.5


def _thickness(system, point, inward):
    """Distance from a point on the slave boundary along the inward normal to the body's boundary on the other side."""
    p, t = system["p"], np.asarray(system["t"])
    if "_exterior" not in system:
        edges = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
        unique, count = np.unique(edges, axis=0, return_counts=True)
        system["_exterior"] = unique[count == 1]
    a, b = p[system["_exterior"][:, 0]], p[system["_exterior"][:, 1]]
    d = b - a
    den = inward[0] * d[:, 1] - inward[1] * d[:, 0]
    ok = np.abs(den) > 1e-14 * np.linalg.norm(d, axis=1)
    rel = a - point
    with np.errstate(divide="ignore", invalid="ignore"):
        s_ray = (rel[:, 0] * d[:, 1] - rel[:, 1] * d[:, 0]) / den       # distance along the ray
        s_seg = (rel[:, 0] * inward[1] - rel[:, 1] * inward[0]) / den   # parameter on the edge
    scale = float(np.ptp(p, axis=0).max())
    hit = ok & (s_ray > 1e-9 * scale) & (s_seg >= -1e-12) & (s_seg <= 1 + 1e-12)
    return float(s_ray[hit].min()) if hit.any() else np.inf


def _refuse_master_behind(index, pr, system, where=""):
    """Refuse a pair whose master lies behind the slave in the reference configuration (before a rigid surface's
    prescribed displacement): the projection along the slave's outward normal then pairs the far side, the gaps are
    deeper than the slave body itself and the solve returned a large tensile force without a word. The limit is half
    the slave body's thickness along the inward normal, not the edge length: press fits of any mesh stay below it."""
    xs = system["p"]
    for e, m, s0, s1, sc, sd, gc, gd in pr["pieces"]:
        g = [gc + (s - sc) / (sd - sc) * (gd - gc) for s in (s0, s1)]
        if min(g) >= 0:
            continue
        a, b = (int(v) for v in pr["edges"][e])
        thick = _thickness(system, 0.5 * (xs[a] + xs[b]), -np.asarray(pr["normals"][e], float))
        if min(g) < -BEHIND_FRACTION * thick:
            raise ValueError(f"{where}contact pair {index}: the master lies behind the slave (reference gap "
                             f"{min(g):.6g} m on the slave edge of nodes {a} and {b}, deeper than half the slave "
                             f"body's thickness {thick:.6g} m there); a master must face the slave's outward side")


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
        _refuse_master_behind(index, pr, systems[pr["si"]])
        nodes, keep, g0, weight, B = _assemble_pair(pr, offsets, size)
        pr.update(nodes=nodes, keep=keep, g0=g0, weight=weight, B=B)
        pairs.append(pr)
        blocks.append((B[keep], g0[keep]))
    Ball = sp.vstack([b for b, _ in blocks], format="csr") if blocks else sp.csr_array((0, size))
    G0 = np.concatenate([g for _, g in blocks])
    m = len(G0)
    c = _active_set_constant(systems, pairs)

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
    ever_singular = False
    for iteration in range(1, MAX_ITERATIONS + 1):
        idx = np.flatnonzero(active)
        lam = np.zeros(m)
        singular = False
        if len(idx):
            Y = np.column_stack([column(int(j)) for j in idx])
            W = Bf @ Y                                    # (m, |A|): weighted-gap change per unit multiplier
            S = W[idx]
            lam_a, singular = _solve_active_set(S, -gap0[idx], assume_a="sym")
            ever_singular = ever_singular or singular
            lam[idx] = lam_a
            gt = gap0 + W @ lam_a
        else:
            gt = gap0.copy()
        new = lam - c * gt > 0
        history.append(new.copy())
        if np.array_equal(new, active):
            break
        if any(np.array_equal(new, old) for old in history[:-2]):
            if ever_singular:                      # a singular system met on the way: redundant constraints
                raise ValueError(UNSETTLED_REDUNDANT)
            raise ContactConvergenceError("active set cycles (revisits an earlier set)",
                                          _history(pairs, history))
        active = new
    else:
        if ever_singular:                      # a singular system met on the way: redundant constraints
            raise ValueError(UNSETTLED_REDUNDANT)
        raise ContactConvergenceError(f"active set did not settle within {MAX_ITERATIONS} iterations",
                                      _history(pairs, history))
    if singular:
        raise ValueError(REDUNDANT)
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
        force = pair_force(so, sizes[si], 2, (pr["B"][keep], lam_p))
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
    check, without = PatchCheck(len(pairs)), u.copy()
    without[free] = u0
    _judge(check, 0, dict(systems=systems, offsets=offsets, pairs=pairs), pairs, u, without, active, lam)
    check.report(path=False)
    return FrictionlessContact2DResult(tuple(disp), tuple(strain), tuple(stress), tuple(applied), tuple(react), tuple(cforce),
                                       tuple(surfaces), _history(pairs, history), iteration, comp, plane)


REDUNDANT = ("singular active-set system: redundant contact constraints (for example two pairs of one surface against "
             "one body, or an active slave node held in its normal by prescribed displacements)")
#: the same refusal when the sets do not settle after a singular system (the user's remedy is the same)
UNSETTLED_REDUNDANT = REDUNDANT


def _solve_active_set(matrix, rhs, **options):
    """Multipliers of the active constraints and whether the system is singular.

    Redundant constraints (two pairs of one surface against one body) make the matrix singular. Rounding decides
    whether LAPACK then meets a zero pivot or only a reciprocal condition number below the working precision, so both
    count as singular, on every processor. A singular system on an intermediate set (the start set of a valid
    problem can be one) is solved in the least-squares sense and the iteration goes on; the callers refuse only a
    singular system on the converged sets (REDUNDANT). Non-finite values are refused as such."""
    if not (np.all(np.isfinite(matrix)) and np.all(np.isfinite(rhs))):
        raise ValueError("non-finite values in the active-set system (check the inputs for NaN or inf)")
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", sla.LinAlgWarning)
            return sla.solve(matrix, rhs, **options), False
    except (sla.LinAlgError, sla.LinAlgWarning):
        return np.linalg.lstsq(matrix, rhs, rcond=None)[0], True


def _active_set_constant(systems, pairs):
    """c (Pa/m^2) of the tests ``lambda - c weighted_gap > 0``: E_max / (shortest slave edge * longest contact boundary).

    The weighted gap is in m^2, so with this c the sets visited do not depend on the unit of length.
    """
    shortest = min(float(pr["_length"].min()) for pr in pairs)
    longest = max(float(pr["_length"].sum()) for pr in pairs)
    return max(s["e_max"] for s in systems) / (shortest * longest)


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


# ----------------------------------------------------------------------------- Coulomb friction

@dataclass(frozen=True)
class ContactLoadStep2D:
    """One load step of a frictional solve: the bodies and contact pairs at that step.

    Every step has the same meshes, materials, prescribed DOFs, pair structure and rigid
    polyline nodes; the prescribed displacements, loads and rigid translations may change.
    """
    bodies: Any
    contact_pairs: Any


@dataclass(frozen=True)
class FrictionalContactSurface2DResult(ResultSurface):
    """The multipliers of one contact pair at one load step, at its slave nodes.

    As ContactSurface2DResult, plus ``tangential_traction`` (Pa): the multiplier lambda_T of the
    tangential traction on the slave body along each slave edge's tangent tau = (n_y, -n_x)
    (``tangent`` is the node average, for orientation); ``weighted_slip_increment`` (m^2) and
    ``slip_increment`` (m): the slave's tangential motion relative to the master in this step;
    ``slip`` (m): its sum over the steps so far; ``state``: 0 open, 1 stick, 2 slip;
    ``stick_width`` (m): the paired slave length of edges whose two nodes stick.
    """
    UNITS = MappingProxyType({"coordinates": "m", "contact_pressure": "Pa", "tangential_traction": "Pa",
                              "weighted_gap": "m^2", "gap": "m", "weighted_slip_increment": "m^2",
                              "slip_increment": "m", "slip": "m", "contact_force_per_depth": "N/m",
                              "contact_width": "m", "stick_width": "m"})
    BASIS = "planar"
    PER_DEPTH_KIND = "forces"

    nodes: np.ndarray
    coordinates: np.ndarray
    tangent: np.ndarray
    contact_pressure: np.ndarray
    tangential_traction: np.ndarray
    weighted_gap: np.ndarray
    gap: np.ndarray
    weighted_slip_increment: np.ndarray
    slip_increment: np.ndarray
    slip: np.ndarray
    state: np.ndarray
    contact_force_per_depth: np.ndarray
    contact_width: float
    stick_width: float


@dataclass(frozen=True)
class FrictionalContactStep2DResult(ResultSurface):
    """One load step: the fields of FrictionlessContact2DResult with FrictionalContactSurface2DResult
    pairs; ``active_set_history`` holds per iteration, per pair, the (active, stick, slip) slave nodes."""
    UNITS = FrictionlessContact2DResult.UNITS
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


@dataclass(frozen=True)
class FrictionalContact2DResult(ResultSurface):
    """The load steps of a frictional solve (``steps``), the friction coefficient of each pair, the plane
    and the multiplier space ('standard' or 'dual')."""
    UNITS = MappingProxyType({"friction_coefficient": "1"})
    BASIS = "planar"

    steps: tuple
    friction_coefficient: tuple
    plane: str
    multipliers: str = "standard"


def _assemble_tangential(pr, offsets, size, rows_of):
    """Tangential coupling B_T (rows as _assemble_pair) and the rigid offset T0 of one pair.

    (B_T u)_j + T0_j = int phi_j (u_slave - u_master) . tau ds, tau = (n_y, -n_x) per slave edge.
    """
    edges, normals = pr["edges"], pr["normals"]
    t0 = np.zeros(len(rows_of))
    rows, cols, vals = [], [], []
    so = offsets[pr["si"]]
    mo = None if pr["mi"] is None else offsets[pr["mi"]]
    shift = None if pr["rigid"] is None else pr["rigid"].prescribed_displacement
    for e, m, s0, s1, sc, sd, _, _ in pr["pieces"]:
        i, j = edges[e]
        tau = np.array([normals[e][1], -normals[e][0]])
        q = s0 + (s1 - s0) * _GAUSS[0]
        w = (s1 - s0) * _GAUSS[1]
        length = pr["_length"][e]
        ns = np.column_stack([1 - q / length, q / length])
        r = (q - sc) / (sd - sc)
        nm = np.column_stack([1 - r, r])
        for a, node in enumerate((i, j)):
            k = rows_of[int(node)]
            phi = ns[:, a] * w
            if shift is not None:
                t0[k] -= phi.sum() * (shift @ tau)
            for b2, snode in enumerate((i, j)):
                c = (phi * ns[:, b2]).sum()
                rows += [k, k]
                cols += [so + 2 * snode, so + 2 * snode + 1]
                vals += [c * tau[0], c * tau[1]]
            if mo is not None:
                for b2, mnode in enumerate(pr["medges"][m]):
                    c = (phi * nm[:, b2]).sum()
                    rows += [k, k]
                    cols += [mo + 2 * mnode, mo + 2 * mnode + 1]
                    vals += [-c * tau[0], -c * tau[1]]
    return sp.csr_array((vals, (rows, cols)), shape=(len(rows_of), size)), t0


def _friction_coefficients(value, count):
    refuse_text("friction_coefficient", value)
    _no_live("friction_coefficient", value)
    mu = real_array(value, "friction_coefficient")
    if mu.shape == ():
        mu = np.full(count, float(mu))
    if mu.shape != (count,) or np.any(mu < 0):
        raise ValueError("friction_coefficient must be a scalar or one value per contact pair, each >= 0")
    return mu


def _step_system(index, step, plane):
    """Bodies' systems and the pairs' mortar data of one load step."""
    if not isinstance(step, ContactLoadStep2D):
        raise ValueError(f"step {index}: must be a ContactLoadStep2D")
    bodies, contact_pairs = tuple(step.bodies), tuple(step.contact_pairs)
    if not bodies or not all(isinstance(b, ElasticBody2D) for b in bodies):
        raise ValueError(f"step {index}: bodies must be a non-empty sequence of ElasticBody2D")
    if not contact_pairs:
        raise ValueError(f"step {index}: contact_pairs must name at least one ContactPair2D")
    systems = [_body_system(i, b, plane) for i, b in enumerate(bodies)]
    sizes = [2 * len(s["p"]) for s in systems]
    offsets = np.concatenate([[0], np.cumsum(sizes)]).astype(int)
    size = int(offsets[-1])
    pairs = []
    for k, pair in enumerate(contact_pairs):
        pr = _pair(k, pair, bodies, systems)
        xs = systems[pr["si"]]["p"]
        pr["_length"] = np.linalg.norm(xs[pr["edges"][:, 1]] - xs[pr["edges"][:, 0]], axis=1)
        nodes, keep, g0, weight, bn = _assemble_pair(pr, offsets, size)
        bt, t0 = _assemble_tangential(pr, offsets, size, {int(v): r for r, v in enumerate(nodes)})
        pr.update(nodes=nodes, keep=keep, g0=g0, weight=weight, B=bn, BT=bt, T0=t0)
        pairs.append(pr)
    return dict(bodies=bodies, systems=systems, sizes=sizes, offsets=offsets, size=size, pairs=pairs)


def _same_structure(first, other, index):
    """Refuse a step whose meshes, materials, prescribed DOFs or pair structure differ from step 0."""
    if len(first["systems"]) != len(other["systems"]) or len(first["pairs"]) != len(other["pairs"]):
        raise ValueError(f"step {index}: the number of bodies or contact pairs differs from step 0")
    for a, b in zip(first["systems"], other["systems"]):
        if (not np.array_equal(a["p"], b["p"]) or not np.array_equal(a["t"], b["t"]) or not np.array_equal(a["d"], b["d"])
                or not np.array_equal(a["fixed"], b["fixed"])):
            raise ValueError(f"step {index}: meshes, materials and prescribed DOFs must be those of step 0")
    for a, b in zip(first["pairs"], other["pairs"]):
        if (a["si"] != b["si"] or a["mi"] != b["mi"] or not np.array_equal(a["edges"], b["edges"])
                or (a["medges"] is None) != (b["medges"] is None)
                or (a["medges"] is not None and not np.array_equal(a["medges"], b["medges"]))
                or (a["rigid"] is not None and not np.array_equal(a["rigid"].nodes, b["rigid"].nodes))):
            raise ValueError(f"step {index}: contact pairs must have the structure of step 0")


def solve_frictional_contact_2d(steps, *, plane, friction_coefficient, multipliers="standard"):
    """Solve small-strain Coulomb frictional contact of planar P1 elastic bodies over load steps.

    steps: a sequence of ContactLoadStep2D (the load path; slip is measured from the previous
    step's converged state, zero before the first). plane is 'stress' or 'strain'.
    friction_coefficient: a scalar >= 0 or one value per contact pair. Returns a
    FrictionalContact2DResult. Raises ContactConvergenceError when a step's active, stick and
    slip sets do not settle within 50 iterations or revisit an earlier state, and ValueError for a
    body not held against rigid motion by its own prescribed_displacement or for steps whose
    meshes, materials, prescribed DOFs or pairs differ.

    multipliers: 'standard' (P1 multipliers, the default) or 'dual' (biorthogonal multipliers
    psi_a = 2 N_a - N_b on each slave edge, which make the slave mass matrix diagonal so that
    the nodal contact and Coulomb conditions are the consistent nodal form). The dual basis
    is not modified at the ends of a contact boundary or at prescribed nodes.
    """
    one_of(plane, PLANES, "plane")
    one_of(multipliers, MULTIPLIERS, "multipliers")
    steps = tuple(steps)
    if not steps:
        raise ValueError("steps must hold at least one ContactLoadStep2D")
    data = [_step_system(i, s, plane) for i, s in enumerate(steps)]
    for i, d in enumerate(data):
        for k, pr in enumerate(d["pairs"]):
            _refuse_master_behind(k, pr, d["systems"][pr["si"]], f"step {i}: ")
    if multipliers == "dual":
        for d in data:
            _use_dual_multipliers(d)
    for i, d in enumerate(data[1:], 1):
        _same_structure(data[0], d, i)
    first = data[0]
    mu_pair = _friction_coefficients(friction_coefficient, len(first["pairs"]))
    systems, size, offsets, sizes = first["systems"], first["size"], first["offsets"], first["sizes"]
    K = sp.block_diag([s["k"] for s in systems], format="csr")
    fixed = np.concatenate([s["fixed"] + o for s, o in zip(systems, offsets[:-1])]).astype(int)
    free = np.setdiff1d(np.arange(size), fixed)
    keep = [pr["keep"] for pr in first["pairs"]]
    BN = sp.vstack([pr["B"][k] for pr, k in zip(first["pairs"], keep)], format="csr")
    BT = sp.vstack([pr["BT"][k] for pr, k in zip(first["pairs"], keep)], format="csr")
    weight = np.concatenate([pr["weight"][k] for pr, k in zip(first["pairs"], keep)])
    mu = np.concatenate([np.full(int(k.sum()), m) for k, m in zip(keep, mu_pair)])
    m = len(weight)
    c = _active_set_constant(systems, first["pairs"])
    Kff = K[free][:, free].tocsc()
    try:
        lu = spla.splu(Kff)
    except RuntimeError as exc:
        raise ValueError("singular stiffness: a body is not held against rigid motion by its "
                         "prescribed_displacement (contact-only support is not supported)") from exc
    BNf, BNd, BTf, BTd = BN[:, free].tocsc(), BN[:, fixed], BT[:, free].tocsc(), BT[:, fixed]
    cache_n, cache_t = {}, {}

    def col(cache, B, j):
        if j not in cache:
            cache[j] = lu.solve(B[[j], :].toarray().ravel())
        return cache[j]

    s_prev = np.zeros(m)                      # weighted relative tangential displacement of the previous step
    slip_total = np.zeros(m)
    state = None
    results, check = [], PatchCheck(len(first["pairs"]))
    for index, d in enumerate(data):
        f = np.concatenate([s["load"] for s in d["systems"]])
        values = np.concatenate([s["values"] for s in d["systems"]])
        G0 = np.concatenate([pr["g0"][k] for pr, k in zip(d["pairs"], keep)])
        T0 = np.concatenate([pr["T0"][k] for pr, k in zip(d["pairs"], keep)])
        u0 = lu.solve(f[free] - K[free][:, fixed] @ values)
        gap0 = G0 + BNd @ values + BNf @ u0
        slip0 = T0 + BTd @ values + BTf @ u0 - s_prev           # slip increment of the contact-free solution
        if state is None:
            active, stick, xi = G0 <= 0, G0 <= 0, np.zeros(m)
        else:
            active, stick, xi = state
        seen, history = set(), []
        ever_singular = False
        for iteration in range(1, MAX_ITERATIONS + 1):
            stick = active & stick
            xi = np.where(active & ~stick, xi, 0.0)
            seen.add((active.tobytes(), stick.tobytes(), xi.tobytes()))
            a_idx, s_idx = np.flatnonzero(active), np.flatnonzero(stick)
            l_idx = np.flatnonzero(active & ~stick)
            history.append((active.copy(), stick.copy(), (active & ~stick).copy()))
            lam_n, lam_t = np.zeros(m), np.zeros(m)
            gap, dslip = gap0.copy(), slip0.copy()
            singular = False
            if len(a_idx) or len(s_idx):
                cols = []
                for j in a_idx:
                    v = col(cache_n, BNf, int(j))
                    if not stick[j]:
                        v = v - mu[j] * xi[j] * col(cache_t, BTf, int(j))
                    cols.append(v)
                cols += [col(cache_t, BTf, int(j)) for j in s_idx]
                Y = np.column_stack(cols)
                WN, WT = BNf @ Y, BTf @ Y
                S = np.vstack([WN[a_idx], WT[s_idx]])
                rhs = -np.concatenate([gap0[a_idx], slip0[s_idx]])
                x, singular = _solve_active_set(S, rhs)
                ever_singular = ever_singular or singular
                lam_n[a_idx] = x[:len(a_idx)]
                lam_t[s_idx] = x[len(a_idx):]
                lam_t[l_idx] = -mu[l_idx] * xi[l_idx] * lam_n[l_idx]
                gap, dslip = gap0 + WN @ x, slip0 + WT @ x
            new_active = lam_n - c * gap > 0
            bound = mu * (lam_n - c * gap)
            trial = lam_t - c * dslip
            new_stick = new_active & (np.abs(trial) < bound)
            new_xi = np.where(new_active & ~new_stick, np.sign(c * dslip - lam_t), 0.0)
            key = (new_active.tobytes(), new_stick.tobytes(), new_xi.tobytes())
            if np.array_equal(new_active, active) and np.array_equal(new_stick, stick) and np.array_equal(new_xi, xi):
                history.append(history[-1])                         # the confirming repeat, as in the frictionless history
                break
            if key in seen:
                if ever_singular:                      # a singular system met on the way: redundant constraints
                    raise ValueError(f"step {index}: " + UNSETTLED_REDUNDANT)
                raise ContactConvergenceError(f"step {index}: active, stick and slip sets cycle",
                                              _friction_history(first["pairs"], keep, history))
            seen.add(key)
            active, stick, xi = new_active, new_stick, new_xi
        else:
            if ever_singular:                      # a singular system met on the way: redundant constraints
                raise ValueError(f"step {index}: " + UNSETTLED_REDUNDANT)
            raise ContactConvergenceError(f"step {index}: sets did not settle within {MAX_ITERATIONS} iterations",
                                          _friction_history(first["pairs"], keep, history))
        if singular:
            raise ValueError(f"step {index}: {REDUNDANT}")
        u = np.zeros(size)
        u[fixed] = values
        u[free] = u0 + (Y @ x if (len(a_idx) or len(s_idx)) else 0)
        contact_force = BN.T @ lam_n + BT.T @ lam_t
        residual = K @ u - f - contact_force
        scale = max(np.linalg.norm(abs(K) @ abs(u) + abs(f) + abs(contact_force), np.inf), np.finfo(float).tiny)
        if not np.all(np.isfinite(u)) or np.linalg.norm(residual[free], np.inf) > 1e-9 * scale:
            raise ValueError(f"step {index}: frictional contact solve failed its free-DOF residual tolerance")
        reaction = np.zeros(size)
        reaction[fixed] = residual[fixed]
        slip_total = slip_total + dslip / weight
        codes = np.where(active, np.where(stick, 1, 2), 0)
        without = u.copy()
        without[free] = u0
        _judge(check, index, d, d["pairs"], u, without, active, lam_n)
        results.append(_friction_step_result(d, keep, u, lam_n, lam_t, gap, dslip, slip_total, codes, weight,
                                             f, reaction, contact_force, history, iteration))
        s_prev = s_prev + dslip
        state = (active, stick, xi)
    check.report()
    return FrictionalContact2DResult(tuple(results), tuple(float(v) for v in mu_pair), plane, multipliers)


def _friction_step_result(d, keep, u, lam_n, lam_t, gap, dslip, slip_total, codes, weight, f, reaction,
                          contact_force, history, iterations):
    surfaces, start = [], 0
    for pr, k in zip(d["pairs"], keep):
        count = int(k.sum())
        sl = slice(start, start + count)
        start += count
        nodes = pr["nodes"][k]
        xs = d["systems"][pr["si"]]["p"]
        tangent = np.zeros((len(nodes), 2))
        where = {int(v): r for r, v in enumerate(nodes)}
        paired = np.zeros(len(pr["edges"]))
        for e, *_rest in pr["pieces"]:
            paired[e] += _rest[2] - _rest[1]
        for e, (i, j) in enumerate(pr["edges"]):
            tau = np.array([pr["normals"][e][1], -pr["normals"][e][0]])
            for v in (i, j):
                if int(v) in where:
                    tangent[where[int(v)]] += tau
        tangent /= np.maximum(np.linalg.norm(tangent, axis=1), np.finfo(float).tiny)[:, None]
        node_state = dict(zip(nodes.tolist(), codes[sl]))
        pressure = dict(zip(nodes.tolist(), lam_n[sl]))
        width = float(sum(paired[e] for e, (i, j) in enumerate(pr["edges"])
                          if max(pressure.get(int(i), 0.), pressure.get(int(j), 0.)) > 0))
        stick_w = float(sum(paired[e] for e, (i, j) in enumerate(pr["edges"])
                            if node_state.get(int(i)) == 1 and node_state.get(int(j)) == 1))
        so, n = d["offsets"][pr["si"]], d["sizes"][pr["si"]]
        force = pair_force(so, n, 2, (pr["B"][k], lam_n[sl]), (pr["BT"][k], lam_t[sl]))
        surfaces.append(FrictionalContactSurface2DResult(
            nodes, xs[nodes], tangent, lam_n[sl], lam_t[sl], gap[sl], gap[sl] / weight[sl], dslip[sl],
            dslip[sl] / weight[sl], slip_total[sl].copy(), codes[sl].astype(np.int8), force, width, stick_w))
    disp, strain, stress, applied, react, cforce = [], [], [], [], [], []
    for s, o, n in zip(d["systems"], d["offsets"][:-1], d["sizes"]):
        ub = u[o:o + n]
        eps = np.einsum("tij,tj->ti", s["b"], ub[s["dofs"]])
        disp.append(ub.reshape(-1, 2))
        strain.append(eps)
        stress.append(_stress_of(np, s["d"], eps))
        applied.append(f[o:o + n].reshape(-1, 2))
        react.append(reaction[o:o + n].reshape(-1, 2))
        cforce.append(contact_force[o:o + n].reshape(-1, 2))
    comp = float(np.max(np.abs(lam_n * gap), initial=0.))
    return FrictionalContactStep2DResult(tuple(disp), tuple(strain), tuple(stress), tuple(applied), tuple(react),
                                         tuple(cforce), tuple(surfaces),
                                         _friction_history(d["pairs"], keep, history), iterations, comp)


def _friction_history(pairs, keep, history):
    """Per iteration, per pair, the (active, stick, slip) slave node indices."""
    bounds, start = [], 0
    for pr, k in zip(pairs, keep):
        count = int(k.sum())
        bounds.append((start, start + count, pr["nodes"][k]))
        start += count
    return tuple(tuple(tuple(tuple(int(v) for v in nodes[part[a:b]]) for part in sets) for a, b, nodes in bounds)
                 for sets in history)


# ----------------------------------------------------------------------------- dual multipliers

def _dual_coefficients(pr):
    """Per slave edge, the matrix A of the dual test functions psi = A N on the part of the edge that the
    master covers: A = D M^-1 with D = diag(int_cov N_a ds) and M = int_cov N N^T ds, so that
    int_cov psi_a N_b ds = delta_ab int_cov N_a ds. On a fully covered edge A = [[2, -1], [-1, 2]]
    (psi_a = 2 N_a - N_b). On a partly covered edge the full-edge functions would give the far node a
    negative weight (1.5 s^2 - s on a share s < 2/3), so that an open gap counted as closed."""
    M, Dv = {}, {}
    for e, m, s0, s1, sc, sd, gc, gd in pr["pieces"]:
        q = s0 + (s1 - s0) * _GAUSS[0]
        w = (s1 - s0) * _GAUSS[1]
        ns = np.column_stack([1 - q / pr["_length"][e], q / pr["_length"][e]])
        M[e] = M.get(e, 0.0) + (ns * w[:, None]).T @ ns
        Dv[e] = Dv.get(e, 0.0) + w @ ns
    return {e: Dv[e][:, None] * np.linalg.inv(M[e]) for e in M}


def _assemble_dual(pr, offsets, size):
    """Normal and tangential mortar data of one pair with dual test functions psi = A N built on the
    covered part of each slave edge (_dual_coefficients; psi_a = 2 N_a - N_b on a fully covered edge).

    Returns (g0, B_N, B_T, T0) with the rows of _assemble_pair (its node order); the nodal
    weights int N_j ds and the row selection stay those of the standard assembly.
    """
    coefficients = _dual_coefficients(pr)
    edges, normals = pr["edges"], pr["normals"]
    row = {int(v): r for r, v in enumerate(pr["nodes"])}
    g0, t0 = np.zeros(len(row)), np.zeros(len(row))
    rn, cn, vn, vt = [], [], [], []
    so = offsets[pr["si"]]
    mo = None if pr["mi"] is None else offsets[pr["mi"]]
    shift = None if pr["rigid"] is None else pr["rigid"].prescribed_displacement
    for e, m, s0, s1, sc, sd, gc, gd in pr["pieces"]:
        i, j = edges[e]
        n = normals[e]
        tau = np.array([n[1], -n[0]])
        q = s0 + (s1 - s0) * _GAUSS[0]
        w = (s1 - s0) * _GAUSS[1]
        length = pr["_length"][e]
        ns = np.column_stack([1 - q / length, q / length])
        psi = ns @ coefficients[e].T
        r = (q - sc) / (sd - sc)
        nm = np.column_stack([1 - r, r])
        gap = gc + r * (gd - gc)
        if shift is not None:
            gap = gap + shift @ n
        for a, node in enumerate((i, j)):
            k = row[int(node)]
            phi = psi[:, a] * w
            g0[k] += phi @ gap
            if shift is not None:
                t0[k] -= phi.sum() * (shift @ tau)
            for b2, snode in enumerate((i, j)):
                c = (phi * ns[:, b2]).sum()
                rn += [k, k]
                cn += [so + 2 * snode, so + 2 * snode + 1]
                vn += [-c * n[0], -c * n[1]]
                vt += [c * tau[0], c * tau[1]]
            if mo is not None:
                for b2, mnode in enumerate(pr["medges"][m]):
                    c = (phi * nm[:, b2]).sum()
                    rn += [k, k]
                    cn += [mo + 2 * mnode, mo + 2 * mnode + 1]
                    vn += [c * n[0], c * n[1]]
                    vt += [-c * tau[0], -c * tau[1]]
    shape = (len(row), size)
    return g0, sp.csr_array((vn, (rn, cn)), shape=shape), sp.csr_array((vt, (rn, cn)), shape=shape), t0


def _use_dual_multipliers(step_data):
    """Replace the standard mortar data of every pair of one load step by the dual one (in place)."""
    for pr in step_data["pairs"]:
        g0, bn, bt, t0 = _assemble_dual(pr, step_data["offsets"], step_data["size"])
        pr.update(g0=g0, B=bn, BT=bt, T0=t0)


# ----------------------------------------------------------------------------- large sliding

#: relative change of the displacement (max norm) at which the geometry iteration of a large-sliding step stops
GEOMETRY_TOLERANCE = 1e-10
#: geometry iterations of one large-sliding step before ContactConvergenceError
GEOMETRY_ITERATIONS = 50
#: relative band of the Coulomb bound in which a node of a large-sliding frictional solve keeps its state
TIE_TOLERANCE = 1e-10


@dataclass(frozen=True)
class LargeSlidingContactStep2DResult(ResultSurface):
    """One load step of a large-sliding solve: the fields of FrictionlessContact2DResult (the contact
    surfaces are ContactSurface2DResult, their coordinates the slave nodes' reference positions; add the
    displacement for the current ones), plus ``geometry_iterations`` (the fixed-point iterations of the
    geometry) and ``geometry_change`` (the last relative change of the displacement). ``active_set_history``
    and ``iterations`` are those of the last geometry iteration."""
    UNITS = MappingProxyType({**FrictionlessContact2DResult.UNITS, "geometry_change": "1"})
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
    geometry_iterations: int
    geometry_change: float


@dataclass(frozen=True)
class LargeSlidingContact2DResult(ResultSurface):
    """The load steps of a large-sliding solve (``steps``) and the plane."""
    UNITS = MappingProxyType({})
    BASIS = "planar"

    steps: tuple
    plane: str


def _current_pair(pr, d, u):
    """The mortar data of one pair evaluated at the current positions X + u (u the full DOF vector)."""
    sysm, offsets = d["systems"], d["offsets"]
    si, mi = pr["si"], pr["mi"]
    xs = sysm[si]["p"] + u[offsets[si]:offsets[si + 1]].reshape(-1, 2)
    edges, normals = _boundary_edges(xs, sysm[si]["t"], d["bodies"][si].mesh, pr["_tags"][0], "slave")
    if mi is None:
        rigid = pr["rigid"]
        nodes = rigid.nodes + rigid.prescribed_displacement
        mpoints, mnormals = np.stack([nodes[:-1], nodes[1:]], axis=1), None
    else:
        xm = sysm[mi]["p"] + u[offsets[mi]:offsets[mi + 1]].reshape(-1, 2)
        _, mnormals = _boundary_edges(xm, sysm[mi]["t"], d["bodies"][mi].mesh, pr["_tags"][1], "master")
        mpoints = xm[pr["medges"]]
    current = dict(si=si, mi=mi, edges=edges, normals=normals, medges=pr["medges"], rigid=None,
                   pieces=_mortar(xs, edges, normals, mpoints, mnormals),
                   _length=np.linalg.norm(xs[edges[:, 1]] - xs[edges[:, 0]], axis=1))
    nodes, keep, g, weight, B = _assemble_pair(current, offsets, d["size"])
    current.update(nodes=nodes, keep=keep, g0=g, weight=weight, B=B)
    return current


def _active_set_solve(lu, Bf, gap0, c, initial, describe):
    """The frictionless active-set iteration of solve_frictionless_contact_2d for given weighted gaps.

    gap0: weighted gaps of the contact-free solution; returns (lam, gap, active, history, iterations, Y, idx).
    """
    m = len(gap0)
    cache = {}

    def column(j):
        if j not in cache:
            cache[j] = lu.solve(Bf[[j], :].toarray().ravel())
        return cache[j]

    active = initial.copy()
    history = [active.copy()]
    ever_singular = False
    for iteration in range(1, MAX_ITERATIONS + 1):
        idx = np.flatnonzero(active)
        lam = np.zeros(m)
        singular = False
        if len(idx):
            Y = np.column_stack([column(int(j)) for j in idx])
            W = Bf @ Y
            lam_a, singular = _solve_active_set(W[idx], -gap0[idx], assume_a="sym")
            ever_singular = ever_singular or singular
            lam[idx] = lam_a
            gap = gap0 + W @ lam_a
        else:
            gap = gap0.copy()
        new = lam - c * gap > 0
        history.append(new.copy())
        if np.array_equal(new, active):
            break
        if any(np.array_equal(new, old) for old in history[:-2]):
            if ever_singular:                      # a singular system met on the way: redundant constraints
                raise ValueError(UNSETTLED_REDUNDANT)
            raise ContactConvergenceError("active set cycles (revisits an earlier set)", describe(history))
        active = new
    else:
        if ever_singular:                      # a singular system met on the way: redundant constraints
            raise ValueError(UNSETTLED_REDUNDANT)
        raise ContactConvergenceError(f"active set did not settle within {MAX_ITERATIONS} iterations",
                                      describe(history))
    if singular:
        raise ValueError(REDUNDANT)
    idx = np.flatnonzero(active)
    shift = np.column_stack([column(int(j)) for j in idx]) @ lam[idx] if len(idx) else 0.0
    return lam, gap, active, history, iteration, shift


def solve_large_sliding_contact_2d(steps, *, plane):
    """Solve frictionless small-strain contact of planar P1 elastic bodies with large sliding, over load steps.

    The pairing, normals, gaps and mortar integrals are evaluated in the current configuration X + u and
    updated by a fixed-point iteration in every step; the bulk stays linear elasticity (small strain), which is
    exact for large rigid translations, not for large rotations. steps: a sequence of ContactLoadStep2D (same
    meshes, materials, prescribed DOFs and pairs in every step; prescribed displacements, loads and rigid
    translations change). plane is 'stress' or 'strain'. Returns a LargeSlidingContact2DResult. Raises
    ContactConvergenceError when a step's geometry iteration does not settle within 50 iterations or its active
    set does not settle, and ValueError for a body not held against rigid motion by its own
    prescribed_displacement or for steps whose meshes, materials, prescribed DOFs or pairs differ.
    """
    one_of(plane, PLANES, "plane")
    steps = tuple(steps)
    if not steps:
        raise ValueError("steps must hold at least one ContactLoadStep2D")
    data = [_step_system(i, s, plane) for i, s in enumerate(steps)]
    for i, d in enumerate(data[1:], 1):
        _same_structure(data[0], d, i)
    first = data[0]
    systems, size, offsets = first["systems"], first["size"], first["offsets"]
    for d, step in zip(data, steps):
        for pr, pair in zip(d["pairs"], step.contact_pairs):
            pr["_tags"] = (pair.slave[1], None if isinstance(pair.master, RigidSurface2D) else pair.master[1])
    K = sp.block_diag([s["k"] for s in systems], format="csr")
    fixed = np.concatenate([s["fixed"] + o for s, o in zip(systems, offsets[:-1])]).astype(int)
    free = np.setdiff1d(np.arange(size), fixed)
    c = _active_set_constant(systems, first["pairs"])
    try:
        lu = spla.splu(K[free][:, free].tocsc())
    except RuntimeError as exc:
        raise ValueError("singular stiffness: a body is not held against rigid motion by its "
                         "prescribed_displacement (contact-only support is not supported)") from exc
    results, u_prev, check = [], None, PatchCheck(len(first["pairs"]))
    for index, d in enumerate(data):
        f = np.concatenate([s["load"] for s in d["systems"]])
        values = np.concatenate([s["values"] for s in d["systems"]])
        u0 = np.zeros(size)
        u0[fixed] = values
        u0[free] = lu.solve(f[free] - K[free][:, fixed] @ values)
        u = u0.copy() if u_prev is None else u_prev.copy()
        u[fixed] = values
        change, solved = np.inf, None
        for geometry in range(1, GEOMETRY_ITERATIONS + 2):         # at most GEOMETRY_ITERATIONS solves
            pairs = [_current_pair(pr, d, u) for pr in d["pairs"]]
            masks = [pr["keep"] for pr in pairs]
            Ball = sp.vstack([pr["B"][k] for pr, k in zip(pairs, masks)], format="csr")
            Gk = np.concatenate([pr["g0"][k] for pr, k in zip(pairs, masks)])
            if (change <= GEOMETRY_TOLERANCE and solved is not None
                    and all(np.array_equal(a, b) for a, b in zip(masks, solved))):
                gap = Gk                        # the final geometry: its weighted gaps and coupling
                break
            # linearised gap g(v) = g_k + B_k (v - u): its value for the contact-free v = u0
            gap0 = Gk + Ball @ (u0 - u)
            Bf = Ball[:, free].tocsc()
            lam, gap, active, history, iterations, shift = _active_set_solve(
                lu, Bf, gap0, c, _initial_active(Gk), lambda h, pairs=pairs: _history(pairs, h))
            new = u0.copy()
            new[free] = u0[free] + shift
            change = float(np.abs(new - u).max() / max(np.abs(new).max(), np.finfo(float).tiny))
            u, solved = new, masks
        else:
            raise ContactConvergenceError(f"step {index}: the contact geometry did not settle within "
                                          f"{GEOMETRY_ITERATIONS} iterations (last change {change:.3g})",
                                          _history(pairs, history))
        geometry -= 1                           # the last pass only rebuilt the final geometry
        # forces, gaps and reactions in the final geometry (the multipliers are those of the last solve, whose
        # geometry agrees with the final one to GEOMETRY_TOLERANCE)
        contact_force = Ball.T @ lam
        residual = K @ u - f - contact_force
        scale = max(np.linalg.norm(abs(K) @ abs(u) + abs(f) + abs(contact_force), np.inf), np.finfo(float).tiny)
        if not np.all(np.isfinite(u)) or np.linalg.norm(residual[free], np.inf) > 1e-9 * scale:
            raise ValueError(f"step {index}: large-sliding contact solve failed its free-DOF residual tolerance")
        reaction = np.zeros(size)
        reaction[fixed] = residual[fixed]
        _judge(check, index, d, pairs, u, u0, active, lam, current=True)
        results.append(_large_sliding_step_result(d, pairs, u, lam, gap, active, f, reaction, contact_force,
                                                  history, iterations, geometry, change))
        u_prev = u
    check.report()
    return LargeSlidingContact2DResult(tuple(results), plane)


def _large_sliding_step_result(d, pairs, u, lam, gap, active, f, reaction, contact_force, history, iterations,
                               geometry, change):
    systems, offsets = d["systems"], d["offsets"]
    surfaces, start = [], 0
    for pr in pairs:
        keep = pr["keep"]
        count = int(keep.sum())
        lam_p, gt_p, act_p = lam[start:start + count], gap[start:start + count], active[start:start + count]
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
        n = 2 * len(systems[si]["p"])
        force = pair_force(so, n, 2, (pr["B"][keep], lam_p))
        surfaces.append(ContactSurface2DResult(nodes, systems[si]["p"][nodes], lam_p, gt_p,
                                               gt_p / pr["weight"][keep], nodes[act_p], force, width))
    disp, strain, stress, applied, react, cforce = [], [], [], [], [], []
    for s, o in zip(systems, offsets[:-1]):
        n = 2 * len(s["p"])
        ub = u[o:o + n]
        eps = np.einsum("tij,tj->ti", s["b"], ub[s["dofs"]])
        disp.append(ub.reshape(-1, 2))
        strain.append(eps)
        stress.append(_stress_of(np, s["d"], eps))
        applied.append(f[o:o + n].reshape(-1, 2))
        react.append(reaction[o:o + n].reshape(-1, 2))
        cforce.append(contact_force[o:o + n].reshape(-1, 2))
    comp = float(np.max(np.abs(lam * gap), initial=0.))
    return LargeSlidingContactStep2DResult(tuple(disp), tuple(strain), tuple(stress), tuple(applied), tuple(react),
                                           tuple(cforce), tuple(surfaces), _history(pairs, history), iterations,
                                           comp, geometry, change)


# ----------------------------------------------------------------------------- large sliding with friction

@dataclass(frozen=True)
class LargeSlidingFrictionalContactStep2DResult(ResultSurface):
    """One load step of a large-sliding frictional solve: the fields of FrictionalContactStep2DResult (the
    contact surfaces are FrictionalContactSurface2DResult, their coordinates the slave nodes' reference
    positions; add the displacement for the current ones), plus ``geometry_iterations`` and
    ``geometry_change`` as in LargeSlidingContactStep2DResult. ``active_set_history`` and ``iterations`` are
    those of the last geometry iteration."""
    UNITS = MappingProxyType({**FrictionalContactStep2DResult.UNITS, "geometry_change": "1"})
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
    geometry_iterations: int
    geometry_change: float


@dataclass(frozen=True)
class LargeSlidingFrictionalContact2DResult(ResultSurface):
    """The load steps of a large-sliding frictional solve (``steps``), the friction coefficient of each pair,
    the plane and the multiplier space ('standard' or 'dual')."""
    UNITS = MappingProxyType({"friction_coefficient": "1"})
    BASIS = "planar"

    steps: tuple
    friction_coefficient: tuple
    plane: str
    multipliers: str = "standard"


def _rigid_slip_offset(pr, rows, delta, dual):
    """-int psi_j (delta . tau) ds per slave node: the slip of a rigid master translated by delta (None: zero)."""
    t0 = np.zeros(len(rows))
    if delta is None:
        return t0
    for e, _, s0, s1, *_ in pr["pieces"]:
        i, j = pr["edges"][e]
        n = pr["normals"][e]
        along = delta @ np.array([n[1], -n[0]])
        q = s0 + (s1 - s0) * _GAUSS[0]
        w = (s1 - s0) * _GAUSS[1]
        length = pr["_length"][e]
        ns = np.column_stack([1 - q / length, q / length])
        if dual:
            ns = np.column_stack([2 * ns[:, 0] - ns[:, 1], 2 * ns[:, 1] - ns[:, 0]])
        for a, node in enumerate((i, j)):
            t0[rows[int(node)]] -= (ns[:, a] * w).sum() * along
    return t0


def _current_frictional_pair(pr, d, u, delta, dual):
    """_current_pair plus the tangential coupling at X + u and the slip of the rigid master's increment."""
    current = _current_pair(pr, d, u)
    rows = {int(v): r for r, v in enumerate(current["nodes"])}
    bt, _ = _assemble_tangential(current, d["offsets"], d["size"], rows)
    if dual:
        g0, bn, bt, _ = _assemble_dual(current, d["offsets"], d["size"])
        current.update(g0=g0, B=bn)
    current.update(BT=bt, T0=_rigid_slip_offset(current, rows, delta, dual))
    return current


def _frictional_set_solve(lu, BNf, BTf, gap0, slip0, mu, c, state, describe):
    """The active, stick and slip iteration of solve_frictional_contact_2d for given gaps and slips.

    gap0, slip0: weighted gap and slip increment of the contact-free solution; state: the starting
    (active, stick, xi). Returns (lam_n, lam_t, gap, dslip, (active, stick, xi), history, iterations, shift),
    shift being the displacement of the free DOFs caused by the multipliers.
    """
    m = len(gap0)
    cache_n, cache_t = {}, {}

    def col(cache, B, j):
        if j not in cache:
            cache[j] = lu.solve(B[[j], :].toarray().ravel())
        return cache[j]

    active, stick, xi = (s.copy() for s in state)
    seen, history = set(), []
    ever_singular = False
    for iteration in range(1, MAX_ITERATIONS + 1):
        stick = active & stick
        xi = np.where(active & ~stick, xi, 0.0)
        seen.add((active.tobytes(), stick.tobytes(), xi.tobytes()))
        a_idx, s_idx = np.flatnonzero(active), np.flatnonzero(stick)
        l_idx = np.flatnonzero(active & ~stick)
        history.append((active.copy(), stick.copy(), (active & ~stick).copy()))
        lam_n, lam_t = np.zeros(m), np.zeros(m)
        gap, dslip = gap0.copy(), slip0.copy()
        singular = False
        if len(a_idx) or len(s_idx):
            cols = []
            for j in a_idx:
                v = col(cache_n, BNf, int(j))
                if not stick[j]:
                    v = v - mu[j] * xi[j] * col(cache_t, BTf, int(j))
                cols.append(v)
            cols += [col(cache_t, BTf, int(j)) for j in s_idx]
            Y = np.column_stack(cols)
            WN, WT = BNf @ Y, BTf @ Y
            S = np.vstack([WN[a_idx], WT[s_idx]])
            rhs = -np.concatenate([gap0[a_idx], slip0[s_idx]])
            x, singular = _solve_active_set(S, rhs)
            ever_singular = ever_singular or singular
            lam_n[a_idx] = x[:len(a_idx)]
            lam_t[s_idx] = x[len(a_idx):]
            lam_t[l_idx] = -mu[l_idx] * xi[l_idx] * lam_n[l_idx]
            gap, dslip = gap0 + WN @ x, slip0 + WT @ x
        new_active = lam_n - c * gap > 0
        bound = mu * (lam_n - c * gap)
        trial = lam_t - c * dslip
        new_stick = new_active & (np.abs(trial) < bound)
        new_xi = np.where(new_active & ~new_stick, np.sign(c * dslip - lam_t), 0.0)
        # tie rule: an active node whose trial traction is on the Coulomb bound to TIE_TOLERANCE (an arrest: zero
        # slip on the bound, otherwise decided by round-off) keeps its current stick or slip state and direction
        tie = new_active & active & (np.abs(np.abs(trial) - bound) <= TIE_TOLERANCE * bound)
        new_stick = np.where(tie, stick, new_stick)
        new_xi = np.where(tie, xi, new_xi)
        key = (new_active.tobytes(), new_stick.tobytes(), new_xi.tobytes())
        if np.array_equal(new_active, active) and np.array_equal(new_stick, stick) and np.array_equal(new_xi, xi):
            history.append(history[-1])
            break
        if key in seen:
            if ever_singular:                      # a singular system met on the way: redundant constraints
                raise ValueError(UNSETTLED_REDUNDANT)
            raise ContactConvergenceError("active, stick and slip sets cycle", describe(history))
        seen.add(key)
        active, stick, xi = new_active, new_stick, new_xi
    else:
        if ever_singular:                      # a singular system met on the way: redundant constraints
            raise ValueError(UNSETTLED_REDUNDANT)
        raise ContactConvergenceError(f"sets did not settle within {MAX_ITERATIONS} iterations", describe(history))
    if singular:
        raise ValueError(REDUNDANT)
    shift = Y @ x if (len(a_idx) or len(s_idx)) else np.zeros(BNf.shape[1])
    return lam_n, lam_t, gap, dslip, (active, stick, xi), history, iteration, shift


def solve_large_sliding_frictional_contact_2d(steps, *, plane, friction_coefficient, multipliers="standard"):
    """Solve small-strain Coulomb frictional contact of planar P1 elastic bodies with large sliding, over load steps.

    The geometry is that of solve_large_sliding_contact_2d (current configuration, a fixed-point iteration in
    every step); the friction is that of solve_frictional_contact_2d (same sets, iteration and multipliers).
    The slip increment of a slave node is measured objectively: the mortar-weighted relative motion of the slave
    and the master since the previous step's converged state (for the first step, since the reference
    configuration, as in solve_frictional_contact_2d), with the coupling of the current geometry; a rigid
    translation of all bodies causes no slip. Tangential motion before the bodies touch therefore counts as slip
    in the first step: close a gap in a step without tangential motion first.
    Each step starts from the previous converged displacement plus the change of the contact-free solution.
    steps: a sequence of ContactLoadStep2D; plane is 'stress' or 'strain'; friction_coefficient a scalar >= 0
    or one value per pair; multipliers 'standard' or 'dual'. Returns a LargeSlidingFrictionalContact2DResult.
    Raises ContactConvergenceError when a step's geometry iteration does not settle within 50 iterations or its
    sets do not settle, and ValueError as solve_frictional_contact_2d.
    """
    one_of(plane, PLANES, "plane")
    one_of(multipliers, MULTIPLIERS, "multipliers")
    steps = tuple(steps)
    if not steps:
        raise ValueError("steps must hold at least one ContactLoadStep2D")
    data = [_step_system(i, s, plane) for i, s in enumerate(steps)]
    for i, d in enumerate(data[1:], 1):
        _same_structure(data[0], d, i)
    first = data[0]
    mu_pair = _friction_coefficients(friction_coefficient, len(first["pairs"]))
    dual = multipliers == "dual"
    systems, size, offsets = first["systems"], first["size"], first["offsets"]
    for d, step in zip(data, steps):
        for pr, pair in zip(d["pairs"], step.contact_pairs):
            pr["_tags"] = (pair.slave[1], None if isinstance(pair.master, RigidSurface2D) else pair.master[1])
    K = sp.block_diag([s["k"] for s in systems], format="csr")
    fixed = np.concatenate([s["fixed"] + o for s, o in zip(systems, offsets[:-1])]).astype(int)
    free = np.setdiff1d(np.arange(size), fixed)
    c = _active_set_constant(systems, first["pairs"])
    try:
        lu = spla.splu(K[free][:, free].tocsc())
    except RuntimeError as exc:
        raise ValueError("singular stiffness: a body is not held against rigid motion by its "
                         "prescribed_displacement (contact-only support is not supported)") from exc
    # the frictional state lives on every slave node of every pair (the paired subset changes as the bodies move)
    mu_all = np.concatenate([np.full(len(pr["nodes"]), m) for pr, m in zip(first["pairs"], mu_pair)])
    n_all = len(mu_all)
    slip_total = np.zeros(n_all)
    state_all = None
    results, u_prev, u0_prev, shifts_prev = [], None, None, None
    check = PatchCheck(len(first["pairs"]))
    for index, d in enumerate(data):
        f = np.concatenate([s["load"] for s in d["systems"]])
        values = np.concatenate([s["values"] for s in d["systems"]])
        u0 = np.zeros(size)
        u0[fixed] = values
        u0[free] = lu.solve(f[free] - K[free][:, fixed] @ values)
        shifts = [np.asarray(pr["rigid"].prescribed_displacement, float) if pr["mi"] is None else None
                  for pr in d["pairs"]]
        if u_prev is None:
            # the first step measures slip from the reference configuration (zero displacement, rigid masters at
            # their nodes), as solve_frictional_contact_2d does
            u_bar, shifts_bar, u = np.zeros(size), [None if v is None else 0 * v for v in shifts], u0.copy()
        else:
            u_bar, shifts_bar, u = u_prev, shifts_prev, u_prev + (u0 - u0_prev)
        u[fixed] = values
        deltas = [None if s is None else s - b for s, b in zip(shifts, shifts_bar)]
        start = state_all
        change, solved = np.inf, None
        for geometry in range(1, GEOMETRY_ITERATIONS + 2):         # at most GEOMETRY_ITERATIONS solves
            pairs = [_current_frictional_pair(pr, d, u, dl, dual) for pr, dl in zip(d["pairs"], deltas)]
            masks = [pr["keep"] for pr in pairs]
            sel = np.concatenate(masks)
            BN = sp.vstack([pr["B"][k] for pr, k in zip(pairs, masks)], format="csr")
            BT = sp.vstack([pr["BT"][k] for pr, k in zip(pairs, masks)], format="csr")
            Gk = np.concatenate([pr["g0"][k] for pr, k in zip(pairs, masks)])
            T0 = np.concatenate([pr["T0"][k] for pr, k in zip(pairs, masks)])
            weight = np.concatenate([pr["weight"][k] for pr, k in zip(pairs, masks)])
            if (change <= GEOMETRY_TOLERANCE and solved is not None
                    and all(np.array_equal(a, b) for a, b in zip(masks, solved))):
                break                           # the final geometry: its gaps, slips and coupling
            gap0 = Gk + BN @ (u0 - u)           # linearised gap at the contact-free solution
            slip0 = T0 + BT @ (u0 - u_bar)      # its slip increment since the previous converged state
            if start is None:
                state = (Gk <= 0, Gk <= 0, np.zeros(len(Gk)))
            else:
                state = tuple(s[sel] for s in start)
            lam_n, lam_t, _, _, state, history, iterations, shift = _frictional_set_solve(
                lu, BN[:, free].tocsc(), BT[:, free].tocsc(), gap0, slip0, mu_all[sel], c, state,
                lambda h, pairs=pairs, masks=masks: _friction_history(pairs, masks, h))
            start = (np.zeros(n_all, bool), np.zeros(n_all, bool), np.zeros(n_all))
            for full, part in zip(start, state):
                full[sel] = part
            new = u0.copy()
            new[free] = u0[free] + shift
            change = float(np.abs(new - u).max() / max(np.abs(new).max(), np.finfo(float).tiny))
            u, solved = new, masks
        else:
            raise ContactConvergenceError(f"step {index}: the contact geometry did not settle within "
                                          f"{GEOMETRY_ITERATIONS} iterations (last change {change:.3g})",
                                          _friction_history(pairs, masks, history))
        geometry -= 1                           # the last pass only rebuilt the final geometry
        gap, dslip = Gk, T0 + BT @ (u - u_bar)
        contact_force = BN.T @ lam_n + BT.T @ lam_t
        residual = K @ u - f - contact_force
        scale = max(np.linalg.norm(abs(K) @ abs(u) + abs(f) + abs(contact_force), np.inf), np.finfo(float).tiny)
        if not np.all(np.isfinite(u)) or np.linalg.norm(residual[free], np.inf) > 1e-9 * scale:
            raise ValueError(f"step {index}: large-sliding frictional solve failed its free-DOF residual tolerance")
        reaction = np.zeros(size)
        reaction[fixed] = residual[fixed]
        increment = np.zeros(n_all)
        increment[sel] = dslip / weight
        slip_total = slip_total + increment
        active, stick, _ = state
        codes = np.where(active, np.where(stick, 1, 2), 0)
        step = _friction_step_result(dict(d, pairs=pairs), masks, u, lam_n, lam_t, gap, dslip, slip_total[sel],
                                     codes, weight, f, reaction, contact_force, history, iterations)
        _judge(check, index, d, pairs, u, u0, active, lam_n, current=True)
        results.append(LargeSlidingFrictionalContactStep2DResult(
            *(getattr(step, name) for name in FrictionalContactStep2DResult.__dataclass_fields__), geometry, change))
        state_all, u_prev, u0_prev, shifts_prev = start, u, u0, shifts
    check.report()
    return LargeSlidingFrictionalContact2DResult(tuple(results), tuple(float(v) for v in mu_pair), plane, multipliers)
