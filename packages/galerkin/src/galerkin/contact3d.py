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

Coulomb friction (``solve_frictional_contact_3d``): tangential multipliers (two per node, in a
nodal tangent basis) on the same slave nodes, load steps with slip measured from the previous
step, and a semismooth Newton method (active, stick and slip sets; the slip direction is
linearised). The frictionless solve is unchanged by it.

Large sliding (``solve_large_sliding_contact_3d``, ``solve_large_sliding_frictional_contact_3d``):
the pairing, normals, gaps, mortar integrals and slip are evaluated in the current configuration
and linearised exactly (value, gradient and Hessian jets of the clipped-polygon integrals), and
each load step is one semismooth Newton iteration on the displacement and the multipliers. The
bulk stays small-strain linear elasticity, exact for large rigid translations. The small-sliding
solves are unchanged by it.

First-stage limits: every body must be held against rigid motion by its own
``prescribed_displacement`` (a body held only through contact is refused with a ValueError
naming it); no large deformation (large sliding only in the large-sliding functions), self
contact, dynamics, P2, bonded or spring interfaces, or JAX/PyTorch values. See
docs/packages/galerkin/contact3d.md.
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

from . import _contact3d_coverage as _coverage
from . import _contact3d_geometry as _geo
from . import _elasticity3d
from ._contact_patch import CoarseContactWarning, ContactPressureWarning, MissedContactError, MissedContactWarning, PatchCheck, facet_error, pair_force
from .contact2d import MAX_ITERATIONS, ContactConvergenceError
from .core.checks import contains_live, real_array
from .mesh3d import Mesh3D
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from .core.solve import splu

__all__ = ["ElasticBody3D", "RigidSurface3D", "ContactPair3D", "ContactSurface3DResult",
           "FrictionlessContact3DResult", "ContactConvergenceError", "solve_frictionless_contact_3d",
           "ContactLoadStep3D", "FrictionalContactSurface3DResult", "FrictionalContactStep3DResult",
           "FrictionalContact3DResult", "solve_frictional_contact_3d", "MissedContactError", "MissedContactWarning",
           "CoarseContactWarning", "LargeSlidingContactStep3DResult", "LargeSlidingContact3DResult",
           "solve_large_sliding_contact_3d", "LargeSlidingFrictionalContactStep3DResult",
           "LargeSlidingFrictionalContact3DResult", "solve_large_sliding_frictional_contact_3d", "ContactRotationWarning", "ContactPressureWarning"]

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
    """One tetrahedral elastic body: the data ``galerkin.elasticity3d.solve_elasticity_3d`` takes. The contact solves
    of this module take a Mesh3D (P1 tetrahedra); ``galerkin.matched_contact3d`` also a QuadraticMesh3D or CurvedMesh3D.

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
        from .curved_mesh3d import CurvedMesh3D
        from .quadratic_mesh3d import QuadraticMesh3D
        if not isinstance(self.mesh, (Mesh3D, QuadraticMesh3D, CurvedMesh3D)):
            raise ValueError("mesh must be a galerkin.mesh3d.Mesh3D (P1 tetrahedra), or for "
                             "galerkin.matched_contact3d a QuadraticMesh3D or CurvedMesh3D")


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


#: large sliding: a master triangle deeper inside the slave body than this fraction of a slave face's size, at the
#: vertices of its overlap with slave faces away from every active slave node, raises MissedContactWarning (resolved
#: contacts give 0 there: the faces next to a patch are left out)
PENETRATION_FRACTION = 1e-3
#: large sliding: patches no more than one node wide (no node with all its slave-surface neighbours active) that carry
#: more than this share of a pair's force raise CoarseContactWarning
THIN_SHARE = 0.5
#: a body turned by more than this as a whole (rad, the rotation of its volume-weighted mean deformation gradient)
#: raises ContactRotationWarning in the large-sliding solvers: they are linear in the strain, so a turned body is
#: strained spuriously (a wheel sector rolled on a rigid plane: the normal force 1 % off at 0.008 rad on 30 x 6 cells,
#: 0.019 rad on 60 x 12)
ROTATION_LIMIT = 0.005
#: ... and a body whose elements turn by more than this (rad, the volume-weighted 95th percentile of the element
#: rotations), which a bent body does while its mean rotation stays near 0 (a clamped strip pressed by one thickness:
#: 0.146 rad, mean 1.4e-4); the wheel sector pressed 10 mm without rolling has 0.0225 rad
ELEMENT_ROTATION_LIMIT = 0.03


class ContactRotationWarning(UserWarning):
    """A body of a large-sliding solve turned as a whole by more than ROTATION_LIMIT, or whose elements turned by more
    than ELEMENT_ROTATION_LIMIT: the solvers are linear in the strain, so its stress and contact forces are spurious
    (the normal force of a rolled wheel +31 % at 0.1 rad; a clamped strip bent by one thickness about 40 % low)."""


def _coverage_flags(bodies, pairs, displacement, contact):
    """Per pair (index, deepest, thin node count, thin force share, patch sizes, force magnitude) of one solved
    large-sliding step."""
    flags = []
    for index, (pair, surface) in enumerate(zip(pairs, contact)):
        si, stag = pair.slave
        si = int(si)
        mesh = bodies[si].mesh
        xs = np.asarray(mesh.nodes, float) + np.asarray(displacement[si], float)
        faces = np.asarray(mesh.tagged_faces[stag], int)
        if isinstance(pair.master, RigidSurface3D):
            ym = np.asarray(pair.master.nodes, float)
            if pair.master.prescribed_displacement is not None:
                ym = ym + np.asarray(pair.master.prescribed_displacement, float)
            mfaces = np.asarray(pair.master.triangles, int)
        else:
            mi, mtag = pair.master
            mi = int(mi)
            ym = np.asarray(bodies[mi].mesh.nodes, float) + np.asarray(displacement[mi], float)
            mfaces = np.asarray(bodies[mi].mesh.tagged_faces[mtag], int)
        if hasattr(surface, "active"):
            active_nodes = np.asarray(surface.active, int)
        else:                                          # frictional results: state 0 open, 1 stick, 2 slip
            active_nodes = np.asarray(surface.nodes, int)[np.asarray(surface.state) > 0]
        active = np.zeros(len(xs), bool)
        active[active_nodes] = True
        pressure = np.zeros(len(xs))
        pressure[np.asarray(surface.nodes, int)] = np.asarray(surface.contact_pressure, float)
        deepest = _coverage.penetration(xs, faces, ym, mfaces, active)
        thin, share, sizes = _coverage.thin_patches(xs, faces, active, pressure)
        force = float(np.linalg.norm(np.asarray(surface.contact_force, float)))
        flags.append((index, deepest, thin, share, sizes, force))
    return flags


def _warn_coverage(per_step, stacklevel=4):
    """Per pair, as the small-sliding check: MissedContactError when the pair carries no force at any step although a
    master surface lies inside the slave body; otherwise one MissedContactWarning and one CoarseContactWarning per
    pair, naming the pair first ("contact pair <k>, step <s>: ...") and the steps; per_step is a list of
    (step index, flags of that step)."""
    pairs = sorted({flag[0] for _, fl in per_step for flag in fl})
    for i in pairs:
        rows = [(k, flag) for k, fl in per_step for flag in fl if flag[0] == i]
        deep = [(k, flag[1]) for k, flag in rows if flag[1] > PENETRATION_FRACTION]
        thin = [(k, flag[2], flag[3], flag[4]) for k, flag in rows if flag[2] and flag[3] > THIN_SHARE]
        if deep:
            k, d = max(deep, key=lambda t: t[1])
            steps = ", ".join(str(s) for s, _ in deep)
            text = (f"contact pair {i}, step {k}: a master surface lies inside the slave body where no slave node is in "
                    f"contact, {d:.3g} of a slave face's size deep (steps with such an overlap: {steps})")
            if not any(flag[5] > 0 for _, flag in rows):
                raise MissedContactError(f"{text}; no step finds contact. The slave faces are too coarse for this "
                                         "contact: refine the slave surface or make the finer surface the slave")
            warnings.warn(f"{text}: the slave faces are too coarse for this contact and that part of its force is "
                          "missing; refine the slave surface or make the finer surface the slave", MissedContactWarning,
                          stacklevel=stacklevel)
        if thin:
            k, n, share, sizes = max(thin, key=lambda t: t[2])
            warnings.warn(f"contact pair {i}, step {k}: patches no more than one slave node wide ({n} active node(s); "
                          f"patches {sizes}) carry {100 * share:.0f} % of the force (steps: "
                          f"{', '.join(str(t[0]) for t in thin)}): the contact force is not resolved; refine the slave "
                          "surface", CoarseContactWarning, stacklevel=stacklevel)


@dataclass(frozen=True)
class ContactSurface3DResult(ResultSurface):
    """The multipliers of one contact pair, at its slave nodes.

    ``nodes`` are slave-body node indices (those whose support meets a master projection),
    ``coordinates`` their reference positions (m). ``contact_pressure`` (Pa, compressive
    positive) holds the nodal multipliers lambda_j of p_h = sum lambda_j phi_j;
    ``weighted_gap`` is int phi_j g dA (m^3) and ``gap`` = weighted_gap / int phi_j dA (m),
    both after deformation. ``contact_force`` (3,) N is the force the slave body receives from this pair;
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
    master face, master face indices, G0 (3,) = int phi_i g0, W (3,) = int phi_i, the master face of every
    fan triangle, fan triangles in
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
        out.append((f, D, np.array(Ms), np.array(used), G0, W,
                    np.repeat(used, [len(fan) for fan in fans]), np.concatenate(fans), np.concatenate(fan_area)))
    return out


def _corners(xs, faces, normals, master_nodes, mfaces, pieces):
    """The vertices of every clipped piece, over which the linearised gap of a pair is least: slave nodes (V, 3) with their
    shape functions, master nodes (V, 3) with theirs, and slave normals (V, 3)."""
    if not pieces:
        return np.zeros((0, 3), int), np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros((0, 3)), np.zeros((0, 3))
    face = np.repeat([pc[0] for pc in pieces], [3*len(pc[6]) for pc in pieces])
    master = mfaces[np.concatenate([pc[6] for pc in pieces]).repeat(3)]
    phi = np.concatenate([pc[7] for pc in pieces]).reshape(-1, 3)
    slave, normal = faces[face], normals[face]
    # the master point on the slave normal through each vertex: m0 + a (m1 - m0) + b (m2 - m0) = x + g n
    m = master_nodes[master]
    matrix = np.stack([m[:, 1] - m[:, 0], m[:, 2] - m[:, 0], -normal], axis=2)
    a, b, _ = np.linalg.solve(matrix, (np.einsum("vi,vid->vd", phi, xs[slave]) - m[:, 0])[:, :, None])[:, :, 0].T
    return slave, phi, master, np.column_stack([1 - a - b, a, b]), normal


def _least_gap(pr, systems, offsets, u, free, rigid):
    """The least pointwise gap (m) of one pair in the solution ``u``, the approach that the displacements made there,
    its reference position and the facet error there; the largest overlap of the pair in the contact-free solution ``free`` and
    the facet error there."""
    slave, phi, master, psi, normal = pr["corners"]
    xs, xm = systems[pr["si"]]["p"], systems[pr["mi"]]["p"] if rigid is None else rigid.nodes

    def along(master_field, slave_field):
        return np.einsum("vi,vid,vd->v", psi, master_field[master], normal) - np.einsum("vi,vid,vd->v", phi, slave_field[slave], normal)
    def approach(v):
        moved = (v[offsets[pr["mi"]]:offsets[pr["mi"] + 1]].reshape(-1, 3) if rigid is None
                 else np.broadcast_to(rigid.prescribed_displacement, rigid.nodes.shape))
        return 0.0 - along(moved, v[offsets[pr["si"]]:offsets[pr["si"] + 1]].reshape(-1, 3))
    drawn, closing = along(xm, xs), approach(u)
    gap = drawn - closing
    k = int(np.argmin(gap))

    def facets(v):
        return sum(facet_error(points, surface, int(np.flatnonzero((surface == corner).all(axis=1))[0]), side)
                   for points, surface, corner, side in ((xs, pr["faces"], slave[v], normal[v]), (xm, pr["mfaces"], master[v], -normal[v])))
    apart = approach(free) - drawn
    j = int(np.argmax(apart))
    return float(gap[k]), float(closing[k]), phi[k] @ xs[slave[k]], facets(k), float(apart[j]), facets(j)


def _judge(check, index, step, pr, systems, offsets, u, free, active, multiplier):
    """Hands one pair at one step to the shared checks; free: the contact-free solution; active and multiplier are
    those of its kept nodes."""
    faces, keep = pr["faces"], pr["keep"]
    check.add(index, step, nodes=pr["nodes"][keep], active=active, force=multiplier*pr["weight"][keep],
              pressure=multiplier, points=systems[pr["si"]]["p"], facets=faces,
              edges=faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), shortest=pr["shortest"],
              least_gap=lambda: _least_gap(pr, systems, offsets, u, free, pr["rigid"]),
              bodies=[(systems[i]["p"] + u[offsets[i]:offsets[i + 1]].reshape(-1, 3), systems[i]["tets"], surface)
                      for i, surface in ((pr["si"], faces), (pr["mi"], pr["mfaces"])) if i is not None])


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

def _body_system(index, body, check_parts=True):
    mesh = body.mesh
    if not isinstance(mesh, Mesh3D):
        raise ValueError(f"body {index}: mesh must be a galerkin.mesh3d.Mesh3D (P1 tetrahedra); ten-node meshes are "
                         "solved by galerkin.matched_contact3d")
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
    if check_parts:
        try:
            _elasticity3d.refuse_free_parts(mesh, prescribed)
        except ValueError as exc:
            raise ValueError(f"body {index}: {exc}; contact and friction do not count as supports") from None
    fixed = np.fromiter(prescribed, dtype=int, count=len(prescribed))
    values = np.fromiter(prescribed.values(), dtype=float, count=len(prescribed))
    order = np.argsort(fixed)
    young = _elasticity3d.elastic_moduli(mesh, body.youngs_modulus, body.poisson_ratio)[0]
    return dict(p=np.asarray(mesh.nodes, float), tets=mesh.tets, gradients=gradients, shear=shear, lame=lame, k=k,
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
                corners=_corners(systems[si]["p"], faces, normals, mnodes, mfaces, pieces),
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
    for f, D, Ms, used, G0, W, *_ in pr["pieces"]:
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
                self.lu = splu(self.Kff, permc_spec="MMD_AT_PLUS_A")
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
    settle within 50 iterations or revisits an earlier set, MissedContactError (a ValueError) when a
    pair carries no force although the load presses its surfaces into each other between the slave
    nodes (a MissedContactWarning for other overlaps without force), and ValueError for a body not held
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
    check, start, without = PatchCheck(len(pairs)), 0, u.copy()
    without[free] = u0
    for index, pr in enumerate(pairs):
        part = slice(start, start + int(pr["keep"].sum()))
        _judge(check, index, 0, pr, systems, offsets, u, without, active[part], lam[part])
        start = part.stop
    check.report(path=False)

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
        force = pair_force(so, sizes[si], 3, (pr["B"][keep], lam_p))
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


# ----------------------------------------------------------------------------- Coulomb friction

#: a frictional step has converged when its sets repeat and the residual of the complementarity functions is at
#: most this fraction of the largest multiplier
NEWTON_TOLERANCE = 1e-12
#: smallest step of the backtracking line search of a frictional Newton iteration
LINE_SEARCH_FLOOR = 2.0 ** -8


@dataclass(frozen=True)
class ContactLoadStep3D:
    """One load step of a frictional solve: the bodies and contact pairs at that step.

    Every step has the same meshes, materials, prescribed DOFs, pair structure and rigid
    surface nodes and triangles; the prescribed displacements, loads and rigid translations
    may change.
    """
    bodies: Any
    contact_pairs: Any


@dataclass(frozen=True)
class FrictionalContactSurface3DResult(ResultSurface):
    """The multipliers of one contact pair at one load step, at its slave nodes.

    As ContactSurface3DResult, plus: ``normal`` (n, 3), the nodal unit normal (outward from
    the slave); ``tangential_traction`` (n, 3) Pa, the nodal tangential multiplier as a vector
    tangent to ``normal`` (the friction traction on the slave body is sum lambda_T,j phi_j);
    ``weighted_slip_increment`` (n, 3) m^3 and ``slip_increment`` (n, 3) m, the slave's
    tangential motion relative to the master in this step (divided by int phi_j dA for the
    second); ``slip`` (n, 3) m, its sum over the steps so far; ``state``: 0 open, 1 stick,
    2 slip; ``stick_area`` (m^2), the sum of int phi_j dA over the sticking nodes.
    """
    UNITS = MappingProxyType({"coordinates": "m", "normal": "1", "contact_pressure": "Pa",
                              "tangential_traction": "Pa", "weighted_gap": "m^3", "gap": "m",
                              "weighted_slip_increment": "m^3", "slip_increment": "m", "slip": "m",
                              "contact_force": "N", "contact_area": "m^2", "stick_area": "m^2"})
    BASIS = "3d"

    nodes: np.ndarray
    coordinates: np.ndarray
    normal: np.ndarray
    contact_pressure: np.ndarray
    tangential_traction: np.ndarray
    weighted_gap: np.ndarray
    gap: np.ndarray
    weighted_slip_increment: np.ndarray
    slip_increment: np.ndarray
    slip: np.ndarray
    state: np.ndarray
    contact_force: np.ndarray
    contact_area: float
    stick_area: float


@dataclass(frozen=True)
class FrictionalContactStep3DResult(ResultSurface):
    """One load step: the fields of FrictionlessContact3DResult with FrictionalContactSurface3DResult
    pairs; ``active_set_history`` holds per iteration, per pair, the (active, stick, slip) slave nodes."""
    UNITS = FrictionlessContact3DResult.UNITS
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


@dataclass(frozen=True)
class FrictionalContact3DResult(ResultSurface):
    """The load steps of a frictional solve (``steps``), the friction coefficient of each pair and
    the linear solver."""
    UNITS = MappingProxyType({"friction_coefficient": "1"})
    BASIS = "3d"

    steps: tuple
    friction_coefficient: tuple
    linear_solver: str


def _frames(pr):
    """Nodal unit normals (n, 3) and tangent bases (n, 2, 3) of one pair, in the rows of _assemble_pair.

    The normal of node j is the sum over its paired faces of (int phi_j over the face's pieces) n_face,
    normalised; t1 is the projection of the coordinate axis least aligned with it, t2 = n x t1.
    """
    row = {int(v): r for r, v in enumerate(pr["nodes"])}
    normal = np.zeros((len(row), 3))
    for f, _D, _Ms, _used, _G0, W, *_ in pr["pieces"]:
        r = [row[int(v)] for v in pr["faces"][f]]
        normal[r] += W[:, None] * pr["normals"][f]
    length = np.linalg.norm(normal, axis=1)
    normal = normal / np.where(length > 0, length, 1.0)[:, None]
    axis = np.eye(3)[np.argmin(np.abs(normal), axis=1)]
    t1 = axis - np.sum(axis * normal, axis=1)[:, None] * normal
    t1 /= np.linalg.norm(t1, axis=1)[:, None]
    return normal, np.stack([t1, np.cross(normal, t1)], axis=1)


def _assemble_tangential(pr, offsets, size, tangents):
    """Tangential coupling B_T (rows 2 r + alpha for the rows r of _assemble_pair) and the rigid offset T0.

    (B_T u)_(j, alpha) + T0_(j, alpha) = int phi_j (u_slave - u_master) . t_alpha,j dA.
    """
    row = {int(v): r for r, v in enumerate(pr["nodes"])}
    t0 = np.zeros(2 * len(row))
    rows, cols, vals = [], [], []
    so = offsets[pr["si"]]
    mo = None if pr["mi"] is None else offsets[pr["mi"]]
    shift = None if pr["rigid"] is None else pr["rigid"].prescribed_displacement
    for f, D, Ms, used, _G0, W, *_ in pr["pieces"]:
        tri = pr["faces"][f]
        r = np.array([row[int(v)] for v in tri])
        for alpha in range(2):
            t = tangents[r, alpha]                                       # (3 slave rows, 3 components)
            rr = 2 * r + alpha
            if shift is not None:
                t0[rr] -= W * (t @ shift)
            for c in range(3):
                rows.append(np.repeat(rr, 3))
                cols.append(np.tile(so + 3 * tri + c, 3))
                vals.append((D * t[:, c][:, None]).ravel())
                if mo is not None:
                    mnodes = pr["mfaces"][used]
                    rows.append(np.repeat(rr, 3 * len(used)))
                    cols.append(np.tile((mo + 3 * mnodes + c).ravel(), 3))
                    vals.append(-(Ms.transpose(1, 0, 2) * t[:, c][:, None, None]).reshape(3, -1).ravel())
    if rows:
        B = sp.csr_array((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                         shape=(2 * len(row), size))
    else:
        B = sp.csr_array((0, size))
    return B, t0


def _friction_coefficients(value, count):
    refuse_text("friction_coefficient", value)
    _no_live("friction_coefficient", value)
    mu = real_array(value, "friction_coefficient")
    if mu.shape == ():
        mu = np.full(count, float(mu))
    if mu.shape != (count,) or not np.all(np.isfinite(mu)) or np.any(mu < 0):
        raise ValueError("friction_coefficient must be a scalar or one value per contact pair, each finite and >= 0")
    return mu


def _same_master(index, k, pair, first):
    """Refuse a step's pair whose slave, master body or rigid surface differs from step 0."""
    if not isinstance(pair, ContactPair3D):
        raise ValueError(f"step {index}: contact pair {k} must be a ContactPair3D")
    a, b = first["pair"], pair
    same = tuple(a.slave) == tuple(b.slave) if not isinstance(b.slave, RigidSurface3D) else False
    if isinstance(a.master, RigidSurface3D):
        same = same and isinstance(b.master, RigidSurface3D) and np.array_equal(a.master.nodes, b.master.nodes) \
            and np.array_equal(a.master.triangles, b.master.triangles)
    else:
        same = same and not isinstance(b.master, RigidSurface3D) and tuple(a.master) == tuple(b.master)
    if not same:
        raise ValueError(f"step {index}: contact pairs must have the structure of step 0")


def _step_system(index, step, first):
    """Bodies' systems and pair data of one load step (the mortar pieces of step 0 are reused)."""
    if not isinstance(step, ContactLoadStep3D):
        raise ValueError(f"step {index}: must be a ContactLoadStep3D")
    bodies, contact_pairs = tuple(step.bodies), tuple(step.contact_pairs)
    if not bodies or not all(isinstance(b, ElasticBody3D) for b in bodies):
        raise ValueError(f"step {index}: bodies must be a non-empty sequence of ElasticBody3D")
    if not contact_pairs:
        raise ValueError(f"step {index}: contact_pairs must name at least one ContactPair3D")
    # the meshes and held components of a later step are checked against those of step 0 below
    systems = [_body_system(i, b, check_parts=first is None) for i, b in enumerate(bodies)]
    sizes = [3 * len(s["p"]) for s in systems]
    offsets = np.concatenate([[0], np.cumsum(sizes)]).astype(int)
    size = int(offsets[-1])
    if first is not None:
        if len(systems) != len(first["systems"]) or len(contact_pairs) != len(first["pairs"]):
            raise ValueError(f"step {index}: the number of bodies or contact pairs differs from step 0")
        for a, b, body_a, body_b in zip(first["systems"], systems, first["bodies"], bodies):
            if (not np.array_equal(a["p"], b["p"]) or not np.array_equal(body_a.mesh.tets, body_b.mesh.tets)
                    or not np.array_equal(a["shear"], b["shear"]) or not np.array_equal(a["lame"], b["lame"])
                    or not np.array_equal(a["fixed"], b["fixed"])):
                raise ValueError(f"step {index}: meshes, materials and prescribed DOFs must be those of step 0")
    pairs = []
    for k, pair in enumerate(contact_pairs):
        if first is None:
            pr = _pair(k, pair, bodies, systems)
            pr["pair"] = pair
            nodes, keep, g0, weight, B = _assemble_pair(pr, offsets, size)
            pr.update(nodes=nodes, keep=keep, g0=g0, weight=weight, B=B)
            normal, tangents = _frames(pr)
            pr.update(normal=normal, tangents=tangents)
        else:
            _same_master(index, k, pair, first["pairs"][k])
            pr = dict(first["pairs"][k], pair=pair, rigid=pair.master if first["pairs"][k]["mi"] is None else None)
            pr["g0"] = _assemble_pair(pr, offsets, size)[2]
        pr["BT"], pr["T0"] = _assemble_tangential(pr, offsets, size, pr["tangents"])
        pairs.append(pr)
    return dict(bodies=bodies, systems=systems, sizes=sizes, offsets=offsets, size=size, pairs=pairs)


def solve_frictional_contact_3d(steps, *, friction_coefficient, linear_solver="direct"):
    """Solve small-strain Coulomb frictional contact of P1 tetrahedral elastic bodies over load steps.

    steps: a sequence of ContactLoadStep3D (the load path; slip is measured from the previous step's
    converged state, zero before the first). friction_coefficient: a scalar >= 0 or one value per
    contact pair. linear_solver: "direct" or "amg", as in solve_frictionless_contact_3d. Returns a
    FrictionalContact3DResult. Raises ContactConvergenceError when a step's Newton iteration (active,
    stick and slip sets and multipliers) does not settle within 50 iterations, MissedContactError when a
    pair overlaps under the load without a force at any step (MissedContactWarning when some step finds
    contact), and ValueError for a
    body not held against rigid motion by its own prescribed_displacement or for steps whose meshes,
    materials, prescribed DOFs or pairs differ.
    """
    if not (isinstance(linear_solver, str) and linear_solver in LINEAR_SOLVERS):
        raise ValueError('linear_solver must be "direct" or "amg"')
    if linear_solver == "amg":
        from . import _amg
        _amg.require('linear_solver="amg"')
    steps = tuple(steps)
    if not steps:
        raise ValueError("steps must hold at least one ContactLoadStep3D")
    first = _step_system(0, steps[0], None)
    data = [first] + [_step_system(i, s, first) for i, s in enumerate(steps[1:], 1)]
    pairs = first["pairs"]
    mu_pair = _friction_coefficients(friction_coefficient, len(pairs))
    systems, size, offsets = first["systems"], first["size"], first["offsets"]
    K = sp.block_diag([s["k"] for s in systems], format="csr")
    fixed = np.concatenate([s["fixed"] + o for s, o in zip(systems, offsets[:-1])]).astype(int)
    free = np.setdiff1d(np.arange(size), fixed)
    keep = [pr["keep"] for pr in pairs]
    keep2 = [np.repeat(k, 2) for k in keep]
    BN = sp.vstack([pr["B"][k] for pr, k in zip(pairs, keep)], format="csr")
    BT = sp.vstack([pr["BT"][k] for pr, k in zip(pairs, keep2)], format="csr")
    weight = np.concatenate([pr["weight"][k] for pr, k in zip(pairs, keep)])
    tangents = np.concatenate([pr["tangents"][k] for pr, k in zip(pairs, keep)])
    mu = np.concatenate([np.full(int(k.sum()), v) for k, v in zip(keep, mu_pair)])
    m = len(weight)
    # the complementarity constant, one value per contact node: the E of its pair's softer body / shortest slave edge
    # of all pairs, divided by the largest int phi_j dA because the gaps and slips are weighted (m^3) while the
    # multipliers are tractions (Pa); one E for all pairs (the stiffest body's) did not settle at a ratio of 1e4
    shortest, largest = min(pr["shortest"] for pr in pairs), (weight.max() if m else 1.0)
    cf = np.concatenate([np.full(int(k.sum()), _pair_modulus(pr, systems) / shortest / largest)
                         for pr, k in zip(pairs, keep)])
    solver = _Solver(K, free, fixed, np.concatenate([s["p"] for s in systems]), linear_solver)
    BNf, BNd, BTf, BTd = BN[:, free].tocsc(), BN[:, fixed], BT[:, free].tocsc(), BT[:, fixed]
    cache = {}

    def column(kind, j):
        if (kind, j) not in cache:
            B = BNf if kind == "n" else BTf
            cache[kind, j] = solver.solve(B[[j], :].toarray().ravel())
        return cache[kind, j]

    s_prev = np.zeros((m, 2))                   # weighted relative tangential displacement of the previous step
    slip_total = np.zeros((m, 3))
    lam_n, lam_t = np.zeros(m), np.zeros((m, 2))
    u_contact = np.zeros(len(free))             # K_ff^-1 (B_N^T lambda_N + B_T^T lambda_T) of the current multipliers

    def evaluate(lam_n, lam_t, gap, dslip):
        """Sets, trial values and the residual of the complementarity functions at one iterate.

        C_N = lambda_N - max(0, lambda_N - c g); C_T = lambda_T - (projection of lambda_T - c ds onto the disk
        of radius mu max(0, lambda_N - c g)), with c = cf. Returns (active, stick, trial, merit, residual, scale).
        """
        active = lam_n - cf * gap > 0
        radius = np.maximum(mu * (lam_n - cf * gap), 0.0)
        trial = lam_t - cf[:, None] * dslip
        length = np.linalg.norm(trial, axis=1)
        stick = active & (length < radius)
        shrink = np.where(length > radius, radius / np.where(length > 0, length, 1.0), 1.0)
        res_n = lam_n - np.maximum(lam_n - cf * gap, 0.0)
        res_t = lam_t - shrink[:, None] * trial
        scale = max(float(np.abs(lam_n).max(initial=0.0)), float(np.abs(lam_t).max(initial=0.0)),
                    np.finfo(float).tiny)
        merit = float(np.sqrt(np.sum(res_n ** 2) + np.sum(res_t ** 2)))
        residual = max(float(np.abs(res_n).max(initial=0.0)), float(np.abs(res_t).max(initial=0.0)))
        return active, stick, trial, merit, residual, scale

    state = None
    results = []
    bounds = np.concatenate([[0], np.cumsum([int(k.sum()) for k in keep])])
    check = PatchCheck(len(pairs))
    for index, d in enumerate(data):
        f = np.concatenate([s["load"] for s in d["systems"]])
        values = np.concatenate([s["values"] for s in d["systems"]])
        G0 = np.concatenate([pr["g0"][k] for pr, k in zip(d["pairs"], keep)])
        T0 = np.concatenate([pr["T0"][k] for pr, k in zip(d["pairs"], keep2)])
        u0 = solver.solve(f[free] - K[free][:, fixed] @ values)
        gap0 = G0 + BNd @ values + BNf @ u0
        slip0 = (T0 + BTd @ values + BTf @ u0).reshape(m, 2) - s_prev     # slip increment of the contact-free solution
        gap, dslip = gap0 + BNf @ u_contact, slip0 + (BTf @ u_contact).reshape(m, 2)
        _, _, trial, merit, _, _ = evaluate(lam_n, lam_t, gap, dslip)
        if state is None:
            active, stick = G0 <= 0, G0 <= 0
        else:
            active, stick = state
        history = []
        for iteration in range(1, MAX_ITERATIONS + 1):
            stick = active & stick
            slipping = active & ~stick
            history.append((active.copy(), stick.copy(), slipping.copy()))
            idx = np.flatnonzero(active)
            new_n, new_t = np.zeros(m), np.zeros((m, 2))
            new_u = np.zeros(len(free))
            if len(idx):
                na = len(idx)
                Y = np.column_stack([column("n", int(j)) for j in idx]
                                    + [column("t", 2 * int(j) + a) for j in idx for a in (0, 1)])
                WN, WT = BNf @ Y, BTf @ Y
                A = np.zeros((3 * na, 3 * na))
                rhs = np.zeros(3 * na)
                A[:na] = WN[idx]
                rhs[:na] = -gap0[idx]
                for p, j in enumerate(idx):
                    r = slice(na + 2 * p, na + 2 * p + 2)
                    wt = WT[2 * j:2 * j + 2]
                    if stick[j]:
                        A[r] = wt
                        rhs[r] = -slip0[j]
                        continue
                    t = trial[j]
                    size_t = float(np.linalg.norm(t))
                    if size_t > 0:
                        dvec = t / size_t
                        a = min(1.0, mu[j] * max(lam_n[j], 0.0) / size_t)
                    else:
                        dvec, a = np.zeros(2), 0.0
                    proj = np.eye(2) - np.outer(dvec, dvec)
                    A[r] = a * cf[j] * proj @ wt
                    A[r, r] += np.eye(2) - a * proj
                    A[r, p] -= mu[j] * dvec
                    rhs[r] = -a * cf[j] * proj @ slip0[j]
                    if size_t > 0:
                        # the same two equations along d and across it: near a = 1 the (t1, t2) rows are both
                        # nearly parallel to d, and the across-d information would be lost to rounding
                        turn = np.array([dvec, [-dvec[1], dvec[0]]])
                        A[r] = turn @ A[r]
                        rhs[r] = turn @ rhs[r]
                rows = np.abs(A).max(axis=1)                        # equilibrate: normal rows ~ compliance,
                rows = 1.0 / np.where(rows > 0, rows, 1.0)          # slip rows ~ 1
                try:
                    x = sla.solve(A * rows[:, None], rhs * rows)
                except (sla.LinAlgError, ValueError) as exc:
                    raise ValueError("singular active-set system: redundant contact constraints") from exc
                new_n[idx] = x[:na]
                new_t[idx] = x[na:].reshape(na, 2)
                new_u = Y @ x
            # backtracking on the residual norm: every quantity is affine in the multipliers, so a damped iterate
            # is the same convex combination of the old and the new multipliers, displacements, gaps and slips
            # (when no step down to LINE_SEARCH_FLOOR decreases it, the full step is taken: a watchdog, not a floor step)

            def damped(theta):
                cand = (lam_n + theta * (new_n - lam_n), lam_t + theta * (new_t - lam_t),
                        u_contact + theta * (new_u - u_contact))
                cand_gap, cand_slip = gap0 + BNf @ cand[2], slip0 + (BTf @ cand[2]).reshape(m, 2)
                return cand + (cand_gap, cand_slip), evaluate(cand[0], cand[1], cand_gap, cand_slip)

            theta = 1.0
            candidate, result = damped(theta)
            while result[3] > (1 - 1e-4 * theta) * merit:
                theta /= 2
                if theta < LINE_SEARCH_FLOOR:
                    theta = 1.0
                    candidate, result = damped(theta)
                    break
                candidate, result = damped(theta)
            cand_n, cand_t, cand_u, cand_gap, cand_slip = candidate
            new_active, new_stick, trial, merit, residual, scale = result
            lam_n, lam_t, u_contact, gap, dslip = cand_n, cand_t, cand_u, cand_gap, cand_slip
            settled = np.array_equal(new_active, active) and np.array_equal(new_stick, stick)
            if settled and residual <= NEWTON_TOLERANCE * scale:
                history.append(history[-1])                         # the confirming repeat
                break
            active, stick = new_active, new_stick
        else:
            raise ContactConvergenceError(f"step {index}: the frictional Newton iteration did not settle within "
                                          f"{MAX_ITERATIONS} iterations", _friction_history(pairs, keep, history))
        u = np.zeros(size)
        u[fixed] = values
        u[free] = u0 + u_contact
        contact_force = BN.T @ lam_n + BT.T @ lam_t.ravel()
        residual = K @ u - f - contact_force
        scale = max(np.linalg.norm(abs(K) @ abs(u) + abs(f) + abs(contact_force), np.inf), np.finfo(float).tiny)
        if not np.all(np.isfinite(u)) or np.linalg.norm(residual[free], np.inf) > 1e-9 * scale:
            raise ValueError(f"step {index}: frictional contact solve failed its free-DOF residual tolerance")
        reaction = np.zeros(size)
        reaction[fixed] = residual[fixed]
        without = u.copy()
        without[free] = u0
        for k, pr in enumerate(d["pairs"]):
            part = slice(bounds[k], bounds[k + 1])
            _judge(check, k, index, pr, d["systems"], offsets, u, without, active[part], lam_n[part])
        dslip3 = np.einsum("ja,jac->jc", dslip, tangents)
        slip_total = slip_total + dslip3 / weight[:, None]
        codes = np.where(active, np.where(stick, 1, 2), 0)
        results.append(_friction_step_result(d, keep, u, lam_n, lam_t, np.einsum("ja,jac->jc", lam_t, tangents), gap,
                                             dslip3, slip_total, codes, weight, f, reaction, contact_force,
                                             history, iteration))
        s_prev = s_prev + dslip
        state = (active, stick)
    check.report()
    return FrictionalContact3DResult(tuple(results), tuple(float(v) for v in mu_pair), linear_solver)


def _friction_step_result(d, keep, u, lam_n, lam_t, traction, gap, dslip, slip_total, codes, weight, f, reaction,
                          contact_force, history, iterations):
    surfaces, start = [], 0
    for pr, k in zip(d["pairs"], keep):
        count = int(k.sum())
        sl = slice(start, start + count)
        start += count
        nodes = pr["nodes"][k]
        pressure = np.zeros(len(pr["nodes"]))
        pressure[k] = lam_n[sl]
        by_node = dict(zip(pr["nodes"].tolist(), pressure))
        area = 0.0
        for fidx, *_, fans, fan_area in pr["pieces"]:
            corner = np.array([by_node[int(v)] for v in pr["faces"][fidx]])
            if corner.max() <= 0:
                continue
            for bary, ar in zip(fans, fan_area):
                area += _positive_area(bary @ corner, ar)
        si, so, n = pr["si"], d["offsets"][pr["si"]], d["sizes"][pr["si"]]
        force = pair_force(so, n, 3, (pr["B"][k], lam_n[sl]), (pr["BT"][np.repeat(k, 2)], lam_t[sl].ravel()))
        w = weight[sl]
        surfaces.append(FrictionalContactSurface3DResult(
            nodes, d["systems"][si]["p"][nodes], pr["normal"][k], lam_n[sl], traction[sl], gap[sl], gap[sl] / w,
            dslip[sl], dslip[sl] / w[:, None], slip_total[sl].copy(), codes[sl].astype(np.int8), force, float(area),
            float(w[codes[sl] == 1].sum())))
    disp, strain, stress, applied, react, cforce = [], [], [], [], [], []
    for s, body, o, n in zip(d["systems"], d["bodies"], d["offsets"][:-1], d["sizes"]):
        ub = u[o:o + n].reshape(-1, 3)
        eps, sig = _elasticity3d.strain_stress(body.mesh, ub, s["gradients"], s["shear"], s["lame"])
        disp.append(ub)
        strain.append(eps)
        stress.append(sig)
        applied.append(f[o:o + n].reshape(-1, 3))
        react.append(reaction[o:o + n].reshape(-1, 3))
        cforce.append(contact_force[o:o + n].reshape(-1, 3))
    comp = float(np.max(np.abs(lam_n * gap), initial=0.))
    return FrictionalContactStep3DResult(tuple(disp), tuple(strain), tuple(stress), tuple(applied), tuple(react),
                                         tuple(cforce), tuple(surfaces), _friction_history(d["pairs"], keep, history),
                                         iterations, comp)


def _friction_history(pairs, keep, history):
    """Per iteration, per pair, the (active, stick, slip) slave node indices."""
    bounds, start = [], 0
    for pr, k in zip(pairs, keep):
        count = int(k.sum())
        bounds.append((start, start + count, pr["nodes"][k]))
        start += count
    return tuple(tuple(tuple(tuple(int(v) for v in nodes[part[a:b]]) for part in sets) for a, b, nodes in bounds)
                 for sets in history)


# ----------------------------------------------------------------------------- large sliding (current configuration)

#: an active node whose trial tangential value lies within this fraction of the Coulomb bound keeps its previous
#: stick/slip state (the tie rule of the 2D large-sliding solver, with a band that covers the round-off of c g_T
#: after a common translation in 3D)
LARGE_TIE_TOLERANCE = 1e-9
#: the largest round-off floor at which a step may stop (with a last update at most this fraction of its scale)
FLOOR_LIMIT = 1e-9
#: the same active set with a new clip topology in this many consecutive iterations fixes the clip topology for the
#: rest of the step; its solution is accepted when the residual on the topology clipped again at it is at most
#: TOPOLOGY_CHECK_FACTOR times NEWTON_TOLERANCE (blocks with coinciding mesh lines: 1.0e4, the solution within
#: 2.5e-9 of that of the blocks offset by 1e-12 or 1e-9 m)
TOPOLOGY_CYCLE = 3
#: ... once the residual is at most this (the blocks with coinciding mesh lines cycle from 1.4e-8 down; a cap pressed
#: into a block changes its topology while the residual is still 0.2)
TOPOLOGY_FREEZE_RESIDUAL = 1e-6
TOPOLOGY_CHECK_FACTOR = 1e5
#: a slave node whose mortar weight int phi_j dA is at most this fraction of the largest is held inactive
WEIGHT_FLOOR = 1e-12
#: the per-node scale of a tangential residual: its own round-off at most NODE_FLOOR of it, and at least
#: NODE_SCALE_FRACTION of the largest multiplier (the gain over the single scale is at most 1 / NODE_SCALE_FRACTION)
NODE_FLOOR = 1e-10
NODE_SCALE_FRACTION = 1e-3


@dataclass(frozen=True)
class LargeSlidingContactStep3DResult(ResultSurface):
    """One load step of a large-sliding solve: the fields of FrictionlessContact3DResult (the contact surfaces are
    ContactSurface3DResult at the final current geometry, their coordinates the slave nodes' reference positions;
    add the displacement for the current ones; the nodes are those whose weight int phi_j dA exceeds
    WEIGHT_FLOOR of the largest), plus the Newton history of the step: ``residual_history`` (the scaled residual at
    each iterate, starting with the predictor), ``step_lengths`` (the line-search step of each iteration),
    ``topology_changes`` (per iteration, whether the clip topology of the contact surfaces changed) and
    ``residual_floor`` (the round-off floor of the scaled residual at the final iterate; a step stops when its
    sets repeat and the residual is at most max(NEWTON_TOLERANCE, residual_floor)) and ``stopped_at_floor``
    (whether it stopped above NEWTON_TOLERANCE, at the floor: accepted only for a floor at most FLOOR_LIMIT and a
    last update at most FLOOR_LIMIT of the deformation and multiplier scales) and ``frozen_topology_steps`` (the
    iterations whose line search, failing on the current geometry near the floor, succeeded with the clip topology
    of the iterate held fixed) and ``fixed_topology`` (whether the step reached the iteration cap and was solved again
    with its clip topology fixed once it cycled, accepted with a residual on the topology clipped again at it of at most
    TOPOLOGY_CHECK_FACTOR times NEWTON_TOLERANCE instead of NEWTON_TOLERANCE)."""
    UNITS = MappingProxyType({**FrictionlessContact3DResult.UNITS, "residual_history": "1", "step_lengths": "1",
                              "residual_floor": "1"})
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
    residual_history: tuple
    step_lengths: tuple
    topology_changes: tuple
    residual_floor: float
    stopped_at_floor: bool
    frozen_topology_steps: int
    fixed_topology: bool


@dataclass(frozen=True)
class LargeSlidingContact3DResult(ResultSurface):
    """The load steps of a large-sliding frictionless solve (``steps``) and the linear solver."""
    UNITS = MappingProxyType({})
    BASIS = "3d"

    steps: tuple
    linear_solver: str


@dataclass(frozen=True)
class LargeSlidingFrictionalContactStep3DResult(ResultSurface):
    """One load step of a large-sliding frictional solve: the fields of FrictionalContactStep3DResult (the contact
    surfaces are FrictionalContactSurface3DResult at the final current geometry, coordinates as in
    LargeSlidingContactStep3DResult; ``normal`` the current nodal normal; the slip increment is the objective mortar
    slip measured from the previous step's converged positions, the reference configuration before the first step),
    plus the Newton history fields of LargeSlidingContactStep3DResult."""
    UNITS = MappingProxyType({**FrictionalContactStep3DResult.UNITS, "residual_history": "1", "step_lengths": "1",
                              "residual_floor": "1"})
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
    residual_history: tuple
    step_lengths: tuple
    topology_changes: tuple
    residual_floor: float
    stopped_at_floor: bool
    frozen_topology_steps: int
    fixed_topology: bool


@dataclass(frozen=True)
class LargeSlidingFrictionalContact3DResult(ResultSurface):
    """The load steps of a large-sliding frictional solve (``steps``), the friction coefficient of each pair and
    the linear solver."""
    UNITS = MappingProxyType({"friction_coefficient": "1"})
    BASIS = "3d"

    steps: tuple
    friction_coefficient: tuple
    linear_solver: str


def _pair_modulus(pr, systems):
    """The Young's modulus that scales a pair's complementarity function: the smaller of its two bodies' largest
    moduli, the slave body's for a rigid master (each body's largest over its regions: a soft layer on a stiff body's
    contact face is not seen)."""
    e = systems[pr["si"]]["e_max"]
    return e if pr["mi"] is None else min(e, systems[pr["mi"]]["e_max"])


def _large_pair(index, pair, bodies, systems):
    """The fixed data of one pair for the large-sliding solvers (no reference-configuration pairing)."""
    if not isinstance(pair, ContactPair3D):
        raise ValueError(f"contact pair {index}: must be a ContactPair3D")
    try:
        si, stag = pair.slave
        si = int(si)
    except (TypeError, ValueError):
        raise ValueError(f"contact pair {index}: slave must be (body index, tagged_faces tag)") from None
    if not 0 <= si < len(bodies):
        raise ValueError(f"contact pair {index}: slave body index out of range")
    faces, _ = _surface(bodies[si].mesh, stag, f"contact pair {index} slave")
    if isinstance(pair.master, RigidSurface3D):
        mi, mfaces = None, pair.master.triangles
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
    p = systems[si]["p"]
    nodes = np.unique(faces)
    row = -np.ones(len(p), dtype=int)
    row[nodes] = np.arange(len(nodes))
    edges = p[faces][:, [1, 2, 0]] - p[faces]
    area = 0.5 * np.linalg.norm(np.cross(p[faces][:, 1] - p[faces][:, 0], p[faces][:, 2] - p[faces][:, 0]), axis=1)
    full = np.zeros(len(nodes))
    np.add.at(full, row[faces].ravel(), np.repeat(area / 3.0, 3))
    ring, inc_rows, inc_faces, loc = _geo.rings(faces, nodes)
    return dict(si=si, mi=mi, faces=faces, mfaces=np.asarray(mfaces, dtype=int), nodes=nodes, row=row,
                shortest=float(np.linalg.norm(edges, axis=2).min()), full_weight=full, ring=ring,
                inc_rows=inc_rows, inc_faces=inc_faces, loc=loc)


def _large_steps(steps):
    """Systems of every step, checked against step 0 (meshes, materials, prescribed DOFs, pair structure)."""
    steps = tuple(steps)
    if not steps:
        raise ValueError("steps must hold at least one ContactLoadStep3D")
    data, first = [], None
    for index, step in enumerate(steps):
        if not isinstance(step, ContactLoadStep3D):
            raise ValueError(f"step {index}: must be a ContactLoadStep3D")
        bodies, contact_pairs = tuple(step.bodies), tuple(step.contact_pairs)
        if not bodies or not all(isinstance(b, ElasticBody3D) for b in bodies):
            raise ValueError(f"step {index}: bodies must be a non-empty sequence of ElasticBody3D")
        if not contact_pairs:
            raise ValueError(f"step {index}: contact_pairs must name at least one ContactPair3D")
        systems = [_body_system(i, b) for i, b in enumerate(bodies)]
        sizes = [3 * len(s["p"]) for s in systems]
        offsets = np.concatenate([[0], np.cumsum(sizes)]).astype(int)
        if first is None:
            pairs = [_large_pair(k, pr, bodies, systems) for k, pr in enumerate(contact_pairs)]
        else:
            if len(systems) != len(first["systems"]) or len(contact_pairs) != len(first["pairs"]):
                raise ValueError(f"step {index}: the number of bodies or contact pairs differs from step 0")
            for a, b, body_a, body_b in zip(first["systems"], systems, first["bodies"], bodies):
                if (not np.array_equal(a["p"], b["p"]) or not np.array_equal(body_a.mesh.tets, body_b.mesh.tets)
                        or not np.array_equal(a["shear"], b["shear"]) or not np.array_equal(a["lame"], b["lame"])
                        or not np.array_equal(a["fixed"], b["fixed"])):
                    raise ValueError(f"step {index}: meshes, materials and prescribed DOFs must be those of step 0")
            for k, pair in enumerate(contact_pairs):
                _same_master(index, k, pair, dict(pair=first["contact_pairs"][k]))
            pairs = first["pairs"]
            # the same meshes and materials give the same stiffness and element gradients: keep one copy (at about
            # 1e5 DOFs each step's copy is about 0.1 GB)
            for s, s0 in zip(systems, first["systems"]):
                s["k"], s["gradients"] = s0["k"], s0["gradients"]
        rigid = [pr.master if isinstance(pr.master, RigidSurface3D) else None for pr in contact_pairs]
        d = dict(bodies=bodies, contact_pairs=contact_pairs, systems=systems, sizes=sizes, offsets=offsets,
                 size=int(offsets[-1]), pairs=pairs, rigid=rigid)
        if first is None:
            first = d
        data.append(d)
    return data


def _split(u):
    """An iterate as (base, increment): a (base, increment) pair as given, or an array with a zero increment."""
    if isinstance(u, tuple):
        return u
    return u, np.zeros_like(u)


def _joined(u):
    base, delta = _split(u)
    return base + delta


class _LargeSliding:
    """The semismooth Newton iteration of one large-sliding solve (frictionless when mu is None)."""

    def __init__(self, data, mu):
        first = data[0]
        self.data, self.mu_pair = data, mu
        self.frictional = mu is not None
        self.pairs = first["pairs"]
        self.systems = first["systems"]
        self.offsets, self.size = first["offsets"], first["size"]
        self.K = sp.block_diag([s["k"] for s in self.systems], format="csr")
        self.fixed = np.concatenate([s["fixed"] + o for s, o in zip(self.systems, self.offsets[:-1])]).astype(int)
        self.free = np.setdiff1d(np.arange(self.size), self.fixed)
        self.p = np.concatenate([s["p"] for s in self.systems])
        self.Kff = self.K[self.free][:, self.free].tocsc()
        try:
            self.lu = splu(self.Kff, permc_spec="MMD_AT_PLUS_A")
        except RuntimeError as exc:
            raise ValueError("singular stiffness: a body is not held against rigid motion by its "
                             "prescribed_displacement (contact-only support is not supported)") from exc
        counts = [len(pr["nodes"]) for pr in self.pairs]
        self.starts = np.concatenate([[0], np.cumsum(counts)]).astype(int)
        self.m = int(self.starts[-1])
        self.mu = (np.concatenate([np.full(c, v) for c, v in zip(counts, mu)]) if self.frictional
                   else np.zeros(self.m))
        full = np.concatenate([pr["full_weight"] for pr in self.pairs])
        # complementarity constant, one value per slave node: the E of its pair's softer body (_pair_modulus) /
        # shortest slave edge of all pairs / largest int phi_j dA, the largest weight taken as the largest full nodal
        # area of the reference slave surfaces. One E for all pairs (the stiffest body's) made the line search cycle
        # when one body was far stiffer than the other (1e4: no row settled); the floors use the largest value
        self._cache = {}
        self.abs_K = None
        self._cols = {}
        self._surface = None
        self.step_increment = None
        shortest = min(pr["shortest"] for pr in self.pairs)
        self.c = np.concatenate([np.full(k, _pair_modulus(pr, self.systems) / shortest / full.max())
                                 for k, pr in zip(counts, self.pairs)])
        self.c_max = float(self.c.max())

    def columns(self, S):
        """K_ff^-1 restricted to rows and columns S (free-DOF indices on the contact surfaces), from cached columns."""
        if self._surface is None:
            dofs = []
            for pr in self.pairs:
                so = self.offsets[pr["si"]]
                dofs.append(so + 3 * pr["nodes"][:, None] + np.arange(3))
                if pr["mi"] is not None:
                    mo = self.offsets[pr["mi"]]
                    dofs.append(mo + 3 * np.unique(pr["mfaces"])[:, None] + np.arange(3))
            where = -np.ones(self.size, dtype=int)
            where[self.free] = np.arange(len(self.free))
            surf = where[np.unique(np.concatenate([d.ravel() for d in dofs]))]
            self._surface = np.sort(surf[surf >= 0])
            self._spos = -np.ones(len(self.free), dtype=int)
            self._spos[self._surface] = np.arange(len(self._surface))
        missing = [int(j) for j in S if int(j) not in self._cols]
        for k in range(0, len(missing), _COLUMN_BATCH):
            batch = missing[k:k + _COLUMN_BATCH]
            E = np.zeros((len(self.free), len(batch)))
            E[batch, np.arange(len(batch))] = 1.0
            X = self.lu.solve(E)
            for i, j in enumerate(batch):
                self._cols[j] = X[self._surface, i].copy()
        pos = self._spos[S]
        if np.any(pos < 0):
            raise RuntimeError("contact DOF outside the contact surfaces")
        return np.column_stack([self._cols[int(j)][pos] for j in S]) if len(S) else np.zeros((0, 0))

    def contact_free(self, f, values):
        """The contact-free solution with the prescribed values: each body's mean prescribed displacement (per
        component) is a translation, whose response is itself (K annihilates it); only the deviation from it goes
        through the factorisation, so a far-moved body keeps the precision of its deformation."""
        t = np.zeros(self.size)
        fixed = self.fixed
        for o, n in zip(self.offsets[:-1], self.offsets[1:]):
            mine = (fixed >= o) & (fixed < n)
            for c in range(3):
                sel = mine & ((fixed - o) % 3 == c)
                if sel.any():
                    t[o + c:n:3] = values[sel].mean()
        u0 = t.copy()
        u0[fixed] = values
        u0[self.free] = t[self.free] + self.lu.solve(f[self.free] - self.K[self.free][:, fixed] @ (values - t[fixed]))
        return u0

    def stiffness_times(self, u):
        """K u, each body's mean displacement taken out first (K annihilates a translation; this keeps the
        rounding of K u at the level of the deformation when the bodies have moved far). u is an array or a
        (base, increment) pair (see _split)."""
        return self.K @ self.deviation(u)

    def deviation(self, u):
        """u minus each body's mean displacement, formed from the base and the increment separately."""
        base, delta = _split(u)
        w = np.empty_like(base)
        for o, n in zip(self.offsets[:-1], self.offsets[1:]):
            b = base[o:n].reshape(-1, 3)
            e = delta[o:n].reshape(-1, 3)
            w[o:n] = ((b - b.mean(axis=0)) + (e - e.mean(axis=0))).ravel()
        return w

    # -- positions
    def origin(self, u, pk):
        """The frame of pair pk's geometry: the slave body's mean reference position and mean base displacement
        (positions are formed relative to it, so their rounding is that of the body size and the deformation)."""
        pr = self.pairs[pk]
        so, n = self.offsets[pr["si"]], self.sizes(pr["si"])
        base, _ = _split(u)
        return self.p[so // 3:so // 3 + n].mean(axis=0), base[so:so + 3 * n].reshape(-1, 3).mean(axis=0)

    def increments(self, u, xbar_u, d, pk, prev_shift):
        """Displacements of the step (slave and master nodes, from the datum xbar_u and prev_shift), formed from
        displacements (never from positions), minus the slave body's mean: the rows of D and M both sum to
        int phi_j dA, so the slip is unchanged, and a common translation does not round it."""
        pr = self.pairs[pk]
        base, delta = _split(u)
        so, n = self.offsets[pr["si"]], self.sizes(pr["si"])
        # the step's own increment when this is the step's datum (no rounding of the predictor in it)
        inc = self.step_increment if (self.step_increment is not None and isinstance(u, tuple)) else _joined((base, 0 * base)) - xbar_u
        dxs = inc[so:so + 3 * n].reshape(-1, 3) + delta[so:so + 3 * n].reshape(-1, 3)
        common = dxs.mean(axis=0)
        if pr["mi"] is None:
            rigid = d["rigid"][pk]
            dym = np.broadcast_to((rigid.prescribed_displacement - prev_shift) - common, rigid.nodes.shape)
        else:
            mo, nm = self.offsets[pr["mi"]], self.sizes(pr["mi"])
            dym = (inc[mo:mo + 3 * nm].reshape(-1, 3) + delta[mo:mo + 3 * nm].reshape(-1, 3)) - common
        return dxs - common, dym

    def positions(self, u, d, pk, translation=None, origin=None):
        """Slave body positions and master positions (body or rigid) of pair pk relative to the origin of pair pk
        (that of u unless given): (X - X0) + (base - b0) + increment."""
        pr = self.pairs[pk]
        base, delta = _split(u)
        X0, b0 = self.origin(u, pk) if origin is None else origin
        so, n = self.offsets[pr["si"]], self.sizes(pr["si"])
        xs = ((self.p[so // 3:so // 3 + n] - X0) + (base[so:so + 3 * n].reshape(-1, 3) - b0)
              + delta[so:so + 3 * n].reshape(-1, 3))
        if pr["mi"] is None:
            rigid = d["rigid"][pk]
            shift = rigid.prescribed_displacement if translation is None else translation
            return xs, (rigid.nodes - X0) + (shift - b0)
        mo, nm = self.offsets[pr["mi"]], self.sizes(pr["mi"])
        return xs, ((self.p[mo // 3:mo // 3 + nm] - X0) + (base[mo:mo + 3 * nm].reshape(-1, 3) - b0)
                    + delta[mo:mo + 3 * nm].reshape(-1, 3))

    def sizes(self, body):
        return len(self.systems[body]["p"])

    # -- geometry at one iterate
    def geometry(self, u, d, xbar_u, prev_shift, deriv_rows=None, lam=None, axes=None, hessian=True, frozen=None):
        """Weighted gaps, weights, slips and (for the rows in deriv_rows) their derivatives at u.

        Returns a dict: gap (m,), weight (m,), s (m, 3) mortar relative motion (frictional), topology (bytes),
        pieces per pair (for the contact area) and, when deriv_rows is given, BN (m x size), BT (2m x size) and
        the geometric stiffness H (size x size) weighted by lam = (lam_n, lam_t).
        """
        m, size = self.m, self.size
        gap, weight = np.zeros(m), np.zeros(m)
        s_val = np.zeros((m, 3))
        topo, pieces = [], []
        BN_parts, H_parts = [], []
        Gs_parts, R_parts, KT_parts = [], [], []
        for pk, pr in enumerate(self.pairs):
            frame = self.origin(u, pk)
            xs, ym = self.positions(u, d, pk, origin=frame)
            key = (pk, xs.tobytes(), ym.tobytes())
            cand = self._cache.get(key) if frozen is None else frozen[pk]
            if cand is None:
                cand = _geo.candidate_pairs(xs, pr["faces"], ym, pr["mfaces"])
                self._cache = {k: v for k, v in self._cache.items() if k[0] != pk}
                self._cache[key] = cand
            topo.append(cand["f"].tobytes() + cand["m"].tobytes() + cand["perm"].tobytes()
                        + repr(cand["labels"]).encode())
            pieces.append(cand)
            if not len(cand["f"]):
                continue
            rigid = pr["mi"] is None
            start = self.starts[pk]
            rows3 = start + pr["row"][pr["faces"][cand["f"]]]                     # (P, 3)
            X = xs[pr["faces"][cand["f"]]]
            Y = ym[pr["mfaces"][cand["m"]]]
            xb = ybar = None
            if self.frictional:
                dxs, dym = self.increments(u, xbar_u, d, pk, prev_shift[pk])
                xb, ybar = dxs[pr["faces"][cand["f"]]], dym[pr["mfaces"][cand["m"]]]
            vals = _geo.piece_jets(X, Y, cand["perm"], cand["labels"], rigid=rigid, order=0, dx=xb, dy=ybar)
            np.add.at(gap, rows3.ravel(), vals["gap"].v.ravel())
            np.add.at(weight, rows3.ravel(), vals["W"].v.ravel())
            if self.frictional:
                np.add.at(s_val, rows3.ravel(), vals["s"].v.reshape(-1, 3))
            if deriv_rows is None:
                continue
            sel = np.flatnonzero(np.isin(rows3, deriv_rows).any(axis=1))
            if not len(sel):
                continue
            jets = _chunked_jets(X, Y, cand, sel, rigid, 2 if hessian else 1, xb, ybar)
            so, mo = self.offsets[pr["si"]], (None if rigid else self.offsets[pr["mi"]])
            sf = pr["faces"][cand["f"][sel]]
            dofs = (so + 3 * sf[:, :, None] + np.arange(3)).reshape(len(sel), 9)
            if not rigid:
                mf = pr["mfaces"][cand["m"][sel]]
                dofs = np.concatenate([dofs, (mo + 3 * mf[:, :, None] + np.arange(3)).reshape(len(sel), 9)], axis=1)
            r3 = rows3[sel]
            nloc = dofs.shape[1]
            g = jets["gap"]
            BN_parts.append((np.repeat(r3[:, :, None], nloc, axis=2).ravel(),
                             np.repeat(dofs[:, None, :], 3, axis=1).ravel(), g.g.ravel()))
            lam_n, lam_t, tau = lam
            hn = np.einsum("pj,pjab->pab", lam_n[r3], g.full()[1]) if hessian else None
            if self.frictional:
                sj = jets["s"]
                # rows 3 r + c of the gradient of s_j
                Gs_parts.append((np.repeat((3 * r3[:, :, None] + np.arange(3))[:, :, :, None], nloc, axis=3).ravel(),
                                 np.broadcast_to(dofs[:, None, None, :], (len(sel), 3, 3, nloc)).ravel(),
                                 sj.g.ravel()))
                # the friction force is lam_t . tau (D dx - M dy) (virtual work of the traction on the material
                # points); R holds its mortar rows (3 r + c), KT the derivative of its sum through D and M
                kappa = np.einsum("pja,pjac->pjc", lam_t[r3], tau[r3])
                Dv, Mv = jets["D"].v, jets["M"].v
                rr = np.broadcast_to((3 * r3[:, :, None, None] + np.arange(3)[None, None, None, :]),
                                     (len(sel), 3, 3, 3))                         # (p, j, k, c)
                cs = np.broadcast_to(dofs[:, None, :9].reshape(len(sel), 1, 3, 3), (len(sel), 3, 3, 3))
                R_parts.append((rr.ravel(), cs.ravel(), np.broadcast_to(Dv[..., None], (len(sel), 3, 3, 3)).ravel()))
                t1 = np.einsum("pjc,pjkn->pkcn", kappa, jets["D"].g) if hessian else np.zeros((len(sel), 3, 3, nloc))
                KT_parts.append((np.repeat(dofs[:, :9, None], nloc, axis=2).ravel(),
                                 np.broadcast_to(dofs[:, None, :], (len(sel), 9, nloc)).ravel(), t1.ravel()))
                if not rigid:
                    cm = np.broadcast_to(dofs[:, None, 9:].reshape(len(sel), 1, 3, 3), (len(sel), 3, 3, 3))
                    R_parts.append((rr.ravel(), cm.ravel(),
                                    -np.broadcast_to(Mv[..., None], (len(sel), 3, 3, 3)).ravel()))
                    t2 = (-np.einsum("pjc,pjln->plcn", kappa, jets["M"].g) if hessian
                          else np.zeros((len(sel), 3, 3, nloc)))
                    KT_parts.append((np.repeat(dofs[:, 9:, None], nloc, axis=2).ravel(),
                                     np.broadcast_to(dofs[:, None, :], (len(sel), 9, nloc)).ravel(), t2.ravel()))
            if hessian:
                H_parts.append((np.repeat(dofs[:, :, None], nloc, axis=2).ravel(),
                                np.repeat(dofs[:, None, :], nloc, axis=1).ravel(), hn.ravel()))
        out = dict(gap=gap, weight=weight, s=s_val, topology=b"|".join(topo), pieces=pieces)
        if deriv_rows is None:
            return out

        def coo(parts, shape):
            if not parts:
                return sp.csr_array(shape)
            r = np.concatenate([a for a, _, _ in parts])
            c = np.concatenate([b for _, b, _ in parts])
            v = np.concatenate([x for _, _, x in parts])
            return sp.csr_array((v, (r, c)), shape=shape)

        out["BN"] = coo(BN_parts, (m, size))
        H = coo(H_parts, (size, size))
        if self.frictional and not hessian:
            # values of the force rows only (the line search): tau . (D, -M) at the current tangents
            lam_n, lam_t, tau = lam
            ra = np.arange(2 * m)
            r_of, a_of = ra // 2, ra % 2
            Ptau = sp.csr_array((tau[r_of, a_of].ravel(),
                                 (np.repeat(ra, 3), (3 * r_of[:, None] + np.arange(3)).ravel())), shape=(2 * m, 3 * m))
            out["BTf"] = (Ptau @ coo(R_parts, (3 * m, size))).tocsr()
        elif self.frictional:
            Gs = coo(Gs_parts, (3 * m, size))
            lam_n, lam_t, tau = lam
            fr = self.frames(u, d, axes, deriv_rows, order=2)
            Gt_parts = []
            rows = np.asarray(deriv_rows, dtype=int)
            nrm, tng, ring_dofs = fr
            # gradient rows 6 r + 3 alpha + c of the tangents, over the ring DOFs
            nr = ring_dofs.shape[1]
            Gt_parts.append((np.repeat((6 * rows[:, None, None] + 3 * np.arange(2)[None, :, None]
                                        + np.arange(3)[None, None, :])[..., None], nr, axis=3).ravel(),
                             np.broadcast_to(ring_dofs[:, None, None, :], (len(rows), 2, 3, nr)).ravel(),
                             tng.g.ravel()))
            Gt = coo(Gt_parts, (6 * m, size))
            tau_full = np.zeros((m, 2, 3))
            tau_full[rows] = tng.v
            s_full = s_val
            # B_T rows 2 r + alpha: sum_c tau_alpha,c Gs_(3r+c) + sum_c s_c Gt_(6r+3alpha+c)
            ra = np.arange(2 * m)
            r_of, a_of = ra // 2, ra % 2
            Ptau = sp.csr_array((tau_full[r_of, a_of].ravel(),
                                 (np.repeat(ra, 3), (3 * r_of[:, None] + np.arange(3)).ravel())), shape=(2 * m, 3 * m))
            Ps = sp.csr_array((s_full[r_of].ravel(),
                               (np.repeat(ra, 3), (6 * r_of[:, None] + 3 * a_of[:, None] + np.arange(3)).ravel())),
                              shape=(2 * m, 6 * m))
            out["BT"] = (Ptau @ Gs + Ps @ Gt).tocsr()
            # the force rows 2 r + alpha: tau_alpha . (D dx - M dy); the derivative of their sum weighted by lam_t
            # adds R^T A (through tau) to KT (through D and M), A_(3r+c) = sum_alpha lam_t,alpha Gt_(6r+3alpha+c)
            Rm = coo(R_parts, (3 * m, size))
            out["BTf"] = (Ptau @ Rm).tocsr()
            rc = np.arange(3 * m)
            Alam = sp.csr_array((lam_t[rc // 3].ravel(),
                                 (np.repeat(rc, 2), (6 * (rc // 3)[:, None] + 3 * np.arange(2) + (rc % 3)[:, None])
                                  .ravel())), shape=(3 * m, 6 * m))
            H = H + coo(KT_parts, (size, size)) + Rm.T @ (Alam @ Gt)
            out["tangents"] = tau_full
            out["normal_rows"] = (rows, nrm)
        out["H"] = H.tocsr()
        return out

    def frames(self, u, d, axes, rows, order):
        """Nodal normals and tangents of the slave rows (all pairs), with ring DOFs (global) when order 2."""
        rows = np.asarray(rows, dtype=int)
        nrm_v, tng_v = np.zeros((len(rows), 3)), np.zeros((len(rows), 2, 3))
        parts = []
        for pk, pr in enumerate(self.pairs):
            a, b = self.starts[pk], self.starts[pk + 1]
            sel = np.flatnonzero((rows >= a) & (rows < b))
            if not len(sel):
                continue
            xs, _ = self.positions(u, d, pk)
            local = rows[sel] - a
            nrm, tng = _geo.nodal_frames(xs, pr["faces"], pr["ring"], pr["inc_rows"], pr["inc_faces"], pr["loc"],
                                         axes[a:b], local, order=order)
            nrm_v[sel], tng_v[sel] = nrm.v, tng.v
            parts.append((sel, nrm, tng, pr, local))
        if order == 0:
            return nrm_v, tng_v
        width = max(3 * pr["ring"].shape[1] for pr in self.pairs)
        g = np.zeros((len(rows), 2, 3, width))
        h = np.zeros((len(rows), 2, 3, width, width))
        ring_dofs = np.zeros((len(rows), width), dtype=int)
        for sel, nrm, tng, pr, local in parts:
            n = tng.g.shape[-1]
            g[sel, :, :, :n] = tng.g
            h[sel, :, :, :n, :n] = tng.full()[1]
            ring = pr["ring"][local]
            so = self.offsets[pr["si"]]
            dofs = so + 3 * np.where(ring < 0, 0, ring)[:, :, None] + np.arange(3)
            dofs = dofs.reshape(len(local), -1)
            pad = np.repeat(ring < 0, 3, axis=1)
            dofs[pad] = so                      # padding columns carry zero derivatives
            ring_dofs[sel, :n] = dofs
            ring_dofs[sel, n:] = so
        return nrm_v, _geo.Jet(tng_v, g, h, 2), ring_dofs


#: face pairs per jet evaluation (bounds the memory of the second-order jets)
_JET_CHUNK = 1500


class _Concat:
    """Jets of several chunks along the pair axis (only the attributes the assembly reads)."""

    def __init__(self, parts):
        self.v = np.concatenate([p.v for p in parts])
        self.g = np.concatenate([p.full()[0] for p in parts])
        h = [p.full()[1] for p in parts]
        self.h = None if h[0] is None else np.concatenate(h)

    def full(self):
        return self.g, self.h


def _chunked_jets(X, Y, cand, sel, rigid, order, xb, ybar):
    # an elastic master doubles the local DOFs (18), so a Hessian is four times larger: a quarter of the chunk
    # keeps the memory of a chunk that of a rigid master (each pair's jet is computed on its own)
    chunk = _JET_CHUNK if rigid else _JET_CHUNK // 4
    outs = []
    for k in range(0, len(sel), chunk):
        s_ = sel[k:k + chunk]
        outs.append(_geo.piece_jets(X[s_], Y[s_], cand["perm"][s_], [cand["labels"][i] for i in s_], rigid=rigid,
                                    order=order, dx=None if xb is None else xb[s_],
                                    dy=None if ybar is None else ybar[s_]))
    if len(outs) == 1:
        return outs[0]
    return {key: _Concat([o[key] for o in outs]) for key in outs[0]}


def _large_sets(lam_n, lam_t, gap, slip, weight, mu, c, frictional, prev_stick=None):
    """Active, stick sets, trial values and the complementarity residuals at one iterate.

    Tie rule (as solve_large_sliding_frictional_contact_2d): an active node whose trial value lies within
    LARGE_TIE_TOLERANCE of the Coulomb bound keeps its previous stick/slip state (prev_stick), which a common
    translation (no slip increment) would otherwise decide by round-off."""
    live = weight > WEIGHT_FLOOR * max(float(weight.max(initial=0.0)), np.finfo(float).tiny)
    active = live & (lam_n - c * gap > 0)
    res_n = np.where(live, lam_n - np.maximum(lam_n - c * gap, 0.0), lam_n)
    if not frictional:
        return active, np.zeros_like(active), None, res_n, np.zeros((len(lam_n), 2)), live
    radius = np.maximum(mu * (lam_n - c * gap), 0.0)
    trial = lam_t - c[:, None] * slip
    length = np.linalg.norm(trial, axis=1)
    stick = active & (length < radius)
    if prev_stick is not None:
        tie = active & (np.abs(length - radius) <= LARGE_TIE_TOLERANCE * np.maximum(radius, np.finfo(float).tiny))
        stick = np.where(tie, prev_stick & active, stick)
    shrink = np.where(length > radius, radius / np.where(length > 0, length, 1.0), 1.0)
    res_t = np.where(active[:, None], lam_t - shrink[:, None] * trial, lam_t)
    return active, stick, trial, res_n, res_t, live


def _large_solve(steps, mu_value, linear_solver):
    """The large-sliding path. A step that does not settle raises ContactConvergenceError with, besides its message
    and history, ``step`` (its index) and ``result``: the result of the steps before it, the same as a path of only
    those steps gives (None when it is the first), with this function's checks run on them first."""
    out = {"results": []}
    try:
        return _large_solve_into(steps, mu_value, linear_solver, out)
    except ContactConvergenceError as exc:
        done = out["results"]
        exc.step = len(done)
        exc.result = (_large_finish(tuple(steps)[:len(done)], done, out["mu_pair"], out["frictional"], linear_solver)
                      if done else None)
        raise


def _large_finish(steps, results, mu_pair, frictional, linear_solver):
    """The checks after the path (coverage, rotation) and the result of its steps."""
    _warn_coverage([(k, _coverage_flags(st.bodies, st.contact_pairs, r.displacement, r.contact))
                    for k, (st, r) in enumerate(zip(steps, results))], stacklevel=5)
    turned = [(k, b, *_coverage.rotations(body.mesh.nodes, body.mesh.tets, r.displacement[b]))
              for k, (st, r) in enumerate(zip(steps, results)) for b, body in enumerate(st.bodies)]
    over = [t for t in turned if t[2] > ELEMENT_ROTATION_LIMIT or t[3] > ROTATION_LIMIT]
    if over:
        k, b, angle, mean = max(over, key=lambda t: max(t[2] / ELEMENT_ROTATION_LIMIT, t[3] / ROTATION_LIMIT))
        warnings.warn(f"large-sliding 3D contact: the elements of body {b} turn by {angle:.3g} rad at step {k} (the "
                      f"95th percentile by volume; the body as a whole {mean:.3g} rad; limits {ELEMENT_ROTATION_LIMIT:g} "
                      f"and {ROTATION_LIMIT:g} rad; {len(over)} body step(s)); the solvers are linear in the strain, so a turned body is strained "
                      "spuriously and its contact forces are not reliable (a rolled wheel: normal force +31 % at "
                      "0.1 rad)", ContactRotationWarning, stacklevel=4)
    if frictional:
        return LargeSlidingFrictionalContact3DResult(tuple(results), tuple(float(v) for v in mu_pair), linear_solver)
    return LargeSlidingContact3DResult(tuple(results), linear_solver)


def _large_solve_into(steps, mu_value, linear_solver, out):
    if not (isinstance(linear_solver, str) and linear_solver in LINEAR_SOLVERS):
        raise ValueError('linear_solver must be "direct" or "amg"')
    if linear_solver == "amg":
        raise ValueError('linear_solver="amg" is not supported by the large-sliding solvers in this stage')
    steps = tuple(steps)
    data = _large_steps(steps)
    mu_pair = None if mu_value is None else _friction_coefficients(mu_value, len(data[0]["pairs"]))
    eng = _LargeSliding(data, mu_pair)
    K, free, fixed, size, m, c = eng.K, eng.free, eng.fixed, eng.size, eng.m, eng.c
    frictional = eng.frictional
    out["mu_pair"], out["frictional"] = mu_pair, frictional
    u_prev = np.zeros(size)
    u0_prev = np.zeros(size)
    lam_n = np.zeros(m)
    lam_t3 = np.zeros((m, 3))
    prev_shift = [np.zeros(3) for _ in eng.pairs]                 # rigid translations of the datum
    slip_total = np.zeros((m, 3))
    step_stick = np.zeros(m, dtype=bool)
    results = out["results"]
    for index, d in enumerate(data):
        f = np.concatenate([s["load"] for s in d["systems"]])
        values = np.concatenate([s["values"] for s in d["systems"]])
        u0 = eng.contact_free(f, values)
        step_inc = u0 - u0_prev                         # the predictor's motion over the step, kept apart
        step_inc[fixed] = values - u_prev[fixed]
        base = u_prev + step_inc
        eng.step_increment = step_inc
        u = (base, np.zeros(size))                    # the iterate: the step's predictor and the increment
        xbar_u = u_prev
        # frames frozen for the step: the axis least aligned with the nodal normal at the predictor
        all_rows = np.arange(m)
        axes = np.zeros((m, 3))
        if frictional:
            nrm0, _ = eng.frames(u, d, np.tile([1.0, 0.0, 0.0], (m, 1)), all_rows, order=0)
            axes = np.eye(3)[np.argmin(np.abs(nrm0), axis=1)]
            _, tng0 = eng.frames(u, d, axes, all_rows, order=0)
            lam_t = np.einsum("jc,jac->ja", lam_t3, tng0)
        else:
            lam_t = np.zeros((m, 2))
        mu = eng.mu
        start_state = (u, lam_n.copy(), lam_t.copy())
        for attempt in range(2):
            # the first attempt is the plain iteration; only a step that reaches the cap is solved again from
            # its start with the clip topology fixed once it cycles (TOPOLOGY_CYCLE), so a step that settled
            # before is unchanged
            u, lam_n, lam_t = start_state[0], start_state[1].copy(), start_state[2].copy()
            retry = False
            history, residuals, lengths, topo_changes = [], [], [], []
            at_floor = False
            prev_sets = prev_topo = None
            last_update = (np.inf, np.inf)
            best, frozen_steps = np.inf, 0
            prev_stick = step_stick if frictional else None
            freeze, check, fixed_topology = None, False, False
            allow_freeze = attempt == 1
            for iteration in range(MAX_ITERATIONS + 1):
                geo = eng.geometry(u, d, xbar_u, prev_shift, frozen=freeze)
                tangents = None
                if frictional:
                    _, tangents = eng.frames(u, d, axes, all_rows, order=0)
                    slip = np.einsum("jac,jc->ja", tangents, geo["s"])
                else:
                    slip = np.zeros((m, 2))
                active, stick, trial, res_n, res_t, live = _large_sets(lam_n, lam_t, geo["gap"], slip, geo["weight"],
                                                                        mu, c, frictional, prev_stick)
                prev_stick = stick.copy()
                deriv = np.flatnonzero(active | (lam_n != 0) | np.any(lam_t != 0, axis=1))
                lam_pack = (lam_n, lam_t, tangents if frictional else None)
                full = eng.geometry(u, d, xbar_u, prev_shift, deriv_rows=deriv, lam=lam_pack, axes=axes, frozen=freeze) \
                    if len(deriv) else None
                BN = full["BN"] if full is not None else sp.csr_array((m, size))
                BTf = full["BTf"] if (full is not None and frictional) else sp.csr_array((2 * m, size))
                force = BN.T @ lam_n + (BTf.T @ lam_t.ravel() if frictional else 0.0)
                Ku = eng.stiffness_times(u)
                R = Ku - f - force
                scale_u = max(float(np.abs(f[free]).max(initial=0.0)), float(np.abs(Ku[free]).max(initial=0.0)),
                              float(np.abs(force[free]).max(initial=0.0)), np.finfo(float).tiny)
                scale_l = max(float(np.abs(lam_n).max(initial=0.0)), float(np.abs(lam_t).max(initial=0.0)),
                              np.finfo(float).tiny)
                # the tangential rows of the active nodes over each node's own scale (frictional only)
                node_scale, node_floor = (_node_scales(eng, u, d, lam_n, lam_t, geo["weight"], active, scale_l)
                                          if frictional else (np.full(m, scale_l), 0.0))
                with np.errstate(over="ignore", divide="ignore"):
                    r = max(float(np.abs(R[free]).max(initial=0.0)) / scale_u,
                            float(np.abs(res_n).max(initial=0.0)) / scale_l,
                            float((np.abs(res_t).max(axis=1, initial=0.0) / node_scale).max(initial=0.0)))
                # rounding floor of this residual: one unit of round-off in K x and in c g (x the current positions);
                # with bodies moved far relative to their deformation the stop tolerance alone is not reachable
                floor = max(_large_floor(eng, u, d, scale_u, scale_l, geo["weight"]), node_floor)
                sets = (active.copy(), stick.copy())
                residuals.append(r)
                history.append((active.copy(), stick.copy(), (active & ~stick).copy()))
                if iteration:
                    topo_changes.append(geo["topology"] != prev_topo)
                # converged when the sets repeat and the residual is at the tolerance (or the round-off floor); the clip
                # topology may still alternate between zero-area pieces when the solution lies on a topology boundary
                repeated = (prev_sets is not None and np.array_equal(sets[0], prev_sets[0])
                            and np.array_equal(sets[1], prev_sets[1]))
                if check:
                    # the solution on the frozen topology, evaluated once on the topology clipped again at it
                    if repeated and r <= TOPOLOGY_CHECK_FACTOR * NEWTON_TOLERANCE:
                        at_floor, fixed_topology = False, True
                        break
                    raise ContactConvergenceError(
                        f"step {index}: the large-sliding Newton iteration did not settle: the clip topology changed in "
                        f"every iteration with the same active set, and the solution on a fixed topology leaves a "
                        f"residual of {r:.3g} on the topology clipped again at it (bodies whose mesh lines coincide: "
                        "offset one by a small fraction of an element)", _large_history(eng, history))
                if repeated and r <= NEWTON_TOLERANCE:
                    if freeze is not None:
                        freeze, check = None, True        # evaluate it once more on its own clip topology
                        prev_sets = sets
                        continue
                    at_floor = False
                    break
                if repeated and not active.any() and not lam_n.any() and not lam_t.any():
                    # no contact: the contact-free predictor is the solution (to the accuracy of the factorisation);
                    # with no load either, the residual has no force scale and is round-off over round-off
                    at_floor = False
                    break
                if repeated and r <= floor <= FLOOR_LIMIT:
                    # a stop at the round-off floor needs a last update at most FLOOR_LIMIT of the deformation and
                    # multiplier scales; otherwise the iteration goes on (to the iteration cap)
                    dev = float(np.abs(eng.deviation(u)).max(initial=0.0))
                    if (last_update[0] <= FLOOR_LIMIT * max(dev, np.finfo(float).tiny)
                            and last_update[1] <= FLOOR_LIMIT * scale_l):
                        at_floor = True
                        break
                if iteration == MAX_ITERATIONS and attempt == 0:
                    retry = True                  # once more from the step's start, now allowed to fix the topology
                    break
                if iteration == MAX_ITERATIONS:
                    raise ContactConvergenceError(
                        f"step {index}: the large-sliding Newton iteration did not settle within {MAX_ITERATIONS} "
                        "iterations", _large_history(eng, history))
                prev_sets, prev_topo = sets, geo["topology"]
                if (allow_freeze and freeze is None and repeated and r <= TOPOLOGY_FREEZE_RESIDUAL and len(topo_changes) >= TOPOLOGY_CYCLE
                        and all(topo_changes[-TOPOLOGY_CYCLE:])):
                    # the same sets with a new clip topology in each of the last iterations: the solution lies on a
                    # topology boundary (mesh lines that coincide); go on with the clip topology of this iterate
                    freeze = geo["pieces"]
                du, dln, dlt = _large_newton(eng, full, u, lam_n, lam_t, geo, slip, active, stick, trial, R, mu, c,
                                             frictional)
                # merit scales of this iteration (the multiplier scale also covers a contact that is only starting)
                scale_m = max(scale_l, float(np.abs(res_n).max(initial=0.0)), float(np.abs(res_t).max(initial=0.0)),
                              np.finfo(float).tiny)
                merit0 = _large_merit(R[free], res_n, res_t, scale_u, scale_m)
                best = min(best, r)
                theta = _line_search(eng, d, u, du, dln, dlt, lam_n, lam_t, xbar_u, prev_shift, axes, f, mu, c,
                                     frictional, scale_u, scale_m, merit0, None)
                if theta is None and best <= 1e3 * max(NEWTON_TOLERANCE, floor):
                    # near the floor: the same search on the clip topology of this iterate (the smooth extension of
                    # the residual on one side of a topology boundary)
                    theta = _line_search(eng, d, u, du, dln, dlt, lam_n, lam_t, xbar_u, prev_shift, axes, f, mu, c,
                                         frictional, scale_u, scale_m, merit0, geo["pieces"])
                    frozen_steps += theta is not None
                if theta is None:
                    theta = 1.0                                   # the registered fallback: the full step
                lengths.append(theta)
                last_update = (theta * float(np.abs(du).max(initial=0.0)),
                               theta * max(float(np.abs(dln).max(initial=0.0)), float(np.abs(dlt).max(initial=0.0))))
                u, lam_n, lam_t = (u[0], u[1] + theta * du), lam_n + theta * dln, lam_t + theta * dlt
            if not retry:
                break
        # the converged iterate: report at its geometry
        u_iter = u
        u = _joined(u_iter)
        contact_force = force
        reaction = np.zeros(size)
        reaction[fixed] = R[fixed]
        weight = geo["weight"]
        if frictional:
            dslip3 = np.einsum("ja,jac->jc", slip, tangents)
            slip_total = slip_total + np.where(weight[:, None] > 0, dslip3 / np.where(weight > 0, weight, 1.0)[:, None],
                                               0.0)
            nrm_all, _ = eng.frames(u_iter, d, axes, all_rows, order=0)
            lam_t3 = np.einsum("ja,jac->jc", lam_t, tangents)
        results.append(_large_step_result(eng, d, u, f, reaction, contact_force, lam_n, geo, live, active, stick,
                                          history, residuals, lengths, topo_changes, iteration, floor, at_floor, frozen_steps, fixed_topology,
                                          (lam_t3, nrm_all, dslip3, slip_total) if frictional else None))
        u_prev, u0_prev = u.copy(), u0
        step_stick = stick.copy()
        prev_shift = [np.zeros(3) if r is None else r.prescribed_displacement.copy() for r in d["rigid"]]
    return _large_finish(steps, results, mu_pair, frictional, linear_solver)


def _line_search(eng, d, u, du, dln, dlt, lam_n, lam_t, xbar_u, prev_shift, axes, f, mu, c, frictional, scale_u,
                 scale_m, merit0, frozen):
    """Backtracking from the full step to LINE_SEARCH_FLOOR; the accepted step length, or None."""
    theta = 1.0
    while theta >= LINE_SEARCH_FLOOR:
        cand = ((u[0], u[1] + theta * du), lam_n + theta * dln, lam_t + theta * dlt)
        m1 = _large_trial_merit(eng, d, cand, xbar_u, prev_shift, axes, f, mu, c, frictional, scale_u, scale_m,
                                frozen)
        if m1 <= (1 - 1e-4 * theta) * merit0:
            return theta
        theta /= 2
    return None


def _node_scales(eng, u, d, lam_n, lam_t, weight, active, scale_l):
    """Scale of each node's tangential residual and the largest floor it gives.

    An active node's scale is max(mu lambda_N, |lambda_t|, rho / NODE_FLOOR, NODE_SCALE_FRACTION scale_l), at most
    scale_l, with rho = eps c |x_j| int phi_j dA the node's own round-off of c times its slip (x_j its position
    relative to the slave body's mean); an inactive node keeps scale_l. A node at the edge of the contact, whose
    multiplier tends to zero, would otherwise have its direction stopped only relative to the largest multiplier."""
    eps, tiny = np.finfo(float).eps, np.finfo(float).tiny
    s = np.full(len(lam_n), scale_l)
    if scale_l <= 1e3 * tiny or not active.any():
        return s, 0.0
    extent = np.zeros(len(lam_n))
    for pk, pr in enumerate(eng.pairs):
        xs, _ = eng.positions(u, d, pk)
        extent[eng.starts[pk]:eng.starts[pk + 1]] = np.abs(xs[pr["nodes"]]).max(axis=1)
    rho = eps * eng.c_max * extent * weight
    own = np.maximum(eng.mu * np.abs(lam_n), np.linalg.norm(lam_t, axis=1))
    s_act = np.minimum(scale_l, np.maximum.reduce([own, rho / NODE_FLOOR, np.full(len(own), NODE_SCALE_FRACTION
                                                                                    * scale_l)]))
    s = np.where(active, s_act, s)
    return s, float((rho[active] / s[active]).max(initial=0.0))


def _large_floor(eng, u, d, scale_u, scale_l, weight):
    """One unit of round-off of the scaled residual at u: eps |K| |u - mean| (the deformation part; K annihilates
    the translations) on the free rows over the force scale, and eps c max|x| max(int phi_j dA) over the multiplier
    scale, x the contact positions relative to the slave body's mean position."""
    eps = np.finfo(float).eps
    if eng.abs_K is None:
        eng.abs_K = abs(eng.K).tocsr()
    fu = eps * float((eng.abs_K @ np.abs(eng.deviation(u)))[eng.free].max(initial=0.0)) / scale_u
    extent = 0.0
    for pk in range(len(eng.pairs)):
        xs, ym = eng.positions(u, d, pk)
        extent = max(extent, float(np.abs(xs).max(initial=0.0)))
    tiny = np.finfo(float).tiny
    fc = eps * eng.c_max * extent * float(weight.max(initial=0.0)) / scale_l if scale_l > 1e3 * tiny else 0.0
    fu = fu if scale_u > 1e3 * tiny else 0.0
    return max(fu, fc)


def _large_merit(Rf, res_n, res_t, scale_u, scale_l):
    """Scaled residual norm; inf (a trial that is worse) when a scale is at the floor of the floats."""
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        return _merit_norm(Rf, res_n, res_t, scale_u, scale_l)


def _merit_norm(Rf, res_n, res_t, scale_u, scale_l):
    a = np.concatenate([np.asarray(Rf).ravel() / scale_u, np.asarray(res_n).ravel() / scale_l,
                        np.asarray(res_t).ravel() / scale_l])
    return float(np.linalg.norm(a))


def _large_trial_merit(eng, d, cand, xbar_u, prev_shift, axes, f, mu, c, frictional, scale_u, scale_l, frozen=None):
    """The merit at a candidate iterate (values only; the derivative rows its multipliers need)."""
    u, lam_n, lam_t = cand
    m = eng.m
    rows = np.flatnonzero((lam_n != 0) | np.any(lam_t != 0, axis=1))
    geo = eng.geometry(u, d, xbar_u, prev_shift, deriv_rows=rows if len(rows) else None,
                       lam=(lam_n, lam_t, None) if not frictional else
                       (lam_n, lam_t, eng.frames(u, d, axes, np.arange(m), order=0)[1]), axes=axes, hessian=False,
                       frozen=frozen)
    if frictional:
        _, tangents = eng.frames(u, d, axes, np.arange(m), order=0)
        slip = np.einsum("jac,jc->ja", tangents, geo["s"])
    else:
        slip = np.zeros((m, 2))
    _, _, _, res_n, res_t, _ = _large_sets(lam_n, lam_t, geo["gap"], slip, geo["weight"], mu, c, frictional)
    force = np.zeros(eng.size)
    if len(rows):
        force = geo["BN"].T @ lam_n + (geo["BTf"].T @ lam_t.ravel() if frictional else 0.0)
    R = eng.stiffness_times(u) - f - force
    return _large_merit(R[eng.free], res_n, res_t, scale_u, scale_l)


def _large_newton(eng, full, u, lam_n, lam_t, geo, slip, active, stick, trial, R, mu, c, frictional,
                  system_only=False):
    """One semismooth Newton step (du, dlam_n, dlam_t) from the bordered sparse system (or, with system_only, the
    system J, rhs, the active rows and the row rotations of the slipping nodes)."""
    free, size, m = eng.free, eng.size, eng.m
    nf = len(free)
    idx = np.flatnonzero(active)
    na = len(idx)
    H = full["H"] if full is not None else sp.csr_array((size, size))
    Kt = (eng.K - H).tocsr()[free][:, free]
    BN = full["BN"] if full is not None else sp.csr_array((m, size))
    BNa = BN[idx][:, free]
    # residual with the inactive multipliers set to zero (they become zero: dlam = -lam)
    lam_n_a = np.where(active, lam_n, 0.0)
    lam_t_a = np.where(active[:, None], lam_t, 0.0)
    rhs_u = -(R + BN.T @ (lam_n - lam_n_a))
    if frictional:
        BT = full["BT"] if full is not None else sp.csr_array((2 * m, size))
        BTf = full["BTf"] if full is not None else sp.csr_array((2 * m, size))
        rhs_u = rhs_u - BTf.T @ (lam_t - lam_t_a).ravel()
    rhs_u = rhs_u[free]
    if not frictional:
        J = sp.bmat([[Kt, -BNa.T], [BNa, None]], format="csc")
        rhs = np.concatenate([rhs_u, -geo["gap"][idx]])
        if system_only:
            return J, rhs, idx, {}
        x = _newton_solve(eng, J, rhs, nf, H.tocsr()[free][:, free])
        du = np.zeros(size)
        du[free] = x[:nf]
        dln = -lam_n.copy()
        dln[idx] = x[nf:]
        return du, dln, np.zeros((m, 2))
    rows2 = (2 * idx[:, None] + np.arange(2)).ravel()
    BTa = BT[rows2][:, free]
    BTfa = BTf[rows2][:, free]
    # tangential rows, per active node: stick B_T du = -g_T; slip the linearised projection
    rhs_t = []
    turns = {}
    BNa_dense_rows = BNa.tocsr()
    BTa_rows = BTa.tocsr()
    tn = sp.lil_array((2 * na, na))
    tt = sp.lil_array((2 * na, 2 * na))
    tu_blocks = []
    for p, j in enumerate(idx):
        bt = BTa_rows[[2 * p, 2 * p + 1]]
        if stick[j]:
            tu_blocks.append(bt)
            rhs_t.append(-slip[j])
            continue
        t = trial[j]
        lt = float(np.linalg.norm(t))
        rho = mu[j] * (lam_n[j] - c[j] * geo["gap"][j])
        if lt > 0:
            dvec = t / lt
            a = rho / lt
        else:
            dvec, a = np.zeros(2), 0.0
        proj = np.eye(2) - np.outer(dvec, dvec)
        bn = BNa_dense_rows[[p]]
        # [mu c d B_N + a c P B_T] du - mu d dlam_n + (I - a P) dlam_t = -C_T  (C_T = lam_t - rho d,
        # rho = mu (lam_n - c g), d = t / |t|, t = lam_t - c g_T)
        block = sp.csr_array(mu[j] * c[j] * dvec[:, None]) @ bn + sp.csr_array(a * c[j] * proj) @ bt
        coef_n = -mu[j] * dvec
        coef_t = np.eye(2) - a * proj
        res = lam_t[j] - rho * dvec
        turn = np.array([dvec, [-dvec[1], dvec[0]]]) if lt > 0 else np.eye(2)
        turns[int(j)] = turn
        block = sp.csr_array(turn) @ block
        coef_n, coef_t, res = turn @ coef_n, turn @ coef_t, turn @ res
        tu_blocks.append(block)
        tn[2 * p:2 * p + 2, p] = coef_n[:, None]
        tt[2 * p:2 * p + 2, 2 * p:2 * p + 2] = coef_t
        rhs_t.append(-res)
    Tu = sp.vstack(tu_blocks, format="csr") if tu_blocks else sp.csr_array((0, nf))
    # stick rows also need the contribution of the multipliers' own values: B_T du = -g_T (no dlam terms)
    J = sp.bmat([[Kt, -BNa.T, -BTfa.T],
                 [BNa, sp.csr_array((na, na)), sp.csr_array((na, 2 * na))],
                 [Tu, tn.tocsr(), tt.tocsr()]], format="csc")
    rhs = np.concatenate([rhs_u, -geo["gap"][idx], np.concatenate(rhs_t) if rhs_t else np.zeros(0)])
    if system_only:
        return J, rhs, idx, turns
    x = _newton_solve(eng, J, rhs, nf, H.tocsr()[free][:, free])
    du = np.zeros(size)
    du[free] = x[:nf]
    dln = -lam_n.copy()
    dln[idx] = x[nf:nf + na]
    dlt = -lam_t.copy()
    dlt[idx] = x[nf + na:].reshape(na, 2)
    return du, dln, dlt


#: how the Newton system is solved: "schur" (K_ff factored once, a dense system on the contact DOFs and the
#: multipliers) or "bordered" (the whole bordered sparse system factored each iteration; the same step to round-off)
NEWTON_LINEAR = "schur"
_COLUMN_BATCH = 256


def _newton_solve(eng, J, rhs, nf, Hff):
    if NEWTON_LINEAR == "bordered" or J.shape[0] == nf:
        return _bordered_solve(J, rhs)
    return _schur_solve(eng, J, rhs, nf, Hff)


def _schur_solve(eng, J, rhs, nf, H, refinements=2):
    """The Schur solve with iterative refinement against the sparse J (the dense contact system mixes the scales of
    displacements and multipliers; two refinement passes bring the step to the accuracy of the bordered solve)."""
    J = sp.csr_array(J)
    solver = _SchurSolver(eng, J, nf, H)
    x = solver.solve(rhs)
    for _ in range(refinements):
        x = x + solver.solve(rhs - J @ x)
    return x


class _SchurSolver:
    """Solve [[K_ff - H, J_ul], [D, E]] [du; dl] = [r_u; r_l] with the factor of K_ff only.

    H (the geometric and friction stiffness), J_ul and D touch only the contact DOFs S, so with Z = K_ff^-1 (cached
    columns restricted to the contact-surface DOFs) and y = K_ff^-1 r_u:
      w = du_S:  (I - Z_SS H_SS) w + Z_SS J_ul,S dl = y_S;  D_S w + E dl = r_l,
    then du = K_ff^-1 (r_u + P_S (H_SS w - J_ul,S dl)).
    """

    def __init__(self, eng, J, nf, H):
        self._setup(eng, J, nf, H)

    def solve(self, rhs):
        eng, nf, S = self.eng, self.nf, self.S
        ru, rl = rhs[:nf], rhs[nf:]
        y = eng.lu.solve(ru)
        b = np.concatenate([y[S], rl])
        sol = self.col * sla.lu_solve(self.lu_dense, b * self.row)
        w, dl = sol[:len(S)], sol[len(S):]
        extra = np.zeros(nf)
        extra[S] = self.HS @ w - self.JS @ dl
        return np.concatenate([eng.lu.solve(ru + extra), dl])

    def _setup(self, eng, J, nf, H):
        self.eng, self.nf = eng, nf
        H = sp.csr_array(H)
        H.eliminate_zeros()
        Jul = J[:nf][:, nf:].tocsr()
        D = J[nf:][:, :nf].tocsr()
        E = J[nf:][:, nf:].toarray()
        Hc = H.tocoo()
        S = np.unique(np.concatenate([Hc.row, Hc.col, sp.coo_array(Jul).row, sp.coo_array(D).col])).astype(int)
        Z = eng.columns(S)                                   # (|S|, |S|): K_ff^-1 restricted to S x S
        self.S = S
        self.HS = H[S][:, S].toarray()
        self.JS = Jul[S].toarray()
        DS = D[:, S].toarray()
        ns = len(S)
        A = np.block([[np.eye(ns) - Z @ self.HS, Z @ self.JS], [DS, E]])
        col = np.abs(A).max(axis=0)
        self.col = 1.0 / np.where(col > 0, col, 1.0)
        row = np.abs(A * self.col).max(axis=1)
        self.row = 1.0 / np.where(row > 0, row, 1.0)
        try:
            self.lu_dense = sla.lu_factor((A * self.col) * self.row[:, None], check_finite=True)
        except (sla.LinAlgError, ValueError) as exc:
            raise ValueError("singular large-sliding Newton system: redundant contact constraints") from exc
        if np.any(np.abs(np.diag(self.lu_dense[0])) == 0):
            raise ValueError("singular large-sliding Newton system: redundant contact constraints")


def _absmax(A, axis):
    """Largest absolute entry of each column (axis 0) or row (axis 1) of a sparse matrix."""
    A = sp.coo_array(A)
    out = np.zeros(A.shape[1 - axis])
    np.maximum.at(out, A.col if axis == 0 else A.row, np.abs(A.data))
    return out


def _bordered_solve(J, rhs):
    """Solve the bordered Newton system with column and row equilibration and SuperLU."""
    col = _absmax(J, 0)
    col = 1.0 / np.where(col > 0, col, 1.0)
    Jc = sp.csc_array(J) @ sp.diags_array(col)
    row = _absmax(Jc, 1)
    row = 1.0 / np.where(row > 0, row, 1.0)
    A = (sp.diags_array(row) @ Jc).tocsc()
    try:
        lu = splu(A, permc_spec="COLAMD")
    except RuntimeError as exc:
        raise ValueError("singular large-sliding Newton system: redundant contact constraints") from exc
    return col * lu.solve(row * rhs)


def _large_history(eng, history):
    out = []
    for sets in history:
        per = []
        for pk, pr in enumerate(eng.pairs):
            a, b = eng.starts[pk], eng.starts[pk + 1]
            per.append(tuple(tuple(int(v) for v in pr["nodes"][part[a:b]]) for part in sets))
        out.append(tuple(per))
    return tuple(out)


def _large_step_result(eng, d, u, f, reaction, contact_force, lam_n, geo, live, active, stick, history, residuals,
                       lengths, topo_changes, iterations, floor, at_floor, frozen_steps, fixed_topology, friction):
    surfaces = []
    for pk, pr in enumerate(eng.pairs):
        a, b = eng.starts[pk], eng.starts[pk + 1]
        keep = live[a:b]
        nodes = pr["nodes"][keep]
        lam = lam_n[a:b][keep]
        gap = geo["gap"][a:b][keep]
        w = geo["weight"][a:b][keep]
        cand = geo["pieces"][pk]
        pressure = lam_n[a:b] * live[a:b]
        area = 0.0
        if len(cand["f"]):
            xs, ym = eng.positions(u, d, pk)
            area = _large_contact_area(pr, cand, xs, ym, pressure)
        si, so, n = pr["si"], eng.offsets[pr["si"]], 3 * eng.sizes(pr["si"])
        force = contact_force[so:so + n].reshape(-1, 3).sum(axis=0)
        coords = eng.systems[si]["p"][nodes]
        if friction is None:
            surfaces.append(ContactSurface3DResult(nodes, coords, lam, gap, gap / w,
                                                   nodes[active[a:b][keep]], force, float(area)))
        else:
            lam_t3, nrm, dslip3, slip_total = friction
            codes = np.where(active, np.where(stick, 1, 2), 0)[a:b][keep]
            surfaces.append(FrictionalContactSurface3DResult(
                nodes, coords, nrm[a:b][keep], lam, lam_t3[a:b][keep], gap, gap / w, dslip3[a:b][keep],
                dslip3[a:b][keep] / w[:, None], slip_total[a:b][keep].copy(), codes.astype(np.int8), force,
                float(area), float(w[codes == 1].sum())))
    disp, strain, stress, applied, react, cforce = [], [], [], [], [], []
    for s, body, o, n in zip(d["systems"], d["bodies"], d["offsets"][:-1], d["sizes"]):
        ub = u[o:o + n].reshape(-1, 3)
        eps, sig = _elasticity3d.strain_stress(body.mesh, ub, s["gradients"], s["shear"], s["lame"])
        disp.append(ub)
        strain.append(eps)
        stress.append(sig)
        applied.append(f[o:o + n].reshape(-1, 3))
        react.append(reaction[o:o + n].reshape(-1, 3))
        cforce.append(contact_force[o:o + n].reshape(-1, 3))
    comp = float(np.max(np.abs(lam_n * geo["gap"]), initial=0.0))
    hist = _large_history(eng, history)
    common = (tuple(disp), tuple(strain), tuple(stress), tuple(applied), tuple(react), tuple(cforce),
              tuple(surfaces))
    tail = (iterations, comp, tuple(float(v) for v in residuals), tuple(float(v) for v in lengths),
            tuple(bool(v) for v in topo_changes), float(floor), bool(at_floor), int(frozen_steps), bool(fixed_topology))
    if friction is None:
        hist = tuple(tuple(per[0] for per in step) for step in hist)
        return LargeSlidingContactStep3DResult(*common, hist, *tail)
    return LargeSlidingFrictionalContactStep3DResult(*common, hist, *tail)


def _large_contact_area(pr, cand, xs, ym, pressure):
    """Area of the paired slave surface where p_h > 0, each piece's fans cut at the zero line of p_h."""
    area = 0.0
    rows = pr["row"][pr["faces"][cand["f"]]]
    for p, labels in enumerate(cand["labels"]):
        corner = pressure[rows[p]]
        if corner.max() <= 0:
            continue
        poly = cand["polygons"][p]
        s2 = cand["plane"][cand["f"][p]]
        for i in range(1, len(poly) - 1):
            tri = np.array([poly[0], poly[i], poly[i + 1]])
            ar = 0.5 * float(_area2(tri))
            if ar <= 0:
                continue
            bary = _barycentric(s2, tri)
            area += _positive_area(bary @ corner, ar)
    return area


def solve_large_sliding_contact_3d(steps, *, linear_solver="direct"):
    """Solve frictionless small-strain contact of P1 tetrahedral elastic bodies with large sliding.

    steps: a sequence of ContactLoadStep3D (same meshes, materials, prescribed DOFs, pair structure and rigid
    surface nodes and triangles in every step; prescribed displacements, loads and rigid translations change).
    Pairing, normals, gaps and mortar integrals are evaluated in the current configuration and linearised
    completely; each step is one semismooth Newton iteration. linear_solver: "direct" only in this stage. Returns
    a LargeSlidingContact3DResult. Raises ContactConvergenceError when a step does not settle within 50
    iterations, and ValueError for a body not held against rigid motion by its own prescribed_displacement, for
    steps whose structure differs, for overlapping master projections or for linear_solver="amg".
    """
    return _large_solve(steps, None, linear_solver)


def solve_large_sliding_frictional_contact_3d(steps, *, friction_coefficient, linear_solver="direct"):
    """Solve small-strain Coulomb frictional contact of P1 tetrahedral elastic bodies with large sliding.

    As solve_large_sliding_contact_3d, with friction_coefficient a scalar >= 0 or one value per pair. The slip
    increment is the objective mortar slip from the previous step's converged positions (the reference
    configuration before the first step), in nodal tangent frames of the current slave surface. Returns a
    LargeSlidingFrictionalContact3DResult.
    """
    _no_live("friction_coefficient", friction_coefficient)
    return _large_solve(steps, friction_coefficient, linear_solver)
