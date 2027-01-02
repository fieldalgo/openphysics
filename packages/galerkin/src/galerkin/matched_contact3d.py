# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Frictionless small-strain contact of P1 tetrahedral bodies whose contact faces match node for node, the bodies held
by their supports and their contacts together.

The faces of each contact pair coincide vertex for vertex at the start (a mesh split along the contact, as a CAD mesh
of two touching parts gives), so the pairing is exact and the gap starts at zero. The first side of a pair is the slave:
the pressure, the gap and the normal are taken on it. With n the outward unit normal of the slave (the caller's, at
each quadrature point, or else the facet's), psi_i the hat of slave vertex i and G the matrix of the weighted gaps,

    g_i = integral of psi_i (u_master - u_slave) . n,   K u = f + G^T p,   g >= 0,  p >= 0,  p_i g_i = 0.

The pressure is linear on the slave faces, at their vertices, compressive positive.

Holding. A body may have no support of its own where contacts hold it. Before the solve, the rigid motions of all the
bodies of the contact pairs together that move no supported component and no contact vertex along its normal (every
vertex counted as pressing) must be none (``ContactHoldingError`` reason "free"), and pressures that are not negative
must be able to balance the load over the rigid motions the supports leave free, a linear programme (reason "lifts").
After the solve, the motions that move no supported component, no pressing vertex and close no touching vertex must be
none (reason "unfixed": an equilibrium exists, but where the bodies sit along the motion is not decided).

Solution: the primal-dual active set, started from every vertex pressed. One Cholesky factor of
K + r G^T W^-1 G (W the vertices' areas, r a stiffness per length) serves every set; the pressures are found by
GMRES, each step one solve with that factor, passing sets to a rough tolerance and the last to a tight one. The matrix
is positive definite whenever the supports and every contact pressed hold the bodies, which the check before the solve
ensures. Where the sets would not settle (a set seen before, a set whose pressures do not converge, or ``SET_LIMIT``
(200) sets passed) the least-energy set is taken once (``_Once._least``); where it cannot be, or does not settle within
``FINISH_SETS`` more sets, ``ContactConvergenceError``.

The body's mesh sets the element order: Mesh3D four-node tetrahedra, QuadraticMesh3D or CurvedMesh3D ten-node ones
(the pressure on the vertices at both orders). Limits of this stage: no friction, large sliding, thermal strain, self contact, or faces that
do not touch at the start. Every body in a contact pair must be one connected piece. See
docs/packages/galerkin/matched_contact3d.md.
"""
from __future__ import annotations

import math
import time
import warnings
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import linprog
from scipy.spatial import cKDTree

from . import _elasticity3d
from ._curved_bulk3d import CurvedBulk
from .core.quadrature import tetrahedron_conical_rule
from ._contact_patch import warn_patch
from ._public import ResultSurface, refuse_text
from ._quadratic_bulk3d import QuadraticBulk
from .contact2d import ContactConvergenceError
from .contact3d import ContactPair3D, ElasticBody3D
from .core.cholesky import Fronts, NotPositive
from .curved_mesh3d import CurvedMesh3D
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["ContactHoldingError", "ContactTimeLimitError", "CurvedContactWarning", "MatchedContactSurface3DResult", "MatchedContact3DResult",
           "solve_matched_contact_3d", "ContactConvergenceError", "patch_normals"]

#: nodes of the two sides of a pair coincide when they are within this share of the bodies' size
MATCH = 1e-9
#: a rigid motion is free when its singular value in the holding check is at most this share of the largest
FREE = 1e-9
#: a component of a free motion below this share of its row's largest (rotations times the body's size) is zero
ROUND = 1e-6
#: after the solve a vertex touches when its gap is at most this share of the largest displacement, and presses when
#: its pressure is above this share of the largest pressure (without the floor such cases cycled; with it they settled
#: in 2 or 3 sets)
TOUCH = 1e-9
PRESS = 1e-9
#: r, the weight of the gaps in the factored matrix, times this when some rigid motion is held by contact alone
#: (times 1 otherwise). The open vertices' rows of the pressures' operator have their smallest eigenvalue near 7e-4 / r
#: (relative), the pressing ones near 0.1 r: on CAD meshes of two plates, the upper one held along z by the contact
#: alone, r times 0.1 took 29 GMRES solves per set on 4,115 contact vertices (69 at r times 1) and 2,120 solves in
#: 1,461 s on 14,117 (4,842 and about 2,700 s); on the same plates both held by supports r times 0.1 took 231 solves
#: (122 at r times 1), which those keep
CONTACT_HELD_WEIGHT = 0.1
#: second order without a factor (``before_factorization``): at most this many MINRES steps per solve; the last set's
#: answer corrected on its true residuals by MINRES to this tolerance, at most this many times
STEP_LIMIT = 5000
REFINE, REFINE_LIMIT = 1e-6, 30
#: GMRES tolerances of the pressures: passing sets, the last set
ROUGH, TOLERANCE = 1e-4, 1e-11
#: a caller's normal more than this (rad) from the facet's somewhere on a pair: the face is curved
CURVED = 1e-6
#: the most active sets tried before the least-energy set (a set seen before, a cycle, takes it sooner). Measured on CAD meshes of two plates:
#: bodies held by their supports settle in 6 or 7 sets up to 14,117 contact vertices; a plate held along z by the
#: contact alone, pressed off its middle, took 15 sets at 1,347 vertices, 19 at 4,115 and 61 at 14,117, with the right
#: answer: a large contact that alone holds a body can take tens of sets, and a slow answer is kept over none
SET_LIMIT = 200
#: the sets tried after the least-energy set is taken (``_Once._least``) before the solve is refused
FINISH_SETS = 20
#: the most contact rows for which the least-energy set is sought: its dense arrays take about 5 x 8 n^2 bytes (160 MB
#: here) and its time grows as about n^3 (15 s at 1,936 rows, ``_Once._least``); above it the solve is refused as before
FINISH_ROWS = 2000
#: the collapsed Gauss rule on each contact triangle, exact to degree 2 n - 2
RULE_POINTS = 5
#: the conical product rule on each curved ten-node element of a contact solve, n^3 points exact to degree 2 n - 1
#: (27, degree 5), where the curved elements' own rule is exact to degree 3. On a pin with a 1 mm fillet in its hole,
#: coarse curved elements, the side force moved from 1.7e-4 below an independent converged value to 2e-6 (degree 7,
#: 64 points: 4e-7); the largest model of the contact sweep took 36.8 s against 36.6 s
VOLUME_RULE_N = 3


class ContactHoldingError(ValueError):
    """The supports and the contacts do not hold the bodies.

    ``reason``: "free" (before the solve, a rigid motion moves no support and no contact vertex), "lifts" (before the
    solve, no pressures that are not negative balance the load) or "unfixed" (after the solve, the supports, the
    pressing vertices and the touching ones leave a rigid motion). ``free`` (k, B, 6): a basis of the motions left free
    (for "lifts", the motion along which the load does work), each row a rigid motion of every body: (tx, ty, tz) in m
    per unit and (rx, ry, rz) in rad about the body's ``centroids`` (B, 3) m, rows in reduced row echelon form in body
    order. ``one_way``: some motion is free in one sense only. ``bodies``: the bodies that move in any row.
    """

    def __init__(self, message, reason, free, one_way, centroids):
        super().__init__(message)
        self.reason, self.free, self.one_way, self.centroids = reason, free, bool(one_way), centroids
        self.bodies = tuple(int(b) for b in np.flatnonzero(np.abs(free).max(axis=(0, 2)) > 0)) if len(free) else ()


class ContactTimeLimitError(RuntimeError):
    """The solve stopped itself at its ``duration``: ``duration`` (s) from the call to the stop, ``sets`` active sets begun,
    ``inner_solves`` solves with the contact's matrix (by its factor or by iteration) and ``inner_iterations``
    MINRES steps in them (0 with a factor), ``set_size`` contact vertices in the set being solved, and
    ``history`` the sets tried, as ``ContactConvergenceError`` gives them."""

    def __init__(self, message, *, duration, sets, inner_solves, inner_iterations, set_size, history=None):
        refuse_text("duration", duration)
        super().__init__(message)
        self.duration, self.sets, self.inner_solves = float(duration), int(sets), int(inner_solves)
        self.inner_iterations, self.set_size, self.history = int(inner_iterations), int(set_size), history


class CurvedContactWarning(UserWarning):
    """A contact pair on a curved face (the caller's normals are not the facets') solved with first-order elements:
    its vertex pressures are rough there, while its total force and contact area can be trusted."""


@dataclass(frozen=True)
class MatchedContactSurface3DResult(ResultSurface):
    """The contact of one pair, at the slave vertices of its faces.

    ``nodes``: slave-body vertex indices; ``coordinates`` their positions (m); ``contact_pressure`` (Pa, compressive
    positive); ``weighted_gap`` g_i (m^3) and ``gap`` = g_i / integral of psi_i (m), after deformation; ``pressing`` and
    ``touching`` (bool per vertex, see ``TOUCH`` and ``PRESS``); ``contact_force`` (3,) N: the force the slave body
    receives, - integral of p n; ``normal_force`` the integral of p (N); ``contact_area`` the slave area where the linear
    pressure is positive (m^2); ``paired_area`` the area of the pair's faces (m^2).
    """
    UNITS = MappingProxyType({"coordinates": "m", "contact_pressure": "Pa", "weighted_gap": "m^3", "gap": "m",
                              "contact_force": "N", "normal_force": "N", "contact_area": "m^2", "paired_area": "m^2"})
    BASIS = "3d"

    nodes: np.ndarray
    coordinates: np.ndarray
    contact_pressure: np.ndarray
    weighted_gap: np.ndarray
    gap: np.ndarray
    pressing: np.ndarray
    touching: np.ndarray
    contact_force: np.ndarray
    normal_force: float
    contact_area: float
    paired_area: float


@dataclass(frozen=True)
class MatchedContact3DResult(ResultSurface):
    """Per body (tuples in body order): nodal displacement (N, 3) m, element strain and stress (T, 3, 3) (Pa), the
    applied load, the reaction at the prescribed components (K u - load - contact force there, zero elsewhere) and the
    nodal contact force, all (N, 3) in N. ``contact``: one MatchedContactSurface3DResult per pair; ``iterations``: the
    active sets tried; ``complementarity_residual``: max_i |p_i g_i| (N m); ``factorized``: whether the contact's matrix
    was factored (False: its solves by iteration, ``before_factorization``); ``inner_iterations``: the MINRES
    steps of those solves over all sets (0 when factored)."""
    UNITS = MappingProxyType({"displacement": "m", "strain": "1", "stress": "Pa", "applied_force": "N",
                              "reaction_force": "N", "contact_force": "N", "complementarity_residual": "N m"})
    BASIS = "3d"

    displacement: tuple
    strain: tuple
    stress: tuple
    applied_force: tuple
    reaction_force: tuple
    contact_force: tuple
    contact: tuple
    iterations: int
    complementarity_residual: float
    factorized: bool
    inner_iterations: int


# ----------------------------------------------------------------------------- bodies and pairs

def _positive_area(values, area):
    """Area of the part of a triangle where an affine function with corner values (3,) is positive (as contact3d)."""
    v = np.sort(values)
    if v[0] > 0:
        return area
    if v[2] <= 0:
        return 0.0
    if v[1] <= 0:                                                                       # one positive corner v[2]
        return area * v[2] ** 2 / ((v[2] - v[0]) * (v[2] - v[1]))
    return area * (1 - v[0] ** 2 / ((v[0] - v[1]) * (v[0] - v[2])))                    # one non-positive corner v[0]


def _with_transpose(matrix):
    """``matrix`` (canonical CSC) with the entries of its transpose's pattern that it lacks stored as explicit zeros:
    an assembled K can keep an entry on one side that rounding made exactly 0, and so dropped, on the other."""
    size = matrix.shape[0]
    own = np.repeat(np.arange(size, dtype=np.int64), np.diff(matrix.indptr)) * size + matrix.indices
    column, row = np.divmod(own, size)
    mirrored = np.sort(row * size + column)
    if np.array_equal(own, mirrored):
        return matrix
    known = np.union1d(own, mirrored)
    values = np.zeros(len(known))
    values[np.searchsorted(known, own)] = matrix.data
    column, row = np.divmod(known, size)
    return sp.csc_matrix((values, row, np.searchsorted(column, np.arange(size + 1))), shape=matrix.shape)


def _triangle_rule(n):
    """Barycentric points and weights (sum 1) of the collapsed Gauss rule, exact to degree 2 n - 2."""
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = (x + 1) / 2, w / 2
    a, b = np.meshgrid(x, x, indexing="ij")
    l1, l2 = a.ravel(), (b * (1 - a)).ravel()
    return np.column_stack([1 - l1 - l2, l1, l2]), (2 * np.outer(w, w) * (1 - a)).ravel()


def _triangle_shapes(bary, width):
    """Values (q, width) and derivatives along the second and third barycentric coordinates (the first being 1 minus
    them) of the 3 linear or 6 quadratic shape functions of a triangle, the quadratic ones at the vertices, then the
    middles of edges 01, 12 and 20."""
    l0, l1, l2 = bary.T
    if width == 3:
        one = np.ones_like(l0)
        return bary, np.column_stack([-one, one, 0 * one]), np.column_stack([-one, 0 * one, one])
    value = np.column_stack([l0 * (2 * l0 - 1), l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), 4 * l0 * l1, 4 * l1 * l2, 4 * l2 * l0])
    d1 = np.column_stack([1 - 4 * l0, 4 * l1 - 1, 0 * l0, 4 * (l0 - l1), 4 * l2, -4 * l2])
    d2 = np.column_stack([1 - 4 * l0, 0 * l0, 4 * l2 - 1, -4 * l1, 4 * l1, 4 * (l0 - l2)])
    return value, d1, d2


class ContactCurvedBulk(CurvedBulk):
    """``CurvedBulk`` with the contact solve's volume rule (``VOLUME_RULE_N``), for its stiffness, loads, stresses and
    forces alike: a contact presses on curved faces, where det J times a gradient product is more than a cubic."""

    bary, weights = tetrahedron_conical_rule(VOLUME_RULE_N)


def _body(index, body, in_pair):
    """A body's system. Its mesh sets the order: a Mesh3D is solved with four-node tetrahedra, a QuadraticMesh3D or a
    CurvedMesh3D with ten-node ones (their supports are checked on the vertices, as galerkin.elasticity3d does)."""
    if not isinstance(body, ElasticBody3D):
        raise ValueError(f"body {index}: must be an ElasticBody3D")
    mesh = body.mesh
    quadratic = not isinstance(mesh, Mesh3D)
    linear = mesh.linear_mesh if quadratic else mesh
    gradients, volumes = _elasticity3d.element_geometry(linear)
    bulk = shear = lame = None
    if quadratic:
        Bulk = ContactCurvedBulk if isinstance(mesh, CurvedMesh3D) else QuadraticBulk
        bulk = Bulk(mesh, youngs_modulus=body.youngs_modulus, poisson_ratio=body.poisson_ratio,
                    body_force_density=body.body_force_density, traction=body.traction)
        k, load = bulk.stiffness.tocsr(), np.asarray(bulk.applied, float)
    else:
        _, _, shear, lame = _elasticity3d.elastic_moduli(mesh, body.youngs_modulus, body.poisson_ratio)
        k = _elasticity3d.stiffness_matrix(mesh, gradients, volumes, shear, lame).tocsr()
        load = np.asarray(_elasticity3d.applied_load(mesh, volumes, body.body_force_density, body.traction), float)
    prescribed = _elasticity3d.constrained_dofs(mesh, body.prescribed_displacement, allow_rigid_modes=True)
    if in_pair:
        if _elasticity3d.solid_components(linear)[0] != 1:
            raise ValueError(f"body {index}: a body in a contact pair must be one connected piece; give each piece as a body")
    else:
        vertices = {key: value for key, value in body.prescribed_displacement.items() if int(key[0]) < linear.num_nodes}
        try:
            held = _elasticity3d.constrained_dofs(linear, vertices)
        except ValueError as exc:
            if "rigid-body modes" in str(exc):
                raise ValueError(f"body {index}: it is in no contact pair and its prescribed_displacement does not hold "
                                 "it against rigid motion") from exc
            raise
        try:
            _elasticity3d.refuse_free_parts(linear, held)
        except ValueError as exc:
            raise ValueError(f"body {index}: {exc}") from None
    fixed = np.fromiter(prescribed, dtype=int, count=len(prescribed))
    values = np.fromiter(prescribed.values(), dtype=float, count=len(prescribed))
    order = np.argsort(fixed)
    x = np.asarray(mesh.nodes, float)
    corners = np.asarray(linear.nodes, float)
    centroid = np.einsum("t,ti->i", volumes, corners[linear.tets].mean(axis=1)) / volumes.sum()
    return dict(mesh=mesh, x=x, gradients=gradients, shear=shear, lame=lame, bulk=bulk, k=k, load=load.ravel(),
                fixed=fixed[order], values=values[order], centroid=centroid, order=2 if quadratic else 1,
                size=float(np.linalg.norm(np.ptp(x, axis=0))) / 2)


def _sides(index, pair, count):
    if not isinstance(pair, ContactPair3D):
        raise ValueError(f"contact pair {index}: must be a ContactPair3D")
    out = []
    for name in ("slave", "master"):
        try:
            body, tag = getattr(pair, name)
            body = int(body)
        except (TypeError, ValueError):
            raise ValueError(f"contact pair {index}: {name} must be (body index, tagged_faces tag)") from None
        if not 0 <= body < count:
            raise ValueError(f"contact pair {index}: {name} body index out of range")
        out.append((body, tag))
    if out[0][0] == out[1][0]:
        raise ValueError(f"contact pair {index}: self contact (slave and master in one body) is not supported")
    return out


def _faces(index, system, tag, name):
    mesh = system["mesh"]
    if not isinstance(tag, str) or tag not in mesh.tagged_faces:
        raise ValueError(f"contact pair {index}: {name} tagged_faces tag {tag!r} not found")
    faces = np.asarray(mesh.tagged_faces[tag], dtype=int)
    width = 6 if system["order"] == 2 else 3
    if faces.ndim != 2 or faces.shape[1] != width or not len(faces):
        raise ValueError(f"contact pair {index}: {name} tag {tag!r} must hold (F, {width}) face nodes")
    return faces


def _match(index, slave, master, faces, master_faces, size):
    """The master faces, vertex for vertex opposite the slave faces: (F, 3) master node indices."""
    tol = MATCH * size
    nodes = np.unique(master_faces)
    distance, near = cKDTree(master["x"][nodes]).query(slave["x"][faces.ravel()])
    if np.any(distance > tol):
        raise ValueError(f"contact pair {index}: its slave and master faces do not coincide node for node (a slave vertex "
                         f"is {distance.max():.3g} m from every master vertex); this solver takes matched meshes only")
    twins = nodes[near].reshape(faces.shape)
    own = np.sort(master_faces[:, :3], axis=1)                                       # the faces by their vertices
    found = np.sort(twins[:, :3], axis=1)
    key = lambda t: (t[:, 0] * (len(master["x"]) + 1) + t[:, 1]) * (len(master["x"]) + 1) + t[:, 2]   # noqa: E731
    if len(own) != len(found) or not np.array_equal(np.unique(key(own)), np.unique(key(found))) or len(np.unique(key(found))) != len(found):
        raise ValueError(f"contact pair {index}: its slave and master faces do not coincide face for face")
    return twins


# ----------------------------------------------------------------------------- the gap matrix

def _pair(index, pair, systems, offsets, size, normals):
    (si, stag), (mi, mtag) = _sides(index, pair, len(systems))
    slave, master = systems[si], systems[mi]
    faces = _faces(index, slave, stag, "slave")
    twins = _match(index, slave, master, faces, _faces(index, master, mtag, "master"), size)
    # the faces' map from the reference triangle, through their 3 or 6 nodes: points, area weights and normals
    bary, weight = _triangle_rule(RULE_POINTS)
    value, d1, d2 = _triangle_shapes(bary, faces.shape[1])
    p = slave["x"][faces]                                                               # (F, nodes, 3)
    points = np.einsum("qc,fci->qfi", value, p)
    cross = np.cross(np.einsum("qc,fci->qfi", d1, p), np.einsum("qc,fci->qfi", d2, p))
    jac = np.linalg.norm(cross, axis=-1)                                                # twice the area per reference area
    n = cross / jac[..., None]
    w = weight[:, None] * jac / 2                                                       # (q, f) area weights
    area = w.sum(axis=0)
    # the winding of tagged_faces gives the outward normal, as in galerkin.contact3d
    curved = False
    if normals is not None:
        asked = (points.reshape(-1, 3), np.ascontiguousarray(n).reshape(-1, 3))
        if getattr(normals, "takes_faces", False):
            # each point's slave face, as an index into the slave tag's faces (the points are (q, F) in that order)
            given = normals(*asked, faces=np.tile(np.arange(faces.shape[0]), points.shape[0]))
        else:
            given = normals(*asked)
        given = np.asarray(given, dtype=float)
        if given.shape != (points.size // 3, 3) or not np.all(np.isfinite(given)):
            raise ValueError(f"contact pair {index}: its normals must return finite (Q, 3) vectors for the (Q, 3) points")
        length = np.linalg.norm(given, axis=1)
        if np.any(np.abs(length - 1) > 1e-6):
            raise ValueError(f"contact pair {index}: its normals must be unit vectors")
        given = given.reshape(points.shape)
        facing = np.einsum("qfi,qfi->qf", given, n)
        # the sign once for the pair: the normals weighed by the area must point out of the slave body; a point may lie
        # past a right angle from its facet (a sliver near a cone's apex), where the caller's normal is still right
        if not float(np.einsum("qf,qf->", w, facing)) > 0.0:
            raise ValueError(f"contact pair {index}: its normals must point out of the slave body, as its faces' winding "
                             "does (weighed by the faces' areas)")
        curved = bool(slave["order"] == 1 and np.arccos(np.clip(facing, -1, 1)).max() > CURVED)
        n = given
    corners = faces[:, :3]
    rows, rowof = np.unique(corners, return_inverse=True)                                # the pressure at the vertices
    rowof = rowof.reshape(corners.shape)
    part = np.einsum("qf,qa,qc,qfi->faci", w, bary, value, n, optimize=True)           # row a, node c, component i
    count = offsets[-1]
    cols = lambda body, tri: (offsets[body] + 3 * tri[:, None, :, None] + np.arange(3)).astype(np.int64)  # noqa: E731
    r = np.broadcast_to(rowof[:, :, None, None], part.shape).ravel()
    G = (sp.coo_matrix((part.ravel(), (r, np.broadcast_to(cols(mi, twins), part.shape).ravel())), shape=(len(rows), count))
         - sp.coo_matrix((part.ravel(), (r, np.broadcast_to(cols(si, faces), part.shape).ravel())), shape=(len(rows), count))).tocsr()
    vertex = np.zeros(len(rows))
    np.add.at(vertex, rowof, np.einsum("qf,qa->fa", w, bary))
    twin = np.zeros(len(rows), dtype=int)
    twin[rowof.ravel()] = twins[:, :3].ravel()
    # the normal at each vertex (its hat-weighted mean) and the rows of the relative normal motion there, pointwise
    normal = np.zeros((len(rows), 3))
    np.add.at(normal, rowof, np.einsum("qf,qa,qfi->fai", w, bary, n))
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    r3 = np.repeat(np.arange(len(rows)), 3)
    D = (sp.coo_matrix((normal.ravel(), (r3, (offsets[mi] + 3 * twin[:, None] + np.arange(3)).ravel())), shape=(len(rows), count))
         - sp.coo_matrix((normal.ravel(), (r3, (offsets[si] + 3 * rows[:, None] + np.arange(3)).ravel())), shape=(len(rows), count))).tocsr()
    return dict(slave=si, master=mi, faces=faces, rowof=rowof, nodes=rows, twin=twin, G=G, D=D, weight=vertex, area=area,
                curved=curved, links=(faces.ravel(), twins.ravel()))


# ----------------------------------------------------------------------------- holding

def _values(A):
    """Every singular value (zeros for missing rows) and the right vectors of a matrix of few columns."""
    A = np.asarray(A)
    if A.shape[0] > A.shape[1]:
        A = np.linalg.qr(A, mode="r")
    _, s, V = np.linalg.svd(A, full_matrices=True)
    return np.concatenate([s, np.zeros(A.shape[1] - len(s))]), V


def _rigid(systems, offsets, contact_bodies):
    """The rigid motions of the contact bodies that their supports leave: a sparse basis R (dofs, k), each body's six
    motions scaled to a unit at its size, and for each column its body and its (6,) motion in those units."""
    blocks, owner, motion = [], [], []
    for b in contact_bodies:
        s = systems[b]
        x, c, size = s["x"], s["centroid"], s["size"]
        nodes = np.arange(len(x))
        local = np.zeros((3 * len(x), 6))
        for k in range(3):
            local[3 * nodes + k, k] = 1.0
            turn = np.cross(np.eye(3)[k], (x - c) / size)
            for i in range(3):
                local[3 * nodes + i, 3 + k] = turn[:, i]
        V = np.eye(6)
        if len(s["fixed"]):
            sv, right = _values(local[s["fixed"]])
            V = right[sv <= FREE * max(sv[0], 1e-300)].T
        if not V.shape[1]:
            continue
        block = sp.csr_matrix(local @ V)
        blocks.append(sp.vstack([sp.csr_matrix((offsets[b], V.shape[1])), block,
                                 sp.csr_matrix((offsets[-1] - offsets[b + 1], V.shape[1]))]))
        owner += [b] * V.shape[1]
        motion.append(V.T)
    if not blocks:
        return sp.csr_matrix((offsets[-1], 0)), np.zeros(0, int), np.zeros((0, 6))
    return sp.hstack(blocks).tocsr(), np.array(owner), np.vstack(motion)


def _physical(Z, owner, motion, systems, count, keep_sign=False):
    """Motions Z (k, columns of R) as rigid motions of every body (k, B, 6): translation per unit, rotation in rad about
    the centroid, in reduced row echelon form in body order. The elimination runs on rotations times the body's size,
    so that both kinds compare; an entry below ``ROUND`` of its row's largest there is taken as zero."""
    scaled = np.zeros((Z.shape[0], count, 6))
    size = np.array([s["size"] for s in systems])
    for j, b in enumerate(owner):
        scaled[:, b] += Z[:, j, None] * motion[j]
    flat = scaled.reshape(len(scaled), -1)
    if keep_sign:                                                                     # one certificate: its sense kept
        flat = flat / np.maximum(np.abs(flat).max(axis=1, keepdims=True), 1e-300)
        flat[np.abs(flat) <= ROUND] = 0.0
        out = flat.reshape(scaled.shape).copy()
        out[:, :, 3:] /= size[None, :, None]
        flat = out.reshape(len(out), -1)
        lead = np.array([abs(r[np.flatnonzero(r)[0]]) for r in flat])
        return (flat / lead[:, None]).reshape(out.shape)
    row = 0
    for col in range(flat.shape[1]):                                                  # Gauss-Jordan, partial pivoting
        if row == len(flat):
            break
        flat = flat / np.maximum(np.abs(flat).max(axis=1, keepdims=True), 1e-300)
        flat[np.abs(flat) <= ROUND] = 0.0
        pivot = row + int(np.argmax(np.abs(flat[row:, col])))
        if flat[pivot, col] == 0:
            continue
        flat[[row, pivot]] = flat[[pivot, row]]
        flat[row] /= flat[row, col]
        others = np.arange(len(flat)) != row
        flat[others] -= np.outer(flat[others, col], flat[row])
        row += 1
    flat = flat / np.maximum(np.abs(flat).max(axis=1, keepdims=True), 1e-300)
    flat[np.abs(flat) <= ROUND] = 0.0
    out = flat.reshape(scaled.shape).copy()
    out[:, :, 3:] /= size[None, :, None]                                              # rotations in rad
    flat = out.reshape(len(out), -1)
    lead = np.array([r[np.flatnonzero(r)[0]] for r in flat])
    return (flat / lead[:, None]).reshape(out.shape)


def _describe(free, centroids):
    parts = []
    for row in free:
        moves = []
        for b in np.flatnonzero(np.abs(row).max(axis=1) > 0):
            t, r = row[b, :3], row[b, 3:]
            moves.append(f"body {b} " + (f"turns about {np.round(r / np.linalg.norm(r), 6).tolist()} through "
                                         f"{np.round(centroids[b], 9).tolist()}" if np.linalg.norm(r) > 1e-9
                                         else f"moves along {np.round(t / np.linalg.norm(t), 6).tolist()}"))
        parts.append(" with ".join(moves))
    return "; ".join(parts)


def _lifts(C, D, R, f):
    """Whether no pressures that are not negative balance ``f`` on the motions R (the weighted gaps C, as the solve
    holds them); and then the motion (columns of R) along which the load does work and that closes no contact vertex:
    the relative normal motion D at each vertex not negative, or, where no such motion does work, the weighted gaps."""
    A = np.asarray((R.T @ C.T).todense())                                               # (k, vertices): rigid work of p
    b = -(R.T @ f)
    scale, size = max(np.abs(A).max(), 1e-300), max(np.abs(b).max(), 1e-300)
    if np.abs(b).max() <= 1e-300:
        return False, None
    done = linprog(np.ones(A.shape[1]), A_eq=A / scale, b_eq=b / size, bounds=(0, None), method="highs")
    if done.status == 0:
        return False, None
    # the certificate: maximize f . R z with no vertex closing, |z| <= 1
    for rows in (D, C):
        gaps = np.asarray((rows @ R).todense())
        gaps = gaps / max(np.abs(gaps).max(), 1e-300)
        done = linprog(-(R.T @ f) / size, A_ub=-gaps, b_ub=np.zeros(len(gaps)), bounds=(-1, 1), method="highs")
        if done.status == 0 and -done.fun > 1e-9:
            return True, done.x
    return True, done.x


def _after(C, D, R, pressing, touching):
    """After the solve: the motions (columns of R) that move no pressing vertex and close no touching one, as (a basis
    Z (k, columns), one way). Where some of them go one way only, Z is that one-way motion alone, in its free sense:
    it keeps the relative normal motion at every touching vertex (pointwise, D) not negative and opens one."""
    N = R.shape[1]
    Cr = C @ R
    Cr = np.asarray(Cr.todense()) if sp.issparse(Cr) else np.asarray(Cr)
    Z = np.eye(N)
    if pressing.any():
        s, V = _values(Cr[pressing])
        Z = V[s <= FREE * max(s[0], 1e-300)].T
    if not Z.shape[1]:
        return np.zeros((0, N)), False
    A = Cr[touching] @ Z
    if not len(A):
        return Z.T, False
    s, V = _values(A)
    both = V[s <= FREE * max(s[0], 1e-300)]
    # a one-way motion: the touching vertices' pointwise normal motion >= 0 with some > 0, the box keeping it bounded
    Dr = D @ R
    Dz = (np.asarray(Dr.todense()) if sp.issparse(Dr) else np.asarray(Dr))[touching] @ Z
    Dz = Dz / max(np.abs(Dz).max(), 1e-300)
    done = linprog(-Dz.sum(axis=0), A_ub=np.vstack([-Dz, Dz]), b_ub=np.concatenate([np.zeros(len(Dz)), np.ones(len(Dz))]),
                   bounds=(-1e3, 1e3), method="highs")
    if done.status == 0 and -done.fun > 1e-9:
        return (Z @ done.x)[None], True
    return (Z @ both.T).T, False


# ----------------------------------------------------------------------------- the solve

class _Saddle:
    """Second order without a factor: for each active set A, u and the set's pressures together from
    [S_A  -G_A^T; -G_A  0], S_A = K + r G_A^T W_A^-1 G_A (only the set's rows added, so the others carry no pressure),
    by MINRES preconditioned by diag(the two-level cycle of the second-order structural solve built on S_A, W_A / r), in
    unknowns scaled by (diag(S_A)^-1/2, (r / w)^1/2). Passing sets to ``ROUGH``, then ``TOLERANCE``; the last set's
    answer is then corrected on the true residuals of both blocks until the equilibrium of the free components is
    within ``TOLERANCE`` of the largest of the load and G^T p and the set's gaps within ``TOLERANCE`` of the largest
    displacement. Each MINRES step is one cycle."""

    def __init__(self, K, G, w, free, r, held, coordinates, interpolation, clock):
        self.K, self.G, self.w, self.free, self.r = K, G, w, free, r
        self.Gf = G[:, free].tocsr()
        self.held, self.coordinates, self.interpolation, self.clock = held, coordinates, interpolation, clock

    def _system(self, rows):
        from . import _amg
        GA = self.G[rows]
        S_full = (self.K + self.r * (GA.T @ sp.diags(1 / self.w[rows]) @ GA)).tocsr()
        cycle, _ = _amg.two_level_elastic_preconditioner(S_full, self.held, self.coordinates, self.interpolation)
        S = S_full[self.free][:, self.free].tocsr()
        return S, GA[:, self.free].tocsr(), cycle

    def _minres(self, system, rows, b, x0, rtol):
        S, GA, cycle = system
        n, m, w = S.shape[0], len(rows), self.w[rows]
        du, dp = 1 / np.sqrt(S.diagonal()), np.sqrt(self.r / w)
        D = np.concatenate([du, dp])

        def matvec(v):
            return D * np.concatenate([S @ (du * v[:n]) - GA.T @ (dp * v[n:]), -(GA @ (du * v[:n]))])

        def precondition(v):
            return np.concatenate([cycle(v[:n] / du) / du, v[n:]])
        count = [0]

        def step(_):
            count[0] += 1
            self.clock.check(count[0])
        self.clock.check()
        self.clock.solves += 1
        A = spla.LinearOperator((n + m,) * 2, matvec=matvec, dtype=float)
        M = spla.LinearOperator((n + m,) * 2, matvec=precondition, dtype=float)
        y, info = spla.minres(A, D * b, x0=None if x0 is None else x0 / D, rtol=rtol, maxiter=STEP_LIMIT, M=M,
                              callback=step)
        self.clock.iterations.append(count[0])
        if info:
            raise ContactConvergenceError(f"the displacement and pressures of an active set did not reach {rtol:.0e} "
                                          f"in {STEP_LIMIT} MINRES steps", None)
        y = D * y
        return y[:n], y[n:]

    def solve(self, f, u, history, limit):
        right, gap0 = (f - self.K @ u)[self.free], self.G @ u
        able = np.asarray(abs(self.Gf).sum(axis=1)).ravel() > 1e-9 * self.w
        on, w, r = np.flatnonzero(able), self.w, self.r
        active = np.ones(len(on), bool)
        x, p = np.zeros(len(self.free)), np.zeros(len(w))
        seen, now = [active.copy()], ROUGH
        for iteration in range(1, limit + 1):
            history(on[active])
            self.clock.sets, self.clock.set_size = iteration, int(active.sum())
            rows = on[active]
            system = None                                                               # the last set's matrix and cycle go first
            system = self._system(rows)
            b = np.concatenate([right - r * (system[1].T @ (gap0[rows] / w[rows])), gap0[rows]])
            x, pA = self._minres(system, rows, b, np.concatenate([x, p[rows]]), now)
            p = np.zeros(len(w))
            p[rows] = pA
            g = (gap0 + self.Gf @ x)[on]
            y = np.where(active, p[on], r * g / w[on])                                  # off the set r g / w: the gap's sign
            cut = PRESS * max(np.abs(y).max(), 1e-300)
            new = np.where(active, y > cut, y < -cut)
            if now > TOLERANCE and any(np.array_equal(new, old) for old in seen):       # an end or a cycle of rough solves
                seen, now = [active.copy()], TOLERANCE
                continue
            if np.array_equal(new, active):
                x, pA = self._refine(system, rows, right, b, x, pA)
                out = u.copy()
                out[self.free] = x
                p = np.zeros(len(w))
                p[rows] = pA
                return out, p, iteration
            if any(np.array_equal(new, old) for old in seen):
                raise ContactConvergenceError(f"the active set of iteration {iteration} was seen before", None)
            seen.append(new.copy())
            active = new
        raise ContactConvergenceError(f"the active set did not settle within {limit} iterations", None)

    def _refine(self, system, rows, right, b, x, pA):
        S, GA, _ = system
        n, w = S.shape[0], self.w[rows]
        for _ in range(REFINE_LIMIT + 1):
            ru = b[:n] - (S @ x - GA.T @ pA)
            rp = b[n:] + GA @ x
            scale = max(np.abs(right).max(), np.abs(GA.T @ pA).max(), 1e-300)
            if np.abs(ru).max() <= TOLERANCE * scale and np.abs(rp / w).max() <= TOLERANCE * max(np.abs(x).max(), 1e-300):
                return x, pA
            dx, dp = self._minres(system, rows, np.concatenate([ru, rp]), None, REFINE)
            x, pA = x + dx, pA + dp
        raise ContactConvergenceError(f"the last set's answer did not reach {TOLERANCE:.0e} in {REFINE_LIMIT} "
                                      "corrections on its true residuals", None)


def _interpolation(systems, offsets):
    """(I, coarse) from the vertices of every body to all their nodes, as galerkin._amg.vertex_interpolation gives it
    for one ten-node mesh: a vertex keeps its value, an edge node takes the mean of its edge's two vertices; a
    four-node body's nodes are all vertices. coarse: the vertices' node numbers."""
    rows, cols, vals, coarse, v0 = [], [], [], [], 0
    for b, s in enumerate(systems):
        n0 = offsets[b] // 3
        mesh = s["mesh"]
        vertices = mesh.linear_mesh.num_nodes if s["order"] == 2 else len(s["x"])
        rows.append(n0 + np.arange(vertices))
        cols.append(v0 + np.arange(vertices))
        vals.append(np.ones(vertices))
        coarse.append(n0 + np.arange(vertices))
        if s["order"] == 2:
            edges = np.asarray(mesh.edges)
            middle = n0 + vertices + np.arange(len(edges))
            for k in (0, 1):
                rows.append(middle)
                cols.append(v0 + edges[:, k])
                vals.append(np.full(len(edges), 0.5))
        v0 += vertices
    I = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(offsets[-1] // 3, v0)).tocsr()
    return I, np.concatenate(coarse)


def _weight(K, G, w, free, weight=1.0):
    """r: ``weight`` times the mean diagonal of K over the free components the contact rows touch, per the median
    vertex area (a stiffness per length); 0 with no such component."""
    Gf = G[:, free].tocsr()
    on = Gf[np.asarray(abs(Gf).sum(axis=1)).ravel() > 1e-9 * w]
    per = np.asarray(on.multiply(on).sum(axis=0)).ravel()
    touched = per > 1e-18 * max(per.max(), 1e-300) if len(per) else np.zeros(0, bool)
    return weight * K[free][:, free].diagonal()[touched].mean() / np.median(w) if touched.any() else 0.0


class _Clock:
    """The time limit of a solve: ``check()`` raises ``ContactTimeLimitError`` once ``limit`` s have passed since
    ``start`` (time.monotonic()); ``limit`` None never. Counts the sets begun, the solves and the set's size."""

    def __init__(self, start, limit):
        self.start, self.limit = start, limit
        self.sets = self.solves = self.set_size = 0
        self.iterations = []                                                             # per finished iterative solve

    def check(self, running=0):
        if self.limit is None:
            return
        elapsed = time.monotonic() - self.start
        if elapsed >= self.limit:
            done = int(sum(self.iterations)) + int(running)
            raise ContactTimeLimitError(
                f"the contact solve stopped at its time limit of {self.limit:g} s after {elapsed:.1f} s: {self.sets} active "
                f"sets begun, {self.solves} solves with the contact's matrix ({done} MINRES steps), "
                f"{self.set_size} contact vertices in the current set", duration=elapsed, sets=self.sets,
                inner_solves=self.solves, inner_iterations=done, set_size=self.set_size)


def _nonnegative(M, q, tol, start, clock):
    """lam >= 0 of the least 1/2 lam^T M lam + q^T lam, M symmetric positive semidefinite (Lawson and Hanson's
    active-set method for nonnegative least squares, on the quadratic), from the positive part of the own solution of
    the set ``start`` (a point with lam >= 0 near the answer where the sets came close): a set whose own
    solution has an entry <= 0 is left along the line from lam towards it at the first entry that reaches 0, and the
    entries at 0 leave; a set whose solution is positive takes the entry of the most negative gradient M lam + q below
    -``tol``. The value falls at every change, so it ends. A set's equations are solved by LU, in the least squares
    where they are singular. ``clock`` is checked at every set. Returns (lam, the set)."""
    n = len(q)

    def own(inside):
        z = np.zeros(n)
        if inside.any():
            sub, rhs = M[np.ix_(inside, inside)], -q[inside]
            try:
                z[inside] = np.linalg.solve(sub, rhs)
            except np.linalg.LinAlgError:
                z[inside] = np.linalg.lstsq(sub, rhs, rcond=None)[0]
        return z
    inside = np.asarray(start, bool).copy()
    z = own(inside)
    inside &= z > 0                                             # from the start set's own pressures, those above 0
    lam = np.where(inside, z, 0.0)
    for _ in range(3 * n + 10):
        clock.check()
        z = own(inside)
        if inside.any() and not (z[inside] > 0).all():
            bad = inside & (z <= 0)
            share = np.where(lam[bad] > 0, lam[bad] / np.maximum(lam[bad] - z[bad], 1e-300), 0.0)
            towards = z - lam                                   # a step to the bound of an active set, not a relaxation
            lam = lam + share.min() * towards
            out = np.flatnonzero(bad)[np.argmin(share)]
            inside &= lam > 0
            inside[out] = False
            lam[~inside] = 0.0
            continue
        lam = z
        gradient = M @ lam + q
        low = ~inside & (gradient < -tol)
        if not low.any():
            return lam, inside
        inside[int(np.argmin(np.where(low, gradient, np.inf)))] = True
    raise ContactConvergenceError("the least-energy pressures did not settle", None)


class _HeldIntoError(ContactConvergenceError):
    """After the least-energy set: the supports hold vertices of ``pair`` (its index) on both sides into each other,
    by up to ``depth`` (m), which the contact cannot part."""

    def __init__(self, message, active_set_history, pair, depth):
        super().__init__(message, active_set_history)
        self.pair, self.depth = pair, depth


def _held_into(pairs, offsets, fixed, G, u, floor):
    """``(pair, count, depth)`` for the first pair with vertices whose own components with a coefficient in their gap
    row (c_s of the vertex, c_m of its twin: the normal's components) are all held by supports and whose gap there,
    (c_s . u_s + c_m . u_m) / |c_s|, is below -``floor`` (m); None where there is none. Asked only after the
    least-energy set, whose rows such a vertex's own components cannot move."""
    held = np.zeros(len(u), bool)
    held[fixed] = True
    start = 0
    for index, pr in enumerate(pairs):
        worst, count = 0.0, 0
        for k, (node, twin) in enumerate(zip(pr["nodes"].tolist(), pr["twin"].tolist())):
            mine = offsets[pr["slave"]] + 3 * node + np.arange(3)
            theirs = offsets[pr["master"]] + 3 * twin + np.arange(3)
            row = G[start + k]
            cs, cm = row[:, mine].toarray().ravel(), row[:, theirs].toarray().ravel()
            tiny = 1e-12 * max(np.abs(cs).max(), np.abs(cm).max(), 1e-300)
            if not (held[mine[np.abs(cs) > tiny]].all() and held[theirs[np.abs(cm) > tiny]].all()):
                continue
            size = np.linalg.norm(cs)
            gap = (cs @ u[mine] + cm @ u[theirs]) / size if size > 0 else 0.0
            if gap < -floor:
                worst, count = max(worst, -gap), count + 1
        if count:
            return index, count, worst
        start += len(pr["nodes"])
    return None


class _Once:
    """One Cholesky factor of K + r G^T W^-1 G for every active set; the pressures by GMRES."""

    def __init__(self, K, G, w, free, points, groups, weight=1.0, clock=None):
        self.free, self.K, self.G, self.w = free, K, G, w
        self.clock = clock if clock is not None else _Clock(time.monotonic(), None)
        self.Gf = G[:, free].tocsr()
        self.able = np.asarray(abs(self.Gf).sum(axis=1)).ravel() > 1e-9 * w
        Kf = K[free][:, free]
        on = self.Gf[self.able]
        self.r = _weight(K, G, w, free, weight)
        S = (Kf + self.r * (on.T @ sp.diags(1 / w[self.able]) @ on)).tocsc()
        S.sum_duplicates()
        S.sort_indices()
        S = _with_transpose(S)                                                          # a K entry that rounds to 0 on one side only
        try:
            self.lu = Fronts(S, points, groups).factor(S)
        except NotPositive as exc:
            raise ValueError(f"the stiffness with every contact pressed is not positive definite ({exc}); the supports and "
                             "contacts do not hold the bodies, or an element is degenerate") from None

    def _solve(self, b):
        self.clock.check()
        self.clock.solves += 1
        return self.lu.solve(b)

    def _least(self, Gon, w, r, g_base, start):
        """The active set, y and whether it is the answer, where the sets did not settle: they came back (a cycle), a
        set's pressures did not converge or ``SET_LIMIT`` sets passed (cad_document_v17.md section 11.6); before that
        nothing of it runs. The pressures lam >= 0 of the least energy, from the contact rows' own matrix
        A = G S^-1 G^T (one solve per row with the factor): with y = lam + r g / w and g = g_base + A y, the gaps are
        g = C (g_base + A lam), C = (I - A r / w)^-1, so that M = C A (= G K^-1 G^T, symmetric) and q = C g_base;
        ``_nonnegative`` solves it from the last set ``start``. The set is the answer where its y has every sign right
        to the same tolerance as a set's; otherwise it is solved as the others. None, and the solve is refused as
        before, above ``FINISH_ROWS`` rows, where K is not regular on the free components (bodies not held by their
        supports alone) or where the dense algebra fails. Measured on a held pair of blocks, the whole of it: 441, 961,
        1,681 and 1,936 rows in 0.4, 1.9, 10.1 and 15.0 s, each settled by that set alone."""
        import scipy.linalg as sla
        n = Gon.shape[0]
        if n > getattr(self, "finish_rows", FINISH_ROWS):
            return None
        try:
            A = np.zeros((n, n))
            for first in range(0, n, 128):
                cols = Gon[first:first + 128].T.toarray()
                self.clock.check()
                self.clock.solves += cols.shape[1]
                A[:, first:first + 128] = Gon @ self.lu.solve(cols)
            A = 0.5 * (A + A.T)
            B = np.eye(n) - A * (r / w)[None, :]
            self.clock.check()
            factor = sla.lu_factor(B, check_finite=False)
            rcond, info = sla.lapack.dgecon(factor[0], np.abs(B).sum(axis=0).max(), norm="1")
            if info or not rcond > 1e-12:                                               # K singular there: not held alone
                return None
            M, q = sla.lu_solve(factor, A), sla.lu_solve(factor, g_base)
            M = 0.5 * (M + M.T)
            lam, inside = _nonnegative(M, q, 1e-12 * max(np.abs(q).max(), 1e-300), start, self.clock)
        except (np.linalg.LinAlgError, ValueError):
            return None
        g = M @ lam + q
        y = lam + r * g / w
        cut = PRESS * max(np.abs(y).max(), 1e-300)
        return inside, y, bool(np.array_equal(np.where(inside, y > cut, y < -cut), inside))

    def solve(self, f, u, history, limit):
        right, gap0 = (f - self.K @ u)[self.free], self.G @ u
        on, w, r = np.flatnonzero(self.able), self.w, self.r
        Gon = self.Gf[on]
        base = self._solve(right - r * (Gon.T @ (gap0[on] / w[on])))
        g_base = (gap0 + self.Gf @ base)[on]
        active = np.ones(len(on), bool)
        size = np.sqrt(w[on])                                                           # symmetric scaling of y and the gaps
        y = np.zeros(len(on))
        seen, now, began, iteration = [active.copy()], ROUGH, None, 0
        self.finished = False

        def finish(reason):
            """the least-energy set where the sets did not settle, or the refusal ``reason`` as before"""
            nonlocal began
            least = None if began is not None else self._least(Gon, w[on], r, g_base, active)
            if least is None:
                raise ContactConvergenceError(reason, None)
            began, self.finished = iteration, True
            return least

        def answer(active, y):
            x = base + self._solve(Gon.T @ y)
            out = u.copy()
            out[self.free] = x
            p = np.zeros(len(w))
            p[on] = np.where(active, y, 0.0)
            return out, p, iteration
        while True:
            iteration += 1
            if began is None and iteration > limit:                                     # the sets did not settle
                active, y, done = finish(f"the active set did not settle within {limit} iterations")
                history(on[active])
                if done:
                    return answer(active, y)
                seen, now = [active.copy()], TOLERANCE
                continue
            if began is not None and iteration > began + FINISH_SETS:
                raise ContactConvergenceError(f"the active set did not settle within {FINISH_SETS} sets after the "
                                              "least-energy set", None)
            history(on[active])
            self.clock.sets, self.clock.set_size = iteration, int(active.sum())

            def act(z, active=active):
                g = Gon @ self._solve(Gon.T @ (z / size))
                return np.where(active, r * g, w[on] * z / size - r * g) / size
            b = np.where(active, -r * g_base, r * g_base) / size
            z, info = spla.gmres(spla.LinearOperator((len(on),) * 2, matvec=act, dtype=float), b, x0=y * size, rtol=now,
                                 atol=0.0, restart=200, maxiter=3)
            if info:
                active, y, done = finish("the pressures of an active set did not converge (GMRES)")
                if done:
                    iteration += 1
                    history(on[active])
                    return answer(active, y)
                seen, now = [active.copy()], TOLERANCE
                continue
            y = z / size
            cut = PRESS * max(np.abs(y).max(), 1e-300)
            new = np.where(active, y > cut, y < -cut)                                   # off the set y is r g / w: the gap's sign
            if now > TOLERANCE and any(np.array_equal(new, old) for old in seen):       # an end or a cycle of rough solves
                seen, now = [active.copy()], TOLERANCE
                continue
            if np.array_equal(new, active):
                return answer(active, y)
            if any(np.array_equal(new, old) for old in seen):                           # a cycle
                active, y, done = finish(f"the active set of iteration {iteration} was seen before")
                if done:
                    iteration += 1
                    history(on[active])
                    return answer(active, y)
                seen = [active.copy()]
                continue
            seen.append(new.copy())
            active = new


def solve_matched_contact_3d(bodies, contact_pairs, *, normals=None, before_factorization=None, duration=None,
                             finish_rows=None):
    """Frictionless contact of P1 bodies on faces that match node for node; supports and contacts hold them together.

    bodies: a sequence of ``ElasticBody3D``, its mesh a Mesh3D (four-node tetrahedra) or a QuadraticMesh3D or
    CurvedMesh3D (ten-node ones). A body in a contact pair may have few or no prescribed displacements where its
    contacts hold it; a body in none must be held by its own. contact_pairs: ``ContactPair3D`` with
    slave = (body, tagged_faces tag) and master = (another body, tag), whose faces coincide vertex for vertex.
    normals: None, or one entry per pair, None or callable(points (Q, 3), facet_normals (Q, 3)) -> (Q, 3) outward unit
    normals of the slave's surface (a CAD face's own); None takes the facet normal. A callable with a true
    ``takes_faces`` attribute is also given ``faces=`` (Q,): each point's slave face, an index into the slave tag's
    ``tagged_faces`` rows, so that a caller whose faces lie on several surfaces knows which one a point is on.

    before_factorization: None or callable(unknowns) asked, when some body has ten-node elements, right before the
    factorization of the contact's matrix begins, for a caller that must know its memory first (as
    ``solve_elasticity_3d`` asks it): False, and nothing is factored; each active set's displacement and pressures are
    then found together by MINRES, preconditioned by the two-level cycle of the second-order structural solve (optional
    dependency ``galerkin[amg]``), and the last set's answer is corrected on its true residuals to ``TOLERANCE``: much
    less memory, more time. Anything else factors as without it. With four-node elements only, it is not asked.

    duration: None (no limit) or the s from the call after which the solve stops itself, between the solves with the
    contact's matrix and between their MINRES steps (a factorization under way runs to its end), by
    raising ``ContactTimeLimitError`` with the seconds used, the sets begun, the solves and iterations so far and the
    current set's size. A solve that ends in time is the same as without it.
    finish_rows: None (``FINISH_ROWS``) or the most contact rows for which the least-energy set is sought where the
    sets do not settle (its dense arrays take about 40 n^2 bytes); a caller with less memory to spare gives fewer.

    Raises ``ContactHoldingError`` when supports and contacts do not hold the bodies (before or after the solve) and
    ``ContactConvergenceError`` when the active set does not settle. Warns ``CoarseContactWarning`` or
    ``ContactPressureWarning`` (of ``galerkin.contact3d``, by its rules) for a pressing patch too few elements across or
    deep for its force or its largest pressure, and ``CurvedContactWarning`` for a pair whose
    normals are not its facets'. Returns a ``MatchedContact3DResult``.
    """
    start = time.monotonic()
    if duration is not None:
        if isinstance(duration, bool) or not isinstance(duration, (int, float, np.integer, np.floating)):
            raise TypeError("duration must be None or a number of seconds")
        duration = float(duration)
        if not math.isfinite(duration) or duration < 0.0:
            raise ValueError("duration must be finite and at least 0 s")
    bodies, contact_pairs = list(bodies), list(contact_pairs)
    if not bodies:
        raise ValueError("at least one body is required")
    if not contact_pairs:
        raise ValueError("at least one contact pair is required")
    if normals is None:
        normals = [None] * len(contact_pairs)
    normals = list(normals)
    if len(normals) != len(contact_pairs) or any(n is not None and not callable(n) for n in normals):
        raise ValueError("normals must hold one entry per contact pair, None or callable(points, facet_normals)")
    in_pair = sorted({b for i, pr in enumerate(contact_pairs) for b, _ in _sides(i, pr, len(bodies))})
    systems = [_body(i, body, i in in_pair) for i, body in enumerate(bodies)]
    offsets = np.concatenate([[0], np.cumsum([3 * len(s["x"]) for s in systems])])
    size = max(s["size"] for s in systems)
    pairs = [_pair(i, pr, systems, offsets, size, normals[i]) for i, pr in enumerate(contact_pairs)]
    for i, pr in enumerate(pairs):
        if pr["curved"]:
            warnings.warn(f"contact pair {i} lies on a curved face and is solved with first-order elements: its vertex "
                          "pressures are rough there (on a core in a ring under outside pressure 19 to 21 % off the closed "
                          "value with 32 segments round the circle); its total force and contact area can be trusted, and "
                          "second-order elements give the pressure", CurvedContactWarning, stacklevel=2)
    K = sp.block_diag([s["k"] for s in systems], format="csr")
    f = np.concatenate([s["load"] for s in systems])
    fixed = np.concatenate([offsets[b] + s["fixed"] for b, s in enumerate(systems)]).astype(np.int64)
    values = np.concatenate([s["values"] for s in systems])
    G = sp.vstack([pr["G"] for pr in pairs]).tocsr()
    w = np.concatenate([pr["weight"] for pr in pairs])
    C = sp.diags(1 / w) @ G
    centroids = np.array([s["centroid"] for s in systems])

    # before the solve: held with every contact vertex pressing, then balanced
    R, owner, motion = _rigid(systems, offsets, in_pair)
    if R.shape[1]:
        CR = np.asarray((C @ R).todense()) / np.sqrt(len(w))
        s, V = _values(CR)
        loose = s <= FREE * max(s[0], 1e-300)
        if loose.any():
            free = _physical(V[loose], owner, motion, systems, len(systems))
            raise ContactHoldingError(f"the supports and the contacts leave a rigid motion free: {_describe(free, centroids)}",
                                      "free", free, False, centroids)
        lifted, z = _lifts(C, sp.vstack([pr["D"] for pr in pairs]).tocsr(), R, f)
        if lifted:
            free = _physical(z[None], owner, motion, systems, len(systems), keep_sign=True)
            raise ContactHoldingError(f"no contact pressures balance the load, which lifts the bodies off: "
                                      f"{_describe(free, centroids)}", "lifts", free, True, centroids)

    # the solve
    free_dofs = np.setdiff1d(np.arange(offsets[-1]), fixed)
    group = np.arange(offsets[-1] // 3)
    link = sp.coo_matrix((np.ones(sum(len(pr["links"][0]) for pr in pairs)),
                          (np.concatenate([offsets[pr["slave"]] // 3 + pr["links"][0] for pr in pairs]),
                           np.concatenate([offsets[pr["master"]] // 3 + pr["links"][1] for pr in pairs]))),
                         shape=(len(group), len(group)))
    group = sp.csgraph.connected_components(link, directed=False)[1]
    points = np.vstack([s["x"] for s in systems])
    held_by_contact = bool(R.shape[1])                                                 # a rigid motion only contact holds
    if before_factorization is not None and not callable(before_factorization):
        raise TypeError("before_factorization must be None or a callable")
    iterative = None
    if before_factorization is not None and any(s_["order"] == 2 for s_ in systems):
        if before_factorization(int(len(free_dofs))) is False:
            held_mask = np.zeros(offsets[-1], dtype=bool)
            held_mask[fixed] = True
            iterative = (held_mask, points, _interpolation(systems, offsets))
    clock = _Clock(start, duration)
    weight = CONTACT_HELD_WEIGHT if held_by_contact else 1.0
    if iterative is None:
        once = _Once(K, G, w, free_dofs, points[free_dofs // 3], group[free_dofs // 3], weight, clock)
        once.finish_rows = FINISH_ROWS if finish_rows is None else min(int(finish_rows), FINISH_ROWS)
    else:
        once = _Saddle(K, G, w, free_dofs, _weight(K, G, w, free_dofs, weight), *iterative, clock)
    u = np.zeros(offsets[-1])
    u[fixed] = values
    history, rows = [], np.concatenate([[0], np.cumsum([len(pr["nodes"]) for pr in pairs])])

    def record(active):
        history.append(tuple(pr["nodes"][active[(active >= rows[i]) & (active < rows[i + 1])] - rows[i]]
                             for i, pr in enumerate(pairs)))
    try:
        u, p, iterations = once.solve(f, u, record, SET_LIMIT)
    except ContactConvergenceError as exc:
        raise ContactConvergenceError(str(exc), tuple(history)) from None
    except ContactTimeLimitError as exc:
        exc.history = tuple(history)
        raise

    # after the solve: fixed
    g = G @ u
    scale = max(np.abs(u).max(), 1e-300)
    # after the least-energy set only: a vertex whose own normal components and its twin's are held by supports can
    # neither open nor close; where they hold the two sides into each other, the contact cannot part them
    into = _held_into(pairs, offsets, fixed, G, u, TOUCH * scale) if getattr(once, "finished", False) else None
    if into is not None:
        pair, count, depth = into
        raise _HeldIntoError(f"contact pair {pair}: the supports hold {count} of its vertices on both sides into "
                                f"each other (by up to {depth:.3g} m), which the contact cannot part",
                                tuple(history), pair, depth)
    pressing = p > 0
    touching = ~pressing & (np.abs(g / w) <= TOUCH * scale)
    if R.shape[1]:
        Z, one_way = _after(C, sp.vstack([pr["D"] for pr in pairs]).tocsr(), R, pressing, touching)
        if len(Z):
            free = _physical(Z, owner, motion, systems, len(systems), keep_sign=one_way)
            raise ContactHoldingError("after the solve the supports, the pressing and the touching contact vertices leave "
                                      f"a rigid motion free{' in one sense' if one_way else ''}, along which the load does "
                                      f"no work, so where the bodies sit is not decided: {_describe(free, centroids)}",
                                      "unfixed", free, one_way, centroids)

    # the result
    contact = G.T @ p
    residual = K @ u - f - contact
    reaction = np.zeros(offsets[-1])
    reaction[fixed] = residual[fixed]
    out = dict(displacement=[], strain=[], stress=[], applied_force=[], reaction_force=[], contact_force=[])
    for b, s in enumerate(systems):
        part = slice(offsets[b], offsets[b + 1])
        ub = u[part].reshape(-1, 3)
        if s["bulk"] is not None:
            strain, stress = s["bulk"].fields(ub)[:2]
        else:
            strain, stress = _elasticity3d.strain_stress(s["mesh"], ub, s["gradients"], s["shear"], s["lame"])
        for name, value in (("displacement", ub), ("strain", strain), ("stress", stress),
                            ("applied_force", f[part].reshape(-1, 3)), ("reaction_force", reaction[part].reshape(-1, 3)),
                            ("contact_force", contact[part].reshape(-1, 3))):
            out[name].append(value)
    surfaces = []
    for i, pr in enumerate(pairs):
        rows_i = slice(rows[i], rows[i + 1])
        pi, gi, wi = p[rows_i], g[rows_i], w[rows_i]
        force = (pr["G"].T @ pi)[offsets[pr["slave"]]:offsets[pr["slave"] + 1]].reshape(-1, 3).sum(axis=0)
        corner = pi[pr["rowof"]]
        surfaces.append(MatchedContactSurface3DResult(
            nodes=pr["nodes"].copy(), coordinates=systems[pr["slave"]]["x"][pr["nodes"]].copy(), contact_pressure=pi.copy(),
            weighted_gap=gi.copy(), gap=gi / wi, pressing=pressing[rows_i].copy(), touching=touching[rows_i].copy(),
            contact_force=force, normal_force=float(wi @ pi),
            contact_area=float(sum(_positive_area(c, a) for c, a in zip(corner, pr["area"]))),
            paired_area=float(pr["area"].sum())))
        # the size of the pressing patch against its elements, by the rules of galerkin.contact3d
        # (at second order on the vertices: the corners of the faces and tetrahedra)
        moved = [(systems[b]["x"] + out["displacement"][b], np.asarray(systems[b]["mesh"].tets)[:, :4], tri)
                 for b, tri in ((pr["slave"], pr["faces"][:, :3]), (pr["master"], pr["twin"][pr["rowof"]]))]
        warn_patch(i, systems[pr["slave"]]["x"], pr["faces"][:, :3], pr["nodes"], pressing[rows_i], wi * pi, pi, moved)
    return MatchedContact3DResult(**{k: tuple(v) for k, v in out.items()}, contact=tuple(surfaces),
                                  iterations=int(iterations),
                                  complementarity_residual=float(np.abs(p * g).max()) if len(p) else 0.0,
                                  factorized=iterative is None, inner_iterations=int(sum(clock.iterations)))


# ----------------------------------------------------------------------------- normals of CAD faces

def _facing(normal):
    """callable(points, facet_normals): ``normal(points)`` turned to the side of the facets, as solve_matched_contact_3d
    takes it."""
    def oriented(points, facet_normals):
        n = normal(np.asarray(points, dtype=float))
        return n * np.where(np.einsum("ij,ij->i", n, facet_normals) < 0, -1.0, 1.0)[:, None]
    return oriented


def patch_normals(nodes):
    """Normals of a free-form face from its quadratic triangles, for ``solve_matched_contact_3d``'s normals.

    nodes (F, 6, 3): per contact triangle its three vertices, then the surface points of its edges 01, 12 and 20 (the
    CAD route's edge points). Returns callable(points, facet_normals) -> (Q, 3): at each point the unit normal of the
    quadratic triangle that holds it, turned to its facet's side. On CAD meshes this normal was 2.0e-3 rad from exact at a
    size of 1 mm and 5.0e-4 rad at 0.5 mm: second order, not exact. A turning that such a face leaves free can then look
    held: its smallest singular value in the holding check is of the order of the normal's error, above ``FREE``.
    """
    nodes = np.asarray(nodes, dtype=float)
    if nodes.ndim != 3 or nodes.shape[1:] != (6, 3) or not len(nodes) or not np.all(np.isfinite(nodes)):
        raise ValueError("nodes must be a finite (F, 6, 3) array: three vertices, then the points of edges 01, 12, 20")
    corner = nodes[:, :3]
    middle = corner.mean(axis=1)
    tree = cKDTree(middle)
    e1, e2 = corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]
    gram = np.stack([np.stack([np.einsum("ij,ij->i", e1, e1), np.einsum("ij,ij->i", e1, e2)], axis=1),
                     np.stack([np.einsum("ij,ij->i", e1, e2), np.einsum("ij,ij->i", e2, e2)], axis=1)], axis=1)
    inverse = np.linalg.inv(gram)

    def normal(x):
        k = min(8, len(middle))
        _, near = tree.query(x, k=k)
        near = near.reshape(len(x), k)
        best, where = np.full(len(x), -np.inf), np.zeros((len(x), 3))
        chosen = np.zeros(len(x), dtype=int)
        for j in range(k):
            t = near[:, j]
            d = x - corner[t, 0]
            st = np.einsum("nab,nb->na", inverse[t], np.column_stack([np.einsum("ij,ij->i", d, e1[t]), np.einsum("ij,ij->i", d, e2[t])]))
            bary = np.column_stack([1 - st.sum(axis=1), st])
            worst = bary.min(axis=1)
            take = worst > best
            best[take], where[take], chosen[take] = worst[take], bary[take], t[take]
        l0, l1, l2 = where.T
        # derivatives of the six quadratic shapes along the two free coordinates (l1, l2), l0 = 1 - l1 - l2
        d1 = np.column_stack([1 - 4 * l0, 4 * l1 - 1, np.zeros_like(l0), 4 * (l0 - l1), 4 * l2, -4 * l2])
        d2 = np.column_stack([1 - 4 * l0, np.zeros_like(l0), 4 * l2 - 1, -4 * l1, 4 * l1, 4 * (l0 - l2)])
        p = nodes[chosen]
        n = np.cross(np.einsum("nk,nki->ni", d1, p), np.einsum("nk,nki->ni", d2, p))
        return n / np.linalg.norm(n, axis=1, keepdims=True)
    return _facing(normal)
