# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""J-integral and K_I, K_II, K_III along the front of a planar crack in a 3D elasticity result.

Import this submodule explicitly; see docs/packages/galerkin/fracture3d.md for the contract.

Local frame at a point of the front: e1 in the crack plane, normal to the front, away from the crack; e2 the
crack-plane normal, from the lower to the upper side; e3 = e1 x e2 along the front. x1, x2 are the distances along
e1 and e2 and (r, theta) their polar form, so the crack faces are theta = +pi (upper) and -pi (lower).

J. For a vector field q in the crack plane that vanishes on the outer boundary of its support, is tangent to every
exterior face it touches and has the value q on the front,

    integral over the front of J (q . e1) ds = integral of (sigma_ij u_i,k - W delta_jk) q_k,j dV,   W = sigma:eps / 2

in a homogeneous elastic body without body force or crack-face traction. This holds for any such q, so a curved
front needs no further term. q is a P1 nodal field: alpha(r) N(s) e1, alpha = 1 within r_in, 0 beyond r_out, linear
between, N the hat function of one front node. J at that node is the integral divided by the area the crack would
sweep, integral of q . e1 ds over the front polygon.

K. The interaction integral with an auxiliary field (u^a, sigma^a, eps^a) of unit K_I, K_II or K_III. The auxiliary
stress and displacement are the plane-strain and antiplane near-tip fields written in the frame above, carried along
the circle that osculates the front at the node (curvature kappa, positive when the centre lies on the crack's
side), and eps^a = S:sigma^a. With h = 1 + kappa x1 the frame turns as d e1/ds = kappa e3, d e3/ds = -kappa e1, so

- the displacement gradient gains u_1,3 = -kappa u3 / h and u_3,3 = kappa u1 / h, which eps^a does not have:
  D = sym(grad u^a) - eps^a has D_33 = kappa u1 / h and D_13 = -kappa u3 / (2 h);
- sigma^a is not in equilibrium: div sigma^a = (kappa / h) ((s11 - s33) e1 + s12 e2 + 2 s13 e3) = f.

Taking the divergence of P_jk = sigma_ij u^a_i,k + sigma^a_ij u_i,k - sigma:eps^a delta_jk gives

    I = integral of P_jk q_k,j dV + integral of (sigma_ij D_ij,k + f_i u_i,k) q_k dV - integral of P_jk q_k n_j dA.

sigma^a is traction-free on the crack faces, so the last integral, over the exterior faces the support of q touches,
is left only on the flat faces at which a front ends: the auxiliary field does not satisfy their conditions, whether
they are free or symmetry planes (J has no such term, because the result does).

Symmetry planes. A front may end at a right angle on a face that holds only the normal displacement (a symmetry plane)
or only the tangential one (an antisymmetry plane). The angle is accepted to 4 degrees, because the tangent at the end
is an estimate from three vertices; the plane's normal is then taken as the tangent. The whole body's integral is twice
the half's there: the parts odd in the distance from the plane cancel. K_I and K_II are even on a symmetry plane and
need no face integral, and K_III is 0; on an antisymmetry plane it is the other way round. The integral over the face
would be 0 for the even modes in the exact solution, but not for the finite-element stress, so it is left out and the
odd modes are set to 0.

With E' = E / (1 - nu^2) and
mu = E / (2 (1 + nu)): K_I = E' I / 2, K_II = E' I / 2, K_III = mu I, each divided by the swept area. For a straight
front kappa = 0 and the second integral vanishes.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
import warnings

import numpy as np

from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._quadratic_bulk3d import tet10_basis
from .core.checks import finite_scalar, positive_real
from .mesh3d import OUTWARD_FACES, Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["CrackFrontResult", "CrackClosureWarning", "CrackCurvatureWarning", "CrackEndWarning",
           "LinearCrackElementsWarning", "crack_front_integrals"]

_PLANAR = 1e-6          # crack faces and end faces: distance from their plane / element size at the front
_CONSISTENT = 1e-9      # stress against E, nu times strain, relative to the largest stress
_OVERLAP = 2e-2         # K_I below -_OVERLAP max|K| on the front is marked as overlapping faces
_CENTRE = 0.1           # least distance of an integration point from the front's centre of curvature / radius of curvature
_LAYERS = 1.0           # r_in must reach this many times the size of the elements at the front
_CURVED = 1.0           # factor of the curvature terms; tests inject 0
_END_FACES = 1.0        # factor of the end-face integral of the interaction integral; tests inject 0
_HELD = 1e-10           # a face holds a displacement component that varies less than this part of the largest one
_SQUARE = np.radians(4.0)   # a front within this of the normal of a symmetry plane meets it at a right angle
_PROJECT = True         # project q onto the end faces; tests inject False


class CrackClosureWarning(UserWarning):
    """K_I is negative on part of the front: the linear solution lets the crack faces overlap there."""


class CrackCurvatureWarning(UserWarning):
    """The elements of a tube reach the front's centre of curvature, where the auxiliary fields are singular: J is right, but
    K_II and K_III can be far off there."""


class CrackEndWarning(UserWarning):
    """The face at an end of the front carries a load or is held at a displacement that varies over it: that end has no
    values."""


class LinearCrackElementsWarning(UserWarning):
    """The mesh has linear tetrahedra, on which K at a crack front is far less accurate than on quadratic ones."""


@dataclass(frozen=True, eq=False)
class CrackFrontResult(ResultSurface):
    """J and the stress intensity factors at the P front nodes, one row per (r_in, r_out) of the R given.

    ``front_nodes`` (P,) are vertex numbers of the mesh, ordered along each front; ``front_index`` (P,) numbers the
    separate fronts and ``arc_length`` (P,) starts at 0 on each. ``extension_direction`` (P, 3) is e1.

    ``j_integral`` and the three stress intensity factors are averages along the front, a straight line fitted to the
    vertex values within ``front_averaging_length`` of each vertex. ``energy_release_rate``,
    (K_I^2 + K_II^2) (1 - nu^2) / E + K_III^2 (1 + nu) / E, and ``faces_overlap`` (R, P), K_I < 0 beyond 2 % of the
    front's largest |K|, are taken from the averages. The fields that begin with ``vertex_`` hold the values of single
    vertices, which scatter with the shape of the elements around them, and ``front_scatter`` (R,) is the largest
    difference of any vertex K from its average, relative to the largest |K|: a large value asks for a better mesh.

    ``front_end`` (P,) marks nodes where a front meets another face. Those of them on a symmetry or antisymmetry plane,
    ``on_symmetry_plane`` (P,), have the values of the whole body. ``end_held_unevenly`` and
    ``end_loaded`` (R, P) mark the ends with no value at all, single-vertex ones included, because their face is held at
    a displacement that varies over it or carries a load inside r_out. At every other end, such as a free surface, the
    singularity is not the square-root one, so K and J are not defined: the averages are nan there, and the numbers in
    the ``vertex_`` fields are not values to use. The averages of the other vertices, ``front_scatter`` and the largest
    |K| in ``faces_overlap`` leave these ends out.

    ``front_element_size`` (P,) is the largest distance from the front of a vertex of the tetrahedra that touch the
    front's node. ``loads_checked`` is True when both ``traction`` and ``body_force_density`` were given; the nodal
    loads of the result are checked always.
    """
    UNITS = MappingProxyType({
        "front_nodes": "1", "front_index": "1", "position": "m", "arc_length": "m", "extension_direction": "1",
        "j_integral": "N/m", "opening_stress_intensity_factor": "N/m^(3/2)",
        "sliding_stress_intensity_factor": "N/m^(3/2)", "tearing_stress_intensity_factor": "N/m^(3/2)",
        "energy_release_rate": "N/m", "vertex_j_integral": "N/m",
        "vertex_opening_stress_intensity_factor": "N/m^(3/2)", "vertex_sliding_stress_intensity_factor": "N/m^(3/2)",
        "vertex_tearing_stress_intensity_factor": "N/m^(3/2)", "front_scatter": "1", "integration_annulus_radii": "m",
        "front_element_size": "m"})
    BASIS = "3d"

    front_nodes: np.ndarray
    front_index: np.ndarray
    position: np.ndarray
    arc_length: np.ndarray
    extension_direction: np.ndarray
    j_integral: np.ndarray
    opening_stress_intensity_factor: np.ndarray
    sliding_stress_intensity_factor: np.ndarray
    tearing_stress_intensity_factor: np.ndarray
    energy_release_rate: np.ndarray
    faces_overlap: np.ndarray
    front_end: np.ndarray
    on_symmetry_plane: np.ndarray
    end_held_unevenly: np.ndarray
    end_loaded: np.ndarray
    vertex_j_integral: np.ndarray
    vertex_opening_stress_intensity_factor: np.ndarray
    vertex_sliding_stress_intensity_factor: np.ndarray
    vertex_tearing_stress_intensity_factor: np.ndarray
    front_scatter: np.ndarray
    integration_annulus_radii: np.ndarray
    front_element_size: np.ndarray
    loads_checked: bool


def _unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def _tet_rule(n):
    """(Q, 4) barycentric points and weights summing to 1: Gauss-Legendre points on the collapsed cube."""
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = (x + 1) / 2, w / 2
    a, b, c = (g.ravel() for g in np.meshgrid(x, x, x, indexing="ij"))
    wa, wb, wc = (g.ravel() for g in np.meshgrid(w, w, w, indexing="ij"))
    l1, l2 = a, (1 - a) * b
    l3 = (1 - a) * (1 - b) * c
    return np.column_stack([1 - l1 - l2 - l3, l1, l2, l3]), 6 * wa * wb * wc * (1 - a) ** 2 * (1 - b)


def _triangle_rule(n):
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = (x + 1) / 2, w / 2
    a, b = (g.ravel() for g in np.meshgrid(x, x, indexing="ij"))
    wa, wb = (g.ravel() for g in np.meshgrid(w, w, indexing="ij"))
    return np.column_stack([(1 - a) * (1 - b), a, (1 - a) * b]), 2 * wa * wb * (1 - a)


_FAR_RULE, _NEAR_RULE = _tet_rule(3), _tet_rule(6)
_FACE_RULE = _triangle_rule(8)
_G = (1 - 1 / np.sqrt(5)) / 4 + np.eye(4) / np.sqrt(5)      # degree 2: exact for J of a P2 field
_DEGREE2 = (_G, np.full(4, 0.25))


# ---- the crack in the mesh ------------------------------------------------------------------------------------------

def _edges(faces):
    """(3F, 2) sorted vertex pairs and the vertex opposite each."""
    return (np.sort(np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1),
            np.concatenate([faces[:, 2], faces[:, 0], faces[:, 1]]))


def _front_edges(upper, lower):
    """(E, 2) front edges (the crack faces' common outline) and the upper-face vertex behind each."""
    shared = np.intersect1d(upper, lower)
    if not len(shared):
        raise ValueError("crack_faces: the two faces share no vertex, so they have no crack front")
    up, behind = _edges(upper)
    low, _ = _edges(lower)
    stride = np.int64(max(upper.max(), lower.max()) + 1)
    ku, kl = up[:, 0] * stride + up[:, 1], low[:, 0] * stride + low[:, 1]
    uu, first, cu = np.unique(ku, return_index=True, return_counts=True)
    ul, cl = np.unique(kl, return_counts=True)
    common = np.intersect1d(uu[cu == 1], ul[cl == 1])
    at = first[np.searchsorted(uu, common)]
    for pairs in (up, low):
        both = np.isin(pairs, shared).all(axis=1)
        if np.any(both & ~np.isin(pairs[:, 0] * stride + pairs[:, 1], common)):
            raise ValueError("crack_faces: an element edge inside the crack joins two front vertices, so the faces are "
                             "tied along it; split the edge")
    if np.setdiff1d(shared, up[at]).size:
        raise ValueError("crack_faces: the two faces share vertices that are not on the crack front")
    return up[at], behind[at]


def _chains(edges):
    """Vertex sequences of the fronts, open ones first vertex to last, closed ones without repeating the first."""
    neighbours = {}
    for a, b in edges.tolist():
        neighbours.setdefault(a, []).append(b)
        neighbours.setdefault(b, []).append(a)
    if max(len(v) for v in neighbours.values()) > 2:
        raise ValueError("crack_faces: the crack front branches")
    left, out = set(neighbours), []
    for start in sorted(neighbours, key=lambda v: (len(neighbours[v]), v)):
        if start not in left:
            continue
        chain = [start]
        left.discard(start)
        while True:
            following = [v for v in neighbours[chain[-1]] if v in left]
            if not following:
                break
            chain.append(min(following))
            left.discard(chain[-1])
        out.append((np.array(chain), len(neighbours[start]) == 2))
    return out


@dataclass(frozen=True, eq=False)
class _Front:
    nodes: np.ndarray
    closed: bool
    points: np.ndarray
    segments: np.ndarray      # (S, 2) positions in nodes
    tangent: np.ndarray       # e3 at the nodes
    ahead: np.ndarray         # e1 at the nodes
    curvature: np.ndarray
    arc: np.ndarray


def _front(chain, closed, nodes, normal, ahead_of):
    """Order the chain along e3 = e1 x e2 and give each vertex the circle through it and its neighbours."""
    count = len(chain)
    if count < 3:
        raise ValueError("crack_faces: a crack front needs at least two element edges")

    def segments():
        a = np.arange(count if closed else count - 1)
        return np.column_stack([a, (a + 1) % count])

    seg = segments()
    p = nodes[chain]
    t = _unit(p[seg[:, 1]] - p[seg[:, 0]])
    key = {tuple(sorted(pair)): v for pair, v in ahead_of}
    forward = np.array([key[tuple(sorted((int(chain[i]), int(chain[j]))))] for i, j in seg])
    sign = np.einsum("si,si->s", np.cross(t, forward), normal[None])
    if np.all(sign < 0):
        chain = chain[::-1]
        p = nodes[chain]
        t = _unit(p[seg[:, 1]] - p[seg[:, 0]])
    elif not np.all(sign > 0):
        raise ValueError("crack_faces: the crack does not lie on one side of its front")
    d = p[seg[:, 1]] - p[seg[:, 0]]
    length = np.linalg.norm(d, axis=1)
    tangent, curvature = np.empty((count, 3)), np.empty(count)
    middle = np.arange(count) if closed else np.arange(1, count - 1)
    before, after = (middle - 1) % len(seg), middle % len(seg)
    tangent[middle] = _unit(t[before] * length[after, None] + t[after] * length[before, None])
    turn = np.einsum("si,i->s", np.cross(t[before], t[after]), normal)
    curvature[middle] = -2 * turn / np.linalg.norm(d[before] + d[after], axis=1)
    if not closed:                        # the circle through the end and its two neighbours
        for end, near, s in ((0, 1, 0), (-1, -2, -1)):
            tangent[end] = 2 * (tangent[near] @ t[s]) * t[s] - tangent[near]
            curvature[end] = curvature[near]
    ahead = np.cross(np.broadcast_to(normal, tangent.shape), tangent)
    arc = np.concatenate([[0.0], np.cumsum(length)])[:count]
    return _Front(chain, closed, p, seg, tangent, ahead, curvature, arc)


def _nearest(front, x):
    """Distance from the front polygon, the segment and the position on it (0..1) of each point.

    The position is 0 and 1 on the planes normal to the front at the segment's ends and linear in the distances from
    them, so it passes continuously from one segment to the next and is constant on a flat face normal to the front."""
    distance, best = np.full(len(x), np.inf), np.full(len(x), np.inf)
    segment, along = np.zeros(len(x), dtype=int), np.zeros(len(x))
    for s, (i, j) in enumerate(front.segments):
        a, d = front.points[i], front.points[j] - front.points[i]
        t = np.clip((x - a) @ d / (d @ d), 0.0, 1.0)
        dist = np.linalg.norm(x - a - t[:, None] * d, axis=1)
        distance = np.minimum(distance, dist)
        after, before = (x - a) @ front.tangent[i], (front.points[j] - x) @ front.tangent[j]
        if not front.closed:                               # beyond an end the position stays at that end
            after = np.maximum(after, 0.0) if i == 0 else after
            before = np.maximum(before, 0.0) if j == len(front.nodes) - 1 else before
        slack = 1e-12 * np.linalg.norm(d)
        between = (after >= -slack) & (before >= -slack) & (after + before > 0)
        dist = np.where(between, dist, np.inf)
        closer = dist < best
        best[closer], segment[closer] = dist[closer], s
        along[closer] = np.clip(after[closer] / (after + before)[closer], 0.0, 1.0)
    return distance, segment, along


# ---- auxiliary fields -----------------------------------------------------------------------------------------------

def _auxiliary(x1, x2, mode, shear, nu, kappa):
    """(sigma, grad u, eps, dD/dx1, dD/ds / h, f) of unit K in the local frame at points (x1, x2)."""
    r, theta = np.hypot(x1, x2), np.arctan2(x2, x1)
    s, c = np.sin(theta / 2), np.cos(theta / 2)
    s3, c3 = np.sin(1.5 * theta), np.cos(1.5 * theta)
    a = 1 / np.sqrt(2 * np.pi * r)
    f = np.sqrt(r / (2 * np.pi)) / (2 * shear)
    n = len(r)
    sig, grad = np.zeros((n, 3, 3)), np.zeros((n, 3, 3))
    u1 = np.zeros(n)
    u3 = np.zeros(n)
    if mode < 3:
        k = 3 - 4 * nu
        if mode == 1:
            s11, s22, s12 = a * c * (1 - s * s3), a * c * (1 + s * s3), a * s * c * c3
            g = (c * (k - 1 + 2 * s * s), s * (k + 1 - 2 * c * c))
            dg = (-s * (k - 1 + 2 * s * s) / 2 + 2 * s * c * c, c * (k + 1 - 2 * c * c) / 2 + 2 * s * s * c)
        else:
            s11, s22, s12 = -a * s * (2 + c * c3), a * s * c * c3, a * c * (1 - s * s3)
            g = (s * (k + 1 + 2 * c * c), -c * (k - 1 - 2 * s * s))
            dg = (c * (k + 1 + 2 * c * c) / 2 - 2 * s * s * c, s * (k - 1 - 2 * s * s) / 2 + 2 * s * c * c)
        sig[:, 0, 0], sig[:, 1, 1], sig[:, 2, 2] = s11, s22, nu * (s11 + s22)
        sig[:, 0, 1] = sig[:, 1, 0] = s12
        u1 = f * g[0]
        for i in (0, 1):
            grad[:, i, 0] = f / r * (np.cos(theta) * g[i] / 2 - np.sin(theta) * dg[i])
            grad[:, i, 1] = f / r * (np.sin(theta) * g[i] / 2 + np.cos(theta) * dg[i])
    else:
        sig[:, 0, 2] = sig[:, 2, 0] = -a * s
        sig[:, 1, 2] = sig[:, 2, 1] = a * c
        u3 = 4 * f * s
        grad[:, 2, 0], grad[:, 2, 1] = -a * s / shear, a * c / shear
    eps = (sig - nu / (1 + nu) * np.trace(sig, axis1=1, axis2=2)[:, None, None] * np.eye(3)) / (2 * shear)
    h = 1 + kappa * x1
    d1, ds, force = np.zeros((n, 3, 3)), np.zeros((n, 3, 3)), np.zeros((n, 3))
    if kappa != 0:
        d33, d13 = kappa * u1 / h, -kappa * u3 / (2 * h)
        d1[:, 2, 2] = kappa * (grad[:, 0, 0] - kappa * u1 / h) / h
        d1[:, 0, 2] = d1[:, 2, 0] = -kappa * (grad[:, 2, 0] - kappa * u3 / h) / (2 * h)
        ds[:, 0, 2] = ds[:, 2, 0] = -kappa * d33 / h
        ds[:, 2, 2], ds[:, 0, 0] = 2 * kappa * d13 / h, -2 * kappa * d13 / h
        force = (kappa / h)[:, None] * np.column_stack([sig[:, 0, 0] - sig[:, 2, 2], sig[:, 0, 1], 2 * sig[:, 0, 2]])
        grad[:, 0, 2], grad[:, 2, 2] = -kappa * u3 / h, kappa * u1 / h
    return sig, grad, eps, d1, ds, force


# ---- the field ------------------------------------------------------------------------------------------------------

class _Field:
    """Displacement gradient and stress of the result inside its tetrahedra."""

    def __init__(self, result, mesh, e, nu):
        self.quadratic = isinstance(mesh, QuadraticMesh3D)
        self.linear = mesh.linear_mesh if self.quadratic else mesh
        u, stress = getattr(result, "displacement", None), getattr(result, "stress", None)
        if type(u) is not np.ndarray or type(stress) is not np.ndarray:
            raise TypeError("result: a solve_elasticity_3d result with NumPy arrays (JAX or PyTorch values are not "
                            "supported here)")
        if u.shape != (mesh.num_nodes, 3) or stress.shape != (mesh.num_tets, 3, 3):
            raise ValueError("result does not belong to mesh (displacement (N, 3) and stress (T, 3, 3) expected)")
        self.nodes, self.tets, self.u, self.stress = self.linear.nodes, mesh.tets, u, stress
        self.shear, self.lame = e / (2 * (1 + nu)), e * nu / ((1 + nu) * (1 - 2 * nu))
        p = self.nodes[self.linear.tets]
        edges = p[:, 1:] - p[:, :1]
        inverse = np.linalg.inv(edges)                                       # columns: gradients of vertices 1..3
        g = np.swapaxes(inverse, 1, 2)
        self.gradients = np.concatenate([-g.sum(axis=1, keepdims=True), g], axis=1)
        self.volumes = np.abs(np.linalg.det(edges)) / 6

    def gradient(self, tets, barycentric):
        """(T, Q, 3, 3) du_i/dx_j at the same barycentric points of each tetrahedron."""
        u = self.u[self.tets[tets]]
        u = u - u[:, :1]
        if not self.quadratic:
            grad = np.einsum("tai,taj->tij", u, self.gradients[tets])
            return np.repeat(grad[:, None], len(barycentric), axis=1)
        _, d = tet10_basis(barycentric)
        return np.einsum("tai,qab,tbj->tqij", u, d, self.gradients[tets], optimize=True)

    def stress_of(self, grad):
        eps = (grad + np.swapaxes(grad, -1, -2)) / 2
        trace = np.trace(eps, axis1=-2, axis2=-1)
        return 2 * self.shear * eps + self.lame * trace[..., None, None] * np.eye(3), eps

    def check_material(self, tets):
        expected, eps = self.stress_of(self.gradient(tets, np.full((1, 4), 0.25))[:, 0])   # P2 strain is linear
        modulus = 2 * self.shear + abs(self.lame)
        scale = max(float(np.abs(self.stress[tets]).max()), float(modulus * np.abs(eps).max()), np.finfo(float).tiny)
        mismatch = float(np.abs(self.stress[tets] - expected).max()) / scale
        if not mismatch <= _CONSISTENT:
            raise ValueError("the result's stress inside r_out is not the given youngs_modulus and poisson_ratio times "
                             f"its strain (relative {mismatch:.2e}): another material or a thermal strain")


def _domain_j(field, tets, q, dq):
    """integral of (sigma_ij u_i,k - W delta_jk) q_k,j over the given tetrahedra; dq (T, 3, 3) holds q_k,j."""
    points, weights = _DEGREE2
    grad = field.gradient(tets, points)
    sig, eps = field.stress_of(grad)
    w = np.einsum("tqij,tqij->tq", sig, eps) / 2
    density = np.einsum("tqij,tqik,tkj->tq", sig, grad, dq, optimize=True) - w * np.trace(dq, axis1=1, axis2=2)[:, None]
    return float(np.sum(field.volumes[tets] * (density @ weights)))


def _local_frames(x, kappa):
    """x1 and the rows e1, e2, e3 at points x (P, 3) given in the frame of the front node, along its circle."""
    across, along = 1 + kappa * x[:, 0], kappa * x[:, 2]
    root = np.hypot(across, along)
    x1 = (kappa * (x[:, 0] ** 2 + x[:, 2] ** 2) + 2 * x[:, 0]) / (root + 1)
    turn = np.zeros((len(x), 3, 3))
    turn[:, 0, 0], turn[:, 0, 2], turn[:, 1, 1] = across / root, along / root, 1.0
    turn[:, 2, 0], turn[:, 2, 2] = -along / root, across / root
    return x1, turn


def _nearest_to_centre(field, tets, rule, origin, frame, kappa):
    """The least distance of an integration point of ``tets`` from the centre of the front's circle, over its radius."""
    x = np.einsum("qa,tai->tqi", rule[0], field.nodes[field.linear.tets[tets]] - origin).reshape(-1, 3) @ frame.T
    return float(np.hypot(1 + kappa * x[:, 0], kappa * x[:, 2]).min(initial=np.inf))


def _interaction(field, tets, q, dq, rule, origin, frame, kappa, nu):
    """The volume part of the interaction integrals with unit K_I, K_II, K_III (q at the tetrahedra's vertices)."""
    if not len(tets):
        return np.zeros(3)
    points, weights = rule
    kappa = _CURVED * kappa
    x = np.einsum("qa,tai->tqi", points, field.nodes[field.linear.tets[tets]] - origin).reshape(-1, 3) @ frame.T
    x1, turn = _local_frames(x, kappa)
    local = turn @ frame
    grad = field.gradient(tets, points).reshape(-1, 3, 3)
    sig, _ = field.stress_of(grad)
    rotate = lambda a: local @ a @ np.swapaxes(local, 1, 2)
    grad, sig, dq_at = rotate(grad), rotate(sig), rotate(np.repeat(dq, len(points), axis=0))
    q_at = np.einsum("pij,pj->pi", local, np.einsum("qa,tai->tqi", points, q).reshape(-1, 3))
    weight = (field.volumes[tets][:, None] * weights).ravel()
    out = np.empty(3)
    trace = np.trace(dq_at, axis1=1, axis2=2)
    for mode in (1, 2, 3):
        s, g, eps, d1, ds, force = _auxiliary(x1, x[:, 1], mode, field.shear, nu, kappa)
        density = (np.einsum("pij,pik,pkj->p", sig, g, dq_at, optimize=True)
                   + np.einsum("pij,pik,pkj->p", s, grad, dq_at, optimize=True)
                   - np.einsum("pij,pij->p", sig, eps) * trace)
        if kappa != 0:
            density += (np.einsum("pij,pij->p", sig, d1) * q_at[:, 0] + np.einsum("pij,pij->p", sig, ds) * q_at[:, 2]
                        + np.einsum("pi,pik,pk->p", force, grad, q_at))
        out[mode - 1] = np.sum(weight * density)
    return out


def _end_face_part(field, faces, owners, q, plane, origin, frame, kappa, nu):
    """integral of P_jk q_k n_j over triangles of an end face with outward normal ``plane`` (q . n = 0 there)."""
    points, weights = _FACE_RULE
    kappa = _CURVED * kappa
    corners = field.nodes[faces]
    area = np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1) / 2
    x = np.einsum("qa,tai->tqi", points, corners - origin).reshape(-1, 3) @ frame.T
    x1, turn = _local_frames(x, kappa)
    local = turn @ frame
    where = field.linear.tets[owners][:, None, :] == faces[:, :, None]                 # (F, 3, 4)
    barycentric = np.einsum("qa,fab->fqb", points, where.astype(float))
    grad = np.stack([field.gradient(owners[i:i + 1], barycentric[i])[0] for i in range(len(faces))]).reshape(-1, 3, 3)
    sig, _ = field.stress_of(grad)
    rotate = lambda a: local @ a @ np.swapaxes(local, 1, 2)
    grad, sig = rotate(grad), rotate(sig)
    q_at = np.einsum("pij,pj->pi", local, np.einsum("qa,tai->tqi", points, q[faces]).reshape(-1, 3))
    normal = local @ plane
    weight = (area[:, None] * weights).ravel()
    out = np.empty(3)
    for mode in (1, 2, 3):
        s, g, *_ = _auxiliary(x1, x[:, 1], mode, field.shear, nu, kappa)
        out[mode - 1] = np.sum(weight * (np.einsum("pij,pik,pk,pj->p", sig, g, q_at, normal, optimize=True)
                                         + np.einsum("pij,pik,pk,pj->p", s, grad, q_at, normal, optimize=True)))
    return out


# ---- averages along the front ---------------------------------------------------------------------------------------

def _averages(values, arc, area, spacing, around, width, parity):
    """(P, 4) J, K_I, K_II, K_III averaged along one front from its vertex values (P, 4).

    At each vertex a straight line is fitted to the values within ``width`` of it (None: twice the mean length of the
    front's edges there, ``spacing``), weighted by the distance (a triangular window) and by the area each vertex swept,
    and read at the vertex. ``around`` is the length of a closed front, else None. ``parity`` holds for each end of an
    open front the signs (4,) of the mirrored values at a symmetry plane, or None at any other face: the value there is
    left out and its average is nan.
    """
    count = len(arc)
    s, a, v = arc, area.copy(), values
    if around is not None:
        s, a, v = np.concatenate([arc - around, arc, arc + around]), np.tile(area, 3), np.tile(values, (3, 1))
        use = np.ones(3 * count, dtype=bool)
    else:
        inner = np.arange(count)
        for end, signs in zip((0, count - 1), parity):
            if signs is None:
                continue
            others = inner[inner != end]
            a[end] *= 2                                         # the mirror image completes the end's own area
            s = np.concatenate([s, 2 * arc[end] - arc[others]])
            a, v = np.concatenate([a, area[others]]), np.vstack([v, values[others] * signs])
        use = np.ones(len(s), dtype=bool)
        for end, signs in zip((0, count - 1), parity):          # leave out an end at any other face, and its images
            if signs is None:
                use &= ~np.isin(s, [arc[end]] + [2 * arc[e] - arc[end] for e in (0, count - 1)])
    s, a, v = s[use], a[use], v[use]
    out = np.full_like(values, np.nan)
    for k in range(count):
        if around is None and ((k == 0 and parity[0] is None) or (k == count - 1 and parity[1] is None)):
            continue
        t = s - arc[k]
        reach = 2 * spacing[k] if width is None else width
        if reach == 0:
            out[k] = values[k]
            continue
        order = np.sort(np.abs(t))
        if len(order) >= 3 and order[2] >= reach * (1 - 1e-9):      # fewer than three points: widen the window
            reach = 1.5 * order[2]
        w = np.maximum(1 - np.abs(t) / reach, 0) * a
        t = t / reach
        m0, m1, m2 = w.sum(), w @ t, w @ (t * t)
        spread = m0 * m2 - m1 * m1
        line = spread > 1e-12 * m0 * m0
        weights = w * (m2 - m1 * t) / spread if line and np.count_nonzero(w) >= 3 else w / m0
        out[k] = weights @ v
    return out


# ---- the public function --------------------------------------------------------------------------------------------

def _crack(mesh, crack_faces):
    """Vertex triples of the two faces, the crack-plane normal (lower to upper) and the front edges."""
    if (not isinstance(crack_faces, (tuple, list)) or len(crack_faces) != 2
            or not all(isinstance(t, str) for t in crack_faces) or crack_faces[0] == crack_faces[1]):
        raise ValueError("crack_faces: the two exterior face tags (upper, lower) of the crack")
    for tag in crack_faces:
        if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
            raise ValueError(f"crack_faces: {tag!r} is not a nonempty exterior face tag of the mesh")
    upper, lower = (np.asarray(mesh.tagged_faces[t])[:, :3] for t in crack_faces)
    edges, behind = _front_edges(upper, lower)
    nodes = mesh.nodes
    origin = nodes[edges[0, 0]]

    def area_vector(faces):
        p = nodes[faces]
        return np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]).sum(axis=0)

    normal = -_unit(area_vector(upper))                   # the upper body's outward normal points to the lower side
    if _unit(area_vector(lower)) @ normal < 0.5:
        raise ValueError("crack_faces: the two faces do not face each other")
    size = np.linalg.norm(nodes[edges[:, 0]] - nodes[edges[:, 1]], axis=1).min()
    if np.abs((nodes[np.union1d(upper, lower)] - origin) @ normal).max() > _PLANAR * size:
        raise ValueError("crack_faces: the crack is not planar")
    return upper, lower, normal, edges, behind


def _end_planes(front, other, nodes, size):
    """(normal, point) of the exterior plane met at each end of an open front."""
    planes = []
    for end in (0, -1):
        at = other[(other == front.nodes[end]).any(axis=1)]
        p = nodes[at]
        normals = _unit(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])) if len(at) else np.zeros((0, 3))
        if not len(at) or np.any(normals @ normals[0] < 1 - 1e-9):
            raise ValueError("the crack front must end inside one flat exterior face")
        if abs(normals[0] @ front.tangent[end]) < 0.5:
            raise ValueError("the crack front must not end along an exterior face")
        planes.append((normals[0], front.points[end]))
    return planes


def _mirror_modes(field, on_face, plane, tangent):
    """1 for the modes (K_I, K_II, K_III) that are even about an end face which is a symmetry or antisymmetry plane
    normal to the front, 0 for the odd ones; None for any other face."""
    if abs(plane @ tangent) < np.cos(_SQUARE):
        return None
    u = field.u[on_face]
    across = u @ plane
    along = u - across[:, None] * plane
    limit = _HELD * np.abs(field.u).max()
    held = np.ptp(across) <= limit, np.ptp(along, axis=0).max() <= limit
    if held == (True, False):
        return np.array([1.0, 1.0, 0.0])
    if held == (False, True):
        return np.array([0.0, 0.0, 1.0])
    return None


def crack_front_integrals(result, mesh, *, crack_faces, youngs_modulus, poisson_ratio, integration_annulus_radii,
                          front_averaging_length=None, body_force_density=None, traction=None) -> CrackFrontResult:
    """J, K_I, K_II and K_III at every vertex of the crack front, for each (r_in, r_out) of
    ``integration_annulus_radii`` (m).

    result: the ``solve_elasticity_3d`` result on ``mesh``, a ``Mesh3D`` or ``QuadraticMesh3D``. The crack is a
    planar slit: ``crack_faces`` names its (upper, lower) exterior face tags, whose vertices are distinct except on
    the front. youngs_modulus (Pa) and poisson_ratio are the material inside r_out; the result's stress there must
    be that material times its strain. body_force_density and traction are the solve's own arguments, if given: a
    body force, or a traction on a crack face that reaches inside r_out, is refused. Give both
    (``traction={}`` for none) for ``loads_checked`` to be True. Whatever is given, a nodal load of the result inside
    r_out is refused, and so is a support there, except on a face at the end of the front: J holds for none of
    these. Where such a face carries a load or is held at a displacement that varies over it, the end's own values are
    all nan, with a ``CrackEndWarning``; if the front meets it obliquely the call is refused.
    A ``Mesh3D`` gives a ``LinearCrackElementsWarning``: its K is far less accurate.

    front_averaging_length: half width (m) of the window along the front over which J and K are averaged; None is twice
    the length of the front's edges at each vertex, 0 gives the vertex values. A length above half the front's smallest
    radius of curvature is refused.

    The tube of radius r_out may meet only the crack faces and the flat faces at which the front ends, and r_in must
    lie outside the first layer of elements at the front. ``CrackClosureWarning`` is issued when K_I < 0 beyond 2 %
    of the largest |K|: the values stay, but the crack faces overlap there.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("integration_annulus_radii", integration_annulus_radii),
                        ("front_averaging_length", front_averaging_length),
                        ("body_force_density", body_force_density)):
        refuse_text(name, value)
    refuse_tagged_text("traction", traction)
    if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
        raise TypeError("crack_front_integrals takes a galerkin.Mesh3D or QuadraticMesh3D")
    if isinstance(youngs_modulus, Mapping) or isinstance(poisson_ratio, Mapping):
        raise ValueError("youngs_modulus and poisson_ratio: one material, that of the body inside r_out")
    e, nu = positive_real(youngs_modulus, "youngs_modulus"), finite_scalar(poisson_ratio, "poisson_ratio")
    if not -1 < nu < 0.5:
        raise ValueError("poisson_ratio must lie strictly between -1 and 0.5")
    radii = np.array(integration_annulus_radii, dtype=float)
    if radii.ndim != 2 or radii.shape[1] != 2 or not len(radii) or not np.isfinite(radii).all():
        raise ValueError("integration_annulus_radii: one or more (r_in, r_out) pairs of finite lengths in m")
    if np.any(radii[:, 0] >= radii[:, 1]):
        raise ValueError("integration_annulus_radii: r_out must exceed r_in")
    width = None if front_averaging_length is None else finite_scalar(front_averaging_length, "front_averaging_length")
    if width is not None and width < 0:
        raise ValueError("front_averaging_length must not be negative")
    field = _Field(result, mesh, e, nu)
    linear, nodes = field.linear, field.nodes
    upper, lower, normal, edges, behind = _crack(linear, crack_faces)
    if body_force_density is not None and np.any(np.asarray(body_force_density, dtype=float) != 0):
        raise ValueError("body_force_density: J needs a body without body force")

    exterior = linear.outward_boundary_faces()
    stride = np.int64(linear.num_nodes)
    key = lambda f: (lambda s: (s[:, 0] * stride + s[:, 1]) * stride + s[:, 2])(np.sort(f, axis=1).astype(np.int64))
    crack_keys = np.concatenate([key(upper), key(lower)])
    other = exterior[~np.isin(key(exterior), crack_keys)]

    slots = linear.tets[:, OUTWARD_FACES].reshape(-1, 3)
    slot_keys = key(slots)
    order = np.argsort(slot_keys)
    owner = order[np.searchsorted(slot_keys, key(other), sorter=order)] // 4       # the tetrahedron of each such face

    middle = (nodes[edges[:, 0]] + nodes[edges[:, 1]]) / 2
    ahead_of = list(zip(map(tuple, edges.tolist()), middle - nodes[behind]))
    fronts = [_front(chain, closed, nodes, normal, ahead_of) for chain, closed in _chains(edges)]
    near = [_nearest(front, nodes) for front in fronts]
    total = sum(len(f.nodes) for f in fronts)
    values, averages = np.empty((len(radii), total, 4)), np.empty((len(radii), total, 4))
    sizes, ends, symmetric = np.empty(total), np.zeros(total, dtype=bool), np.zeros(total, dtype=bool)
    uneven, loaded, curled = np.zeros((3, len(radii), total), dtype=bool)
    start = 0
    for number, (front, (distance, segment, along)) in enumerate(zip(fronts, near)):
        count = len(front.nodes)
        rows = slice(start, start + count)
        touching = np.isin(linear.tets, front.nodes)
        for k, node in enumerate(front.nodes):
            sizes[start + k] = distance[linear.tets[(linear.tets == node).any(axis=1)]].max()
        size = float(sizes[rows].max())
        planes = [] if front.closed else _end_planes(front, other, nodes, size)
        if not front.closed:
            ends[[start, start + count - 1]] = True
        for end, (plane, _) in zip((0, -1), planes):
            at = other[(other == front.nodes[end]).any(axis=1)]
            if _mirror_modes(field, np.unique(at), plane, front.tangent[end]) is not None:
                front.tangent[end] = plane * np.sign(plane @ front.tangent[end])
                front.ahead[end] = np.cross(normal, front.tangent[end])
        # e1 at every vertex: between the values at the ends of its nearest front segment
        i, j = front.segments[segment].T
        ahead = _unit(front.ahead[i] * (1 - along)[:, None] + front.ahead[j] * along[:, None])
        length = np.linalg.norm(front.points[front.segments[:, 1]] - front.points[front.segments[:, 0]], axis=1)
        outward = np.cross(normal, _unit(front.points[front.segments[:, 1]] - front.points[front.segments[:, 0]]))
        if width is not None and width * np.abs(front.curvature).max() > 0.5:
            raise ValueError("front_averaging_length exceeds half the front's smallest radius of curvature")
        area = np.empty(count)
        spacing = np.array([length[(front.segments == k).any(axis=1)].mean() for k in range(count)])
        for row, (r_in, r_out) in enumerate(radii):
            label = f"integration_annulus_radii ({r_in:g}, {r_out:g})"
            # within rounding of the layer: the size is a distance of node coordinates (a tube's cos and sin on
            # another libm put it one ulp above an r_in equal to it, and the refusal then printed the same 0.2 m)
            if not r_in >= _LAYERS * size * (1 - 1e-12):
                raise ValueError(f"{label}: r_in lies inside the first layer of elements at the front, which reaches "
                                 f"{size:.12g} m from it")
            if r_out * np.abs(front.curvature).max() >= 0.9:
                raise ValueError(f"{label}: r_out must stay below 0.9 of the front's smallest radius of curvature")
            for m, (d, _, _) in enumerate(near):
                if m != number and np.any((d < r_out) & (distance < r_out)):
                    raise ValueError(f"{label}: r_out reaches another crack front")
            alpha = np.clip((r_out - distance) / (r_out - r_in), 0.0, 1.0)
            field_q = alpha[:, None] * ahead
            reached_at = np.flatnonzero((alpha[other] > 0).any(axis=1))
            reached = other[reached_at]
            allowed = np.zeros(len(reached), dtype=bool)
            end_faces = []
            for plane, point in planes:
                on = np.abs((nodes[reached] - point) @ plane).max(axis=1, initial=0.0) <= _PLANAR * size
                allowed |= on
                end_faces.append((plane, reached[on], owner[reached_at[on]]))
                at = np.unique(reached[on])
                if _PROJECT:
                    field_q[at] -= (field_q[at] @ plane)[:, None] * plane
            mirrors = [_mirror_modes(field, _nodes_of(mesh, faces, len(nodes)), plane, front.tangent[end])
                       for (plane, faces, _), end in zip(end_faces, (0, -1))]
            if not allowed.all():
                raise ValueError(f"{label}: r_out reaches an exterior face that is neither a crack face nor the face "
                                 "at which the front ends")
            told = _check_loads(result, mesh, alpha, end_faces, traction, label)
            unusable = []
            for side, (end, (plane, faces, _)) in enumerate(zip((0, count - 1), end_faces)):
                hat = np.where(i == end, 1 - along, 0.0) + np.where(j == end, along, 0.0)
                why = _end_trouble(result, mesh, faces, alpha, plane, mirrors[side] is not None, told, label, hat)
                if why:
                    mirrors[side] = None                  # a loaded face is no symmetry plane either
                    unusable.append(start + end)
                    (loaded if why == "loaded" else uneven)[row, start + end] = True
            if planes:
                symmetric[[start, start + count - 1]] = [m is not None for m in mirrors]
            inside = np.flatnonzero((alpha[linear.tets] > 0).any(axis=1))
            field.check_material(inside)
            for k in range(count):
                hat = np.where(i == k, 1 - along, 0.0) + np.where(j == k, along, 0.0)
                q = field_q * hat[:, None]
                tets = inside[np.any(q[linear.tets[inside]] != 0, axis=(1, 2))]
                q_tet = q[linear.tets[tets]]
                dq = np.einsum("tak,taj->tkj", q_tet, field.gradients[tets])
                swept = sum(length[s] / 2 * float(q[front.nodes[k]] @ outward[s])
                            for s in np.flatnonzero((front.segments == k).any(axis=1)))
                frame = np.stack([front.ahead[k], normal, front.tangent[k]])
                close = touching[tets].any(axis=1)
                area[k] = swept
                values[row, start + k, 0] = _domain_j(field, tets, q_tet, dq) / swept
                end = 0 if k == 0 else 1 if k == count - 1 else None
                mirror = None if front.closed or end is None else mirrors[end]
                if front.closed or end is None or mirror is not None:         # other ends have no K
                    left = min(_nearest_to_centre(field, tets[pick], rule, front.points[k], frame, front.curvature[k])
                               for pick, rule in ((~close, _FAR_RULE), (close, _NEAR_RULE)))
                    if left < _CENTRE:
                        curled[row, start + k] = True
                interaction = sum(_interaction(field, tets[pick], q_tet[pick], dq[pick], rule, front.points[k], frame,
                                               front.curvature[k], nu)
                                  for pick, rule in ((~close, _FAR_RULE), (close, _NEAR_RULE)))
                for plane, faces, owners in end_faces if mirror is None else ():
                    pick = np.any(q[faces] != 0, axis=(1, 2))
                    if pick.any():
                        interaction = interaction - _END_FACES * _end_face_part(
                            field, faces[pick], owners[pick], q, plane, front.points[k], frame, front.curvature[k], nu)
                values[row, start + k, 1:] = interaction / swept * (1.0 if mirror is None else mirror)
            parity = [None if m is None else np.concatenate([[1.0], 2 * m - 1]) for m in mirrors]
            averages[row, rows] = _averages(values[row, rows], front.arc, area, spacing,
                                            float(length.sum()) if front.closed else None, width, parity)
            values[row, unusable] = np.nan
        start += count
    effective = e / (1 - nu * nu)
    scale = np.array([1.0, effective / 2, effective / 2, field.shear])
    single = np.moveaxis(values * scale, 2, 0)
    j_value, k1, k2, k3 = np.moveaxis(averages * scale, 2, 0)
    largest = np.nanmax(np.abs(np.stack([k1, k2, k3])), axis=(0, 2))
    scatter = np.nanmax(np.abs(single[1:] - np.stack([k1, k2, k3])), axis=(0, 2))
    scatter = np.divide(scatter, largest, out=np.zeros_like(scatter), where=largest > 0)
    overlap = k1 < -_OVERLAP * largest[:, None]
    if isinstance(mesh, Mesh3D):
        warnings.warn("K and J on linear tetrahedra are far less accurate than on quadratic ones: solve on "
                      "QuadraticMesh3D.from_mesh(mesh)", LinearCrackElementsWarning, stacklevel=2)
    if overlap.any():
        warnings.warn(f"K_I < 0 at {int(overlap.any(axis=0).sum())} of {total} front vertices: the crack faces overlap "
                      "there, because contact between them is not modelled", CrackClosureWarning, stacklevel=2)
    if curled.any():
        pairs = ", ".join(f"({r_in:g}, {r_out:g})" for r_in, r_out in np.asarray(radii)[curled.any(axis=1)])
        warnings.warn(f"K_II and K_III may be far off at {int(curled.any(axis=0).sum())} of {total} front vertices for "
                      f"integration_annulus_radii {pairs}: the elements that r_out cuts reach the front's centre of curvature, where "
                      "the auxiliary fields are singular. Take a smaller r_out, or smaller elements", CrackCurvatureWarning,
                      stacklevel=2)
    symmetric &= ~(uneven | loaded).any(axis=0)
    for marked, what in ((uneven, "is held at a displacement that varies over it"), (loaded, "carries a load")):
        if marked.any():
            at = np.concatenate([f.nodes for f in fronts])[marked.any(axis=0)]
            warnings.warn(f"no values at the front's end at vertex {', '.join(map(str, at))}: the face there {what}",
                          CrackEndWarning, stacklevel=2)
    joined = lambda name: np.concatenate([getattr(f, name) for f in fronts])
    return CrackFrontResult(
        joined("nodes"), np.repeat(np.arange(len(fronts)), [len(f.nodes) for f in fronts]), joined("points"),
        joined("arc"), joined("ahead"), j_value.copy(), k1.copy(), k2.copy(), k3.copy(),
        (k1 * k1 + k2 * k2) / effective + k3 * k3 / (2 * field.shear), overlap, ends, symmetric, uneven, loaded,
        *(v.copy() for v in single), scatter, radii, sizes, body_force_density is not None and traction is not None)


def _check_loads(result, mesh, alpha, end_faces, traction, label):
    """Refuse loads and supports inside r_out, by the result's own nodal forces and by ``traction``. Only the faces at
    the ends of the front may have them. Returns the vertices that ``traction`` loads."""
    applied, reaction = (getattr(result, name, None) for name in ("applied_force", "reaction_force"))
    inside, count = alpha > 0, len(alpha)
    if isinstance(mesh, QuadraticMesh3D):     # q is linear on an edge: not 0 at its midpoint when one end is inside
        inside = np.concatenate([inside, inside[mesh.edges].any(axis=1)])
    on_end = np.zeros(len(inside), dtype=bool)
    for _, faces, _ in end_faces:
        on_end[_nodes_of(mesh, faces, count)] = True
    told = np.zeros(count, dtype=bool)
    if traction is not None:
        if not isinstance(traction, Mapping):
            raise ValueError("traction must map exterior face tags to Cartesian vectors")
        tagged = (mesh.linear_mesh if isinstance(mesh, QuadraticMesh3D) else mesh).tagged_faces
        for tag, value in traction.items():
            triangles = tagged.get(tag, np.zeros((0, 3), dtype=int))
            reached = triangles[(alpha[triangles] > 0).any(axis=1)]
            if not callable(value) and not np.any(np.asarray(value, dtype=float) != 0):
                continue
            told[reached] = True
            if not on_end[reached].all():
                raise ValueError(f"{label}: traction {tag!r} acts on a crack face inside r_out (J needs faces without "
                                 "a load)")
    if type(applied) is np.ndarray and applied.shape == mesh.nodes.shape and np.any(applied[inside & ~on_end] != 0):
        raise ValueError(f"{label}: the result carries a load (body force or traction) inside r_out; J needs none")
    if (type(reaction) is np.ndarray and reaction.shape == mesh.nodes.shape
            and np.any(np.abs(reaction[inside & ~on_end]) > 1e-9 * np.abs(reaction).max())):
        raise ValueError(f"{label}: a prescribed displacement holds the body inside r_out; J allows supports only on "
                         "the faces at the ends of the front")
    return told


def _nodes_of(mesh, faces, count):
    """The vertices of flat faces and, on a P2 mesh of ``count`` vertices, the midpoints of their edges."""
    vertices = np.unique(faces)
    if not isinstance(mesh, QuadraticMesh3D):
        return vertices
    on = np.zeros(count, dtype=bool)
    on[vertices] = True
    return np.concatenate([vertices, count + np.flatnonzero(on[mesh.edges].all(axis=1))])


def _end_trouble(result, mesh, faces, alpha, plane, mirror, told, label, hat):
    """Why the end of the front at a face has no values: the face is "loaded" or "held" at a displacement that varies
    over it (allowed on a symmetry plane, ``mirror``); None when it has.

    Such a face does work when q slides along it, so J and K at the end's own vertex are wrong. The other vertices are
    right as long as their q is 0 on the face; ``hat``, the hat function of the end's vertex, is then 1 there. A front
    that meets the face obliquely does not allow that and is refused."""
    applied, reaction = (getattr(result, name, None) for name in ("applied_force", "reaction_force"))
    nodes, shape = _nodes_of(mesh, faces, len(alpha)), result.displacement.shape
    if isinstance(mesh, QuadraticMesh3D):
        alpha, hat = (np.concatenate([v, v[mesh.edges].mean(axis=1)]) for v in (alpha, hat))
    nodes = nodes[alpha[nodes] > 0]
    why = None
    if told[faces].any() or type(applied) is np.ndarray and applied.shape == shape and np.any(applied[nodes] != 0):
        why = "loaded"
    elif not mirror and type(reaction) is np.ndarray and reaction.shape == shape:
        u, force = result.displacement[nodes], reaction[nodes]
        least, limit = 1e-9 * np.abs(reaction).max(), _HELD * np.abs(result.displacement).max()
        if any(np.abs(force @ part).max(initial=0.0) > least and np.ptp(u @ part, axis=0).max(initial=0.0) > limit
               for part in (np.outer(plane, plane), np.eye(3) - np.outer(plane, plane))):
            why = "held"
    if why and np.any(hat[nodes] < 1 - 1e-9):
        what = "carries a load" if why == "loaded" else "is held at a displacement that varies over it"
        raise ValueError(f"{label}: the face at the end of the front {what}, and the front does not meet it at a right "
                         "angle; J needs a free face or a constant displacement there")
    return why
