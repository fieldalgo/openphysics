# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""scikit-fem same-discretization values for the 3D crack front registration, gate X1.

    python tests/galerkin/reference_values/scikit-fem/generate_fracture3d.py OUTPUT_DIRECTORY

writes fracture3d_crack_front.json (openphysics.reference-values/1). Needs scikit-fem and JAX (automatic derivatives of
the auxiliary fields). Nothing from openphysics is imported.

Two bodies of straight-sided P2 tetrahedra, E = 1 Pa, nu = 0.3, lengths in m, a slit in the plane z = 0 (crack normal z):

- circular: the quarter x, y > 0 of a cylinder of radius 2.5, |z| <= 2.5, with a circular crack of radius 1; clamped at
  z = -2.5, traction (0.3, 0.5, 1) Pa on z = 2.5, everything else free;
- straight: a cylinder of radius 1 about the y axis, 0 <= y <= 0.5, the front on the y axis and the crack at x < 0;
  on the curved surface the displacement of K_I = 1, K_II = 0.5, K_III = 0.7 Pa m^(1/2), everything else free.

Integrals as the documentation of galerkin.fracture3d states them, coded here from their Cartesian form:
q = alpha N e1 at the vertices, linear between; alpha falls linearly from 1 at r_in = 0.4 to 0 at r_out = 0.8 with the
distance from the front polygon; N is the hat function of one front vertex. J = integral (sigma_ij u_i,k - W d_jk) q_k,j.
I = integral of P_jk q_k,j + (sigma_ij D_ij,k + (div sigma^a)_i u_i,k) q_k, less the integral of P_jk q_k n_j over the
flat faces at the ends of the front, with P = sigma u^a_,k + sigma^a u_,k - sigma:eps^a d and D = sym grad u^a - eps^a,
u^a and sigma^a the plane-strain and antiplane near-tip fields carried along the circle of the front. All gradients of the
auxiliary fields are automatic derivatives in Cartesian axes; no curvature formula is used. Both are divided by the area
the front polygon sweeps. Quadrature: Gauss-Legendre points on the collapsed cube, 6^3 on tetrahedra touching the front,
3^3 on the others, 8^2 on the end faces.
"""
import hashlib
import json
import platform
import resource
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
import scipy
import scipy.sparse.linalg
import skfem
from skfem import Basis, BilinearForm, ElementTetP2, ElementVector, FacetBasis, LinearForm, MeshTet
from skfem.helpers import div, sym_grad

jax.config.update("jax_enable_x64", True)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_fracture3d.py"
CONSUMER = "tests/galerkin/test_crosscheck_skfem_fracture3d.py"
E, NU = 1.0, 0.3
MU, LAM = E / (2 * (1 + NU)), E * NU / ((1 + NU) * (1 - 2 * NU))
R_IN, R_OUT = 0.4, 0.8
TOP = np.array([0.3, 0.5, 1.0])
K_STRAIGHT = (1.0, 0.5, 0.7)


# ---- meshes ----------------------------------------------------------------------------------------------------------

def slit_prisms(plan, triangles, levels, inside):
    """Tetrahedra of prisms over a plan (N, 2) at the heights levels; the plan vertices ``inside`` are doubled at 0."""
    n, zero = len(plan), levels.index(0.0)
    nodes = [np.column_stack([plan, np.full(n, z)]) for z in levels]
    extra = {int(v): n * len(levels) + i for i, v in enumerate(inside)}
    nodes = np.vstack([*nodes, np.column_stack([plan[inside], np.zeros(len(inside))])])
    tets = []
    for k in range(len(levels) - 1):
        for tri in triangles:
            a, b, c = sorted(tri)
            low = [v + k * n for v in (a, b, c)]
            high = [extra.get(v, v + (k + 1) * n) if k + 1 == zero else v + (k + 1) * n for v in (a, b, c)]
            tets += [(*low, high[2]), (low[0], low[1], high[1], high[2]), (low[0], *high)]
    tets = np.array(tets)
    p = nodes[tets]
    negative = np.linalg.det(p[:, 1:] - p[:, :1]) < 0
    tets[negative] = tets[negative][:, [0, 1, 3, 2]]
    return nodes, tets


def polar(radii, angles):
    """Plan of a fan and rings about the origin, without joining the last angle to the first."""
    n = len(angles)
    plan = np.vstack([[[0.0, 0.0]], *(r * np.column_stack([np.cos(angles), np.sin(angles)]) for r in radii)])
    at = lambda i, j: 1 + i * n + j                                              # noqa: E731
    tris = [(0, at(0, j), at(0, j + 1)) for j in range(n - 1)]
    for i in range(len(radii) - 1):
        for j in range(n - 1):
            tris += [(at(i, j), at(i + 1, j), at(i + 1, j + 1)), (at(i, j), at(i + 1, j + 1), at(i, j + 1))]
    return plan, tris


def circular_mesh():
    angles = np.linspace(0, np.pi / 2, 5)
    plan, tris = polar([0.5, 0.75, 1.0, 1.25, 1.6, 2.5], angles)
    plan[np.abs(plan) < 1e-15] = 0.0
    nodes, tets = slit_prisms(plan, tris, [-2.5, -1.4, -0.65, -0.25, 0.0, 0.25, 0.65, 1.4, 2.5], np.arange(11))
    front = 11 + np.arange(5) + 4 * len(plan)
    return nodes, tets, front[::-1]                                              # along e3 = e1 x z


def straight_mesh():
    """Polar about the y axis: the slit is the cut of the angle, so its two sides are the first and last ray."""
    angles = np.linspace(-np.pi, np.pi, 9)
    plan, tris = polar([0.25, 0.6, 1.0], angles)
    plan[1::9, 1] = plan[9::9, 1] = 0.0
    n, heights = len(plan), (0.0, 0.25, 0.5)
    nodes = np.vstack([np.column_stack([plan[:, 0], np.full(n, y), plan[:, 1]]) for y in heights])
    tets = []
    for k in range(2):
        for tri in tris:
            a, b, c = (v + k * n for v in sorted(tri))
            tets += [(a, b, c, c + n), (a, b, b + n, c + n), (a, a + n, b + n, c + n)]
    tets = np.array(tets)
    p = nodes[tets]
    negative = np.linalg.det(p[:, 1:] - p[:, :1]) < 0
    tets[negative] = tets[negative][:, [0, 1, 3, 2]]
    ray = np.tile(np.concatenate([[-1], np.tile(np.arange(9), 3)]), 3)
    return nodes, tets, np.array([2 * n, n, 0]), ray                             # e3 = x cross z = -y


# ---- the solve -------------------------------------------------------------------------------------------------------

@BilinearForm
def stiffness(u, v, w):
    eu, ev = sym_grad(u), sym_grad(v)
    return LAM * div(u) * div(v) + 2 * MU * sum(eu[i, j] * ev[i, j] for i in range(3) for j in range(3))


@LinearForm
def top_load(v, w):
    return sum(TOP[i] * v[i] for i in range(3))


def solve(nodes, tets, held_facets, held_value=None, top=None):
    mesh = MeshTet(nodes.T, tets.T)
    basis = Basis(mesh, ElementVector(ElementTetP2()), intorder=2)
    matrix = stiffness.assemble(basis).tocsc()
    load = np.zeros(basis.N) if top is None else top_load.assemble(
        FacetBasis(mesh, basis.elem, facets=mesh.facets_satisfying(top, boundaries_only=True), intorder=4))
    facets = held_facets(mesh)
    vertices = np.unique(mesh.facets[:, facets])
    corners = np.sort(mesh.facets[:, facets], axis=0)
    pairs = {tuple(p) for f in corners.T for p in ((f[0], f[1]), (f[0], f[2]), (f[1], f[2]))}
    edges = np.array([i for i, e in enumerate(np.sort(mesh.edges, axis=0).T) if tuple(e) in pairs])
    x = np.zeros(basis.N)
    held = []
    for dofs, ends in ((basis.nodal_dofs[:, vertices], np.stack([vertices, vertices])),
                       (basis.edge_dofs[:, edges], mesh.edges[:, edges])):
        held.append(dofs.ravel())
        if held_value is not None:
            x[dofs] = held_value(ends)
    held = np.concatenate(held)
    free = np.setdiff1d(np.arange(basis.N), held)
    lu = scipy.sparse.linalg.splu(matrix[free][:, free])
    rhs = load[free] - matrix[free][:, held] @ x[held]
    x[free] = lu.solve(rhs)
    x[free] += lu.solve(rhs - matrix[free][:, free] @ x[free])
    residual = float(np.linalg.norm(rhs - matrix[free][:, free] @ x[free]) / np.linalg.norm(rhs))
    return mesh.edges.T, x[basis.nodal_dofs].T, x[basis.edge_dofs].T, residual


# ---- the auxiliary fields, as functions of a Cartesian point -------------------------------------------------------

def near_tip(x1, x2, mode):
    """Displacement and stress in the axes (e1, e2, e3) for a unit K."""
    r, t = jnp.sqrt(x1 * x1 + x2 * x2), jnp.arctan2(x2, x1)
    a, f = 1 / jnp.sqrt(2 * jnp.pi * r), jnp.sqrt(r / (2 * jnp.pi)) / (2 * MU)
    s, c, s3, c3, k = jnp.sin(t / 2), jnp.cos(t / 2), jnp.sin(3 * t / 2), jnp.cos(3 * t / 2), 3 - 4 * NU
    if mode == 3:
        z = 0 * r
        return jnp.array([z, z, 4 * f * s]), a * jnp.array([[z, z, -s], [z, z, c], [-s, c, z]])
    if mode == 1:
        u = jnp.array([f * c * (k - jnp.cos(t)), f * s * (k - jnp.cos(t)), 0 * r])
        s11, s22, s12 = c * (1 - s * s3), c * (1 + s * s3), s * c * c3
    else:
        u = jnp.array([f * s * (k + 2 + jnp.cos(t)), -f * c * (k - 2 + jnp.cos(t)), 0 * r])
        s11, s22, s12 = -s * (2 + c * c3), s * c * c3, c * (1 - s * s3)
    z = 0 * r
    return u, a * jnp.array([[s11, s12, z], [s12, s22, z], [z, z, NU * (s11 + s22)]])


def auxiliary(curved, mode):
    """x -> (u^a, sigma^a) in Cartesian axes: about the unit circle in z = 0, or about the y axis."""
    def field(x):
        if curved:
            rho = jnp.sqrt(x[0] ** 2 + x[1] ** 2)
            e1, distance = jnp.array([x[0] / rho, x[1] / rho, 0.0]), rho - 1.0
        else:
            e1, distance = jnp.array([1.0, 0.0, 0.0]), x[0]
        e2 = jnp.array([0.0, 0.0, 1.0])
        axes = jnp.stack([e1, e2, jnp.cross(e1, e2)])
        u, s = near_tip(distance, x[2], mode)
        return u @ axes, axes.T @ s @ axes
    return field


def auxiliary_terms(curved, mode):
    field = auxiliary(curved, mode)
    strain = lambda s: (s - NU / (1 + NU) * jnp.trace(s) * jnp.eye(3)) / (2 * MU)       # noqa: E731

    def excess(x):
        g = jax.jacfwd(lambda y: field(y)[0])(x)
        return (g + g.T) / 2 - strain(field(x)[1])

    def terms(x):
        s = field(x)[1]
        return (s, jax.jacfwd(lambda y: field(y)[0])(x), strain(s), jax.jacfwd(excess)(x),
                jnp.einsum("ijj->i", jax.jacfwd(lambda y: field(y)[1])(x)))
    return jax.jit(jax.vmap(terms))


# ---- integrals ------------------------------------------------------------------------------------------------------

def collapsed(n, dimension):
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = (1 + x) / 2, w / 2
    points, weights = [], []
    for i in range(n):
        for j in range(n):
            if dimension == 2:
                points.append(((1 - x[i]) * (1 - x[j]), x[i], (1 - x[i]) * x[j]))
                weights.append(2 * w[i] * w[j] * (1 - x[i]))
                continue
            for k in range(n):
                l1, l2 = x[i], (1 - x[i]) * x[j]
                l3 = (1 - x[i]) * (1 - x[j]) * x[k]
                points.append((1 - l1 - l2 - l3, l1, l2, l3))
                weights.append(6 * w[i] * w[j] * w[k] * (1 - x[i]) ** 2 * (1 - x[j]))
    return np.array(points), np.array(weights)


EDGE = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


class Solution:
    def __init__(self, nodes, tets, edges, at_vertices, at_edges):
        self.nodes, self.tets, self.u, self.m = nodes, tets, at_vertices, at_edges
        number = {tuple(sorted(e)): i for i, e in enumerate(edges.tolist())}
        self.sides = np.array([[number[tuple(sorted((t[a], t[b])))] for a, b in EDGE] for t in tets.tolist()])
        inverse = np.linalg.inv(np.concatenate([np.ones((len(tets), 4, 1)), nodes[tets]], axis=2))
        self.slopes = np.swapaxes(inverse[:, 1:], 1, 2)                          # (T, 4, 3) gradients of lambda
        self.volumes = np.linalg.det(nodes[tets][:, 1:] - nodes[tets][:, :1]) / 6

    def gradient(self, t, lam):
        """(P, 3, 3) du_i/dx_j in tetrahedron t at barycentric points lam (P, 4)."""
        g = self.slopes[t]
        out = np.einsum("pa,ai,aj->pij", 4 * lam - 1, self.u[self.tets[t]], g)
        for e, (a, b) in enumerate(EDGE):
            shape = 4 * (lam[:, a, None] * g[b] + lam[:, b, None] * g[a])
            out += self.m[self.sides[t, e]][None, :, None] * shape[:, None, :]
        return out


def stress(grad):
    eps = (grad + np.swapaxes(grad, 1, 2)) / 2
    return 2 * MU * eps + LAM * np.trace(eps, axis1=1, axis2=2)[:, None, None] * np.eye(3), eps


def polygon_distance(points, corners):
    best = np.full(len(points), np.inf)
    for a, b in zip(corners[:-1], corners[1:]):
        t = np.clip((points - a) @ (b - a) / np.dot(b - a, b - a), 0, 1)
        best = np.minimum(best, np.linalg.norm(points - a - t[:, None] * (b - a), axis=1))
    return best


def front_values(solution, front, hats, e1, curved, end_planes):
    """(P, 4) J, K_I, K_II, K_III at the front vertices; hats (N, P) are the values of each hat at the vertices."""
    nodes, tets = solution.nodes, solution.tets
    alpha = np.clip((R_OUT - polygon_distance(nodes, nodes[front])) / (R_OUT - R_IN), 0, 1)
    terms = [auxiliary_terms(curved, mode) for mode in (1, 2, 3)]
    rules = {True: collapsed(6, 3), False: collapsed(3, 3)}
    rule2 = collapsed(8, 2)
    count = {}
    for t, tet in enumerate(tets.tolist()):
        for f in ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)):
            count.setdefault(tuple(sorted(tet[v] for v in f)), []).append((t, f))
    ends = [(t, f, plane) for owners in count.values() if len(owners) == 1 for t, f in owners
            for plane, offset in end_planes if np.all(np.abs(nodes[tets[t][list(f)]] @ plane - offset) < 1e-12)]
    out = np.zeros((len(front), 4))
    for k, vertex in enumerate(front):
        q = (alpha * hats[:, k])[:, None] * e1
        steps = [nodes[front[k + d]] - nodes[vertex] for d in (-1, 1) if 0 <= k + d < len(front)]
        swept = sum(np.linalg.norm(np.cross(q[vertex], s)) for s in steps) / 2
        batch = []
        for t in np.flatnonzero(np.any(q[tets] != 0, axis=(1, 2))):
            lam, w = rules[bool(np.isin(tets[t], front).any())]
            grad = solution.gradient(t, lam)
            dq = np.einsum("ak,aj->kj", q[tets[t]], solution.slopes[t])
            batch.append((lam @ nodes[tets[t]], w * solution.volumes[t], grad, np.broadcast_to(dq, grad.shape),
                          lam @ q[tets[t]]))
        x, w, grad, dq, q_at = (np.concatenate(v) for v in zip(*batch))
        sig, eps = stress(grad)
        energy = np.einsum("pij,pij->p", sig, eps) / 2
        trace = np.trace(dq, axis1=1, axis2=2)
        out[k, 0] = np.sum(w * (np.einsum("pij,pik,pkj->p", sig, grad, dq) - energy * trace)) / swept
        faces = []
        for t, f, plane in ends:
            corner = tets[t][list(f)]
            if np.any(q[corner] != 0):
                lam = np.zeros((len(rule2[1]), 4))
                lam[:, list(f)] = rule2[0]
                p = nodes[corner]
                area = np.linalg.norm(np.cross(p[1] - p[0], p[2] - p[0])) / 2
                faces.append((lam @ nodes[tets[t]], rule2[1] * area, solution.gradient(t, lam), lam @ q[tets[t]],
                              np.broadcast_to(plane, (len(lam), 3))))
        for mode in range(3):
            sa, ga, ea, dd, force = (np.asarray(v) for v in terms[mode](x))
            value = np.sum(w * (np.einsum("pij,pik,pkj->p", sig, ga, dq) + np.einsum("pij,pik,pkj->p", sa, grad, dq)
                                - np.einsum("pij,pij->p", sig, ea) * trace
                                + np.einsum("pij,pijk,pk->p", sig, dd, q_at)
                                + np.einsum("pi,pik,pk->p", force, grad, q_at)))
            if faces:
                xf, wf, gf, qf, nf = (np.concatenate(v) for v in zip(*faces))
                sf, _ = stress(gf)
                sa, ga, *_ = (np.asarray(v) for v in terms[mode](xf))
                value -= np.sum(wf * (np.einsum("pij,pik,pk,pj->p", sf, ga, qf, nf)
                                      + np.einsum("pij,pik,pk,pj->p", sa, gf, qf, nf)))
            out[k, mode + 1] = value / swept * (MU if mode == 2 else E / (1 - NU ** 2) / 2)
    return out


def circular_case():
    nodes, tets, front = circular_mesh()
    edges, u, m, residual = solve(nodes, tets, lambda mesh: mesh.facets_satisfying(
        lambda x: x[2] < -2.5 + 1e-9, boundaries_only=True), top=lambda x: x[2] > 2.5 - 1e-9)
    angle = np.arctan2(nodes[:, 1], nodes[:, 0])
    at = np.rint(angle / (np.pi / 8)).astype(int)                                # every vertex lies on one of five rays
    hats = np.stack([at == 4 - k for k in range(5)], axis=1).astype(float)
    rho = np.hypot(nodes[:, 0], nodes[:, 1])
    e1 = np.column_stack([nodes[:, 0], nodes[:, 1], 0 * rho]) / np.where(rho > 0, rho, 1)[:, None]
    planes = ((np.array([-1.0, 0, 0]), 0.0), (np.array([0, -1.0, 0]), 0.0))
    solution = Solution(nodes, tets, edges, u, m)
    return nodes, tets, front, edges, u, m, front_values(solution, front, hats, e1, True, planes), residual


def straight_case():
    nodes, tets, front, ray = straight_mesh()

    def held(ends):
        """The exact displacement at the midpoint of two vertices (or at a vertex given twice)."""
        x = nodes[ends].mean(axis=0)
        theta = np.arctan2(x[:, 2], x[:, 0])
        theta[np.all(ray[ends] == 0, axis=0)] = -np.pi
        r = np.hypot(x[:, 0], x[:, 2])
        out = np.zeros((3, len(r)))
        for mode, k in enumerate(K_STRAIGHT, 1):
            local = np.asarray(jax.vmap(lambda a, t: near_tip_angle(a, t, mode))(r, theta))
            out += k * np.stack([local[:, 0], -local[:, 2], local[:, 1]])        # e1 = x, e2 = z, e3 = -y
        return out
    edges, u, m, residual = solve(nodes, tets, lambda mesh: mesh.facets_satisfying(
        lambda x: x[0] ** 2 + x[2] ** 2 > 0.8, boundaries_only=True), held_value=held)
    hats = np.stack([nodes[:, 1] == y for y in (0.5, 0.25, 0.0)], axis=1).astype(float)
    e1 = np.broadcast_to([1.0, 0.0, 0.0], nodes.shape)
    planes = ((np.array([0, -1.0, 0]), 0.0), (np.array([0, 1.0, 0]), 0.5))
    solution = Solution(nodes, tets, edges, u, m)
    return nodes, tets, front, edges, u, m, front_values(solution, front, hats, e1, False, planes), residual


def near_tip_angle(r, t, mode):
    """The displacement of ``near_tip`` with the angle given, so that theta = -pi stays on the lower face."""
    f, s, c, k = jnp.sqrt(r / (2 * jnp.pi)) / (2 * MU), jnp.sin(t / 2), jnp.cos(t / 2), 3 - 4 * NU
    if mode == 3:
        return jnp.array([0 * r, 0 * r, 4 * f * s])
    if mode == 1:
        return jnp.array([f * c * (k - jnp.cos(t)), f * s * (k - jnp.cos(t)), 0 * r])
    return jnp.array([f * s * (k + 2 + jnp.cos(t)), -f * c * (k - 2 + jnp.cos(t)), 0 * r])


# ---- the record -----------------------------------------------------------------------------------------------------

def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def values_digest(arrays):
    digest = hashlib.sha256()
    for name, array in sorted(arrays.items()):
        array = np.asarray(array)
        for part in (name, array.dtype.str, repr(array.shape)):
            digest.update(part.encode() + b"\0")
        digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def spec(name, unit, array):
    array = np.ascontiguousarray(array)
    return {"name": name, "unit": unit, "dtype": array.dtype.str, "shape": list(array.shape),
            "data": array.ravel().tolist()}


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    started = time.time()
    arrays, units, residuals = {}, {}, {}
    for name, case in (("circular", circular_case), ("straight", straight_case)):
        nodes, tets, front, edges, u, m, values, residuals[name] = case()
        for key, unit, array in (("vertices", "m", nodes), ("tetrahedra", "1", tets.astype(np.int64)),
                                 ("front", "1", front.astype(np.int64)), ("edges", "1", edges.astype(np.int64)),
                                 ("displacement_vertices", "m", u), ("displacement_edges", "m", m),
                                 ("j_integral", "N/m", values[:, 0]),
                                 ("stress_intensity_factors", "N/m^(3/2)", values[:, 1:])):
            arrays[f"{name}_{key}"], units[f"{name}_{key}"] = np.ascontiguousarray(array), unit
        print(name, len(nodes), "vertices", len(tets), "tetrahedra, residual", residuals[name])
    wall = time.time() - started
    inputs = {"case": __doc__.split("\n\n", 2)[2], "material": {"youngs_modulus": E, "poisson_ratio": NU},
              "integration_annulus_radii": [R_IN, R_OUT], "circular_top_traction": TOP.tolist(),
              "straight_stress_intensity_factors": list(K_STRAIGHT)}
    digest = values_digest(arrays)
    record = {
        "schema": "openphysics.reference-values/1", "case": "fracture3d_crack_front",
        "physics": "3D linear elastic fracture: J, K_I, K_II and K_III along a quarter-circular and a straight crack front "
                   "under mixed loading",
        "comparison": "same-discretization",
        "role": "independent code-to-code reference: the stored meshes solved by scikit-fem with J and interaction integrals "
                "coded here in Cartesian axes; the product's values are compared in the consumer. Written by the author of "
                "the product code, before the product was run on these cases",
        "references": [{
            "tool": "scikit-fem", "version": skfem.__version__, "build": f"PyPI wheel scikit-fem-{skfem.__version__}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/kinnala/scikit-fem",
            "install": {"kind": "pip", "command": f"python -m pip install scikit-fem=={skfem.__version__}",
                        "lock": "the repository's pinned development environment"},
            "settings": {"forms": "lambda div u div v + 2 mu eps(u):eps(v); t . v on the top",
                         "quadrature": "intorder 2 (stiffness, exact), 4 (load)",
                         "solvers": "SciPy splu (SuperLU) with one refinement step",
                         "auxiliary fields": f"derivatives by JAX {jax.__version__} forward mode, float64"},
            "discretization": {"kind": "ElementVector(ElementTetP2) on MeshTet"},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "own mesh rule, assembly, solve and integrals; no openphysics package imported"}}],
        "generator": {"path": GENERATOR,
                      "sha256": hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                      "command": f"python {GENERATOR} OUTPUT_DIRECTORY",
                      "product_commit": git("rev-parse", "HEAD"), "clean": git("status", "--porcelain") == ""},
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64",
                        "backend/device": f"cpu, SciPy {scipy.__version__} (SuperLU), JAX {jax.__version__}"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(wall, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time", "threads"]},
        "inputs": inputs,
        "matched": ["meshes, material, loads and supports", "P2 straight-sided tetrahedra", "the fields q and alpha",
                    "near-tip fields and their osculating circle", "quadrature points of the integrals"],
        "not_matched": ["assembly and linear solver", "gradients of the auxiliary fields (automatic here, closed forms in "
                        "the product)"],
        "reference_self_check": [f"relative residual of the free rows: circular {residuals['circular']:.1e}, straight "
                                 f"{residuals['straight']:.1e}"],
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows", "a repeated run for bitwise determinism", "finer meshes"],
        "values": [spec(name, units[name], a) for name, a in sorted(arrays.items())],
        "values_sha256": digest,
        "content_sha256": hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": digest})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "JAX compilation is inside the wall time; source: generator",
                         "cost.compute_s": "only the wall time was recorded; source: generator",
                         "cost.threads": "BLAS threads left at the default and not logged; source: generator"},
        "regeneration": []}
    path = out / "fracture3d_crack_front.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes", record["reference_self_check"])


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else HERE)
