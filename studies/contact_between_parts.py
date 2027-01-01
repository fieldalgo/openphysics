# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Contact between the touching bodies of a part: a feasibility study (no gate, no public API).

Two elastic bodies touch on faces whose meshes match node for node (a coincident pair at each place), press without
pulling, without friction, with small sliding and an initial gap of 0. Unknowns: the displacement u (linear, quadratic
straight-sided or quadratic with curved edges) and a pressure p, linear on the contact faces, at their vertices. With n
the normal out of the first body, psi_i the vertex hat and G the matrix of the weighted gaps,

    g_i = integral of psi_i (u_2 - u_1) . n,   K u = f + G^T p,   g >= 0,  p >= 0,  p_i g_i = 0,

solved by the primal-dual active set (a set A of pressed vertices: g = 0 on A, p = 0 off it). Each set is one symmetric
indefinite system, factored on the dense fronts of a pattern that holds every contact vertex, each pressure in the same
group as the two nodes it couples (``galerkin.core.cholesky.IndefiniteFactor``); below, "the whole system".

Criteria, written before any run. One that is not met is reported as it is.

Q1 size (first order, two stacked boxes meshed by the CAD route's mesher, and ``galerkin.contact3d`` on the same mesh)
  1a  the whole system's pressures equal contact3d's within 1e-6 of the largest pressure, with the same active set;
  1b  a route is usable for CAD sizes if 10,000 touching vertices and 300,000 unknowns take at most 8,192 MB and 900 s;
  1c  reported, no threshold: time and peak memory of both routes against unknowns and touching vertices.
Q2 second order
  2a  patch test, two stacked blocks under uniform pressure: every p_i within 1e-9 of it, both orders;
  2b  smooth manufactured pressure: observed orders on the last two meshes, quadratic: displacement L2 >= 2.7, energy
      >= 1.8, pressure L2 >= 1.5; linear: 1.8, 0.9, 1.0;
  2c  no oscillation: on the finest mesh the largest difference between the error at an interior vertex and the mean
      error of its neighbours is at most 1 % of the largest pressure;
  2d  controls, to say why: quadratic pressure on quadratic displacement, and node-to-node forces at every quadratic node.
Q3 bodies held by supports and contact together
  3a  the rigid motions left are found before any solve from supports and contact alone: the right number and kind on
      every listed case, as built and turned by an arbitrary rotation, the smallest singular value of a held motion
      at least 1e6 times the largest of a free one;
  3b  a body held only by contact in the pressed direction gives the closed solution within 1e-8;
  3c  a load that pulls a body off is told from one that holds it, before any solve.
Q4 curved faces (a core in a ring of the same radius under outside pressure: the interface pressure is uniform, Lame)
  4a  with 32 edges round the circle the vertex pressures are within 5 % of the closed value, by order and by normal
      (the facet's, the mean of the facets at a vertex, the true cylinder's);
  4b  reported: whether a round pin's turning in its hole is found as free, by normal.
Q5 lift-off (a plate pressed at its middle on a block: its ends rise)
  5a  at most 20 iterations on every mesh, no cycle, from both starts (every vertex pressed; none);
  5b  both starts end at the same set; ten times the load gives the same set and ten times the pressures within 1e-8.

Usage: python studies/contact_between_parts.py {q1|q2|q3|q4|q5|check} [options]; one JSON line per record.
Steel, E 200 GPa and nu 0.3, except where a case says otherwise.
"""
import argparse
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

E, NU = 2e11, 0.3
LAME = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))
#: local edges of a tetrahedron and of a triangle, in the order of the quadratic nodes after the vertices
TET_EDGES = np.array([[0, 1], [1, 2], [0, 2], [0, 3], [1, 3], [2, 3]])
TRI_EDGES = np.array([[0, 1], [1, 2], [0, 2]])


def say(**row):
    row["peak_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
    print(json.dumps(row, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x)), flush=True)


# ---- shapes and rules ------------------------------------------------------------------------------------------------

def _gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def triangle_rule(n=4):
    """Barycentric points and weights (sum 1) by the collapsed product rule, exact to degree 2 n - 2."""
    x, w = _gauss(n)
    a, b = np.meshgrid(x, x, indexing="ij")
    l1, l2 = a.ravel(), (b * (1 - a)).ravel()
    return np.column_stack([1 - l1 - l2, l1, l2]), (2 * np.outer(w, w) * (1 - a)).ravel()


def tetrahedron_rule(n):
    if n == 1:
        return np.full((1, 4), 0.25), np.ones(1)
    x, w = _gauss(n)
    a, b, c = np.meshgrid(x, x, x, indexing="ij")
    l1, l2, l3 = a.ravel(), (b * (1 - a)).ravel(), (c * (1 - a) * (1 - b)).ravel()
    weight = 6 * np.einsum("i,j,k->ijk", w, w, w) * (1 - a) ** 2 * (1 - b)
    return np.column_stack([1 - l1 - l2 - l3, l1, l2, l3]), weight.ravel()


def shapes(bary, order, edges):
    """(points, nodes) values and (points, nodes, corners) derivatives by the barycentric coordinates."""
    k = bary.shape[1]
    if order == 1:
        return bary, np.broadcast_to(np.eye(k), (len(bary), k, k))
    i, j = edges.T
    value = np.column_stack([bary * (2 * bary - 1), 4 * bary[:, i] * bary[:, j]])
    slope = np.zeros((len(bary), k + len(edges), k))
    slope[:, range(k), range(k)] = 4 * bary - 1
    slope[:, range(k, k + len(edges)), i] = 4 * bary[:, j]
    slope[:, range(k, k + len(edges)), j] = 4 * bary[:, i]
    return value, slope


# ---- the model: bodies apart, matched contact faces ------------------------------------------------------------------

class Model:
    """Bodies of a mesh whose tetrahedra of different ``regions`` share nodes on their contact faces, taken apart.

    order 1 or 2; bend(points, ends) -> points: where the middle nodes of a curved mesh go (None: straight)."""

    def __init__(self, nodes, tets, regions, order=1, bend=None, young=None):
        self.young = None if young is None else np.asarray(young, float)[np.asarray(regions)] / E
        nodes, tets, regions = np.asarray(nodes, float), np.asarray(tets), np.asarray(regions)
        count = len(nodes)
        keys, cells = np.unique(regions[:, None] * count + tets, return_inverse=True)
        cells = cells.reshape(tets.shape)
        self.vertices, self.order, self.regions = len(keys), order, regions
        self.x, self.place, self.body = nodes[keys % count], keys % count, keys // count
        faces = np.concatenate([cells[:, f] for f in ([1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1])])
        home = np.tile(np.arange(len(cells)), 4)
        _, first, again = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
        self.outer, home = faces[first[again == 1]], home[first[again == 1]]          # wound outward below
        opposite = self.x[cells[home]].mean(axis=1)
        p = self.x[self.outer]
        inward = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p.mean(axis=1) - opposite) < 0
        self.outer[inward] = self.outer[inward][:, [0, 2, 1]]
        # contact faces: outer faces of two bodies at the same three places; the body of the lower number is the first
        at = np.sort(self.place[self.outer], axis=1)
        order_ = np.lexsort([self.body[self.outer[:, 0]], *at.T])
        same = np.flatnonzero(np.all(at[order_][1:] == at[order_][:-1], axis=1))
        one, two = order_[same], order_[same + 1]
        self.first = self.outer[one]
        twin = {(b, pl): i for i, (b, pl) in enumerate(zip(self.body.tolist(), self.place.tolist()))}
        other = self.body[self.outer[two][:, 0]]
        self.second = np.array([[twin[(int(b), int(pl))] for pl in self.place[t]] for b, t in zip(other, self.first)],
                               dtype=int).reshape(-1, 3)
        self.free_faces = np.setdiff1d(np.arange(len(self.outer)), np.concatenate([one, two]))
        self.cells = cells
        if order == 2:
            ends = np.sort(cells[:, TET_EDGES].reshape(-1, 2), axis=1)
            self.ends, number = np.unique(ends, axis=0, return_inverse=True)
            self.cells = np.column_stack([cells, number.reshape(-1, 6) + self.vertices])
            middle = self.x[self.ends].mean(axis=1)
            if bend is not None:
                middle = bend(middle, self.x[self.ends])
            self.x = np.vstack([self.x, middle])
            self.body = np.concatenate([self.body, self.body[self.ends[:, 0]]])
            pair = np.sort(self.place[self.ends], axis=1)
            _, where = np.unique(pair, axis=0, return_inverse=True)
            self.place = np.concatenate([self.place, where.ravel() + count])
        self.curved = bend is not None and order == 2
        self.size = 3 * len(self.x)

    def lift(self, triangles):
        """The nodes of these triangles at the model's order."""
        if self.order == 1:
            return triangles
        pairs = np.sort(triangles[:, TRI_EDGES].reshape(-1, 2), axis=1)
        key = self.ends[:, 0] * self.vertices + self.ends[:, 1]
        return np.column_stack([triangles, np.searchsorted(key, pairs[:, 0] * self.vertices + pairs[:, 1]).reshape(-1, 3)
                                + self.vertices])

    def _maps(self, bary, cells):
        value, slope = shapes(bary, self.order, TET_EDGES)
        local = slope[:, :, 1:] - slope[:, :, :1]                                     # by the three free coordinates
        jac = np.einsum("qna,eni->qeia", local, self.x[cells])
        return value, np.einsum("qna,qeai->qeni", local, np.linalg.inv(jac)), np.linalg.det(jac) / 6

    def stiffness(self, block=20000):
        rule = tetrahedron_rule(1 if self.order == 1 else 4 if self.curved else 3)
        lam, mu = LAME
        total = sp.csr_matrix((self.size, self.size))
        for s in range(0, len(self.cells), block):
            cells = self.cells[s:s + block]
            _, grad, vol = self._maps(rule[0], cells)
            w = rule[1][:, None] * np.abs(vol) * (1.0 if self.young is None else self.young[s:s + block])
            n = cells.shape[1]
            gg = np.einsum("qe,qeni,qemj->enimj", w, grad, grad, optimize=True)
            trace = np.einsum("enimi->enm", gg)
            ke = lam * gg + mu * np.swapaxes(gg, 2, 4)
            for i in range(3):
                ke[:, :, i, :, i] += mu * trace
            dof = (3 * cells[:, :, None] + np.arange(3)).reshape(len(cells), -1)
            rows = np.repeat(dof, 3 * n, axis=1).ravel()
            cols = np.tile(dof, (1, 3 * n)).ravel()
            total = total + sp.coo_matrix((ke.reshape(len(cells), -1).ravel(), (rows, cols)), shape=total.shape).tocsr()
        return total

    def load(self, body_force=None, faces=None, traction=None):
        """The load of ``body_force(points)`` and of ``traction(points, normals)`` on these outward triangles."""
        f = np.zeros((len(self.x), 3))
        if body_force is not None:
            bary, w = tetrahedron_rule(4)
            value, _, vol = self._maps(bary, self.cells)
            for q in range(len(w)):
                at = np.einsum("n,eni->ei", value[q], self.x[self.cells])
                part = np.einsum("e,ei,n->eni", w[q] * np.abs(vol[q]), body_force(at), value[q])
                np.add.at(f, self.cells, part)
        if traction is not None:
            tri = self.lift(self.outer[faces])
            value, weight, normal, at = self.surface(tri)
            np.add.at(f, tri, np.einsum("qe,qei,qn->eni", weight, traction(at, normal), value))
        return f.ravel()

    def surface(self, tri, n=5):
        """Shape values (q, nodes), area weights (q, e), unit normals and points (q, e, 3) on triangles of this order."""
        bary, w = triangle_rule(n)
        value, slope = shapes(bary, self.order, TRI_EDGES)
        local = slope[:, :, 1:] - slope[:, :, :1]
        t = np.einsum("qna,eni->qeia", local, self.x[tri])
        cross = np.cross(t[..., 0], t[..., 1])
        size = np.linalg.norm(cross, axis=-1)
        return value, w[:, None] * size / 2, cross / size[..., None], np.einsum("qn,eni->qei", value, self.x[tri])


def box(lengths, cells, origin=(0, 0, 0)):
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(*lengths, *cells)
    return np.asarray(mesh.nodes) + np.asarray(origin), np.asarray(mesh.tets)


def stacked(nx, ny, nz, lx=1.0, ly=1.0, lz=1.0):
    """One box cut at half its height into two bodies, the upper one (0) the first: its normal points down."""
    nodes, tets = box((lx, ly, lz), (nx, ny, nz), (0, 0, -lz / 2))
    return nodes, tets, (nodes[tets][:, :, 2].mean(axis=1) < 0).astype(int)


# ---- contact ---------------------------------------------------------------------------------------------------------

class Contact:
    """G of a model's contact faces; normal "facet", "mean" (of the facets at a vertex) or a function of the points.

    pressure "vertex" (linear), "quadratic" (at every quadratic node) or "nodes" (node-to-node forces)."""

    def __init__(self, model, normal="facet", pressure="vertex"):
        one, two = model.lift(model.first), model.lift(model.second)
        value, weight, n, at = model.surface(one)
        if callable(normal):
            n = normal(at, n)
        elif normal == "mean":
            mean = np.zeros((model.vertices, 3))
            area = np.einsum("qe,qei->ei", weight, n)
            for k in range(3):
                np.add.at(mean, model.first[:, k], area)
            mean /= np.maximum(np.linalg.norm(mean, axis=1, keepdims=True), 1e-300)
            bary = triangle_rule(5)[0]
            n = np.einsum("qk,eki->qei", bary, mean[model.first])
            n /= np.linalg.norm(n, axis=-1, keepdims=True)
        bary = triangle_rule(5)[0]
        hat, carriers = (bary, model.first) if pressure == "vertex" else (value, one)
        self.at, row = np.unique(carriers, return_inverse=True)
        row = row.reshape(carriers.shape)
        if pressure == "nodes":                                                       # u_2 = u_1 along n at each node
            mean = np.zeros((len(self.at), 3))
            np.add.at(mean, row, np.einsum("qe,qei->ei", weight, n)[:, None])
            self.weight = np.ones(len(self.at))
            mean /= np.linalg.norm(mean, axis=1, keepdims=True)
            twin = np.zeros(len(self.at), dtype=int)
            twin[row] = two
            rows = np.repeat(np.arange(len(self.at)), 3)
            dof = lambda v: (3 * v[:, None] + np.arange(3)).ravel()                  # noqa: E731
            self.G = (sp.coo_matrix((mean.ravel(), (rows, dof(twin))), shape=(len(self.at), model.size))
                      - sp.coo_matrix((mean.ravel(), (rows, dof(self.at))), shape=(len(self.at), model.size))).tocsr()
        else:
            part = np.einsum("qe,qa,qn,qei->eani", weight, hat, value, n, optimize=True)
            rows = np.broadcast_to(row[:, :, None, None], part.shape).ravel()
            G = 0
            for sign, tri in ((-1, one), (1, two)):
                cols = np.broadcast_to((3 * tri[:, :, None] + np.arange(3))[:, None], part.shape).ravel()
                G = G + sign * sp.coo_matrix((part.ravel(), (rows, cols)), shape=(len(self.at), model.size)).tocsr()
            self.G = G
            self.weight = np.zeros(len(self.at))
            np.add.at(self.weight, row, np.einsum("qe,qa->ea", weight, hat))
        self.row, self.hat, self.area, self.points = row, hat, weight, at


class Cycle(RuntimeError):
    pass


class Whole:
    """The active-set solve by one indefinite factor of the whole system per set.

    ground: a share of the mean diagonal added to K for bodies that a passing set leaves loose; the last set is then
    iterated to the system without it."""

    def __init__(self, model, K, contact, fixed, ground=0.0):
        from galerkin.core.cholesky import Fronts
        size, G = model.size, contact.G
        self.free = np.setdiff1d(np.arange(size), fixed)
        self.K, self.G = K, G
        Gf = G[:, self.free].tocsr()
        self.able = np.asarray(abs(Gf).sum(axis=1)).ravel() > 1e-9 * np.maximum(contact.weight, 1e-300)
        Kf = K[self.free][:, self.free].tocsr()
        self.scale = Kf.diagonal().mean() / np.median(np.abs(Gf.data[np.abs(Gf.data) > 0]))
        m, n = G.shape[0], len(self.free)
        self.n, self.m = n, m
        pattern = sp.bmat([[_ones(Kf), _ones(Gf).T], [_ones(Gf), sp.identity(m)]], format="csc")
        pattern = (pattern + pattern.T).tocsc()
        pattern.sort_indices()
        node = np.concatenate([self.free // 3, contact.at])
        self.points, self.group = model.x[node], np.unique(model.place[node], return_inverse=True)[1].ravel()
        self.pattern = pattern
        start = time.perf_counter()
        self.fronts = Fronts(pattern, self.points, self.group)
        self.order_s = time.perf_counter() - start
        self.Kf, self.Gf = Kf, Gf
        self.add = ground * Kf.diagonal().mean()
        self.factor_s, self.factors = 0.0, 0

    def _factor(self, active):
        from galerkin.core.cholesky import IndefiniteFactor
        on = sp.diags(active.astype(float))
        K = self.Kf + self.add * sp.identity(self.n) if self.add else self.Kf
        C = -self.scale * (on @ self.Gf)
        off = sp.diags(np.where(active, 0.0, self.Kf.diagonal().mean()))
        S = sp.bmat([[K, C.T], [C, off]], format="csc")
        full = sp.csc_matrix((np.zeros(self.pattern.nnz), self.pattern.indices, self.pattern.indptr), shape=self.pattern.shape)
        column = np.repeat(np.arange(S.shape[0], dtype=np.int64), np.diff(S.indptr))
        home = np.repeat(np.arange(S.shape[0], dtype=np.int64), np.diff(full.indptr)) * S.shape[0] + full.indices
        full.data[np.searchsorted(home, column * S.shape[0] + S.indices)] = S.data
        start = time.perf_counter()
        self.lu = IndefiniteFactor(full, fronts=self.fronts)
        self.factor_s += time.perf_counter() - start
        self.factors += 1

    def solve(self, f, values, fixed, start="all", limit=50, log=None):
        """(u, p, active, iterations)."""
        u = np.zeros(self.K.shape[0])
        u[fixed] = values
        right = (f - self.K @ u)[self.free]
        gap0 = self.G @ u
        active = self.able.copy() if start == "all" else np.zeros(self.m, bool)
        c = self.scale
        seen = [active.copy()]
        for iteration in range(1, limit + 1):
            self._factor(active)
            b = np.concatenate([right, np.where(active, self.scale * gap0, 0.0)])
            x = self.lu.solve(b)
            if self.add:                                                              # to the system without the ground
                for _ in range(200):
                    new = self.lu.solve(b + np.concatenate([self.add * x[:self.n], np.zeros(self.m)]))
                    done = np.linalg.norm(new - x) <= 1e-13 * np.linalg.norm(new)
                    x = new
                    if done:
                        break
            p = self.scale * x[self.n:] * active
            g = gap0 + self.Gf @ x[:self.n]
            new = (p - c * self.scale * g > 0) & self.able
            if log is not None:
                log.append(int(np.sum(new != active)))
            if np.array_equal(new, active):
                u[self.free] = x[:self.n]
                return u, p, active, iteration
            if any(np.array_equal(new, old) for old in seen):
                raise Cycle(f"the set of iteration {iteration} was seen before")
            seen.append(new.copy())
            active = new
        raise Cycle(f"no end within {limit} iterations")


def _ones(matrix):
    matrix = matrix.tocsr()
    return sp.csr_matrix((np.ones(matrix.nnz), matrix.indices, matrix.indptr), shape=matrix.shape)


# ---- rigid motions ---------------------------------------------------------------------------------------------------

def rigid(model, contact, fixed):
    """What supports and contact leave free: a dict of the singular values of the held and the free motions (relative to
    the largest), the free motions as (body, turn (3,), shift at the body's middle (3,)) and the basis.

    Each body's six motions are scaled to one unit at its size; the supports take some away on that body, then the
    weighted mean gaps of every contact vertex join the bodies, both ways (a pressed contact)."""
    bodies = np.unique(model.body)
    basis, owners = [], []
    for b in bodies:
        nodes = np.flatnonzero(model.body == b)
        x = model.x[nodes]
        middle, size = x.mean(axis=0), np.linalg.norm(np.ptp(x, axis=0)) / 2
        R = np.zeros((model.size, 6))
        for k in range(3):
            R[3 * nodes + k, k] = 1.0
            turn = np.cross(np.eye(3)[k], (x - middle) / size)
            for i in range(3):
                R[3 * nodes + i, 3 + k] = turn[:, i]
        held = np.intersect1d(fixed, (3 * nodes[:, None] + np.arange(3)).ravel())
        if len(held):
            _, s, V = np.linalg.svd(R[held] / np.sqrt(len(held)), full_matrices=True)
            s = np.concatenate([s, np.zeros(6 - len(s))])
            R = R @ V[s <= 1e-9 * max(s[0], 1e-300)].T
        basis.append(R)
        owners += [(int(b), middle, size)] * R.shape[1]
    R = np.column_stack(basis)
    if not R.shape[1]:
        return dict(held=[], free=[], motions=[], basis=R)
    C = sp.diags(1 / contact.weight) @ contact.G @ R / np.sqrt(len(contact.weight))
    _, s, V = np.linalg.svd(C, full_matrices=True)
    s = np.concatenate([s, np.zeros(R.shape[1] - len(s))]) if len(s) < R.shape[1] else s
    return dict(values=s / max(s[0], 1e-300), V=V, basis=R)


def motion(model, field):
    """(body, turn about its middle per unit, shift of its middle) of each body of a rigid field, the largest first."""
    out = []
    for b in np.unique(model.body):
        nodes = np.flatnonzero(model.body == b)
        x, v = model.x[nodes], field.reshape(-1, 3)[nodes]
        middle = x.mean(axis=0)
        A = np.zeros((3 * len(nodes), 6))
        for k in range(3):
            A[k::3, k] = 1
            A[:, 3 + k] = np.cross(np.eye(3)[k], x - middle).ravel()
        q = np.linalg.lstsq(A, v.ravel(), rcond=None)[0]
        out.append((int(b), q[3:] * np.linalg.norm(np.ptp(x, axis=0)) / 2, q[:3]))
    return sorted(out, key=lambda r: -np.linalg.norm(np.concatenate(r[1:])))


def presses(contact, basis, f):
    """Whether pressures p >= 0 exist that balance the load ``f`` on the rigid motions in ``basis``: a linear programme."""
    from scipy.optimize import linprog
    A, b = (basis.T @ contact.G.T), -(basis.T @ f)
    size = max(np.abs(b).max(), 1e-300)
    scale = np.abs(A).max()
    done = linprog(np.ones(A.shape[1]), A_eq=np.asarray(A) / scale, b_eq=b / size, bounds=(0, None), method="highs")
    return bool(done.status == 0)


# ---- the questions ---------------------------------------------------------------------------------------------------

def dofs(nodes, *components):
    return (3 * np.asarray(nodes)[:, None] + np.asarray(components)).ravel()


def check():
    """The study's own stiffness against the engine's, both orders."""
    from galerkin._solid_operators3d import SolidOperators
    from galerkin.mesh3d import Mesh3D
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    nodes, tets = box((1.0, 0.7, 0.5), (3, 3, 3))
    for order in (1, 2):
        mesh = Mesh3D(nodes, tets) if order == 1 else QuadraticMesh3D.from_mesh(Mesh3D(nodes, tets))
        model = Model(nodes, tets, np.zeros(len(tets), int), order)
        K = SolidOperators(mesh, E, NU, 1.0).stiffness
        match = np.array([np.argmin(np.linalg.norm(model.x - x, axis=1)) for x in np.asarray(mesh.nodes)])
        mine = model.stiffness()[dofs(match, 0, 1, 2)][:, dofs(match, 0, 1, 2)]
        say(question="check", order=order, unknowns=model.size, largest_difference=abs(mine - K).max() / abs(K).max())


def exact():
    """A smooth field that leaves no shear on z = 0 and presses it: (u, gradient, stress, body force, pressure)."""
    import sympy as sy
    x, y, z = sy.symbols("x y z")
    u = [sy.Rational(1, 10) * sy.sin(x) * sy.cos(y) * sy.cos(sy.pi * z), sy.Rational(1, 10) * sy.cos(x) * sy.sin(y) * sy.cos(sy.pi * z),
         -sy.sin(z) * (1 + sy.cos(sy.pi * x) * sy.cos(sy.pi * y) / 2)]
    grad = sy.Matrix(3, 3, lambda i, j: sy.diff(u[i], (x, y, z)[j])) * sy.Float("1e-3")
    lam, mu = LAME
    strain = (grad + grad.T) / 2
    stress = lam * strain.trace() * sy.eye(3) + 2 * mu * strain
    force = [-sum(sy.diff(stress[i, j], (x, y, z)[j]) for j in range(3)) for i in range(3)]

    def of(parts):
        fs = [sy.lambdify((x, y, z), e, "numpy") for e in parts]
        return lambda P: np.stack([np.broadcast_to(np.asarray(g(P[..., 0], P[..., 1], P[..., 2]), float), P.shape[:-1]) for g in fs], axis=-1)
    return of([e * sy.Float("1e-3") for e in u]), of(list(grad)), of(list(stress)), of(force), of([-stress[2, 2]])


def q2():
    for order in (1, 2):                                                              # 2a
        for pressure in ("vertex", "nodes") + (("quadratic",) if order == 2 else ()):
            model = Model(*stacked(4, 4, 4), order)
            contact = Contact(model, pressure=pressure)
            x = model.x
            top, bottom = np.flatnonzero(x[:, 2] > 0.5 - 1e-9), np.flatnonzero(x[:, 2] < -0.5 + 1e-9)
            fixed = np.unique(np.concatenate([dofs(top, 2), dofs(bottom, 2), dofs(np.flatnonzero(x[:, 0] < 1e-9), 0),
                                              dofs(np.flatnonzero(x[:, 1] < 1e-9), 1)]))
            values = np.where(np.isin(fixed, dofs(top, 2)), -1e-3, 0.0)
            want = E * 1e-3
            try:
                u, p, active, turns = Whole(model, model.stiffness(), contact, fixed).solve(np.zeros(model.size), values, fixed)
            except Cycle as exc:
                say(question="2a", order=order, pressure=pressure, failed=str(exc))
                continue
            error = None if pressure == "nodes" else np.abs(p / want - 1).max()
            say(question="2a", order=order, pressure=pressure, iterations=turns, pressed=int(active.sum()), vertices=len(p), worst=error,
                lowest=float(p.min() / np.abs(p).max()),
                displacement=np.abs(u.reshape(-1, 3)[:, 2] + 1e-3 * (x[:, 2] + 0.5)).max() / 1e-3)
    u_, grad_, stress_, force_, pressure_ = exact()
    for order, ladder in ((1, (4, 8, 16, 24)), (2, (2, 4, 8, 12))):                   # 2b, 2c, 2d
        for pressure in ("vertex",) + (("quadratic",) if order == 2 else ()):
            last = None
            for n in ladder:
                model = Model(*stacked(n, n, n), order)
                contact = Contact(model, pressure=pressure)
                x = model.x
                ends = np.flatnonzero(np.abs(np.abs(x[:, 2]) - 0.5) < 1e-9)
                fixed = np.sort(dofs(ends, 0, 1, 2))
                side = np.array([i for i in model.free_faces if np.ptp(x[model.outer[i]][:, 2]) > 1e-9])
                traction = lambda P, N: np.einsum("qeij,qej->qei", stress_(P).reshape(*P.shape, 3), N)      # noqa: E731
                f = model.load(force_, side, traction)
                start = time.perf_counter()
                system = Whole(model, model.stiffness(), contact, fixed)
                try:
                    u, p, active, turns = system.solve(f, u_(x).ravel()[fixed], fixed)
                except Cycle as exc:
                    say(question="2b", order=order, pressure=pressure, cells=n, failed=str(exc))
                    last = None
                    continue
                bary, w = tetrahedron_rule(4)
                value, gradient, vol = model._maps(bary, model.cells)
                U = u.reshape(-1, 3)[model.cells]
                at = np.einsum("qn,eni->qei", value, x[model.cells])
                e0 = np.einsum("qn,eni->qei", value, U) - u_(at)
                e1 = np.einsum("qenj,eni->qeij", gradient, U) - grad_(at).reshape(*at.shape, 3)
                ew = w[:, None] * np.abs(vol)
                eps = (e1 + np.swapaxes(e1, 2, 3)) / 2
                energy = np.einsum("qe,qe->", ew, LAME[0] * np.trace(eps, axis1=2, axis2=3) ** 2 + 2 * LAME[1] * np.sum(eps ** 2, axis=(2, 3)))
                ph = np.einsum("qa,ea->qe", contact.hat, p[contact.row])
                pe = pressure_(contact.points)[..., 0]
                errors = np.array([np.sqrt(np.einsum("qe,qei->", ew, e0 ** 2)), np.sqrt(energy),
                                   np.sqrt(np.sum(contact.area * (ph - pe) ** 2) / np.sum(contact.area * pe ** 2))])
                e = p - pressure_(x[contact.at])[:, 0]
                links = sp.coo_matrix((np.ones(6 * len(contact.row)), (contact.row[:, [0, 1, 2, 1, 2, 0]].ravel(),
                                                                      contact.row[:, [1, 2, 0, 0, 1, 2]].ravel())), shape=(len(p),) * 2).tocsr()
                links.data[:] = 1
                mean = (links @ e) / np.asarray(links.sum(axis=1)).ravel()
                inside = np.all((x[contact.at][:, :2] > 1e-9) & (x[contact.at][:, :2] < 1 - 1e-9), axis=1)
                row = dict(question="2b", order=order, pressure=pressure, cells=n, unknowns=model.size, iterations=turns,
                           all_pressed=bool(active.all()), errors=[float(v) for v in errors], worst_vertex=np.abs(e).max() / pe.max(),
                           worst_inside=np.abs(e[inside]).max() / pe.max(), jump=np.abs(e - mean)[inside].max() / pe.max(), s=round(time.perf_counter() - start, 1))
                if last is not None:
                    row["orders"] = [float(v) for v in np.log(last[1] / errors) / np.log(n / last[0])]
                last = (n, errors)
                say(**row)


def turned(nodes, tets, regions, turn):
    if not turn:
        return nodes, tets, regions
    from scipy.spatial.transform import Rotation
    return nodes @ Rotation.from_rotvec([0.7, -1.1, 0.4]).as_matrix().T, tets, regions


def round_part(n, nz, radius=1.0, outside=2.0, length=0.5):
    """A core of ``radius`` in a ring to ``outside``, 8 n edges round each circle: squares taken to circles."""
    nodes, tets = box((2.0, 2.0, length), (2 * n * 2, 2 * n * 2, nz), (-1, -1, 0))
    a, b = nodes[:, 0], nodes[:, 1]
    far = np.maximum(np.abs(a), np.abs(b))
    r = np.where(far <= 0.5, 2 * far * radius, radius + (2 * far - 1) * (outside - radius))
    with np.errstate(divide="ignore", invalid="ignore"):
        angle = np.where(np.abs(a) >= np.abs(b), np.pi / 4 * b / np.where(a == 0, 1, a) + np.where(a < 0, np.pi, 0),
                         np.pi / 2 - np.pi / 4 * a / np.where(b == 0, 1, b) + np.where(b < 0, np.pi, 0))
    regions = (np.abs(nodes[tets][:, :, :2]).max(axis=2).max(axis=1) > 0.5 + 1e-9).astype(int)
    return np.column_stack([r * np.cos(angle), r * np.sin(angle), nodes[:, 2]]), tets, regions


def circle(radii):
    """Middle nodes of edges whose two ends lie on a cylinder of these radii go onto it."""
    def bend(middle, ends):
        r = np.linalg.norm(ends[:, :, :2], axis=2)
        out = middle.copy()
        for radius in radii:
            on = np.all(np.abs(r - radius) < 1e-9, axis=1)
            out[on, :2] *= radius / np.linalg.norm(middle[on, :2], axis=1, keepdims=True)
        return out
    return bend


def radial(points, normals):
    out = points * np.array([1.0, 1.0, 0.0])
    out /= np.linalg.norm(out, axis=-1, keepdims=True)
    return out * np.sign(np.sum(out * normals, axis=-1, keepdims=True))


def q3():
    def blocks(solid, n=3):
        """A 3 x 3 x 3 grid of unit blocks: ``solid(i, j, k)`` the region of each, None for no material."""
        nodes, tets = box((3.0, 3.0, 3.0), (3 * n,) * 3)
        cell = np.floor(nodes[tets].mean(axis=1) + 1e-9).astype(int)
        region = np.array([-1 if (r := solid(*c)) is None else r for c in cell])
        keep = region >= 0
        used, number = np.unique(tets[keep], return_inverse=True)
        return nodes[used], number.reshape(-1, 4), region[keep]
    middle = lambda i, j, k: (i, j, k) == (1, 1, 1)                                    # noqa: E731
    floor = lambda k: 1 if k == 0 else None                                          # noqa: E731
    cases = {
        "block on a flat face": (blocks(lambda i, j, k: 0 if middle(i, j, k) else floor(k)), 3),
        "block in a slot": (blocks(lambda i, j, k: 0 if middle(i, j, k) else 1 if k == 0 or (k == 1 and i != 1) else None), 1),
        "block in a corner": (blocks(lambda i, j, k: 0 if middle(i, j, k) else 1 if k == 0 or (k == 1 and (i == 0 or j == 0)) else None), 0),
        "block in a pocket": (blocks(lambda i, j, k: 0 if middle(i, j, k) else 1 if k <= 1 else None), 0),
        "two blocks stacked loose": (blocks(lambda i, j, k: 0 if middle(i, j, k) else 2 if (i, j, k) == (1, 1, 2) else floor(k)), 6),
    }
    for name, (mesh, want) in cases.items():                                          # 3a
        for turn in (False, True):
            for order in (1, 2):
                model = Model(*turned(*mesh, turn), order)
                fixed = dofs(np.flatnonzero(model.body == 1), 0, 1, 2)
                found = rigid(model, Contact(model), fixed)
                s = found["values"]
                free = [motion(model, found["basis"] @ v)[0] for v in found["V"][len(s) - want:]] if want else []
                say(question="3a", case=name, turned=turn, order=order, want=want, held=float(s[len(s) - want - 1]),
                    loose=float(s[len(s) - want]) if want else None,
                    motions=[dict(body=b, turn=np.round(t, 6), shift=np.round(m, 6)) for b, t, m in free] if not turn else None)
    for normal in ("facet", "mean", "true"):                                          # 4b
        for order, curved in ((1, False), (2, False), (2, True)):
            for n in (2, 4, 8):
                model = Model(*round_part(n, 2), order, circle((1.0,)) if curved else None)
                fixed = dofs(np.flatnonzero(model.body == 1), 0, 1, 2)
                s = rigid(model, Contact(model, radial if normal == "true" else normal), fixed)["values"]
                say(question="4b", normal=normal, order=order, curved=curved, edges=8 * n, smallest=[float(v) for v in s[-3:]])
    for order in (1, 2):                                                              # 3b
        for loose in (0, 1):
            for ground in (0.0, 1e-6):
                model = Model(*stacked(4, 4, 4), order)
                x = model.x
                plane = np.flatnonzero(np.abs(x[:, 2]) > 0.5 - 1e-9)
                held = plane[model.body[plane] != loose]
                faces = np.array([i for i in model.free_faces if model.body[model.outer[i][0]] == loose
                                  and np.all(np.abs(x[model.outer[i]][:, 2]) > 0.5 - 1e-9)])
                fixed = np.unique(np.concatenate([dofs(held, 2), dofs(np.flatnonzero(x[:, 0] < 1e-9), 0), dofs(np.flatnonzero(x[:, 1] < 1e-9), 1)]))
                f = model.load(None, faces, lambda P, N: -1e6 * N)
                contact = Contact(model)
                row = dict(question="3b", order=order, body_without_support=loose, ground=ground)
                try:
                    u, p, active, turns = Whole(model, model.stiffness(), contact, fixed, ground).solve(f, np.zeros(len(fixed)), fixed)
                    say(**row, iterations=turns, worst=np.abs(p / 1e6 - 1).max())
                except (ValueError, Cycle) as exc:
                    say(**row, failed=f"{type(exc).__name__}: {exc}")
                if order == 1 and not ground:                                          # 3c
                    found = rigid(model, contact, fixed)
                    for load, at in (("pressed", None), ("pulled", None), ("pressed inside the edge", 0.9), ("pressed past the edge", 1.1)):
                        g = f if load != "pulled" else -f
                        if at is not None:                                              # a force at x = at on the top, by moment
                            node = np.flatnonzero(model.body == loose)
                            g = np.zeros(model.size)
                            z = x[node].mean(axis=0)
                            a = x[node][:, 0] - z[0]
                            g[dofs(node, 2)] = (-1 if loose == 0 else 1) * (1 / len(node) + (at - z[0]) * a / np.sum(a ** 2))
                        say(question="3c", body=loose, load=load, holds=presses(contact, found["basis"], g), motions=found["basis"].shape[1])


def q4():
    Ec, Er, P, a, b = 2e10, 2e11, 1e6, 1.0, 2.0
    k = (1 + NU) * a / (b ** 2 - a ** 2) / Er
    # core u = -q a (1 + nu)(1 - 2 nu) / Ec; ring u = k ((q a^2 - P b^2)(1 - 2 nu) + (q - P) b^2)
    q = k * P * b ** 2 * (2 - 2 * NU) / (k * (a ** 2 * (1 - 2 * NU) + b ** 2) + a * (1 + NU) * (1 - 2 * NU) / Ec)
    for order, curved in ((1, False), (2, False), (2, True)):
        for normal in ("facet", "mean", "true"):
            for n in (1, 2, 4, 8) if order == 1 else (1, 2, 4):
                model = Model(*round_part(n, 1, a, b, 0.25), order, circle((a, b)) if curved else None, young=(Ec, Er))
                x = model.x
                contact = Contact(model, radial if normal == "true" else normal)
                fixed = np.unique(np.concatenate([np.arange(2, model.size, 3), dofs(np.flatnonzero(np.abs(x[:, 0]) < 1e-9), 0),
                                                  dofs(np.flatnonzero(np.abs(x[:, 1]) < 1e-9), 1)]))
                faces = np.array([i for i in model.free_faces if np.all(np.linalg.norm(x[model.outer[i]][:, :2], axis=1) > b - 1e-9)
                                  and np.ptp(x[model.outer[i]][:, 2]) > 1e-9])
                f = model.load(None, faces, lambda Y, N: -P * N)
                row = dict(question="4a", order=order, curved=curved, normal=normal, edges=8 * n, unknowns=model.size)
                try:
                    u, p, active, turns = Whole(model, model.stiffness(), contact, fixed).solve(f, np.zeros(len(fixed)), fixed)
                    say(**row, iterations=turns, all_pressed=bool(active.all()), closed=q, worst=np.abs(p / q - 1).max(),
                        mean=float(np.sum(contact.weight * p) / np.sum(contact.weight) / q - 1), spread=float(np.ptp(p) / q))
                except (ValueError, Cycle) as exc:
                    say(**row, failed=f"{type(exc).__name__}: {exc}")


def q5():
    for order, ladder in ((1, (16, 32, 64, 96)), (2, (16, 32, 48))):
        for nx in ladder:
            nz = 3 * nx // 16
            nodes, tets = box((4.0, 0.25, 1.5), (nx, max(1, nx // 16), nz), (-2, 0, -1))
            regions = (nodes[tets][:, :, 2].mean(axis=1) < 0).astype(int)
            model = Model(nodes, tets, regions, order)
            x = model.x
            fixed = np.unique(np.concatenate([dofs(np.flatnonzero(x[:, 2] < -1 + 1e-9), 0, 1, 2), dofs(np.flatnonzero(np.abs(x[:, 0]) < 1e-9), 0),
                                              dofs(np.flatnonzero((x[:, 1] < 1e-9) | (x[:, 1] > 0.25 - 1e-9)), 1)]))
            faces = np.array([i for i in model.free_faces if np.all(x[model.outer[i]][:, 2] > 0.5 - 1e-9) and np.all(np.abs(x[model.outer[i]][:, 0]) < 0.25 + 1e-9)])
            f = model.load(None, faces, lambda P, N: -1e6 * N)
            contact, K, sets = Contact(model), model.stiffness(), []
            for start, ground, times in (("all", 0.0, 1), ("all", 1e-6, 1), ("none", 1e-6, 1), ("all", 0.0, 10)):
                log, begun = [], time.perf_counter()
                row = dict(question="5", order=order, cells=nx, unknowns=model.size, vertices=contact.G.shape[0], start=start, ground=ground, load=times)
                try:
                    system = Whole(model, K, contact, fixed, ground)
                    u, p, active, turns = system.solve(times * f, np.zeros(len(fixed)), fixed, start, log=log)
                except (ValueError, Cycle) as exc:
                    say(**row, failed=f"{type(exc).__name__}: {exc}", changes=log)
                    continue
                sets.append((active, p / times))
                across = np.abs(x[contact.at][active][:, 0]).max()
                say(**row, iterations=turns, changes=log, pressed=int(active.sum()), half_width=across,
                    same_set=bool(np.array_equal(active, sets[0][0])), pressure_difference=np.abs(sets[0][1] - p / times).max() / p.max() * times,
                    balance=abs(np.sum(p * contact.weight) / abs(times * f.reshape(-1, 3)[:, 2].sum()) - 1), s=round(time.perf_counter() - begun, 1))


if __name__ == "__main__":
    sys.path[:0] = [str(p) for p in sorted((Path(__file__).resolve().parents[1] / "packages").glob("*/src"))]
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("question", choices=["check", "q2", "q3", "q4", "q5"])
    globals()[parser.parse_args().question]()
