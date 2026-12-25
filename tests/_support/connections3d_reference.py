# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent reference of the connection tests: scikit-fem elasticity, every tie a Lagrange multiplier row.

The engine under test eliminates its constraints. Here nothing is eliminated: rigid links, sections, bonds, supports
and the motion of every point are rows of one indefinite system, so a shared error of the elimination cannot hide.
"""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from galerkin.mesh3d import Mesh3D, box_mesh


def boxes(*parts):
    """One Mesh3D of separate boxes: (prefix, origin, size, divisions) each, face tags ``prefix_x0`` and so on."""
    nodes, tets, tags, regions, start = [], [], {}, [], 0
    for i, (prefix, origin, size, divisions) in enumerate(parts):
        box = box_mesh(*size, *divisions)
        nodes.append(box.nodes + np.asarray(origin, dtype=float))
        tets.append(box.tets + start)
        regions.append(np.full(len(box.tets), i))
        tags.update({f"{prefix}_{tag}": faces + start for tag, faces in box.tagged_faces.items()})
        start += len(box.nodes)
    return Mesh3D(np.vstack(nodes), np.vstack(tets), regions=np.concatenate(regions),
                  region_names=[part[0] for part in parts], tagged_faces=tags)


def scaled(mesh, length):
    return Mesh3D(mesh.nodes * length, mesh.tets, regions=mesh.regions, region_names=mesh.region_names,
                  tagged_faces=mesh.tagged_faces)


def face_nodes(mesh, tag):
    return np.unique(mesh.tagged_faces[tag])


def held(mesh, tag, axes=(0, 1, 2)):
    return {(int(node), axis): 0. for node in face_nodes(mesh, tag) for axis in axes}


def _spin(rotation, arm):
    return np.cross(rotation, arm)


class Reference:
    """Unknowns: scikit-fem's displacement dofs, six per point, one overlap per section."""

    def __init__(self, mesh, *, order, young, poisson, points, density=None):
        """points: {name: (kind "rigid" or "distributing", tags, position)}; young per region name."""
        from skfem import (Basis, BilinearForm, ElementTetP1, ElementTetP2, ElementVector, FacetBasis, LinearForm,
                           MeshTet, asm)
        from skfem.helpers import ddot, dot, sym_grad, trace
        linear = getattr(mesh, "linear_mesh", mesh)
        self.mesh, self.linear, self.order = mesh, linear, order
        grid = MeshTet(linear.nodes.T, linear.tets.T.astype(np.int64))
        self.length = np.max(np.ptp(linear.nodes, axis=0))
        element = ElementVector(ElementTetP1() if order == 1 else ElementTetP2())
        basis = Basis(grid, element, intorder=2 * order)
        # scikit-fem sorts nothing here: element k is tetrahedron k
        modulus = np.array([young[name] for name in linear.region_names])[linear.regions][:, None]
        mu, lam = modulus / 2 / (1 + poisson), modulus * poisson / (1 + poisson) / (1 - 2 * poisson)
        self.K = asm(BilinearForm(lambda u, v, w: 2 * mu * ddot(sym_grad(u), sym_grad(v))
                                  + lam * trace(sym_grad(u)) * trace(sym_grad(v))), basis).tocsr()
        if density is not None:
            self.M = asm(BilinearForm(lambda u, v, w: density * dot(u, v)), basis).tocsr()
        dofs = basis.nodal_dofs
        if order == 2:
            keys = {tuple(edge): i for i, edge in enumerate(np.sort(grid.edges, axis=0).T.tolist())}
            dofs = np.hstack((dofs, basis.edge_dofs[:, [keys[tuple(edge)] for edge in mesh.edges.tolist()]]))
        self.dofs = dofs.T                      # (node of the mesh under test, axis)
        facets = {tuple(face): i for i, face in enumerate(np.sort(grid.facets, axis=0).T.tolist())}
        self.names = list(points)
        self.count = basis.N
        self.total = basis.N + 6 * len(points)
        self.rows, self.right = [], []
        self.positions = {}
        for i, (name, (kind, tags, position)) in enumerate(points.items()):
            own = basis.N + 6 * i + np.arange(6)
            self.positions[name] = position = np.asarray(position, dtype=float)
            chosen = np.unique([facets[tuple(face)] for tag in tags
                                for face in np.sort(linear.tagged_faces[tag], axis=1).tolist()])
            if kind == "rigid":
                nodes = np.unique(np.concatenate([mesh.tagged_faces[tag].ravel() for tag in tags]))
                for node in nodes:
                    arm = mesh.nodes[node] - position
                    turned = np.array([_spin(e, arm) for e in np.eye(3)]).T
                    for axis in range(3):
                        row = {int(self.dofs[node, axis]): 1., int(own[axis]): -1.}
                        row.update({int(own[3 + r]): -turned[axis, r] for r in range(3)})
                        self.rows.append(row)
                        self.right.append(0.)
                continue
            face = FacetBasis(grid, element, facets=chosen, intorder=2 * order + 2)
            x = np.asarray(face.global_coordinates())
            area = np.sum(face.dx)
            centre = np.array([np.sum(x[a] * face.dx) for a in range(3)]) / area
            d = x - centre[:, None, None]
            second = np.einsum("ifq,jfq,fq->ij", d, d, face.dx)
            inertia = np.trace(second) * np.eye(3) - second

            def moment(axis):
                j, k = (axis + 1) % 3, (axis + 2) % 3
                return asm(LinearForm(lambda v, w: (w.x[j] - centre[j]) * v[k] - (w.x[k] - centre[k]) * v[j]), face)
            mean = np.array([asm(LinearForm(lambda v, w, a=a: v[a]), face) for a in range(3)]) / area
            turn = np.linalg.solve(inertia, np.array([moment(a) for a in range(3)]))
            shift = np.array([_spin(e, position - centre) for e in np.eye(3)]).T
            for axis, values in enumerate(np.vstack((mean + shift @ turn, turn))):
                used = np.flatnonzero(values)
                row = dict(zip(used.tolist(), values[used]))
                row[int(own[axis])] = -1.
                self.rows.append(row)
                self.right.append(0.)
        self.spring_matrix = sparse.csr_matrix((self.total,) * 2)
        self.spring_rows = {}
        self.sections = []

    def point(self, name):
        return self.count + 6 * self.names.index(name) + np.arange(6)

    def support(self, prescribed):
        for (node, axis), value in prescribed.items():
            self.rows.append({int(self.dofs[node, axis]): 1.})
            self.right.append(value)

    def hold(self, name, component, value):
        self.rows.append({int(self.point(name)[component]): 1.})
        self.right.append(value)

    def pairs(self, first, second):
        one, two = (np.unique(self.mesh.tagged_faces[tag]) for tag in (first, second))
        near = np.linalg.norm(self.mesh.nodes[one][:, None] - self.mesh.nodes[two][None], axis=2)
        return one, two[np.argmin(near, axis=1)]

    def bond(self, first, second):
        for a, b in zip(*self.pairs(first, second)):
            for axis in range(3):
                self.rows.append({int(self.dofs[a, axis]): 1., int(self.dofs[b, axis]): -1.})
                self.right.append(0.)

    def section(self, first, second, normal, adjustment=None):
        gap = self.total + len(self.sections)
        self.sections.append(gap)
        for a, b in zip(*self.pairs(first, second)):
            for axis in range(3):
                self.rows.append({int(self.dofs[a, axis]): 1., int(self.dofs[b, axis]): -1., gap: -normal[axis]})
                self.right.append(0.)
        if adjustment is not None:
            self.rows.append({gap: 1.})
            self.right.append(adjustment)

    def spring(self, name, first, second, position, stiffness, axes):
        row = np.zeros((6, self.total))
        for end, sign in ((first, 1.), (second, -1.)):
            if end is None:
                continue
            own = self.point(end)
            row[:, own] += sign * np.eye(6)
            row[:3, own[3:]] += sign * np.array([_spin(e, position - self.positions[end]) for e in np.eye(3)]).T
        row = sparse.csr_matrix(np.kron(np.eye(2), axes) @ row)
        self.spring_rows[name] = (row, stiffness, axes)
        self.spring_matrix = self.spring_matrix + row.T @ sparse.diags(stiffness) @ row

    def solve(self, load):
        """load: {unknown: value}. Rows, unknowns and multipliers are scaled to one size; refined with residuals."""
        n = self.total + len(self.sections)
        operator = sparse.lil_matrix((n, n))
        operator = sparse.block_diag((self.K, sparse.csr_matrix((n - self.count,) * 2))).tocsr()
        springs = self.spring_matrix.tocoo()
        operator = operator + sparse.csr_matrix((springs.data, (springs.row, springs.col)), shape=(n, n))
        size = np.ones(n)
        for name in self.names:
            size[self.point(name)[3:]] = 1 / self.length
        i, j, v = zip(*((r, c, x) for r, row in enumerate(self.rows) for c, x in row.items()))
        rows = sparse.csr_matrix((v, (i, j)), shape=(len(self.rows), n)) @ sparse.diags(size)
        weight = 1 / np.sqrt(np.asarray(rows.multiply(rows).sum(axis=1)).ravel())
        rows = sparse.diags(weight) @ rows
        stiff = abs(self.K).max()
        operator = sparse.diags(size) @ operator @ sparse.diags(size) / stiff
        matrix = sparse.bmat([[operator, rows.T], [rows, None]], format="csc")
        force = np.zeros(n)
        for unknown, value in load.items():
            force[unknown] += value
        right = np.concatenate((size * force / stiff, weight * np.array(self.right)))
        factor = splu(matrix)
        x = factor.solve(right)
        for _ in range(3):
            x = x + factor.solve(right - matrix @ x)
        return size * x[:n]

    def nodal(self, x):
        return x[self.dofs]
