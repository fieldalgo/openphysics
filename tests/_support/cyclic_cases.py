# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Wheels, sectors and closed forms of the acceptance tests of cyclic symmetry and submodelling (unshipped test support).

The whole wheel is meshed first and a sector is cut out of it by element number, so that nothing here depends on the product's own
``wheel()``. The frequencies of an annulus and a disc in plane strain come from Helmholtz potentials, u = grad(phi) + curl(psi z).
"""
from itertools import permutations

import numpy as np
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from scipy.special import jv, jvp, yv, yvp

from galerkin.mesh3d import Mesh3D


def tetrahedra(node, cells):
    """Six tetrahedra per hexahedral cell (i, j, k), split alike everywhere; those collapsed on an axis are dropped."""
    tets = []
    for cell in cells:
        for order in permutations(range(3)):
            corner = list(cell)
            tet = [node(*corner)]
            for axis in order:
                corner[axis] += 1
                tet.append(node(*corner))
            if len(set(tet)) == 4:
                tets.append(tet)
    return tets


class Wheel:
    """``whole`` and ``sector`` (0 of N) meshes; radial levels ``radii``, ``angular`` cells per sector, axial levels ``heights``.

    ``cells(i, j)`` keeps radial cell i of angular cell j of a sector; ``move(r, theta, z, angular level)`` displaces a node. Face tags: "low" and
    "high" on the sector, "rim0", "rim1", ... (outermost cylinder, by sector) and "rest"; the sector's own rim is "rim".
    """

    def __init__(self, count, radii, angular, heights, cells=None, move=None):
        self.count, self.angle = count, 2 * np.pi / count
        around, index, points = angular * count, {}, []
        self.top = len(radii) - 1

        def node(i, j, k):
            key = (0, 0, k) if radii[i] == 0 else (i, j % around, k)
            if key not in index:
                r, theta, z = radii[i], self.angle * key[1] / angular, heights[k]
                if move is not None:
                    r, theta, z = move(r, theta, z)
                index[key] = len(points)
                points.append((r * np.cos(theta), r * np.sin(theta), z))
            return index[key]

        tets, owner = [], []
        for s in range(count):
            grid = [(i, s * angular + j, k) for i in range(len(radii) - 1) for j in range(angular) for k in range(len(heights) - 1)
                    if cells is None or cells(i, j)]
            new = tetrahedra(node, grid)
            tets += new
            owner += [s] * len(new)
        self.owner = np.array(owner)
        level = {n: key for key, n in index.items()}
        self.level = np.array([level[n] for n in range(len(points))])
        self.angular = angular
        points, tets = np.array(points), np.array(tets)
        self.whole = self._tagged(Mesh3D(points, tets), self.level, None)
        used, inverse = np.unique(tets[self.owner == 0], return_inverse=True)
        self.nodes = used
        self.sector = self._tagged(Mesh3D(points[used], inverse.reshape(-1, 4)), self.level[used], angular)

    def _tagged(self, mesh, level, end):
        faces = mesh.outward_boundary_faces()
        rim = np.all(level[faces][:, :, 0] == self.top, axis=1)
        if end is None:
            middle = mesh.nodes[faces].mean(axis=1)
            # The angular cell of a face: the smallest level among its nodes, across the seam as well.
            j = level[faces][:, :, 1]
            around = self.count * self.angular
            start = np.where(np.ptp(j, axis=1) > 1, around - 1, j.min(axis=1))
            assert len(middle) == len(start)
            tags = {f"rim{s}": faces[rim & (start // self.angular == s)] for s in range(self.count)}
            tags["rest"] = faces[~rim]
            return Mesh3D(mesh.nodes, mesh.tets, tagged_faces=tags)
        axis = level[:, 0] * 0 == 1
        if np.any(np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1]) < 1e-12):
            axis = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1]) < 1e-12
        low = np.all(axis[faces] | (level[faces][:, :, 1] == 0), axis=1)
        high = np.all(axis[faces] | (level[faces][:, :, 1] == end % (self.count * self.angular)), axis=1)
        return Mesh3D(mesh.nodes, mesh.tets, tagged_faces={
            "low": faces[low], "high": faces[high], "rim": faces[rim & ~low & ~high], "rest": faces[~(rim | low | high)]})

    @property
    def geometry(self):
        return dict(cut_faces=("low", "high"), sector_count=self.count, rotation_axis=(0, 0, 1), position=(0, 0, 0))

    def turn(self, j):
        c, s = np.cos(j * self.angle), np.sin(j * self.angle)
        return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def places(points, mesh):
    """Index of each point among the nodes of ``mesh``; they must coincide."""
    distance, index = cKDTree(mesh.nodes).query(points)
    assert distance.max() < 1e-12 and len(np.unique(index)) == len(index) == mesh.num_nodes
    return index


def blade_wheel():
    """The registered case A14: seven sectors, a leaning blade on the second of four angular cells."""
    def move(r, theta, z):
        s = max(r - 0.6, 0.0) / 0.4
        return r, theta + 0.25 * s * (0.4 + z / 0.2), z + 0.04 * s

    return Wheel(7, [0.3, 0.45, 0.6, 0.7, 0.8, 0.9, 1.0], 4, [0.0, 0.1, 0.2], cells=lambda i, j: i < 2 or j == 1, move=move)


def plane_strain_frequencies(order, inner, highest, *, outer=1.0, youngs_modulus=1.0, poisson_ratio=0.3, density=1.0):
    """Angular frequencies up to ``highest`` of the in-plane modes of circumferential order ``order``; ``inner`` 0 is a disc."""
    lame = youngs_modulus * poisson_ratio / ((1 + poisson_ratio) * (1 - 2 * poisson_ratio))
    shear = youngs_modulus / (2 * (1 + poisson_ratio))
    waves = np.sqrt((lame + 2 * shear) / density), np.sqrt(shear / density)
    kinds = [(jv, jvp)] if inner == 0 else [(jv, jvp), (yv, yvp)]
    n = order

    def determinant(omega):
        a, b = omega / waves[0], omega / waves[1]
        rows = []
        for r in ([outer] if inner == 0 else [inner, outer]):
            radial, tangential = [], []
            for f, d in kinds:
                p, p1, p2 = f(n, a * r), a * d(n, a * r), a * a * d(n, a * r, 2)
                radial.append(-lame * a * a * p + 2 * shear * p2)
                tangential.append(shear * 2 * n * (p / r ** 2 - p1 / r))
            for f, d in kinds:
                q, q1, q2 = f(n, b * r), b * d(n, b * r), b * b * d(n, b * r, 2)
                radial.append(2 * shear * n * (q1 / r - q / r ** 2))
                tangential.append(shear * (q1 / r - q2 - n * n * q / r ** 2))
            rows += [radial, tangential]
        m = np.array(rows)
        m = m / np.linalg.norm(m, axis=0)
        return np.linalg.det(m / np.linalg.norm(m, axis=1)[:, None])

    # Registered with 4001 values; the same roots come out of 700, checked for every order used.
    grid = np.linspace(highest / 700, highest, 701)
    values = np.array([determinant(w) for w in grid])
    return [brentq(determinant, grid[i], grid[i + 1], xtol=1e-13) for i in np.flatnonzero(values[:-1] * values[1:] < 0)]
