# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The axisymmetric magnetic stiffness of galerkin's linear elements, written a second time for the scikit-fem cross-checks.

A triangle's fields are those of the flux psi = r A through its sides. On a side psi is linear in r^2 (in z where r is constant); its
integrals are taken here with 12 Gauss points, where galerkin has closed forms, and int r and int 1/r come from scikit-fem's rule.
"""
import numpy as np
from scipy.constants import mu_0
from scipy.sparse import coo_array


def flux_stiffness(nodes, triangles, basis, relative_permeability=1.0):
    """(N, N) of ``int (B_z^2 + (d(psi)/dz)^2/r^2) 2 pi r / mu`` with the means of B_z and d(psi)/dz over each triangle.

    ``basis``: scikit-fem's on the same triangles, whose rule gives int r, and int 1/r where no corner lies on the axis."""
    radius = basis.global_coordinates().value[0]
    over_r, times_r = np.sum(basis.dx/radius, axis=1), np.sum(basis.dx*radius, axis=1)
    weight = 2*np.pi/(mu_0*np.broadcast_to(np.asarray(relative_permeability, dtype=float), (len(triangles),)))
    x, w = np.polynomial.legendre.leggauss(12)
    x, w = 0.5 * (x + 1), 0.5 * w
    local = np.zeros((len(triangles), 3, 3))
    for e, tri in enumerate(triangles):
        p = nodes[tri]
        area = 0.5 * np.linalg.det(np.c_[np.ones(3), p])                    # signed, as the sense of the walk around it
        flux, slope = np.zeros(3), np.zeros(3)                              # closed integrals of psi dz and of -psi dr, per nodal A
        for i, j in ((0, 1), (1, 2), (2, 0)):
            r = p[i, 0] + (p[j, 0] - p[i, 0]) * x
            along = (r ** 2 - p[i, 0] ** 2) / (p[j, 0] ** 2 - p[i, 0] ** 2) if p[i, 0] != p[j, 0] else x
            for node, shape in ((i, 1 - along), (j, along)):
                psi = p[node, 0] * np.sum(w * shape)
                flux[node] += psi * (p[j, 1] - p[i, 1])
                slope[node] -= psi * (p[j, 0] - p[i, 0])
        b_z, d_z = flux / (np.sign(area) * times_r[e]), slope / area
        on_axis = np.flatnonzero(p[:, 0] == 0)
        radial = over_r[e]
        if len(on_axis) == 1:                                               # 1/r is singular there: from that corner, 1/r cancels against the width
            a, b = np.delete(p[:, 0], on_axis[0])
            radial = 2 * abs(area) * np.sum(w / (a + (b - a) * x))
        elif len(on_axis) == 2:
            radial = 0.0                                                    # psi = 0 along the axis: no slope there
        local[e] = weight[e] * (np.outer(b_z, b_z) * times_r[e] + np.outer(d_z, d_z) * radial)
    rows, cols = np.repeat(triangles, 3, axis=1).ravel(), np.tile(triangles, (1, 3)).ravel()
    return coo_array((local.ravel(), (rows, cols)), shape=(len(nodes),) * 2).tocsr()
