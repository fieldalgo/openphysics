# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The mass matrix the base-excitation tests write for themselves, apart from galerkin's."""
import numpy as np


def consistent_mass(mesh, density):
    """Dense (N, N) consistent mass of one displacement component: rho V (1 + delta_ij) / 20 per tetrahedron."""
    x, tets = np.asarray(mesh.nodes), np.asarray(mesh.tets)
    volume = np.abs(np.linalg.det(x[tets[:, 1:]] - x[tets[:, :1]])) / 6
    m = np.zeros((len(x), len(x)))
    for i in range(4):
        for j in range(4):
            np.add.at(m, (tets[:, i], tets[:, j]), density * volume * (2 if i == j else 1) / 20)
    return m
