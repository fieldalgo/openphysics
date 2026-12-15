# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Pieces shared by the 3D acoustic solvers (``acoustics3d``, ``vibroacoustics3d``): the element space of a
Mesh3D or QuadraticMesh3D, exact P1 and P2 face and volume mass references, the face terms of the pressure,
velocity and impedance conditions, and the complex-value check."""
from math import factorial

import numpy as np
import scipy.sparse as sp

from ._public import refuse_text
from ._thermal3d_p2 import FACE_LOAD as P2_FACE_LOAD_REF
from ._thermal3d_p2 import FACE_MASS as P2_FACE_MASS_REF
from ._thermal3d_p2 import LOCAL_EDGES
from .core.checks import refuse_live
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D


P1_FACE_MASS = np.array([[2.0, 1.0, 1.0], [1.0, 2.0, 1.0], [1.0, 1.0, 2.0]]) / 12.0
P1_FACE_LOAD = np.full(3, 1.0 / 3.0)


def p2_unit_mass():
    """(10, 10) int phi_i phi_j dV per unit volume, exact: int lam^a dV = 6 V a! / (|a| + 3)!."""
    def poly(i):
        if i < 4:                                     # lam_i (2 lam_i - 1)
            e2, e1 = [0] * 4, [0] * 4
            e2[i], e1[i] = 2, 1
            return {tuple(e2): 2.0, tuple(e1): -1.0}
        a, b = LOCAL_EDGES[i - 4]
        e = [0] * 4
        e[a] += 1
        e[b] += 1
        return {tuple(e): 4.0}

    def integral(exponents):
        num = np.prod([factorial(k) for k in exponents])
        return 6.0 * num / factorial(sum(exponents) + 3)

    basis = [poly(i) for i in range(10)]
    out = np.zeros((10, 10))
    for i in range(10):
        for j in range(10):
            out[i, j] = sum(ci * cj * integral(tuple(x + y for x, y in zip(ei, ej)))
                            for ei, ci in basis[i].items() for ej, cj in basis[j].items())
    return out


P2_UNIT_MASS = p2_unit_mass()


def complex_value(value, name):
    refuse_text(name, value)
    refuse_live(value, name)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, complex, np.number)):
        raise TypeError(f"{name} must be a real or complex number")
    z = complex(value)
    if not (np.isfinite(z.real) and np.isfinite(z.imag)):
        raise ValueError(f"{name} must be finite")
    return z


def space(mesh):
    if isinstance(mesh, QuadraticMesh3D):
        return mesh.linear_mesh, mesh, 2
    if isinstance(mesh, Mesh3D):
        mesh.check()
        return mesh, None, 1
    raise TypeError("3D acoustics takes a galerkin.Mesh3D or QuadraticMesh3D")


def face_areas(nodes, faces):
    p = nodes[faces[:, :3]]
    return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)


def boundary_matrices(linear, quad, n, groups):
    """Face mass (N, N) weighted per tag and face load (N,) weighted per tag, from {tag: (faces, weight)}."""
    mass_ref, load_ref = (P1_FACE_MASS, P1_FACE_LOAD) if quad is None else (P2_FACE_MASS_REF, P2_FACE_LOAD_REF)
    rows, cols, vals, load = [], [], [], np.zeros(n, dtype=complex)
    for faces, weight in groups:
        area = face_areas(linear.nodes, faces)
        k = faces.shape[1]
        local = (weight * area)[:, None, None] * mass_ref
        rows.append(np.repeat(faces, k, axis=1).ravel())
        cols.append(np.tile(faces, (1, k)).ravel())
        vals.append(local.ravel())
        np.add.at(load, faces, (weight * area)[:, None] * load_ref)
    if rows:
        mat = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsr()
    else:
        mat = sp.csr_matrix((n, n), dtype=complex)
    return mat, load
