# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""P1 (linear tetrahedron) assembly: stiffness and mass.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

The 3D counterpart of assembly.py. On a linear tetrahedron the barycentric
gradients are constant, so both element matrices are closed forms:

    K^e_mn = V (grad lambda_m)^T Lam (grad lambda_n)
    M^e_mn = c V (1 + delta_mn) / 20          from  int_T lam_a lam_b dV = V(1+delta)/20

The 1/20 is the only thing that changes from the triangle's 1/12; everything else
is the same algebra one dimension up.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from .core import forms, kernels, p1csr
from .core.checks import refuse_live
from .core.tets import cofactor_determinant, edge_matrix
from .core.tets import tet_gradients  # noqa: F401 (re-exported here and by galerkin.kernels)
from .mesh3d import Mesh3D


class _Chunk:
    """Tetrahedra start:stop of a mesh, with the attributes the element kernels read."""

    def __init__(self, mesh, start, stop):
        self.nodes = mesh.nodes
        self.tets = mesh.tets[start:stop]
        self.num_tets = len(self.tets)

    def volumes(self):
        return np.abs(cofactor_determinant(edge_matrix(self))) / 6.0


def _per_tet(value, count, start, stop):
    """``value`` (scalar, (T,) or (T, 3, 3)) for tetrahedra start:stop."""
    array = np.asarray(value)
    if array.ndim and array.shape[0] == count:
        return array[start:stop]
    return value


def _assemble(mesh, kernel, coefficient):
    """The scalar P1 matrix of ``kernel(mesh, coefficient)`` element matrices.

    ``forms.matrix(t, t, kernel(mesh, coefficient), shape).to_scipy()`` up to ``p1csr.COO_UP_TO``
    tetrahedra; above it assembled into CSR by chunks, the same entries (pattern, index type, values to
    rounding) without the COO lists.
    """
    count = mesh.num_tets
    if count <= p1csr.COO_UP_TO:
        t = mesh.tets
        return forms.matrix(t, t, kernel(mesh, coefficient), (mesh.num_nodes,) * 2).to_scipy()
    if np.ndim(coefficient) and np.shape(coefficient)[0] not in (count, 1):
        kernel(mesh, coefficient)           # the kernel's own error for a coefficient of the wrong length
    pattern = p1csr.NodePattern(mesh.tets, mesh.num_nodes)
    data, indices, indptr = p1csr.scalar_csr(
        pattern, mesh.tets,
        lambda start, stop: kernel(_Chunk(mesh, start, stop), _per_tet(coefficient, count, start, stop)),
        16 * count)
    del pattern
    return sp.csr_array((data, indices, indptr), shape=(mesh.num_nodes,) * 2)


def assemble_stiffness_3d(mesh: Mesh3D, eps=1.0) -> sp.csr_array:
    """K_mn = int (eps grad phi_n) . grad phi_m dV.

    eps: scalar, per-tetrahedron (T,), or per-tetrahedron 3x3 tensors (T, 3, 3).
    """
    refuse_live(eps, "assemble_stiffness_3d eps")
    return _assemble(mesh, kernels.tet_stiffness, eps)


def assemble_mass_3d(mesh: Mesh3D, coeff=1.0) -> sp.csr_array:
    """M_mn = int c phi_m phi_n dV, exact: M^e = c V/20 * (1 + delta_mn)."""
    refuse_live(coeff, "assemble_mass_3d coeff")
    return _assemble(mesh, kernels.tet_mass, coeff)
