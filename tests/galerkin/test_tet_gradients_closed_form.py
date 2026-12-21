# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form P1 tetrahedron gradients and volumes (part B of the threaded 3D assembly registration).

B1: galerkin.core.tets.tet_gradients (cofactor_inverse) against NumPy's LAPACK inverse and determinant, at most
1e-11 relative, on a jittered box and on a Gmsh sphere. With threads, the gradients are the same bit for bit; a
degenerate tetrahedron is refused with LinAlgError as before.
"""
import numpy as np
import pytest

from galerkin.core import threads as _parallel
from galerkin.core import tets as core_tets
from galerkin.mesh3d import box_mesh
from magnetostatics3d_cases import run_geo


def _jittered_box(n):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    inside = np.all((mesh.nodes > 0) & (mesh.nodes < 1), axis=1)
    rng = np.random.default_rng(11)
    mesh.nodes[inside] += rng.uniform(-0.3, 0.3, (int(inside.sum()), 3)) / n
    return mesh


def _sphere():
    return run_geo('SetFactory("OpenCASCADE");\nSphere(1) = {0, 0, 0, 1};\n', 0.15)


def _lapack(mesh):
    E = core_tets.edge_matrix(mesh)
    inverse = np.linalg.inv(E)
    grads = np.empty((mesh.num_tets, 4, 3))
    grads[:, 1:, :] = np.transpose(inverse, (0, 2, 1))
    grads[:, 0, :] = -grads[:, 1:, :].sum(axis=1)
    return grads, np.abs(np.linalg.det(E)) / 6.0


@pytest.mark.parametrize("make", [lambda: _jittered_box(40), _sphere], ids=["jittered box 40^3", "gmsh sphere"])
def test_b1_closed_form_against_lapack(make):
    mesh = make()
    grads, vol = core_tets.tet_gradients(mesh)
    reference, reference_vol = _lapack(mesh)
    scale = np.max(np.abs(reference), axis=(1, 2))[:, None, None]
    assert np.max(np.abs(grads - reference) / scale) <= 1e-11
    assert np.max(np.abs(vol - reference_vol) / reference_vol) <= 1e-11


@pytest.mark.parametrize("threads", ["2", "4"])
def test_closed_form_is_the_same_for_every_thread_count(threads, monkeypatch):
    mesh = _jittered_box(48)                          # 663,552 tetrahedra: 11 chunks of tet_gradients
    monkeypatch.setenv(_parallel.VARIABLE, "1")
    grads, vol = core_tets.tet_gradients(mesh)
    monkeypatch.setenv(_parallel.VARIABLE, threads)
    grads_t, vol_t = core_tets.tet_gradients(mesh)
    assert np.array_equal(grads, grads_t) and np.array_equal(vol, vol_t)


def test_a_degenerate_tetrahedron_is_refused_as_before():
    E = np.array([[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]]])
    with pytest.raises(np.linalg.LinAlgError):
        np.linalg.inv(E)
    with pytest.raises(np.linalg.LinAlgError):
        core_tets.cofactor_inverse(E)
    assert core_tets.cofactor_determinant(E)[0] == 0.0
