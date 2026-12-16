# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent scikit-fem reference for ``acoustics.pressure3d`` and ``acoustics.modes3d`` (check A7).

Pre-registered (2026-12-16, before any measurement; the other checks are in ``test_acoustics3d_documents.py``):
scikit-fem ``ElementTetP1`` assembles its own stiffness int (1/rho) grad p . grad q, mass int p q / (rho c^2),
impedance face mass and velocity load on the nodes and tetrahedra of our 50 mm meshes, air c = 343 m/s,
rho = 1.2 kg/m^3. Gates: the duct example's pressure (velocity 1 mm/s at z0, Z = rho c at z1, 200 and 343 Hz)
within 1e-9 of max |p|; dense eigenpairs (``scipy.linalg.eigh``) of the rigid 0.5 x 0.4 x 0.3 m box: the six
nonzero frequencies of the seven within 1e-9 relative, both first modes <= 1e-4 f_1, and each mode's
mass-weighted cosine with ours >= 1 - 1e-8.
"""
import numpy as np
from scipy.sparse import csr_matrix
from test_acoustics3d_documents import DUCT_LENGTH, RHO, C, _cosines, _run, box, duct


def _duct_result():
    return _run(duct())


def _box_result():
    return _run(box())


def _skfem(mesh):
    import skfem
    from skfem.helpers import dot, grad
    m = skfem.MeshTet(np.asarray(mesh.nodes, dtype=float).T, np.asarray(mesh.tets, dtype=np.int64).T)
    basis = skfem.Basis(m, skfem.ElementTetP1())

    @skfem.BilinearForm
    def stiffness(u, v, w):
        return dot(grad(u), grad(v)) / RHO

    @skfem.BilinearForm
    def mass(u, v, w):
        return u * v / (RHO * C * C)

    @skfem.BilinearForm
    def surface(u, v, w):
        return u * v

    @skfem.LinearForm
    def ones(v, w):
        return v
    return skfem, m, basis, stiffness, mass, surface, ones


def test_a7_scikit_fem_driven_duct():
    duct_example = _duct_result()
    skfem, m, basis, stiffness, mass, surface, ones = _skfem(duct_example.mesh)
    z = m.p[2]
    end = m.facets_satisfying(lambda x: np.isclose(x[2], DUCT_LENGTH))
    start = m.facets_satisfying(lambda x: np.isclose(x[2], 0.0))
    fb_end, fb_start = skfem.FacetBasis(m, basis.elem, facets=end), skfem.FacetBasis(m, basis.elem, facets=start)
    k_mat, m_mat = stiffness.assemble(basis), mass.assemble(basis)
    b_end, load = surface.assemble(fb_end), ones.assemble(fb_start)
    worst = 0.0
    for j, f in enumerate((200.0, 343.0)):
        omega = 2 * np.pi * f
        system = (k_mat - omega ** 2 * m_mat - 1j * omega / (RHO * C) * b_end).tocsc()
        p = skfem.solve(system, 1j * omega * 1e-3 * load)
        ours = duct_example.acoustic_pressure[j]
        worst = max(worst, float(np.max(np.abs(p - ours)) / np.max(np.abs(ours))))
    assert z.size == duct_example.mesh.num_nodes
    assert worst <= 1e-9


def test_a7_scikit_fem_box_modes():
    box_example = _box_result()
    from scipy.linalg import eigh
    _skfem_module, _m, basis, stiffness, mass, _surface, _ones = _skfem(box_example.mesh)
    k_mat, m_mat = stiffness.assemble(basis).toarray(), mass.assemble(basis).toarray()
    values, vectors = eigh(k_mat, m_mat, subset_by_index=[0, 6])
    f_ref = np.sqrt(np.maximum(values, 0.0)) / (2 * np.pi)
    f_run = np.asarray(box_example.frequency)
    assert np.all(np.abs(f_run[1:] - f_ref[1:]) <= 1e-9 * f_ref[1:])
    assert f_run[0] <= 1e-4 * f_run[1] and f_ref[0] <= 1e-4 * f_ref[1]
    cos = _cosines(csr_matrix(m_mat), vectors, np.asarray(box_example.acoustic_pressure).T)
    assert np.all(cos >= 1 - 1e-8)
