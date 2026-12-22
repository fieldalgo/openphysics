# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Complex coefficients on the chunked P1 CSR route (``galerkin.core.p1csr``), written with the fix (2026-12-22).

Before the fix, ``scalar_csr`` and ``vector_csr`` cast every chunk's element values to float: above
``p1csr.COO_UP_TO`` tetrahedra a complex coefficient lost its imaginary part with only a ComplexWarning, and
``solve_acoustic_pressure_3d(..., narrow_regions=...)`` on P1 meshes of that size dropped the wall losses. The
route is forced here with ``COO_UP_TO = 0`` (and small chunks), so no test needs 131,072 tetrahedra. Checks:

- the scalar stiffness and mass with a complex scalar, per-tetrahedron and tensor coefficient equal the COO route
  to rounding, complex, with no ComplexWarning; so does a vector matrix with complex element blocks;
- a coefficient that is real on the first chunks and complex on later ones is promoted exactly;
- the P1 narrow duct gives the same pressure on both routes, to 1e-9 (the solve of matrices equal to rounding);
- real element values give the same data as the loop before the fix (written again below), bit for bit, with one
  and with four worker threads;
- element values that are not numbers are refused.
"""
import warnings

import numpy as np
import pytest
import scipy.sparse as sp

from galerkin import _elasticity3d
from galerkin.acoustics3d import NarrowDuct, solve_acoustic_pressure_3d
from galerkin.assembly3d import assemble_mass_3d, assemble_stiffness_3d
from galerkin.core import p1csr
from galerkin.core import threads as _parallel
from galerkin.mesh3d import Mesh3D, box_mesh

RNG = np.random.default_rng(20261222)


@pytest.fixture
def chunked(monkeypatch):
    monkeypatch.setattr(p1csr, "COO_UP_TO", 0)            # the chunked route at every size
    monkeypatch.setattr(p1csr, "CHUNK", 97)                # several chunks
    monkeypatch.setenv(_parallel.VARIABLE, "1")


def _coo(build, monkeypatch):
    with monkeypatch.context() as m:
        m.setattr(p1csr, "COO_UP_TO", 1 << 40)
        return sp.csr_matrix(build())


def _close(ours, theirs):
    ours, theirs = sp.csr_matrix(ours), sp.csr_matrix(theirs)
    assert np.iscomplexobj(ours.data)
    gap = abs(ours - theirs).max()
    assert gap <= 1e-14 * abs(theirs).max(), gap


def _no_complex_warning(build):
    with warnings.catch_warnings():
        warnings.simplefilter("error", np.exceptions.ComplexWarning)
        return build()


MESH = box_mesh(1.0, 0.7, 0.5, 6, 5, 4)
COUNT = MESH.num_tets
SCALAR = 2.0 + 0.7j
PER_TET = RNG.uniform(0.5, 2.0, COUNT) + 1j * RNG.uniform(-1.0, 1.0, COUNT)
_A = RNG.standard_normal((COUNT, 3, 3)) + 1j * RNG.standard_normal((COUNT, 3, 3))
TENSOR = np.einsum("tij,tkj->tik", _A, _A.conj()) + 3 * np.eye(3)            # complex, per tetrahedron


@pytest.mark.parametrize("coefficient", [SCALAR, PER_TET, TENSOR], ids=["scalar", "per tet", "tensor"])
def test_complex_stiffness_matches_the_coo_route(coefficient, chunked, monkeypatch):
    ours = _no_complex_warning(lambda: assemble_stiffness_3d(MESH, coefficient))
    _close(ours, _coo(lambda: assemble_stiffness_3d(MESH, coefficient), monkeypatch))


@pytest.mark.parametrize("coefficient", [SCALAR, PER_TET], ids=["scalar", "per tet"])
def test_complex_mass_matches_the_coo_route(coefficient, chunked, monkeypatch):
    ours = _no_complex_warning(lambda: assemble_mass_3d(MESH, coefficient))
    _close(ours, _coo(lambda: assemble_mass_3d(MESH, coefficient), monkeypatch))


def test_a_coefficient_complex_on_later_chunks_only_is_promoted_exactly(chunked, monkeypatch):
    coefficient = np.ones(COUNT, dtype=complex)
    coefficient[COUNT // 2:] += 0.5j                     # chunks of 97: the first ones are real
    ours = _no_complex_warning(lambda: assemble_mass_3d(MESH, coefficient))
    _close(ours, _coo(lambda: assemble_mass_3d(MESH, coefficient), monkeypatch))
    real_part = sp.csr_matrix(assemble_mass_3d(MESH, coefficient.real))
    assert abs(sp.csr_matrix(ours).real - real_part).max() <= 1e-14 * abs(real_part).max()


def test_vector_csr_keeps_complex_element_blocks(chunked):
    pattern = p1csr.NodePattern(MESH.tets, MESH.num_nodes)
    blocks = RNG.standard_normal((COUNT, 4, 3, 4, 3)) + 1j * RNG.standard_normal((COUNT, 4, 3, 4, 3))
    data, indices, indptr = _no_complex_warning(
        lambda: p1csr.vector_csr(pattern, MESH.tets, lambda a, b: blocks[a:b], 144 * COUNT, chunk=97))
    ours = sp.csr_matrix((data, indices, indptr), shape=(3 * MESH.num_nodes,) * 2)
    dof = (3 * MESH.tets[:, :, None] + np.arange(3)).reshape(COUNT, 12)
    rows, cols = np.repeat(dof, 12, axis=1).ravel(), np.tile(dof, (1, 12)).ravel()
    reference = sp.coo_matrix((blocks.reshape(-1), (rows, cols)), shape=ours.shape).tocsr()
    _close(ours, reference)


def test_the_p1_narrow_duct_is_the_same_on_both_routes(monkeypatch):
    air = dict(dynamic_viscosity=1.81e-5, thermal_conductivity=0.0257, specific_heat_capacity=1005.0,
               ambient_temperature=293.15)
    tube = NarrowDuct(cross_section="circle", radius=0.2e-3, **air)
    box = box_mesh(10e-3, 0.4e-3, 0.4e-3, 50, 2, 2)
    mesh = Mesh3D(box.nodes, box.tets, regions=np.zeros(box.num_tets, dtype=int), region_names=["narrow"],
                  tagged_faces=box.tagged_faces)

    def solve():
        return solve_acoustic_pressure_3d(mesh, frequency=1e3, mass_density=1.2, speed_of_sound=343.0,
                                          outward_normal_velocity={"x0": 1e-3},
                                          narrow_regions={"narrow": tube}).acoustic_pressure
    coo = solve()
    monkeypatch.setattr(p1csr, "COO_UP_TO", 0)
    monkeypatch.setattr(p1csr, "CHUNK", 97)
    chunked_p = _no_complex_warning(solve)
    gap = np.max(np.abs(chunked_p - coo)) / np.max(np.abs(coo))
    print(f"narrow duct, both routes: {gap:.1e}")
    # 11.9 % before the fix. The two routes add the element entries in different orders, so the matrices agree to
    # rounding (1e-14, above) and the solve amplifies that to 7.4e-12 here (measured with the fix); 1e-9 bounds it.
    assert gap <= 1e-9


# -- real element values: the data of the loop before the fix, bit for bit ---------------------------------------

def _scalar_before(pattern, tets, element, chunk):
    data = np.zeros(pattern.nnz)
    for start in range(0, len(tets), chunk):
        stop = min(start + chunk, len(tets))
        t = np.asarray(tets[start:stop], dtype=np.int64)
        rows, cols = np.repeat(t, 4, axis=1).ravel(), np.tile(t, (1, 4)).ravel()
        np.add.at(data, pattern.position(rows, cols), np.asarray(element(start, stop), dtype=float).reshape(-1))
    return data


@pytest.mark.parametrize("threads", ["1", "4"])
def test_real_scalar_data_is_unchanged_bit_for_bit(threads, monkeypatch):
    monkeypatch.setenv(_parallel.VARIABLE, threads)
    pattern = p1csr.NodePattern(MESH.tets, MESH.num_nodes)
    blocks = RNG.standard_normal((COUNT, 4, 4))
    data, _, _ = p1csr.scalar_csr(pattern, MESH.tets, lambda a, b: blocks[a:b], 16 * COUNT, chunk=97)
    assert data.dtype == np.float64
    assert np.array_equal(data, _scalar_before(pattern, MESH.tets, lambda a, b: blocks[a:b], 97))


@pytest.mark.parametrize("threads", ["1", "4"])
def test_real_elastic_stiffness_is_the_same_for_every_thread_count(threads, monkeypatch):
    monkeypatch.setattr(p1csr, "COO_UP_TO", 0)
    monkeypatch.setattr(p1csr, "CHUNK", 97)
    gradients, volumes = _elasticity3d.element_geometry(MESH)
    shear, lame = np.full(COUNT, 0.8), np.full(COUNT, 1.2)
    monkeypatch.setenv(_parallel.VARIABLE, "1")
    reference = sp.csr_matrix(_elasticity3d.stiffness_matrix(MESH, gradients, volumes, shear, lame))
    monkeypatch.setenv(_parallel.VARIABLE, threads)
    ours = sp.csr_matrix(_elasticity3d.stiffness_matrix(MESH, gradients, volumes, shear, lame))
    assert ours.dtype == np.float64
    assert np.array_equal(ours.data, reference.data) and np.array_equal(ours.indices, reference.indices)


def test_element_values_that_are_not_numbers_are_refused(chunked):
    pattern = p1csr.NodePattern(MESH.tets, MESH.num_nodes)
    with pytest.raises(TypeError, match="real or complex"):
        p1csr.scalar_csr(pattern, MESH.tets, lambda a, b: np.full((b - a, 4, 4), "x", dtype=object), 16 * COUNT)
