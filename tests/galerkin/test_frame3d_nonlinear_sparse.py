# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_3d_nonlinear: sparse tangents above the dense limit.

- The element tangents go into one assembly pattern: a dense K_ff up to DENSE_LIMIT free unknowns, CSC above it,
  the duplicates summed in element order either way (so the two are equal bit for bit).
- No dense matrix of the free unknowns is made above the limit: a space grid of 3,264 free unknowns solves a load
  step in less memory than half of one dense tangent.
"""
import tracemalloc

import numpy as np
import pytest
import scipy.sparse as sp

import frame3d_nonlinear_cases as cases
from galerkin import _frame3d_nonlinear as nl
from galerkin.frame3d import _corotational_matrices, _held, _Model, _node_vectors, solve_frame_3d_nonlinear


def _system(nodes, members, held, force=None, moment=None):
    model = _Model(nodes, members)
    system = nl.System(model, _held(held, model.n), _corotational_matrices)
    system.q = nl.load_vector(system, _node_vectors(force, model.n, "force"), _node_vectors(moment, model.n, "moment"))
    return system


def _deformed(system, seed=0):
    """A state with every node moved and turned a little (seeded)."""
    from galerkin import _rotations as rot
    rng = np.random.default_rng(seed)
    x = system.x0 + 1e-2 * rng.standard_normal(system.x0.shape)
    quat = rot.quaternion_from_rotation_vector(0.05 * rng.standard_normal((system.n, 3)))
    return nl.State(x, quat)


def _mixed_model():
    """Beams and truss bars together (the space frame of the element gates, with two bars)."""
    nodes, members, held, loads, _ = cases.space_grid(1, 1, parts=2)
    from galerkin.frame3d import Member, general_section
    bar = general_section(cross_section_area=1e-3, second_moment_of_area=(1e-6, 1e-6), torsion_constant=1e-6,
                          shear_correction_factor=(1.0, 1.0))
    members = list(members) + [Member(0, 5, section=bar, youngs_modulus=2.1e11, kind="truss"),
                               Member(1, 4, section=bar, youngs_modulus=2.1e11, kind="truss")]
    return nodes, members, held, loads


def test_the_sparse_free_tangent_equals_the_dense_one_bit_for_bit(monkeypatch):
    nodes, members, held, loads = _mixed_model()
    dense_system = _system(nodes, members, held, **loads)
    monkeypatch.setattr(nl, "DENSE_LIMIT", 0)
    sparse_system = _system(nodes, members, held, **loads)
    assert dense_system.dense and not sparse_system.dense
    state = _deformed(dense_system)
    f_d, k_d, _ = dense_system.free_tangent(state)
    f_s, k_s, _ = sparse_system.free_tangent(state)
    assert isinstance(k_d, np.ndarray) and sp.isspmatrix_csc(k_s)
    assert k_s.has_canonical_format and k_s.shape == k_d.shape
    assert np.array_equal(f_s, f_d)
    assert np.array_equal(k_s.toarray(), k_d)
    # and the full tangent of ``evaluate`` restricted to the free unknowns, both ways
    free = dense_system.free
    _, full_d, _ = dense_system.evaluate(state)
    _, full_s, _ = sparse_system.evaluate(state)
    assert np.array_equal(full_d[np.ix_(free, free)], k_d)
    np.testing.assert_allclose(full_s.toarray(), full_d, rtol=0, atol=1e-15 * np.abs(full_d).max())


def test_the_sparse_tangent_keeps_its_pattern_along_the_path(monkeypatch):
    monkeypatch.setattr(nl, "DENSE_LIMIT", 0)
    nodes, members, held, loads = _mixed_model()
    system = _system(nodes, members, held, **loads)
    _, k0, _ = system.free_tangent(_deformed(system, 0))
    _, k1, _ = system.free_tangent(_deformed(system, 1))
    assert np.array_equal(k0.indptr, k1.indptr) and np.array_equal(k0.indices, k1.indices)


def test_no_dense_tangent_is_made_above_the_dense_limit():
    """A load step of a space grid with 3,264 free unknowns (above DENSE_LIMIT) peaks below half of one dense
    tangent, 8 n² bytes (the dense assembly peaked at 449 MB here, five dense matrices)."""
    nodes, members, held, loads, n = cases.space_grid(3, 4)
    assert n > nl.DENSE_LIMIT
    tracemalloc.start()
    try:
        r = solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=[0.05], **loads)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert r.iteration_count[-1] >= 1
    assert peak < 0.5 * 8 * n * n


@pytest.mark.parametrize("case", ["lee", "space grid"])
def test_a_path_with_sparse_tangents_is_the_dense_path(monkeypatch, case):
    """Every state's load factor, displacement and rotation within 1e-9 (1e-9 L_c where a value is near 0), the
    counts and signs identical, with the sparse tangent forced (DENSE_LIMIT = 0)."""
    if case == "lee":
        nodes, members, held, loads = cases.lee_frame(10)[:4]
        opts = dict(control="arc_length", arc_length=dict(initial=5.0, maximum=20.0, max_steps=36))
    else:
        nodes, members, held, loads, _ = cases.space_grid(1, 1, parts=4)
        opts = dict(load_factors=[0.5, 1.0, 1.5])
    dense = solve_frame_3d_nonlinear(nodes, members, held=held, **opts, **loads)
    monkeypatch.setattr(nl, "DENSE_LIMIT", 0)
    sparse = solve_frame_3d_nonlinear(nodes, members, held=held, **opts, **loads)
    lc = float(np.mean([np.linalg.norm(nodes[m.end] - nodes[m.start]) for m in members]))
    np.testing.assert_allclose(sparse.load_factor, dense.load_factor, rtol=1e-9, atol=1e-9)
    np.testing.assert_allclose(sparse.displacement, dense.displacement, rtol=1e-9, atol=1e-9 * lc)
    np.testing.assert_allclose(sparse.rotation, dense.rotation, rtol=1e-9, atol=1e-9)
    assert np.array_equal(sparse.negative_eigenvalue_count, dense.negative_eigenvalue_count)
    assert np.array_equal(sparse.determinant_sign, dense.determinant_sign)
    assert [(p.kind, p.after_step) for p in sparse.critical_points] == \
        [(p.kind, p.after_step) for p in dense.critical_points]
    np.testing.assert_allclose([p.load_factor for p in sparse.critical_points],
                               [p.load_factor for p in dense.critical_points], rtol=1e-9)
