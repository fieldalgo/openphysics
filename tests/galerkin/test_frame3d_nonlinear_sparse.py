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
import scipy.linalg as la
import scipy.sparse as sp

import frame3d_nonlinear_cases as cases
from galerkin import _frame3d_nonlinear as nl
from galerkin.core.solve import DiagonalPivotFactor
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
    tangent, 8 n² bytes (the dense assembly peaked at 449 MB here, five dense matrices). The critical points are
    off: this is the assembly's memory, and the count's is measured on the large grids of the study."""
    nodes, members, held, loads, n = cases.space_grid(3, 4)
    assert n > nl.DENSE_LIMIT
    tracemalloc.start()
    try:
        r = solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=[0.05], critical_points=False, **loads)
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


# ------------------------------------------------------------------------------------------- the count above the limit

def _known(negative, positive, seed=0):
    """A sparse symmetric matrix of known eigenvalues: consecutive pairs of them turned by a random rotation (2×2
    blocks), under a random symmetric permutation, as CSC."""
    rng = np.random.default_rng(seed)
    w = rng.permutation(np.r_[negative, positive])
    n = len(w)
    blocks = []
    for i in range(0, n - 1, 2):
        c, s = np.cos(a := rng.uniform(0, np.pi)), np.sin(a)
        q = np.array([[c, -s], [s, c]])
        blocks.append(q @ np.diag(w[i:i + 2]) @ q.T)
    if n % 2:
        blocks.append(np.array([[w[-1]]]))
    p = rng.permutation(n)
    return sp.csc_matrix(sp.csr_matrix(la.block_diag(*blocks))[p][:, p])


def test_method_b_counts_negative_eigenvalues_farther_from_0_than_positive_ones():
    """Three negative eigenvalues near -10 behind 300 positive ones from 0.1 to 1000 (geometric): the 12 nearest 0 are
    all positive, so the old count gave 0. Method B takes more until it reaches λ_min and gives 3."""
    k = _known([-10.0, -11.0, -12.0], np.geomspace(0.1, 1000.0, 300))
    count = nl.lanczos_count(k)
    assert count == 3 and count.method == "lanczos" and not count.critical
    assert nl.inertia(k, dense_limit=10) == 3 and nl.inertia(k, dense_limit=10).method == "ldl-diag"
    assert nl.inertia(k) == 3 and nl.inertia(k).method == "dense"


def test_method_b_counts_0_when_the_smallest_eigenvalue_is_positive():
    k = _known([], np.linspace(1.0, 5.0, 300))
    assert nl.lanczos_count(k) == 0 and nl.inertia(k, dense_limit=10) == 0


def test_a_tangent_singular_to_rounding_is_critical_not_a_count():
    """Amendment 1: |μ| ≈ 1e-12 of the largest, of either sign: "critical", no count (-1)."""
    for tiny in (1e-12, -1e-12):
        k = _known([-0.3, -0.2], np.r_[tiny, np.linspace(0.5, 1.0, 300)])
        for count in (nl.lanczos_count(k), nl.inertia(k, dense_limit=10)):       # methods B and A
            assert count == -1 and count.critical
    k = _known([-0.3, -0.2], np.r_[1e-6, np.linspace(0.5, 1.0, 300)])   # far above 1e-10: a count
    assert nl.lanczos_count(k) == 2 and nl.inertia(k, dense_limit=10) == 2


def test_past_method_bs_limit_the_count_is_an_error_not_a_guess():
    """299 negative eigenvalues of 301 and λ_min the farthest from 0: the sets reach n − 2 without it, above the
    size where all are taken at once."""
    k = _known(-np.linspace(1.0, 50.0, 299), [0.5, 0.6])
    assert k.shape[0] > nl.LANCZOS_ALL
    with pytest.raises(nl.CountError, match="do not reach the smallest one"):
        nl.lanczos_count(k)


def _arch(**arc):
    from test_frame3d_nonlinear_control import shallow_arch
    nodes, members, held, force, crown = shallow_arch(chords=8)
    return solve_frame_3d_nonlinear(nodes, members, held=held, force=force, control="arc_length",
                                    arc_length={"max_steps": 40, **arc})


def test_the_result_says_which_method_counted_each_state(monkeypatch):
    dense = _arch()
    assert set(dense.inertia_method) == {"dense"} and not dense.near_singular.any()
    monkeypatch.setattr(nl, "DENSE_LIMIT", 0)
    sparse = _arch()
    assert set(sparse.inertia_method) == {"ldl-diag"} and not sparse.near_singular.any()
    assert np.array_equal(sparse.negative_eigenvalue_count, dense.negative_eigenvalue_count)
    assert dense.negative_eigenvalue_count.max() >= 1


def test_a_count_that_cannot_be_verified_stops_the_path_naming_the_state(monkeypatch):
    from galerkin.frame3d import FrameNonlinearError
    monkeypatch.setattr(nl, "DENSE_LIMIT", 0)
    calls = []

    def fail_third(ksym, sign=None, _f=nl.lanczos_count):
        calls.append(1)
        if len(calls) == 3:
            raise nl.CountError("the smallest eigenvalue did not converge (injected)")
        return _f(ksym, sign)

    monkeypatch.setattr(nl, "lanczos_count", fail_third)
    monkeypatch.setattr(nl, "diagonal_pivot_factor", lambda k: DiagonalPivotFactor(None, None, False, "refused"))
    with pytest.raises(FrameNonlinearError, match=r"could not be verified: the smallest eigenvalue did not converge "
                                                  r"\(injected\); no count is guessed") as info:
        _arch()
    assert "at the converged state at load factor" in str(info.value)
    path = info.value.path                                  # the states before it, each with its count
    assert len(path.load_factor) >= 1 and (path.negative_eigenvalue_count >= 0).all()


def _saddle(n=150, m=50, seed=2):
    """[[A, B], [Bᵀ, 0]] with A positive definite (n × n) and B of full rank m: n positive, m negative eigenvalues,
    an exactly zero diagonal block (diagonal pivoting cannot factor it)."""
    rng = np.random.default_rng(seed)
    a = sp.diags(rng.uniform(1.0, 2.0, n)) + sp.random(n, n, density=0.02, random_state=1) * 0.01
    a = 0.5 * (a + a.T)
    b = sp.random(n, m, density=0.05, random_state=3) + sp.eye(n, m)
    return sp.csc_matrix(sp.bmat([[a, b], [b.T, None]]))


def test_method_a_counts_an_indefinite_tangent_with_its_diagonal_pivots():
    k = _known(-np.geomspace(0.01, 1.0, 40), np.geomspace(0.01, 1.0, 260))
    count = nl.inertia(k, dense_limit=10)
    assert count == 40 and count.method == "ldl-diag"


def test_a_saddle_that_method_a_refuses_is_counted_by_method_b():
    k = _saddle()
    from galerkin.core.solve import diagonal_pivot_factor
    assert not diagonal_pivot_factor(k).accepted
    count = nl.inertia(k, dense_limit=10)
    assert count == 50 == nl.inertia(k.toarray()) and count.method == "lanczos"


def test_an_exactly_singular_factor_falls_back_to_method_b(monkeypatch):
    """A pivot-free factor that SuperLU reports exactly singular (as on some platforms for near-singular matrices)
    is refused, and method B counts."""
    from galerkin.core import solve

    def singular(*args, **kwargs):
        raise RuntimeError("Factor is exactly singular")

    monkeypatch.setattr(solve, "splu", singular)
    k = _known([-1.0, -2.0], np.linspace(1.0, 2.0, 100))
    fac = solve.diagonal_pivot_factor(k)
    assert not fac.accepted and "exactly singular" in fac.reason
    count = nl.inertia(k, dense_limit=10)
    assert count == 2 and count.method == "lanczos"


# ------------------------------------------------------------------------------------------- method B's completion

def _equal_blocks(block, copies, seed):
    """``copies`` equal copies of ``block`` on the diagonal under a random symmetric permutation (seeded), as CSC:
    every eigenvalue of the block repeated ``copies`` times."""
    k = sp.block_diag([sp.csr_matrix(block)] * copies, format="csr")
    p = np.random.default_rng(seed).permutation(k.shape[0])
    return sp.csc_matrix(k[p][:, p])


def _random_block(size, negative, seed):
    """(G + Gᵀ)/2, G standard normal (seeded), shifted to have ``negative`` negative eigenvalues."""
    g = np.random.default_rng(seed).standard_normal((size, size))
    a = 0.5 * (g + g.T)
    w = np.linalg.eigvalsh(a)
    return a - 0.5 * (w[negative - 1] + w[negative]) * np.eye(size)


def _provoking_block(size, negative, small, seed):
    """``negative`` eigenvalues in [-2, -1], ``small`` positive ones in [0.01, 0.9] (all nearer 0 than any negative
    one), the rest in [3, 10], turned by a random orthogonal matrix (seeded)."""
    rng = np.random.default_rng(seed)
    w = np.r_[-rng.uniform(1, 2, negative), rng.uniform(0.01, 0.9, small), rng.uniform(3, 10, size - negative - small)]
    q = np.linalg.qr(rng.standard_normal((size, size)))[0]
    a = (q * w) @ q.T
    return 0.5 * (a + a.T)


def _first_count(monkeypatch):
    """Method B without its direct question (the count before it was added): ``_missed`` answers "none missing"."""
    monkeypatch.setattr(nl, "_missed", lambda ksym, v, lam_min, question: (np.inf, None))


def _nearest_form(ksym, v, lam_min, question):
    """The deliberate fault: a deflated search for the LANCZOS_FIRST eigenvalues nearest 0 of
    (I − V Vᵀ) K⁻¹ (I − V Vᵀ), whose negative values within [λ_min (1 + 1e-8), 0) are the only ones that may join V."""
    import scipy.sparse.linalg as spla
    n = ksym.shape[0]
    lu = spla.splu(sp.csc_matrix(ksym))
    out = lambda x: x - v @ (v.T @ x)
    op = spla.LinearOperator((n, n), matvec=lambda x: out(lu.solve(out(x))), dtype=float)
    theta, y = spla.eigsh(op, k=nl.LANCZOS_FIRST, which="LM",
                          v0=np.random.default_rng((2, question)).standard_normal(n))
    vals = 1.0 / theta
    found = np.flatnonzero((vals < 0) & (vals >= lam_min * (1.0 + 1e-8)))
    return (float(vals[found[0]]), y[:, found[0]]) if found.size else (np.inf, None)


#: 5 equal blocks of 40 with 3 negative eigenvalues each (15 in all): the first count misses two copies (13)
EQUAL = dict(block=dict(size=40, negative=3, seed=13), copies=5, seed=113)
#: 4 equal blocks of 30, 2 negative eigenvalues each behind 28 small positive ones (8 in all): the first count gives 6
PROVOKING = dict(block=dict(size=30, negative=2, small=28, seed=386654399), copies=4, seed=386654400)


def test_method_b_finds_the_copies_of_a_repeated_eigenvalue_that_it_missed(monkeypatch):
    """Equal blocks: the first count misses an even number of copies (so the determinant's sign cannot see it); the
    direct question finds them, one per question, and the count is exact."""
    k = _equal_blocks(_random_block(**EQUAL["block"]), EQUAL["copies"], EQUAL["seed"])
    count = nl.lanczos_count(k)
    assert count == 15 == int(np.sum(np.linalg.eigvalsh(k.toarray()) < 0)) and count.method == "lanczos"
    assert count.questions == 3 and not count.critical
    assert nl.lanczos_count(k, sign=-1) == 15                         # det K < 0 for 15: the check passes
    _first_count(monkeypatch)
    assert nl.lanczos_count(k) == 13 and nl.lanczos_count(k, sign=-1) == 13       # an even miss: the sign agrees


def test_the_direct_question_is_not_crowded_out_by_small_positive_eigenvalues(monkeypatch):
    """Eight negative eigenvalues (four copies of two) behind 112 small positive ones: the first count gives 6. The
    direct question gives 8. The deliberate fault, a deflated search for the 12 eigenvalues nearest 0 whose negative
    ones alone may join, sees only small positive ones and leaves 6."""
    k = _equal_blocks(_provoking_block(**PROVOKING["block"]), PROVOKING["copies"], PROVOKING["seed"])
    assert int(np.sum(np.linalg.eigvalsh(k.toarray()) < 0)) == 8
    count = nl.lanczos_count(k)
    assert count == 8 and count.questions == 3
    assert count.smallest == pytest.approx(np.linalg.eigvalsh(k.toarray())[0], rel=1e-8)
    monkeypatch.setattr(nl, "_missed", _nearest_form)
    assert nl.lanczos_count(k) == 6
    _first_count(monkeypatch)
    assert nl.lanczos_count(k) == 6


def test_a_count_that_disagrees_with_the_sign_of_det_k_is_an_error(monkeypatch):
    """With the direct question switched off (monkeypatch), an odd miss: 5 blocks of one negative eigenvalue among
    38 small positive ones, counted 2. The sign of det K (−1 for 5) catches it; without a sign it is not checked."""
    k = _equal_blocks(_provoking_block(size=46, negative=1, small=38, seed=5818709), 5, 5818710)
    assert nl.lanczos_count(k, sign=-1) == 5
    _first_count(monkeypatch)
    assert nl.lanczos_count(k) == 2
    with pytest.raises(nl.CountError, match=r"the count, 2, disagrees with the sign of det K, -1"):
        nl.lanczos_count(k, sign=-1)


def test_the_direct_question_gives_up_after_its_rounds(monkeypatch):
    """A question that keeps finding a negative eigenvalue (monkeypatch: always a new direction at −1) ends after
    DEFLATION_ROUNDS questions as a CountError, not a count."""
    k = _known([-1.0, -2.0], np.linspace(3.0, 4.0, 100))
    assert nl.lanczos_count(k) == 2
    rng = np.random.default_rng(0)
    monkeypatch.setattr(nl, "_missed", lambda ksym, v, lam_min, question: (-1.0, rng.standard_normal(ksym.shape[0])))
    with pytest.raises(nl.CountError, match=f"after {nl.DEFLATION_ROUNDS} rounds"):
        nl.lanczos_count(k)


def test_a_wrong_determinant_sign_stops_the_path_naming_the_state(monkeypatch):
    """Contrived by monkeypatch: method B on every state (DENSE_LIMIT 0, method A refused) and the LU's sign of
    det K flipped. The dead-load arch is symmetric, so the sign is checked and the first state's count disagrees."""
    from galerkin.frame3d import FrameNonlinearError
    monkeypatch.setattr(nl, "DENSE_LIMIT", 0)
    monkeypatch.setattr(nl, "diagonal_pivot_factor", lambda k: DiagonalPivotFactor(None, None, False, "refused"))
    original = nl.Factor.__init__

    def flipped(self, kff):
        original(self, kff)
        self.sign = -self.sign

    monkeypatch.setattr(nl.Factor, "__init__", flipped)
    with pytest.raises(FrameNonlinearError, match=r"could not be verified: the count, \d+, disagrees with the sign "
                                                  r"of det K"):
        _arch()
