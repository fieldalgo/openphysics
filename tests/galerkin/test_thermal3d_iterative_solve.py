# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady 3D heat above 10,000 free unknowns: conjugate gradients accepted by a correction, else the direct solve.

At or below ``N = 10,000`` free unknowns ``solve_steady_heat_3d`` keeps the direct solve of earlier
releases (``spsolve``), bit for bit. Above it, without thermal contact, the free block is solved by
conjugate gradients with the diagonal as preconditioner, from zero, to a recurrence residual of
1e-13 of the load; then the residual is recomputed, a correction is solved from it and added, and the
result is accepted when that correction is at most 1e-10 of the largest increment from the reference
temperature (up to three corrections, ``ceil(100 n^(1/3))`` iterations in all). When the iteration is
not accepted, or a later check of the solve fails on its result, the direct solve follows and its
result or refusal is final. The shape-derivative path keeps the direct solve at every size.

The reference of the accuracy checks is the exact solution of the assembled system: a factorization
refined with the residual accumulated in extended precision (``exact_solution``).

- T1 the boundary: 10,000 free unknowns take the direct solve and equal it bit for bit; 10,001 take
  the iteration.
- T2 just above the boundary, against the exact discrete solution: G1 max|T - T_exact| <= 1e-10 of
  the largest increment; G2 the max-norm residual <= 1e-12;
  G3 relative_conservation_residual <= 1e-11; G4 each heat rate by boundary within 1e-10 of the sum
  of the absolute nodal rates; G5 no direct call, at most two corrections.
- T3 the cap reached: the direct call is made and the result is that call's, byte for byte. The cap
  is forced because no document was found that both reaches it and is solved by the direct call
  within these gates' sizes; bodies much longer than wide reach it (a 4000 x 1 x 1 element rod:
  2,520 of 2,520 iterations).
- T4 the correction limit by behaviour: corrections of 1e-9 of the increment, ten times the limit,
  are not accepted (the direct call is made); corrections of 1e-11 are accepted.
- T5 a result of the iteration that fails a later check of the solve is replaced by the direct
  solve's result.
- T6 what the iteration is: from zero (the first iterate of a 2 x 2 system by hand), with the
  diagonal as preconditioner (a two-material box that needs it to stay under the cap), stopping only
  on convergence (T3), counting every solve of a call against one cap.
- T7 scales: conductivities of 1e-200 and 1e+200 W/(m K), whose stiffness entries are ordinary numbers
  but whose products in the recurrence underflow or overflow, are solved by the iteration to G1 against
  the exact solution of the same system, and the recurrence without the power-of-two scaling fails on
  both; a product that underflows is not read as convergence.
- T12 the entry condition: with the smallest diagonal entry of the free block one binary order below
  2^-960 the iteration is not entered and the result is the direct solve's, byte for byte; at the
  first binary order at or above 2^-960 it is entered.
- T8 a zero right-hand side, a non-finite right-hand side, a diagonal that is not positive.
- T11 the rest of the acceptance: the solves of a call share one cap (a cap one iteration short of
  what the first solve and its correction need together ends in the direct call); a residual that is
  exactly zero is accepted without a correction; a returned vector whose max-norm residual is above
  1e-12 is not accepted, and a solution that is zero after a correction is not either. The last two
  are shown with a stand-in for the inner solve: no input was found that reaches them.
- T9 the shape-derivative path above the threshold: the iteration is not called, and the base
  numbers equal the direct solve's in the same process.
- T10 the cap is ceil(100 n^(1/3)) exactly.
"""
import warnings

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import galerkin._spd_solve as spd
import galerkin.thermal3d as thermal3d
from galerkin.assembly3d import assemble_stiffness_3d
from galerkin.mesh3d import box_mesh
from galerkin.thermal3d import solve_steady_heat_3d

N = 10_000


def exact_solution(A, b):
    """The solution of ``A x = b`` to working precision: SuperLU refined with an extended-precision residual."""
    A = sp.csr_array(A)
    exponent_a, exponent_b = spd.exponent(float(abs(A).max())), spd.exponent(float(np.max(np.abs(b))))
    A = A.copy()
    A.data, b = np.ldexp(A.data, -exponent_a), np.ldexp(b, -exponent_b)
    factor = spla.splu(A.tocsc())
    x = factor.solve(b)
    data = A.data.astype(np.longdouble)
    rows = np.repeat(np.arange(A.shape[0]), np.diff(A.indptr))
    for _ in range(6):
        product = np.zeros(len(b), dtype=np.longdouble)
        np.add.at(product, rows, data * x.astype(np.longdouble)[A.indices])
        x = x + factor.solve((b.astype(np.longdouble) - product).astype(float))
    return np.ldexp(x, exponent_b - exponent_a)


def problem(free, conductivity=130.0, source=1e9):
    """A 22 x 22 x 21 box (11,638 nodes) with a source in its upper half, the bottom face at 300 K and
    further exterior nodes at 310 K so that exactly ``free`` nodes stay free."""
    mesh = box_mesh(2e-3, 2e-3, 1e-3, 22, 22, 21)
    exterior = mesh.boundary_nodes()
    z = mesh.nodes[exterior, 2]
    bottom, others = exterior[z <= 1e-12], exterior[z > 1e-12]
    count = mesh.num_nodes - free - len(bottom)
    assert 0 <= count <= len(others)
    prescribed = {int(n): 300.0 for n in bottom}
    prescribed.update({int(n): 310.0 for n in others[len(others) - count:]})
    centroid_z = mesh.nodes[mesh.tets].mean(axis=1)[:, 2]
    keywords = {"thermal_conductivity": conductivity, "prescribed_temperature": prescribed,
                "heat_source_density": np.where(centroid_z > 0.5e-3, source, 0.0)}
    return mesh, keywords, {"bottom": bottom, "others": others[len(others) - count:]}


def exact_temperature(mesh, keywords):
    """The exact discrete temperature of ``problem``'s system, assembled independently of the solve."""
    k = np.full(mesh.num_tets, float(keywords["thermal_conductivity"]))
    K = assemble_stiffness_3d(mesh, k).tocsr()
    prescribed = keywords["prescribed_temperature"]
    fixed = np.array(sorted(prescribed))
    free = np.setdiff1d(np.arange(mesh.num_nodes), fixed)
    increment = np.zeros(mesh.num_nodes)
    increment[fixed] = [prescribed[n] - 300.0 for n in fixed]
    load = thermal3d._source_load_3d(mesh, np.asarray(keywords["heat_source_density"], dtype=float))
    rows = K[free]
    increment[free] = exact_solution(rows[:, free], load[free] - rows[:, fixed] @ increment[fixed])
    return increment + 300.0


class Spy:
    """Count the iteration's and the direct solve's calls and keep the iteration's own counts."""

    def __init__(self, monkeypatch):
        self.direct = self.iterated = 0
        self.counts = {}
        direct, iterate = thermal3d._solve_dirichlet, spd.iterate_dirichlet

        def direct_call(*args):
            self.direct += 1
            self.direct_result = direct(*args)
            return self.direct_result

        def iteration(K, f, dirichlet, *, correction_limit, counts=None):
            self.iterated += 1
            return iterate(K, f, dirichlet, correction_limit=correction_limit, counts=self.counts)
        monkeypatch.setattr(thermal3d, "_solve_dirichlet", direct_call)
        monkeypatch.setattr(spd, "iterate_dirichlet", iteration)


def direct_solve(mesh, keywords):
    """The solve of earlier releases on the same input: the threshold raised so that ``spsolve`` runs."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(spd, "ITERATIVE_ABOVE", mesh.num_nodes)
        return solve_steady_heat_3d(mesh, **keywords)


def test_t1_ten_thousand_free_unknowns_keep_the_direct_solve_bit_for_bit(monkeypatch):
    mesh, keywords, _ = problem(N)
    assert mesh.num_nodes - len(keywords["prescribed_temperature"]) == N == spd.ITERATIVE_ABOVE
    reference = direct_solve(mesh, keywords)
    spy = Spy(monkeypatch)
    result = solve_steady_heat_3d(mesh, **keywords)
    assert (spy.direct, spy.iterated) == (1, 0)
    assert result.temperature.tobytes() == reference.temperature.tobytes()
    assert result.reaction_heat_rate.tobytes() == reference.reaction_heat_rate.tobytes()


def test_t1_t2_one_more_unknown_takes_the_iteration_within_the_gates(monkeypatch):
    mesh, keywords, groups = problem(N + 1)
    exact = exact_temperature(mesh, keywords)
    reference = direct_solve(mesh, keywords)
    spy = Spy(monkeypatch)
    result = solve_steady_heat_3d(mesh, **keywords)
    assert (spy.direct, spy.iterated) == (0, 1)                                               # G5
    assert 1 <= spy.counts["corrections"] <= 2 and spy.counts["iterations"] <= spy.counts["cap"] == 2155
    increment = float(np.max(np.abs(exact - 300.0)))
    assert increment > 1.0
    error, direct_error = (float(np.max(np.abs(t - exact))) / increment for t in (result.temperature, reference.temperature))
    print("ITERATIVE-GATES", {"error": error, "direct_error": direct_error, **spy.counts})
    assert error <= 1e-10                                                                     # G1
    free = np.setdiff1d(np.arange(mesh.num_nodes), result.prescribed_node_ids)
    throughput = float(np.abs(result.generated_heat_rate).sum() + np.abs(result.reaction_heat_rate).sum())
    assert np.max(np.abs(result.residual_heat_rate[free])) <= 1e-12 * throughput                # G2
    assert result.relative_conservation_residual <= 1e-11                                     # G3
    for nodes in groups.values():                                                             # G4
        assert abs(float(result.reaction_heat_rate[nodes].sum())
                   - float(reference.reaction_heat_rate[nodes].sum())) <= 1e-10 * throughput


def test_t3_a_reached_cap_ends_in_the_direct_call_and_its_result(monkeypatch):
    mesh, keywords, _ = problem(N + 1)
    monkeypatch.setattr(spd, "iteration_cap", lambda n: 5)
    spy = Spy(monkeypatch)
    result = solve_steady_heat_3d(mesh, **keywords)
    assert (spy.iterated, spy.direct) == (1, 1)
    assert spy.counts["iterations"] == 5 and spy.counts["corrections"] == 0
    assert result.temperature.tobytes() == direct_solve(mesh, keywords).temperature.tobytes()


@pytest.mark.parametrize("offset,accepted", [(5e-10, False), (5e-12, True)])
def test_t4_the_correction_limit_by_behaviour(monkeypatch, offset, accepted):
    """Every solve of the iteration is displaced by ``offset`` of the largest increment with alternating
    sign, so each correction is twice that size: corrections of 1e-9, ten times the limit, are not
    accepted in three rounds; corrections of 1e-11, a tenth of it, are."""
    mesh, keywords, _ = problem(N + 1)
    solve = spd.pcg
    state = {}

    def displaced(A, diagonal, b, maxiter):
        x, converged, used = solve(A, diagonal, b, maxiter)
        state.setdefault("size", float(np.max(np.abs(x))))
        if "pattern" not in state:                                         # smooth: the block's response to a uniform load
            bubble = solve(A, diagonal, np.ones(len(b)), maxiter)[0]
            state["pattern"] = bubble / np.max(np.abs(bubble))
        state["sign"] = -state.get("sign", -1.0)                           # +, -, +, ...: each correction is 2 offset
        return x + state["sign"] * offset * state["size"] * state["pattern"], converged, used
    monkeypatch.setattr(spd, "pcg", displaced)
    spy = Spy(monkeypatch)
    result = solve_steady_heat_3d(mesh, **keywords)
    if accepted:
        assert (spy.iterated, spy.direct) == (1, 0) and spy.counts["last_correction"] <= 1e-10
    else:
        assert (spy.iterated, spy.direct) == (1, 1) and spy.counts["corrections"] == spd.CORRECTION_ROUNDS == 3
        assert spy.counts["last_correction"] > 1e-10
        assert result.temperature.tobytes() == direct_solve(mesh, keywords).temperature.tobytes()


def test_t5_an_iteration_result_that_fails_a_later_check_is_replaced_by_the_direct_solve(monkeypatch):
    mesh, keywords, _ = problem(N + 1)
    iterate = spd.iterate_dirichlet

    def unbalanced(K, f, dirichlet, *, correction_limit, counts=None):
        V = iterate(K, f, dirichlet, correction_limit=correction_limit, counts=counts)
        free = np.setdiff1d(np.arange(len(V)), list(dirichlet))
        V[free] *= 1.0 + 1e-6                       # passes nothing below: the balance and residual gates refuse it
        return V
    monkeypatch.setattr(spd, "iterate_dirichlet", unbalanced)
    calls = []
    direct = thermal3d._solve_dirichlet
    monkeypatch.setattr(thermal3d, "_solve_dirichlet", lambda *a: calls.append(1) or direct(*a))
    result = solve_steady_heat_3d(mesh, **keywords)
    assert calls == [1]
    monkeypatch.undo()
    assert result.temperature.tobytes() == direct_solve(mesh, keywords).temperature.tobytes()


def test_t6_the_iteration_starts_from_zero_and_divides_by_the_diagonal():
    A = sp.csr_array(np.array([[4.0, 1.0], [1.0, 3.0]]))
    b = np.array([1.0, 2.0])
    x, converged, used = spd.pcg(A, A.diagonal(), b, 1)
    z = b / np.array([4.0, 3.0])                                 # from zero: r0 = b, z0 = D^-1 b, p0 = z0
    step = (b @ z) / (z @ (A @ z))
    assert used == 1 and not converged
    np.testing.assert_allclose(x, step * z, rtol=1e-15, atol=0)
    x, converged, used = spd.pcg(A, A.diagonal(), b, 10)
    assert converged and used == 2
    np.testing.assert_allclose(x, np.linalg.solve(A.toarray(), b), rtol=1e-14, atol=0)


def test_t6_the_diagonal_preconditioner_keeps_a_two_material_box_under_the_cap(monkeypatch):
    """Conductivities 1 and 1e4 W/(m K) in the two halves: 3 solves in about 500 iterations with the
    diagonal; without it the first solve alone passes the cap of 2,432."""
    mesh = box_mesh(1.0, 1.0, 1.0, 24, 24, 24)
    mesh.regions = (mesh.nodes[mesh.tets].mean(axis=1)[:, 0] > 0.5).astype(int)
    mesh.region_names = ["a", "b"]
    exterior = mesh.boundary_nodes()
    x = mesh.nodes[exterior, 0]
    prescribed = {int(n): 300.0 for n in exterior[x < 1e-12]}
    prescribed.update({int(n): 340.0 for n in exterior[x > 1 - 1e-12]})
    keywords = {"thermal_conductivity": {"a": 1.0, "b": 1e4}, "prescribed_temperature": prescribed}
    counts = {}
    iterate = spd.iterate_dirichlet
    monkeypatch.setattr(spd, "iterate_dirichlet", lambda K, f, d, *, correction_limit, **_: iterate(
        K, f, d, correction_limit=correction_limit, counts=counts))
    monkeypatch.setattr(thermal3d, "_BALANCE_TOLERANCE", np.inf)       # this box sits at the balance gate; not the subject
    solve_steady_heat_3d(mesh, **keywords)
    assert counts["unknowns"] == 14_375 and counts["cap"] == 2_432
    assert counts["last_correction"] is not None and counts["last_correction"] <= 1e-10
    assert counts["iterations"] <= 800
    solve = spd.pcg
    monkeypatch.setattr(spd, "pcg", lambda A, diagonal, b, maxiter: solve(A, np.ones(len(b)), b, maxiter))
    plain = {}
    assert iterate(*_system(mesh, keywords), correction_limit=1e-10, counts=plain) is None
    assert plain["iterations"] == 2_432 and plain["corrections"] == 0


def _system(mesh, keywords):
    """``(K, f, {node: increment})`` of a Dirichlet-only box problem, as the solve assembles it."""
    k = thermal3d.region_property(mesh, keywords["thermal_conductivity"], "thermal_conductivity", positive=True)
    K = assemble_stiffness_3d(mesh, k).tocsr()
    first = min(keywords["prescribed_temperature"])
    reference = keywords["prescribed_temperature"][first]
    return K, np.zeros(mesh.num_nodes), {n: v - reference for n, v in keywords["prescribed_temperature"].items()}


@pytest.mark.parametrize("conductivity", [1e-200, 1e200])
def test_t7_extreme_conductivities_are_solved_by_the_iteration_to_the_exact_solution(monkeypatch, conductivity):
    """The source is scaled with the conductivity, so the temperatures are ordinary, and so are the
    stiffness entries (about 1e-203 and 1e+197). The recurrence's products are not: without the
    power-of-two scaling ``r . r`` underflows to zero or overflows, and the unscaled solve fails."""
    mesh, keywords, _ = problem(N + 1, conductivity=conductivity, source=1e9 * conductivity / 130.0)
    exact = exact_temperature(mesh, keywords)
    seen = {}
    inner = spd._iterate

    def recorded(A, b, correction_limit, counts):
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore")                              # the overflow is what is being shown
            seen["unscaled"] = spd.pcg(A, A.diagonal(), b, spd.iteration_cap(A.shape[0]))[1]
        return inner(A, b, correction_limit, counts)
    monkeypatch.setattr(spd, "_iterate", recorded)
    spy = Spy(monkeypatch)
    result = solve_steady_heat_3d(mesh, **keywords)
    increment = float(np.max(np.abs(exact - 300.0)))
    error = float(np.max(np.abs(result.temperature - exact))) / increment
    print("ITERATIVE-SCALES", {"conductivity": conductivity, "error": error, "direct_calls": spy.direct, **spy.counts})
    assert seen["unscaled"] is False
    assert spy.direct == 0 and spy.counts["iterations"] > 100 and spy.counts["last_correction"] <= 1e-10
    assert error <= 1e-10


@pytest.mark.parametrize("side", ["below", "above"])
def test_t12_the_iteration_is_entered_only_above_the_diagonal_floor(monkeypatch, side):
    floor = 2.0 ** -960
    mesh, unit, _ = problem(N + 1, conductivity=1.0, source=0.0)
    K, _, fixed = _system(mesh, unit)
    free = np.setdiff1d(np.arange(mesh.num_nodes), list(fixed))
    smallest = float(K.diagonal()[free].min())                       # at conductivity 1
    order = int(np.ceil(np.log2(floor / smallest)))     # the first power of two at or above the floor
    conductivity = 2.0 ** (order if side == "above" else order - 1)
    mesh, keywords, _ = problem(N + 1, conductivity=conductivity, source=1e9 * conductivity / 130.0)
    diagonal = _system(mesh, keywords)[0].diagonal()[free].min()
    assert (diagonal >= floor) == (side == "above") and 0.5 * floor <= diagonal < 2.0 * floor
    solves = []
    inner = spd.pcg
    monkeypatch.setattr(spd, "pcg", lambda *args: solves.append(1) or inner(*args))
    spy = Spy(monkeypatch)
    result = solve_steady_heat_3d(mesh, **keywords)
    if side == "above":
        assert (spy.iterated, spy.direct) == (1, 0) and len(solves) == 2
    else:
        assert (spy.iterated, spy.direct) == (1, 1) and not solves
        still = dict(keywords, prescribed_temperature=dict.fromkeys(keywords["prescribed_temperature"], 300.0),
                     heat_source_density=None)                        # a zero right-hand side takes the direct call too
        solve_steady_heat_3d(mesh, **still)
        assert spy.direct == 2 and not solves
        assert result.temperature.tobytes() == direct_solve(mesh, keywords).temperature.tobytes()


def test_t12_the_floor_itself_is_enterable_and_nothing_below_or_not_finite_is():
    floor = 2.0 ** -960
    assert spd.enterable(np.array([1.0, floor]))
    assert not spd.enterable(np.array([1.0, np.nextafter(floor, 0.0)]))
    for bad in (0.0, -1.0, np.inf, np.nan):
        assert not spd.enterable(np.array([1.0, bad]))


def test_t7_a_product_that_underflows_is_not_convergence():
    n = 50
    A = sp.diags_array([-np.ones(n - 1), 2.0 * np.ones(n), -np.ones(n - 1)], offsets=[-1, 0, 1], format="csr") * 1e-200
    b = np.linspace(1.0, 2.0, n) * 1e-200
    x, converged, used = spd.pcg(A, A.diagonal(), b, 500)       # unscaled: r . r underflows to zero
    assert not (converged and used == 0)
    counts = {}
    solved = spd._iterate(A, b, 1e-10, counts)                   # scaled by powers of two: an ordinary solve
    assert solved is not None and counts["iterations"] >= n // 2
    np.testing.assert_allclose(solved, exact_solution(A, b), rtol=1e-9, atol=0)


def test_t8_zero_and_non_finite_right_hand_sides_and_a_bad_diagonal(monkeypatch):
    mesh, keywords, _ = problem(N + 1)
    still = dict(keywords, prescribed_temperature=dict.fromkeys(keywords["prescribed_temperature"], 300.0),
                 heat_source_density=None)
    iterate = spd.iterate_dirichlet
    spy = Spy(monkeypatch)
    result = solve_steady_heat_3d(mesh, **still)
    assert (spy.iterated, spy.direct) == (1, 0) and spy.counts["iterations"] == 0
    assert np.all(result.temperature == 300.0) and result.relative_conservation_residual == 0.0
    K, f, fixed = _system(mesh, {"thermal_conductivity": 1.0, "prescribed_temperature": keywords["prescribed_temperature"]})
    bad = f.copy()
    bad[np.setdiff1d(np.arange(len(f)), list(fixed))[0]] = np.inf
    counts = {}
    assert iterate(K, bad, fixed, correction_limit=1e-10, counts=counts) is None
    assert counts == {}                                           # nothing was iterated
    indefinite = sp.csr_array(np.array([[2.0, -1.0, 0.0], [-1.0, -3.0, -1.0], [0.0, -1.0, 2.0]]))
    assert iterate(indefinite, np.array([1.0, 2.0, 3.0]), {}, correction_limit=1e-10, counts=counts) is None
    assert counts["iterations"] == 0
    saddle = sp.csr_array(np.array([[1.0, 2.0], [2.0, 1.0]]))    # positive diagonal, not definite: p . A p < 0
    assert iterate(saddle, np.array([1.0, -1.0]), {}, correction_limit=1e-10) is None


def test_t11_the_solves_of_a_call_share_one_cap(monkeypatch):
    mesh, keywords, _ = problem(N + 1)
    spy = Spy(monkeypatch)
    solve_steady_heat_3d(mesh, **keywords)
    needed, cap = spy.counts["iterations"], spy.counts["cap"]
    assert spy.direct == 0 and spy.counts["corrections"] == 1 and needed < cap
    monkeypatch.setattr(spd, "iteration_cap", lambda n: needed - 1)      # enough for either solve, not for both
    result = solve_steady_heat_3d(mesh, **keywords)
    assert spy.direct == 1 and spy.counts["corrections"] == 1 and spy.counts["iterations"] == needed - 1
    assert result.temperature.tobytes() == direct_solve(mesh, keywords).temperature.tobytes()


def test_t11_a_residual_that_is_exactly_zero_is_accepted_without_a_correction():
    A = sp.csr_array(np.diag([2.0, 4.0, 8.0, 16.0]))             # one preconditioned step solves it exactly
    b = np.array([1.0, 8.0, 2.0, 4.0])
    counts = {}
    V = spd.iterate_dirichlet(A, b, {}, correction_limit=1e-10, counts=counts)
    assert V is not None and np.array_equal(V, b / A.diagonal())
    assert (counts["iterations"], counts["corrections"], counts["last_correction"]) == (1, 0, None)


def _chain(n=50):
    A = sp.diags_array([-np.ones(n - 1), 2.0 * np.ones(n), -np.ones(n - 1)], offsets=[-1, 0, 1], format="csr")
    return A, np.ones(n)


def test_t11_a_returned_vector_with_a_residual_above_the_limit_is_not_accepted(monkeypatch):
    A, b = _chain()
    accepted = spd.iterate_dirichlet(A, b, {}, correction_limit=1e-10)
    assert accepted is not None and spd.residual_measure(A, accepted, b, np.arange(len(b))) <= spd.RESIDUAL_LIMIT
    inner = spd._iterate
    monkeypatch.setattr(spd, "_iterate", lambda *args: inner(*args) * (1.0 + 1e-6))     # a stand-in: "accepted", off by 1e-6
    assert spd.residual_measure(A, accepted * (1.0 + 1e-6), b, np.arange(len(b))) > spd.RESIDUAL_LIMIT
    assert spd.iterate_dirichlet(A, b, {}, correction_limit=1e-10) is None


def test_t11_a_solution_that_is_zero_after_a_correction_is_not_accepted(monkeypatch):
    A, b = _chain()
    monkeypatch.setattr(spd, "pcg", lambda A, diagonal, b, maxiter: (np.zeros(len(b)), True, 1))   # a stand-in
    counts = {}
    assert spd.iterate_dirichlet(A, b, {}, correction_limit=1e-10, counts=counts) is None
    assert counts["corrections"] == 1 and counts["last_correction"] is None


def test_t9_the_shape_derivative_path_keeps_the_direct_solve_above_the_threshold(monkeypatch):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    from galerkin.shape import MeshMotion
    mesh, keywords, _ = problem(N + 1)
    keywords = dict(keywords, heat_source_density=1e9)
    reference = direct_solve(mesh, keywords)
    monkeypatch.setattr(spd, "iterate_dirichlet", lambda *a, **k: pytest.fail("the iteration was called"))
    base = []
    solve = thermal3d._solve_steady_heat_3d

    def recorded(*args, iterate, **options):
        result = solve(*args, iterate=iterate, **options)
        if options.get("motion") is None:
            base.append((iterate, result))
        return result
    monkeypatch.setattr(thermal3d, "_solve_steady_heat_3d", recorded)
    moved = solve_steady_heat_3d(mesh, motion=MeshMotion(design_velocity=np.zeros_like(mesh.nodes),
                                                         t=jax.numpy.asarray(0.0)), **keywords)
    assert [iterate for iterate, _ in base] == [False]
    assert base[0][1].temperature.tobytes() == reference.temperature.tobytes()
    assert base[0][1].reaction_heat_rate.tobytes() == reference.reaction_heat_rate.tobytes()
    assert np.max(np.abs(np.asarray(moved.temperature) - reference.temperature)) <= 1e-9


@pytest.mark.parametrize("n", [1, 2, 7, 8, 9, 999, 1000, 1001, 10_001, 109_084, 999_999, 1_000_000, 1_000_001,
                               2_097_151, 10 ** 9, 10 ** 12 + 1])
def test_t10_the_cap_is_the_ceiling_of_one_hundred_cube_roots(n):
    cap = spd.iteration_cap(n)
    assert cap ** 3 >= 10 ** 6 * n > (cap - 1) ** 3


def test_t10_the_registered_constants():
    assert spd.iteration_cap(10_001) == 2155 and spd.iteration_cap(109_084) == 4779
    assert (spd.ITERATIVE_ABOVE, spd.CG_RTOL, spd.CORRECTION_ROUNDS, spd.RESIDUAL_LIMIT) == (10_000, 1e-13, 3, 1e-12)
    assert thermal3d._CORRECTION_LIMIT == 1e-10
