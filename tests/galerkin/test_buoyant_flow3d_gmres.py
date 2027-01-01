# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buoyant_flow3d with solver="gmres": G11 (agreement with "direct" and the iterations, light at n = 4),
G14 (the preconditioner's blocks replaced by the identity), the iteration cap, the stall advice and the refusals.

G11 registered: final residual <= 1e-10 and fields within 1e-7 of their scales; the mean FGMRES iterations per
linear solve are reported (the registered growth gates are slow rows of studies/buoyant_flow3d.py). G14 (a), as
amended: the T-block identity needs at least 3 times the mean iterations of the working preconditioner (G4 n = 8,
Ra 1e4; light at n = 4); (b) the (u, p) block identity reaches the 1,000-iteration cap.
"""
import sys

import numpy as np
import pytest

import buoyant_flow3d_cases as cases
from galerkin import buoyant_flow3d as bf
from galerkin._amg import AMGUnavailableError
from galerkin.buoyant_flow3d import BuoyantFlow3DConvergenceError, solve_buoyant_flow_3d


@pytest.fixture
def krylov_inject(monkeypatch):
    def set_(key, value):
        monkeypatch.setitem(bf.KRYLOV_INJECT, key, value)
    return set_


def _misfit(a, b):
    return {"velocity": float(np.max(np.abs(np.asarray(a.velocity) - b.velocity)) / np.max(np.abs(b.velocity))),
            "pressure": float(np.max(np.abs(np.asarray(a.pressure) - b.pressure)) / np.ptp(b.pressure)),
            "temperature": float(np.max(np.abs(np.asarray(a.temperature) - b.temperature))
                                 / np.ptp(b.temperature))}


def _mean_iterations():
    its = bf.LAST["gmres_iterations"]
    return float(np.mean(its)) if its else 0.0


def _g11(direct_solve, gmres_solve, label, record_property):
    direct = direct_solve()
    result = gmres_solve()
    mean, its = _mean_iterations(), list(bf.LAST["gmres_iterations"])
    blocks = list(bf.LAST.get("temperature_block_iterations", []))
    misfit = _misfit(result, direct)
    record_property(f"g11_{label}", {**misfit, "mean_iterations": mean, "iterations": its, "t_block": blocks,
                                     "residual": result.continuation[-1][2], "path": result.continuation})
    print(f"G11 {label}: " + ", ".join(f"{k} {v:.2e}" for k, v in misfit.items())
          + f"; mean FGMRES iterations {mean:.1f} over {len(its)} solves, T-block solves {blocks}, final residual "
            f"{result.continuation[-1][2]:.1e}")
    assert result.continuation[-1][3] and result.continuation[-1][2] <= 1e-10
    assert max(misfit.values()) <= 1e-7
    assert result.temperature_agreement <= 1e-8


@pytest.mark.parametrize("layer", [pytest.param(None, marks=pytest.mark.slow), 0.5])
def test_g11_light_the_manufactured_case(layer, record_property):
    _g11(lambda: cases.manufactured(4, layer)[0],
         lambda: solve_buoyant_flow_3d(mesh := cases.manufactured_mesh(4, layer),
                                       **{**cases.manufactured_kwargs(mesh, layer), "solver": "gmres"}),
         f"g1_{layer}", record_property)


@pytest.mark.parametrize("ra", [1e3, pytest.param(1e4, marks=pytest.mark.slow),
                                pytest.param(1e5, marks=pytest.mark.slow)])
def test_g11_light_the_side_heated_cube(ra, record_property):
    _g11(lambda: cases.cavity(4, ra)[1], lambda: cases.cavity(4, ra, solver="gmres")[1], f"g4_{ra:g}",
         record_property)


def test_g11_light_the_two_gap_case(record_property):
    import test_buoyant_flow3d as base
    mesh = base._two_gaps()
    _g11(lambda: base._two_gap_solve(mesh), lambda: base._two_gap_solve(mesh, solver="gmres"), "two_gaps",
         record_property)


def _g14a(n, krylov_inject, record_property):
    cases.cavity(n, 1e4, solver="gmres")
    working = _mean_iterations()
    krylov_inject("t_block_identity", True)
    try:
        cases.cavity(n, 1e4, solver="gmres")
        identity = _mean_iterations()
    except BuoyantFlow3DConvergenceError:
        identity = float(bf.KRYLOV_INJECT["max_iterations"])     # a stall: the cap
    ratio = identity / working
    record_property(f"g14a_n{n}", {"working": working, "identity": identity, "ratio": ratio,
                                   "stalls": bf.LAST.get("gmres_stalls")})
    print(f"G14 (a) n = {n}: mean iterations {working:.1f} working, {identity:.1f} with the T-block identity "
          f"(ratio {ratio:.2f})")
    assert ratio >= 3


@pytest.mark.slow
def test_g14a_light_the_t_block_identity_needs_three_times_the_iterations(krylov_inject, record_property):
    _g14a(4, krylov_inject, record_property)


@pytest.mark.slow
def test_g14a_registered_n8(krylov_inject, record_property):
    _g14a(8, krylov_inject, record_property)


def test_g14b_the_flow_block_identity_reaches_the_cap(krylov_inject):
    krylov_inject("flow_block_identity", True)
    with pytest.raises(BuoyantFlow3DConvergenceError, match=r"GMRES reached 1000 iterations"):
        cases.cavity(2, 1e4, solver="gmres", continuation_steps=1)
    print(f"G14 (b): stalls {bf.LAST.get('gmres_stalls')}")
    assert bf.LAST["gmres_stalls"][0][1] == 1000


def test_the_iteration_cap_raises_the_convergence_error_with_its_history(krylov_inject):
    krylov_inject("max_iterations", 3)
    with pytest.raises(BuoyantFlow3DConvergenceError,
                       match=r"the last iterative linear solve did not converge: GMRES reached 3 iterations") as caught:
        cases.cavity(2, 1e4, solver="gmres", continuation_steps=2)
    assert len(caught.value.path) == 2 and not caught.value.path[-1][3]
    assert "use solver=\"direct\"" in str(caught.value)


def test_a_stall_on_stretched_cells_names_them(krylov_inject):
    krylov_inject("max_iterations", 3)
    mesh = cases.cube(2, size=(1.0, 1.0, 0.1))
    kwargs = cases.nondimensional(1e3)
    with pytest.raises(BuoyantFlow3DConvergenceError, match=r"times its shortest \(above 4\)"):
        solve_buoyant_flow_3d(mesh, **{**kwargs, "solver": "gmres", "continuation_steps": 1})


def test_the_iterative_limit_is_refused(monkeypatch):
    monkeypatch.setattr(bf, "MAX_ITERATIVE_UNKNOWNS", 100)
    with pytest.raises(ValueError, match=r"unknowns, above the iterative-solve limit of 100"):
        cases.cavity(1, 1e3, solver="gmres")


def test_gmres_without_pyamg_raises_amg_unavailable(monkeypatch):
    monkeypatch.setitem(sys.modules, "pyamg", None)
    with pytest.raises(AMGUnavailableError, match=r'solver="gmres" needs PyAMG'):
        cases.cavity(1, 1e3, solver="gmres")


def test_the_temperature_block_solves_use_the_v_cycle():
    _mesh, result = cases.cavity(2, 1e4, solver="gmres")
    blocks = bf.LAST["temperature_block_iterations"]
    assert blocks and all(0 < b < 1000 for b in blocks)
    assert result.temperature_agreement <= 1e-8


def test_a_stalled_linear_solve_is_recorded_and_never_the_accepted_last_step(krylov_inject, record_property):
    """Stall-then-continuation (accepted on two conditions): every stalled linear solve shows in the path and in
    LAST with its count, and an attempt whose last step's linear solve stalled does not count as converged."""
    _mesh, honest = cases.cavity(2, 1e3, solver="gmres")
    solves = len(bf.LAST["gmres_iterations"])                     # the full-gravity attempt's linear solves
    assert honest.continuation == ((1.0, solves, honest.continuation[0][2], True, 0),)
    krylov_inject("stall_at", solves)                              # its last step, just before convergence
    _mesh, result = cases.cavity(2, 1e3, solver="gmres")
    first = result.continuation[0]
    record_property("stall_record", {"path": result.continuation, "stalls": bf.LAST["gmres_stalls"]})
    print(f"forced stall at solve {solves}: path {result.continuation}, LAST stalls {bf.LAST['gmres_stalls']}")
    assert first[0] == 1.0 and first[3] is False and first[4] == 1      # rejected, and counted
    assert bf.LAST["linear_stalls"] == 1 and len(bf.LAST["gmres_stalls"]) == 1
    assert result.continuation[-1][0] == 1.0 and result.continuation[-1][3]   # the continuation converged
    assert sum(p[4] for p in result.continuation) == 1
    assert np.max(np.abs(np.asarray(result.velocity) - honest.velocity)) <= 1e-7 * np.max(np.abs(honest.velocity))
