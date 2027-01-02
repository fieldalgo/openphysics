# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A loop through a part that a fluid cools factors the heat matrix once and holds the factor while it runs (``_solve_store.keeping_factors``).

Registered before the code:

- LF1: the saved files, the iterations, the residuals and the events are those of a run that keeps nothing, byte for byte.
- LF2: one factor per loop, and a new one where the matrix changed.
- LF4: the factor is gone when the loop has ended, before the structure is solved, and after a loop that fails.
- LF5: none is held above the limit, and two threads hold their own.
"""
from __future__ import annotations

import threading

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from galerkin import conjugate_heat3d as engine  # noqa: E402
from galerkin import kernels  # noqa: E402
from simcase import Document, _solve_store, multiphysics  # noqa: E402
from simcase.multiphysics import LoopNotConverged  # noqa: E402

from test_multiphysics_sweep import assert_same, read  # noqa: E402


def fed_back(volts="2.5 mV", copper="390 W/(m K)"):
    tree = read("examples/simcase/multiphysics_cooled_busbar_feedback3d.json")
    tree["mesh"]["element_size"] = "1 mm"
    tree["physics"]["current"]["prescribed_electric_potential"]["left"] = volts
    tree["materials"]["copper"]["thermal_conductivity"] = copper
    return tree


@pytest.fixture
def factors(monkeypatch):
    """The heat matrices that were factored, and every store of factors that was made."""
    class Found(list):
        pass
    found, real, made = Found(), engine.splu, kernels.KeptFactors
    found.stores = []
    monkeypatch.setattr(engine, "splu", lambda matrix, **options: found.append(matrix) or real(matrix, **options))
    monkeypatch.setattr(kernels, "KeptFactors", lambda *given: found.stores.append(made(*given)) or found.stores[-1])
    return found


def solved(tree, events=None):
    return multiphysics.run(Document.from_dict(tree), verbose=False, on_event=None if events is None else events.append)


def timeless(events):
    return [{k: v for k, v in e.items() if k != "seconds"} for e in events]


def test_lf1_lf2_lf5_a_loop_factors_once_and_changes_no_byte(factors, monkeypatch, tmp_path):
    told, alone = [], []
    kept = solved(fed_back(), told)
    iterations = kept.loops[0]["iterations"]
    assert iterations > 3 and len(factors) == 1
    factors.clear()
    made = kernels.KeptFactors
    monkeypatch.setattr(kernels, "KeptFactors", lambda: made(0))           # none is small enough to hold
    nothing = solved(fed_back(), alone)
    assert len(factors) == iterations
    kept.save(tmp_path / "kept")
    nothing.save(tmp_path / "nothing")
    assert_same(tmp_path / "nothing", tmp_path / "kept")
    assert kept.loops == nothing.loops and timeless(told) == timeless(alone)
    assert [line for line in kept.log if "iteration" in line] == [line for line in nothing.log if "iteration" in line]


def test_lf2_a_changed_conductivity_is_never_solved_with_the_factor_before(factors):
    def temperature(copper):
        return solved(fed_back(copper=copper)).results["cooling"].heat.temperature.tobytes()
    values = ("390 W/(m K)", "380 W/(m K)")
    alone = [temperature(v) for v in values]
    factors.clear()
    with _solve_store.using(_solve_store.Store()):                         # the loops of a sweep share one store
        assert [temperature(v) for v in values] == alone and alone[0] != alone[1]
    assert len(factors) == 2


def test_lf4_the_factor_is_gone_when_the_loop_has_ended(factors):
    held = []

    def watch(event):
        if event["event"] in ("loop_iteration", "physics_started"):
            held.append((event.get("physics"), [len(s.held) for s in factors.stores]))
    multiphysics.run(Document.from_dict(fed_back()), verbose=False, on_event=watch)
    assert held[0] == (["current", "cooling"], [1]) and held[-1] == ("structure", [0])


def test_lf4_a_loop_that_fails_lets_go(factors):
    tree = fed_back()
    tree["study"]["loops"][0]["max_iterations"] = 2
    with pytest.raises(LoopNotConverged):
        solved(tree)
    assert len(factors) == 1 and [s.held for s in factors.stores] == [{}]


def test_lf4_inside_a_sweep_the_store_keeps_its_factor():
    with _solve_store.using(_solve_store.Store()) as store:
        store.factors.held["a name"] = (b"", None)
        with _solve_store.keeping_factors():
            pass
        assert list(store.factors.held) == ["a name"]


def test_lf5_two_threads_hold_their_own(factors):
    given = {"warm": fed_back(), "cold": fed_back("1 mV", "300 W/(m K)")}
    alone = {name: solved(tree) for name, tree in given.items()}
    factors.clear()
    together = {}
    threads = [threading.Thread(target=lambda n=n, t=t: together.update({n: solved(t)})) for n, t in given.items()]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert len(factors) == 2
    for name, result in alone.items():
        assert together[name].loops == result.loops
        assert together[name].results["cooling"].heat.temperature.tobytes() == result.results["cooling"].heat.temperature.tobytes()
