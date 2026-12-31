# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards: step_check, the opt-in time-step check, registered before the code (the galerkin Richards
page, step check).

Default gates (the held-out gates SC1-SC3, SC5 and SC7 are in test_richards_step_check_heldout.py, slow):
- SC4: off by default, and off is the code before bit for bit (the internal solve, unchanged).
- ST1: on, the result is the run with every step halved (its time, iterations and substeps), and each estimate
  equals |Q_dt - Q_dt/2| over the returned run's change, recomputed here from two plain runs.
- ST2: above STEP_CHECK_LIMIT the warning says "estimated time-step error X %" and advises
  ceil(n x estimate / STEP_CHECK_ADVICE) steps; below it, no warning.
- ST3: where the run at the asked-for steps is refused and the halved one completes, the check says it cannot judge.
- ST4: a body at rest: every quantity under the floor, said aloud. ST5: where the run at the asked-for steps halved
  every step itself as far as the check, the two runs take the same steps: said aloud, not a pass.
- SC6: refused in words in 3D, with solutes, and for a value that is not True or False.
- SCI: the estimate taken against the halved run itself is 0 and would miss every error (the injection).
"""
import math

import numpy as np
import pytest

import richards_step_cases as cases
from galerkin import richards
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh
from galerkin.richards import (STEP_CHECK_ADVICE, STEP_CHECK_LIMIT, STEP_CHECK_NOT_JUDGED, STEP_CHECK_SENTENCE,
                               RichardsConvergenceError, solve_richards)


def column_case(end=4 * 3600.0, steps=6, h0=-3.0, name="loam", cells=40):
    return rectangle_mesh(1.0 / cells, 1.0, 1, cells), dict(
        soil=cases.soil(name), gravity_direction=(0, -1), time=np.linspace(0, end, steps + 1),
        initial_pressure_head=h0, prescribed_pressure_head={"top": 0.0}, free_drainage=("bottom",), step_halvings=5)


def test_sc4_off_is_the_code_before_bit_for_bit():
    mesh, kw = column_case()
    a = solve_richards(mesh, **kw)
    b = richards._solve_richards(mesh, **kw)
    assert a.step_check is None
    for f in ("time", "pressure_head", "water_content", "iterations", "substeps", "stored_water_per_depth"):
        assert np.asarray(getattr(a, f)).tobytes() == np.asarray(getattr(b, f)).tobytes(), f
    assert a.warnings == b.warnings and not any(w.startswith("step check") for w in a.warnings)


def test_st1_the_halved_run_is_returned_and_its_estimates_recomputed():
    mesh, kw = column_case()
    c = solve_richards(mesh, step_check=True, **kw)
    t = np.asarray(kw["time"])
    assert len(c.time) == 2 * len(t) - 1 and np.allclose(c.time[0::2], t) and len(c.iterations) == len(c.time)
    half = solve_richards(mesh, **dict(kw, time=c.time))
    assert np.asarray(c.pressure_head).tobytes() == np.asarray(half.pressure_head).tobytes()
    assert c.step_check["steps_asked"] == 6 and c.step_check["steps_solved"] == 12
    plain = solve_richards(mesh, **kw)
    qc = richards._step_quantities(mesh, kw["soil"], kw["gravity_direction"], plain)
    qf = richards._step_quantities(mesh, kw["soil"], kw["gravity_direction"], half)
    for name, e in c.step_check["estimates"].items():
        if isinstance(e, str):
            continue
        v = qf[name][0::2]
        expected = float(np.max(np.abs(qc[name] - v))) / float(np.max(np.abs(v - v[0])))
        assert e == pytest.approx(expected, rel=1e-12), name


def test_st2_the_warning_and_its_advice():
    mesh, kw = column_case(end=4 * 3600.0, steps=2, h0=-5.0, name="silt", cells=20)
    c = solve_richards(mesh, step_check=True, **kw)
    largest = c.step_check["largest_estimate"]
    assert largest > STEP_CHECK_LIMIT
    sentences = [w for w in c.warnings if w.startswith(STEP_CHECK_SENTENCE)]
    assert len(sentences) == 1 and f"{100 * largest:.1f} %" in sentences[0]
    assert "wrong" not in sentences[0]
    assert c.step_check["advised_steps"] == math.ceil(2 * largest / STEP_CHECK_ADVICE)
    assert f"about {c.step_check['advised_steps']} steps in place of 2" in sentences[0]
    quiet = solve_richards(mesh, step_check=True, **dict(kw, time=np.linspace(0, 4 * 3600.0, 25)))
    assert quiet.step_check["largest_estimate"] <= STEP_CHECK_LIMIT
    assert not any(w.startswith("step check") for w in quiet.warnings)


def test_st3_the_asked_for_run_refused():
    mesh, kw = column_case(end=7200.0, steps=1, h0=-1.0)
    mesh = rectangle_mesh(0.05, 1.0, 1, 20)
    kw.update(step_halvings=0, iteration_limit=8)
    with pytest.raises(RichardsConvergenceError):
        solve_richards(mesh, **kw)
    c = solve_richards(mesh, step_check=True, **kw)
    assert c.step_check["largest_estimate"] is None and "refused" in c.step_check["not_judged"]
    assert any(w.startswith(STEP_CHECK_NOT_JUDGED) for w in c.warnings)


def test_st5_where_the_run_halved_every_step_itself_nothing_is_compared():
    mesh, kw = column_case(end=12 * 3600.0, steps=2, h0=-5.0, name="clay", cells=20)
    c = solve_richards(mesh, step_check=True, **kw)
    assert c.step_check["intervals_halved_as_far_by_the_run"] == 2
    assert c.step_check["largest_estimate"] is None and "halved every step itself" in c.step_check["not_judged"]
    assert any(w.startswith(STEP_CHECK_NOT_JUDGED) for w in c.warnings)


def test_st4_a_body_at_rest_says_nothing_is_judged():
    mesh = rectangle_mesh(0.025, 1.0, 1, 20)
    c = solve_richards(mesh, soil=cases.soil("loam"), gravity_direction=(0, -1), time=np.linspace(0, 3600.0, 4),
                       initial_pressure_head=lambda p: -p[:, 1], prescribed_pressure_head={"bottom": 0.0},
                       step_check=True)
    assert c.step_check["largest_estimate"] is None
    assert all(isinstance(e, str) for e in c.step_check["estimates"].values())
    assert any(w.startswith(STEP_CHECK_NOT_JUDGED) for w in c.warnings)


def test_sc6_refused_in_3d_with_solutes_and_for_other_values():
    from galerkin.richards3d import solve_richards_3d
    from galerkin.richards_solute import Solute, solve_richards_solute
    m3 = box_mesh(0.1, 0.1, 1.0, 1, 1, 5)
    with pytest.raises(ValueError, match="not offered in 3D"):
        solve_richards_3d(m3, soil=cases.soil("loam"), gravity_direction=(0, 0, -1), time=[0.0, 60.0],
                          initial_pressure_head=-1.0, step_check=True)
    mesh, kw = column_case(steps=2)
    with pytest.raises(ValueError, match="not offered with solutes"):
        solve_richards_solute(mesh, solutes=(Solute(name="s"),), initial_concentration={"s": 0.0},
                              inflow_concentration={"top": {"s": 1.0}}, step_check=True, **kw)
    with pytest.raises(TypeError, match="True or False"):
        solve_richards(mesh, step_check="yes", **kw)


def test_sci_an_estimate_against_itself_would_miss(monkeypatch):
    mesh, kw = column_case(end=4 * 3600.0, steps=2, h0=-5.0, name="silt", cells=20)
    original = richards._step_quantities
    c = solve_richards(mesh, step_check=True, **kw)
    assert c.step_check["largest_estimate"] > STEP_CHECK_LIMIT
    # the injection: compare the halved run with itself
    monkeypatch.setattr(richards, "_step_quantities",
                        lambda m, s, g, r: {k: (v if len(v) != 3 else original(m, s, g, c)[k][0::2])
                                            for k, v in original(m, s, g, r).items()})
    injected = solve_richards(mesh, step_check=True, **kw)
    assert injected.step_check["largest_estimate"] == 0.0
