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
from galerkin.richards import (RichardsConvergenceError, STEP_CHECK_ADVICE, STEP_CHECK_LIMIT, STEP_CHECK_NOT_JUDGED,
                               STEP_CHECK_SAME_SHARE, STEP_CHECK_SENTENCE, solve_richards)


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
    mesh, kw = column_case(end=4 * 3600.0, steps=3, h0=-5.0, name="silt", cells=20)
    c = solve_richards(mesh, step_check=True, **kw)
    largest = c.step_check["largest_estimate"]
    assert largest > STEP_CHECK_LIMIT
    sentences = [w for w in c.warnings if w.startswith(STEP_CHECK_SENTENCE)]
    assert len(sentences) == 1 and f"{100 * largest:.1f} %" in sentences[0]
    assert "wrong" not in sentences[0]
    assert c.step_check["advised_steps"] == math.ceil(3 * largest / STEP_CHECK_ADVICE)
    assert f"about {c.step_check['advised_steps']} steps in place of 3" in sentences[0]
    assert "the estimate is not a bound" in sentences[0]
    # a quantity without a verdict is named beside the warning
    unjudged = [k for k, e in c.step_check["estimates"].items() if isinstance(e, str)]
    listed = [w for w in c.warnings if w.startswith(STEP_CHECK_NOT_JUDGED)]
    assert len(listed) == (1 if unjudged else 0) and all(k in listed[0] for k in unjudged)
    quiet = solve_richards(mesh, step_check=True, **dict(kw, time=np.linspace(0, 4 * 3600.0, 25)))
    assert quiet.step_check["largest_estimate"] <= STEP_CHECK_LIMIT
    assert not any(w.startswith(STEP_CHECK_SENTENCE) for w in quiet.warnings)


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
    mesh, kw = column_case(end=16 * 3600.0, steps=3, h0=-5.0, name="clay", cells=20)
    c = solve_richards(mesh, step_check=True, **kw)
    assert c.step_check["intervals_halved_as_far_by_the_run"] == 3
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
    mesh, kw = column_case(end=4 * 3600.0, steps=4, h0=-5.0, name="silt", cells=20)
    original = richards._step_quantities
    c = solve_richards(mesh, step_check=True, **kw)
    assert c.step_check["largest_estimate"] > STEP_CHECK_LIMIT
    # the injection: compare the halved run with itself
    monkeypatch.setattr(richards, "_step_quantities",
                        lambda m, s, g, r: {k: (v if len(v) != 5 else original(m, s, g, c)[k][0::2])
                                            for k, v in original(m, s, g, r).items()})
    injected = solve_richards(mesh, step_check=True, **kw)
    assert injected.step_check["largest_estimate"] == 0.0


def sand_closed_bottom():
    """The review's first case: 2 m of sand on 40 cells with a closed bottom, a head of 0.0382 m on top, from
    -4.8347 m, 24 h in 12 steps: the run at the asked-for steps halves its first two steps as far as the check, where
    all the water enters (error about 6 % against 64 times the steps, with the steps' estimate 0)."""
    return rectangle_mesh(0.05, 2.0, 1, 40), dict(
        soil=cases.soil("sand"), gravity_direction=(0, -1), time=np.linspace(0, 86400.0, 13),
        initial_pressure_head=-4.8347, prescribed_pressure_head={"top": 0.0382})


def test_st6_a_quantity_whose_change_is_in_steps_solved_alike_has_no_verdict():
    mesh, kw = sand_closed_bottom()
    c = solve_richards(mesh, step_check=True, **kw)
    s = c.step_check
    assert s["intervals_halved_as_far_by_the_run"] == 2
    assert all(s["same_step_shares"][k] > STEP_CHECK_SAME_SHARE for k in s["estimates"])
    assert all(isinstance(e, str) and "check's own steps" in e for e in s["estimates"].values())
    assert s["largest_estimate"] is None and s["not_judged"].startswith("no quantity is judged")
    listed = [w for w in c.warnings if w.startswith(STEP_CHECK_NOT_JUDGED)]
    assert "mostly because more than 5 % of their change is in steps" in listed[0]              # the rule's own limit
    assert len(listed) == 1 and all(k in listed[0] for k in s["estimates"])
    # a run where some intervals are alike and the quantities' shares are partial
    mesh, kw = column_case(end=12 * 3600.0, steps=3, h0=-5.0, name="clay", cells=20)
    s = solve_richards(mesh, step_check=True, **kw).step_check
    assert s["intervals_halved_as_far_by_the_run"] == 2
    assert all(0.5 < s["same_step_shares"][k] < 1 for k in s["estimates"])


def test_st7_fewer_than_four_steps_are_not_judged_unless_they_warn():
    # two steps whose runs differ by more than the limit warn all the same (the warning first)
    mesh, kw = column_case(end=4 * 3600.0, steps=2, h0=-5.0, name="silt", cells=20)
    c = solve_richards(mesh, step_check=True, **kw)
    assert c.step_check["largest_estimate"] > STEP_CHECK_LIMIT
    assert any(w.startswith(STEP_CHECK_SENTENCE) for w in c.warnings)
    # two steps that differ little are not judged
    mesh, kw = column_case(end=4 * 3600.0, steps=2, h0=-0.5, name="silt", cells=20)
    c = solve_richards(mesh, step_check=True, **kw)
    assert c.step_check["largest_estimate"] is None and "2 asked-for step(s)" in c.step_check["not_judged"]
    assert any(w.startswith(STEP_CHECK_NOT_JUDGED) and "fewer than 4 steps" in w for w in c.warnings)
    # the returned run is the halved one all the same, bit for bit
    t = np.asarray(kw["time"])
    plain = richards._solve_richards(mesh, **dict(kw, time=np.sort(np.concatenate([t, (t[:-1] + t[1:]) / 2]))))
    assert np.array_equal(c.pressure_head, plain.pressure_head)


def test_sni_the_share_rule_left_out_would_be_silent(monkeypatch):
    mesh, kw = sand_closed_bottom()
    monkeypatch.setattr(richards, "STEP_CHECK_SAME_SHARE", math.inf)
    s = solve_richards(mesh, step_check=True, **kw)
    # the injection: every quantity judged, estimate 0, no warning and nothing said
    assert s.step_check["largest_estimate"] < 1e-12 and s.step_check["not_judged"] is None
    assert not any(w.startswith("step check") for w in s.warnings)


def test_st8_the_review_three_step_document_is_not_judged():
    # loam over clay, 1 m, from -2.5238 m, h = 0 on top, free drainage, five days in 3 steps: the reviewer measured
    # the bottom outflow about 13 % off with an estimate of 0; with fewer than 4 steps it is now not judged, in words
    from galerkin.mesh import Mesh
    m = rectangle_mesh(1 / 40, 1.0, 1, 40)
    y = m.nodes[m.triangles].mean(axis=1)[:, 1]
    mesh = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, regions=np.where(y > 0.5, 0, 1),
                region_names=["up", "lo"])
    c = solve_richards(mesh, soil={"up": cases.soil("loam"), "lo": cases.soil("clay")}, gravity_direction=(0, -1),
                       time=np.linspace(0, 5 * 86400.0, 4), initial_pressure_head=-2.523760924520173,
                       prescribed_pressure_head={"top": 0.0}, free_drainage=("bottom",), step_check=True)
    assert c.step_check["largest_estimate"] is None and c.step_check["not_judged"].startswith("3 asked-for step(s)")
    listed = [w for w in c.warnings if w.startswith(STEP_CHECK_NOT_JUDGED)]
    assert len(listed) == 1 and "cumulative inflow [bottom]" in listed[0] and "smaller fixed steps" in listed[0]
    assert not any(w.startswith(STEP_CHECK_SENTENCE) for w in c.warnings)


def test_water_added_at_rounding_has_no_depth(monkeypatch):
    # silt loam at its steady flow (-1 m, free drainage), nothing on top for 2 h, then rain for 2 h: the heads before
    # the rain change in the last digits only, and the centroid of that "added water" was anywhere in the column (on
    # one processor the estimate was 1.8 %, on another 100 % with 400 steps advised)
    entry = next(e for e in cases.off_generator() if e[0] == "rain table")
    _family, mesh, kw = entry
    c = solve_richards(mesh, step_check=True, **kw)
    assert 0.017 < c.step_check["estimates"]["added water's depth"] < 0.019
    assert c.step_check["advised_steps"] == 16
    h = np.array(c.pressure_head)
    for low, high in ((0, 10), (len(h[0]) - 10, len(h[0]))):          # the last digits moved at one end or the other
        moved = h.copy()
        moved[1] = h[0]
        moved[1, low:high] = h[0, low:high] * (1 - 1e-14)
        fake = type("R", (), dict(pressure_head=moved, cumulative_inflow_per_depth={}))()
        depth = richards._step_quantities(mesh, kw["soil"], kw["gravity_direction"], fake)["added water's depth"]
        assert depth[1] == 0.0
        with monkeypatch.context() as m:                              # without the bound: a depth out of nothing
            m.setattr(richards, "STEP_CHECK_ROUNDING", 0.0)
            q = richards._step_quantities(mesh, kw["soil"], kw["gravity_direction"], fake)
            assert q["added water's depth"][1] > 0
        assert np.array_equal(depth[2:], richards._step_quantities(
            mesh, kw["soil"], kw["gravity_direction"], c)["added water's depth"][2:])
