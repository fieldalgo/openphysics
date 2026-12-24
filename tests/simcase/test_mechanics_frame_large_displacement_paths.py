# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.frame_large_displacement3d: paths past limit points, stopped paths and bifurcations.

Gates registered before the implementation (with amendment 1), thresholds as registered:
- L4: the full load beyond a limit point (the two-bar truss and Lee by arc length with λ_max < 1, and load control
  past the limit): the summary says so as registered, W-LOAD-ABOVE-LIMIT at physics.<e>.nodal_loads, and
  W-PATH-JUMP or E-PATH-STOPPED as the engine gives;
- L5: a stopped path (load control past the limit, the iteration limit forced low): E-PATH-STOPPED at
  physics.<e>.path.load_factors, the kept path equal to the engine error's path bit for bit;
- L13: a perfect column by arc length past its first bifurcation: listed as a bifurcation, the summary's two
  sentences in English and Korean; with a small sideways load, the lateral displacement grows past the critical
  load.
Each document is also checked against the engine called directly with the same SI inputs (L1).
"""
import contextlib
import functools
import io
import json
import pickle

import numpy as np
import pytest

import frame_large_cases as cases
from galerkin.frame3d import FrameNonlinearError, solve_frame_3d_nonlinear
from simcase import Document, DocumentError, run
from simcase import mechanics_frame_large as fl
from simcase.cli import main
from test_mechanics_frame_large_displacement import _same, assert_bit_identical

pytestmark = pytest.mark.filterwarnings("ignore::RuntimeWarning")   # the engine's warnings become diagnostics

TRUSS_ARC = {"control": "arc_length", "arc_length": {"initial": "0.01 m", "maximum": "0.02 m", "stop_displacement":
                                                     {"node": "apex", "component": "uy", "value": "-0.25 m"}}}
#: the truss limit load (G11) and load factors past it: 0.9 and 1.05 of it (the engine warns of a jump there)
TRUSS_LIMIT = 3.8108719041808e-4
TRUSS_JUMP = {"control": "load", "load_factors": {"values": [0.9 * TRUSS_LIMIT, 1.05 * TRUSS_LIMIT]}}
LEE_PAST = {"control": "load", "load_factors": {"values": [0.5, 1.0, 1.5, 2.0]}}
LEE_TWO_KN = {"control": "arc_length", "arc_length": {"initial": "7 cm", "maximum": "28 cm", "max_steps": 400,
                                                      "stop_load_factor": 1}}


def truss(path):
    doc = cases.two_bar_truss(path)
    doc["materials"]["unit"]["youngs_modulus"] = {"value": "1 Pa", "accept": {"W-MAGNITUDE": "the unit truss"}}
    return doc


def engine_call(result, **extra):
    """The engine called directly with the document's SI inputs (the model and the kind's keyword arguments)."""
    kw = fl.solver_inputs(result.doc, result.model)
    try:
        return solve_frame_3d_nonlinear(result.model.nodes, result.model.members, **kw, **extra), None
    except FrameNonlinearError as exc:
        return exc.path, exc


def outcome(doc):
    """``(result or partial, the E-PATH-STOPPED error or None)``."""
    try:
        return run(Document.from_dict(doc), verbose=False), None
    except DocumentError as exc:
        if exc.code != "E-PATH-STOPPED":
            raise
        return exc.partial, exc


def codes(result):
    return [(d.code, d.path) for d in result.doc.diagnostics if d.severity != "info"]


# ------------------------------------------------------------------------------------------- L4

@pytest.mark.filterwarnings("ignore::RuntimeWarning")
def test_l4_truss_by_arc_length_does_not_carry_its_load():
    result, stop = outcome(truss(TRUSS_ARC))
    assert stop is None
    engine, _ = engine_call(result)
    assert_bit_identical(result, engine)
    s = result.summary()
    assert [p["kind"] for p in s["critical_points"]] == ["limit", "limit"]
    assert ("W-LOAD-ABOVE-LIMIT", "physics.frame.nodal_loads") in codes(result)
    above = s["load_above_limit"]
    assert above["limit_load_factor"]["value"] == s["critical_points"][0]["load_factor"]["value"]
    assert abs(above["limit_load_factor"]["value"] - TRUSS_LIMIT) <= 1e-6 * TRUSS_LIMIT
    lam = result.solved.load_factor
    assert above["largest_load_factor_before"]["value"] == max(lam[:above["after_step"] + 1])
    assert above["full_load_reached_again"] is None and s["full_load_reached"] is False
    note = next(n for n in s["notes"] if n["topic"] == "limit")
    assert "does not carry the full load" in note["en"] and "is not reached on the computed path" in note["en"]
    assert "견디지 못합니다" in note["ko"] and "이르지 않습니다" in note["ko"]
    warning = next(d for d in result.doc.diagnostics if d.code == "W-LOAD-ABOVE-LIMIT")
    assert warning.message.startswith("This frame does not carry the load you gave it: the path reaches a limit "
                                      "point at load factor")


@pytest.mark.filterwarnings("ignore::RuntimeWarning")
def test_l4_lee_at_twice_the_load_snaps_through_to_the_full_load():
    result, stop = outcome(cases.lee(2.0, path=LEE_TWO_KN))
    assert stop is None
    engine, _ = engine_call(result)
    assert_bit_identical(result, engine)
    s = result.summary()
    first = s["critical_points"][0]
    assert first["kind"] == "limit" and first["load_factor"]["value"] < 1
    assert ("W-LOAD-ABOVE-LIMIT", "physics.frame.nodal_loads") in codes(result)
    again = s["load_above_limit"]["full_load_reached_again"]
    lam = result.solved.load_factor
    assert again["state"] == next(k for k in range(first["after_step"] + 1, len(lam)) if lam[k] >= 1)
    note = next(n for n in s["notes"] if n["topic"] == "limit")
    assert f"reached again at state {again['state']}" in note["en"] and "snap" in note["en"]


def test_l4_load_control_past_the_limit_jumps_as_the_engine_says():
    result, stop = outcome(truss(TRUSS_JUMP))
    engine, error = engine_call(result)
    assert (stop is None) == (error is None)
    assert error is None             # measured: the engine converges past the limit here and warns of the jump
    if error is None:
        assert_bit_identical(result, engine)
        jumps = {m.split(":", 1)[0] for m in engine.warnings
                 if "jumped to another branch" in m or "the path jumped" in m}      # one per load factor
        found = [d for d in result.doc.diagnostics if d.code == "W-PATH-JUMP"]
        assert len(found) == len(jumps) >= 1
        assert found[0].path == "physics.frame.path.load_factors[1]"
        s = result.summary()
        assert s["path_jumps"] == [{"index": 1, "value": 1.05 * TRUSS_LIMIT, "unit": "1"}]
        note = next(n for n in s["notes"] if n["topic"] == "jump")
        assert "lies on another branch" in note["en"] and "arc_length" in note["en"] and "다른 가지" in note["ko"]
        assert not [d for d in result.doc.diagnostics if d.code == "W-LOAD-ABOVE-LIMIT"]   # no limit point placed


def test_l4_lee_under_load_control_past_the_limit_stops_as_the_engine_does():
    result, stop = outcome(cases.lee(path=LEE_PAST))
    engine, error = engine_call(result)
    assert (stop is None) == (error is None)
    if stop is not None:
        assert stop.path == "physics.frame.path.load_factors"
        assert not [d for d in result.doc.diagnostics if d.code == "W-LOAD-ABOVE-LIMIT"]   # E-PATH-STOPPED alone
        assert_bit_identical(result, engine)


# ------------------------------------------------------------------------------------------- L5

#: chosen on a trial run (configuration, not a threshold): the path keeps three states and stops on its way to 1.5
LOW = 10


@pytest.fixture(scope="module")
def stop():
    """Lee under load control past its limit with the iteration limit forced low (a test-only patch of the call)."""
    import galerkin.frame3d as gf
    original = fl._engine
    fl._engine = lambda: functools.partial(gf.solve_frame_3d_nonlinear, iteration_limit=LOW)
    try:
        with pytest.raises(DocumentError) as err:
            run(Document.from_dict(cases.lee(path=LEE_PAST)), verbose=False)
    finally:
        fl._engine = original
    return err.value


def test_l5_the_stop_is_e_path_stopped_at_the_load_factors(stop):
    assert stop.code == "E-PATH-STOPPED" and stop.path == "physics.frame.path.load_factors"
    s = stop.partial.summary()
    assert s["complete"] is False
    reached = s["stopped"]["at_load_factor"]["value"]
    assert reached == float(stop.partial.solved.load_factor[-1])
    target = s["stopped"]["target"]["value"]
    factors = [0.5, 1.0, 1.5, 2.0]
    assert target == factors[len(stop.partial.solved.load_factor) - 1]
    assert f"stopped at load factor {reached:.12g} on its way to {target:.12g}" in str(stop)
    assert "did not converge in 10 iterations" in s["stopped"]["reason"]


def test_l5_the_kept_path_is_the_engine_error_s_path_bit_for_bit(stop):
    engine, error = engine_call(stop.partial, iteration_limit=LOW)
    assert error is not None
    assert_bit_identical(stop.partial, engine)


def test_l5_the_stop_survives_pickling_without_the_partial(stop):
    back = pickle.loads(pickle.dumps(stop))
    assert type(back) is type(stop)
    assert (str(back), back.code, back.path) == (str(stop), stop.code, stop.path)
    assert back.partial is None and stop.partial is not None


def test_l5_the_partial_saves_every_file(stop, tmp_path):
    out = stop.partial.save(tmp_path / "partial")
    assert sorted(p.name for p in out.iterdir()) == ["fields.npz", "log.txt", "model.json", "summary.json"]
    with np.load(out / "fields.npz") as saved:
        for key, value in stop.partial.arrays().items():
            assert _same(saved[key], value), key
    assert json.loads((out / "summary.json").read_text(encoding="utf-8"))["complete"] is False


# ------------------------------------------------------------------------------------------- progress events

LEE_LOAD = {"control": "load", "load_factors": {"values": [0.25, 0.5, 0.75, 1.0]}}


def test_run_sends_one_event_per_converged_state_and_the_result_is_the_same():
    plain = run(Document.from_dict(cases.lee(path=LEE_LOAD)), verbose=False)
    events = []
    r = run(Document.from_dict(cases.lee(path=LEE_LOAD)), verbose=False, on_event=events.append)
    assert events == [{"event": "state_converged", "state": k, "load_factor": float(v)}
                      for k, v in enumerate(r.solved.load_factor) if k > 0]
    assert_bit_identical(r, plain.solved)


def test_words_from_on_event_stop_the_path_with_the_states_so_far():
    words = "stopped by the caller after 2 states"
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(cases.lee(path=LEE_LOAD)), verbose=False,
            on_event=lambda e: words if e["state"] == 2 else None)
    stop = err.value
    assert stop.code == "E-PATH-STOPPED" and stop.path == "physics.frame.path.load_factors"
    assert words in str(stop) and stop.partial.summary()["stopped"]["reason"] == words
    assert stop.partial.solved.stop_reason == "caller" and len(stop.partial.solved.load_factor) == 3
    full = run(Document.from_dict(cases.lee(path=LEE_LOAD)), verbose=False)
    assert np.array_equal(stop.partial.solved.displacement, full.solved.displacement[:3])


def test_an_exception_of_on_event_ends_the_run_with_that_exception():
    class Mine(ValueError):
        pass

    def boom(event):
        raise Mine("from the callback")
    with pytest.raises(Mine, match="from the callback"):
        run(Document.from_dict(cases.lee(path=LEE_LOAD)), verbose=False, on_event=boom)


def _cli(*args):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main([str(a) for a in args])
    return code, out.getvalue(), err.getvalue()


def test_l5_the_cli_saves_an_arc_length_stop_and_exits_2(tmp_path):
    """max_steps reached before the stop condition stops the path at physics.<e>.path.arc_length."""
    path = dict(TRUSS_ARC, arc_length=dict(TRUSS_ARC["arc_length"], max_steps=3))
    doc = tmp_path / "stop.json"
    doc.write_text(json.dumps(truss(path)), encoding="utf-8")
    code, _out, err = _cli("run", doc, "--out", tmp_path / "out", "--quiet")
    assert code == 2
    assert "physics.frame.path.arc_length: the path stopped at load factor" in err
    assert "max_steps (3) reached before the stop condition" in err
    summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert summary["complete"] is False and summary["stopped"]["target"]["condition"] == "stop_displacement"
    assert summary["state_count"] == 4


# ------------------------------------------------------------------------------------------- L13

PERFECT = {"control": "arc_length", "arc_length": {"initial": "0.00001 m", "maximum": "0.00004 m", "max_steps": 200,
                                                   "stop_load_factor": 100}}
IMPERFECT = {"control": "arc_length", "arc_length": {"initial": "0.00001 m", "maximum": "0.05 m", "max_steps": 300,
                                                     "stop_displacement": {"node": "top", "component": "ux",
                                                                           "value": "0.4 m"}}}


@pytest.fixture(scope="module")
def columns():
    return run(Document.from_dict(cases.column(PERFECT)), verbose=False), \
        run(Document.from_dict(cases.column(IMPERFECT, sideways=1.0)), verbose=False)


def test_l13_the_perfect_column_lists_a_bifurcation_and_says_so(columns):
    perfect, _ = columns
    engine, _ = engine_call(perfect)
    assert_bit_identical(perfect, engine)
    s = perfect.summary()
    assert s["critical_points"][0]["kind"] == "bifurcation"
    note = next(n for n in s["notes"] if n["topic"] == "bifurcation")
    assert "a perfect straight column stays straight here" in note["en"]
    assert "small sideways load" in note["en"] and "buckled path" in note["en"]
    assert "곧게 남습니다" in note["ko"] and "작은 옆 하중" in note["ko"] and "좌굴한 경로" in note["ko"]
    top = perfect.model.node_index["top"]
    assert np.max(np.abs(perfect.solved.displacement[:, top, :2])) <= 1e-12 * 2.0      # it stays straight


def test_l13_a_sideways_load_shows_the_buckled_path(columns):
    perfect, imperfect = columns
    critical = perfect.summary()["critical_points"][0]["load_factor"]["value"]
    engine, _ = engine_call(imperfect)
    assert_bit_identical(imperfect, engine)
    top = imperfect.model.node_index["top"]
    lam = imperfect.solved.load_factor
    ux = imperfect.solved.displacement[:, top, 0]
    assert np.all(np.diff(ux) > 0)                                  # the lateral displacement grows
    past = np.flatnonzero(lam > critical)
    assert len(past) and ux[past[0]] > 0.1 * 2.0                    # past the critical load, sideways by > L/10
    assert ux[-1] >= 0.4 and lam[-1] > critical
    assert imperfect.summary()["complete"] is True


# ------------------------------------------------------------------------------------------- the engine's refusals

def test_a_mechanism_is_refused_before_the_path_starts():
    """The engine's mechanism test (solve_frame_3d's) before the path: a refusal of the document, no partial."""
    doc = truss(TRUSS_ARC)
    doc["physics"]["frame"]["held"]["apex"] = ["ux"]          # the apex is free out of the plane of the bars
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    assert err.value.code == "E-CONTRACT" and getattr(err.value, "partial", None) is None
    assert "the frame is a mechanism or not supported enough" in str(err.value)
    assert "(apex)" in str(err.value)


@pytest.mark.parametrize("parts,warned", [(2, True), (16, False)])
def test_a_coarse_compressed_member_warns(parts, warned):
    from galerkin.frame3d import BUCKLING_ELEMENTS_PER_MEMBER
    path = {"control": "load", "load_factors": {"values": [10.0]}}
    result = run(Document.from_dict(cases.column(path, parts=parts)), verbose=False)
    found = [d for d in result.doc.diagnostics if d.code == "W-COARSE-COMPRESSED-MEMBER"]
    assert bool(found) is warned and (parts < BUCKLING_ELEMENTS_PER_MEMBER) is warned
    if warned:
        assert found[0].path == "geometry.frame.members.column"
        assert f"split into {parts} elements" in found[0].message


def test_a_column_drawn_as_several_members_counts_its_whole_run():
    """The example's legs are 20 document members of one element each, in straight runs: no warning."""
    doc = cases.lee(path={"control": "load", "load_factors": {"values": [0.5]}})
    result = run(Document.from_dict(doc), verbose=False)
    assert not [d for d in result.doc.diagnostics if d.code == "W-COARSE-COMPRESSED-MEMBER"]
