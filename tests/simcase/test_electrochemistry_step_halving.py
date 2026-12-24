# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A transient run's first step is checked against the same interval in two half steps (registered 2026-12-23), where
the step was restarted or a species fell below its start by more than half of it.

A backward-Euler step of kinetics whose product speeds up its own reaction can have more than one solution, and a
second solution of the full step is in general not reproduced by the halves. A disagreement in an electrode's current
(opposite signs, or a factor of two) refuses a restarted step and warns otherwise. The halves only judge: the run keeps
the full step's states. Every step size of the registered cell is measured in the results; these tests keep a
representative set."""
from __future__ import annotations

import copy
import json
import warnings

import numpy as np
import pytest

import galerkin.electrochemistry as ec
from simcase import Document, DocumentError, run
from test_electrochemistry_solid_start import EXAMPLE, engine
from test_electrochemistry_start_review import accelerating
from test_electrochemistry_transient_start import transient

#: the kind's next step for a step that does not resolve the current (amendment 1, (c))
SMALLER_STEPS = ("Next step: take smaller steps throughout the study, or refine the steps where the current changes (a "
                 "small first step alone does not help when the next step is long)")
#: the engine's words after the bracket of a judged step that is not refused
TAIL = ("the step does not resolve the current; it may be too coarse, or have more than one solution; take smaller "
        "steps throughout, or refine the steps where the current changes")
pytestmark = pytest.mark.filterwarnings("error::RuntimeWarning")


def test_an_ordinary_first_step_that_its_halves_do_not_reproduce_warns_and_keeps_its_states(monkeypatch):
    """One 5 s step with the collector 0.4 V below U converges from 0 V to an anodic current (+0.002087 A/m) at a
    cathodic collector, with P falling from 1 to -0.008 mol/m^3 (judged: more than half of its start). The two 2.5 s
    halves give -0.1069 A/m: opposite signs. It warns, W-STEP-HALVES-DISAGREE at the electrode, and the states are
    the same as without the check."""
    doc = accelerating(0.0, collector=-0.4, total=5.0)
    with pytest.warns(UserWarning, match=r"the step to t = 5 s and the same interval in two half steps disagree at "
                                         r"'electrode' \(0\.002087 against -0\.1069 A/m\): the step does not resolve "
                                         r"the current; it may be too coarse, or have more than one solution; take "
                                         r"smaller steps throughout, or refine the steps where the current changes"):
        result = run(Document.from_dict(doc), verbose=False)
    assert result.solved.first_step_halved is True and result.solved.first_step_restarted is False
    assert result.solved.halved_steps == (1,)
    (found,) = [d for d in result.doc.diagnostics if d.code == "W-STEP-HALVES-DISAGREE"]
    assert found.path.endswith(".porous_electrodes.electrode")
    monkeypatch.setattr(ec, "_judge_halves", lambda *a, **k: "")
    plain = engine(doc)()
    for a, b in zip(result.solved.states, plain.states):
        for name in a.concentration:
            assert np.array_equal(np.asarray(a.concentration[name]), np.asarray(b.concentration[name]))
        assert np.array_equal(np.asarray(a.electric_potential), np.asarray(b.electric_potential))


def test_a_restarted_first_step_that_its_halves_do_not_reproduce_is_refused():
    """One 10 s step at the same collector: the restart converges to +0.00109 A/m; the halves give +0.0001115 A/m,
    a factor of ten apart. Refused; the words do not assert a second solution, and the next step is smaller steps
    throughout, not a smaller first step alone (amendment 1, A3)."""
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(accelerating(0.0, collector=-0.4, total=10.0)), verbose=False)
    e = caught.value
    assert e.code == "E-SOLVE-STOPPED", (e.code, str(e))
    assert ("the restarted first step and the same interval in two half steps disagree at 'electrode' (0.00109 "
            "against 0.0001115 A/m): the step does not resolve the current; it may be too coarse, or have more than one "
            "solution") in str(e), str(e)
    assert ("converged to a state that the same interval in two half steps does not reproduce (the step is too "
            "coarse, or has more than one solution), which is refused") in str(e), str(e)
    assert str(e).endswith(SMALLER_STEPS), str(e)
    assert "closer to 0" not in str(e) and "the restart may have found another one" not in str(e), str(e)


@pytest.mark.parametrize("depleted", [False, True], ids=["far cell", "depleted, i0 proportional to c"])
def test_a_restarted_state_with_one_answer_is_halved_and_silent(depleted):
    """The far cell at 0.1 / 3.9 V and its depleted form are restarted, so their first step is judged; their halves
    agree, and nothing is said."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = engine(transient("0.1 V", "3.9 V", "0 V", "3.6 V", depleted))()
    assert result.first_step_restarted is True and result.first_step_halved is True
    assert not any("half steps" in w for s in result.states for w in s.warnings)


def test_an_ordinary_run_judges_its_first_step_at_two_extra_solves(monkeypatch):
    """The shipped porous transient example: not restarted and no large fall. Its first step is judged (the first step
    always is, since the step-doubling estimate of 2026-12-24): two half steps, two extra solves; no later step."""
    calls = []
    original = ec._Solver.solve

    def counted(self, u0, prev=None, dt=None):
        calls.append(dt)
        return original(self, u0, prev, dt)
    monkeypatch.setattr(ec._Solver, "solve", counted)
    result = engine(json.loads(EXAMPLE.read_text(encoding="utf-8")))()
    assert result.first_step_halved is True and len(calls) == len(result.states) - 1 + 2
    assert result.halved_steps == (1,)


# ---- amendment 1 (from review 2): the floor, later steps, the words, strict and accept, a set current -----------
# Every case below was built as measured before the amendment (results, "Review 2"); their numbers are post hoc with
# respect to those measurements and fixed by the amendment.

def halves_said(states):
    return [w for s in states for w in s.warnings if "half steps" in w]


def open_circuit(u, dt, low):
    """The shipped porous transient cell without a collector (the solid floats), U = ``u`` V, the left bulk lowered to
    M ``low`` and A 2 ``low`` mol/m^3 from an initial M 100 and A 200 mol/m^3, one step of ``dt`` s."""
    doc = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    p = doc["physics"]["cell"]
    del p["prescribed_electrode_potential"]
    p["porous_electrodes"]["electrode"]["reaction"]["equilibrium_potential"] = f"{u} V"
    p["bulk"]["left"]["concentration"] = {"M": f"{low} mol/m^3", "A": f"{2 * low} mol/m^3"}
    doc["study"]["time"]["values"] = [0, dt]
    return doc


@pytest.mark.parametrize("low", [10, 1], ids=["bulk 100 to 10", "bulk 100 to 1"])
def test_a1_an_open_circuit_electrode_is_silent_on_every_step_and_level(low):
    """A1. The floating electrode's net faradaic current is zero by charge balance; before the amendment its round-off
    (at most 1.6e-15 of i0 a A) gave 8 warnings and 3 refusals on this grid. It is compared by its mean solid
    potential now (at most 12.4 mV apart, against ln 2/(alpha f) = 35.6 mV): every run returns, and none says
    anything about half steps."""
    for u in (0, 0.5, 1, 3.9):
        for dt in (1, 10, 100, 1000):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                result = run(Document.from_dict(open_circuit(u, dt, low)), verbose=False)
            assert not [d for d in result.doc.diagnostics if d.code == "W-STEP-HALVES-DISAGREE"], (u, dt)
            assert not halves_said(result.solved.states), (u, dt)
            assert not [d for d in result.doc.diagnostics if d.code == "W-STEP-ERROR-ESTIMATE"], (u, dt)
            assert result.solved.first_step_halved is True, (u, dt)       # the first step is always judged


def test_a1b_the_floor_of_the_electrode_scale_hides_round_off_and_keeps_a_genuine_current():
    """A1b. At E = i0 a A = 1.2e-3 A/m: the measured open-circuit round-off (2.49e-19 against -1.08e-18 A/m) and the
    equilibrium cell's round-off with one sign flipped (2.06e-17 against -2.06e-17 A/m; synthetic) are under the floor
    of 1e-9 E; the restarted 100 s step's currents (0.000149 against 4.146e-5 A/m) are a disagreement."""
    E = 1.2e-3
    assert ec.HALVING_FLOOR == 1e-9
    for a, b in ((2.49e-19, -1.08e-18), (2.06e-17, -2.06e-17)):
        assert not ec._currents_disagree(a, b, max(abs(a), abs(b)), E), (a, b)
    assert ec._currents_disagree(0.000149, 4.146e-5, 0.000149, E)


def test_a1c_an_equilibrium_cell_far_from_0_volts_is_judged_and_silent():
    """A1c. The shipped cell with its collector at U = 3.9 V: the first step is restarted, so judged; its currents are
    round-off (2.06e-17 A/m, 1.7e-14 E), under the floor."""
    for dt in (1, 10, 100):
        doc = json.loads(EXAMPLE.read_text(encoding="utf-8"))
        p = doc["physics"]["cell"]
        p["porous_electrodes"]["electrode"]["reaction"]["equilibrium_potential"] = "3.9 V"
        p["prescribed_electrode_potential"] = {"right": "3.9 V"}
        doc["study"]["time"]["values"] = [0, dt]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            result = run(Document.from_dict(doc), verbose=False)
        assert result.solved.first_step_restarted is True and result.solved.halved_steps == (1,), dt
        assert not halves_said(result.solved.states), dt
        assert not [d for d in result.doc.diagnostics if d.code == "W-STEP-HALVES-DISAGREE"], dt


#: [0, 0.001, T]: the step-2 full and half currents measured before the amendment (T = 1: the halves stop)
LATER = {1: None, 2: (0.005052, 0.0002257), 5: (0.002101, 0.0001537), 10: (0.001097, 0.0001115),
         20: (0.0005819, 7.994e-05), 50: (0.0002611, 5.253e-05)}


@pytest.mark.parametrize("T", list(LATER), ids=[f"T {t} s" for t in LATER])
def test_a2_a_long_step_after_a_short_first_step_is_judged_and_warns(T, monkeypatch):
    """A2. The accelerating cell at U - 0.4 V over [0, 0.001, T]: the 1 ms first step is not judged, and step 2
    converged to the anodic state with no halving word before. Step 2 is longer than twice the first, so it is judged
    now: it warns in state 2 and as W-STEP-HALVES-DISAGREE at the electrode, and the states are those of the run
    without the check."""
    doc = accelerating(0.0, collector=-0.4, total=1.0)
    doc["study"]["time"]["values"] = [0, 0.001, T]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        result = run(Document.from_dict(doc), verbose=False)
    solved = result.solved
    pair = LATER[T]
    bracket = (": the half steps did not converge" if pair is None
               else f" ({pair[0]:.4g} against {pair[1]:.4g} A/m)")
    words = f"the step to t = {T:g} s and the same interval in two half steps disagree at 'electrode'{bracket}: {TAIL}"
    assert solved.halved_steps == (1, 2) and solved.first_step_halved is True      # the first step always
    assert halves_said(solved.states) == [words] and words in solved.states[2].warnings
    (found,) = [d for d in result.doc.diagnostics if d.code == "W-STEP-HALVES-DISAGREE"]
    assert found.path == "physics.cell.porous_electrodes.electrode" and found.message.startswith(words), found
    assert found.message.endswith(" (1 judged steps disagree)"), found.message
    monkeypatch.setattr(ec, "_judge_halves", lambda *a, **k: "")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        plain = engine(doc)()
    for a, b in zip(solved.states, plain.states, strict=True):
        for name in a.concentration:
            assert np.array_equal(np.asarray(a.concentration[name]), np.asarray(b.concentration[name]))
        assert np.array_equal(np.asarray(a.electric_potential), np.asarray(b.electric_potential))
        assert np.array_equal(np.asarray(a.electrode_potential), np.asarray(b.electrode_potential), equal_nan=True)


def test_a4_strict_exits_3_for_the_halving_warning_and_accept_takes_each_code(tmp_path, capsys):
    """A4. The single 5 s step warns W-STEP-HALVES-DISAGREE and W-NEGATIVE-CONCENTRATION (P to -0.0084). ``run
    --strict`` exits 3 with the results written, 0 without --strict; accepting one code still exits 3 for the other,
    and accepting both exits 0 (with W-LAYER-UNRESOLVED, which the step also raises, accepted too), each
    diagnostic carrying its reason."""
    from simcase.cli import main
    doc = accelerating(0.0, collector=-0.4, total=5.0)
    cases = (("strict", ["--strict"], {}, 3), ("plain", [], {}, 0),
             ("halves", ["--strict"], {"W-STEP-HALVES-DISAGREE": "reviewed"}, 3),
             ("negative", ["--strict"], {"W-NEGATIVE-CONCENTRATION": "reviewed too"}, 3),
             ("both", ["--strict"], {"W-STEP-HALVES-DISAGREE": "reviewed", "W-NEGATIVE-CONCENTRATION": "reviewed too",
                                     "W-LAYER-UNRESOLVED": "and the layer"}, 0))
    for out, flags, accept, code in cases:
        data = copy.deepcopy(doc)
        if accept:
            data["physics"]["cell"]["accept"] = accept
        path = tmp_path / f"{out}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            assert main(["run", *flags, str(path), "-o", str(tmp_path / out)]) == code, out
        err = capsys.readouterr().err
        summary = json.loads((tmp_path / out / "summary.json").read_text(encoding="utf-8"))
        seen = {d["code"]: d for d in summary["diagnostics"]
                if d["code"] in ("W-STEP-HALVES-DISAGREE", "W-NEGATIVE-CONCENTRATION")}
        assert set(seen) == {"W-STEP-HALVES-DISAGREE", "W-NEGATIVE-CONCENTRATION"}, out
        assert seen["W-STEP-HALVES-DISAGREE"]["path"] == "physics.cell.porous_electrodes.electrode"
        # the 5 s step is also too short for the 0.05 mm cells of the porous electrode (W-LAYER-UNRESOLVED, its own
        # acceptance)
        assert any(d["code"] == "W-LAYER-UNRESOLVED" and d["path"] == "physics.cell.porous_electrodes.electrode"
                   for d in summary["diagnostics"]), out
        for c, d in seen.items():
            assert d["acknowledged"] == accept.get(c), (out, c)
        if code == 3:
            late = {c for c in seen if c not in accept}
            assert all(c in err for c in late), (out, err)


def thin_layer(u, eta, times):
    """Post hoc (review 2): the shipped cell with a supporting electrolyte, the species M only and no bulk (closed),
    the electrolyte grounded at the left, kappa 1 S/m, the collector eta below U: M is used up by the reaction alone
    and the current decays, with a unique, merely coarse backward-Euler step."""
    doc = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    p = doc["physics"]["cell"]
    p["transport"] = "supporting-electrolyte"
    p["species"] = {"M": p["species"]["M"]}
    del p["eliminated_species"], p["bulk"]
    p["prescribed_electric_potential"] = {"left": "0 V"}
    doc["materials"]["electrolyte"] = {"electrical_conductivity": "1 S/m"}
    p["initial_concentration"] = {"M": "100 mol/m^3"}
    p["porous_electrodes"]["electrode"]["reaction"]["equilibrium_potential"] = f"{u} V"
    p["prescribed_electrode_potential"] = {"right": f"{u - eta} V"}
    doc["study"]["time"]["values"] = [float(t) for t in times]
    return doc


def test_a5_a_coarse_unique_step_is_named_as_possibly_coarse():
    """A5. One 100 s step at eta = 0.3 V: restarted at U = 3.9 V and refused, at U = 0 V warned, both with words that
    do not assert a second solution (-0.01238 against -0.005777 A/m). 64 steps of 1.5625 s at 3.9 V say nothing and
    agree with the same run at 0 V to 1e-6 (measured with the check off: -0.002955 A/m)."""
    with pytest.raises(ec.ElectrochemistryConvergenceError) as caught:
        engine(thin_layer(3.9, 0.3, [0, 100]))()
    e = caught.value
    assert e.reason == "step-halving" and e.first_step_restarted is True
    assert "may be too coarse, or have more than one solution" in str(e), str(e)
    assert "the restart may have found another one" not in str(e), str(e)
    with pytest.warns(UserWarning, match="may be too coarse, or have more than one solution"):
        near = engine(thin_layer(0.0, 0.3, [0, 100]))()
    assert halves_said(near.states) == [f"the step to t = 100 s and the same interval in two half steps disagree at "
                                        f"'electrode' (-0.01238 against -0.005777 A/m): {TAIL}"]
    times = [100 * i / 64 for i in range(65)]
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        far = engine(thin_layer(3.9, 0.3, times))()
        ref = engine(thin_layer(0.0, 0.3, times))()
    assert far.first_step_restarted is True and not halves_said(far.states)
    a = float(far.states[-1].faradaic_current_per_depth["electrode"])
    b = float(ref.states[-1].faradaic_current_per_depth["electrode"])
    assert abs(a - b) <= 1e-6 * abs(b) and abs(b - (-0.002955)) < 5e-7, (a, b)


def set_current(times, current):
    """Post hoc (review 2): the accelerating cell without a collector, with a uniform solid current source of
    ``current`` A/m in the porous electrode (0.6 by 0.2 mm, x > 0.4 mm); the faradaic current is set by the source."""
    from test_electrochemistry_solid_start import common, kind
    doc = accelerating(0.0, collector=-0.4, total=1.0)
    del doc["physics"]["cell"]["prescribed_electrode_potential"]
    doc["study"]["time"]["values"] = [float(t) for t in times]
    d = Document.from_dict(doc)
    d.validate()
    mesh, region_materials, _seconds = common.mesh(d)
    function, kwargs = kind.solver_arguments(d, mesh, region_materials)
    density = current / (0.6e-3 * 0.2e-3)
    kwargs["current_source_density"] = {"electrode": lambda x: np.where(np.asarray(x)[..., 0] > 0.4e-3, density, 0.0)}
    return getattr(ec, function)(mesh, **kwargs)


def test_a6_a_set_current_is_judged_by_its_mean_solid_potential():
    """A6. With the current set, the full step and its halves have the same faradaic current; their mean solid
    potentials are 63.2 and 41.5 mV apart over one 10 s step (ln 2/(alpha f) = 35.6 mV): warned in the solid-potential
    words. -0.02 A/m over 200 log-spaced steps to 10 s says nothing about half steps."""
    for current, (a, b) in ((-0.06, (-0.2704, -0.2072)), (-0.02, (-0.1002, -0.05872))):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            result = set_current([0, 10], current)
        assert halves_said(result.states) == [
            f"the step to t = 10 s and the same interval in two half steps disagree at 'electrode' (mean solid "
            f"potential {a:.4g} against {b:.4g} V): {TAIL}"], current
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        fine = set_current([0, *np.logspace(-3, 1, 200)], -0.02)
    assert len(fine.halved_steps) > 0 and not halves_said(fine.states), fine.halved_steps


def test_a_later_step_is_judged_against_the_last_judged_step_not_the_first():
    """Post hoc, for the rule of (b): a later step is judged when it is longer than twice the reference step, which is
    the first step and then each judged step; exact doubling is not judged. On the shipped cell (no disagreement)."""
    doc = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    for times, judged in (([0, 0.25, 1, 1.75, 2.5], (1, 2)), ([0, 0.25, 0.75], (1,)),
                          ([0, 0.25, 1, 3.5], (1, 2, 3))):
        doc["study"]["time"]["values"] = times
        result = engine(doc)()
        assert result.halved_steps == judged and not halves_said(result.states), times


def test_h3_the_halves_of_later_steps_cost_little_on_400_log_spaced_steps(monkeypatch):
    """H3, the cost bound of (b) on the accelerating cell at U - 0.4 V with 400 log-spaced steps from 1e-3 to 10 s: at
    most 10 later steps judged, and their halves take at most 10 % of the run's time. Measured: 7 steps (195 to 381,
    from t = 0.088 s), 0.85 s of 25.2 s (3.4 %). With the reference step never updated after a judged step (injection
    12), far more steps are judged and the bound fails. On the slow list (about 25 s)."""
    import time
    timed, original = [], ec._judge_halves

    def judge(*args, **kwargs):
        start = time.perf_counter()
        try:
            return original(*args, **kwargs)
        finally:
            timed.append((args[-1], time.perf_counter() - start))  # is_first, the halves' time
    monkeypatch.setattr(ec, "_judge_halves", judge)
    doc = accelerating(0.0, collector=-0.4, total=1.0)
    doc["study"]["time"]["values"] = [0, *np.logspace(-3, 1, 400)]
    start = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        result = engine(doc)()
    run_time = time.perf_counter() - start
    later = [seconds for is_first, seconds in timed if not is_first]
    assert len(result.states) == 401 and len(later) == len([k for k in result.halved_steps if k > 1])
    assert len(later) <= 10, result.halved_steps
    assert sum(later) <= 0.10 * run_time, (sum(later), run_time, result.halved_steps)


def test_the_summary_gives_why_the_first_attempt_stopped_and_whether_the_step_was_halved():
    """The far cell is restarted (its first attempt: an exactly singular factorisation) and halved; the shipped porous
    transient is not restarted, and its first step is halved too (the first step always is). The summary gives the
    engine's words and flag as they are."""
    far = run(Document.from_dict(transient("0.1 V", "3.9 V", "0 V", "3.6 V")), verbose=False)
    s = far.summary()
    assert (s["first_step_restarted"], s["first_attempt"], s["first_step_halved"]) == (
        True, far.solved.first_attempt, True)
    assert s["first_attempt"] == "Factor is exactly singular"
    plain = run(Document.from_dict(json.loads(EXAMPLE.read_text(encoding="utf-8"))), verbose=False).summary()
    assert (plain["first_step_restarted"], plain["first_attempt"], plain["first_step_halved"]) == (False, "", True)


def test_the_summary_lists_the_judged_steps():
    """The A2 case [0, 0.001, 10 s] judges steps 1 and 2; the shipped porous transient judges its first step only (the
    first step always is). The summary's halved_steps is the engine's tuple as a list of ints."""
    doc = accelerating(0.0, collector=-0.4, total=1.0)
    doc["study"]["time"]["values"] = [0, 0.001, 10.0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        a2 = run(Document.from_dict(doc), verbose=False)
    s = a2.summary()
    assert s["halved_steps"] == [1, 2] and s["first_step_halved"] is True
    assert all(type(k) is int for k in s["halved_steps"]) and tuple(s["halved_steps"]) == a2.solved.halved_steps
    plain = run(Document.from_dict(json.loads(EXAMPLE.read_text(encoding="utf-8"))), verbose=False).summary()
    assert plain["halved_steps"] == [1]
