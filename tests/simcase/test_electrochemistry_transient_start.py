# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The first step of a transient electrochemistry run is solved once more from the steady start when it stops
(registered 2026-12-23, T1-T4 and the approval additions). The potentials are algebraic (no double-layer capacitance),
so the Newton start of a step decides only whether Newton reaches it; the concentrations keep their initial state.

The full gate (every transient call of the electrochemistry tests and the shipped examples, before and after) is in the
results; these tests keep a representative set."""
from __future__ import annotations

import json

import numpy as np
import pytest

import galerkin.electrochemistry as ec
from simcase import Document, DocumentError, run
from test_electrochemistry_solid_start import EXAMPLE, cell, engine

TIMES = [0, 0.25, 0.5, 0.75]


def transient(u_left, u_right, v_left, v_right, depleted=False):
    doc = cell(u_left, u_right, v_left, v_right, steady=False)
    doc["study"]["time"]["values"] = TIMES
    if depleted:      # the reacting species at 1e-3 of the bulk, i0 proportional to it: strongly nonlinear kinetics
        next(iter(doc["physics"].values()))["initial_concentration"] = {"M": "0.1 mol/m^3", "A": "0.2 mol/m^3"}
    return doc


def faradaic(state):
    return {k: float(v) for k, v in state.faradaic_current_per_depth.items()}


# ---- T1: a run that converges is untouched ------------------------------------------------------------------

@pytest.mark.parametrize("doc", [json.loads(EXAMPLE.read_text(encoding="utf-8")), transient("0.1 V", "1 V", "0 V", "0.7 V")],
                         ids=["shipped porous transient", "U 1 V (converges from 0 V)"])
def test_t1_a_run_that_converges_is_bit_identical_and_not_restarted(doc, monkeypatch):
    call = engine(doc)
    new = call()
    with monkeypatch.context() as m:                 # the start before this piece: no restart can happen
        m.setattr(ec, "_SOLID_START", "zero")
        old = call()
    assert new.first_step_restarted is False
    for x, y in zip(old.states, new.states):
        assert (x.iteration_count, x.relative_residual) == (y.iteration_count, y.relative_residual)
        for k in ("electric_potential", "electrode_potential"):
            assert np.array_equal(np.asarray(getattr(x, k)), np.asarray(getattr(y, k)), equal_nan=True), k
        for name in x.concentration:
            assert np.array_equal(np.asarray(x.concentration[name]), np.asarray(y.concentration[name])), name


# ---- T2: the far cells converge, restarted, with the shifted document's answer ------------------------------

FAR = {"U 2 V": ("2 V", "1.7 V"), "U 3 V": ("3 V", "2.7 V"), "U 3.9 V": ("3.9 V", "3.6 V")}


@pytest.mark.parametrize("case", sorted(FAR))
def test_t2_a_far_cell_converges_restarted_with_the_shifted_currents(case):
    """From 0 V these stopped (2 V: Newton did not reach 1e-10 in 50 iterations; 3 and 3.9 V: a singular factorisation)."""
    u_right, v_right = FAR[case]
    far = run(Document.from_dict(transient("0.1 V", u_right, "0 V", v_right)), verbose=False)
    shifted = run(Document.from_dict(transient("0 V", "0 V", "-0.1 V", "-0.3 V")), verbose=False)
    assert far.solved.first_step_restarted is True and far.summary()["first_step_restarted"] is True
    assert [d.code for d in far.doc.diagnostics].count("I-FIRST-STEP-RESTARTED") == 1
    assert shifted.solved.first_step_restarted is False
    for k, (x, y) in enumerate(zip(far.solved.states[1:], shifted.solved.states[1:]), 1):
        a, b = faradaic(x), faradaic(y)
        for region, value in b.items():
            assert abs(a[region] - value) <= 1e-9 * abs(value), (case, k, region, a[region], value)
    for step in far.summary()["steps"]:
        assert step["relative_charge_balance"]["value"] <= 1e-9, step["relative_charge_balance"]


def first_steps(doc, offsets, monkeypatch):
    """The first state of ``doc`` solved from the restart with each porous solid start moved by ``offset`` V (the
    first attempt, from 0 V, stops for these cells): one result per offset."""
    original = ec._solid_start
    out = []
    for offset in offsets:
        def moved(asm, geo, u0, dirichlet, offset=offset):
            original(asm, geo, u0, dirichlet)
            if asm.solid is not None:
                u0[asm.solid * asm.N + asm.solid_nodes] += offset
        monkeypatch.setattr(ec, "_solid_start", moved)
        result = engine(doc)()
        assert result.first_step_restarted is True, offset
        out.append(result.states[1])
    monkeypatch.setattr(ec, "_solid_start", original)
    return out


@pytest.mark.parametrize("depleted", [False, True], ids=["far cell", "depleted, i0 proportional to c"])
def test_t2_the_first_step_has_one_answer_from_every_start_that_converges(depleted, monkeypatch):
    """Added at approval: the start does not choose the answer only where the step's solution is unique. The first
    step of the 0.1 / 3.9 V cell, from the restart and from solid starts moved by -0.2 and +0.2 V, and the shifted
    document's first step mapped back (its solids U higher), give one answer to 1e-9."""
    doc = transient("0.1 V", "3.9 V", "0 V", "3.6 V", depleted)
    states = first_steps(doc, (0.0, -0.2, 0.2), monkeypatch)
    shifted = engine(transient("0 V", "0 V", "-0.1 V", "-0.3 V", depleted))().states[1]
    reference = states[0]
    phi = np.asarray(reference.electric_potential)
    scale = float(np.max(np.abs(phi)))
    for other in (*states[1:], shifted):
        assert np.max(np.abs(np.asarray(other.electric_potential) - phi)) <= 1e-9 * scale
        for region, value in faradaic(reference).items():
            assert abs(faradaic(other)[region] - value) <= 1e-9 * abs(value), region
        for name, c in reference.concentration.items():
            c = np.asarray(c)
            assert np.max(np.abs(np.asarray(other.concentration[name]) - c)) <= 1e-9 * float(np.max(np.abs(c))), name
    solid = np.asarray(reference.electrode_potential)
    for other in states[1:]:
        assert np.nanmax(np.abs(np.asarray(other.electrode_potential) - solid)) <= 1e-9 * float(np.nanmax(np.abs(solid)))


# ---- T3: a stop the start cannot cure stays refused, with the restart named ---------------------------------

def test_t3_a_first_step_that_stops_from_both_starts_is_refused_naming_the_restart(monkeypatch):
    monkeypatch.setattr(ec, "NEWTON_MAX_ITERATIONS", 1)          # a private limit no start can meet
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(transient("0.1 V", "3.9 V", "0 V", "3.6 V")), verbose=False)
    e = caught.value
    assert e.code == "E-SOLVE-STOPPED", (e.code, str(e))
    assert "The first step stopped from the initial state (each porous solid at 0 V: Factor is exactly singular)" in str(e), str(e)
    assert (" and again from the zero-overpotential start (each porous solid at its collector's potential, or else U "
            "plus the electrolyte's start)") in str(e), str(e)
    assert "lower its collector potential" not in str(e)          # the far-start shift does not apply after a restart


def test_t3_a_run_without_porous_electrodes_is_not_restarted(monkeypatch):
    """No porous solid: the restart would be the same start, so a stop is raised at once (as before)."""
    calls = []
    original = ec._Solver.solve

    def counted(self, u0, prev=None, dt=None):
        calls.append(dt)
        return original(self, u0, prev, dt)
    monkeypatch.setattr(ec._Solver, "solve", counted)
    monkeypatch.setattr(ec, "NEWTON_MAX_ITERATIONS", 0)
    doc = json.loads((EXAMPLE.parent / "electrochemistry_binary_layer.json").read_text(encoding="utf-8"))
    doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 0.25]}}     # kinetic electrodes only
    entry = next(iter(doc["physics"].values()))
    entry["initial_concentration"] = dict(next(iter(entry["bulk"].values()))["concentration"])
    with pytest.raises(DocumentError):
        run(Document.from_dict(doc), verbose=False)
    assert len(calls) == 1


# ---- post hoc: the first attempt stops with a named reason, and prints no numpy warning ------------------------

@pytest.mark.filterwarnings("error::RuntimeWarning")
def test_the_stopped_first_attempt_names_its_reason_and_prints_no_numpy_warning():
    """The 2 V cell's first attempt printed numpy's "invalid value encountered in at": line-search trials took the
    overpotential so far that the Butler-Volmer exponential overflowed and the residual summed inf and nan. The engine
    now checks a trial's kinetics before assembling it and rejects it (the step is halved, as for its non-finite merit
    before); the attempt's stop names the last such trial, and the restart's note states it. With RuntimeWarning raised
    as an error the run converges."""
    result = run(Document.from_dict(transient("0.1 V", "2 V", "0 V", "1.7 V")), verbose=False)
    assert result.solved.first_step_restarted is True
    why = result.solved.first_attempt
    # the attempt runs its 50 iterations as before (its trials outside the finite kinetics are rejected, not
    # assembled), and the stop names the last such trial
    assert why.startswith("Newton did not reach 1e-10 in 50 iterations") and "; a trial at iteration " in why
    assert "took the overpotential of porous electrode " in why and "where the Butler-Volmer exponent alpha f eta = " in why
    assert why.endswith("the step left the physical range")
    (note,) = [d for d in result.doc.diagnostics if d.code == "I-FIRST-STEP-RESTARTED"]
    assert why in str(note.message)


@pytest.mark.filterwarnings("error::RuntimeWarning")
def test_the_shipped_transient_example_prints_no_numpy_warning():
    result = run(Document.from_dict(json.loads(EXAMPLE.read_text(encoding="utf-8"))), verbose=False)
    assert result.solved.first_step_restarted is False and result.solved.first_attempt == ""


# ---- post hoc: an out-of-range trial is rejected, as a non-finite merit was; it does not stop the solve -------

@pytest.mark.filterwarnings("error::RuntimeWarning")
def test_an_out_of_range_full_step_is_backtracked_and_the_solve_converges(monkeypatch):
    """A trial outside the finite kinetics is not assembled; the line search halves the step as it did for its
    non-finite merit. Here the first full Newton step is taken as out of range: the halved step is taken, and the
    steady cell converges (raising at the first such trial would have stopped it)."""
    rejected = []
    original = ec._Assembler.out_of_range

    def first_full_step_outside(self, u):
        if not rejected:
            rejected.append(True)
            return "took the overpotential of porous electrode 'electrode' to 1000 V (a test)"
        return original(self, u)
    monkeypatch.setattr(ec._Assembler, "out_of_range", first_full_step_outside)
    r = engine(cell("0.1 V", "3.9 V", "0 V", "3.6 V"))()
    assert rejected and r.relative_residual <= ec.NEWTON_TOLERANCE


@pytest.mark.filterwarnings("error::RuntimeWarning")
def test_with_best_set_an_out_of_range_trial_returns_best_and_does_not_raise(monkeypatch):
    """Once an iterate is within NEWTON_TOLERANCE (best), a line search whose every trial is out of range returns
    best, as the exhausted line search always did, instead of raising."""
    within, rejected = [], []
    measure, original = ec._Solver.measure, ec._Assembler.out_of_range

    def watched(self, R, sc):
        rel, merit = measure(self, R, sc)
        if rel <= ec.NEWTON_TOLERANCE:
            within.append(rel)
        return rel, merit

    def outside_once_within(self, u):
        if within:
            rejected.append(True)
            return "took the overpotential of porous electrode 'electrode' to 1000 V (a test)"
        return original(self, u)
    monkeypatch.setattr(ec, "NEWTON_TARGET", 0.0)            # keep iterating past the acceptance level
    monkeypatch.setattr(ec._Solver, "measure", watched)
    monkeypatch.setattr(ec._Assembler, "out_of_range", outside_once_within)
    r = engine(cell("0.1 V", "3.9 V", "0 V", "3.6 V"))()
    assert rejected and r.relative_residual == min(within)


@pytest.mark.filterwarnings("error::RuntimeWarning")
def test_a_line_search_that_ends_out_of_range_names_the_reason(monkeypatch):
    """With every trial out of range and no iterate within the tolerance, the line search ends and says why."""
    monkeypatch.setattr(ec._Assembler, "out_of_range",
                        lambda self, u: "took the overpotential of porous electrode 'electrode' to 1000 V (a test)")
    with pytest.raises(ec.ElectrochemistryConvergenceError) as caught:
        engine(cell("0.1 V", "3.9 V", "0 V", "3.6 V"))()
    assert str(caught.value).startswith("line search found no decrease of the residual (iteration 0")
    assert str(caught.value).endswith("; the last trial at iteration 1 took the overpotential of porous electrode "
                                      "'electrode' to 1000 V (a test): the step left the physical range")
