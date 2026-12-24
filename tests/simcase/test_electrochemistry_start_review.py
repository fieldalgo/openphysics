# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Review of the zero-overpotential start (registered 2026-12-23, amendment 1 with its approved changes).

- A backward-Euler step may have more than one solution. A restarted first step that reaches a clearly negative
  concentration is refused; an ordinary step that does warns.
- A common shift of every potential keeps the answer: where no electrolyte potential is given, the electrolyte starts
  at the mean over the held electrodes of collector potential minus U.
- An accepted state whose porous electrode's current rows have a rounding floor above 1e10 times their own scale is
  refused where the document drives a current; between 1e6 and 1e10 it warns.

The cells are built as written in the results before any run: the shipped porous transient cell with a product P that
speeds up its own reaction (``accelerating``), and the two-electrode cells of test_electrochemistry_solid_start."""
from __future__ import annotations

import json
import warnings

import numpy as np
import pytest

import galerkin.electrochemistry as ec
from simcase import Document, DocumentError, run
from test_electrochemistry_solid_start import EXAMPLE, J, cell, engine

TIMES = [0, 0.25, 0.5, 0.75]
pytestmark = pytest.mark.filterwarnings("error::RuntimeWarning")


def accelerating(u, collector=-0.2, steps=1, total=10.0):
    """The shipped porous transient cell with species P (z = 0) made by the reduction M + 2e -> P, cathodic orders M 1
    and P 1 (the product speeds up its own reaction), P at 1 mol/m^3 initially and in the bulk, U = ``u`` V and the
    collector ``collector`` V from U, over ``steps`` equal steps to ``total`` s."""
    doc = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    p = next(iter(doc["physics"].values()))
    p["species"] = {"M": p["species"]["M"], "P": {"charge_number": 0, "diffusion_coefficient": "1e-9 m^2/s"},
                    "A": p["species"]["A"]}
    conc = {"M": "100 mol/m^3", "P": "1 mol/m^3", "A": "200 mol/m^3"}
    p["bulk"]["left"]["concentration"] = dict(conc)
    p["initial_concentration"] = dict(conc)
    rx = p["porous_electrodes"]["electrode"]["reaction"]
    rx.update(stoichiometry={"M": 1, "P": -1}, cathodic_orders={"M": 1, "P": 1},
              reference_concentration={"M": "100 mol/m^3", "P": "1 mol/m^3"}, equilibrium_potential=f"{u} V")
    p["prescribed_electrode_potential"] = {"right": f"{u + collector} V"}
    doc["study"]["time"]["values"] = [total * k / steps for k in range(steps + 1)]
    return doc


def faradaic(state):
    return {k: float(v) for k, v in state.faradaic_current_per_depth.items()}


# ---- a restarted first step at a clearly negative concentration is refused ---------------------------------

@pytest.mark.parametrize("u", [0.0, 3.9])
def test_a_restart_that_reaches_a_clearly_negative_concentration_is_refused(u):
    """One 10 s step: from 0 V the first attempt stops, and the restart converged (before this change) to a second
    solution of the step, +7.4e-4 A/m with P at -3.84 mol/m^3 (a cathodic collector passing an anodic current). It is
    refused now, as E-SOLVE-STOPPED with smaller steps throughout as the next step (amendment 1 of the step-halving
    study: a small first step alone leads to a long, unchecked second step); it never returns that current."""
    with pytest.raises(ec.ElectrochemistryConvergenceError) as caught:
        engine(accelerating(u))()
    e = caught.value
    assert e.first_step_restarted is True and e.reason == "negative-concentration" and e.first_attempt
    assert str(e).startswith("the restarted first step reached a negative concentration of P (-3.844 mol/m^3): the "
                             "backward-Euler step may have more than one solution"), str(e)
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(accelerating(u)), verbose=False)
    e = caught.value
    assert e.code == "E-SOLVE-STOPPED", (e.code, str(e))
    assert "from the zero-overpotential start it converged to a clearly negative concentration" in str(e), str(e)
    assert str(e).endswith("Next step: check the sign of each stoichiometric number (nu is the moles produced per n "
                           "electrons of anodic reaction; a reaction of the opposite sign consumes a species it should "
                           "produce); if the signs are right, take smaller steps throughout the study, or refine the "
                           "steps where the current changes (a small first step alone does not help when the next step "
                           "is long)"), str(e)
    assert "closer to 0" not in str(e), str(e)


def test_with_small_steps_the_restart_gives_the_answer_of_the_start_at_0_volts():
    """100 steps of 0.1 s: at U = 0 V the run converges from 0 V; at U = 3.9 V its first step is restarted. The two
    agree to 1e-6 (measured 1e-15), and no concentration falls below zero."""
    near = engine(accelerating(0.0, steps=100))()
    far = engine(accelerating(3.9, steps=100))()
    assert near.first_step_restarted is False and far.first_step_restarted is True
    a, b = faradaic(near.states[-1]), faradaic(far.states[-1])
    assert a["electrode"] < 0 and abs(b["electrode"] - a["electrode"]) <= 1e-6 * abs(a["electrode"]), (a, b)
    assert min(float(np.min(c)) for s in far.states for c in s.concentration.values()) > 0


# ---- an ordinary step below the threshold warns -------------------------------------------------------------

def test_an_ordinary_step_at_a_clearly_negative_concentration_warns():
    """The same cell at U = 0 V, one 1 s step: Newton from 0 V converges without a restart, to P at -12.75 mol/m^3
    (below -1e-3 times 200 mol/m^3). A UserWarning says to take smaller steps, and the kind's
    W-NEGATIVE-CONCENTRATION gives that advice next to the finer mesh."""
    with pytest.warns(UserWarning, match=r"the step to t = 1 s reached a negative concentration of P \(-12\.75 "
                                         r"mol/m\^3, .*the step may have several solutions; take smaller steps"):
        result = engine(accelerating(0.0, total=1.0))()
    assert result.first_step_restarted is False
    with pytest.warns(UserWarning, match="take smaller steps"):
        solved = run(Document.from_dict(accelerating(0.0, total=1.0)), verbose=False)
    (found,) = [d for d in solved.doc.diagnostics if d.code == "W-NEGATIVE-CONCENTRATION"]
    assert "refine the mesh" in str(found.message), str(found.message)
    assert str(found.message).endswith("; or the time step may have several solutions: take smaller steps")


def test_a_run_above_the_threshold_does_not_warn():
    """The shipped porous transient example, and (post hoc: the registered 10-step run stops at its second step,
    "line search found no decrease", before and after this change) the accelerating cell in 100 steps."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        shipped = run(Document.from_dict(json.loads(EXAMPLE.read_text(encoding="utf-8"))), verbose=False)
        engine(accelerating(0.0, steps=100))()
    assert not [d for d in shipped.doc.diagnostics if d.code == "W-NEGATIVE-CONCENTRATION"]


# ---- a common shift of every potential keeps the answer -----------------------------------------------------

@pytest.mark.parametrize("steady", [True, False], ids=["steady", "transient"])
def test_the_two_electrode_cell_3_6_volts_apart_gives_the_same_currents_shifted(steady):
    """Collectors 0 / 3.6 V (U 0.1 / 3.9 V), and the same cell with every potential lowered by 3.6 V: collectors -3.6 /
    0 V, U unchanged (a difference), so the electrolyte sits 3.6 V lower. These are the two-electrode cells with their
    electrodes 3.6 V apart that the approval asked for. With no electrolyte potential given, the electrolyte starts at
    the mean of V - U over the two held electrodes (-0.2 and -3.8 V), so the start moves with the shift. Before this
    change the shifted cell stopped, steady and transient (a singular factorisation)."""
    docs = [cell("0.1 V", "3.9 V", "0 V", "3.6 V", steady), cell("0.1 V", "3.9 V", "-3.6 V", "0 V", steady)]
    if not steady:
        for doc in docs:
            doc["study"]["time"]["values"] = TIMES
    unshifted, shifted = (engine(doc)() for doc in docs)
    pairs = [(unshifted, shifted)] if steady else list(zip(unshifted.states[1:], shifted.states[1:]))
    for a, b in pairs:
        for region, value in faradaic(a).items():
            assert abs(faradaic(b)[region] - value) <= 1e-9 * abs(value), (region, faradaic(b)[region], value)
        phi_a, phi_b = np.asarray(a.electric_potential), np.asarray(b.electric_potential)
        assert np.max(np.abs(phi_b - (phi_a - 3.6))) <= 1e-9 * 3.6


# ---- the rounding floor: refused above 1e10, warned between 1e6 and 1e10 ------------------------------------

S = 1e-9 / (J * 8e-8)        # the source scale at which each electrode passes 1e-9 A/m


@pytest.mark.parametrize("steady", [True, False], ids=["steady", "transient"])
def test_an_asked_1e_9_ampere_per_metre_at_3_9_volts_is_refused(steady):
    """Both electrodes set by currents of 1e-9 A/m, U 0.1 / 3.9 V, the electrolyte at 0 V on top: the state was accepted
    at zero current. The right electrode's rows have a floor above 1e10 times their scale, and it is refused."""
    doc = cell("0.1 V", "3.9 V", None, None, steady)
    if not steady:
        doc["study"]["time"]["values"] = TIMES
    with pytest.raises(ec.ElectrochemistryConvergenceError) as caught:
        engine(doc, (-S, S), "top")()
    e = caught.value
    assert e.reason == "rounding"
    assert str(e).startswith("the rounding floor of 'electrode''s current rows is "), str(e)
    assert str(e).endswith("times their own scale (above 1e10): the potential differences that carry its current are "
                           "below the rounding of the potentials, so its currents may be wrong or zero"), str(e)


def test_the_kind_refuses_a_rounding_stop_with_its_next_step(monkeypatch):
    """The kind's words for the engine's rounding stop (a document cannot set a solid current, so the engine's stop is
    injected into the shipped example's run)."""
    def solve(*args, **kwargs):
        exc = ec.ElectrochemistryConvergenceError("the rounding floor of 'electrode''s current rows is 1.5e+10 times "
                                                  "their own scale (above 1e10)", ())
        exc.reason = "rounding"
        raise exc
    monkeypatch.setattr(ec, "solve_tertiary_current_distribution", solve)
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(json.loads(EXAMPLE.read_text(encoding="utf-8"))), verbose=False)
    e = caught.value
    assert e.code == "E-SOLVE-STOPPED"
    assert str(e).endswith("Next step: measure the potentials from a nearby level (an equilibrium potential and its "
                           "collector lowered together), or ask for a larger current"), str(e)


def test_a_floor_between_1e6_and_1e10_warns_names_its_electrode_and_is_not_refused():
    """The 1e6 S/m solid at the full current (3.1e7 for the right electrode's own rows, 4.1e4 for the left's): the
    warning names 'electrode', gives a finite resolution and the review's measured errors, and has no "inf"."""
    stiff = cell("0.1 V", "3.9 V", None, None)
    for pe in next(iter(stiff["physics"].values()))["porous_electrodes"].values():
        pe["electrical_conductivity"] = "1e6 S/m"
    r = engine(stiff, (-1.0, 1.0), "top")()
    excess = dict(r.rounding_floor_excess)
    assert 1e6 < excess["electrode_potential:electrode"] < ec.ROUNDING_REFUSAL, excess
    assert excess["electrode_potential:left_electrode"] < excess["electrode_potential:electrode"], excess
    (text,) = r.warnings
    assert "in 'electrode' at a level of 3.99" in text and "inf" not in text, text
    assert "eps |phi| / dphi = " in text and "the currents through it may be wrong or zero" in text, text
    assert "current errors of 1e-4 at an excess of 5.6e7 and up to 1 % at 1.3e10" in text, text


def test_the_warning_gives_no_resolution_figure_when_the_difference_is_zero():
    """A zero potential difference: the resolution figure would be infinite, and the warning leaves it out."""
    class Asm:
        porous = [("electrode", np.array([0]), None)]

        class geo:
            tris = np.array([[0, 1, 2]])
    words = ec._rounding_warnings(Asm, {"electrode_potential": 1e7, "electrode_potential:electrode": 1e7},
                                  np.zeros(3), np.full(3, 3.9))
    (text,) = words
    assert "inf" not in text and "eps |phi| / dphi" not in text and "in 'electrode'" in text, text


# ---- amendment 2: the drive gate ----------------------------------------------------------------------------

def test_a_cell_just_off_balance_is_driven_and_resolved_so_it_is_not_refused():
    """The cell without current with its right collector 1e-6 V higher: the offsets differ, so the document drives a
    current. The rows' excess is 1.6e7, and the current is above the floor: it equals the 1e-4 V cell's scaled by
    1e-2 to 1 % (measured 1.4e-7). Not refused."""
    near = engine(cell("0.1 V", "1 V", "0 V", "0.900001 V", steady=False))()
    far = engine(cell("0.1 V", "1 V", "0 V", "0.9001 V", steady=False))()
    for region, value in faradaic(far.states[-1]).items():
        got = faradaic(near.states[-1])[region]
        assert abs(got - 1e-2 * value) <= 1e-2 * abs(1e-2 * value), (region, got, value)


def test_the_drive_gate_reads_offsets_sources_and_given_potentials(monkeypatch):
    """No drive: equal offsets (to 64 eps of the largest potential). A drive: unequal offsets, a current source, or a
    collector against a given electrolyte potential."""
    seen = []
    original = ec._drives

    def record(asm, dirichlet):
        seen.append(original(asm, dirichlet))
        return seen[-1]
    monkeypatch.setattr(ec, "_drives", record)
    engine(cell("0.1 V", "1 V", "0 V", "0.9 V"))()
    engine(cell("0.1 V", "1 V", "0 V", "0.900001 V"))()
    engine(cell("0.1 V", "0.1 V", None, None), (-1.0, 1.0), "top")()
    engine(cell("0.1 V", "0.1 V", "0 V", None), None, "top")()
    assert seen == [False, True, True, True], seen
