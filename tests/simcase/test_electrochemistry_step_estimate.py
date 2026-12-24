# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The step-doubling estimate of a judged step's current error (validation registered 2026-12-24, with one amendment).

Backward Euler is of order 1, so the full step's error is about 2 (I - I_half) where I_half is the current after the
same interval in two half steps: the estimate is 2 |I - I_half| / |I_half| per electrode. Above STEP_ERROR_THRESHOLD
(2 %, chosen on the development cases for a 5 % limit on the true error) a judged step warns, W-STEP-ERROR-ESTIMATE.
The first step is always judged. The held-out study is on the electrochemistry page; these tests keep the defect's
cell and the exclusions."""
from __future__ import annotations

import copy
import math
import warnings

import numpy as np
import pytest

import galerkin.electrochemistry as ec
from simcase import Document, run

F = 96485.33212
pytestmark = pytest.mark.filterwarnings("error::RuntimeWarning")


def cell(times, *, V="-0.5 V", height=0.1, rest=False):
    """A copper deposition at the left of a 2 mm cell (D 7.2e-10 m^2/s, 100 mol/m^3, n = 2): at V = -0.5 V the
    limiting current, a Cottrell step. ``rest`` adds a second electrode on the bottom with i0 1e-12 A/m^2 (at rest)."""
    rx = lambda v, i0: {"exchange_current_density": i0, "electrode_potential": v, "kinetics": "butler-volmer",
                        "electrons": 2, "stoichiometry": {"Cu": 1}, "cathodic_orders": {"Cu": 1},
                        "reference_concentration": {"Cu": "100 mol/m^3"}}
    electrodes = {"left": rx(V, "10 A/m^2")}
    if rest:
        electrodes["bottom"] = rx("-0.03 V", "1e-12 A/m^2")
    physics = {"type": "electrochemistry.tertiary2d", "temperature": "298.15 K",
               "transport": "supporting-electrolyte",
               "species": {"Cu": {"charge_number": 2, "diffusion_coefficient": "7.2e-10 m^2/s"}},
               "bulk": {"right": {"concentration": {"Cu": "100 mol/m^3"}, "electric_potential": "0 V"}},
               "electrodes": electrodes, "initial_concentration": {"Cu": "100 mol/m^3"}}
    comp = {"dimension": "2d", "length_unit": "mm", "depth": "10 mm",
            "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": height}, "background": {"material": "el"}}
    return {"openphysics": "0.3", "name": "cottrell", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"el": {"electrical_conductivity": "100 S/m"}}, "physics": {"e": physics},
            "mesh": {"element_size": "0.02 mm"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [float(t) for t in times]}},
            "results": {"save_fields": False, "plots": False}}


def solve(data):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    return result, [str(w.message) for w in caught if issubclass(w.category, UserWarning)]


def cottrell(t, height=0.1e-3):
    return -2 * F * 100 * math.sqrt(7.2e-10 / (math.pi * t)) * height


@pytest.mark.parametrize("times", [[0, 20], [0, 5, 10, 15, 20]], ids=["one 20 s step", "four 5 s steps"])
def test_a_coarse_limiting_current_step_warns(times):
    """The defect: one 20 s step gives +77 % over Cottrell, and [0, 5, 10, 15, 20] +77 % at 5 s and +11 % at 20 s,
    both silent before. The first step is judged; its estimate is 0.83 to 0.84 (true error 0.77 against the
    same-mesh reference), above 2 %: W-STEP-ERROR-ESTIMATE at the entry, saying that a first step after a jump is
    always this wrong and advising graded times."""
    result, said = solve(cell(times))
    first = float(result.solved.states[1].inward_current_per_depth["left"])
    assert 1.70 <= first / cottrell(times[1]) <= 1.85, first / cottrell(times[1])
    estimate = result.solved.step_error_estimates[1]["left"]
    assert 0.75 <= estimate <= 0.9, estimate
    assert result.solved.halved_steps[0] == 1
    (found,) = [d for d in result.doc.diagnostics if d.code == "W-STEP-ERROR-ESTIMATE"]
    assert found.path == "physics.e", found.path
    assert found.message.startswith(f"the step to t = {times[1]:g} s: the step-doubling estimate of the error of the "
                                    "current at 'left' is "), found.message
    assert "a first step after a jump (a potential or concentration step at the start) is always wrong" in found.message
    assert "grade the times" in found.message
    assert f"judged steps above it: t = {times[1]:g} s (" in found.message, found.message
    assert any("step-doubling estimate" in w for w in said)
    summary = result.summary()
    assert abs(summary["step_error_estimates"]["1"]["left"]["value"] - estimate) <= 1e-12


def test_a_resolved_mixed_control_run_is_silent():
    """Development case D7 (V = -0.03 V, 2 s steps to 20 s): true error 0.66 %, estimate 0.63 %; no warning."""
    result, said = solve(cell([2.0 * k for k in range(11)], V="-0.03 V"))
    estimate = result.solved.step_error_estimates[1]["left"]
    assert 0.0 < estimate < ec.STEP_ERROR_THRESHOLD, estimate
    assert estimate <= ec.CONTINUE_ABOVE * ec.STEP_ERROR_THRESHOLD and result.solved.halved_steps == (1,)
    assert not [d for d in result.doc.diagnostics if d.code in ("W-STEP-ERROR-ESTIMATE", "W-STEP-HALVES-DISAGREE")]
    assert not [w for w in said if "half steps" in w or "step-doubling" in w], said


def test_strict_refuses_it_and_accept_takes_it(tmp_path, capsys):
    import json
    from simcase.cli import main
    data = cell([0, 20])
    path = tmp_path / "doc.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        assert main(["run", str(path), "--out", str(tmp_path / "a"), "--strict"]) == 3
        assert "W-STEP-ERROR-ESTIMATE" in capsys.readouterr().err
        data["physics"]["e"]["accept"] = {"W-STEP-ERROR-ESTIMATE": "the first step is not read"}
        path.write_text(json.dumps(data), encoding="utf-8")
        assert main(["run", str(path), "--out", str(tmp_path / "b"), "--strict"]) == 0


# ---- near-zero half-step currents (amendment 1) ---------------------------------------------------------------

def test_an_electrode_at_rest_beside_an_active_one_is_not_estimated():
    """The bottom electrode (i0 1e-12 A/m^2) carries a current far inside the dead band (1e-9 of the largest): it is
    not estimated, so its relative difference, however large, says nothing; the active electrode still warns."""
    result, _said = solve(cell([0, 20], rest=True))
    full = abs(float(result.solved.states[1].inward_current_per_depth["bottom"]))
    active = abs(float(result.solved.states[1].inward_current_per_depth["left"]))
    assert full <= 1e-9 * active, (full, active)
    assert set(result.solved.step_error_estimates[1]) == {"left"}
    assert [d.code for d in result.doc.diagnostics if d.code.startswith("W-STEP")] == ["W-STEP-ERROR-ESTIMATE"]


def test_a_current_that_crosses_zero_is_a_disagreement_not_an_estimate():
    """A current that changes sign within a judged step has halves of the other sign: the existing rule calls that a
    disagreement (W-STEP-HALVES-DISAGREE). The estimate is not formed at b = 0 nor inside the dead band or floor, and
    is finite elsewhere, however small b is."""
    assert ec._currents_disagree(1e-3, -5e-4, 1e-3, 1e-6)
    assert ec._estimate(1e-3, -5e-4, 1e-3, 1e-6) == pytest.approx(6.0)
    assert ec._estimate(1e-3, 0.0, 1e-3, 1e-6) is None
    assert ec._estimate(1e-15, 3e-15, 1e-3, 1e-6) is None            # within 1e-9 of the largest current
    assert ec._estimate(2e-15, 1e-15, 2e-15, 10.0) is None            # within 1e-9 of its own scale
    assert ec._estimate(1.01e-3, 1e-3, 1e-3, 1e-6) == pytest.approx(0.02)
    assert ec._estimate_words({"left": 0.019}, 1.0, False) == ""


def test_a_step_whose_current_changes_sign_gets_the_disagreement_only():
    """The accelerating porous cell of the step-halving tests: one 5 s step gives +0.002087 A/m and its halves
    -0.1069 A/m. W-STEP-HALVES-DISAGREE at the electrode; its estimate (2.04) is recorded but gives no second code."""
    from test_electrochemistry_start_review import accelerating
    result, _said = solve(accelerating(0.0, collector=-0.4, total=5.0))
    assert [d.code for d in result.doc.diagnostics if d.code.startswith("W-STEP")] == ["W-STEP-HALVES-DISAGREE"]
    assert result.solved.step_error_estimates[1]["electrode"] > 1.0


def test_a_doubtful_step_makes_the_next_one_judged_until_one_is_quiet():
    """Amendment 2, (c1): over [0, 5, 10, 15, 20] s the estimates are 84, 15, 6.0 and 3.2 %, each above tau/2 = 1 %,
    so every step is judged (before (c1) only the first was), and W-STEP-ERROR-ESTIMATE names each step's time."""
    result, _said = solve(cell([0, 5, 10, 15, 20]))
    assert result.solved.halved_steps == (1, 2, 3, 4)
    e = [result.solved.step_error_estimates[k]["left"] for k in (1, 2, 3, 4)]
    assert e == pytest.approx([0.843, 0.151, 0.0604, 0.0317], rel=1e-2), e
    (found,) = [d for d in result.doc.diagnostics if d.code == "W-STEP-ERROR-ESTIMATE"]
    assert "(4 judged steps above it: t = 5 s (" in found.message, found.message
    assert all(f"t = {t} s (" in found.message for t in (5, 10, 15, 20)), found.message


def test_more_than_ten_steps_above_the_threshold_are_counted_and_the_ten_largest_named():
    """Geometric times from 0.01 s, ratio 1.5, to 15 s (development case D4): all 19 steps are judged and above
    2 %. The warning says 19, names the 10 largest by time and estimate, in time order, and says that 9 more are
    counted and not named."""
    import re
    result, _said = solve(cell([0.0] + [0.01 * 1.5 ** k for k in range(19)]))
    estimates = {k: v["left"] for k, v in result.solved.step_error_estimates.items()}
    above = [k for k, e in estimates.items() if e > ec.STEP_ERROR_THRESHOLD]
    assert len(above) == 19, sorted(estimates.items())
    (found,) = [d for d in result.doc.diagnostics if d.code == "W-STEP-ERROR-ESTIMATE"]
    tail = found.message[found.message.index("(19 judged steps above it: the 10 largest, by time: "):]
    assert tail.endswith("; 9 more above it are counted here and not named)"), tail
    named = [float(t) for t in re.findall(r"t = (\S+) s \(", tail)]
    assert named == sorted(named) and len(named) == 10, named
    times = result.time
    largest = sorted(above, key=lambda k: -estimates[k])[:10]
    assert named == pytest.approx(sorted(float(times[k]) for k in largest), rel=1e-5)
