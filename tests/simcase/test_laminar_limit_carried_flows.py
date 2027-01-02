# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The laminar limit and the creeping-flow inertia of the flows that two kinds solve on the way: the ``flow`` block of
``species.transport2d`` and the ``flow_model`` of ``flow.particles3d``. Both solve a laminar Stokes or Navier-Stokes
flow and used to return an answer at a channel Reynolds number of 10,000 with no word. They now judge that flow as
``flow.stokes2d`` / ``flow.navier_stokes2d`` and ``flow.stokes3d`` / ``flow.navier_stokes3d`` do, with the same numbers,
and name the fix in their own keys."""

import copy
import json
import warnings
from pathlib import Path

import pytest

from simcase import Document, run
from simcase.creeping_inertia import LIMIT
from simcase.diagnostics import exit_code

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
CODES = ("W-LAMINAR-LIMIT", "W-CREEPING-INERTIA")


def _document(name, factor, change=None):
    """An example with its viscosity divided by ``factor`` (the Reynolds number times ``factor``)."""
    data = json.loads((EXAMPLES / f"{name}.json").read_text())
    for material in data["materials"].values():
        value, unit = material["dynamic_viscosity"].split(" ", 1)
        material["dynamic_viscosity"] = f"{float(value) / factor:.8g} {unit}"
    if change is not None:
        change(data)
    return data


def _run(data):
    doc = Document.from_dict(copy.deepcopy(data))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = run(doc, verbose=False)
    doc = getattr(result, "doc", doc)
    return doc, result.summary(), {d.code: d for d in doc.diagnostics if d.code in CODES}


def _find(summary, key):
    if isinstance(summary, dict):
        if key in summary:
            return summary[key]
        for value in summary.values():
            found = _find(value, key)
            if found is not None:
                return found
    return None


def _as_flow(data, kind, keys):
    """The same fluid, mesh and velocities as a ``kind`` document."""
    (name, entry), = data["physics"].items()
    flow = entry.get("flow", entry)
    data = copy.deepcopy(data)
    data["physics"] = {name: {"type": kind, **{k: flow[k] for k in keys if k in flow}}}
    data["study"] = {"type": "single"}
    return data


# ---- species.transport2d: the absorbing channel (Stokes, Re 2 as shipped) -------------------------------------------

CHANNEL = "published_absorbing_channel"


def _navier_stokes_block(data):
    data["physics"]["transport"]["flow"]["model"] = "flow.navier_stokes2d"


@pytest.mark.slow
def test_the_flow_block_of_a_species_channel_is_judged_as_a_creeping_flow_is():
    """At Re 100 the Stokes flow's left-out inertia is above the limit (0.0519; 0.0446 at Re 86 stays quiet), and the
    number is flow.stokes2d's on the same channel. The words say what to take in this kind's keys, and that the number
    judges the flow's pressure drop, not the concentrations."""
    data = _document(CHANNEL, 50)
    doc, summary, found = _run(data)
    assert set(found) == {"W-CREEPING-INERTIA"}
    assert found["W-CREEPING-INERTIA"].path == "physics.transport.flow"
    words = found["W-CREEPING-INERTIA"].message
    assert '"model": "flow.navier_stokes2d" in the flow block' in words
    assert "judges the flow's pressure drop or flow rate only" in words
    assert "What leaves through an outlet can change far more than what the walls take up" in words
    inertia = summary["flow"]["inertia_check"]
    assert inertia["judged"] and inertia["exceeded"] and inertia["number"] == pytest.approx(0.0519, abs=5e-4)
    assert summary["flow"]["duct_flow"]["reynolds_number"]["value"] == pytest.approx(100.0)
    _doc, same, _found = _run(_as_flow(data, "flow.stokes2d", ("prescribed_velocity", "traction")))
    assert same["inertia_check"]["number"] == inertia["number"]                       # the same check, the same number
    assert inertia["number"] > LIMIT


def test_a_species_channel_beyond_the_laminar_limit_is_warned_and_both_warnings_agree():
    """At Re 10,000 both warnings speak; the laminar one says the real flow is turbulent, the inertia one that the
    laminar flow it advises may not converge or not be the real one, so neither contradicts the other."""
    doc, summary, found = _run(_document(CHANNEL, 5000))
    assert set(found) == set(CODES)
    laminar, inertia = found["W-LAMINAR-LIMIT"].message, found["W-CREEPING-INERTIA"].message
    assert "Reynolds number of this plane channel is 1e+04" in laminar and "usually turbulent" in laminar
    assert "the species it carries, may not be the real ones" in laminar
    assert "may not converge, or may not be the real one" in inertia
    assert summary["flow"]["duct_flow"]["reynolds_number"]["value"] == pytest.approx(1e4)


@pytest.mark.slow
def test_the_advised_navier_stokes_flow_block_is_read_and_converges():
    """G6: the fix the words name is a key the reader takes, and the flow it gives converges at Re 86 and 4,800; at
    4,800 only the laminar limit is left to say."""
    def navier_stokes(data):
        data["physics"]["transport"]["flow"]["model"] = "flow.navier_stokes2d"
    for factor, expected in ((43, set()), (2400, {"W-LAMINAR-LIMIT"})):
        doc, summary, found = _run(_document(CHANNEL, factor, navier_stokes))
        assert set(found) == expected
        assert "inertia_check" not in summary["flow"]
        assert summary["flow"]["duct_flow"]["reynolds_number"]["value"] == pytest.approx(2 * factor, rel=1e-6)


@pytest.mark.slow
@pytest.mark.parametrize("factor", [1150, 2400])
def test_a_species_navier_stokes_block_says_what_a_flow_document_says(factor):
    """G1: the same channel as a flow.navier_stokes2d document, on both sides of the limit: the same code and Reynolds
    number."""
    data = _document(CHANNEL, factor, _navier_stokes_block)
    _doc, summary, found = _run(data)
    _doc, same, same_found = _run(_as_flow(data, "flow.navier_stokes2d", ("prescribed_velocity", "traction")))
    assert set(found) == set(same_found) == ({"W-LAMINAR-LIMIT"} if factor == 2400 else set())
    assert summary["flow"]["duct_flow"]["reynolds_number"] == same["duct_flow"]["reynolds_number"]


def test_a_species_flow_without_a_density_says_it_is_not_judged():
    """A Stokes flow block needs no mass_density (the shipped reactor gives none): nothing is warned, and the summary
    says why neither check was made instead of keeping quiet."""
    doc, summary, found = _run(json.loads((EXAMPLES / "species_channel_stokes_reactor.json").read_text()))
    assert not found and not [d for d in doc.diagnostics if d.code == "W-CHECK-FAILED"]      # not judged is no failure
    assert summary["flow"]["inertia_check"] == {"judged": False, "reason": "the material gives no mass_density"}
    assert summary["flow"]["duct_flow"] == {"judged": False, "reason": "the material gives no mass_density"}


# ---- flow.particles3d: the settling duct (Stokes, Re 2 as shipped) --------------------------------------------------

DUCT = "tracing_settling_duct"


@pytest.mark.parametrize("factor, expected", [(1, set()), (43, {"W-CREEPING-INERTIA"}),
                                              (1150, {"W-CREEPING-INERTIA"}), (1200, set(CODES))])
def test_the_flow_of_a_particle_duct_is_judged_as_flow3d_judges_it(factor, expected):
    """Around both limits (Re 86, 2,300.0 and 2,400) the particle document says what a flow.stokes3d document of the same
    duct says, with the same Reynolds and inertia numbers."""
    data = _document(DUCT, factor)
    doc, summary, found = _run(data)
    assert set(found) == expected
    _doc, same, same_found = _run(_as_flow(data, "flow.stokes3d", ("prescribed_velocity", "traction")))
    assert set(same_found) == expected
    assert _find(summary, "duct_flow")["reynolds_number"] == same["duct_flow"]["reynolds_number"]
    assert _find(summary, "inertia_check")["number"] == same["inertia_check"]["number"]
    if "W-CREEPING-INERTIA" in found:
        words = found["W-CREEPING-INERTIA"].message
        assert '"flow_model": "navier_stokes"' in words and "the particles follow that flow" in words
    if "W-LAMINAR-LIMIT" in found:
        assert "the paths of the particles it carries, may not be the real ones" in found["W-LAMINAR-LIMIT"].message


@pytest.mark.slow
def test_the_advised_particle_flow_model_is_read_and_converges():
    def navier_stokes(data):
        data["physics"]["beads"]["flow_model"] = "navier_stokes"
    doc, summary, found = _run(_document(DUCT, 2400, navier_stokes))
    assert set(found) == {"W-LAMINAR-LIMIT"}
    assert _find(summary, "duct_flow")["reynolds_number"]["value"] == pytest.approx(4800, rel=1e-6)
    assert _find(summary, "inertia_check") is None


def test_the_new_warnings_of_a_particle_document_are_accepted_and_strict_reads_them():
    data = _document(DUCT, 5000)
    doc, _summary, found = _run(data)
    assert set(found) == set(CODES) and exit_code(doc.diagnostics, strict=True) == 3
    data["physics"]["beads"]["accept"] = {code: "a test of the acknowledgement" for code in CODES}
    doc, _summary, found = _run(data)
    assert all(d.acknowledged == "a test of the acknowledgement" for d in found.values()) and len(found) == 2


# ---- a check that fails says so and keeps the answer ------------------------------------------------------------------

def _broken(error):
    def fail(*_args, **_kwargs):
        raise error
    return fail


@pytest.mark.parametrize("error", [MemoryError(), RuntimeError("a test of a failing check")], ids=["memory", "runtime"])
def test_a_failing_laminar_check_of_a_species_block_keeps_the_answer_and_says_so(monkeypatch, error):
    """The check runs after the flow is solved: if it fails, the concentrations are those of a run without it, and one
    W-CHECK-FAILED at the flow block says the Reynolds number is not known."""
    import numpy as np

    from simcase import flow2d
    data = json.loads((EXAMPLES / "species_channel_stokes_reactor.json").read_text())
    plain = Document.from_dict(copy.deepcopy(data))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        expected = {k: np.array(v) for k, v in run(plain, verbose=False).solved.concentration.items()}
    monkeypatch.setattr(flow2d, "duct_of", _broken(error))
    doc = Document.from_dict(copy.deepcopy(data))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = run(doc, verbose=False)
    failed = [d for d in doc.diagnostics if d.code == "W-CHECK-FAILED"]
    (name,) = data["physics"]
    assert len(failed) == 1 and failed[0].path == f"physics.{name}.flow"
    assert "The laminar limit of this flow was not checked" in failed[0].message
    assert type(error).__name__ in failed[0].message
    got = result.solved.concentration
    assert set(got) == set(expected) and all(np.array_equal(np.asarray(got[k]), expected[k]) for k in expected)


@pytest.mark.parametrize("error", [MemoryError(), RuntimeError("a test of a failing check")], ids=["memory", "runtime"])
def test_a_failing_laminar_check_of_a_particle_flow_keeps_the_paths_and_says_so(monkeypatch, error):
    import numpy as np

    from simcase import straight_duct3d
    data = _document(DUCT, 1)
    plain = Document.from_dict(copy.deepcopy(data))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        expected = np.asarray(run(plain, verbose=False).traced.position)
    monkeypatch.setattr(straight_duct3d, "find", _broken(error))
    doc = Document.from_dict(copy.deepcopy(data))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = run(doc, verbose=False)
    doc, summary = getattr(result, "doc", doc), result.summary()
    assert np.array_equal(np.asarray(result.traced.position), expected)
    failed = [d for d in doc.diagnostics if d.code == "W-CHECK-FAILED"]
    assert len(failed) == 1 and failed[0].path == "physics.beads"
    assert "The laminar limit of this flow was not checked" in failed[0].message
    assert _find(summary, "duct_flow")["judged"] is False


def _arrays(result):
    import numpy as np
    solved = result.solved
    if hasattr(result, "traced"):
        return [np.asarray(result.traced.position)]
    if hasattr(getattr(solved, "concentration", None), "items"):
        return [np.asarray(v) for _k, v in sorted(solved.concentration.items())]
    return [np.asarray(solved.velocity), np.asarray(solved.pressure)]


@pytest.mark.parametrize("kind", ["species", "particles", "flow.stokes2d", "flow.stokes3d"])
def test_a_lost_inertia_check_says_so_in_every_kind_and_keeps_the_answer(monkeypatch, kind):
    """An error inside the creeping-flow check (here a MemoryError) costs only the check: the answer is that of a run
    without the error, the summary says why it was not judged, and one W-CHECK-FAILED says so, as the laminar check
    does. A check that is not made for a reason (no density, several openings) stays quiet."""
    import numpy as np

    from simcase import creeping_inertia
    def coarse(data):                                  # the check, not the answer, is under test: 0.2 mm elements
        data["mesh"]["element_size"] = "0.2 mm"
    if kind == "species":
        data = _document(CHANNEL, 1, coarse)
    elif kind == "particles":
        data = _document(DUCT, 1)
    elif kind == "flow.stokes2d":
        data = _as_flow(_document(CHANNEL, 1, coarse), kind, ("prescribed_velocity", "traction"))
    else:
        data = _as_flow(_document(DUCT, 1), kind, ("prescribed_velocity", "traction"))

    def solved(data):
        doc = Document.from_dict(copy.deepcopy(data))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = run(doc, verbose=False)
        return getattr(result, "doc", doc), result

    _doc, plain = solved(data)
    monkeypatch.setattr(creeping_inertia, "judge", _broken(MemoryError()))
    doc, result = solved(data)
    failed = [d for d in doc.diagnostics if d.code == "W-CHECK-FAILED"]
    assert len(failed) == 1 and "The inertia that creeping flow leaves out was not checked" in failed[0].message
    assert "MemoryError" in failed[0].message
    inertia = _find(result.summary(), "inertia_check")
    assert inertia["judged"] is False and inertia["reason"].startswith("the check failed, MemoryError")
    assert all(np.array_equal(a, b) for a, b in zip(_arrays(result), _arrays(plain), strict=True))
    assert not [d for d in _doc.diagnostics if d.code == "W-CHECK-FAILED"]
