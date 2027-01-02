# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The laminar limit of the flows that two kinds solve on the way: the ``flow`` block of ``species.transport2d`` and the
``flow_model`` of ``flow.particles3d``. Both solve a laminar Stokes or Navier-Stokes flow and used to return an answer at
a channel Reynolds number of 10,000 with no word. They now judge a straight channel or duct by its Reynolds number as
``flow.navier_stokes2d`` and ``flow.navier_stokes3d`` do, with the same numbers. (The creeping-flow inertia of a Stokes
flow is not judged in these two kinds yet: see their pages.)"""

import copy
import json
import warnings
from pathlib import Path

import pytest

from simcase import Document, run
from simcase.diagnostics import exit_code

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
CODES = ("W-LAMINAR-LIMIT", "W-CREEPING-INERTIA")   # the second only to see that it is not raised here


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


@pytest.mark.parametrize("factor, warned", [(1150, False), (5000, True)])
def test_a_species_channel_is_judged_by_its_reynolds_number(factor, warned):
    """At Re 2,300.0 nothing is said; at Re 10,000 the laminar limit is, at the flow block, with the solved mean speed.
    The Stokes block's inertia is not judged here (no W-CREEPING-INERTIA, no inertia_check)."""
    doc, summary, found = _run(_document(CHANNEL, factor))
    assert set(found) == ({"W-LAMINAR-LIMIT"} if warned else set())
    assert summary["flow"]["duct_flow"]["reynolds_number"]["value"] == pytest.approx(2 * factor, rel=1e-6)
    assert "inertia_check" not in summary["flow"]
    if warned:
        words = found["W-LAMINAR-LIMIT"]
        assert words.path == "physics.transport.flow"
        assert "Reynolds number of this plane channel is 1e+04" in words.message
        assert "usually turbulent" in words.message and "the species it carries, may not be the real ones" in words.message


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
    says why the check was not made instead of keeping quiet."""
    doc, summary, found = _run(json.loads((EXAMPLES / "species_channel_stokes_reactor.json").read_text()))
    assert not found
    assert summary["flow"]["duct_flow"] == {"judged": False, "reason": "the material gives no mass_density"}


# ---- flow.particles3d: the settling duct (Stokes, Re 2 as shipped) --------------------------------------------------

DUCT = "tracing_settling_duct"


@pytest.mark.parametrize("factor, warned", [(1, False), (1150, False), (1200, True)])
def test_the_flow_of_a_particle_duct_is_judged_by_its_reynolds_number(factor, warned):
    """Around the limit (Re 2, 2,300.0 and 2,400) the particle document says what a flow.stokes3d document of the same duct
    says of the laminar limit, with the same Reynolds number."""
    data = _document(DUCT, factor)
    doc, summary, found = _run(data)
    assert set(found) == ({"W-LAMINAR-LIMIT"} if warned else set())
    _doc, same, same_found = _run(_as_flow(data, "flow.stokes3d", ("prescribed_velocity", "traction")))
    assert ("W-LAMINAR-LIMIT" in same_found) == warned
    assert _find(summary, "duct_flow")["reynolds_number"] == same["duct_flow"]["reynolds_number"]
    assert _find(summary, "inertia_check") is None
    if warned:
        assert "the paths of the particles it carries, may not be the real ones" in found["W-LAMINAR-LIMIT"].message


@pytest.mark.slow
def test_a_particle_navier_stokes_flow_beyond_the_limit_is_warned():
    def navier_stokes(data):
        data["physics"]["beads"]["flow_model"] = "navier_stokes"
    doc, summary, found = _run(_document(DUCT, 2400, navier_stokes))
    assert set(found) == {"W-LAMINAR-LIMIT"}
    assert _find(summary, "duct_flow")["reynolds_number"]["value"] == pytest.approx(4800, rel=1e-6)


def test_the_new_warning_of_a_particle_document_is_accepted_and_strict_reads_it():
    data = _document(DUCT, 5000)
    doc, _summary, found = _run(data)
    assert set(found) == {"W-LAMINAR-LIMIT"} and exit_code(doc.diagnostics, strict=True) == 3
    data["physics"]["beads"]["accept"] = {"W-LAMINAR-LIMIT": "a test of the acknowledgement"}
    doc, _summary, found = _run(data)
    assert found["W-LAMINAR-LIMIT"].acknowledged == "a test of the acknowledgement"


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
