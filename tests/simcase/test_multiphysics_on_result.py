# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``multiphysics.run(doc, on_result=...)``: each physics result is handed over as soon as it is solved.

A caller that ends a run from its progress callback had nothing to keep: the results were the run's own until it
returned. ``on_result(name, result)`` hands each one over before that physics' ``physics_finished`` event.

Checks fixed before the code:

- OR1: without ``on_result`` the run is what it was: the same events in the same order, every array the same
  bytes, the coupling records and the summaries without timing the same as a run with it.
- OR2: with it, one call per physics in the solve order, each before that physics' ``physics_finished`` event,
  with the object the returned ``results[name]`` holds.
- OR3: an exception raised in ``on_result`` ends the run with that exception; no later physics is started.
- OR4: a run ended from ``on_event`` after a physics has finished leaves the results handed over so far, and they
  are the ones a whole run gives, bit for bit.
- OR5: the members of an accepted loop are handed over once each when the loop has converged, before
  ``loop_finished``.
"""

import copy
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, multiphysics, registry

from multiphysics_fixtures import relay_document, relay_kind

CHAIN = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "multiphysics_joule_thermoelastic_bar3d.json"


def chain():
    return Document.from_dict(json.loads(CHAIN.read_text(encoding="utf-8")))


def without_timing(value):
    if isinstance(value, dict):
        return {k: without_timing(v) for k, v in value.items() if k != "timing"}
    if isinstance(value, list):
        return [without_timing(v) for v in value]
    return value


def same_arrays(one, other):
    a, b = one.arrays(), other.arrays()
    assert list(a) == list(b)
    for name in a:
        assert a[name].dtype == b[name].dtype and a[name].shape == b[name].shape, name
        assert a[name].tobytes() == b[name].tobytes(), name


def test_or1_without_the_hook_the_run_is_what_it_was():
    plain_events, hooked_events, handed = [], [], []
    plain = multiphysics.run(chain(), verbose=False, on_event=plain_events.append)
    hooked = multiphysics.run(chain(), verbose=False, on_event=hooked_events.append,
                              on_result=lambda name, result: handed.append(name))
    strip = lambda events: [{k: v for k, v in e.items() if k != "seconds"} for e in events]
    assert strip(plain_events) == strip(hooked_events)
    assert [e["event"] for e in plain_events] == ["physics_preparing"] * 3 + ["physics_started", "physics_finished"] * 3
    assert all(isinstance(e["seconds"], float) for e in plain_events if e["event"] == "physics_finished")
    assert list(plain.results) == list(hooked.results) == ["dc", "heat", "structure"] == handed
    for name in plain.results:
        same_arrays(plain.results[name], hooked.results[name])
    assert plain.couplings == hooked.couplings and plain.solve_order == hooked.solve_order
    assert without_timing(plain.summary()) == without_timing(hooked.summary())
    assert sorted(plain.timings) == sorted(hooked.timings)
    bare = multiphysics.run(chain(), verbose=False)                         # neither callback
    for name in plain.results:
        same_arrays(plain.results[name], bare.results[name])


def test_or2_each_result_is_handed_over_before_its_finished_event():
    trace = []
    result = multiphysics.run(chain(), verbose=False,
                              on_event=lambda e: trace.append((e["event"], e["physics"])),
                              on_result=lambda name, res: trace.append(("result", name, res)))
    assert [(t[0], t[1]) for t in trace] == [
        ("physics_preparing", "dc"), ("physics_preparing", "heat"), ("physics_preparing", "structure"),
        ("physics_started", "dc"), ("result", "dc"), ("physics_finished", "dc"),
        ("physics_started", "heat"), ("result", "heat"), ("physics_finished", "heat"),
        ("physics_started", "structure"), ("result", "structure"), ("physics_finished", "structure")]
    for step in trace:
        if step[0] == "result":
            assert step[2] is result.results[step[1]]


def test_or3_an_exception_in_the_hook_ends_the_run_with_it():
    class Mine(Exception):
        pass
    started = []

    def hook(name, result):
        if name == "heat":
            raise Mine("kept by the caller")
    with pytest.raises(Mine, match="kept by the caller"):
        multiphysics.run(chain(), verbose=False, on_result=hook,
                         on_event=lambda e: started.append(e["physics"]) if e["event"] == "physics_started" else None)
    assert started == ["dc", "heat"]                                       # structure never started


def test_or4_a_run_ended_from_on_event_leaves_what_was_solved():
    class Stop(Exception):
        pass
    kept = {}

    def on_event(event):
        if (event["event"], event["physics"]) == ("physics_finished", "heat"):
            raise Stop
    with pytest.raises(Stop):
        multiphysics.run(chain(), verbose=False, on_event=on_event, on_result=kept.__setitem__)
    assert list(kept) == ["dc", "heat"]
    whole = multiphysics.run(chain(), verbose=False)
    for name in kept:
        same_arrays(kept[name], whole.results[name])
        assert without_timing(kept[name].summary()) == without_timing(whole.results[name].summary())


def test_or5_the_members_of_a_loop_are_handed_over_when_it_has_converged(monkeypatch):
    registry.kinds()
    monkeypatch.setitem(registry._KINDS, "test.relay", relay_kind("test.relay"))
    loop = {"physics": ["a", "b"], "method": "fixed_point", "max_iterations": 300, "relaxation": 0.5,
            "tolerance": {"port": "a.y", "norm": "max_abs", "value": "1e-10 K"}}
    tree = relay_document({"a": ("test.relay", 0.5, 1), "b": ("test.relay", 0.5, 2)},
                          {"ab": ("a.y", "b.x"), "ba": ("b.y", "a.x")}, [loop])
    trace = []
    result = multiphysics.run(Document.from_dict(copy.deepcopy(tree)), verbose=False,
                              on_event=lambda e: trace.append(e["event"]),
                              on_result=lambda name, res: trace.append(("result", name, res)))
    assert trace[0] == "loop_started" and trace[-1] == "loop_finished"
    assert [t[1] for t in trace[-3:-1]] == ["a", "b"] and set(trace[1:-3]) == {"loop_iteration"}
    for _kind, name, res in trace[-3:-1]:
        assert res is result.results[name]
    plain = multiphysics.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)
    for name in ("a", "b"):
        assert np.array_equal(plain.results[name].y, result.results[name].y)
    assert plain.loops == result.loops
