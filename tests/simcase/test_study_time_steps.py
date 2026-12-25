# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``study.time`` by ``start``, ``stop`` and ``steps``: the same instants, bit for bit, as the decimal list written out (criteria
registered 2026-12-24, before the code)."""
import copy
import importlib
import json
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, resolve, run
from simcase.resolve import listed_times
from simcase.results_common import log_header

EXAMPLES = {path.stem: json.loads(path.read_text(encoding="utf-8"))
            for path in sorted((Path(__file__).resolve().parents[2] / "examples" / "simcase").glob("*.json"))}
# flow.compressible2d ships with a single study only: the same march with its end among study times
EXAMPLES["compressible_transient"] = wedge = copy.deepcopy(EXAMPLES["compressible_wedge_oblique_shock"])
(_end, _unit), = [entry.pop("end_time").split() for entry in wedge["physics"].values()]
wedge["study"] = {"type": "transient", "time": {"unit": _unit, "values": [0, float(_end)/2, float(_end)]}}
NAME = "transient_channel_startup"
#: steps of a kind whose example needs one time per value of a list, the end of a source among its times, or whole rotor pitches
STEPS = {"thermal.phase_change2d": 800, "mechanics.transient_thermoelastic3d": 180, "thermoelectric.transient3d": 140,
         "em.rotating_machine2d": 48}


def transients():
    """``{physics type: a shipped example with a transient study}``."""
    found = {}
    for name, doc in EXAMPLES.items():
        if (doc.get("study") or {}).get("type") == "transient":
            found.setdefault(next(iter(doc["physics"].values()))["type"], name)
    return found


def timed(name, time):
    """The shipped example with ``time`` for its study times; what else stands beside them stays."""
    doc = copy.deepcopy(EXAMPLES[name])
    beside = {k: v for k, v in doc["study"]["time"].items() if k not in ("unit", "values")}
    doc["study"]["time"] = {**time, **beside}
    return doc


def both(name, steps):
    """The example over its own span in ``steps`` equal steps: the times written out, and by steps."""
    time = EXAMPLES[name]["study"]["time"]
    first, last = (Decimal(str(time["values"][i])) for i in (0, -1))
    values = [float(first + (last - first)*k/steps) for k in range(steps + 1)]
    return (timed(name, {"unit": time["unit"], "values": values}),
            timed(name, {"unit": time["unit"], "start": float(first), "stop": float(last), "steps": steps}))


def test_random_decimal_grids_are_the_list_bit_for_bit():
    rng = np.random.default_rng(20261224)
    base = copy.deepcopy(EXAMPLES[NAME])
    for _ in range(100):
        unit = str(rng.choice(["s", "ms", "us", "ns", "min"]))
        steps, step = int(rng.integers(1, 60)), Decimal(int(rng.integers(1, 1000)))/10**int(rng.integers(0, 4))
        first = Decimal(int(rng.integers(0, 50)))/10
        listed = [float(first + step*k) for k in range(steps + 1)]
        base["study"]["time"] = {"unit": unit, "values": listed}
        written = Document.from_dict(base).si["study"]["time"]
        base["study"]["time"] = {"unit": unit, "start": listed[0], "stop": listed[-1], "steps": steps}
        assert Document.from_dict(base).si["study"]["time"] == written


@pytest.mark.parametrize("kind, name", transients().items(), ids=list(transients()))
def test_every_transient_kind_reads_the_same_document(kind, name):
    steps = STEPS.get(kind, 40)
    values, by_steps = (Document.from_dict(doc) for doc in both(name, steps))
    assert by_steps.si == values.si
    assert len(by_steps.si["study"]["time"]) == steps + 1


@pytest.mark.parametrize("name", ["transient_thermal_uniform", NAME, "transient_eddy_coil_over_plate", "moisture_compound3d"])
def test_the_results_are_the_same_bit_for_bit(name, tmp_path):
    fields = []
    for label, doc in zip(("values", "steps"), both(name, 10)):
        run(Document.from_dict(doc), verbose=False).save(tmp_path/label)
        with np.load(tmp_path/label/"fields.npz", allow_pickle=False) as saved:
            fields.append({k: saved[k] for k in saved.files})
        written = json.loads((tmp_path/label/"model.json").read_text(encoding="utf-8"))
        assert written["study"]["time"] == doc["study"]["time"]             # the saved document stays as written
    assert set(fields[0]) == set(fields[1])
    assert all(v.dtype == fields[1][k].dtype and v.tobytes() == fields[1][k].tobytes() for k, v in fields[0].items()
               if k != "metadata_json")


def test_the_log_says_how_many_times_there_are():
    values, by_steps = (Document.from_dict(doc) for doc in both(NAME, 200))
    assert "200 steps from 0.0 to 2.5 s, 201 times" in log_header(by_steps)
    assert "201 times" not in log_header(values)


GOOD = {"unit": "s", "start": 0, "stop": 1, "steps": 4}


@pytest.mark.parametrize("change, code, path", [
    ({"values": [0, 1]}, "E-CONTRACT", "study.time.values"),
    ({"count": 5}, "E-KEY-UNKNOWN", "study.time.count"),
    ({"start": None}, "E-KEY-MISSING", "study.time.start"),
    ({"stop": None}, "E-KEY-MISSING", "study.time.stop"),
    ({"steps": None}, "E-KEY-MISSING", "study.time.steps"),
    ({"unit": None}, "E-UNIT-MISSING", "study.time.unit"),
    ({"start": 1e16, "stop": 1e16 + 2}, "E-DOMAIN", "study.time.steps"),
    ({"unit": "m"}, "E-UNIT-DIMENSION", "study.time.unit"),
    ({"steps": 4.0}, "E-VALUE-FORM", "study.time.steps"),
    ({"steps": True}, "E-VALUE-FORM", "study.time.steps"),
    ({"steps": 0}, "E-DOMAIN", "study.time.steps"),
    ({"steps": 1_000_001}, "E-DOMAIN", "study.time.steps"),
    ({"start": "0 s"}, "E-VALUE-FORM", "study.time.start"),
    ({"start": -1}, "E-DOMAIN", "study.time.start"),
    ({"stop": 0}, "E-DOMAIN", "study.time.stop")], ids=lambda v: str(v) if isinstance(v, dict) else "")
def test_refusals_name_the_code_and_the_key(change, code, path):
    time = {k: v for k, v in {**GOOD, **change}.items() if v is not None}
    with pytest.raises(Exception) as caught:
        Document.from_dict(timed(NAME, time))
    assert (caught.value.code, caught.value.path) == (code, path)


@pytest.mark.parametrize("route, name", [("/api/thermal/transient/validate", "transient_thermal_uniform"),
                                         ("/api/thermal/transient/validate", "transient_thermal_regions"),
                                         ("/api/model3d/check", "transient_plate")])
def test_studio_checks_a_heat_document_by_steps_as_it_does_the_list(route, name):
    client = pytest.importorskip("fastapi.testclient").TestClient(pytest.importorskip("simcase.studio.server").app)
    beside = {"client_revision": 0, "request_seq": 1} if route.startswith("/api/thermal") else {}
    answers = [client.post(route, json={"doc": doc, **beside}) for doc in both(name, 10)]
    assert [a.status_code for a in answers] == [200, 200]
    listed, by_steps = ({k: v for k, v in a.json().items() if k not in ("doc", "summary")} for a in answers)   # as written
    assert by_steps == listed and listed["ok"]


@pytest.mark.parametrize("kind", resolve.TIME_LIMITS)
def test_too_many_steps_are_refused_before_the_times_are_formed(kind, monkeypatch):
    module, constant = resolve.TIME_LIMITS[kind]
    most, name = getattr(importlib.import_module(f"simcase.{module}"), constant), transients()[kind]
    stop = EXAMPLES[name]["study"]["time"]["values"][-1]
    unit = EXAMPLES[name]["study"]["time"]["unit"]
    # the type's own check refuses one time more in a list: the limit here is its limit
    with pytest.raises(Exception, match=f"at most {most}|at most {most:,}"):
        Document.from_dict(timed(name, {"unit": unit, "values": [stop*k/most for k in range(most + 1)]}))
    monkeypatch.setattr(resolve.Instants, "floats", lambda self: pytest.fail("the times were formed"))
    with pytest.raises(Exception, match="takes at most") as caught:
        Document.from_dict(timed(name, {"unit": unit, "start": 0, "stop": stop, "steps": most}))
    assert (caught.value.code, caught.value.path) == ("E-DOMAIN", "study.time.steps")


def test_the_exact_instants_are_a_sequence():
    instants = resolve.Instants(Fraction(1, 10), Fraction(1, 2), 3)
    assert list(instants) == [Fraction(1, 10), Fraction(7, 30), Fraction(11, 30), Fraction(1, 2)] and instants[-1] == Fraction(1, 2)
    assert instants[1:3] == [Fraction(7, 30), Fraction(11, 30)] and instants.floats() == [float(t) for t in instants]
    with pytest.raises(IndexError):
        instants[4]


def test_the_authored_times_are_listed_in_their_own_unit():
    assert listed_times({"unit": "ms", "start": 0, "stop": 1, "steps": 4}) == [0, 0.25, 0.5, 0.75, 1]
    assert listed_times({"unit": "ms", "start": 0.1, "stop": 0.4, "steps": 3}) == [0.1, 0.2, 0.3, 0.4]
    assert listed_times({"unit": "ms", "values": [0, 3]}) == [0, 3]
    for bad in (None, {}, {**GOOD, "steps": 10**7}, {**GOOD, "steps": 2.0}, {**GOOD, "stop": float("nan")}, {**GOOD, "stop": "1"}):
        assert listed_times(bad) is None
