# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``I-VERY-HOT``: a note where a heat solve answers above 4000 K, as a voltage in V for mV makes it (criteria registered
2026-12-25, before the code)."""
import copy
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from simcase import Document, run, very_hot
from simcase.cli import main

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
#: {example: the driving values that are made 1000 times larger}
DRIVEN = {"joule_strip3d": ["prescribed_electric_potential"], "joule_strip_warmup3d": ["prescribed_electric_potential"],
          "joule_rectangle": ["prescribed_electric_potential"], "induction_rod_axisymmetric": ["coils"], "induction_rod_in_solenoid": ["coils"],
          "thermal_chip_stack3d": ["heat_source_density"], "thermal_regions": ["heat_source_density"],
          "thermal_chip_warmup3d": ["heat_source_density"], "thermoelectric_contact_cooling": ["prescribed_electric_potential", "inward_current"],
          "phase_change_paraffin_in_aluminium": ["inward_heat_flux"]}


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def larger(value):
    """A thousand times every quantity string; of a coil, its current only."""
    if isinstance(value, dict):
        return {k: larger(v) if "current" in value and k == "current" or "current" not in value else v for k, v in value.items()}
    number, _space, unit = value.partition(" ")
    return f"{float(number)*1e3:.12g} {unit}"


def driven(name):
    doc = example(name)
    (entry,) = doc["physics"].values()
    entry.update({key: larger(entry[key]) for key in DRIVEN[name] if key in entry})
    return doc


def notes(doc):
    return [d for d in doc.diagnostics if d.code == very_hot.CODE]


@pytest.mark.parametrize("name", DRIVEN)
def test_a_thousandfold_drive_is_told_once_and_stays_in_the_summary(name):
    result = run(Document.from_dict(driven(name)), verbose=False)
    (found,) = notes(result.doc)
    hottest = float(np.max(very_hot._temperature(result)))
    told = float(str(found.message).split(" K:")[0].rsplit(" ", 1)[1].replace(",", ""))
    assert hottest > very_hot.LIMIT and told == pytest.approx(hottest, rel=6e-3)
    assert found.severity == "info" and found.path == f"physics.{next(iter(example(name)['physics']))}"
    assert all(key in str(found.message) for key in DRIVEN[name] if key in next(iter(driven(name)["physics"].values())))
    assert ("does not melt" in str(found.message)) == ("phase_change" not in name)
    assert [d["code"] for d in result.summary()["diagnostics"]].count(very_hot.CODE) == 1


@pytest.mark.parametrize("name", DRIVEN)
def test_the_example_itself_says_nothing(name):
    assert not notes(run(Document.from_dict(example(name)), verbose=False).doc)


def hot(temperature, kind="thermal.transient3d", **entry):
    doc = SimpleNamespace(si={"physics": {"heat": {"type": kind, **entry}}}, diagnostics=[])
    very_hot.note(SimpleNamespace(doc=doc, temperature=np.asarray(temperature, dtype=float)))
    return doc.diagnostics


def test_the_limit_any_time_and_what_the_document_gives():
    assert not hot([[300.0, 4000.0]]) and len(hot([[300.0, 4000.1]])) == 1
    assert len(hot([[300.0, 300.0], [300.0, 5000.0], [300.0, 310.0]])) == 1          # not at the last time
    for given in ({"prescribed_temperature": {"left": 4500.0}}, {"convection": {"left": {"ambient_temperature": [300.0, 4500.0]}}},
                  {"initial_temperature": 4500.0}):
        assert not hot([5000.0], **given)
    assert len(hot([5000.0], prescribed_temperature={"left": 300.0}, heat_source_density={"chip": 1e12})) == 1


@pytest.mark.parametrize("kind", [*very_hot.FLUIDS, "flow.compressible2d", "flow.stokes2d"])
def test_a_fluid_is_not_told_about_solids(kind):
    assert not hot([9000.0], kind=kind)


def test_the_command_line_prints_it_and_strict_does_not_stop(tmp_path, capsys):
    path = tmp_path / "hot.json"
    path.write_text(json.dumps(driven("joule_rectangle")), encoding="utf-8")
    assert main(["run", str(path), "--out", str(tmp_path / "out"), "--strict"]) == 0
    printed = capsys.readouterr().out
    assert printed.count(very_hot.CODE) == 1 and "notes on the run:" in printed and "warnings raised by the run:" not in printed
    summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert [d["code"] for d in summary["diagnostics"]].count(very_hot.CODE) == 1


def test_a_thermoelastic_plate_is_told_too():
    doc = copy.deepcopy(example("thermoelastic_regions"))
    (entry,) = doc["physics"].values()
    entry["heat_source_density"] = {"aluminium": "1e13 W/m^3"}
    result = run(Document.from_dict(doc), verbose=False)
    assert len(notes(result.doc)) == 1
