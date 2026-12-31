# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase fsi.transient2d: the engine's energy check (W-FSI-ENERGY) reaches the document as a run warning.

The shipped start-up example (flap) does not warn and records energy_excess and load_power_per_depth in its summary.
With the check's bound set below zero (a planted trigger, not a physical case) the same document, cut to one step,
warns W-FSI-ENERGY at physics.fsi; --strict ends the run with status 3 and the document's accept lets it pass, as for
the kind's other run warnings.
"""
import json
from pathlib import Path

import pytest

import galerkin._fsi_energy as energy
from simcase import Document, cli, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def _flap(steps=None):
    data = json.loads((EXAMPLES / "fsi_flap_startup.json").read_text(encoding="utf-8"))
    if steps is not None:
        data["study"]["time"]["values"] = data["study"]["time"]["values"][:steps + 1]
    return data


@pytest.fixture(scope="module")
def short_flap():
    return run(Document.from_dict(_flap(1)), verbose=False)


def test_a_sound_start_up_records_its_balance_and_does_not_warn(short_flap):
    assert not [d for d in short_flap.doc.diagnostics if d.code == "W-FSI-ENERGY"]
    summary = short_flap.summary()
    assert summary["energy_excess"]["unit"] == "1" and summary["energy_excess"]["value"] <= energy.ENERGY_EXCESS
    assert summary["load_power_per_depth"]["unit"] == "W/m"
    assert len(summary["load_power_per_depth"]["values"]) == 2
    assert max(summary["load_power_per_depth"]["values"]) > 0.0                # the inflow does work


def test_the_engine_warning_is_a_run_warning_that_strict_stops_and_accept_passes(tmp_path, capsys, monkeypatch):
    for name, value in (("ENERGY_EXCESS", -1.0), ("ENERGY_EXCESS_DRIVEN", -1.0), ("ENERGY_DRIVEN_STEPS", 1)):
        monkeypatch.setattr(energy, name, value)                             # planted: every step passes the bound
    result = run(Document.from_dict(_flap(1)), verbose=False)
    found = [d for d in result.doc.diagnostics if d.code == "W-FSI-ENERGY"]
    assert len(found) == 1 and found[0].path == "physics.fsi" and "W-FSI-ENERGY" in found[0].message
    # one step also parts the interface works (W-FSI-INTERFACE-POWER, a short run's start): accepted in both
    plain, accepted = _flap(1), _flap(1)
    plain["physics"]["fsi"]["accept"] = {"W-FSI-INTERFACE-POWER": "one step"}
    accepted["physics"]["fsi"]["accept"] = {"W-FSI-INTERFACE-POWER": "one step", "W-FSI-ENERGY": "a planted trigger"}
    for name, data, status in (("plain", plain, 3), ("accepted", accepted, 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        assert cli.main(["run", str(path), "-o", str(tmp_path / name), "--strict"]) == status
        assert ("W-FSI-ENERGY" in capsys.readouterr().err) == (status == 3)
