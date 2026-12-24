# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-WAVELENGTH-MESH``, ``W-SKIN-DEPTH`` and ``W-ABSORBING-GUIDE`` of the 3D acoustic, eddy-current and driven Maxwell documents."""
import json
from pathlib import Path

import pytest

from simcase import Document, run
from simcase.cli import main

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
WAVES, SKIN, GUIDE = "W-WAVELENGTH-MESH", "W-SKIN-DEPTH", "W-ABSORBING-GUIDE"
LOSS = "W-CONDUCTOR-LOSS-MESH"


def example(name, **physics):
    data = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    next(iter(data["physics"].values())).update(physics)
    return data


def notes(data, code):
    result = run(Document.from_dict(data), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == code]


def test_a_duct_at_high_frequencies(tmp_path):
    data = example("acoustic_duct")
    result, found = notes(data, WAVES)
    rows = result.summary()["frequencies"]
    assert not found and all(0 < r["wave_speed_error"] < .1 and r["largest_fluid_wave_speed_error"] == pytest.approx(r["wave_speed_error"]) for r in rows)
    high = example("acoustic_duct", frequency={"unit": "Hz", "values": [200, 1000, 1200]})
    result, [note] = notes(high, WAVES)
    assert note.path == "mesh.element_size" and "at 1200 Hz" in note.message and "2 of the frequencies are above the limit" in note.message
    path = tmp_path / "duct.json"
    for accept, code in ({}, 3), ({"accept": {WAVES: "a first look"}}, 0):
        high["physics"]["response"].update(accept)
        path.write_text(json.dumps(high), encoding="utf-8")
        assert main(["run", "--strict", str(path), "--out", str(tmp_path / f"out{code}")]) == code


def test_high_modes_of_a_room():
    data = example("acoustic_box_modes")
    assert not notes(data, WAVES)[1]
    data["mesh"]["element_size"] = "100 mm"
    [note] = notes(data, WAVES)[1]
    assert "modes, from mode" in note.message and "is up to about" in note.message


@pytest.mark.parametrize("name, drive", [("eddy_current_coaxial_line", None), ("induction_rod_in_solenoid", None),
                                         ("transient_eddy3d_coaxial_line_sine", ("line", "conductors", "inner"))])
def test_a_rod_at_ten_times_the_frequency(name, drive):
    """The examples have cells 0.31 skin depths high; the depth falls by sqrt(10)."""
    data = example(name)
    assert not notes(data, SKIN)[1]
    if drive is None:
        next(iter(data["physics"].values()))["frequency"] = "174692 Hz"
    else:
        entry, kind, port = drive
        data["physics"][entry][kind][port]["current"]["frequency"] = "174692 Hz"
        data["study"]["time"]["values"] = data["study"]["time"]["values"][:6]
    [note] = notes(data, SKIN)[1]
    assert note.path == "mesh.element_size" and "conductor 'rod' are 0.99 skin depths high" in note.message
    assert "two meshes can agree and both be wrong" in note.message


@pytest.mark.parametrize("kind", ["em.induction_heating3d", "em.eddy_current3d"])
def test_a_rod_in_a_solenoid_in_cells_of_its_own_size(kind):
    """The current runs around the rod. The frequency is a tenth of the example's, so that the skin depth rule stays silent."""
    data = example("induction_rod_in_solenoid")
    [entry] = data["physics"].values()
    entry.update(type=kind, frequency="1747 Hz")
    if kind == "em.eddy_current3d":
        del entry["prescribed_temperature"]
    assert not notes(data, LOSS)[1]
    [rod] = [f for f in data["geometry"]["components"]["coax"]["features"] if f["name"] == "rod"]
    rod["element_size"] = "1 mm"
    [note] = notes(data, LOSS)[1]
    assert not notes(data, SKIN)[1]
    assert note.path == "mesh.element_size" and "conductor 'rod'" in note.message and "also along the current" in note.message


def test_a_current_that_is_not_a_sine_is_not_judged():
    assert not notes(example("transient_eddy3d_rod_step"), SKIN)[1]


def test_an_absorbing_end_of_a_guide():
    data = example("em_driven3d_dielectric_slab", element_order=1)
    assert not notes(data, GUIDE)[1]
    data["physics"]["guide"].update(ports=["port_in"], absorbing=["port_out"])
    [note] = notes(data, GUIDE)[1]
    assert note.path == "physics.guide.absorbing" and "'port_out' ends a guide with the cross-section of port 'port_in'" in note.message
    assert "about 0.2 of its wave" in note.message
    data["physics"]["guide"]["accept"] = {GUIDE: "the reflection is what we study"}
    assert notes(data, GUIDE)[1][0].acknowledged == "the reflection is what we study"
