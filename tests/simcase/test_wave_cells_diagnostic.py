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
    # one note, though galerkin says so too: the judgement of the solved loss takes its place (simcase.skin_depth)
    assert note.path == "mesh.element_size" and "where region 'rod' carries its loss" in note.message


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


def test_an_end_of_impedance_rho_c_in_a_wide_duct():
    """The example's duct is 0.2 m wide and carries more than plane waves from 857 Hz on; a side wall that moves drives them."""
    data = example("acoustic_duct", frequency={"unit": "Hz", "values": [300, 1000]})
    assert not notes(data, GUIDE)[1]
    data["physics"]["response"]["outward_normal_velocity"] = {"left": "1 mm/s"}
    [note] = notes(data, GUIDE)[1]
    assert note.path == "physics.response.specific_acoustic_impedance" and "at 1000 Hz the end 'z1', with the impedance rho c, sends back about" in note.message
    data["physics"]["response"]["accept"] = {GUIDE: "the face is a sheet of 412 Pa s/m"}
    assert notes(data, GUIDE)[1][0].acknowledged


def test_five_open_sides_of_a_box_give_one_note():
    """The reviewer's box of air with five sides of impedance rho c. One name for all of them: tests/galerkin/test_acoustic_ends.py."""
    data = example("acoustic_duct", outward_normal_velocity={"z0": "1 mm/s"}, frequency={"unit": "Hz", "values": [800]})
    duct = data["geometry"]["components"]["duct"]
    duct["domain"] = {"xmin": 0, "xmax": 400, "ymin": 0, "ymax": 400, "zmin": 0, "zmax": 200}
    duct["features"][0]["layers"][0]["thickness"] = 200
    data["mesh"]["element_size"] = "40 mm"
    data["physics"]["response"]["specific_acoustic_impedance"] = dict.fromkeys(("left", "right", "bottom", "top", "z1"), "411.6 Pa s/m")
    [note] = notes(data, GUIDE)[1]
    assert "The same holds for" in note.message and "of the frequencies" not in note.message and "acoustic:" not in note.message


def test_an_absorbing_end_of_a_guide():
    data = example("em_driven3d_dielectric_slab", element_order=1)
    assert not notes(data, GUIDE)[1]
    data["physics"]["guide"].update(ports=["port_in"], absorbing=["port_out"])
    [note] = notes(data, GUIDE)[1]
    assert note.path == "physics.guide.absorbing" and "'port_out' ends a guide with the cross-section of port 'port_in'" in note.message
    assert "about 0.2 of its wave" in note.message
    data["physics"]["guide"]["accept"] = {GUIDE: "the reflection is what we study"}
    assert notes(data, GUIDE)[1][0].acknowledged == "the reflection is what we study"
