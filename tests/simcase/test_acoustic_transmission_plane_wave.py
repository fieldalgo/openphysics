# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``transmission`` of acoustics.thermoviscous2d says when the sound at one of its ends need not be, or is not, a plane wave: a duct of 100 mm that narrows
to 50 mm, and back, against mode matching (the code reviewer's cases). The limits were fixed before the check was written."""
import copy
import json
from pathlib import Path

import pytest

from simcase import Document, run

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "thermoviscous_slit.json"
IMPEDANCE = 1.2043 * 343.2
#: the power of the plane wave that passes the step as a plane wave, by mode matching, the same either way
KNOWN = {1000.0: 0.8603, 1650.0: 0.5921, 1800.0: 0.2591, 2000.0: 0.3791, 2600.0: 0.4750}


def step(frequency, wide="from", length=400, drive="prescribed_acoustic_pressure", **sound):
    data = copy.deepcopy(json.loads(EXAMPLE.read_text(encoding="utf-8")))
    part = data["geometry"]["components"]["slit"]
    part["domain"] = {"xmin": 0, "xmax": length, "ymin": 0, "ymax": 100}
    part["features"] = [{"name": "v", "type": "rect", "x": length // 2 if wide == "from" else 0, "y": 50, "w": length // 2, "h": 50, "material": None}]
    entry = data["physics"]["sound"]
    entry.pop("prescribed_acoustic_pressure")
    entry.update({drive: {"left": "1 Pa" if drive.startswith("pre") else "1 mm/s"}, "specific_acoustic_impedance": {"right": f"{IMPEDANCE!r} Pa s/m"},
                  "slip_walls": ["bottom", "top", "outer"], "transmission": {"from": "left", "to": "right"}, "frequency": frequency, **sound})
    data["mesh"], data["results"] = {"element_size": "8 mm"}, {"save_fields": False, "plots": False}
    result = run(Document.from_dict(data), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == "W-TRANSMISSION-END"]


def hertz(*values):
    return {"unit": "Hz", "values": list(values)}


@pytest.mark.parametrize("wide, length, drive", [("from", 400, "prescribed_acoustic_pressure"), ("from", 800, "prescribed_acoustic_pressure"),
                                                 ("from", 400, "outward_normal_velocity"), ("to", 400, "prescribed_acoustic_pressure")])
def test_above_the_cut_on_of_an_end(wide, length, drive):
    """1716 Hz for 100 mm. The loss at 1800 Hz was 21.6, 2.4 and 1.3 dB in the first three, for 5.87."""
    result, notes = step(hertz(1000, 1800, 2000, 2600), wide, length, drive)
    [note] = [d for d in notes if "above the first cut-on" in d.message]
    assert note.path == f"physics.sound.transmission.{wide}" and "at 1800 Hz and 2 more of the frequencies" in note.message and "1716 Hz" in note.message
    sent = result.transmission()[1]
    assert sent[0] == pytest.approx(KNOWN[1000.0], rel=2e-3) and abs(sent[1] / KNOWN[1800.0] - 1) > 0.3


@pytest.mark.parametrize("wide", ["from", "to"])
def test_just_below_the_cut_on(wide):
    """At 1650 Hz the other shape has not died out over 0.2 m: the coefficient is 4 to 6 % off. At 1000 Hz it is right, and nothing is said."""
    result, notes = step(hertz(1650), wide)
    [note] = notes
    assert note.path == f"physics.sound.transmission.{wide}" and "is not a plane wave: its uneven part is" in note.message
    assert 0.03 < result.transmission()[1][0] / KNOWN[1650.0] - 1 < 0.07
    result, notes = step(hertz(1000), wide)
    assert not notes and result.transmission()[1][0] == pytest.approx(KNOWN[1000.0], rel=2e-3)


@pytest.mark.parametrize("at, gap, warned", [(10, 30, True), (30, 10, True), (300, 30, False)])
@pytest.mark.parametrize("friction", [False, True])
def test_an_obstacle_close_to_an_end_with_a_prescribed_pressure(at, gap, warned, friction):
    """A wall 5 mm thick that leaves a gap at the floor, far below the cut-on: 10 mm from the end the loss at 800 Hz is 1.6 dB for 2.8 dB far away."""
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    part, entry = data["geometry"]["components"]["slit"], data["physics"]["sound"]
    part["domain"] = {"xmin": 0, "xmax": at + 205, "ymin": 0, "ymax": 100}
    part["features"] = [{"name": "v", "type": "rect", "x": at, "y": gap, "w": 5, "h": 100 - gap, "material": None}]
    entry.update(frequency=hertz(300, 800), specific_acoustic_impedance={"right": f"{IMPEDANCE!r} Pa s/m"}, slip_walls=["bottom", "top", "outer"])
    if friction:
        entry.pop("slip_walls")
    data["mesh"], data["results"] = {"element_size": "5 mm"}, {"save_fields": False, "plots": False}
    result = run(Document.from_dict(data), verbose=False)
    notes = [d for d in result.doc.diagnostics if d.code == "W-TRANSMISSION-END"]
    assert len(notes) == warned and all(n.path == "physics.sound.transmission.from" and "1 more of the frequencies" in n.message for n in notes)
    assert (result.transmission()[2][1] < 2.4) == (gap == 30 and at == 10)


def test_the_limit_against_the_error():
    """Wherever the coefficient is off by more than 2 %, something is said (1690 Hz: 0.4535 by mode matching)."""
    for length in (400, 800):
        result, notes = step(hertz(1690), "from", length)
        sent = result.transmission()[1][0]
        assert abs(sent / 0.4535 - 1) > 0.02 and len(notes) == 1


def test_bands_and_accept():
    """The band of 2000 Hz: its average is made of coefficients that assume a plane wave."""
    result, notes = step({"bands": {"from": "2000 Hz", "to": "2000 Hz", "frequencies_per_band": 6}}, "from", accept={"W-TRANSMISSION-END": "a look above the cut-on"})
    [note] = [n for n in notes if "above the first cut-on" in n.message]
    assert "the band averages made of it are no better" in note.message and "transmission" in result.bands()
    assert all(n.acknowledged == "a look above the cut-on" for n in notes)


@pytest.mark.parametrize("model", ["resolved", "boundary_layer"])
def test_a_straight_duct_with_friction_is_silent(model):
    """No step: walls that hold the gas make the sound uneven by 2 % at most, up to 0.93 of the cut-on."""
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    data["geometry"]["components"]["slit"]["domain"] = {"xmin": 0, "xmax": 400, "ymin": 0, "ymax": 100}
    entry = data["physics"]["sound"]
    entry.pop("slip_walls")
    entry.update(wall_model=model, frequency=hertz(1000, 1600), specific_acoustic_impedance={"right": f"{IMPEDANCE!r} Pa s/m"})
    data["mesh"], data["results"] = {"element_size": "8 mm"}, {"save_fields": False, "plots": False}
    result = run(Document.from_dict(data), verbose=False)
    assert not [d for d in result.doc.diagnostics if d.code == "W-TRANSMISSION-END"]
    assert max(uneven.max() for _cut, uneven in result.plane_ends().values()) < 0.03


@pytest.mark.parametrize("name", ["thermoviscous_slit", "porous_lined_duct", "perforated_lined_duct"])
def test_the_shipped_documents_are_silent(name):
    data = json.loads(EXAMPLE.with_name(f"{name}.json").read_text(encoding="utf-8"))
    result = run(Document.from_dict(data), verbose=False)
    assert not [d for d in result.doc.diagnostics if d.code == "W-TRANSMISSION-END"]
    assert max(uneven.max() for _cut, uneven in result.plane_ends().values()) < 0.05
