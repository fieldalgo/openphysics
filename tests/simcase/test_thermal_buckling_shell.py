# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-THERMAL-BUCKLING`` of laminated plates and shells under a temperature."""
import json
import math
from pathlib import Path
import re

import numpy as np
import pytest

from simcase import Document, _thermal_buckling_shell as shell, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
CODE = "W-THERMAL-BUCKLING"
SIDES = ("left", "right", "bottom", "top")


def plate(change, width=100, thickness=1, cells=(10, 10), sides=SIDES, **physics):
    """A copper plate 100 mm long, clamped and kept from moving in at ``sides``."""
    return {"openphysics": "0.3", "name": "plate",
            "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": width}},
            "materials": {"copper": {"youngs_modulus": "117 GPa", "poisson_ratio": .34, "linear_expansion_coefficient": "17 ppm/K"},
                          "sheet": {"laminate": {"symmetry": "none", "plies": [{"material": "copper", "thickness": f"{thickness} mm"}]}}},
            "mesh": {"subdivision_count": list(cells)},
            "physics": {"plate": {"type": "mechanics.plate2d", "laminate": "sheet", "supports": dict.fromkeys(sides, "clamped"),
                                  "membrane_supports": dict.fromkeys(sides, "fixed"), "temperature_change": f"{change} K", **physics}}}


@pytest.mark.parametrize("cells", [(4, 2), (6, 3), (3, 3)])
def test_few_cells_do_not_make_a_plate_buckle_early(cells):
    """On them the factor is down to half of what it is. 100 x 20 x 0.5 mm, 82.4 K."""
    assert not told(plate(.9*82.4, 20, .5, cells)) and share(*told(plate(1.1*82.4, 20, .5, cells))) == pytest.approx(1/1.1, rel=.05)


@pytest.mark.parametrize("radius, thickness, critical", [(200, .1, 16.9), (100, .1, 32.9), (50.1, .1, 64.2), (100, .03, 9.5)])
def test_long_cells_do_not_hold_a_thin_cylinder(radius, thickness, critical, monkeypatch):
    """On 4 cells to a side it holds 4 to 24 times what it does on 48, whose temperature is ``critical``."""
    from simcase import mechanics_shell
    for cells in ((4, 4), (12, 4)) if radius == 200 else ((4, 4),):
        def data(change):
            tree = curved(change)
            tree["materials"]["sheet"]["laminate"]["plies"][0]["thickness"] = f"{thickness} mm"
            tree["mesh"]["subdivision_count"], tree["physics"]["plate"]["surface"]["radius"] = list(cells), f"{radius} mm"
            return tree
        assert share(*told(data(1.4*critical))) == pytest.approx(1/1.4, rel=.1)
        assert not told(data(.8*critical)) and not told(data(.8*critical), "W-CHECK-FAILED")
    asked, whole = [], shell._may_buckle
    monkeypatch.setattr(shell, "_may_buckle", lambda *a: asked.append(1) or whole(*a))
    assert not told(data(.8*critical)) and len(asked) == 1
    cells = (2, 2)                                                       # too long to say anything where the sheet is thinnest
    assert told(data(1.4*critical)) and len(asked) == (1 if radius*thickness < 6 else 2)
    cells = (4, 4)
    monkeypatch.setattr(mechanics_shell, "MOST_FINER", 10)
    [note] = told(data(1.4*critical), "W-CHECK-FAILED")
    assert "too long for this curved shell" in note.message and not told(data(.01*critical), "W-CHECK-FAILED")


def curved(change, **physics):
    """The same sheet as a part of a cylinder of 200 mm radius."""
    data = plate(change)
    entry = data["physics"]["plate"]
    del entry["supports"], entry["membrane_supports"]
    entry.update(type="mechanics.shell3d", surface={"type": "cylinder", "radius": "200 mm"}, material_axis=[1, 0, 0],
                 held={side: ["clamped"] for side in SIDES}, **physics)
    return data


def told(data, code=CODE):
    return [d for d in run(Document.from_dict(data), verbose=False).doc.diagnostics if d.code == code]


def share(diagnostic):
    return float(re.search(r"about ([\d.]+) times", diagnostic.message)[1])


@pytest.mark.parametrize("width, thickness, cells, sides, critical", [
    (100, 1, (12, 12), SIDES, 5.33*math.pi**2*.01**2/(12*1.34*17e-6)), (100, .2, (12, 12), SIDES, 5.33*math.pi**2*.002**2/(12*1.34*17e-6)),
    (10, .5, (30, 4), SIDES[:2], math.pi**2/3*.005**2/17e-6), (20, 1, (20, 4), SIDES[:2], math.pi**2/3*.01**2/17e-6)])
def test_plates_and_strips_against_the_closed_forms(width, thickness, cells, sides, critical):
    """19.2 K, 0.77 K, 4.84 K and 19.4 K: told at 1.25 times that, silent at 0.8 times."""
    [note] = told(plate(1.25*critical, width, thickness, cells, sides))
    assert note.path == "physics.plate" and share(note) == pytest.approx(.8, rel=.05) and "mechanics.shell_large_displacement3d" in note.message
    for calm in (.8*critical, -5*critical):
        assert not told(plate(calm, width, thickness, cells, sides))


def test_the_solve_and_the_second_mesh_are_spared(monkeypatch):
    """Without a temperature nothing is looked at; far from buckling one mesh is enough."""
    seen, whole = [], shell.factor
    monkeypatch.setattr(shell, "factor", lambda *a: seen.append(len(a[0].triangles)) or whole(*a))
    data = plate(10)
    del data["physics"]["plate"]["temperature_change"]
    data["physics"]["plate"]["gauge_pressure"] = "100 Pa"
    assert not told(data) and not seen
    assert not told(plate(5)) and len(seen) == 1
    assert told(plate(60)) and len(seen) == 2
    assert told(plate(20.5)) and seen[2:] == [200, 800]


def test_a_curved_shell():
    """It holds more than the flat plate, which buckles at 19 K, and its frame turns from cell to cell."""
    [note] = told(curved(400))
    found = 400*share(note)
    assert 40 < found < 380 and "shell" in note.message
    assert not told(curved(.8*found))


def test_other_loads_stay_as_they_are():
    """Sides pushed together take up part of the strain: what is left is the temperature's. Beyond it the push alone buckles the
    strip, unless it is cooled."""
    strip = plate(0, 10, .5, (30, 4))
    entry = strip["physics"]["plate"]
    del entry["supports"], entry["membrane_supports"]
    critical = math.pi**2/3*.005**2

    def pushed(part, change):
        entry.update(type="mechanics.shell3d", surface={"type": "plane"}, material_axis=[1, 0, 0], temperature_change=f"{change} K",
                     held={"left": ["clamped"], "right": {"ux": f"{-part*critical*100} mm", **dict.fromkeys(("uy", "uz"), "0 mm"),
                                                         **dict.fromkeys(("rx", "ry", "rz"), "0 rad")}})
        return told(json.loads(json.dumps(strip)))
    warm = critical/17e-6
    [note] = pushed(.5, warm)
    assert share(note) == pytest.approx(.5, rel=.1) and "other loads as they are" in note.message
    assert not pushed(-.5, warm)
    [alone] = pushed(1.5, 1)
    assert "the other loads alone buckle this shell" in alone.message
    [alone] = pushed(1.5, -.2*warm)
    assert "alone buckle" in alone.message
    assert not pushed(1.5, -warm)
    [alone] = pushed(3, -1.7*warm)                                             # held at 1.4 times this cooling, not at the cooling itself
    assert "alone buckle" in alone.message


def test_a_check_that_fails_or_cannot_settle(monkeypatch):
    from simcase import mechanics_shell

    def fails(*a):
        raise RuntimeError("no")
    with monkeypatch.context() as patch:
        patch.setattr(shell, "factor", fails)
        [note] = told(plate(20), "W-CHECK-FAILED")
        assert "Whether the temperature buckles it" in note.message and "(RuntimeError: no)" in note.message
    monkeypatch.setattr(mechanics_shell, "MOST_FINER", 10)
    [note] = told(plate(15), "W-CHECK-FAILED")
    assert "twice the cells is too large" in note.message
    [note] = told(plate(20.5))
    assert "twice the cells is too large" in note.message


def test_results_and_accept():
    data = plate(40, accept={CODE: "the bend is wanted"})
    [note] = told(data)
    assert note.acknowledged == "the bend is wanted"
    for name in ("plate_laminate_reserve",):
        assert not told(json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8")))
    assert np.isfinite(run(Document.from_dict(data), verbose=False).peak())
