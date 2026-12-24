# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SMALL-STRAIN`` and ``W-FEW-TIME-STEPS``: linear documents whose own result breaks what they assume."""
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, _small_strain, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def found(data, code="W-SMALL-STRAIN"):
    return [d for d in run(Document.from_dict(data), verbose=False).doc.diagnostics if d.code == code]


def bar(shear):
    data = example("elastic_plate")
    data["geometry"]["domain"].update(xmax=100.0, ymax=10.0)
    data["physics"]["plate"].update(youngs_modulus="200 GPa", traction={"right": ["0 MPa", f"{shear} MPa"]},
                                    prescribed_displacement={"left": {"x": "0 mm", "y": "0 mm"}})
    data["mesh"]["subdivision_count"] = [80, 8]
    return data


def test_a_bar_that_bends_far():
    """The tip moves by 95 % and by 8 % of the length."""
    [note] = found(bar(-500))
    assert note.path == "physics.plate" and "turns by 1.4 rad and strains by 13 %" in note.message
    assert not found(bar(-42))
    data = bar(-500)
    data["physics"]["plate"]["accept"] = {"W-SMALL-STRAIN": "only the shape is wanted"}
    assert found(data)[0].acknowledged == "only the shape is wanted"


def test_rotation_and_strain_of_a_given_displacement():
    """A rigid turn, a stretch, and one cell of 200 that alone is strained."""
    from galerkin.mesh import rectangle_mesh
    from galerkin.mesh3d import box_mesh
    solid = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    turned = np.cross([0, 0, .2], solid.nodes)
    assert _small_strain.deformation(solid.nodes, solid.tets, turned) == pytest.approx((.2, 0), abs=1e-12)
    assert _small_strain.deformation(solid.nodes, solid.tets, solid.nodes*[.07, 0, 0]) == pytest.approx((0, .07), abs=1e-12)
    flat = rectangle_mesh(1.0, 1.0, 10, 10)
    lone = flat.nodes*0
    lone[0] = .05
    assert _small_strain.deformation(flat.nodes, flat.triangles, lone)[1] > .2                  # its two cells are 1 %
    fine = rectangle_mesh(1.0, 1.0, 20, 20)
    lone = fine.nodes*0
    lone[0] = .025
    assert _small_strain.deformation(fine.nodes, fine.triangles, lone) == (0, 0)


def test_a_frame_and_a_plate():
    frame = example("frame_cantilever_tip_load")
    assert not found(frame)
    frame["physics"]["frame"]["nodal_loads"][0]["force"][2] = "-200000 kN"
    assert len(found(frame)) == 1
    plate = example("plate_mindlin_square")
    assert not found(plate)
    plate["physics"]["plate"]["gauge_pressure"] = "100 kPa"
    [note] = found(plate)
    assert "about 0.86 times" in note.message and "supported edges to be unable to move in" in note.message
    plate["physics"]["plate"].update(supports={"left": "clamped"}, gauge_pressure="500 Pa")
    assert not found(plate)
    assert not found(example("plate_laminate_reserve"))


def test_a_shell():
    """The Scordelis-Lo roof is a linear benchmark: large deformation gives 0.84 of its deflection."""
    roof = example("shell_scordelis_lo_roof")
    roof["mesh"]["subdivision_count"] = [12, 12]
    [note] = found(roof)
    assert "about 0.87 times" in note.message or "about 0.86 times" in note.message
    roof["physics"]["roof"]["traction"] = ["0 Pa", "0 Pa", "-30 Pa"]
    assert not found(roof)


def strip(shear, right=("x", "y")):
    """100 x 5 mm, held at the left and, in the components ``right``, at the right; pressed on top."""
    data = bar(0)
    data["geometry"]["domain"].update(ymax=5.0)
    data["mesh"]["subdivision_count"] = [80, 4]
    data["physics"]["plate"].update(traction={"top": ["0 MPa", f"{shear} MPa"]}, prescribed_displacement={
        "left": {"x": "0 mm", "y": "0 mm"}, "right": {c: "0 mm" for c in right}})
    return data


def test_a_thin_strip_that_cannot_move_in():
    """Linear deflections of 1.27 and 0.13 thicknesses; the same load with an end that slides in turns it by less than 0.3 rad."""
    [note] = found(strip(-60))
    assert "about 0.69 times this one: the body stiffens as it stretches" in note.message and "turns by" not in note.message
    result = run(Document.from_dict(strip(-60)), verbose=False)
    assert result.summary()["timing"]["wall_time"]["large_deflection_check"]["unit"] == "s"
    assert any("second linear solve checked" in line for line in result._log)
    assert "large_deflection_check" not in run(Document.from_dict(strip(-6)), verbose=False).summary()["timing"]["wall_time"]
    assert not found(strip(-6))
    assert not found(strip(-10, right=("y",)))


def test_a_transient_with_few_time_steps():
    data = example("transient_plate")
    data["study"]["time"]["values"] = [0, 900, 1800, 2700, 3600]
    data["physics"]["response"]["accept"] = {"W-FEW-TIME-STEPS": "a trial"}
    [note] = found(data, "W-FEW-TIME-STEPS")
    assert note.path == "study.time" and note.acknowledged == "a trial"
    assert "only" in note.message and "time steps per period" in note.message and "can miss its peaks" in note.message


def test_a_transient_whose_history_runs_late():
    """The example has 53 steps in each of its 1.5 periods and says nothing. With 20 steps over 20 periods the peak is right and the history is not."""
    assert not found(example("transient_plate"), "W-FEW-TIME-STEPS")
    data = example("transient_plate")
    data["study"]["time"]["values"] = [120*i for i in range(401)]
    [note] = found(data, "W-FEW-TIME-STEPS")
    assert note.path == "study.time" and "the history runs late" in note.message and "The largest displacement is not affected" in note.message
    assert "more than the 2001" not in note.message
    data["study"]["time"]["values"] = [240*i for i in range(1201)]
    [note] = found(data, "W-FEW-TIME-STEPS")
    assert "more than the 2001 one document takes" in note.message


def test_a_check_too_large_to_make_is_said(monkeypatch):
    from galerkin import large_deflection
    monkeypatch.setattr(large_deflection, "UNKNOWNS", 100)
    [note] = found(strip(-60))
    assert "it was not checked" in note.message and "was skipped, with more than 100 unknowns" in note.message
    assert not found(strip(-6))


def test_a_column_above_its_buckling_load():
    """1000 x 20 mm cantilever at 1.5 Euler loads: reported from a side load of 0.27 thicknesses, without a number above twice."""
    data = bar(0)
    data["geometry"]["domain"].update(xmax=1000.0, ymax=20.0)
    data["mesh"]["subdivision_count"] = [150, 6]
    young = float(data["physics"]["plate"].get("youngs_modulus", "200 GPa").split()[0])*1e3
    thrust, tip = 1.5*3.14159265**2/4*young*(20/1000)**2/12, 3*young*(20/1000)**3/12
    data["physics"]["plate"].update(prescribed_displacement={"left": {"x": "0 mm", "y": "0 mm"}})
    for side, said in ((.27, "about 1.6 times"), (.54, "gives no number"), (.05, None)):
        data["physics"]["plate"]["traction"] = {"right": [f"{-thrust} MPa", f"{-side*tip} MPa"]}
        notes = found(data)
        assert [said in d.message for d in notes] == [True]*(said is not None)


def test_blocks_of_cells_change_nothing(monkeypatch):
    from galerkin import box_mesh
    mesh = box_mesh(1.0, 1.0, 1.0, 5, 4, 3)
    moved = np.sin(3*mesh.nodes)*0.1
    whole = _small_strain.deformation(mesh.nodes, mesh.tets, moved)
    monkeypatch.setattr(_small_strain, "BLOCK", 7)
    assert _small_strain.deformation(mesh.nodes, mesh.tets, moved) == whole
