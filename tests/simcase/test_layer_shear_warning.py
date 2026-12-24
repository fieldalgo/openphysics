# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-LAYER-SHEAR``: what a document of layers says when its answer rests on a shear stiffness that the layers do not have."""
import copy
import re

import pytest

from simcase import Document, run

CODE = "W-LAYER-SHEAR"
SIDES = ("left", "right", "bottom", "top")


def panel(core="70 MPa", kind="plate2d", **entry):
    """1 m x 1 m, 1 mm aluminium on 30 mm of foam."""
    layers = [{"material": m, "thickness": t} for m, t in (("skin", "1 mm"), ("foam", "30 mm"), ("skin", "1 mm"))]
    physics = {"type": f"mechanics.{kind}", "layers": layers, "supports": dict.fromkeys(SIDES, "simply_supported"), **entry}
    materials = {"skin": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33}, "foam": {"youngs_modulus": core, "poisson_ratio": 0.3}}
    if kind == "plate_modes2d":
        materials["skin"]["mass_density"], materials["foam"]["mass_density"] = "2700 kg/m^3", "60 kg/m^3"
    return {"openphysics": "0.3", "name": "panel",
            "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}},
            "materials": materials, "mesh": {"subdivision_count": [16, 16]}, "physics": {"panel": physics}}


KINDS = {"plate2d": ({"gauge_pressure": "1 kPa"}, "largest deflection"), "plate_modes2d": ({"mode_count": 2}, "frequency"),
         "plate_buckling2d": ({"mode_count": 1, "membrane_force_per_width": ["-1 kN/m", "0 N/m", "0 N/m"]}, "load factor")}


def said(document):
    result = run(Document.from_dict(document), verbose=False)
    return result, [d.message for d in result.doc.diagnostics if d.code == CODE]


@pytest.mark.parametrize("kind", KINDS)
def test_a_soft_core_is_said_and_the_named_factor_answers_it(kind):
    entry, what = KINDS[kind]
    document = panel(kind=kind, **entry)
    before = copy.deepcopy(document)
    _, (message,) = said(document)
    assert document == before
    assert f"the {what} is " in message and ("low" if kind == "plate2d" else "high") in message
    factor = float(re.search(r"write shear_correction_factor: ([0-9.e-]+)", message)[1])
    assert factor == pytest.approx(0.0161, rel=0.02)
    result, again = said(panel(kind=kind, shear_correction_factor=factor, **entry))
    assert again == []
    if kind == "plate2d":                                                  # 0.1924 mm in three dimensions
        assert result.summary()["maximum_displacement"]["value"] == pytest.approx(0.1924e-3, rel=0.02)


def test_the_answer_itself_does_not_change():
    entry = KINDS["plate2d"][0]
    given, absent = (said(panel(**entry, **more))[0] for more in ({"shear_correction_factor": 5 / 6}, {}))
    assert (given.arrays()["deflection"] == absent.arrays()["deflection"]).all()


def test_a_core_too_soft_for_plate_theory_is_sent_to_a_body():
    (message,) = said(panel(core="0.2 MPa", gauge_pressure="1 Pa"))[1]
    assert "even with the right factor" in message and "mechanics.elasticity3d" in message and "write" not in message
    (message,) = said(panel(core="0.2 MPa", gauge_pressure="1 Pa", shear_correction_factor=1e-4))[1]
    assert message.startswith("whatever the factor")


def test_layers_alike_and_a_stiff_core_say_nothing():
    assert said(panel(core="70 GPa", gauge_pressure="1 kPa"))[1] == []
    assert said(panel(core="7 GPa", gauge_pressure="1 kPa"))[1] == []


def test_a_shell_says_it_too_and_the_warning_can_be_accepted():
    document = panel(kind="shell3d", gauge_pressure="1 kPa")
    physics = document["physics"]["panel"]
    del physics["supports"]
    physics.update(surface={"type": "plane"}, material_axis=[1, 0, 0], held=dict.fromkeys(SIDES, ["clamped"]))
    (message,) = said(document)[1]
    assert "largest deflection is" in message
    physics["accept"] = {CODE: "only the shape is wanted"}
    (found,) = [d for d in said(document)[0].doc.diagnostics if d.code == CODE]
    assert found.acknowledged == "only the shape is wanted"


def test_a_buckling_load_that_came_down_to_the_shear_stiffness_is_said_with_any_factor():
    """Foam of 1 MPa: 3D elasticity carries more, in longer waves (independent review, LS-1)."""
    entry = KINDS["plate_buckling2d"][0]
    result, (message,) = said(panel(core="1 MPa", kind="plate_buckling2d", **entry))
    assert "even with the right factor" in message and "too low a load" in message and "mechanics.buckling3d" in message
    (message,) = said(panel(core="1 MPa", kind="plate_buckling2d", shear_correction_factor=2.33e-4, **entry))[1]
    assert message.startswith("whatever the factor, plate theory gives too low a load")


def test_loads_that_crowd_at_the_shear_stiffness_are_not_solved_for_again(monkeypatch):
    """The second solve took minutes there, where the first takes a fraction of a second."""
    import galerkin.plate_shell_buckling as buckling
    solve, calls = buckling.solve_laminated_plate_buckling, []
    monkeypatch.setattr(buckling, "solve_laminated_plate_buckling", lambda *a, **k: calls.append(1) or solve(*a, **k))
    (message,) = said(panel(core="1 MPa", kind="plate_buckling2d", **KINDS["plate_buckling2d"][0]))[1]
    assert len(calls) == 1 and "far too high" in message
    said(panel(kind="plate_buckling2d", **KINDS["plate_buckling2d"][0]))
    assert len(calls) > 2

def test_the_body_named_solves_for_the_same_answer():
    (message,) = said(panel(core="0.2 MPa", kind="plate_modes2d", **KINDS["plate_modes2d"][0]))[1]
    assert "mechanics.modes3d" in message
