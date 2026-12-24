# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-LAYER-SHEAR``: a document of layers takes its shear stiffness from their equilibrium, and says when the core is too soft for plate theory."""
import copy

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
def test_a_soft_core_takes_the_shear(kind):
    """0.1924 mm in three dimensions; the factor of thin skins on a core, Gc d^2 / tc over the sum of G t, gives the same."""
    entry, _ = KINDS[kind]
    document = panel(kind=kind, **entry)
    before = copy.deepcopy(document)
    absent, message = said(document)
    assert document == before and message == []
    name = {"plate2d": "deflection", "plate_modes2d": "frequency", "plate_buckling2d": "load_factor"}[kind]
    given, five_sixths = (getattr(said(panel(kind=kind, shear_correction_factor=k, **entry))[0].solved, name) for k in (0.0161, 5 / 6))
    found = getattr(absent.solved, name)
    assert abs(found).max() == pytest.approx(abs(given).max(), rel=0.01)
    assert abs(found).max() != pytest.approx(abs(five_sixths).max(), rel=0.1)
    if kind == "plate2d":
        assert absent.summary()["maximum_displacement"]["value"] == pytest.approx(0.1924e-3, rel=0.02)


def test_a_core_too_soft_for_plate_theory_is_sent_to_a_body():
    (message,) = said(panel(core="0.2 MPa", gauge_pressure="1 Pa"))[1]
    assert message.startswith("whatever the shear_correction_factor") and "mechanics.elasticity3d" in message
    (message,) = said(panel(core="0.2 MPa", gauge_pressure="1 Pa", shear_correction_factor=1e-4))[1]
    assert message.startswith("whatever")


def test_layers_alike_and_a_stiff_core_say_nothing():
    assert said(panel(core="70 GPa", gauge_pressure="1 kPa"))[1] == []
    assert said(panel(core="7 GPa", gauge_pressure="1 kPa"))[1] == []


def test_a_shell_says_it_too_and_the_warning_can_be_accepted():
    document = panel(core="0.1 MPa", kind="shell3d", gauge_pressure="1 Pa")
    physics = document["physics"]["panel"]
    del physics["supports"]
    physics.update(surface={"type": "plane"}, material_axis=[1, 0, 0], held=dict.fromkeys(SIDES, ["clamped"]))
    (message,) = said(document)[1]
    assert "plate theory is off" in message
    physics["accept"] = {CODE: "only the shape is wanted"}
    (found,) = [d for d in said(document)[0].doc.diagnostics if d.code == CODE]
    assert found.acknowledged == "only the shape is wanted"
