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


def answer(result):
    s = result.solved
    if hasattr(s, "deflection"):
        return float(abs(s.deflection).max())
    return float((s.frequency if hasattr(s, "frequency") else s.load_factor)[0])


@pytest.mark.parametrize("kind", KINDS)
def test_a_soft_core_takes_the_shear_without_a_word(kind):
    """0.1924 mm in three dimensions; the closed form of thin skins on a core, Gc d^2 / tc over the sum of G t, is a factor of 0.0161."""
    entry = KINDS[kind][0]
    document = panel(kind=kind, **entry)
    before = copy.deepcopy(document)
    result, messages = said(document)
    assert document == before and messages == []
    given, again = said(panel(kind=kind, shear_correction_factor=0.0161, **entry))
    assert again == [] and answer(result) == pytest.approx(answer(given), rel=0.01)
    if kind == "plate2d":
        assert result.summary()["maximum_displacement"]["value"] == pytest.approx(0.1924e-3, rel=0.02)


@pytest.mark.parametrize("kind", KINDS)
def test_a_factor_that_the_layers_do_not_have_is_said_and_kept(kind):
    entry, what = KINDS[kind]
    entry = {**entry, "mode_count": 1} if "mode_count" in entry else entry
    own = said(panel(kind=kind, **entry))[0]
    result, (message,) = said(panel(kind=kind, shear_correction_factor=5 / 6, **entry))
    assert message.startswith(f"with the shear_correction_factor 0.833 of the document the {what} is ") and "Leave the factor out" in message
    assert ("low" if kind == "plate2d" else "high") in message
    off = answer(result) / answer(own) - 1
    assert (off < -0.4 if kind == "plate2d" else off > 0.2) and f"{100 * abs(off):.2g} % too" in message


def test_the_summary_gives_the_shear_stiffness_that_the_answer_rests_on():
    entry = {"gauge_pressure": "1 kPa"}
    own, given = (said(panel(**entry, **k))[0] for k in ({}, {"shear_correction_factor": 5 / 6}))
    closed = 70e6 / 2.6 * 31e-3 ** 2 / 30e-3              # Gc d^2 / tc of thin skins on a core
    assert own.summary()["laminate"]["transverse_shear_stiffness"][0][0] == pytest.approx(closed, rel=0.01)
    assert given.summary()["laminate"]["transverse_shear_stiffness"][0][0] > 40 * closed


def test_a_core_too_soft_for_plate_theory_is_sent_to_a_body():
    (message,) = said(panel(core="0.2 MPa", gauge_pressure="1 Pa"))[1]
    assert message.startswith("plate theory is off by") and "mechanics.elasticity3d" in message and "factor" not in message
    (message,) = said(panel(core="0.2 MPa", gauge_pressure="1 Pa", shear_correction_factor=1e-4))[1]
    assert "whatever the factor, plate theory is off by" in message


#: plies (thickness mm, E MPa, nu) from the bottom, the side b of a plate of 1 m, and its deflection in m under 1 Pa in three dimensions
WORSE = {
    "49 times": (2.12, 1.9013e-08, [(34.55, 70000, 0.33), (118.9, 1.574, 0.3), (34.55, 70000, 0.33)]),
    "20 times": (2.18, 6.6265e-08, [(0.2258, 31280, 0.1), (29.8, 69650, 0.161), (9.491, 0.8215, 0.242), (4.191, 62380, 0.264),
                                    (7.935, 7.136, 0.354)]),
    "4.2 times": (1.0, 1.6386e-09, [(30.58, 2.976, 0.115), (2.921, 65020, 0.315), (21.49, 9.877, 0.149), (104.8, 25570, 0.175),
                                    (2.54, 38.84, 0.129)]),
    "2.2 times": (1.38, 6.4828e-09, [(50.94, 655.9, 0.237), (6.533, 1.123, 0.288), (47.58, 1922, 0.189), (63.56, 33950, 0.132)]),
    "2.0 times": (2.49, 7.6605e-08, [(2.477, 9340, 0.297), (9.198, 0.9059, 0.299), (14.43, 24.75, 0.171), (28.8, 68200, 0.256),
                                     (12.37, 1.366, 0.282)]),
    "35 %": (2.65, 9.1093e-08, [(5.238, 5755, 0.131), (20.54, 7.785, 0.364), (33.39, 34000, 0.267), (63.98, 1.581, 0.363)])}


@pytest.mark.parametrize("name", WORSE)
def test_the_plates_that_the_layers_own_stiffness_answers_worse_are_sent_to_a_body(name):
    """The six of 1200 random stacks whose deflection the default 5/6 of before missed by less: plate theory fails there with either."""
    b, exact, plies = WORSE[name]
    document = panel(gauge_pressure="1 Pa", membrane_supports=dict.fromkeys(SIDES, "tangential"),
                     layers=[{"material": f"m{i}", "thickness": f"{t} mm"} for i, (t, _, _) in enumerate(plies)])
    document["materials"] = {f"m{i}": {"youngs_modulus": f"{e} MPa", "poisson_ratio": nu} for i, (_, e, nu) in enumerate(plies)}
    document["geometry"]["domain"]["ymax"] = b
    result, messages = said(document)
    five_sixths = said({**document, "physics": {"panel": {**document["physics"]["panel"], "shear_correction_factor": 5 / 6}}})[0]
    assert answer(result) / exact > 1.3 and answer(five_sixths) < exact
    assert len(messages) == 1 and "Solve it as a body, with mechanics.elasticity3d" in messages[0]


def test_layers_alike_and_a_stiff_core_say_nothing():
    assert said(panel(core="70 GPa", gauge_pressure="1 kPa"))[1] == []
    assert said(panel(core="7 GPa", gauge_pressure="1 kPa", shear_correction_factor=5 / 6))[1] == []


def test_a_shell_says_it_too_and_the_warning_can_be_accepted():
    document = panel(kind="shell3d", gauge_pressure="1 kPa", shear_correction_factor=5 / 6)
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
    assert message.startswith("plate theory gives too low a load") and "mechanics.buckling3d" in message
    assert answer(result) == pytest.approx(12.3, rel=0.05)                 # 1 MPa / 2.6 * 31^2 / 30 mm over 1 kN/m
    (message,) = said(panel(core="1 MPa", kind="plate_buckling2d", shear_correction_factor=2.33e-4, **entry))[1]
    assert message.startswith("whatever the factor, plate theory gives too low a load")


def test_a_free_edge_does_not_make_a_load_low():
    """Two free sides (independent review, LS-6): the estimate from the first solve can be far above the load, the count is not."""
    document = panel(core="70 MPa", kind="plate_buckling2d", **KINDS["plate_buckling2d"][0])
    document["physics"]["panel"]["supports"] = {"left": "simply_supported", "right": "simply_supported"}
    messages = said(document)[1]
    assert not any("too low a load" in m for m in messages)


def test_the_body_named_solves_for_the_same_answer():
    (message,) = said(panel(core="0.2 MPa", kind="plate_modes2d", **KINDS["plate_modes2d"][0]))[1]
    assert "mechanics.modes3d" in message


WRINKLING = "W-FACE-WRINKLING"


def wrinkling_said(document):
    return [d.message for d in run(Document.from_dict(document), verbose=False).doc.diagnostics if d.code == WRINKLING]


def test_skins_that_wrinkle_below_plate_theorys_load_are_said():
    """A deep panel of foam: the skins' stress at the load named is the closed form's 0.855 (E_f E_c G_c)^(1/3)."""
    document = panel(kind="plate_buckling2d", **KINDS["plate_buckling2d"][0])
    layers = document["physics"]["panel"]["layers"]
    layers[1]["thickness"], layers[0]["thickness"], layers[2]["thickness"] = "150 mm", "0.5 mm", "0.5 mm"
    document["physics"]["panel"]["shear_correction_factor"] = 1.0
    (message,) = wrinkling_said(document)
    load = float(re.search(r"at a load factor of about ([0-9.e+]+); plate theory gives", message)[1])
    share = 2 * 0.5e-3 * 70e9 / (2 * 0.5e-3 * 70e9 + 0.150 * 70e6)
    assert load * 1e3 * share / (2 * 0.5e-3) == pytest.approx(0.855 * (70e9 * 70e6 * 70e6 / 2.6) ** (1 / 3), rel=0.05)
    assert "mechanics.buckling3d" in message and "modulus across" not in message
    stiff = panel(core="700 MPa", kind="plate_buckling2d", shear_correction_factor=0.13, **KINDS["plate_buckling2d"][0])
    assert wrinkling_said(stiff) == []


def test_a_static_load_near_the_skins_own_is_said_and_a_small_one_is_not():
    """7 MPa foam: the skins buckle at about 110 MPa, which 63 kPa brings at the middle."""
    assert wrinkling_said(panel(core="7 MPa", gauge_pressure="10 kPa")) == []
    (near,) = wrinkling_said(panel(core="7 MPa", gauge_pressure="50 kPa"))
    assert near.startswith("this load is ") and "not quite flat" in near
    (beyond,) = wrinkling_said(panel(core="7 MPa", gauge_pressure="200 kPa"))
    assert "of this load" in beyond


def test_the_modulus_that_a_ply_does_not_give_is_named():
    document = panel(core="7 MPa", gauge_pressure="200 kPa")
    document["materials"]["foam"] = {"orthotropic": {"youngs_modulus": ["1 MPa", "1 MPa"], "poisson_ratio": 0.3,
                                                     "shear_modulus": ["1 MPa", "4 MPa", "2 MPa"]}}
    (message,) = wrinkling_said(document)
    assert "does not give the modulus across the layers; 5.2e+06 Pa was taken" in message
    document["physics"]["panel"]["accept"] = {WRINKLING: "checked on a body"}
    (found,) = [d for d in run(Document.from_dict(document), verbose=False).doc.diagnostics if d.code == WRINKLING]
    assert found.acknowledged == "checked on a body"
