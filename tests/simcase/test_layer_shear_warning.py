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
    """The second solve took minutes there, where the first takes a fraction of a second. One factorization tells that no load
    lies below, and the load that is said is the shear stiffness over the force: 1 MPa / 2.6 * 31^2 / 30 mm = 12.3 kN/m."""
    import galerkin.plate_shell_buckling as buckling
    solve, calls = buckling.solve_laminated_plate_buckling, []
    monkeypatch.setattr(buckling, "solve_laminated_plate_buckling", lambda *a, **k: calls.append(1) or solve(*a, **k))
    result, (message,) = said(panel(core="1 MPa", kind="plate_buckling2d", **KINDS["plate_buckling2d"][0]))
    assert len(calls) == 1
    times = float(re.search(r"the load factor is ([0-9.e+]+) times what it should be in plate theory", message)[1])
    assert result.solved.load_factor[0] / times == pytest.approx(12.3, rel=0.05)
    said(panel(kind="plate_buckling2d", **KINDS["plate_buckling2d"][0]))
    assert len(calls) > 2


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
