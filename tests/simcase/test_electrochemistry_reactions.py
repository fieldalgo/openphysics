# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A tertiary reaction that runs but is probably not the one meant is warned about (W-STOICHIOMETRY-SIGN,
W-REACTION-NO-SPECIES, W-REACTION-CONCENTRATION-INDEPENDENT); the electron number, given or defaulted, is in the
summary; a negative concentration names both of its possible causes.

The cell: a copper deposition in a supporting electrolyte, Cu2+ + 2e -> Cu at the left of a 2 mm strip, the bulk at
the right. With the sign convention (nu per n electrons of anodic reaction) Cu has nu = +1: the cathode consumes it."""
from __future__ import annotations

import copy

import numpy as np
import pytest

from simcase import Document, run
from simcase import electrochemistry2d as kind

TERTIARY = "electrochemistry.tertiary2d"


def deposition(*, V="-0.03 V", nu=1, times=(0, 5, 10), drop=(), steady=False, **reaction):
    rx = {"exchange_current_density": "10 A/m^2", "electrode_potential": V, "kinetics": "butler-volmer",
          "electrons": 2, "stoichiometry": {"Cu": nu}, "cathodic_orders": {"Cu": 1},
          "reference_concentration": {"Cu": "100 mol/m^3"}, **reaction}
    for key in drop:
        del rx[key]
    physics = {"type": TERTIARY, "temperature": "298.15 K", "transport": "supporting-electrolyte",
               "species": {"Cu": {"charge_number": 2, "diffusion_coefficient": "7.2e-10 m^2/s"}},
               "bulk": {"right": {"concentration": {"Cu": "100 mol/m^3"}, "electric_potential": "0 V"}},
               "electrodes": {"left": rx}, "initial_concentration": {"Cu": "100 mol/m^3"}}
    comp = {"dimension": "2d", "length_unit": "mm", "depth": "10 mm",
            "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1}, "background": {"material": "el"}}
    study = {"type": "single"} if steady else {"type": "transient",
                                               "time": {"unit": "s", "values": [float(t) for t in times]}}
    return {"openphysics": "0.3", "name": "deposition", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"el": {"electrical_conductivity": "100 S/m"}}, "physics": {"e": physics},
            "mesh": {"element_size": "0.05 mm"}, "study": study, "results": {"save_fields": False, "plots": False}}


def codes(doc, code):
    return [d for d in doc.diagnostics if d.code == code]


def checked(data):
    doc = Document.from_dict(copy.deepcopy(data))
    doc.validate()
    return doc


# ---- B: the sign of stoichiometry ------------------------------------------------------------------------------

def test_a_deposition_written_with_the_opposite_sign_is_warned_and_measured():
    """nu = -1 for Cu with a cathodic order on Cu: the cathode makes the species it consumes. Measured (0.05 mm mesh,
    [0, 5, 10] s): Cu rises above its bulk 100 mol/m^3 instead of falling, and the current is larger than with
    nu = +1. W-STOICHIOMETRY-SIGN at the reaction's path, its words giving the convention; nu = +1 has none."""
    right = run(Document.from_dict(deposition()), verbose=False)
    wrong = run(Document.from_dict(deposition(nu=-1)), verbose=False)
    c_right, c_wrong = (float(np.min(right.concentration["Cu"])), float(np.max(wrong.concentration["Cu"])))
    assert c_right < 95.0 and c_wrong > 105.0, (c_right, c_wrong)          # measured 92.8 and 108.8
    i_right = abs(right.inward_current_per_depth()["left"])
    i_wrong = abs(wrong.inward_current_per_depth()["left"])
    assert i_wrong > 1.2 * i_right, (i_wrong, i_right)                     # measured 1.26 times
    assert codes(right.doc, "W-STOICHIOMETRY-SIGN") == []
    (found,) = codes(wrong.doc, "W-STOICHIOMETRY-SIGN")
    assert found.path == "physics.e.electrodes.left", found.path
    assert "Cu has cathodic order 1 and nu = -1 (a reactant of the cathodic reaction has nu > 0)" in found.message
    assert "Cu in Cu2+ + 2e -> Cu) has nu = +1" in found.message
    assert found.code in {d["code"] for d in wrong.summary()["diagnostics"]}


def test_an_anodic_order_needs_a_negative_stoichiometric_number():
    """The mirror rule: a species with an anodic order is a reactant of the oxidation, nu < 0."""
    doc = checked(deposition(drop=("cathodic_orders",), anodic_orders={"Cu": 1}))
    (found,) = codes(doc, "W-STOICHIOMETRY-SIGN")
    assert "Cu has anodic order 1 and nu = 1 (a reactant of the anodic reaction has nu < 0)" in found.message
    assert codes(checked(deposition(nu=-1, drop=("cathodic_orders",), anodic_orders={"Cu": 1})),
                 "W-STOICHIOMETRY-SIGN") == []


def test_the_sign_warning_is_acknowledged_with_accept_and_not_raised_by_nernst_planck():
    """A product that speeds up its own reaction has these signs on purpose: accept takes it. Nernst-Planck is not
    checked here: its sum z nu = n refuses the wrong sign of a charged species."""
    data = deposition(nu=-1)
    data["physics"]["e"]["accept"] = {"W-STOICHIOMETRY-SIGN": "an autocatalytic product, on purpose"}
    (found,) = codes(checked(data), "W-STOICHIOMETRY-SIGN")
    assert found.acknowledged == "an autocatalytic product, on purpose"


# ---- C: a key left out ---------------------------------------------------------------------------------------

def test_a_reaction_without_stoichiometry_is_warned_and_moves_nothing():
    doc = checked(deposition(drop=("stoichiometry",)))
    (found,) = codes(doc, "W-REACTION-NO-SPECIES")
    assert found.path == "physics.e.electrodes.left" and "moves no species" in found.message
    assert codes(checked(deposition()), "W-REACTION-NO-SPECIES") == []
    zero = checked(deposition(nu=0))
    assert len(codes(zero, "W-REACTION-NO-SPECIES")) == 1


@pytest.mark.parametrize("change", ["no orders", "linear"])
def test_a_current_that_depends_on_no_concentration_is_warned(change):
    data = (deposition(drop=("cathodic_orders", "reference_concentration")) if change == "no orders" else
            deposition(kinetics="linear", drop=("cathodic_orders", "reference_concentration")))
    (found,) = codes(checked(data), "W-REACTION-CONCENTRATION-INDEPENDENT")
    assert found.path == "physics.e.electrodes.left", found.path
    assert "depends on no concentration" in found.message
    assert codes(checked(deposition()), "W-REACTION-CONCENTRATION-INDEPENDENT") == []


def test_a_porous_reaction_is_checked_at_its_own_path():
    import json
    from pathlib import Path
    data = json.loads((Path(__file__).resolve().parents[2] / "examples/simcase/electrochemistry_porous_transient.json")
                      .read_text(encoding="utf-8"))
    rx = data["physics"]["cell"]["porous_electrodes"]["electrode"]["reaction"]
    assert not [d for d in checked(data).diagnostics if d.code.startswith(("W-REACTION", "W-STOICH"))]
    del rx["cathodic_orders"], rx["reference_concentration"]
    (found,) = codes(checked(data), "W-REACTION-CONCENTRATION-INDEPENDENT")
    assert found.path == "physics.cell.porous_electrodes.electrode.reaction"


@pytest.mark.parametrize("given", [True, False], ids=["given", "defaulted"])
def test_the_electron_number_is_in_the_summary_given_or_defaulted(given):
    data = deposition(steady=True) if given else deposition(steady=True, drop=("electrons",))
    result = run(Document.from_dict(data), verbose=False)
    reaction = result.summary()["reactions"]["left"]
    assert reaction["electrons"] == (2 if given else 1)
    assert reaction["electrons_defaulted"] is (not given)
    assert reaction["stoichiometry"] == {"Cu": 1.0} and reaction["cathodic_orders"] == {"Cu": 1.0}
    text = kind.summary_text(Document.from_dict(data))
    assert (f"reaction left: n = {2 if given else 1}" + ("" if given else " (default)")
            + ", nu (per n electrons of anodic reaction) Cu +1; cathodic orders Cu 1") in text, text


# ---- D: a negative concentration names both causes ----------------------------------------------------------

def test_a_negative_concentration_names_the_sign_as_a_cause():
    """An anodic dissolution written with nu = -1 consumes Cu2+ faster than diffusion brings it: Cu falls below
    zero. The warning names both causes and the sign warning raised at the reaction."""
    result = run(Document.from_dict(deposition(V="0.1 V", nu=-1, steady=True)), verbose=False)
    assert float(np.min(result.concentration["Cu"])) < 0
    (found,) = codes(result.doc, "W-NEGATIVE-CONCENTRATION")
    assert "Possible causes: P1 transport without upwinding can undershoot: refine the mesh" in found.message
    assert ("a reaction's stoichiometric number may have the opposite sign, so that the reaction consumes a species "
            "it should produce: W-STOICHIOMETRY-SIGN was raised at physics.e.electrodes.left") in found.message


def test_the_negative_concentration_refusal_names_the_sign():
    assert kind.NEXT_STEPS["negative-concentration"].startswith(
        "Next step: check the sign of each stoichiometric number")
    assert "take smaller steps throughout the study" in kind.NEXT_STEPS["negative-concentration"]


# ---- a forgotten or doubled electron number (review, item 3) ---------------------------------------------------

@pytest.mark.parametrize("change", ["n left out", "nu doubled"])
def test_sum_z_nu_against_the_electron_number_is_warned(change):
    """Cu2+ (z = 2) with nu = 1: electrons left at its default of 1 halves the current; nu = 2 with n = 2 is the same
    fault from the other side. W-ELECTRONS-MISMATCH at the reaction's path; the balanced reaction has none."""
    data = deposition(drop=("electrons",)) if change == "n left out" else deposition(nu=2)
    (found,) = codes(checked(data), "W-ELECTRONS-MISMATCH")
    assert found.path == "physics.e.electrodes.left", found.path
    balance, n = (2, 1) if change == "n left out" else (4, 2)
    assert f"sum z nu over the listed species is {balance}, but electrons = {n}" in found.message, found.message
    assert ("(the default: electrons is not given)" in found.message) is (change == "n left out")
    assert codes(checked(deposition()), "W-ELECTRONS-MISMATCH") == []


def test_a_forgotten_electron_number_changes_the_current():
    """Measured on the steady deposition cell (mixed control): with n = 1 instead of 2 the current is 0.58 times the
    balanced one (-0.002003 against -0.003444 A/m); it would be exactly half at fixed concentrations."""
    right = run(Document.from_dict(deposition(steady=True)), verbose=False).inward_current_per_depth()["left"]
    wrong = run(Document.from_dict(deposition(steady=True, drop=("electrons",))), verbose=False)
    ratio = wrong.inward_current_per_depth()["left"] / right
    assert 0.5 <= ratio <= 0.65, ratio
