# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The two buoyant flow documents: an inlet that carries less than its velocity prescribes is reported, and neither a
refusal nor a warning advises something a document does not take."""
import pytest

import simcase
from galerkin import transient_buoyant_flow as engine
from simcase import Document
from simcase import transient_buoyant2d as transient
from simcase.diagnostics import DocumentError

KINDS = ("thermal.buoyant2d", "thermal.transient_buoyant2d")
#: arguments of the Python engines that no document has
ENGINE_WORDS = ("continuation_steps", "newton_iterations", "newton_tolerance", "initial=", "initial_velocity",
                "initial_temperature=", "result.")
AIR = {"mass_density": "1.2 kg/m^3", "dynamic_viscosity": "1.8e-5 Pa*s", "specific_heat_capacity": "1005 J/(kg K)",
       "thermal_conductivity": "0.0257 W/(m K)", "isobaric_expansion_coefficient": "0.0034 1/K", "source": "round"}


def duct(kind, element, speed=0.05, difference=5.0, step=0.05, steps=4, gap=2.0):
    """Air through a 30 mm duct between two 10 mm steel plates, the inlet at x = 0 and an open end at x = 30 mm."""
    steel = {"thermal_conductivity": "45 W/(m K)", "source": "round"}
    entry = {"type": kind, "reference_temperature": "293.15 K",
             "gravitational_acceleration": ["0 m/s^2", "-9.80665 m/s^2"],
             "flow": {"prescribed_velocity": {"left": [f"{speed} m/s", "0 m/s"]}, "traction": {"right": ["0 Pa", "0 Pa"]}},
             "prescribed_temperature": {"left": "293.15 K"},
             "convection": {"bottom": {"heat_transfer_coefficient": "10 W/(m^2 K)",
                                       "ambient_temperature": f"{293.15 + difference} K"}}}
    study = {"type": "single"}
    if kind == transient.TYPE:
        steel.update(mass_density="7850 kg/m^3", specific_heat_capacity="460 J/(kg K)")
        entry["initial_temperature"] = "293.15 K"
        study = {"type": "transient", "time": {"unit": "s", "values": [k * step for k in range(steps + 1)]}}
    plate = {"type": "rect", "x": 0, "w": 30, "h": 10, "material": "steel"}
    return {"openphysics": "0.3", "name": "duct", "geometry": {"version": 1, "components": {"duct": {
        "dimension": "2d", "length_unit": "mm", "depth": "1 m",
        "domain": {"xmin": 0, "xmax": 30, "ymin": 0, "ymax": 20 + gap}, "background": {"material": "air"},
        "features": [{"name": "lower", "y": 0, **plate}, {"name": "upper", "y": 10 + gap, **plate}]}}},
        "materials": {"air": dict(AIR), "steel": steel}, "physics": {"flow": entry},
        "mesh": {"element_size": f"{element} mm"}, "study": study, "results": {"save_fields": False, "plots": False}}


def run(tree):
    doc = Document.from_dict(tree)
    return simcase.run(doc, verbose=False), doc


def flow_of(result):
    summary = result.summary()
    return summary.get("last_instant", summary)["prescribed_flow"]


@pytest.mark.parametrize("kind", KINDS)
def test_an_inlet_of_one_element_is_reported(kind):
    """One element across the duct: both ends of the inlet are on the plates, and a third of the flow is missing."""
    result, doc = run(duct(kind, 5))
    found = [d for d in doc.diagnostics if d.code == "W-PRESCRIBED-FLOW"]
    assert [d.path for d in found] == ["physics.flow.flow.prescribed_velocity.left"]
    assert "33.3 % below" in found[0].message
    flow = flow_of(result)
    assert list(flow) == ["left"]
    assert flow["left"]["requested"]["value"] == pytest.approx(-1e-4, rel=1e-12)
    assert flow["left"]["actual"]["value"] == pytest.approx(-2e-4 / 3, rel=1e-12)
    assert flow["left"]["actual"]["unit"] == "m^2/s" and flow["left"]["uncorrected_points"] == 1
    assert "W-PRESCRIBED-FLOW" in result.summary()["warnings"]


@pytest.mark.parametrize("kind", KINDS)
def test_a_finer_inlet_carries_its_flow_without_a_warning(kind):
    result, doc = run(duct(kind, 1))
    assert not [d for d in doc.diagnostics if d.code == "W-PRESCRIBED-FLOW"]
    flow = flow_of(result)["left"]
    assert flow["actual"]["value"] == pytest.approx(flow["requested"]["value"], rel=1e-12)
    assert flow["corrected_points"] == 2 and flow["uncorrected_points"] == 0


def test_a_first_instant_alone_reports_no_flow():
    """At the first instant the fluid is at rest, whatever the inlet prescribes."""
    result, _doc = run(duct(transient.TYPE, 5))
    result.collected.levels = {0: result.collected.levels[max(result.collected.levels)]}
    result.add_warnings()
    assert "W-PRESCRIBED-FLOW" not in [d.code for d in result.warnings]
    assert "prescribed_flow" not in result.summary()["last_instant"]


@pytest.mark.parametrize("kind, code", list(zip(KINDS, ("E-CONTINUATION-STOPPED", "E-STEP-STOPPED"))))
def test_a_failed_solve_advises_what_a_document_takes(kind, code):
    with pytest.raises(DocumentError) as error:
        run(duct(kind, 2, speed=500.0, difference=500.0, step=50.0))
    assert error.value.code == code
    assert not [word for word in ENGINE_WORDS if word in str(error.value)]
    if kind == KINDS[0]:
        assert "load_step_count 8" in str(error.value)


def test_the_warnings_advise_what_a_document_takes():
    """The heat defect of a coarse channel without plates."""
    tree = duct(transient.TYPE, 5, gap=-10.0)
    del tree["geometry"]["components"]["duct"]["features"], tree["materials"]["steel"]
    velocity = tree["physics"]["flow"]["flow"]["prescribed_velocity"]
    velocity.update(bottom=["0 m/s", "0 m/s"], top=["0 m/s", "0 m/s"])
    _result, doc = run(tree)
    texts = {d.code: d.message for d in doc.diagnostics if d.code.startswith("W-")}
    assert "a smaller element_size" in texts["W-HEAT-DEFECT"]
    assert not [(code, word) for code, text in texts.items() for word in ENGINE_WORDS if word in text]


@pytest.mark.parametrize("code, words, kept", [
    ("W-HEAT-DEFECT", "heat balance: x; {DEFECT_ADVICE}", "heat balance: x; refine the mesh"),
    ("W-INPUT-JUMP", "time-dependent inputs jump: x. {JUMP_ADVICE}", "time-dependent inputs jump: x. Take a smaller"),
    ("W-NEWTON-RESIDUAL", "Newton's residual: x (newton_tolerance 1e-10); y", "Newton's residual: x; y")])
def test_the_advice_of_every_engine_warning_is_replaced(code, words, kept):
    text = transient.document_advice(code, words.format(DEFECT_ADVICE=engine.DEFECT_ADVICE, JUMP_ADVICE=engine.JUMP_ADVICE))
    assert text.startswith(kept) and not [word for word in ENGINE_WORDS if word in text]
    assert transient.document_advice("W-NON-BOUSSINESQ", "kept") == "kept"
