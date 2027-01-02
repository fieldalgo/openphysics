# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Three findings of a single-physics document that a multiphysics document did not give (criteria registered 2027-01-02,
before the code): a Celsius value written in K, a solid above 4000 K, and a mesh too coarse for the heat of a current."""
import copy
import json
import re
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, heat_resolution3d, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
CELSIUS, HOT, HEAT = "W-CELSIUS-AS-KELVIN", "I-VERY-HOT", "W-HEAT-RESOLUTION"
CURRENT = ("physics", "dc", "prescribed_electric_potential", "left")
STRESS_FREE = ("physics", "structure", "stress_free_temperature")


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def put(tree, *changes):
    tree = copy.deepcopy(tree)
    for path, value in changes:
        at = tree
        for key in path[:-1]:
            at = at[key]
        at[path[-1]] = value
    return tree


def bar():
    """The shipped bar on a coarse mesh: walls at 300 K, 0.02 s."""
    return put(example("multiphysics_joule_thermoelastic_bar3d"), (("mesh", "element_size"), "5 mm"))


def looped(**model):
    tree = bar()
    tree["materials"]["alloy"]["electrical_conductivity"] = {
        "model": "linear_resistivity", "reference_conductivity": "1e5 S/m", "reference_temperature": "300 K",
        "resistivity_temperature_coefficient": "1e-5 1/K", "valid": {"temperature": ["200 K", "50000 K"]}, **model}
    tree["physics"]["dc"]["initial_temperature"] = "300 K"
    tree["couplings"]["feedback"] = {"from": "heat.temperature", "to": "dc.temperature", "transfer": "same_mesh"}
    tree["study"] = {"type": "single", "loops": [{
        "physics": ["dc", "heat"], "method": "fixed_point", "max_iterations": 40, "relaxation": 0.9,
        "tolerance": {"port": "heat.temperature", "norm": "max_abs", "value": "1e-3 K"}}]}
    return tree


def solve(tree):
    return run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def found(doc, code):
    return [d for d in doc.diagnostics if d.code == code]


# ------------------------------------------------------------------------------------------------- Celsius in kelvin

WALLS = ("physics", "heat", "prescribed_temperature")
INLET = ("physics", "cooling", "prescribed_temperature", "stack.air.domain.x0")
COLD = {
    "the stress-free temperature": (bar, [(STRESS_FREE, "27 K")], ["physics.structure.stress_free_temperature"]),
    "both walls": (bar, [(WALLS, {"left": "27 K", "right": "27 K"})],
                   ["physics.heat.prescribed_temperature.left", "physics.heat.prescribed_temperature.right"]),
    "the inlet": (lambda: example("multiphysics_cooled_busbar3d"), [(INLET, "27 K")],
                  ['physics.cooling.prescribed_temperature["stack.air.domain.x0"]']),
    "a reference temperature": (lambda: looped(reference_temperature="20 K", valid={"temperature": ["4 K", "1500 K"]}), [],
                                ["materials.alloy.electrical_conductivity.reference_temperature"]),
    "a transient study": (lambda: example("multiphysics_current_pulse3d"), [(STRESS_FREE, "27 K")],
                          ["physics.structure.stress_free_temperature"]),
    "a cooled part in 2D": (lambda: example("multiphysics_cooled_chip2d"), [(STRESS_FREE, "27 K")],
                            ["physics.structure.stress_free_temperature"]),
    "a sweep": (bar, [(("study",), {"type": "sweep", "parameter": ".".join(STRESS_FREE),
                                    "values": {"unit": "K", "values": [300, 27]}})], ["physics.structure.stress_free_temperature"]),
}


@pytest.mark.parametrize("case", COLD)
def test_a_celsius_value_in_kelvin_is_told_once_at_its_path(case):
    made, changes, paths = COLD[case]
    assert [d.path for d in found(Document.from_dict(put(made(), *changes)), CELSIUS)] == paths


def test_a_right_chain_and_a_cryogenic_one_are_silent_and_accept_is_read():
    cryogenic = put(bar(), (STRESS_FREE, "77 K"), (WALLS, {"left": "77 K", "right": "77 K"}))
    assert not found(Document.from_dict(bar()), CELSIUS) and not found(Document.from_dict(cryogenic), CELSIUS)
    cold = {"value": "77 K", "accept": {CELSIUS: "liquid nitrogen"}}
    told = found(Document.from_dict(put(bar(), (STRESS_FREE, "293 K"), (WALLS, {"left": cold, "right": cold}))), CELSIUS)
    assert [d.acknowledged for d in told] == ["liquid nitrogen"] * 2


# ------------------------------------------------------------------------------------------------- above 4000 K

def joule_twin(volts):
    tree = bar()
    tree.pop("couplings")
    tree["openphysics"] = "0.3"
    tree["physics"] = {"joule": {"type": "joule.steady3d", "prescribed_electric_potential": {"left": volts, "right": "0 V"},
                                 "prescribed_temperature": {"left": "300 K", "right": "300 K"}}}
    tree["materials"]["alloy"] = {k: v for k, v in tree["materials"]["alloy"].items() if k.endswith("conductivity")}
    return tree


@pytest.mark.parametrize("volts, told", [("1.6 V", 0), ("2 V", 1)])
def test_a_chain_above_4000_kelvin_is_told_as_the_joule_document(volts, told):
    chain, twin = solve(put(bar(), (CURRENT, volts))), solve(joule_twin(volts))
    assert float(np.max(chain.results["heat"].temperature)) == pytest.approx(float(np.max(twin.heat.temperature)), rel=1e-9)
    assert len(found(chain.doc, HOT)) == len(found(twin.doc, HOT)) == told
    for d in found(chain.doc, HOT):
        assert d.path == "physics.heat" and "physics.dc.prescribed_electric_potential" in d.message and d.severity == "info"


def test_no_note_where_the_document_gives_a_temperature_above_it():
    assert not found(solve(put(bar(), (CURRENT, "2 V"), (WALLS + ("left",), "5000 K"))).doc, HOT)


def pulse():
    tree = put(example("multiphysics_current_pulse3d"), (("physics", "current", "prescribed_electric_potential", "left"), "2 V"))
    tree["materials"]["copper"]["electrical_conductivity"] = {
        "model": "linear_resistivity", "reference_conductivity": "5.8e7 S/m", "reference_temperature": "300 K",
        "resistivity_temperature_coefficient": "1e-5 1/K", "valid": {"temperature": ["200 K", "50000 K"]}}
    return tree


HOT_RUNS = {
    "a loop": lambda: put(looped(), (CURRENT, "2 V")),
    "a transient study": pulse,
    "in 2D": lambda: put(example("multiphysics_joule_thermoelastic_strip"),
                         (("physics", "dc", "prescribed_electric_potential", "right"), "9 V")),
    "a sweep that uses the heat again": lambda: put(bar(), (CURRENT, "2 V"), (("study",), {
        "type": "sweep", "parameter": ".".join(STRESS_FREE), "values": {"unit": "K", "values": [290, 300]}})),
}


@pytest.mark.parametrize("case", HOT_RUNS)
def test_the_note_comes_once_at_the_heat(case):
    (told,) = found(solve(HOT_RUNS[case]()).doc, HOT)
    assert told.path == "physics.heat"


# ------------------------------------------------------------------------------------------------- the mesh of the heat

VOLTS = 1.5e-4
HEATING = {"from": "dc.joule_power_density", "to": "heat.heat_source_density", "transfer": "same_mesh"}


def chip(**heat):
    """A copper chip, 2 mm square and 1 mm high, on a board that conducts badly and is held below. A current through the chip
    alone heats it. Its peak is about a quarter low on this mesh, which no other check sees."""
    def box(name, material, x0, x1, y0, y1, z0, z1):
        return {"name": name, "type": "box", "material": material, "xmin": x0, "xmax": x1, "ymin": y0, "ymax": y1, "zmin": z0, "zmax": z1}
    return {
        "openphysics": "0.3/multiphysics.1", "name": "chip on a board",
        "geometry": {"version": 1, "components": {"p": {
            "dimension": "3d", "length_unit": "mm", "background": {"material": None},
            "domain": {"xmin": 0, "xmax": 12, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 4},
            "features": [box("board", "board", 0, 12, 0, 10, 0, 3), box("chip", "copper", 5, 7, 4, 6, 3, 4)]}}},
        "materials": {"board": {"thermal_conductivity": "0.35 W/(m K)", "electrical_conductivity": "1e-8 S/m"},
                      "copper": {"thermal_conductivity": "390 W/(m K)", "electrical_conductivity": "5.8e7 S/m"}},
        "physics": {"dc": {"type": "electric.steady3d", "prescribed_electric_potential": {"chip.x0": f"{VOLTS!r} V", "chip.x1": "0 V"}},
                    "heat": {"type": "thermal.steady3d", **(heat or {"prescribed_temperature": {"z0": "300 K"}})}},
        "couplings": {"heating": HEATING}, "mesh": {"element_size": "1 mm"}, "study": {"type": "single"},
        "results": {"save_fields": False, "plots": False}}


def written(tree):
    """The same problem with the heat of the current written as a number."""
    tree = copy.deepcopy(tree)
    tree.pop("couplings")
    tree["openphysics"] = "0.3"
    tree["physics"] = {"heat": {**tree["physics"]["heat"], "heat_source_density": {"chip": f"{5.8e7 * (VOLTS / 2e-3) ** 2!r} W/m^3"}}}
    for record in tree["materials"].values():
        record.pop("electrical_conductivity")
    return tree


def shares(d):
    return re.findall(r"([0-9.]+) % of the span", d.message)


def test_the_heat_of_a_current_is_checked_as_written_heat():
    chain, twin = solve(chip()), solve(written(chip()))
    (here,), (there,) = found(chain.doc, HEAT), found(twin.doc, HEAT)
    assert here.path == there.path == "physics.heat" and shares(here) == shares(there)
    assert float(shares(here)[1]) > 10
    np.testing.assert_allclose(chain.results["heat"].temperature, twin.temperature, rtol=1e-7)


def test_a_loop_is_told_once_and_its_answer_is_the_same_without_the_check(monkeypatch):
    tree = chip()
    tree["materials"]["copper"]["electrical_conductivity"] = {
        "model": "linear_resistivity", "reference_conductivity": "5.8e7 S/m", "reference_temperature": "300 K",
        "resistivity_temperature_coefficient": "0.0039 1/K", "valid": {"temperature": ["200 K", "900 K"]}}
    loop = looped()
    tree["physics"]["dc"]["initial_temperature"], tree["study"] = "300 K", loop["study"]
    tree["couplings"]["feedback"] = loop["couplings"]["feedback"]
    asked = []
    check = heat_resolution3d.flag
    monkeypatch.setattr(heat_resolution3d, "flag", lambda *args: (asked.append(args[3]), check(*args)))
    with_it = solve(tree)
    (told,) = found(with_it.doc, HEAT)
    assert len(asked) == 1 and with_it.loops[0]["iterations"] > 1 and float(shares(told)[1]) > 10
    assert sum(line.count(HEAT) for line in with_it.results["heat"].log) == 1
    np.testing.assert_array_equal(asked[0], with_it.results["heat"].temperature)
    monkeypatch.setattr(heat_resolution3d, "flag", lambda *args: None)
    without = solve(tree)
    for name in ("dc", "heat"):
        for key, values in without.results[name].arrays().items():
            np.testing.assert_array_equal(values, with_it.results[name].arrays()[key])


def test_the_check_is_turned_off_accepted_answered_and_skipped_as_in_a_document_of_its_own():
    held = {"prescribed_temperature": {"z0": "300 K"}}
    off = solve(chip(**held, check_resolution=False)).doc
    assert not found(off, HEAT) and len(found(off, "I-HEAT-RESOLUTION-SKIPPED")) == 1
    (told,) = found(solve(chip(**held, accept={HEAT: "a first look"})).doc, HEAT)
    assert told.acknowledged == "a first look"
    cooled = solve(chip(convection={"z0": {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}})).doc
    assert found(cooled, "W-SOURCE-RESOLUTION") and not found(cooled, HEAT)          # one finding, one warning
    radiating = solve(chip(radiation={"z0": {"emissivity": 0.9, "ambient_temperature": "300 K"}})).doc
    (skipped,) = found(radiating, "I-HEAT-RESOLUTION-SKIPPED")
    assert skipped.severity == "info" and "radiation" in skipped.message
