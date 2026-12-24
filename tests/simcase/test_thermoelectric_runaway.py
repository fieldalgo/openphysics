# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-THERMAL-RUNAWAY`` of ``thermoelectric.steady3d`` (docs/packages/simcase/thermoelectric3d.md, "No steady state").

A leg between two ends at one temperature whose resistivity rises as rho0 (1 + a theta) has theta = (cos(m (x - L/2)) / cos(m L/2) - 1) / a
with m = J (rho0 a / k)^(1/2): no current density above (pi / L) (k / (rho0 a))^(1/2) has a steady state."""
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, DocumentError, run, thermoelectric_runaway

LENGTH, SIDE, SIGMA, KAPPA, RISE = 2e-3, 5e-4, 1e5, 1.5, 0.004
LARGEST = math.pi / LENGTH * math.sqrt(KAPPA * SIGMA / RISE) * SIDE ** 2
CODE = "W-THERMAL-RUNAWAY"


def leg(share, count, seebeck="0 V/K"):
    """``share`` of the largest current through a leg of ``count`` elements."""
    return {"openphysics": "0.3", "name": "leg", "study": {"type": "single"}, "results": {"save_fields": False, "plots": False},
            "materials": {"m": {
                "electrical_conductivity": {
                    "model": "linear_resistivity", "reference_conductivity": f"{SIGMA!r} S/m", "reference_temperature": "300 K",
                    "resistivity_temperature_coefficient": f"{RISE!r} 1/K", "valid": {"temperature": ["200 K", "5000 K"]}},
                "thermal_conductivity": f"{KAPPA!r} W/(m K)", "seebeck_coefficient": seebeck}},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm", "domain": dict(xmin=0, xmax=0.5, ymin=0, ymax=0.5, zmin=0, zmax=2),
                "background": {"material": None}, "features": [{"name": "s", "type": "layers", "z0": 0, "layers": [
                    {"name": "leg", "thickness": 2, "material": "m"}]}]}}},
            "physics": {"te": {
                "type": "thermoelectric.steady3d", "initial_temperature": "300 K", "prescribed_temperature": {"z0": "300 K", "z1": "300 K"},
                "inward_current": {"z0": f"{share * LARGEST!r} A"}, "prescribed_electric_potential": {"z1": "0 V"},
                "iteration": {"temperature_tolerance": "1e-6 K"}}},
            "mesh": {"element_size": f"{1000 * LENGTH / count!r} mm"}}


def told(document):
    result = run(Document.from_dict(copy.deepcopy(document)), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == CODE]


@pytest.mark.parametrize("count, share", [(2, 1.02), (2, 1.2), (4, 1.01)])
def test_a_current_without_a_steady_state_is_told(count, share):
    """Coarse legs answered such currents without a word; a leg of 16 elements finds nothing."""
    _result, notes = told(leg(share, count))
    assert len(notes) == 1 and notes[0].path == "physics.te.inward_current" and "may have no steady state" in notes[0].message
    with pytest.raises(DocumentError):
        told(leg(share, 16))


def test_a_leg_cooled_along_its_sides_is_told():
    """With h P/A on the sides the largest current is ((h P/A + k (pi/L)^2) / (rho0 a))^(1/2) A. One element thick, every edge of
    the leg lies on a cooled surface."""
    film = 400.0
    cooled = math.sqrt(1 + film * 4 / SIDE / (KAPPA * (math.pi / LENGTH) ** 2))
    assert cooled > 1.3

    def with_air(share, count):
        document = leg(share * cooled, count)
        document["physics"]["te"]["convection"] = {side: {
            "heat_transfer_coefficient": f"{film} W/(m^2 K)", "ambient_temperature": "300 K"} for side in ("left", "right", "bottom", "top")}
        return document
    assert "may have no steady state" in told(with_air(1.03, 3))[1][0].message
    with pytest.raises(DocumentError):
        told(with_air(1.03, 16))
    assert not told(with_air(0.8, 8))[1]


def test_a_leg_of_one_element_is_told_that_it_shows_no_rise():
    """Both ends given: the answer is 300 K at any current."""
    for share, end in ((0.9, "300 K"), (1.3, "300 K"), (1.3, "301 K"), (2.0, "300 K")):
        document = leg(share, 1)
        document["physics"]["te"]["prescribed_temperature"]["z1"] = end
        result, notes = told(document)
        assert result.solution.temperature.max() <= 301
        assert "every temperature of this mesh is given" in notes[0].message and "may have no steady state" in notes[0].message
    assert not told(leg(0.2, 1))[1]


def test_a_steady_leg_is_left_alone():
    for share, count in ((0.5, 2), (0.8, 8), (0.9, 16)):
        result, notes = told(leg(share, count, seebeck="200 uV/K"))
        assert not notes and result.solution.temperature.max() > 350
    assert not told(leg(0.8, 4))[1]


@pytest.mark.parametrize("name", ["thermoelectric_generator_leg", "verification_thermoelectric_generator"])
def test_a_generator_is_left_alone(name):
    """Only an external resistor and 0 V: no current or voltage is given that could be beyond an end. Both examples were told
    that every temperature of their mesh is given."""
    document = json.loads((Path(__file__).resolve().parents[2] / f"examples/simcase/{name}.json").read_text(encoding="utf-8"))
    document["results"] = {**document.get("results", {}), "save_fields": False, "plots": False}
    result, notes = told(document)
    assert np.any(result.solution.current_density) and not notes


@pytest.mark.parametrize("volts", ["0 V", "50 mV"])
@pytest.mark.parametrize("count", [1, 2, 4])
def test_equal_voltages_across_a_warm_leg_are_left_alone(volts, count):
    """The Seebeck voltage of 200 K drives a current through the short circuit; raising both voltages does nothing to it. The
    properties change by more than half over the rise, so the end is looked for."""
    document = leg(0.5, count, seebeck="200 uV/K")
    entry = document["physics"]["te"]
    del entry["inward_current"]
    entry["prescribed_temperature"]["z1"] = "500 K"
    entry["prescribed_electric_potential"] = {"z0": volts, "z1": volts}
    result, notes = told(document)
    assert np.any(result.solution.current_density)
    assert not notes


def test_accept_acknowledges_and_no_number_changes(monkeypatch):
    document = leg(1.02, 2)
    with_it, notes = told(document)
    assert notes[0].acknowledged is None
    document["physics"]["te"]["accept"] = {CODE: "seen"}
    assert told(document)[1][0].acknowledged == "seen"
    monkeypatch.setattr(thermoelectric_runaway, "flag", lambda *_a: None)
    without = told(document)[0]
    assert np.array_equal(with_it.solution.temperature, without.solution.temperature)
    assert np.array_equal(with_it.solution.electric_potential, without.solution.electric_potential)


def test_the_distance_to_the_end_of_a_pole():
    """theta goes as 1 / (x* - x) near the end, so T' / (2 T'') is a quarter of the distance on the leg's own mesh."""
    def highest(share):
        return float(told(leg(share, 12))[0].solution.temperature.max()) - 300
    a, b = highest(0.95), highest(0.96)
    end = math.log(0.95) + (math.log(0.96) - math.log(0.95)) / (1 - a / b)          # 1/theta is a straight line there
    kept, look = [], thermoelectric_runaway.look
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(thermoelectric_runaway, "look", lambda *z: kept.append(look(*z)) or kept[-1])
        told(leg(0.96, 12))
    assert kept[0][0] == pytest.approx((end - math.log(0.96)) / 4, rel=0.15) and kept[0][2] > 0.99
