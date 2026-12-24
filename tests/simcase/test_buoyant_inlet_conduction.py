# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.buoyant2d``: ``W-INLET-CONDUCTION`` of an inlet that touches a heated solid. The kind holds the points that the
inlet shares with the solid, so most of a copper plate's heat leaves there; a duct that starts before the plate loses nothing."""
import json
from types import SimpleNamespace

import pytest

from simcase import Document, run

REST = ["0 m/s", "0 m/s"]


def plate(start=0, inlet="entry", speed="20 mm/s"):
    """Water over a 1 mm copper plate, 10 mm long, 2e4 W/m^2 from below; the duct starts ``start`` mm before it."""
    features = [{"name": "duct", "type": "rect", "x": -start, "y": 1, "w": 10 + start, "h": 2, "material": "water"}]
    if start:
        features.insert(0, {"name": "below", "type": "rect", "x": -start, "y": 0, "w": start, "h": 1, "material": None})
    walls = {"top": REST, **({"outer": REST} if start else {})}
    return {"openphysics": "0.3", "name": "a plate that reaches the inlet",
            "geometry": {"version": 1, "components": {"channel": {
                "length_unit": "mm", "dimension": "2d", "depth": None,
                "domain": {"xmin": -start, "xmax": 10, "ymin": 0, "ymax": 3}, "background": {"material": "copper"},
                "features": features, "selections": {"entry": {"boundary": "duct.left"}}}}},
            "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3",
                                    "thermal_conductivity": "0.6 W/(m K)", "volumetric_heat_capacity": "4.18e6 J/(m^3 K)",
                                    "isobaric_expansion_coefficient": "2e-4 1/K"},
                          "copper": {"thermal_conductivity": "400 W/(m K)"}},
            "physics": {"cooling": {
                "type": "thermal.buoyant2d", "reference_temperature": "300 K",
                "gravitational_acceleration": ["0 m/s^2", "-9.81 m/s^2"],
                "flow": {"prescribed_velocity": {**walls, inlet: [speed, "0 m/s"]}, "traction": {"right": ["0 Pa", "0 Pa"]}},
                "prescribed_temperature": {inlet: "300 K"}, "inward_heat_flux": {"bottom": "2e4 W/m^2"}}},
            "mesh": {"element_size": "0.5 mm"}}


def told(document):
    result = run(Document.from_dict(document), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == "W-INLET-CONDUCTION"]


@pytest.mark.parametrize("inlet, words", [("entry", "holds the points it shares with a solid"),
                                          ("left", "holds the solid that ends there")])
def test_an_inlet_on_a_heated_plate_says_what_it_takes(inlet, words):
    result, (found,) = told(plate(inlet=inlet))
    rate = result.heat_by_tag()[inlet]
    assert rate < -0.75 * 200                                        # W/m, of the 200 put in
    assert found.path == f"physics.cooling.prescribed_temperature.{inlet}"
    assert words in found.message and f"takes {-rate:.3g} W/m" in found.message
    assert "tart the duct before the solid" in found.message and "name the fluid" not in found.message


@pytest.mark.parametrize("speed", ["20 mm/s", "2 mm/s"])
def test_a_duct_that_starts_before_the_plate_is_silent(speed):
    result, found = told(plate(start=4, speed=speed))
    assert not found and abs(result.heat_by_tag()["entry"]) < 0.1


def test_a_first_attempt_that_diverged_does_not_stop_the_saving(tmp_path):
    """Newton can run to NaN at full gravity and converge when gravity is ramped; the residual of that attempt is null."""
    result, _found = told(plate(start=4))
    engine = result.engine
    ramped = ((1.0, 10, float("nan"), False), *engine.continuation)
    result.engine = SimpleNamespace(**{k: getattr(engine, k) for k in dir(engine) if not k.startswith("__")} | {"continuation": ramped})
    result.save(tmp_path / "out")
    saved = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))["continuation"]
    assert saved[0]["residual"] is None and saved[0]["converged"] is False and saved[-1]["residual"] < 1e-8
