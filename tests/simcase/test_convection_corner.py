# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONVECTION-CORNER``: the heat that long elements let out where convection meets a fixed temperature. Each estimate
is judged against the same document on a much finer mesh."""
import copy
import json
import re
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, convection_corner, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
KINDS = ("thermal.steady2d", "thermal.transient2d", "thermal.steady3d", "thermal.transient3d", "joule.steady2d",
         "joule.temperature2d", "joule.steady3d", "joule.transient3d", "thermoelectric.steady3d",
         "thermoelectric.transient3d", "thermal.conjugate2d", "thermal.conjugate3d", "thermal.buoyant2d",
         "mechanics.thermoelastic2d", "mechanics.thermoelastic3d", "mechanics.transient_thermoelastic3d",
         "em.induction_heating3d")


def convection(name, h_c, ambient="300 K"):
    return {name: {"heat_transfer_coefficient": f"{h_c} W/(m^2 K)", "ambient_temperature": ambient}}


def document(kind, size, h_c, dimension="2d", conductivity="10 W/(m K)", fixed="left", cooled="bottom", box=(2, 1), **physics):
    component = {"dimension": dimension, "length_unit": "mm", "background": {"material": "m"},
                 "domain": {"xmin": 0, "xmax": box[0], "ymin": 0, "ymax": box[1]}}
    if dimension == "2d":
        component["depth"] = None
    if dimension == "3d":
        component["domain"].update(zmin=0, zmax=1)
        component["selections"] = {"west": {"boundary": "domain.x0"}, "floor": {"boundary": "domain.z0"},
                                   "east": {"boundary": "domain.x1"}}
    material = {"thermal_conductivity": conductivity}
    if "joule" in kind:
        material["electrical_conductivity"] = "100 S/m"
    entry = {"type": kind, "prescribed_temperature": {fixed: "400 K"}, "convection": convection(cooled, h_c), **physics}
    return {"openphysics": "0.3", "name": "corner", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"m": material}, "physics": {"heat": entry}, "mesh": {"element_size": size},
            "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def solve(doc, monkeypatch, order=1):
    """The result's warnings, its convective heat rate, and the estimated excess of ``convection_corner``."""
    seen = []
    corners = convection_corner.corners
    monkeypatch.setattr(convection_corner, "corners", lambda *args: seen.append(corners(*args)) or seen[-1])
    result = run(Document.from_dict(doc), verbose=False)
    found, rates = seen[0]
    monkeypatch.undo()
    warnings = [d for d in result.doc.diagnostics if d.code == "W-CONVECTION-CORNER"]
    estimate = sum(convection_corner.excess(biot, order) * scale for *_place, biot, scale in found)
    return warnings, sum(rates.values()), estimate


@pytest.mark.parametrize("options", [
    {"kind": "thermal.steady2d", "h_c": 2e5},
    {"kind": "thermal.steady2d", "h_c": 800, "conductivity": "0.04 W/(m K)"},
    {"kind": "thermal.steady2d", "h_c": 2e5, "dimension": "axisymmetric", "fixed": "bottom", "cooled": "right"},
    {"kind": "joule.steady2d", "h_c": 2e5, "prescribed_electric_potential": {"left": "0.1 V", "right": "0 V"}}],
    ids=["plate", "insulation", "axisymmetric", "joule"])
def test_the_estimate_follows_the_error_of_a_coarse_mesh(options, monkeypatch):
    warned = set()
    _none, fine, rest = solve(document(size="0.0125 mm", **options), monkeypatch)
    for size in ("0.2 mm", "0.1 mm", "0.025 mm"):
        warnings, rate, estimate = solve(document(size=size, **options), monkeypatch)
        excess = rate - (fine - rest)
        error = excess / (fine - rest)
        if error > 0.07:
            assert 0.6 < estimate / excess < 1.6
            assert [d.path for d in warnings] == [f"physics.heat.convection.{options.get('cooled', 'bottom')}"]
        if error < 0.03:
            assert not warnings
        warned.add(bool(warnings))
    assert warned == {True, False}


def test_the_element_length_it_names_is_enough(monkeypatch):
    options = {"kind": "thermal.steady2d", "h_c": 3e5}
    warnings, _rate, _estimate = solve(document(size="0.2 mm", **options), monkeypatch)
    text = warnings[0].message
    length, factor = map(float, re.search(r"Elements of about (\S+) m there \((\S+) of", text).groups())
    assert length == pytest.approx(factor * float(re.search(r"e = (\S+) m\)", text)[1]), rel=0.1)
    # as element_size: the mesher's triangles are at most that long
    warnings, rate, estimate = solve(document(size=f"{length * 1e3:.6f} mm", **options), monkeypatch)
    assert not warnings and 0.02 < estimate / rate < 0.05


def test_3d_and_transient_documents_are_checked(monkeypatch):
    times = {"type": "transient", "time": {"unit": "ms", "values": [0, 5, 20]}}
    for h_c, expected in ((1e6, True), (1e3, False)):
        warnings, _rate, _estimate = solve(document("thermal.steady3d", "0.2 mm", h_c, "3d", fixed="west", cooled="floor",
                                                    box=(1, 0.4)), monkeypatch)
        assert bool(warnings) == expected
        doc = document("thermal.transient3d", "0.2 mm", h_c, "3d", fixed="west", cooled="floor", box=(1, 0.4),
                       initial_temperature="400 K")
        doc["materials"]["m"]["volumetric_heat_capacity"] = "1e6 J/(m^3 K)"
        doc["study"] = times
        assert bool(solve(doc, monkeypatch)[0]) == expected


def test_boundaries_that_do_not_touch_or_agree_give_no_warning(monkeypatch):
    apart = document("thermal.steady2d", "0.2 mm", 1e6, cooled="right")
    assert solve(apart, monkeypatch)[0] == []
    agree = document("thermal.steady2d", "0.2 mm", 1e6)
    agree["physics"]["heat"]["convection"]["bottom"]["ambient_temperature"] = "400 K"
    assert solve(agree, monkeypatch)[0] == []


def test_heat_that_comes_in_is_estimated_alike(monkeypatch):
    doc = document("thermal.steady2d", "0.2 mm", 1e6)
    doc["physics"]["heat"]["convection"]["bottom"]["ambient_temperature"] = "500 K"
    warnings, rate, estimate = solve(doc, monkeypatch)
    _other, outward, same = solve(document("thermal.steady2d", "0.2 mm", 1e6), monkeypatch)
    assert rate == pytest.approx(-outward) and estimate == pytest.approx(same) and len(warnings) == 1


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def slab_under_a_flow(size, h_c, order=2):
    """Insulation under a channel flow, cooled from below on both sides of a hole held at 340 K."""
    doc = example("conjugate_chip_channel")
    component = doc["geometry"]["components"]["channel"]
    component["domain"].update(ymin=-2)
    component["features"] = [
        {"name": "slab", "type": "rect", "x": 0, "y": -2, "w": 20, "h": 2, "material": "silicon"},
        {"name": "cut", "type": "rect", "x": 8, "y": -2, "w": 4, "h": 1, "material": None}]
    doc["materials"]["silicon"] = {"thermal_conductivity": "0.5 W/(m K)", "source": "test value"}
    entry = doc["physics"]["cooling"]
    del entry["heat_source_density"]
    entry["flow"]["prescribed_velocity"] = {"top": ["0 m/s", "0 m/s"], "left": ["5 mm/s", "0 m/s"]}
    entry.update(prescribed_temperature={"left": "300 K", "outer": "340 K"}, convection=convection("bottom", h_c),
                 element_order=order)
    doc["mesh"]["element_size"] = size
    return doc


def test_conjugate_heat_on_quadratic_elements(monkeypatch):
    warnings, fine, rest = solve(slab_under_a_flow("0.25 mm", 5e3), monkeypatch, order=2)
    assert not warnings
    for size in ("1 mm", "0.5 mm"):
        warnings, rate, estimate = solve(slab_under_a_flow(size, 5e3), monkeypatch, order=2)
        assert [d.path for d in warnings] == ["physics.cooling.convection.bottom"]
        assert 0.6 < estimate / (rate - (fine - rest)) < 1.6
    assert solve(slab_under_a_flow("1 mm", 5e3, order=1), monkeypatch)[0]


def test_the_convective_rate_of_quadratic_elements_is_the_solvers(monkeypatch):
    doc = slab_under_a_flow("1 mm", 5e3)
    seen = []
    corners = convection_corner.corners
    monkeypatch.setattr(convection_corner, "corners", lambda *args: seen.append(corners(*args)) or seen[-1])
    result = run(Document.from_dict(doc), verbose=False)
    assert seen[0][1]["bottom"] == pytest.approx(-result.heat_by_tag()["bottom"], rel=1e-12)


def test_buoyant_flow_is_checked(monkeypatch):
    doc = example("buoyant_cavity")
    doc["geometry"]["components"]["cavity"]["domain"].update(xmax=20, ymax=20)
    entry = doc["physics"]["convection"]
    entry["prescribed_temperature"] = {"left": "298.15 K"}
    for h_c, expected in ((50, True), (1, False)):
        entry["convection"] = convection("bottom", h_c, "288.15 K")
        assert bool(solve(doc, monkeypatch)[0]) == expected


@pytest.mark.parametrize("order", [1, 2])
def test_the_heat_stage_of_a_thermoelastic_solid_is_checked(order, monkeypatch):
    doc = example("tracing_electron_gap")
    component = doc["geometry"]["components"]["gap"]
    component["domain"] = {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 0.4}
    component["domain"].update(zmin=0, zmax=0.5)
    component["features"][0]["layers"] = [{"name": "plate", "thickness": 0.5, "material": "m"}]
    doc["materials"] = {"m": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "thermal_conductivity": "10 W/(m K)",
                              "linear_expansion_coefficient": "12 ppm/K", "source": "test value"}}
    doc.update(mesh={"element_size": "0.2 mm"}, study={"type": "single"})
    for h_c, expected in ((1e6, True), (1e3, False)):
        doc["physics"] = {"solid": {
            "type": "mechanics.thermoelastic3d", "element_order": order, "stress_free_temperature": "300 K",
            "prescribed_temperature": {"left": "400 K"}, "supports": {"right": "fixed"},
            "convection": convection("z0", h_c)}}
        warnings = solve(doc, monkeypatch)[0]
        assert [d.path for d in warnings] == (["physics.solid.convection.z0"] if expected else [])


def test_the_heat_stage_of_induction_heating_is_checked(monkeypatch):
    doc = example("induction_rod_in_solenoid")
    for h_c, expected in ((1e5, True), (10, False)):
        doc["physics"]["heat"]["convection"] = convection("shell.top", h_c, "280 K")
        assert bool(solve(doc, monkeypatch)[0]) == expected


def shipped():
    for path in sorted(EXAMPLES.glob("*.json")):
        physics = [p for p in (json.loads(path.read_text(encoding="utf-8")).get("physics") or {}).values()
                   if isinstance(p, dict)]
        if len(physics) == 1 and physics[0].get("type") in KINDS and physics[0].get("convection"):
            yield path.stem


@pytest.mark.parametrize("name", list(shipped()))
def test_no_shipped_example_warns(name):
    result = run(Document.from_dict(copy.deepcopy(json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8")))),
                 verbose=False)
    assert not [d for d in result.doc.diagnostics if d.code == "W-CONVECTION-CORNER"]


def test_the_factor_brings_the_excess_to_the_limit():
    found = [("a", np.zeros(2), 1e-3, 12.0, 300.0), ("a", np.zeros(2), 1e-3, 4.0, 300.0)]
    rate = 5000.0
    factor = convection_corner.finer(found, rate)
    now = sum(convection_corner.excess(biot) * scale for *_place, biot, scale in found)
    then = sum(convection_corner.excess(factor * biot) * scale for *_place, biot, scale in found)
    assert then == pytest.approx(convection_corner.EXCESS_LIMIT * (rate - now + then), rel=1e-9)
