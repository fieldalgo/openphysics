# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONVECTION-CORNER``: the heat that coarse elements let through where convection meets a fixed temperature. Each
estimate is judged against the same document on a much finer mesh."""
import copy
import json
import math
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


def solve(doc, monkeypatch):
    """The result's warnings, its convective heat rate, and the estimated excess of ``convection_corner``."""
    seen = []
    corners = convection_corner.corners
    monkeypatch.setattr(convection_corner, "corners", lambda *args: seen.append(corners(*args)) or seen[-1])
    result = run(Document.from_dict(doc), verbose=False)
    found, rates = seen[0]
    monkeypatch.undo()
    warnings = [d for d in result.doc.diagnostics if d.code == "W-CONVECTION-CORNER"]
    estimate = sum(corner.excess() for corner in found)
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
            assert [d.path for d in warnings] == [f"physics.heat.convection.{options.get('cooled', 'bottom')}"
                                              ".heat_transfer_coefficient"]
        if error < 0.03:
            assert not warnings
        warned.add(bool(warnings))
    assert warned == {True, False}


def test_the_element_length_it_names_is_enough(monkeypatch):
    options = {"kind": "thermal.steady2d", "h_c": 3e5}
    warnings, _rate, _estimate = solve(document(size="0.2 mm", **options), monkeypatch)
    text = warnings[0].message
    length, factor = map(float, re.search(r"Elements of (\S+) m there \((\S+) of", text).groups())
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
    assert "they let in about" in warnings[0].message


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
    warnings, fine, rest = solve(slab_under_a_flow("0.25 mm", 5e3), monkeypatch)
    assert not warnings
    for size in ("1 mm", "0.5 mm"):
        warnings, rate, estimate = solve(slab_under_a_flow(size, 5e3), monkeypatch)
        assert [d.path for d in warnings] == ["physics.cooling.convection.bottom.heat_transfer_coefficient"]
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
        assert [d.path for d in warnings] == (["physics.solid.convection.z0.heat_transfer_coefficient"] if expected else [])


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


def corner(power, drop, conduction, cooling):
    return convection_corner.Corner("a", np.zeros(2), 1e-3, 1.0, power, drop, conduction, cooling)


def test_the_factor_brings_the_excess_below_the_limit():
    found = [corner(1.0, 0.9, 200.0, 600.0), corner(0.5, 0.4, 300.0, 100.0)]
    rate = 5000.0
    factor = convection_corner.finer(found, rate)
    now, then = (sum(c.excess(f) for c in found) for f in (1.0, factor))
    assert then == pytest.approx(0.8 * convection_corner.EXCESS_LIMIT * (rate - now + then), rel=1e-9)
    assert corner(0.5, 0.4, 300.0, 100.0).excess(1.0 - 1e-12) == pytest.approx(400.0)


def test_the_power_beside_a_corner():
    """Closed forms: 90 degrees over the angle, and tan(p a) tan(p b) = k_b/k_a where two materials meet."""
    power = convection_corner.power
    for degrees in (20, 45, 90, 180, 270, 350):
        angle = math.radians(degrees)
        assert power([(angle, 3.0)]) == pytest.approx(90 / degrees, rel=1e-12)
        assert power([(angle / 7, 3.0)] * 7) == pytest.approx(90 / degrees, rel=1e-9)
    for a, b, ratio in ((90, 90, 10.0), (45, 135, 0.1), (180, 90, 0.01)):
        p = power([(math.radians(a), ratio), (math.radians(b), 1.0)])
        assert math.tan(p * math.radians(a)) * math.tan(p * math.radians(b)) == pytest.approx(ratio, rel=1e-9)


def bar_corners(stretch, conductivity, h_c, temperature=None):
    """The corners of a 2 x 0.4 x 1 mm box, stretched along its axes, with x0 held at 400 K and z0 cooled."""
    from galerkin.mesh3d import box_mesh
    from galerkin.thermal3d import solve_steady_heat_3d
    mesh = box_mesh(*(np.array([2e-3, 4e-4, 1e-3]) * stretch), 10, 2, 5)
    fixed = {int(node): 400.0 for node in mesh.boundary["x0"]}
    if temperature is None:
        temperature = np.asarray(solve_steady_heat_3d(mesh, thermal_conductivity=conductivity, prescribed_temperature=fixed,
                                                      convection={"z0": (h_c, 300.0)}).temperature)
    if callable(conductivity):
        conductivity = conductivity(mesh)
    return convection_corner.corners(mesh, conductivity, fixed, {"z0": (h_c, 300.0)}, temperature), temperature


def test_a_conductivity_that_depends_on_the_direction():
    """In the coordinates x/sqrt(k_x), y/sqrt(k_y), z/sqrt(k_z) the heat equation is that of a number: the same corners."""
    k = np.array([40.0, 7.0, 5.0])
    stretch = k ** -0.5
    (equal, rates), temperature = bar_corners(stretch, 1.0 / stretch.prod(), 2e5 / stretch[:2].prod())
    turned = np.linalg.qr(np.random.default_rng(1).normal(size=(3, 3)))[0]
    for given in (np.diag(k), k, lambda mesh: np.broadcast_to(np.diag(k), (len(mesh.tets), 3, 3))):
        (found, same), _t = bar_corners(np.ones(3), given, 2e5, temperature)
        assert same["z0"] == pytest.approx(rates["z0"], rel=1e-12) and len(found) == len(equal) > 0
        for one, other in zip(found, equal):
            assert one.power == pytest.approx(other.power, rel=1e-9)
            assert one.excess() == pytest.approx(other.excess(), rel=1e-9)
    (number, _rates), temperature = bar_corners(np.ones(3), 10.0, 2e5)
    (matrix, _rates), _t = bar_corners(np.ones(3), 10.0 * turned @ turned.T, 2e5, temperature)
    for one, other in zip(matrix, number):
        assert (one.power, one.biot, one.excess()) == pytest.approx((other.power, other.biot, other.excess()), rel=1e-12)


def pad(size, h_c, inner="10 W/(m K)"):
    """The floor of a plate held at 400 K for x < 1 mm and cooled beyond (180 degrees); ``inner`` conducts above the
    fixed part."""
    doc = document("thermal.steady2d", size, h_c, box=(2, 1), fixed="hot", cooled="cold")
    component = doc["geometry"]["components"]["c"]
    component["features"] = [{"name": "f", "type": "rect", "x": 0, "y": 0, "w": 1, "h": 0.5, "material": "n"}]
    component["selections"] = {"hot": {"boundary": {"between": ["f", "exterior"]}},
                               "cold": {"boundary": {"between": ["background", "exterior"]}}}
    doc["materials"]["n"] = {"thermal_conductivity": inner}
    return doc


@pytest.mark.parametrize("inner, h_c", [("10 W/(m K)", 5e4), ("1 W/(m K)", 5e4), ("100 W/(m K)", 2e5)])
def test_a_flat_side_and_two_materials(inner, h_c, monkeypatch):
    """A review of 2026-12-24 found errors of 10 to 39 % here without a warning."""
    _none, fine, rest = solve(pad("0.0125 mm", h_c, inner), monkeypatch)
    seen = 0
    for size in ("0.2 mm", "0.1 mm"):
        warnings, rate, estimate = solve(pad(size, h_c, inner), monkeypatch)
        excess = rate - (fine - rest)
        if excess > 0.07 * (fine - rest):
            seen += 1
            assert len(warnings) == 1 and 0.6 < estimate / excess < 1.6
        if excess < 0.03 * (fine - rest):
            assert not warnings
    assert seen


def test_a_length_that_no_mesh_reaches_is_not_recommended(monkeypatch):
    text = solve(pad("0.2 mm", 2e5, "0.05 W/(m K)"), monkeypatch)[0][0].message
    assert "Finer elements bring it down too slowly to help" in text and "Elements of" not in text


def test_the_command_line_prints_it_and_strict_stops_unless_it_is_accepted(tmp_path, capsys):
    from simcase.cli import main
    doc = document("thermal.steady2d", "0.2 mm", 2e5)
    path = tmp_path / "corner.json"
    for accept, code in ((False, 3), (True, 0)):
        if accept:
            entry = doc["physics"]["heat"]["convection"]["bottom"]
            entry["heat_transfer_coefficient"] = {"value": entry["heat_transfer_coefficient"],
                                                  "accept": {"W-CONVECTION-CORNER": "a coarse look"}}
        path.write_text(json.dumps(doc), encoding="utf-8")
        assert main(["run", str(path), "--out", str(tmp_path / str(accept)), "--strict"]) == code
        printed = capsys.readouterr()
        assert printed.out.count("warning W-CONVECTION-CORNER at") == 1
        assert ("W-CONVECTION-CORNER" in printed.err) != accept
        assert ("Acknowledged: a coarse look" in printed.out) == accept
