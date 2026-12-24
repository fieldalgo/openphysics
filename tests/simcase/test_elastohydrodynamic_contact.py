# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.elastohydrodynamic_contact`` documents: the checks K1 to K10 registered before they were run
(docs/packages/simcase/elastohydrodynamic_contact.md, "Validation")."""
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

import simcase
from galerkin import elastohydrodynamic as ehl
from simcase import Document, DocumentError, examples
from simcase import elastohydrodynamic_contact as kind
from simcase import results_common
from simcase.cli import main

BALL, ROLLER = examples.EXAMPLES["ehl_ball_on_race"], examples.EXAMPLES["ehl_roller_on_flat"]
SHEET, ENTRY, BODIES = "materials.oil.data_sheet.", "physics.contact.", "geometry.contact.bodies."
#: NASA TN D-7736, Table I(b): kinematic viscosity in cS and density in g/ml at 100, 210 and 300 degF
TABLE = {
    "advanced ester": (25.8, .979, 5.1, .932, 2.3, .895), "formulated advanced ester": (28.2, .980, 5.3, .935, 2.4, .897),
    "polyalkyl aromatic": (30.0, .851, 5.0, .815, 2.3, .783), "polyalkyl aromatic + resin": (37.7, .853, 6.1, .814, 2.6, .781),
    "paraffinic, lot 3": (493, .839, 42.6, .806, 14.0, .778), "paraffinic, lot 4": (447, .839, 40.4, .806, 13.0, .778),
    "paraffinic, lot 4 + additive": (447, .839, 40.4, .806, 13.0, .778), "paraffinic, lot 2 + additive": (442, .836, 40.0, .799, 12.9, .770),
    "C-ether": (25.0, 1.18, 4.1, 1.14, 2.0, 1.10), "naphthenic": (78.0, .873, 8.2, .836, 3.3, .803),
    "naphthenic + resin": (91.9, .876, 9.4, .838, 3.5, .805), "traction fluid": (37.2, .922, 4.0, .882, 1.9, .850),
    "fluorinated polyether": (96.6, 1.87, 11.5, 1.76, 4.0, 1.67)}
KELVIN = [(f - 32) / 1.8 + 273.15 for f in (100, 210, 300)]


def changed(tree, changes):
    """A copy of ``tree`` with each dotted path of ``changes`` set (None deletes the key)."""
    out = copy.deepcopy(tree)
    for path, value in changes.items():
        *parents, last = path.split(".")
        node = out
        for key in parents:
            node = node[key]
        if value is None:
            node.pop(last, None)
        else:
            node[last] = value
    return out


def run(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


#: a lightly loaded ball on the race and on a flat: under a second on 33 nodes
SMALL = changed(BALL, {ENTRY + "node_count": 33, ENTRY + "force": "20 N"})
LIGHT = changed(BALL, {ENTRY + "node_count": 33, ENTRY + "force": "20 N", BODIES + "race.radius": ["flat", "flat"], BODIES + "race.rms_roughness": "0.03 um"})


def refusal(tree):
    with pytest.raises(DocumentError) as error:
        Document.from_dict(copy.deepcopy(tree)).validate()
    return error.value.code, error.value.path


@pytest.mark.parametrize("sides, across", [(("flat", "flat"), 1.0), (("19.65 mm", "-6.6 mm"), None)], ids=["circular", "elliptic"])
def test_k1_a_point_document_is_the_engine_call(sides, across):
    s = run(changed(SMALL, {BODIES + "race.radius": list(sides), ENTRY + "wall_velocity": {"ball": "4 m/s", "race": "5 m/s"}}))
    mu = 0.87e3 / (1 + 7e-4 * 55) * walther(343.15, (313.15, 373.15), (46, 6.8)) * 1e-6
    radii = (6.35e-3, 6.35e-3) if across else (1 / (1 / 6.35e-3 + 1 / 19.65e-3), 1 / (1 / 6.35e-3 - 1 / 6.6e-3))
    direct = ehl.solve_point_contact(
        reduced_radius=radii, force=20.0, wall_velocity=(4.0, 5.0), node_count=33, youngs_modulus=(207e9,) * 2, poisson_ratio=(0.3,) * 2,
        dynamic_viscosity=ehl.RoelandsViscosity(dynamic_viscosity=mu, pressure_viscosity_coefficient=2e-8))
    same(s, direct, ("position_x", "position_y"))
    assert s.film_friction_force == pytest.approx({"ball": direct.film_friction_force["lower"], "race": direct.film_friction_force["upper"]},
                                                  rel=1e-9)


def same(result, direct, positions):
    for key in ("smallest_gap", "central_gap", "hertz_pressure", "load_parameter", "material_parameter"):
        assert getattr(result.solved, key) == pytest.approx(getattr(direct, key), rel=1e-12), key
    for key in (*positions, "pressure", "gap", "film_fraction"):
        a, b = getattr(result.solved, key), getattr(direct, key)
        assert np.max(np.abs(a - b)) <= 1e-12 * np.max(np.abs(b)), key


def walther(temperature, temperatures, viscosities):
    """The equation in natural logarithms, by hand: ln ln(v + 0.7) is linear in ln T whatever the base."""
    y = [math.log(math.log(v + 0.7)) for v in viscosities]
    x = [math.log(t) for t in temperatures]
    share = (math.log(temperature) - x[0]) / (x[1] - x[0])
    return math.exp(math.exp(y[0] + share * (y[1] - y[0]))) - 0.7


@pytest.mark.parametrize("law, compressibility", [("roelands", "none"), ("barus", "dowson-higginson")])
def test_k1_a_line_document_is_the_engine_call(law, compressibility):
    tree = changed(ROLLER, {"materials.oil.data_sheet": None, "materials.oil.dynamic_viscosity": "0.02 Pa s", ENTRY + "viscosity_law": law,
                            ENTRY + "compressibility": compressibility, ENTRY + "node_count": 300, ENTRY + "force": "300 N"})
    viscosity = {"roelands": ehl.RoelandsViscosity, "barus": ehl.BarusViscosity}[law]
    s = run(tree)
    direct = ehl.solve_line_contact(
        reduced_radius=0.01, force_per_depth=3e4, wall_velocity=(2.0, 2.0), youngs_modulus=(207e9,) * 2, poisson_ratio=(0.3,) * 2,
        dynamic_viscosity=viscosity(dynamic_viscosity=0.02, pressure_viscosity_coefficient=2e-8), compressibility=compressibility, node_count=300)
    same(s, direct, ("position",))
    assert s.film_friction_force["roller"] == pytest.approx(0.01 * direct.film_friction_force_per_depth["lower"], rel=1e-9)


def walther_errors():
    return {name: 1e6 * kind.walther_viscosity(KELVIN[2], KELVIN[:2], (1e-6 * v[0], 1e-6 * v[2])) / v[4] - 1 for name, v in TABLE.items()}


def test_k2_the_walther_equation_against_measured_oils():
    errors = walther_errors()
    print({k: round(v, 4) for k, v in errors.items()})
    assert sum(abs(e) <= 0.10 for e in errors.values()) >= 11, errors


def test_k3_the_density_against_measured_oils():
    errors = {}
    for name, v in TABLE.items():
        beta = (v[1] / v[3] - 1) / (KELVIN[1] - KELVIN[0])
        errors[name] = kind.density_at(KELVIN[2], v[1], KELVIN[0], beta) / v[5] - 1
    print({k: round(v, 4) for k, v in errors.items()})
    assert all(abs(e) <= 0.015 for e in errors.values()), errors


def test_k4_the_dynamic_viscosity_at_the_temperatures_given():
    v = TABLE["naphthenic"]
    beta = (v[1] / v[3] - 1) / (KELVIN[1] - KELVIN[0])
    tree = changed(BALL, {SHEET + "temperature": [f"{t!r} K" for t in KELVIN[:2]], SHEET + "kinematic_viscosity": [f"{v[0]} mm^2/s", f"{v[2]} mm^2/s"],
                          SHEET + "mass_density": f"{v[1]} g/cm^3", SHEET + "density_temperature": f"{KELVIN[0]!r} K",
                          SHEET + "isobaric_expansion_coefficient": f"{beta!r} 1/K"})
    for t, nu, rho in ((KELVIN[0], v[0], v[1]), (KELVIN[1], v[2], v[3])):
        doc = Document.from_dict(changed(tree, {ENTRY + "temperature": f"{t!r} K"}))
        assert kind.oil_at_temperature(doc).dynamic_viscosity == pytest.approx(nu * rho * 1e-3, rel=1e-9)


def test_k5_the_units_do_not_matter():
    other = changed(SMALL, {
        BODIES + "ball.radius": ["0.25 in", "0.25 in"], BODIES + "race.radius": ["1.965 cm", "-6600 um"], "materials.steel.youngs_modulus": "2.07e5 MPa",
        SHEET + "kinematic_viscosity": ["4.6e-5 m^2/s", "6.8e-6 m^2/s"], SHEET + "temperature": ["313.15 K", "373.15 K"],
        SHEET + "mass_density": "0.87 g/cm^3", SHEET + "isobaric_expansion_coefficient": "700 ppm/K", ENTRY + "temperature": "343.15 K",
        ENTRY + "force": "0.02 kN", ENTRY + "wall_velocity": {"ball": "5000 mm/s", "race": "5 m/s"}})
    a, b = run(SMALL).summary(), run(other).summary()
    for key in ("smallest_gap", "central_gap", "maximum_pressure", "hertz_pressure", "dynamic_viscosity", "smallest_film_parameter"):
        assert a[key]["value"] == pytest.approx(b[key]["value"], rel=1e-12), key
    psi = Document.from_dict(changed(SMALL, {"materials.steel.youngs_modulus": "30e6 psi"}))
    assert kind.solver_arguments(psi)["youngs_modulus"][0] == pytest.approx(30e6 * 0.45359237 * 9.80665 / 0.0254**2, rel=1e-12)


def test_k6_radii_and_turning_the_contact_round():
    block = Document.from_dict(BALL).si["geometry"]["contact"]
    assert kind.reduced_radii(block) == pytest.approx((6.35 * 19.65 / 26.0 * 1e-3, 6.35 * 6.6 / 0.25 * 1e-3), rel=1e-14)
    tree = changed(SMALL, {ENTRY + "wall_velocity": {"ball": "4 m/s", "race": "5 m/s"}})
    base = run(tree)
    bodies = tree["geometry"]["contact"]["bodies"]
    swapped = run(changed(tree, {"geometry.contact.bodies": {k: bodies[k] for k in reversed(bodies)}}))
    back = run(changed(tree, {ENTRY + "wall_velocity": {"ball": "-4 m/s", "race": "-5 m/s"}}))
    for other in (swapped, back):
        assert other.solved.smallest_gap == pytest.approx(base.solved.smallest_gap, rel=1e-9)
    assert swapped.film_friction_force == pytest.approx(base.film_friction_force, rel=1e-9)
    assert back.film_friction_force == pytest.approx({k: -v for k, v in base.film_friction_force.items()}, rel=1e-9)
    for key in ("pressure", "gap"):
        a, b = base.arrays()[key], back.arrays()[key][::-1]
        assert np.max(np.abs(a - b)) <= 1e-9 * np.max(a), key


@pytest.mark.slow
def test_k7_a_contact_of_hamrock_and_dowson_as_a_document():
    """Case 9 of their Table V (k = 6; W 0.1106e-6, U 0.1683e-11, G 4522), written as two bodies, a load and speeds."""
    rx, modulus, mu = 0.01, 2.28e11, 0.04                                                        # the module's choice, as in the engine's test
    ry, load, speed = rx * 6 ** (math.pi / 2), 0.1106e-6 * modulus * rx**2, 0.1683e-11 * modulus * rx / mu
    young, alpha = modulus * 0.91, 4522 / modulus
    tree = changed(BALL, {
        BODIES + "ball": {"radius": [f"{2 * rx!r} m", f"{ry!r} m"], "material": "steel"},
        BODIES + "race": {"radius": [f"{2 * rx!r} m", "flat"], "material": "steel"}, "materials.steel.youngs_modulus": f"{young!r} Pa",
        "materials.oil": {"dynamic_viscosity": f"{mu} Pa s", "pressure_viscosity_coefficient": f"{alpha!r} 1/Pa"},
        ENTRY + "force": f"{load!r} N", ENTRY + "wall_velocity": {"ball": f"{speed!r} m/s", "race": f"{speed!r} m/s"}, ENTRY + "node_count": 257})
    s = run(tree).solved
    direct = ehl.solve_point_contact(
        reduced_radius=(rx, ry), force=load, wall_velocity=(speed, speed), youngs_modulus=(young, young), poisson_ratio=(0.3, 0.3), node_count=257,
        dynamic_viscosity=ehl.RoelandsViscosity(dynamic_viscosity=mu, pressure_viscosity_coefficient=alpha))
    assert s.smallest_gap == pytest.approx(direct.smallest_gap, rel=1e-9)
    assert s.smallest_gap / rx == pytest.approx(6.969e-6, rel=0.1)                                 # their number, as the engine meets it


RUBBER = {"materials.steel.youngs_modulus": "9.1 MPa", ENTRY + "force": "0.4 N", ENTRY + "node_count": 49}
#: code -> (what gives it, what is just on the other side); W-EHL-FRICTION has two reasons, see the tests of N1
SIDES = {
    "W-EHL-FILM-GRID": ({}, {ENTRY + "node_count": 65}),
    "W-EHL-STARVED": ({ENTRY + "inlet_length": "0.2 mm"}, {ENTRY + "inlet_length": "0.4 mm"}),
    "W-EHL-RANGE": (RUBBER, {**RUBBER, "materials.steel.youngs_modulus": "91 MPa"}),
    "W-EHL-ROUGHNESS": ({BODIES + "race.rms_roughness": "0.05 um"}, {BODIES + "race.rms_roughness": "0.045 um"}),
    "W-OIL-EXTRAPOLATED": ({ENTRY + "temperature": "101 degC"}, {ENTRY + "temperature": "100 degC"}),
    "I-EHL-SPIKE": ({}, {**RUBBER, "materials.steel.youngs_modulus": "91 MPa"})}


@pytest.mark.parametrize("code", SIDES)
def test_k8_each_code_on_both_sides_of_its_limit(code, tmp_path):
    for changes, given in zip(SIDES[code], (True, False)):
        tree = changed(LIGHT, changes)
        found = {d.code for d in run(tree).doc.diagnostics if d.severity == "warning" or d.code == code}
        assert (code in found) == given, (changes, found)
        if given:
            path = tmp_path / "model.json"
            path.write_text(json.dumps(tree), encoding="utf-8")
            late = {c for c in found if c.startswith("W-")}
            assert main(["run", "--strict", "-q", str(path), "-o", str(tmp_path / "out")]) == (3 if late else 0)
            tree["physics"]["contact"]["accept"] = {c: "seen" for c in late | {code}}
            path.write_text(json.dumps(tree), encoding="utf-8")
            assert main(["run", "--strict", "-q", str(path), "-o", str(tmp_path / "accepted")]) == 0


# -- friction ---------------------------------------------------------------------------------------------------------

#: a thin oil under a light roller, a line contact of a tenth of a second
THIN = changed(ROLLER, {"materials.oil.data_sheet": None, "materials.oil.dynamic_viscosity": "0.005 Pa s", ENTRY + "node_count": 200, ENTRY + "force": "20 N"})


def rolling(tree, one, two, **more):
    a, b = tree["geometry"]["contact"]["bodies"]
    return changed(tree, {ENTRY + "wall_velocity": {a: f"{one!r} m/s", b: f"{two!r} m/s"}, **more})


def words(result):
    """The text of W-EHL-FRICTION, or None."""
    found = [d.message for d in result.doc.diagnostics if d.code == "W-EHL-FRICTION"]
    assert len(found) <= 1
    return found[0] if found else None


SLIDES = "the surfaces slide at {:.2g} of their mean speed. The solver leaves out that the oil heats up, thins under shear and yields. "
USUAL = "film_friction_force, {:.2g} of the load, is usually too high; under strong sliding it can be many times too large. "
INCLUDE = "Set heat to true to include the heat."                                                              # for a line contact
SHEAR = "the film would carry {:.2g} of the load as shear, more than oils are known to: the friction number is not physical."


@pytest.mark.parametrize("one, two, warns", [(2.0, 2.0, False), (4.976, 5.024, False), (4.975, 5.025, False), (4.974, 5.026, True), (3.0, -1.0, True)])
def test_n1_the_limit_of_sliding(one, two, warns):
    result = run(rolling(THIN, one, two))
    assert (words(result) is not None) == warns
    assert result.slide_to_roll_ratio == pytest.approx(abs(one - two) / abs(one + two) * 2, rel=1e-12)


def test_n1_the_words_with_and_without_a_film_thicker_than_the_roughness():
    a, b = THIN["geometry"]["contact"]["bodies"]
    bare = rolling(changed(THIN, {ENTRY + "force": "200 N"}), 1.9, 2.1, **{f"{BODIES}{n}.rms_roughness": None for n in (a, b)})
    result = run(bare)
    film, share = result.solved.smallest_gap, result.largest_friction_coefficient
    assert share < 0.1 and result.solved.central_gap > 1.05 * film
    assert words(result).endswith(SLIDES.format(0.1) + USUAL.format(share) + "Give rms_roughness to see whether the surfaces are apart. " + INCLUDE)
    for ratio, apart in ((2.999, False), (3.0, True), (3.001, True)):
        rough = film / ratio / math.sqrt(2)
        found = run(changed(bare, {f"{BODIES}{n}.rms_roughness": f"{rough!r} m" for n in (a, b)}))
        assert found.smallest_film_parameter == pytest.approx(ratio, rel=1e-9)
        assert ("W-EHL-ROUGHNESS" in {d.code for d in found.doc.diagnostics}) != apart
        assert words(found).endswith(SLIDES.format(0.1) + (
            USUAL.format(share) + "By this film, which is estimated too thick, the surfaces are apart (3 times their roughness). " if apart else
            f"film_friction_force, {share:.2g} of the load, is the oil's part only: where the surfaces touch, their friction comes on top. ") + INCLUDE)


def test_n1b_more_shear_than_oils_carry_warns_at_any_sliding(tmp_path):
    result = run(rolling(LIGHT, 4.98, 5.02))
    assert result.slide_to_roll_ratio < 0.01 and result.largest_friction_coefficient > 0.1
    assert words(result).endswith(SHEAR.format(result.largest_friction_coefficient)) and "slide at" not in words(result)
    calm = run(rolling(THIN, 1.995, 2.005))
    assert calm.largest_friction_coefficient < 0.1 and words(calm) is None
    both = words(run(rolling(LIGHT, 4.75, 5.25)))
    assert "slide at" in both and both.endswith("the friction number is not physical.")
    for accept, code in ((None, 3), ({"W-EHL-FRICTION": "seen", "W-EHL-FILM-GRID": "a coarse grid"}, 0)):
        path = tmp_path / "model.json"
        path.write_text(json.dumps(changed(rolling(LIGHT, 4.98, 5.02), {ENTRY + "accept": accept})), encoding="utf-8")
        assert main(["run", "--strict", "-q", str(path), "-o", str(tmp_path / str(code))]) == code


@pytest.mark.parametrize("tree", [THIN, LIGHT], ids=["line", "point"])
def test_n2_the_coefficients(tree):
    (a, b), load = tree["geometry"]["contact"]["bodies"], 20.0
    result = run(rolling(tree, 1.9, 2.1))
    solved = result.solved
    force = solved.film_friction_force if tree is LIGHT else {
        k: v * float(result.doc.si["geometry"]["contact"]["length"]) for k, v in solved.film_friction_force_per_depth.items()}
    assert result.film_friction_coefficient[a] * load == pytest.approx(force["lower"], rel=1e-12)
    assert result.film_friction_coefficient[b] * load == pytest.approx(force["upper"], rel=1e-12)
    assert result.film_friction_coefficient[a] > result.film_friction_coefficient[b]                  # the faster body drags the slower one along
    bodies = tree["geometry"]["contact"]["bodies"]
    swapped = run(changed(rolling(tree, 1.9, 2.1), {"geometry.contact.bodies": {b: bodies[b], a: bodies[a]}}))
    assert swapped.film_friction_coefficient == pytest.approx(result.film_friction_coefficient, rel=1e-9)
    summary = result.summary()
    assert {k: v["value"] for k, v in summary["film_friction_coefficient"].items()} == result.film_friction_coefficient
    assert summary["slide_to_roll_ratio"]["value"] == pytest.approx(0.1) and "real film thinner" in summary["heat_note"]
    assert "upper estimate" not in results_common.dumps_summary(summary) + "\n".join(result.log)


@pytest.mark.parametrize("tree", [THIN, LIGHT], ids=["line", "point"])
def test_n2b_the_pressure_pushes_on_both_walls(tree):
    """In pure rolling the two forces add up to -int h dp/dx, from the saved fields."""
    result = run(rolling(tree, 2.0, 2.0))
    fields, total = result.arrays(), sum(result.film_friction_force.values())
    if tree is LIGHT:
        x, y = fields["node_coordinates"][:, 0, 0], fields["node_coordinates"][0, :, 1]
        inner = np.trapezoid(fields["gap"] * np.gradient(fields["pressure"], x, axis=0), x, axis=0)
        push = np.trapezoid(inner, y) * (1 if y[0] < 0 else 2)
    else:
        x = fields["position"]
        push = np.trapezoid(fields["gap"] * np.gradient(fields["pressure"], x), x) * float(result.doc.si["geometry"]["contact"]["length"])
    assert total == pytest.approx(-push, rel=0.05)


#: L. D. Wedeven, NASA TM X-71584 (1974): disk (E in GPa, nu), load in N, mean speed in m/s, degC, pressure coefficient in 1/Pa, central film in um,
#: and the traction read off the "flooded" points of Figs. 9 and 10: slide-to-roll ratio, N
MEASURED = {
    "quartz": ((70.3, 0.17), 22.3, 0.1366, 23.5, 2.055e-8, 0.592, ((0.07, 0.24), (0.18, 0.40), (0.51, 0.64))),
    "sapphire": ((465, 0.47), 37.8, 0.1540, 24.0, 2.051e-8, 0.562, ((0.05, 1.35), (0.124, 1.62), (0.55, 2.01)))}


def wedeven(disk, slide, radius=10.315):
    (modulus, poisson), load, speed, temperature, alpha, *_ = MEASURED[disk]
    return changed(BALL, {
        "geometry.contact.bodies": {"ball": {"radius": [f"{radius} mm"] * 2, "material": "steel"}, "disk": {"radius": ["flat", "flat"], "material": "disk"}},
        "materials.disk": {"youngs_modulus": f"{modulus} GPa", "poisson_ratio": poisson},
        "materials.oil": {"pressure_viscosity_coefficient": f"{alpha} 1/Pa", "data_sheet": {
            "temperature": ["37.8 degC", "98.9 degC"], "kinematic_viscosity": ["447 mm^2/s", "40.4 mm^2/s"], "mass_density": "838.9 kg/m^3",
            "density_temperature": "37.8 degC", "isobaric_expansion_coefficient": "6.84e-4 1/K"}},
        ENTRY + "temperature": f"{temperature} degC", ENTRY + "force": f"{load} N",
        ENTRY + "wall_velocity": {"ball": f"{speed * (1 + slide / 2)!r} m/s", "disk": f"{speed * (1 - slide / 2)!r} m/s"}})


@pytest.mark.slow
@pytest.mark.parametrize("disk", MEASURED)
def test_n3_the_friction_is_not_below_a_measured_one(disk):
    """The least ratio is 1.19, at the lower pressure and 7 % sliding; the largest 261."""
    _, load, _, _, _, _, points = MEASURED[disk]
    shares = {slide: run(wedeven(disk, slide)).largest_friction_coefficient / (force / load) for slide, force in points}
    print({k: round(v, 2) for k, v in shares.items()})
    assert all(v >= 1 for v in shares.values()), shares


@pytest.mark.slow
@pytest.mark.parametrize("disk", MEASURED)
def test_n6_the_film_against_a_measured_one(disk):
    result = run(wedeven(disk, 0.0))
    assert result.solved.central_gap * 1e6 == pytest.approx(MEASURED[disk][5], rel=0.2)
    assert "W-OIL-EXTRAPOLATED" in {d.code for d in result.doc.diagnostics}


def test_k8_a_grid_that_ends_inside_the_contact(monkeypatch):
    """No document makes the solver cut its grid; the engine is made to."""
    init = ehl._Point.__init__
    monkeypatch.setattr(ehl._Point, "__init__", lambda self, x, y, *a: init(self, np.linspace(x[0], 0.7, len(x)) if len(x) == 33 else x, y, *a))
    assert "W-EHL-GRID-EDGE" in {d.code for d in run(LIGHT).doc.diagnostics}


@pytest.mark.parametrize("changes, code, path", [
    ({"materials.oil.pressure_viscosity_coefficient": None}, "E-KEY-MISSING", "materials.oil.pressure_viscosity_coefficient"),
    ({"materials.oil.dynamic_viscosity": "0.02 Pa s"}, "E-CONTRACT", "materials.oil.dynamic_viscosity"),
    ({"materials.oil.data_sheet": None}, "E-KEY-MISSING", "materials.oil.data_sheet"),
    ({"mesh": {"element_size": "1 mm"}}, "E-CONTRACT", "mesh"),
    ({BODIES + "race.radius": ["19.65 mm", "-6 mm"]}, "E-DOMAIN", BODIES + "race.radius[1]"),
    ({BODIES + "race.radius": ["flat", "flat"], BODIES + "ball.radius": ["6 mm", "flat"]}, "E-DOMAIN", BODIES + "ball.radius[1]"),
    ({BODIES + "race.radius": ["19.65 mm"]}, "E-VALUE-FORM", BODIES + "race.radius"),
    ({BODIES + "race.material": "oil"}, "E-PROPERTY-MISSING", BODIES + "race.material"),
    ({ENTRY + "wall_velocity": {"ball": "5 m/s", "race": "-5 m/s"}}, "E-DOMAIN", ENTRY + "wall_velocity"),
    ({ENTRY + "wall_velocity": {"ball": "5 m/s"}}, "E-KEY-MISSING", ENTRY + "wall_velocity.race"),
    ({ENTRY + "wall_velocity": {"ball": "5 m/s", "ring": "5 m/s"}}, "E-SELECTION-UNKNOWN", ENTRY + "wall_velocity.ring"),
    ({SHEET + "temperature": ["40 degC", "40 degC"]}, "E-DOMAIN", SHEET + "temperature"),
    ({SHEET + "kinematic_viscosity": ["6.8 mm^2/s", "46 mm^2/s"]}, "E-DOMAIN", SHEET + "kinematic_viscosity"),
    ({SHEET + "kinematic_viscosity": ["46 mm^2/s", "1.9 mm^2/s"]}, "E-DOMAIN", SHEET + "kinematic_viscosity"),
    ({ENTRY + "temperature": "200 degC"}, "E-DOMAIN", ENTRY + "temperature"),
    ({"geometry.contact.length": "1 mm"}, "E-CONTRACT", "geometry.contact.length"),
    ({ENTRY + "node_count": 64}, "E-DOMAIN", ENTRY + "node_count"), ({ENTRY + "force": "0 N"}, "E-DOMAIN", ENTRY + "force"),
    ({"materials.steel.youngs_modulus": "207 Pa"}, "E-DOMAIN", "materials.steel.youngs_modulus"),
    ({"study": {"type": "transient"}}, "E-CONTRACT", "study.type")])
def test_k9_refusals(changes, code, path):
    assert refusal(changed(BALL, changes)) == (code, path)


def test_k9_refusals_of_a_line_contact_and_of_a_wrong_unit():
    assert refusal(changed(ROLLER, {"geometry.contact.length": None})) == ("E-KEY-MISSING", "geometry.contact.length")
    with pytest.raises(DocumentError, match="1/GPa is 2.2e-8 1/Pa"):
        run(changed(BALL, {"materials.oil.pressure_viscosity_coefficient": "22 1/Pa"}))


def test_a_contact_block_belongs_to_this_type_only():
    tree = changed(BALL, {})
    tree["physics"] = {"f": {"type": "flow.thin_film2d"}}
    assert refusal(tree) == ("E-CONTRACT", "geometry.contact")


def test_k10_saved_and_read_again(tmp_path):
    result = run(ROLLER)
    result.save(tmp_path / "out")
    summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == kind.RESULT_FORMAT and summary["smallest_gap"]["value"] == pytest.approx(result.solved.smallest_gap)
    with np.load(tmp_path / "out" / "fields.npz") as saved:
        for key, value in result.arrays().items():
            assert saved[key].tobytes() == np.asarray(value).tobytes(), key
    again = run(json.loads((tmp_path / "out" / "model.json").read_text(encoding="utf-8")))
    assert again.solved.smallest_gap == result.solved.smallest_gap
    with pytest.raises(FileExistsError):
        result.save(tmp_path / "out")


def test_k10_the_film_falls_as_the_oil_warms():
    films = [run(changed(ROLLER, {ENTRY + "node_count": 200, ENTRY + "temperature": f"{t} degC"})).solved.smallest_gap for t in (40, 55, 70, 85, 100)]
    assert all(a > b for a, b in zip(films, films[1:])), films


def test_shipped_files_are_the_examples():
    root = Path(__file__).resolve().parents[2] / "examples" / "simcase"
    for name, tree in (("ehl_ball_on_race", BALL), ("ehl_roller_on_flat", ROLLER),
                       ("ehl_sliding_rollers", examples.EXAMPLES["ehl_sliding_rollers"])):
        assert json.loads((root / f"{name}.json").read_text(encoding="utf-8")) == tree


@pytest.mark.slow
def test_the_shipped_examples_raise_no_warning():
    for name, tree in (("ehl_ball_on_race", BALL), ("ehl_roller_on_flat", ROLLER)):
        assert not [d for d in run(tree).doc.diagnostics if d.severity == "warning"], name
