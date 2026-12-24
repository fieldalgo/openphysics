# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.elastohydrodynamic_contact`` documents with ``heat``: the checks H1 to H8 registered before they were run
(docs/packages/simcase/elastohydrodynamic_contact.md, "Validation"). The comparison with measured disks, M1 to M3, takes minutes and is told there."""
import functools
import json
import math

import numpy as np
import pytest

from galerkin import elastohydrodynamic as ehl
from simcase import Document, DocumentError, examples
from simcase import elastohydrodynamic_contact as kind
from simcase.cli import main
from test_elastohydrodynamic_contact import BODIES, ENTRY, KELVIN, ROLLER, SHEET, TABLE, changed, refusal, run, walther

SHIPPED = examples.EXAMPLES["ehl_sliding_rollers"]
#: two unlike bodies on 120 nodes, a second; the oil by its data sheet and by its values at the contact's temperature
WARM = changed(SHIPPED, {
    ENTRY + "node_count": 120, ENTRY + "force": "300 N", ENTRY + "accept": None, BODIES + "follower.material": "ceramic", "materials.ceramic": {
        "youngs_modulus": "310 GPa", "poisson_ratio": 0.26, "thermal_conductivity": "15 W/(m K)", "mass_density": "3200 kg/m^3",
        "specific_heat_capacity": "700 J/(kg K)"}})
DIRECT = {"dynamic_viscosity": "0.02 Pa s", "mass_density": "840 kg/m^3", "temperature_viscosity_coefficient": "0.035 1/K",
          "isobaric_expansion_coefficient": "7e-4 1/K", "pressure_viscosity_coefficient": "2e-8 1/Pa", "thermal_conductivity": "0.14 W/(m K)",
          "specific_heat_capacity": "2000 J/(kg K)"}
OIL, STEEL, CERAMIC = "materials.oil.", "materials.steel.", "materials.ceramic."


@functools.lru_cache(maxsize=None)
def solved(form="sheet"):
    return run(WARM if form == "sheet" else changed(WARM, {"materials.oil": DIRECT}))


def codes(result):
    return {d.code for d in result.doc.diagnostics}


# -- the engine ---------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("form", ["sheet", "direct"])
def test_h1_the_document_is_the_engine_call(form):
    if form == "sheet":
        t, beta = 333.15, 7e-4 / (1 + 7e-4 * 45)
        nu = lambda k: walther(k, (313.15, 373.15), (46, 6.8)) * 1e-6
        rho, mu = 870 / (1 + 7e-4 * 45), 870 / (1 + 7e-4 * 45) * nu(t)
        # -d ln(v)/dT by hand: (v + 0.7) ln(v + 0.7)/v times the fall of ln ln(v + 0.7) with ln T, over T
        v, fall = 1e6 * nu(t), (math.log(math.log(46.7)) - math.log(math.log(7.5))) / math.log(373.15 / 313.15)
        slope = (v + 0.7) * math.log(v + 0.7) / v * fall / t + beta
    else:
        t, beta, rho, mu, slope = 333.15, 7e-4, 840.0, 0.02, 0.035
    r = ehl.solve_thermal_line_contact(
        reduced_radius=0.01, force_per_depth=3e4, wall_velocity=(3.0, 2.0), youngs_modulus=(207e9, 310e9), poisson_ratio=(0.3, 0.26), node_count=120,
        dynamic_viscosity=ehl.RoelandsViscosity(dynamic_viscosity=mu, pressure_viscosity_coefficient=2e-8),
        oil_heat=ehl.OilHeat(temperature=t, temperature_viscosity_coefficient=slope, mass_density=rho, thermal_conductivity=0.14,
                             specific_heat_capacity=2000.0, isobaric_expansion_coefficient=beta),
        body_heat=(ehl.BodyHeat(thermal_conductivity=47.0, mass_density=7850.0, specific_heat_capacity=460.0),
                   ehl.BodyHeat(thermal_conductivity=15.0, mass_density=3200.0, specific_heat_capacity=700.0)))
    found = solved(form)
    for key in ("position", "temperature_rise", "wall_temperature_rise", "velocity", "dynamic_viscosity"):
        a, b = getattr(found.warm, key), getattr(r, key)
        assert np.max(np.abs(a - b)) <= 1e-12 * np.max(np.abs(b)), key
    assert found.solved.smallest_gap == pytest.approx(r.contact.smallest_gap, rel=1e-12)
    assert found.hottest[0] == pytest.approx(r.maximum_temperature_rise, rel=1e-12)
    assert found.film_friction_force == pytest.approx({"driver": 0.01 * r.contact.film_friction_force_per_depth["lower"],
                                                       "follower": 0.01 * r.contact.film_friction_force_per_depth["upper"]}, rel=1e-12)
    rate = r.heat_rate_per_depth
    assert found.heat_rate["bodies"] == pytest.approx({"driver": 0.01 * rate["lower"], "follower": 0.01 * rate["upper"]}, rel=1e-12)


def oil_document(name, temperature):
    v = TABLE[name]
    beta = (v[1] / v[3] - 1) / (KELVIN[1] - KELVIN[0])
    return Document.from_dict(changed(SHIPPED, {
        SHEET + "temperature": [f"{t!r} K" for t in KELVIN[:2]], SHEET + "kinematic_viscosity": [f"{v[0]} mm^2/s", f"{v[2]} mm^2/s"],
        SHEET + "mass_density": f"{v[1]} g/cm^3", SHEET + "density_temperature": f"{KELVIN[0]!r} K",
        SHEET + "isobaric_expansion_coefficient": f"{beta!r} 1/K", ENTRY + "temperature": f"{temperature!r} K"}))


@pytest.mark.parametrize("name", TABLE)
def test_h2_the_slope_of_the_viscosity(name):
    for t in (KELVIN[0], 343.15, KELVIN[1]):
        low, high = (math.log(kind.oil_at_temperature(oil_document(name, t + d)).dynamic_viscosity) for d in (-0.05, 0.05))
        found = kind.heat_of_oil(oil_document(name, t))["temperature_viscosity_coefficient"]
        assert found == pytest.approx((low - high) / 0.1, rel=1e-6)


def fifty_kelvin_on():
    """Share by which Roelands' law with the slope at 99 degC misses the measured viscosity of each oil at 149 degC."""
    out = {}
    for name, v in TABLE.items():
        doc = oil_document(name, KELVIN[1])
        heat = kind.heat_of_oil(doc)
        mu, above = kind.oil_at_temperature(doc).dynamic_viscosity, heat["temperature"] - 138
        lift = math.log(mu) + 9.67
        power = heat["temperature_viscosity_coefficient"] * above / lift
        out[name] = math.exp(lift * ((KELVIN[2] - 138) / above) ** -power - 9.67) / (1e-3 * v[4] * v[5]) - 1
    return out


def test_h4_without_a_slope_and_an_expansion_it_is_the_contact_without_heat():
    tree = changed(WARM, {"materials.oil": {**DIRECT, "temperature_viscosity_coefficient": "0 1/K", "isobaric_expansion_coefficient": "0 1/K"},
                          ENTRY + "node_count": None})                                              # on few nodes they move once more: 3e-6
    a, b = run(tree), run(changed(tree, {ENTRY + "heat": False}))
    for key in ("smallest_gap", "central_gap"):
        assert getattr(a.solved, key) == pytest.approx(getattr(b.solved, key), rel=1e-6)
    assert a.solved.pressure.max() == pytest.approx(b.solved.pressure.max(), rel=1e-6)


def test_h5_units_order_and_direction():
    base = solved()
    other = run(changed(WARM, {
        OIL + "thermal_conductivity": "1.4e-3 W/(cm K)", OIL + "specific_heat_capacity": "2 kJ/(kg K)", STEEL + "mass_density": "7.85 g/cm^3",
        STEEL + "specific_heat_capacity": "0.46 J/(g K)", ENTRY + "temperature": "333.15 K", ENTRY + "force": "0.3 kN"}))
    bodies = WARM["geometry"]["contact"]["bodies"]
    swapped = run(changed(WARM, {"geometry.contact.bodies": {k: bodies[k] for k in reversed(bodies)}}))
    back = run(changed(WARM, {ENTRY + "wall_velocity": {"driver": "-3 m/s", "follower": "-2 m/s"}}))
    for found, sign, rel in ((other, 1, 1e-12), (swapped, 1, 1e-9), (back, -1, 1e-9)):
        assert found.solved.smallest_gap == pytest.approx(base.solved.smallest_gap, rel=rel)
        assert found.hottest == pytest.approx((base.hottest[0], sign * base.hottest[1]), rel=rel)
        assert found.surface_rise == pytest.approx(base.surface_rise, rel=rel)
        assert found.heat_rate["bodies"] == pytest.approx(base.heat_rate["bodies"], rel=rel)
        assert found.film_friction_force == pytest.approx({k: sign * v for k, v in base.film_friction_force.items()}, rel=rel)
    assert base.surface_rise["driver"] != pytest.approx(base.surface_rise["follower"], rel=0.05)


def test_h6_the_heat_made_is_the_heat_taken(tmp_path):
    result = solved()
    result.save(tmp_path / "out")
    rate = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))["heat_rate"]
    made = rate["shear"]["value"] + rate["compression"]["value"]
    assert sum(v["value"] for v in rate["bodies"].values()) + rate["oil"]["value"] == pytest.approx(made, rel=1e-6)
    with np.load(tmp_path / "out" / "fields.npz") as f:
        x, s = f["column_position"], np.concatenate([[0], f["layer_position"], [1]])
        speeds = np.ones((len(x), 1))
        u = np.concatenate([3.0 * speeds, f["velocity"], 2.0 * speeds], axis=1)
        h = np.interp(x, f["position"], f["gap"])
        mu = f["dynamic_viscosity"]
        assert f["temperature_rise"].max() == pytest.approx(result.hottest[0]) and f["surface_temperature_rise"].shape == (2, len(x))
    # du/dz between the middles of the layers and to the walls; the viscosity there by its neighbours' mean
    rate_of_shear = np.diff(u, axis=1) / (np.diff(s) * h[:, None])
    between = np.concatenate([mu[:, :1], 2 / (1 / mu[:, 1:] + 1 / mu[:, :-1]), mu[:, -1:]], axis=1)
    shear = np.trapezoid(np.sum(between * rate_of_shear**2 * np.diff(s), axis=1) * h, x) * 0.01
    assert shear == pytest.approx(rate["shear"]["value"], rel=0.03)


# -- diagnostics, refusals ----------------------------------------------------------------------------------------------

def test_h8_w_ehl_heat_and_the_oil_beyond_its_data_sheet(tmp_path):
    base = solved()
    assert not codes(base) & {"W-EHL-HEAT", "W-OIL-EXTRAPOLATED"} and "W-EHL-FRICTION" in codes(base)
    number = base.warm.validity["smallest_peclet_number"]
    for share, warns in ((9.9, True), (10.1, False)):
        poor = run(changed(WARM, {STEEL + "thermal_conductivity": f"{47 * number / share!r} W/(m K)"}))
        assert ("W-EHL-HEAT" in codes(poor)) == warns and poor.warm.validity["smallest_peclet_number"] == pytest.approx(share, rel=1e-6)
    rise = base.hottest[0]
    for above, warns in ((0.8, True), (1.2, False)):
        top = 60 + above * rise                                                                 # the same oil, its second point nearer
        near = run(changed(WARM, {SHEET + "temperature": ["40 degC", f"{top!r} degC"], SHEET + "kinematic_viscosity": [
            "46 mm^2/s", f"{walther(top + 273.15, (313.15, 373.15), (46, 6.8))!r} mm^2/s"]}))
        assert ("W-OIL-EXTRAPOLATED" in codes(near)) == warns
    path = tmp_path / "model.json"
    for accept, code in ((None, 3), ({"W-EHL-FRICTION": "seen", "W-EHL-HEAT": "seen"}, 0)):
        path.write_text(json.dumps(changed(WARM, {CERAMIC + "thermal_conductivity": "300 W/(m K)", ENTRY + "accept": accept})), encoding="utf-8")
        assert main(["run", "--strict", "-q", str(path), "-o", str(tmp_path / str(code))]) == code


def test_h8_more_than_100_kelvin():
    cool, hot = (run(changed(WARM, {"materials.oil": {**DIRECT, "temperature_viscosity_coefficient": "0.015 1/K"},
                                    ENTRY + "wall_velocity": {"driver": f"{v} m/s", "follower": "2 m/s"}})) for v in (10, 30))
    assert cool.hottest[0] < 100 < hot.hottest[0]
    assert any("warms by" in d.message for d in hot.doc.diagnostics if d.code == "W-EHL-HEAT") and "W-EHL-HEAT" not in codes(cool)


def test_a_step_that_the_solver_takes_again_leaves_no_numerical_warning():
    """A thick oil at 1.4 GPa: the first shares of the heat overflow and are halved. On the way there were numpy's warnings, here as W-ENGINE."""
    result = run(changed(SHIPPED, {
        SHEET + "temperature": ["310.95 K", "372.05 K"], SHEET + "kinematic_viscosity": ["447 mm^2/s", "40.4 mm^2/s"],
        SHEET + "mass_density": "838.9 kg/m^3", SHEET + "density_temperature": "310.95 K", SHEET + "isobaric_expansion_coefficient": "6.84e-4 1/K",
        OIL + "pressure_viscosity_coefficient": "1.79e-8 1/Pa", ENTRY + "temperature": "65 degC", ENTRY + "force": "5400 N",
        ENTRY + "wall_velocity": {"driver": "9.425 m/s", "follower": "8.3 m/s"}, ENTRY + "node_count": 110}))
    assert "W-ENGINE" not in codes(result) and result.hottest[0] == pytest.approx(104.9, rel=2e-3)


def test_h8_the_words():
    warm, cold = solved(), run(changed(WARM, {ENTRY + "heat": False}))
    text = [next(d.message for d in r.doc.diagnostics if d.code == "W-EHL-FRICTION") for r in (warm, cold)]
    assert "leaves out that the oil thins under shear and yields." in text[0] and "Set heat" not in text[0]
    assert "0.8 to 2 times the measured one" in text[0] and "too high;" not in text[0] and "is usually too high;" in text[1]
    assert "leaves out that the oil heats up, thins under shear and yields." in text[1] and text[1].endswith("Set heat to true to include the heat.")
    assert warm.summary()["heat_note"] == "The oil heats up here, but does not thin or yield under shear."
    assert warm.solved.smallest_gap < cold.solved.smallest_gap and warm.largest_friction_coefficient < cold.largest_friction_coefficient
    unset = Document.from_dict(changed(WARM, {ENTRY + "heat": None}))
    unset.validate()
    assert "I-EHL-HEAT-UNUSED" in {d.code for d in unset.diagnostics} and "I-EHL-HEAT-UNUSED" not in codes(cold) | codes(warm)
    part = Document.from_dict(changed(WARM, {ENTRY + "heat": None, STEEL + "thermal_conductivity": None}))
    part.validate()
    assert "I-EHL-HEAT-UNUSED" not in {d.code for d in part.diagnostics}


@pytest.mark.parametrize("changes, code, path", [
    ({OIL + "thermal_conductivity": None}, "E-KEY-MISSING", OIL + "thermal_conductivity"),
    ({OIL + "specific_heat_capacity": None}, "E-KEY-MISSING", OIL + "specific_heat_capacity"),
    ({STEEL + "mass_density": None}, "E-KEY-MISSING", STEEL + "mass_density"),
    ({CERAMIC + "specific_heat_capacity": None}, "E-KEY-MISSING", CERAMIC + "specific_heat_capacity"),
    *(({"materials.oil": {k: v for k, v in DIRECT.items() if k != key}}, "E-KEY-MISSING", OIL + key) for key in kind.SLOPE_KEYS),
    ({OIL + "temperature_viscosity_coefficient": "0.04 1/K"}, "E-CONTRACT", OIL + "temperature_viscosity_coefficient"),
    ({OIL + "isobaric_expansion_coefficient": "7e-4 1/K"}, "E-CONTRACT", OIL + "isobaric_expansion_coefficient"),
    ({ENTRY + "wall_velocity": {"driver": "3 m/s", "follower": "0 m/s"}}, "E-DOMAIN", ENTRY + "wall_velocity.follower")])
def test_h8_refusals(changes, code, path):
    assert refusal(changed(WARM, changes)) == (code, path)


def test_h8_a_point_contact_has_no_heat():
    assert refusal(changed(examples.EXAMPLES["ehl_ball_on_race"], {ENTRY + "heat": True})) == ("E-CONTRACT", ENTRY + "heat")


@pytest.mark.parametrize("changes, path", [
    ({OIL + "thermal_conductivity": "140 W/(m K)"}, OIL + "thermal_conductivity"), ({CERAMIC + "mass_density": "3.2 kg/m^3"}, CERAMIC + "mass_density"),
    ({"materials.oil": {**DIRECT, "temperature_viscosity_coefficient": "3.5 1/K"}}, OIL + "temperature_viscosity_coefficient")])
def test_h8_a_value_the_engine_does_not_take_is_refused_at_its_place(changes, path):
    with pytest.raises(DocumentError) as error:
        run(changed(WARM, changes))
    assert (error.value.code, error.value.path) == ("E-DOMAIN", path)


def test_h8_saved_and_read_again(tmp_path):
    result = solved()
    result.save(tmp_path / "out")
    again = run(json.loads((tmp_path / "out" / "model.json").read_text(encoding="utf-8")))
    assert again.hottest == result.hottest and again.solved.smallest_gap == result.solved.smallest_gap


def test_a_document_without_heat_data_says_nothing_of_heat():
    doc = Document.from_dict(ROLLER)
    doc.validate()
    assert not {d.code for d in doc.diagnostics if "HEAT" in d.code}
