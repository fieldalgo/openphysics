# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.elastohydrodynamic.solve_thermal_line_contact against the criteria registered before it existed (T1 to T11; docs/packages/galerkin/thermal_elastohydrodynamic.md).
The criteria it does not meet are listed there; their numbers are held here by test_the_registered_criteria_not_met. The published cases on the default
grid are slow; the quick tests take 400 nodes and 16 layers, whose films differ from those by 0.3 % at most."""
import functools
import math
import subprocess
import sys
import textwrap
import warnings
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import solve_bvp

from galerkin import elastohydrodynamic as cold
from galerkin import _thermal_film as film
from galerkin.elastohydrodynamic import BodyHeat, OilHeat, solve_thermal_line_contact
from thermal_ehl_checks import Fields, barus, roelands

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.elastohydrodynamic.ElastohydrodynamicWarning")

# Ajeeb, Polajnar and Kalin, Lubricants 14 (2026) 417, Table 1
OIL = dict(temperature=353.0, temperature_viscosity_coefficient=0.0476, mass_density=850.0, thermal_conductivity=0.15, specific_heat_capacity=2300.0,
           isobaric_expansion_coefficient=4.5e-4)
STEEL = BodyHeat(thermal_conductivity=47.0, mass_density=7850.0, specific_heat_capacity=450.0)
THIN = cold.RoelandsViscosity(dynamic_viscosity=0.01, pressure_viscosity_coefficient=17.34e-9)


def rollers(speed, slide, **changes):
    """Arguments of the contact of that paper: mean speed in m/s, slide-to-roll ratio."""
    data = dict(reduced_radius=0.01, force_per_depth=1e5, wall_velocity=(speed * (1 + slide / 2), speed * (1 - slide / 2)), dynamic_viscosity=THIN,
                youngs_modulus=(2.1e11,) * 2, poisson_ratio=(0.3, 0.3), oil_heat=OilHeat(**OIL, density_follows_temperature=False), body_heat=(STEEL, STEEL))
    return {**data, **changes}


@functools.lru_cache(maxsize=None)
def rolled(speed, slide, nodes=800, layers=32):
    return solve_thermal_line_contact(**rollers(speed, slide), node_count=nodes, layer_count=layers)


def ghosh(speed, slide=0.0):
    """Arguments of Ghosh and Hamrock, NASA TM 83424, Table II, at the dimensionless speed ``speed`` times 1e-11."""
    radius, modulus, mu = 0.0111125, 2e11 / 0.91, 0.0411
    u = speed * 1e-11 * modulus * radius / mu
    steel = BodyHeat(thermal_conductivity=52.0, mass_density=7850.0, specific_heat_capacity=460.0)
    return dict(reduced_radius=radius, force_per_depth=2.0478e-5 * modulus * radius, wall_velocity=(u * (1 + slide / 2), u * (1 - slide / 2)),
                dynamic_viscosity=cold.BarusViscosity(dynamic_viscosity=mu, pressure_viscosity_coefficient=5000 / modulus), youngs_modulus=(2e11,) * 2,
                poisson_ratio=(0.3, 0.3), body_heat=(steel, steel),
                oil_heat=OilHeat(temperature=313.0, temperature_viscosity_coefficient=0.04666, mass_density=866.0, thermal_conductivity=0.12,
                                 specific_heat_capacity=2000.0, isobaric_expansion_coefficient=6.5e-4))


@functools.lru_cache(maxsize=None)
def warm_and_cold(speed, nodes=400):
    """(thermal result, its smallest film over the isothermal one)."""
    data = ghosh(speed)
    r = solve_thermal_line_contact(**data, node_count=nodes)
    del data["oil_heat"], data["body_heat"]
    return r, r.contact.smallest_gap / cold.solve_line_contact(**data, node_count=nodes).smallest_gap


def fields(result, data):
    law, oil = data["dynamic_viscosity"], data["oil_heat"]
    return Fields(result, oil, barus if isinstance(law, cold.BarusViscosity) else roelands, law.dynamic_viscosity, law.pressure_viscosity_coefficient,
                  data["wall_velocity"])


def across(result):
    """Kelvin on the lower wall, at the hottest layer and on the upper wall, where the pressure is largest."""
    contact, start = result.contact, OIL["temperature"]
    k = np.argmax(np.interp(result.position, contact.position, contact.pressure))
    return [start + v for v in (result.wall_temperature_rise[0, k], result.temperature_rise[k].max(), result.wall_temperature_rise[1, k])]


# -- the parts --------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("law, m, l, nodes", [
    (cold.BarusViscosity, 5, 6, 400), (cold.RoelandsViscosity, 20, 5, 400),
    *(pytest.param(law, m, l, 800, marks=pytest.mark.slow) for law in (cold.BarusViscosity, cold.RoelandsViscosity) for m, l in ((5, 6), (20, 5), (100, 4)))])
def test_t1_without_heat_it_is_the_isothermal_contact(law, m, l, nodes):
    modulus, radius, mu, alpha = 2.2e11, 0.01, 0.04, 2.2e-8
    twice = (l / (alpha * modulus)) ** 4
    u = 0.5 * twice * modulus * radius / mu
    data = dict(reduced_radius=radius, force_per_depth=m * modulus * radius * math.sqrt(twice), wall_velocity=(0.9 * u, 1.1 * u),
                dynamic_viscosity=law(dynamic_viscosity=mu, pressure_viscosity_coefficient=alpha), youngs_modulus=(0.91 * modulus,) * 2,
                poisson_ratio=(0.3, 0.3), node_count=nodes)
    still = OilHeat(**{**OIL, "temperature_viscosity_coefficient": 0.0, "isobaric_expansion_coefficient": 0.0})
    a, b = cold.solve_line_contact(**data), solve_thermal_line_contact(**data, oil_heat=still, body_heat=(STEEL, STEEL)).contact
    for name in ("smallest_gap", "central_gap"):
        assert getattr(b, name) == pytest.approx(getattr(a, name), rel=1e-6)
    assert b.pressure.max() == pytest.approx(a.pressure.max(), rel=1e-6)
    assert b.film_friction_force_per_depth["lower"] == pytest.approx(a.film_friction_force_per_depth["lower"], rel=0.01)


@pytest.mark.parametrize("number", [0.1, 1.0, 10.0, 100.0])
def test_t2_couette_flow_with_exponential_viscosity(number):
    gamma, k, u, h = 0.05, 0.13, 2.0, 1e-6
    mu, q = number * k / (gamma * u**2), math.sqrt(number / 8)
    rise, stress = math.log(1 + number / 8) / gamma, math.asinh(q) / (q * math.sqrt(1 + q * q)) * mu * u / h
    # the exact answer, by another solver: gamma T'' = -(tau h)^2 gamma/(k mu) exp(gamma T)
    s = np.linspace(0, 1, 101)
    ode = solve_bvp(lambda x, y: [y[1], -((stress * h) ** 2) * gamma / (k * mu) * np.exp(y[0])], lambda a, b: [a[0], b[0]], s,
                    [gamma * rise * 4 * s * (1 - s), gamma * rise * 4 * (1 - 2 * s)], tol=1e-8, max_nodes=10**5)
    assert ode.success and ode.y[0].max() == pytest.approx(gamma * rise, rel=1e-3)
    oil = film.WarmOil(cold._Oil(cold.BarusViscosity(dynamic_viscosity=mu, pressure_viscosity_coefficient=0.0), "none", 1.0), OilHeat(
        temperature=313.0, temperature_viscosity_coefficient=gamma, mass_density=870.0, thermal_conductivity=k, specific_heat_capacity=2000.0,
        isobaric_expansion_coefficient=0.0))
    held = SimpleNamespace(thermal_conductivity=1e80, mass_density=1e4, specific_heat_capacity=1e3)              # stays at its temperature
    x, pressure, gap = np.linspace(0, 1e-3, 40), np.zeros(40), np.full(40, h)
    heat = film.Heat(x, 39, oil, (held, held), (1e-30, u), film.layers(32))
    t, wall = np.zeros((40, 32)), np.zeros(80)
    for _ in range(400):
        new, wall, *_ = heat.turn(pressure, gap, t, wall, 870 * u * h / 2)
        if np.abs(new - t).max() < 1e-9:
            break
        t = 0.5 * (t + new)
    assert t[-1].max() == pytest.approx(rise, rel=5e-3)
    assert heat.fields(pressure, gap, t)[3][-1] == pytest.approx(stress, rel=5e-3)


@pytest.mark.parametrize("speed", [2.0, -2.0])
def test_t3_a_uniform_band_on_a_moving_half_space(speed):
    a, x = 1e-4, np.linspace(-3e-4, 3e-4, 601)
    edges = np.concatenate([[x[0]], 0.5 * (x[1:] + x[:-1]), [x[-1]]])
    rise = film.wall_matrix(x, edges, STEEL, speed) @ np.where(np.abs(x) <= a + 1e-12, 1.0, 0.0)
    rise = rise if speed > 0 else rise[::-1]
    behind = lambda s: 2 * math.sqrt(s / (math.pi * 47.0 * 7850.0 * 450.0 * abs(speed)))
    assert rise[300] == pytest.approx(behind(a), rel=5e-3) and rise[400] == pytest.approx(behind(2 * a), rel=5e-3)


# -- published contacts -----------------------------------------------------------------------------------------------

RATIOS = {1: 1.0, 2: 0.9773, 3: 0.9756, 7.575: 0.9452, 10: 0.9259}                                # T4, the rows it meets
FILMS = [(2.5, 0.0, 207, 175), (2.5, 1.5, 170, 146), (0.5, 1.5, 63, 52)]                          # T5a to c, nm


@pytest.mark.parametrize("speed", [3, *(pytest.param(u, marks=pytest.mark.slow) for u in (1, 2, 7.575, 10))])
def test_t4_the_film_lost_to_heat_in_pure_rolling(speed):
    """On 400 nodes; on the default 800 the ratios differ by 7e-4 at most."""
    assert warm_and_cold(speed)[1] == pytest.approx(RATIOS[speed], abs=0.02)


@pytest.mark.parametrize("speed, slide, central, smallest, nodes, layers", [
    *(pytest.param(*c, 800, 32, marks=pytest.mark.slow) for c in FILMS), (*FILMS[0], 400, 16), (*FILMS[1], 400, 16)])
def test_t5_the_films_of_ajeeb_polajnar_and_kalin(speed, slide, central, smallest, nodes, layers):
    contact = rolled(speed, slide, nodes, layers).contact
    assert contact.central_gap * 1e9 == pytest.approx(central, rel=0.05) and contact.smallest_gap * 1e9 == pytest.approx(smallest, rel=0.05)


@pytest.mark.slow
def test_t5_their_friction_and_temperatures_that_are_met():
    assert list(rolled(0.5, 1.5).friction_coefficient.values()) == pytest.approx([0.050] * 2, rel=0.1)
    mild = rolled(2.5, 0.25)
    assert list(mild.friction_coefficient.values()) == pytest.approx([0.036] * 2, rel=0.1)
    lower, _, upper = across(mild)
    assert lower == pytest.approx(357, abs=1) and upper == pytest.approx(357, abs=1)


# -- the equations, by separate code ----------------------------------------------------------------------------------

SLOW = pytest.mark.slow
CASES = [(2.5, 0.0), (2.5, 0.25), (2.5, 1.5), (0.5, 1.5)]


@pytest.mark.parametrize("speed, slide, nodes, layers", [(2.5, 1.5, 400, 16), *(pytest.param(*c, 800, 32, marks=SLOW) for c in CASES)])
def test_t6_the_heat_made_is_the_heat_lost(speed, slide, nodes, layers):
    data, r = rollers(speed, slide), rolled(speed, slide, nodes, layers)
    rate = r.heat_rate_per_depth
    assert rate["lower"] + rate["upper"] + rate["carried"] == pytest.approx(rate["shear"] + rate["compression"], rel=1e-6)
    made, lost = fields(r, data).balance(data["body_heat"])
    assert lost == pytest.approx(made, rel=0.01)


@pytest.mark.parametrize("speed, slide, nodes, layers", [
    (2.5, 0.0, 400, 16), (2.5, 1.5, 400, 16), *(pytest.param(*c, 800, 32, marks=SLOW) for c in CASES)])
def test_t7_momentum_and_energy_from_the_returned_fields(speed, slide, nodes, layers):
    data, r = rollers(speed, slide), rolled(speed, slide, nodes, layers)
    seen = fields(r, data)
    # inside the contact, without the two outermost layers at each wall, whose bend needs values outside them
    inside = np.abs(seen.x) < r.contact.hertz_half_width
    carried, *others = (q[inside][:, 2:-2] for q in seen.heat_terms())
    assert np.abs(carried - sum(others)).max() <= 0.02 * max(np.abs(q).max() for q in (carried, *others))
    assert np.abs(seen.u[:, 1:-1] - r.velocity)[inside].max() <= 0.02 * max(data["wall_velocity"])
    # the friction: the shear stress of these fields on both walls, over the load
    wall = [abs(np.trapezoid((seen.eta * seen.rate)[:, j], seen.x)) / data["force_per_depth"] for j in (0, -1)]
    assert wall == pytest.approx(list(r.friction_coefficient.values()), rel=0.02 if slide else 0.05)


def test_the_same_mass_flows_through_every_column_of_the_contact():
    """Not registered: added because neither T7 nor T9 saw a density that grows with the temperature."""
    data = rollers(2.5, 1.5, oil_heat=OilHeat(**OIL))
    r = solve_thermal_line_contact(**data, node_count=400, layer_count=16)
    seen = fields(r, data)
    flow = seen.stream[np.abs(seen.x) < r.contact.hertz_half_width, -1]
    assert np.ptp(flow) <= 0.01 * flow.mean()
    assert flow.mean() == pytest.approx(OIL["mass_density"] * r.contact.volumetric_flow_rate_per_depth, rel=0.01)


@pytest.mark.slow
def test_t8_order_and_error_over_the_grids():
    """Judged with 1600 nodes too: order 2.0 to 2.1, the default 0.04 % from the limit. Three grids each way here."""
    look = lambda n, m: np.array([rolled(2.5, 1.5, n, m).contact.smallest_gap, rolled(2.5, 1.5, n, m).maximum_temperature_rise,
                                  rolled(2.5, 1.5, n, m).friction_coefficient["lower"]])
    for wanted, runs in ((0.8, ((200, 32), (400, 32), (800, 32))), (1.5, ((800, 16), (800, 32), (800, 64)))):
        a, b, c = (look(*g) for g in runs)
        order = np.log2(np.abs((a - b) / (b - c)))
        assert np.all(order >= wanted)
        limit = c + (c - b) / (2 ** np.minimum(order, 2) - 1)
        assert np.all(np.abs(look(800, 32) / limit - 1) <= [0.01, 0.02, 0.02])


SMALL = dict(node_count=200, layer_count=16)


def test_t9_bodies_swapped_motion_reversed_and_other_units():
    other = BodyHeat(thermal_conductivity=20.0, mass_density=7000.0, specific_heat_capacity=500.0)
    law = lambda mu: cold.BarusViscosity(dynamic_viscosity=mu, pressure_viscosity_coefficient=17.34e-9)
    data = rollers(2.75, 0.0, force_per_depth=3e4, wall_velocity=(4.0, 1.5), youngs_modulus=(2.1e11, 1.5e11), poisson_ratio=(0.3, 0.25),
                   body_heat=(STEEL, other), oil_heat=OilHeat(**OIL), dynamic_viscosity=law(0.01), **SMALL)
    run = lambda **changes: solve_thermal_line_contact(**{**data, **changes})
    look = lambda r: np.array([r.contact.smallest_gap, r.contact.central_gap, r.contact.pressure.max(), r.maximum_temperature_rise,
                               r.friction_coefficient["lower"], r.friction_coefficient["upper"]])
    base = run()
    swapped = run(wall_velocity=(1.5, 4.0), youngs_modulus=(1.5e11, 2.1e11), poisson_ratio=(0.25, 0.3), body_heat=(other, STEEL))
    np.testing.assert_allclose(look(swapped)[[0, 1, 2, 3, 5, 4]], look(base), rtol=1e-8)
    np.testing.assert_allclose(swapped.temperature_rise[:, ::-1], base.temperature_rise, atol=1e-7)
    back = run(wall_velocity=(-4.0, -1.5))
    np.testing.assert_allclose(look(back), look(base), rtol=1e-8)
    np.testing.assert_allclose(back.temperature_rise[::-1], base.temperature_rise, atol=1e-7)
    np.testing.assert_allclose(back.velocity[::-1], -base.velocity, atol=1e-7)
    np.testing.assert_allclose(-back.position[::-1], base.position, atol=1e-14)
    assert np.all(np.diff(back.position) > 0)
    # lengths times 3 at the same pressure; then kelvin made 1.1 times smaller
    np.testing.assert_allclose(look(run(reduced_radius=0.03, force_per_depth=9e4, wall_velocity=(4 / 3, 0.5), dynamic_viscosity=law(0.09))),
                               look(base) * [3, 3, 1, 1, 1, 1], rtol=1e-8)
    t = 1.1
    units = {"temperature": t, "temperature_viscosity_coefficient": 1 / t, "isobaric_expansion_coefficient": 1 / t, "thermal_conductivity": 1 / t,
             "specific_heat_capacity": 1 / t, "mass_density": 1}
    bodies = tuple(BodyHeat(thermal_conductivity=b.thermal_conductivity / t, mass_density=b.mass_density, specific_heat_capacity=b.specific_heat_capacity / t)
                   for b in (STEEL, other))
    np.testing.assert_allclose(look(run(oil_heat=OilHeat(**{k: v * units[k] for k, v in OIL.items()}), body_heat=bodies)),
                               look(base) * [1, 1, 1, t, 1, 1], rtol=1e-8)


# -- criteria not met --------------------------------------------------------------------------------------------------

@pytest.mark.slow
def test_the_registered_criteria_not_met():
    """Registered, not met; the numbers are held so that a change is seen."""
    lost = [warm_and_cold(u)[1] for u in (5, 13.466, 20)]                                       # T4: 0.9516, 0.9108, 0.8810 within 0.02
    np.testing.assert_allclose(lost, [0.9717, 0.8827, 0.8037], atol=2e-3)
    fast, slow, mild = rolled(2.5, 1.5), rolled(0.5, 1.5), rolled(2.5, 0.25)
    assert fast.maximum_temperature_rise == pytest.approx(38.67, abs=0.2)                        # T5b: 23.74 K within 10 %
    assert list(fast.friction_coefficient.values()) == pytest.approx([0.0294, 0.0285], abs=2e-4)  # T5b: 0.022 within 10 %
    assert slow.maximum_temperature_rise == pytest.approx(21.20, abs=0.2)                        # T5c: 12.60 K within 10 %
    assert across(fast) == pytest.approx([369.8, 391.4, 385.4], abs=0.3)                          # T5d: 364, 376.5, 373.5 K within 2 K
    assert across(mild)[1] == pytest.approx(361.5, abs=0.2)                                       # T5e: 360 K within 1 K


# -- warnings, refusals, the result -----------------------------------------------------------------------------------

def messages(speed=2.5, slide=0.0, **changes):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_thermal_line_contact(**rollers(speed, slide, **{"node_count": 100, "layer_count": 8, **changes}))
    assert all(w.filename == __file__ for w in caught)
    return r, " | ".join(str(w.message) for w in caught)


def test_t10_each_warning_on_both_sides_of_its_limit():
    r, text = messages()
    assert not any(word in text for word in ("Peclet", "warms by", "slide at"))
    assert "Newtonian" in r.statement and "roughness" in r.statement
    for number, warns in ((9.9, True), (10.1, False)):
        poor = BodyHeat(thermal_conductivity=2.5 * r.contact.hertz_half_width * 7850.0 * 450.0 / number, mass_density=7850.0, specific_heat_capacity=450.0)
        found, text = messages(body_heat=(STEEL, poor))
        assert ("Peclet" in text) == warns and found.validity["smallest_peclet_number"] == pytest.approx(number, rel=1e-9)
    for slide, warns in ((0.0099, False), (0.0101, True)):
        assert ("slide at" in messages(slide=slide)[1]) == warns
    oil = dict(OIL, temperature_viscosity_coefficient=0.02)
    seen = {("warms by" in text, r.maximum_temperature_rise > 100) for r, text in (
        messages(u, 1.5, oil_heat=OilHeat(**oil)) for u in (1.5, 5.0))}
    assert seen == {(False, False), (True, True)}


@pytest.mark.parametrize("changes, error, words", [
    ({"wall_velocity": (0.0, 2.0)}, ValueError, "stands still"), ({"wall_velocity": (2.0, 0.0)}, ValueError, "stands still"),
    ({"layer_count": 7}, ValueError, "layer_count"), ({"layer_count": 16.0}, ValueError, "layer_count"), ({"node_count": 50}, ValueError, "node_count"),
    ({"body_heat": STEEL}, TypeError, "two BodyHeat"), ({"body_heat": (STEEL,)}, TypeError, "two BodyHeat"), ({"oil_heat": OIL}, TypeError, "OilHeat"),
    ({"youngs_modulus": (210.0, 210.0)}, ValueError, "GPa"), ({"force_per_depth": -1.0}, ValueError, "force_per_depth")])
def test_t10_refusals(changes, error, words):
    with pytest.raises(error, match=words):
        solve_thermal_line_contact(**rollers(2.5, 0.0, **changes))


@pytest.mark.parametrize("name, value, words", [
    ("temperature", 80.0, "kelvin"), ("temperature_viscosity_coefficient", -0.04, "temperature_viscosity_coefficient"),
    ("temperature_viscosity_coefficient", 4.76, "0.01 to 0.1"), ("isobaric_expansion_coefficient", 0.45, "0.01"), ("mass_density", 0.0, "mass_density"),
    ("thermal_conductivity", -0.1, "thermal_conductivity"), ("thermal_conductivity", 150.0, "another unit"), ("specific_heat_capacity", 2.3, "another unit"),
    ("mass_density", 0.85, "another unit"), ("specific_heat_capacity", float("nan"), "specific_heat_capacity"),
    ("density_follows_temperature", "no", "True or False")])
def test_t10_an_oil_that_cannot_be(name, value, words):
    with pytest.raises(ValueError, match=words):
        OilHeat(**{**OIL, name: value})


@pytest.mark.parametrize("name, value", [("mass_density", -7850.0), ("mass_density", 7.85), ("specific_heat_capacity", 0.45), ("thermal_conductivity", 4.7e4)])
def test_t10_a_body_that_cannot_be(name, value):
    with pytest.raises(ValueError, match=name):
        BodyHeat(**{**dict(thermal_conductivity=47.0, mass_density=7850.0, specific_heat_capacity=450.0), name: value})


def test_the_range_of_the_heat_data_leaves_real_materials_in():
    for k, rho, c in ((0.25, 1140.0, 1700.0), (2000.0, 3500.0, 510.0), (170.0, 19300.0, 130.0), (30.0, 3200.0, 700.0)):       # nylon, diamond, tungsten, Si3N4
        BodyHeat(thermal_conductivity=k, mass_density=rho, specific_heat_capacity=c)
    for k, rho, c in ((0.6, 1000.0, 4180.0), (0.065, 1880.0, 960.0)):                                                      # water, a perfluorinated oil
        OilHeat(**{**OIL, "thermal_conductivity": k, "mass_density": rho, "specific_heat_capacity": c})


@pytest.mark.slow
def test_an_unresolved_spike_says_that_the_rise_there_is_uncertain():
    """Found by a review: at U = 10e-11 the largest rise was 33 to 54 K, and 72 K where a shorter inlet leaves more nodes to the spike."""
    data = {**ghosh(10), "node_count": 400}
    found = {}
    for inlet in (None, 10):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            found[inlet] = solve_thermal_line_contact(**data, inlet_length=inlet and inlet * 8.025e-5)              # Hertz's half width, m
        assert "maximum_temperature_rise" in " | ".join(str(w.message) for w in caught)
    long, short = found.values()
    assert short.maximum_temperature_rise > 1.2 * long.maximum_temperature_rise
    assert short.contact.smallest_gap == pytest.approx(long.contact.smallest_gap, rel=0.02)


def test_an_unfinished_answer_is_not_returned(monkeypatch):
    monkeypatch.setattr(film, "MIXED", 1)
    monkeypatch.setattr(film, "NEWTON_TURNS", 0)
    with pytest.raises(cold.ElastohydrodynamicConvergenceError, match="of the heat and not with more"):
        solve_thermal_line_contact(**rollers(2.5, 1.5), **SMALL)


def test_the_new_start_gives_the_contact_without_heat():
    """Added after the judged run, in which T1 still went this way: with a slope of 0 the coarse start is left out, with 1e-9 1/K it is not."""
    still = {name: rollers(2.5, 0.25, node_count=400, layer_count=16, oil_heat=OilHeat(**{
        **OIL, "temperature_viscosity_coefficient": slope, "isobaric_expansion_coefficient": 0.0})) for name, slope in (("cold", 0.0), ("start", 1e-9))}
    without, through = (solve_thermal_line_contact(**still[name]) for name in ("cold", "start"))
    assert through.turns != without.turns
    assert through.contact.smallest_gap == pytest.approx(without.contact.smallest_gap, rel=1e-3)
    assert through.friction_coefficient == pytest.approx(without.friction_coefficient, rel=1e-3)


def test_a_singular_matrix_is_a_step_that_failed(monkeypatch):
    """Met with an oil whose heat grows without bound: the raw error of the sparse solver came through."""
    monkeypatch.setattr(film, "splu", lambda *a: (_ for _ in ()).throw(RuntimeError("Factor is exactly singular")))
    with pytest.raises(cold.ElastohydrodynamicConvergenceError, match="0 of the heat and not with more"):
        solve_thermal_line_contact(**rollers(2.5, 1.5), node_count=100, layer_count=8)


def test_a_matrix_that_is_not_finite_never_reaches_superlu():
    """SuperLU may crash the process on NaN, so this contact, whose first steps overflow, runs in a process of its own. It ends in our error."""
    code = textwrap.dedent("""
        import numpy as np
        from galerkin import _thermal_film as film, elastohydrodynamic as ehl
        inner, turn, seen = film.splu, film.Heat.turn, []
        def splu(a):
            assert np.all(np.isfinite(a.data)), "not finite"
            return inner(a)
        def turned(self, *given):
            out = turn(self, *given)
            seen.append(out is None)
            return out
        film.splu, film.Heat.turn, ehl.LEAST_SHARE = splu, turned, 0.3                              # one or two shares are enough here
        steel = ehl.BodyHeat(thermal_conductivity=47.0, mass_density=7850.0, specific_heat_capacity=460.0)
        try:
            ehl.solve_thermal_line_contact(
                reduced_radius=0.009965, force_per_depth=130.2e3, wall_velocity=(12.747, 11.533), youngs_modulus=(2.07e11,) * 2,
                poisson_ratio=(0.3, 0.3), dynamic_viscosity=ehl.RoelandsViscosity(dynamic_viscosity=0.03803, pressure_viscosity_coefficient=2.07e-8),
                oil_heat=ehl.OilHeat(temperature=313.3, temperature_viscosity_coefficient=0.0306, mass_density=860.0, thermal_conductivity=0.14,
                                     specific_heat_capacity=2100.0, isobaric_expansion_coefficient=7e-4),
                body_heat=(steel, steel), node_count=100)
        except ehl.ElastohydrodynamicConvergenceError as stopped:
            print("steps without an answer:", sum(seen), stopped)
        """)
    done = subprocess.run([sys.executable, "-W", "ignore", "-c", code], capture_output=True, text=True, timeout=300)
    assert done.returncode == 0, done.stderr[-2000:]
    assert "of the heat and not with more" in done.stdout and int(done.stdout.split(":")[1].split()[0]) > 0


@pytest.mark.parametrize("broken", ["matrix", "right", "singular"])
def test_a_turn_without_a_finite_answer_is_a_failed_step(broken, monkeypatch):
    data, kept = rollers(2.5, 1.5, node_count=100, layer_count=8), {}
    r = solve_thermal_line_contact(**data)
    warmed, system = film.Pair.step, film.Heat.system

    def step(pair, rise):
        def spoiled(self, *given):
            out = system(self, *given)
            if broken == "singular":
                out.matrix = 0 * out.matrix
            elif broken == "matrix":
                out.matrix.data[7] = np.nan
            else:
                out.right[0, 0] = np.inf
            return out
        before = pair.contact.eased.copy(), pair.contact.swept.copy(), pair.turns
        monkeypatch.setattr(film.Heat, "system", spoiled)
        kept["answer"] = warmed(pair, rise)
        monkeypatch.setattr(film.Heat, "system", system)
        assert np.array_equal(before[0], pair.contact.eased) and np.array_equal(before[1], pair.contact.swept) and before[2] == pair.turns
        monkeypatch.setattr(film.Pair, "step", warmed)
        return warmed(pair, rise)
    monkeypatch.setattr(film.Pair, "step", step)
    again = solve_thermal_line_contact(**data)
    assert kept["answer"] is None and again.maximum_temperature_rise == r.maximum_temperature_rise


def test_the_result():
    r = rolled(2.5, 1.5, 400, 16)
    n, k = len(r.position), len(r.layer_position)
    assert k == 16 and r.temperature_rise.shape == r.velocity.shape == r.dynamic_viscosity.shape == (n, k) and r.wall_temperature_rise.shape == (2, n)
    assert np.all(np.diff(r.position) > 0) and np.all((r.layer_position > 0) & (r.layer_position < 1))
    assert r.maximum_temperature_rise == max(r.temperature_rise.max(), r.wall_temperature_rise.max())
    assert r.contact.film_friction_force_per_depth["lower"] == pytest.approx(-r.friction_coefficient["lower"] * 1e5)
    for name in ("position", "temperature_rise", "velocity"):
        with pytest.raises(ValueError):
            getattr(r, name)[0] = 1.0
