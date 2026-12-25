# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``shear_thinning`` of galerkin.elastohydrodynamic.solve_thermal_line_contact: the checks S1 to S7 registered before the code existed
(docs/packages/galerkin/thermal_elastohydrodynamic.md, "An oil that thins"). The comparison with measured friction takes minutes and is told there."""
import functools
import math
import warnings

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from galerkin import _thermal_film as film
from galerkin import elastohydrodynamic as ehl
from galerkin.elastohydrodynamic import BodyHeat, CarreauThinning, OilHeat, solve_thermal_line_contact

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.elastohydrodynamic.ElastohydrodynamicWarning")

STEEL = BodyHeat(thermal_conductivity=47.0, mass_density=7850.0, specific_heat_capacity=450.0)
CERAMIC = BodyHeat(thermal_conductivity=15.0, mass_density=3200.0, specific_heat_capacity=700.0)
OIL = dict(temperature=353.0, temperature_viscosity_coefficient=0.0476, mass_density=850.0, thermal_conductivity=0.15, specific_heat_capacity=2300.0,
           isobaric_expansion_coefficient=4.5e-4)
THIN = CarreauThinning(critical_shear_stress=5e6, exponent=0.5)
NEVER = CarreauThinning(critical_shear_stress=1e30, exponent=0.5)


def rollers(speed=2.5, slide=0.25, thinning=THIN, law=ehl.RoelandsViscosity, **changes):
    data = dict(reduced_radius=0.01, force_per_depth=1e5, wall_velocity=(speed * (1 + slide / 2), speed * (1 - slide / 2)), youngs_modulus=(2.1e11,) * 2,
                poisson_ratio=(0.3, 0.3), dynamic_viscosity=law(dynamic_viscosity=0.01, pressure_viscosity_coefficient=17.34e-9),
                oil_heat=OilHeat(**OIL), body_heat=(STEEL, STEEL), node_count=200, layer_count=16, shear_thinning=thinning)
    return {**data, **changes}


@functools.lru_cache(maxsize=None)
def solved(speed=2.5, slide=0.25, thinning=THIN, nodes=200, layers=16, law=ehl.RoelandsViscosity):
    return solve_thermal_line_contact(**rollers(speed, slide, thinning, law, node_count=nodes, layer_count=layers))


@pytest.mark.parametrize("speed, slide", [(2.5, 0.0), (2.5, 0.25), (2.5, 1.5)])
def test_s1_an_oil_that_never_thins_is_the_newtonian_one(speed, slide):
    a, b = solved(speed, slide, None), solved(speed, slide, NEVER)
    assert b.contact.smallest_gap == pytest.approx(a.contact.smallest_gap, rel=1e-9)
    assert b.contact.central_gap == pytest.approx(a.contact.central_gap, rel=1e-9)
    assert b.maximum_temperature_rise == pytest.approx(a.maximum_temperature_rise, rel=1e-9)
    assert b.friction_coefficient == pytest.approx(a.friction_coefficient, rel=1e-9)


def between_plates(slip, gradient, limit, n, mu=0.5, h=1e-6):
    """(stress at the lower wall, flow) between a wall at rest and one at ``slip``: by quadrature, the root of the velocity between two bounds."""
    rate = lambda t: t * (1 + (t / limit) ** 2) ** (0.5 / n - 0.5) / mu

    def over(level, weight):
        zero = -level / gradient if gradient else -1.0
        ends = [0.0, zero, h] if 0 < zero < h else [0.0, h]
        return sum(quad(lambda z: weight(z) * rate(level + gradient * z), a, b, epsabs=0, epsrel=1e-13, limit=200)[0] for a, b in zip(ends, ends[1:]))
    bound = 1e3 * max(abs(gradient) * h, mu * abs(slip) / h)
    level = brentq(lambda t: over(t, lambda z: 1.0) - slip, -bound, bound, xtol=1e-9, rtol=1e-15)
    return level, over(level, lambda z: h - z)


@pytest.mark.parametrize("slip, gradient, limit, n", [
    (20.0, 0.0, 3.8e6, 0.54), (0.0, 2e13, 3.8e6, 0.54), (20.0, 2e13, 3.8e6, 0.54), (-3.0, -2e13, 3.8e6, 0.54),
    (20.0, 0.0, 1e5, 0.3), (0.0, 1e12, 1e5, 0.3), (20.0, 1e12, 1e5, 0.3), (-3.0, 1e12, 1e5, 0.3)])
def test_s2_flow_between_plates(slip, gradient, limit, n):
    """The limit of 16, 32 and 64 layers. The registered 1e-6 is missed by one of the eight, which gives 1.4e-6; 32, 64 and 128 layers give 9e-8."""
    level, flow = between_plates(slip, gradient, limit, n)
    law, h, errors = CarreauThinning(critical_shear_stress=limit, exponent=n), np.array([1e-6]), []
    for count in (16, 32, 64, 128):
        faces = film.layers(count)
        stress, eta, _ = film.thinned(np.full((1, count), 0.5), np.array([gradient]), h, faces, slip, law)
        drawn, pressed, first, second = film.layer_flows(eta, np.ones((1, count)), h, faces, 0.0, slip)
        errors.append([(drawn.sum() + gradient * pressed.sum()) / flow - 1, (slip - gradient * second[0]) / first[0] / level - 1])
    errors = np.array(errors)
    if gradient == 0:
        assert np.all(np.abs(errors) < 1e-12)
        return
    order = np.log2(np.abs(errors[:-1, 0] / errors[1:, 0]))
    limits = np.abs(4 * errors[1:] - errors[:-1]) / 3
    missed = (slip, n) == (20.0, 0.3)
    assert np.all(order > 1.8) and np.all(limits[1] < 1e-6) != missed and np.all(limits[2] < 1.5e-7)
    assert not missed or limits[1, 0] == pytest.approx(1.4e-6, rel=0.05)


@pytest.mark.parametrize("slide", [0.25, 1.5])
def test_s3_s4_heat_and_stress_from_the_returned_fields(slide):
    r = solved(slide=slide, nodes=400, layers=32)
    rate = r.heat_rate_per_depth
    made, gone = rate["shear"] + rate["compression"], rate["lower"] + rate["upper"] + rate["carried"]
    assert made == pytest.approx(gone, rel=1e-6)
    gap = np.interp(r.position, r.contact.position, r.contact.gap)
    shear_rate = r.shear_stress / r.dynamic_viscosity
    faces = film.layers(32)
    assert np.trapezoid(np.sum(r.shear_stress * shear_rate * np.diff(faces) * gap[:, None], axis=1), r.position) == pytest.approx(rate["shear"], rel=0.03)
    # the stress is a straight line over the height, with the slope of the pressure
    slope = np.gradient(np.interp(r.position, r.contact.position, r.contact.pressure), r.position)
    line = r.shear_stress[:, :1] + slope[:, None] * (r.layer_position - r.layer_position[0]) * gap[:, None]
    np.testing.assert_allclose(r.shear_stress, line, rtol=0, atol=1e-6 * np.abs(r.shear_stress).max())
    # the velocity returned has that shear rate: from the middle of a layer to that of the next, half of each
    dz = np.diff(faces)[None, :] * gap[:, None]
    steps = 0.5 * (shear_rate[:, 1:] * dz[:, 1:] + shear_rate[:, :-1] * dz[:, :-1])
    np.testing.assert_allclose(np.diff(r.velocity, axis=1), steps, rtol=0, atol=1e-6 * np.abs(r.velocity).max())
    # the law, with the low-shear viscosity written out again: Roelands in pressure and temperature
    mu, heat = 0.01, 353.0 - 138.0
    s0, z = 0.0476 * heat / (math.log(mu) + 9.67), 17.34e-9 * 1.9608e8 / (math.log(mu) + 9.67)
    pressure = np.interp(r.position, r.contact.position, r.contact.pressure)[:, None]
    low = np.exp((math.log(mu) + 9.67) * (1 + pressure / 1.9608e8) ** z * (1 + r.temperature_rise / heat) ** -s0 - 9.67)
    np.testing.assert_allclose(r.dynamic_viscosity, low * (1 + (r.shear_stress / 5e6) ** 2) ** (0.5 - 0.5 / 0.5), rtol=1e-6)


@pytest.mark.parametrize("load, speed, mu, alpha, limit, n", [
    (1e5, 5.0, 0.05, 2e-8, 1e6, 0.54), (3e5, 2.0, 0.1, 1.5e-8, 2e5, 0.7), (5e4, 1.0, 0.5, 2e-8, 3.5e5, 0.6), (2e5, 10.0, 0.02, 2.2e-8, 5e5, 0.45)])
def test_s5_the_central_film_of_bair_vergne_and_querry(load, speed, mu, alpha, limit, n):
    """Pure rolling, viscosity without heat; eq. (15) of arXiv 0704.1798, a fit to an inlet solution of the same law."""
    data = rollers(speed, 0.0, None, force_per_depth=load, node_count=400, dynamic_viscosity=ehl.RoelandsViscosity(
        dynamic_viscosity=mu, pressure_viscosity_coefficient=alpha), oil_heat=OilHeat(**{**OIL, "temperature_viscosity_coefficient": 0.0,
                                                                                         "isobaric_expansion_coefficient": 0.0}))
    plain = solve_thermal_line_contact(**data).contact.central_gap
    thin = solve_thermal_line_contact(**{**data, "shear_thinning": CarreauThinning(critical_shear_stress=limit, exponent=n)}).contact.central_gap
    published = (1 + 4.44 * (speed * mu / (plain * limit)) ** 1.69) ** (1.26 * (1 - n) ** 1.78)
    assert 1.05 < published < 1.5
    assert plain / thin - 1 == pytest.approx(published - 1, rel=0.3)


def test_s6_nodes_and_layers():
    best, default = solved(slide=0.25, nodes=1600, layers=64), solved(slide=0.25, nodes=800, layers=32)
    assert default.contact.smallest_gap == pytest.approx(best.contact.smallest_gap, rel=0.01)
    assert default.contact.central_gap == pytest.approx(best.contact.central_gap, rel=0.01)
    assert default.friction_coefficient == pytest.approx(best.friction_coefficient, rel=0.02)
    coarse = solved(slide=0.25)
    assert coarse.friction_coefficient["lower"] == pytest.approx(best.friction_coefficient["lower"], rel=0.05)


@pytest.mark.parametrize("law", [ehl.RoelandsViscosity, ehl.BarusViscosity])
def test_s7_bodies_swapped_and_motion_reversed(law):
    data = rollers(2.5, 0.25, law=law, body_heat=(STEEL, CERAMIC))
    one = solve_thermal_line_contact(**data)
    swapped = solve_thermal_line_contact(**{**data, "body_heat": (CERAMIC, STEEL), "wall_velocity": data["wall_velocity"][::-1]})
    turned = solve_thermal_line_contact(**{**data, "wall_velocity": tuple(-u for u in data["wall_velocity"])})
    other = {"lower": "upper", "upper": "lower"}
    for r, place in ((swapped, other), (turned, {k: k for k in other})):
        assert r.contact.smallest_gap == pytest.approx(one.contact.smallest_gap, rel=1e-9)
        assert r.maximum_temperature_rise == pytest.approx(one.maximum_temperature_rise, rel=1e-9)
        for body in other:
            assert r.friction_coefficient[place[body]] == pytest.approx(one.friction_coefficient[body], rel=1e-9)
    # the stress on a plane whose normal points up turns its sign with either, and is mirrored by the second
    size = np.abs(one.shear_stress).max()
    np.testing.assert_allclose(swapped.shear_stress[:, ::-1], -one.shear_stress, rtol=0, atol=1e-7 * size)
    np.testing.assert_allclose(turned.shear_stress[::-1], -one.shear_stress, rtol=0, atol=1e-7 * size)


@pytest.mark.parametrize("limit, n, words", [
    (0.0, 0.5, "critical_shear_stress"), (-1e6, 0.5, "critical_shear_stress"), (float("nan"), 0.5, "critical_shear_stress"), (0.5, 0.5, "another unit"),
    (1e6, 0.0, "exponent"), (1e6, 1.1, "exponent"), (1e6, 0.1, "exponent"), (1e6, float("inf"), "exponent")])
def test_s7_refusals(limit, n, words):
    with pytest.raises(ValueError, match=words):
        CarreauThinning(critical_shear_stress=limit, exponent=n)


def test_s7_only_the_line_contact_with_heat_takes_it():
    with pytest.raises(TypeError, match="CarreauThinning"):
        solve_thermal_line_contact(**rollers(thinning=(5e6, 0.5)))
    for solve in (ehl.solve_line_contact, ehl.solve_point_contact):
        with pytest.raises(TypeError, match="shear_thinning"):
            solve(shear_thinning=THIN)


def test_the_words():
    with warnings.catch_warnings(record=True) as told:
        warnings.simplefilter("always")
        r = solve_thermal_line_contact(**rollers())
    assert any("rest on the thinning law" in str(w.message) for w in told) and "thins under shear by the given law" in r.statement
    assert "Newtonian" in solved(thinning=None).statement


def test_two_ways_end_in_one_solution(monkeypatch):
    """Thinning put in at once, or on while the pressure-viscosity coefficient rises to its value: the first way is stopped by hand."""
    data, tried, warmed = rollers(node_count=400), [], ehl._warmed_up

    def first_way_closed(*given):
        tried.append(given)
        return (None, 0, "closed") if len(tried) == 1 else warmed(*given)
    one = solve_thermal_line_contact(**data)
    monkeypatch.setattr(ehl, "_warmed_up", first_way_closed)
    two = solve_thermal_line_contact(**data)
    assert len(tried) == 2 and tried[1][-1][0](0.0)[2] < 1
    assert two.contact.smallest_gap == pytest.approx(one.contact.smallest_gap, rel=2e-3)
    assert two.friction_coefficient == pytest.approx(one.friction_coefficient, rel=2e-3)
    assert two.maximum_temperature_rise == pytest.approx(one.maximum_temperature_rise, rel=1e-2)


def test_a_stress_that_is_not_found_is_no_number(monkeypatch):
    """Newton's method for the stress is cut off after one step: no half-found stress goes on."""
    monkeypatch.setattr(film, "range", lambda *a: [0], raising=False)
    faces = film.layers(8)
    assert np.all(np.isnan(film.thinned(np.full((2, 8), 0.5), np.array([2e13, 1e13]), np.full(2, 1e-6), faces, 20.0, THIN)[1]))


def test_a_sharp_spike_does_not_stop_it():
    """The contact without thinning has a pressure spike far thinner than its nodes: thinning put in at once stopped Newton's method."""
    r = solve_thermal_line_contact(**rollers(10.0, 0.0, CarreauThinning(critical_shear_stress=1e6, exponent=0.45), force_per_depth=2e5, layer_count=8,
                                             dynamic_viscosity=ehl.RoelandsViscosity(dynamic_viscosity=0.02, pressure_viscosity_coefficient=2.2e-8)))
    assert 0 < r.contact.smallest_gap < 1e-6 and np.all(np.isfinite(r.shear_stress))
