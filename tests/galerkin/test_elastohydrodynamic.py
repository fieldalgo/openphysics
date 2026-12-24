# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.elastohydrodynamic against the criteria registered before it existed (E1 to E15; docs/packages/galerkin/elastohydrodynamic.md)."""
import dataclasses
import functools
import math
import warnings

import numpy as np
import pytest

from ehl_second_solver import Contact, Spike
from galerkin import elastohydrodynamic as ehl
from galerkin import thin_film
from thin_film_cases import grid

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.elastohydrodynamic.ElastohydrodynamicWarning",
                                        "ignore::galerkin.thin_film.ThinFilmWarning")

EP, RADIUS = 2.2e11, 0.01                                                                       # E' in Pa and R in m
SETS = {"A": (2.2e-8, 0.04), "B": (1.5e-8, 0.01), "C": (3.0e-8, 0.1)}                           # alpha in 1/Pa, mu0 in Pa s
INLET = {5: 8.0, 20: 4.5, 100: 3.0, 200: 3.0}                                                   # of both solvers, in a


@functools.lru_cache(maxsize=None)
def contact(m, l, law="barus", *, inlet=None, nodes=800, rigid=False, data="A", radius=RADIUS, modulus=EP, slide=0.0, turn=1.0):
    """(result, films in Moes' units and lengths and pressures in Hertz's) of a contact given by M and L."""
    alpha, mu = SETS[data]
    speed = (l / alpha / modulus) ** 4 if l else 1e-11                                          # 2U
    viscosity = mu
    if l:
        viscosity = (ehl.RoelandsViscosity if law == "roelands" else ehl.BarusViscosity)(dynamic_viscosity=mu, pressure_viscosity_coefficient=alpha)
    u, load = 0.5 * speed * modulus * radius / mu, m * modulus * radius * math.sqrt(speed)
    a = math.sqrt(8 * load * radius / (math.pi * modulus))
    r = ehl.solve_line_contact(
        reduced_radius=radius, force_per_depth=load, wall_velocity=(turn * u * (1 - slide), turn * u * (1 + slide)), dynamic_viscosity=viscosity,
        youngs_modulus=(0.91 * modulus,) * 2, poisson_ratio=(0.3, 0.3), compressibility="none" if law == "barus" else "dowson-higginson",
        inlet_length=None if inlet is None else inlet * a, node_count=nodes, rigid=rigid)
    film = radius * math.sqrt(speed)
    spike = None if r.spike_position is None else (r.spike_position / a, r.spike_pressure / r.hertz_pressure)
    return r, {"smallest": r.smallest_gap / film, "central": r.central_gap / film, "outlet": r.outlet_position / a,
               "largest": r.pressure.max() / r.hertz_pressure, "spike": spike}


# -- the deflection and the rigid limits ----------------------------------------------------------------------------

def test_e1_hertz_pressure_flattens_the_contact():
    uneven, inside = [], []
    for cells in (50, 100, 200, 400):
        x = np.linspace(-1, 1, cells + 1)
        line = ehl._Contact(x, 1 / math.pi, ehl._Oil(1.0, "none", 1.0))
        film = 2 * line.film(np.sqrt(np.maximum(1 - x**2, 0)), 0.0)                                          # in a^2/(2R)
        uneven.append(np.ptp(film)), inside.append(np.ptp(film[np.abs(x) < 0.8]))
    assert uneven[2] <= 1e-3
    order = lambda e: -np.polyfit(np.log([50, 100, 200, 400]), np.log(e), 1)[0]
    assert order(uneven) >= 1.1 or order(inside) >= 1.4


def test_the_logarithmic_integrals_of_a_long_graded_line():
    x = np.concatenate([-np.geomspace(300, 1e-3, 90), [0.0], np.geomspace(1e-3, 2, 40)])
    whole = lambda r: np.where(r != 0, r * np.log(np.abs(np.where(r != 0, r, 1.0))) - r, 0.0)
    exact = whole(x[-1] - x) - whole(x[0] - x)
    np.testing.assert_allclose(ehl._log_matrix(x) @ np.ones(len(x)), exact, atol=1e-11 * np.max(np.abs(exact)))


def test_e2_rigid_constant_viscosity():
    assert contact(1.0, 0, rigid=True)[1]["smallest"] == pytest.approx(2.44748, rel=2e-3)


@pytest.mark.parametrize("m, l, want", [(0.1, 1, 24.5411), (0.1, 10, 25.1413), (0.73, 10, 5.34588)])
def test_e3_rigid_barus(m, l, want):
    assert contact(m, l, rigid=True)[1]["smallest"] == pytest.approx(want, rel=5e-3)


def test_e4_rigid_film_against_thin_film():
    """The load, and the friction of a sliding wall, on the same gap by the other engine."""
    r = contact(1.0, 0, rigid=True, slide=0.3)[0]
    mu, u = 0.04, 0.5 * 1e-11 * EP * RADIUS / 0.04
    mesh = grid(r.position, [0.0, 1e-3])
    other = thin_film.solve_liquid_film(mesh, gap=lambda p: r.smallest_gap + p[:, 0] ** 2 / (2 * RADIUS), dynamic_viscosity=mu, cavitation="reynolds",
                                        wall_velocity={"lower": (0.7 * u, 0.0), "upper": (1.3 * u, 0.0)}, cavitation_pressure=0.0,
                                        prescribed_pressure={"left": 0.0, "right": 0.0})
    assert other.force / 1e-3 == pytest.approx(r.force_per_depth, rel=5e-3)
    full = r.position <= r.outlet_position
    for wall in ("lower", "upper"):                                        # the shear of the ruptured film, theta = h_e/h here and 1 there, left out
        sign = 1 if wall == "lower" else -1
        here = r.film_friction_force_per_depth[wall] - sign * mu * 0.6 * u * np.trapezoid((r.film_fraction / r.gap)[~full], r.position[~full])
        there = other.film_friction_force[wall][0] / 1e-3 - sign * mu * 0.6 * u * np.trapezoid(1 / r.gap[~full], r.position[~full])
        assert here == pytest.approx(there, rel=5e-3)


# -- the second solver ----------------------------------------------------------------------------------------------

def compared(got, want, pressure=True):
    assert got["smallest"] == pytest.approx(want["smallest"], rel=5e-3)
    assert got["central"] == pytest.approx(want["central"], rel=5e-3)
    assert got["outlet"] == pytest.approx(want["outlet"], abs=0.01)
    if pressure:
        assert got["largest"] == pytest.approx(want["largest"], rel=0.01)


@pytest.mark.parametrize("m, l", [(5, 0), (20, 0), (200, 1), (20, 5), pytest.param(5, 6, marks=pytest.mark.slow),
                                  pytest.param(20, 5.5, marks=pytest.mark.slow),
                                  pytest.param(100, 4, marks=pytest.mark.slow)])
def test_e5_second_solver_barus(m, l):
    values = []
    for tolerance in (1e-3, 1e-4):
        second = Contact(float(m), max(l, 1e-6), -INLET[m], tolerance=tolerance)
        values.append(second.report(second.solve()))
    largest = [v["largest"] for v in values]
    assert np.ptp(largest) < 1e-3                                   # else the pressure is not judged (amendment 3); 1e-5 gives the same
    compared(contact(m, l, inlet=INLET[m])[1], values[-1])


def roelands(m, l, tolerance, kind=Contact):
    alpha, mu = SETS["A"]
    peak = l * math.sqrt(m / (2 * math.pi)) / alpha
    return kind(float(m), float(l), -INLET[m], "roelands", alpha * 1.9608e8 / (math.log(mu) + 9.67), 1.9608e8 / peak, 5.9e8 / peak, tolerance)


#: Spike(...).climb(0.6) at tolerance 1e-4 and 1e-3; 10 s and 55 s, so stored
STORED = {(20, 10): {"smallest": 3.774576, "central": 4.359451, "outlet": 1.074552, "largest": 0.991640, "spike": (0.901249, 0.962927)},
          (100, 10): {"smallest": 3.091556, "central": 3.430465, "outlet": 1.024317, "largest": 0.998885, "spike": (0.973940, 0.595169)}}


@pytest.mark.parametrize("m, l", [(20, 5), (20, 10), (100, 10)])
def test_e6_second_solver_roelands(m, l):
    if (m, l) in STORED:
        want = STORED[m, l]
    else:
        second = roelands(m, l, 1e-4)
        want = second.report(second.solve())
    compared(contact(m, l, "roelands", inlet=INLET[m])[1], want)


def test_e14_the_pressure_spike():
    second = Contact(20.0, 5.0, -INLET[20], tolerance=1e-5)
    for got, want in ((contact(20, 5, inlet=INLET[20])[1], second.report(second.solve())), (contact(20, 10, "roelands", inlet=INLET[20])[1], STORED[20, 10])):
        assert got["spike"][0] == pytest.approx(want["spike"][0], abs=0.01)
        assert got["spike"][1] == pytest.approx(want["spike"][1], rel=0.02)


@pytest.mark.slow
def test_the_two_forms_of_the_second_solver_agree():
    plain, tied = Contact(20.0, 5.5, -4.5), Spike(20.0, 5.5, -4.5, tolerance=1e-3)
    y, complete = tied.climb(0.8)
    assert complete
    a, b = plain.report(plain.solve()), tied.report(y)
    for name in ("smallest", "central", "outlet", "largest"):
        assert a[name] == pytest.approx(b[name], rel=2e-4)


@pytest.mark.slow
def test_the_barus_spike_has_no_bound_above_a_limit():
    """Amendment 2: with a constant density the height of the spike grows without bound as L approaches 5.723 at M = 20. The density is what
    matters: with Dowson and Higginson's the same Barus oil has a spike of 1.10 p_H at L = 10 (the main solver; the second one gives 1.102)."""
    trace = []
    _, complete = Spike(20.0, 10.0, -4.5, tolerance=1e-3).climb(0.55, highest=1.7, trace=trace)
    height, share = np.array(trace).T
    assert not complete and np.all(np.diff(share) > 0)
    compressible = contact(20, 10, "barus-compressible", inlet=4.5)[1]
    assert compressible["spike"][1] == pytest.approx(1.1023, rel=0.01)
    assert 10 * share[-1] == pytest.approx(5.72, abs=0.01)
    assert (share[-1] - share[-2]) / (height[-1] - height[-2]) < 0.05 * (share[1] - share[0]) / (height[1] - height[0])


@pytest.mark.parametrize("nodes", [pytest.param(n, marks=pytest.mark.slow) for n in (400, 800, 1600)])
def test_e15_barus_beyond_the_limit_gives_no_unmarked_answer(nodes):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            contact.__wrapped__(20, 10, inlet=4.5, nodes=nodes)
        except ehl.ElastohydrodynamicConvergenceError as stopped:
            assert 'compressibility="dowson-higginson"' in str(stopped)
            return
    assert any("pressure is not resolved" in str(w.message) for w in caught)


def test_e15_a_resolved_spike_is_not_marked():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        contact.__wrapped__(20, 5, inlet=4.5)


# -- published films, power law, scaling, mesh ------------------------------------------------------------------------

@pytest.mark.parametrize("m, l, want, bound", [(0.1, 10, 25.156, 3e-3), (0.73, 10, 5.729, 0.01), (200, 1, 0.9554, 0.03),
                                               pytest.param(200, 10, 2.832, 0.03, marks=pytest.mark.slow)])
def test_e7_published_films(m, l, want, bound):
    """Higashitani et al. (2022), Table 2. The paper does not state its material data: judged with set A; the page gives B and C."""
    assert contact(m, l, "roelands")[1]["smallest"] == pytest.approx(want, rel=bound)


def test_e8_isoviscous_elastic_power_law():
    load = np.array([200.0, 500.0, 1000.0, 2000.0])
    film = [contact(m, 0)[1]["smallest"] for m in load]
    exponent, constant = np.polyfit(np.log(load), np.log(film), 1)
    assert exponent == pytest.approx(-0.2, abs=0.01)
    assert math.exp(constant) == pytest.approx(2.05, rel=0.05)


def test_e9_two_sets_of_si_data():
    a = contact(20, 5, inlet=4.5)[1]
    b = contact(20, 5, inlet=4.5, data="B", radius=0.3, modulus=7e10)[1]
    for name in ("smallest", "central", "outlet", "largest"):
        assert b[name] == pytest.approx(a[name], rel=1e-8)


@pytest.mark.slow
def test_e10_order_of_the_smallest_film():
    nodes = np.array([100, 200, 400, 800, 1600])
    film = np.array([contact(20, 5, inlet=4.5, nodes=int(n))[1]["smallest"] for n in nodes])
    size = 1.0 / nodes
    trial = np.linspace(0.5, 4, 351)                                                        # film = limit + c size^order, by least squares
    fits = [np.linalg.lstsq(np.column_stack([np.ones(5), (size / size[0]) ** k]), film, rcond=None) for k in trial]
    best = int(np.argmin([f[1][0] for f in fits]))
    assert trial[best] >= 1.5
    assert film[3] == pytest.approx(fits[best][0][0], rel=5e-3)


def test_e11_load_and_flow_book_keeping():
    for case in ((5, 0), (20, 5), (100, 4)):
        r = contact(*case, inlet=INLET[case[0]])[0]
        assert np.trapezoid(r.pressure, r.position) == pytest.approx(r.force_per_depth, rel=1e-10)
        assert r.force_per_depth == pytest.approx(math.pi / 2 * r.hertz_half_width * r.hertz_pressure, rel=1e-10)
        assert r.pressure.min() >= 0 and r.residual <= 1e-10
        ruptured = r.position > r.outlet_position
        flow = r.film_fraction[ruptured] * r.gap[ruptured]
        assert np.ptp(flow) <= 1e-10 * flow.mean()


# -- signs, warnings, refusals ----------------------------------------------------------------------------------------

def test_the_other_direction_is_the_mirror_image():
    a, b = contact(20, 5, inlet=4.5, slide=0.2)[0], contact(20, 5, inlet=4.5, slide=0.2, turn=-1.0)[0]
    np.testing.assert_allclose(b.position, -a.position[::-1], rtol=1e-12)
    np.testing.assert_allclose(b.pressure, a.pressure[::-1], rtol=1e-12)
    assert b.outlet_position == -a.outlet_position and b.spike_position == -a.spike_position
    assert b.volumetric_flow_rate_per_depth == -a.volumetric_flow_rate_per_depth
    for wall in ("lower", "upper"):
        assert b.film_friction_force_per_depth[wall] == pytest.approx(-a.film_friction_force_per_depth[wall], rel=1e-9)


def plain(**changes):
    given = dict(reduced_radius=0.01, force_per_depth=5e4, wall_velocity=(1.0, 1.0), youngs_modulus=(2.1e11, 2.1e11), poisson_ratio=(0.3, 0.3),
                 dynamic_viscosity=ehl.RoelandsViscosity(dynamic_viscosity=0.04, pressure_viscosity_coefficient=2.2e-8))
    return lambda: ehl.solve_line_contact(**{**given, **changes})


def messages(call):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        call()
    return [str(w.message) for w in caught]


@pytest.mark.parametrize("load, speed", [(1e4, 0.1), (1e4, 10.0), pytest.param(2e5, 1.0, marks=pytest.mark.slow), pytest.param(1e6, 0.1, marks=pytest.mark.slow),
                                         pytest.param(1e6, 10.0, marks=pytest.mark.slow)])
def test_steel_rollers_over_the_working_range(load, speed):
    """M 0.2 to 230, L 7 to 22 with the default oil density: a solution on the default grid, with a resolved spike."""
    r = plain(force_per_depth=load, wall_velocity=(speed, speed))()
    assert r.residual <= 1e-10 and r.validity["spike_step"] < 0.1


# -- thick oils (review of 2026-12-23): the peak lies far upstream, is found there, and no step between nodes goes unreported --

def largest_step(r):
    return np.abs(np.diff(r.pressure)).max() / r.hertz_pressure


@pytest.mark.parametrize("nodes", [pytest.param(400, marks=pytest.mark.slow), pytest.param(800, marks=pytest.mark.slow), pytest.param(1600, marks=pytest.mark.slow)])
def test_a_thick_oil_has_its_spike_near_the_middle(nodes):
    r = oil(0.2, 2.4e-8, force_per_depth=1e5, wall_velocity=(5.0, 5.0), node_count=nodes)()
    assert r.spike_pressure == r.pressure.max() and r.spike_pressure / r.hertz_pressure == pytest.approx(1.978, rel=5e-3)
    assert r.spike_position / r.hertz_half_width == pytest.approx(0.1643, abs=5e-3)
    assert r.validity["spike_step"] == pytest.approx(largest_step(r), rel=1e-12) and largest_step(r) < 0.1


@pytest.mark.parametrize("share, tolerance", [pytest.param(0.7, 1e-4, marks=pytest.mark.slow), pytest.param(0.85, 1e-3, marks=pytest.mark.slow)])
def test_a_thick_oil_against_the_second_solver(share, tolerance):
    """Up to 0.87 of that oil's alpha, where the second solver stops; the exponent z stays that of the full alpha."""
    mu, alpha, load, speed, modulus = 0.2, 2.4e-8, 1e5, 5.0, 2.1e11 / 0.91
    full = ehl.RoelandsViscosity(dynamic_viscosity=mu, pressure_viscosity_coefficient=alpha)

    class Part(ehl.RoelandsViscosity):
        exponent = full.exponent

    r = plain(force_per_depth=load, wall_velocity=(speed, speed), dynamic_viscosity=Part(dynamic_viscosity=mu, pressure_viscosity_coefficient=share * alpha))()
    a, peak, u = r.hertz_half_width, r.hertz_pressure, 2 * mu * speed / (modulus * 0.01)
    second = Contact(load / (modulus * 0.01 * math.sqrt(u)), alpha * modulus * u**0.25, float(r.position[0] / a), "roelands", full.exponent,
                     1.9608e8 / peak, 5.9e8 / peak, tolerance)
    want, film = second.report(second.solve(share)), 0.01 * math.sqrt(u)
    compared({"smallest": r.smallest_gap / film, "central": r.central_gap / film, "outlet": r.outlet_position / a, "largest": r.pressure.max() / peak}, want)
    assert r.spike_position / a == pytest.approx(want["x"][np.argmax(want["p"])], abs=0.01)


@pytest.mark.parametrize("load, mu, alpha, speed, nodes", [
    pytest.param(3e5, 0.2, 2.4e-8, 5.0, 400, marks=pytest.mark.slow), pytest.param(1e5, 0.04, 3.5e-8, 1.0, 300, marks=pytest.mark.slow),
    pytest.param(3e5, 0.2, 2.4e-8, 5.0, 800, marks=pytest.mark.slow), pytest.param(1e6, 0.2, 2.4e-8, 5.0, 400, marks=pytest.mark.slow)])
def test_contacts_that_used_to_stop_and_steps_that_were_silent(load, mu, alpha, speed, nodes):
    call, kept = oil(mu, alpha, force_per_depth=load, wall_velocity=(speed, speed), node_count=nodes), []
    said = messages(lambda: kept.append(call()))
    r = kept[0]
    assert r.residual <= 1e-10 and r.validity["spike_step"] == pytest.approx(largest_step(r), rel=1e-12)
    assert any("pressure is not resolved" in m for m in said) == (largest_step(r) > 0.1)


def test_rigid_cylinders_stop_with_their_own_advice():
    with pytest.raises(ehl.ElastohydrodynamicConvergenceError, match="leave out rigid"):
        rigid(force_per_depth=1e5, node_count=200, dynamic_viscosity=ehl.RoelandsViscosity(dynamic_viscosity=0.04, pressure_viscosity_coefficient=2.2e-8))()


def test_a_dome_is_no_spike():
    """The largest pressure of a thin oil is the middle of Hertz's dome, also where it is shifted downstream."""
    assert oil(0.01, 1.5e-8, force_per_depth=1e4, wall_velocity=(0.1, 0.1))().spike_position is None


def test_the_result_says_what_it_assumes():
    r = plain()()
    assert "smooth" in r.statement and f"{r.smallest_gap * 1e6:.4g} um" in r.statement
    with pytest.raises(ValueError):
        r.pressure[0] = 1.0
    assert {f.name for f in dataclasses.fields(r)} - set(r.UNITS) == {"iterations", "validity", "statement"}


def rigid(**changes):
    return plain(**{"youngs_modulus": None, "poisson_ratio": None, "rigid": True, "force_per_depth": 1e3, "dynamic_viscosity": 0.04, **changes})


def of_hertz_exponent(exponent):
    """The Barus coefficient that gives alpha p_H on the default contact."""
    return plain(force_per_depth=2e5, node_count=400, dynamic_viscosity=ehl.BarusViscosity(dynamic_viscosity=0.04, pressure_viscosity_coefficient=exponent / 8.5752e8))


MILD = dict(force_per_depth=1e4, wall_velocity=(0.1, 0.1), node_count=200)


def soft(load):
    """Rubber cylinders; a/R = 0.1 at 518 N/m."""
    return plain(youngs_modulus=(1e7, 1e7), poisson_ratio=(0.49, 0.49), force_per_depth=load, node_count=200)


def oil(mu, alpha, **changes):
    return plain(dynamic_viscosity=ehl.RoelandsViscosity(dynamic_viscosity=mu, pressure_viscosity_coefficient=alpha), **changes)


@pytest.mark.parametrize("word, quiet, loud", [
    ("alpha p_H", of_hertz_exponent(14.9), of_hertz_exponent(15.1)),
    ("starved", rigid(inlet_length=0.00908), rigid(inlet_length=0.00872)),
    ("gap slope", rigid(wall_velocity=(5.7, 5.7)), rigid(wall_velocity=(6.0, 6.0))),
    ("raise node_count", plain(force_per_depth=1e6, wall_velocity=(0.1, 0.1), node_count=300),
     plain(force_per_depth=1e6, wall_velocity=(0.1, 0.1), node_count=200)),
    ("of the reduced radius", soft(500.0), soft(540.0)),
    ("exponent z of the Roelands law", oil(0.04, 3.2e-8, **MILD), oil(0.04, 3.4e-8, **MILD)),
    ("pressure is not resolved", plain(force_per_depth=1e6, node_count=400), plain(force_per_depth=1e6, node_count=100)),
])
def test_e12_each_warning_on_one_side_of_its_limit(word, quiet, loud):
    assert not [m for m in messages(quiet) if word in m]
    assert len([m for m in messages(loud) if word in m]) == 1


@pytest.mark.parametrize("changes, words", [
    ({"reduced_radius": 0.0}, "reduced_radius"), ({"force_per_depth": -1.0}, "force_per_depth"), ({"wall_velocity": (1.0, -1.0)}, "must not vanish"),
    ({"wall_velocity": 1.0}, "two speeds"), ({"youngs_modulus": 2e11}, "two values each"), ({"poisson_ratio": (0.3, 0.6)}, "poisson_ratio"),
    ({"youngs_modulus": None, "poisson_ratio": None}, "rigid=True"), ({"dynamic_viscosity": 0.0}, "dynamic_viscosity"),
    ({"compressibility": "ideal"}, "compressibility"), ({"node_count": 50}, "node_count"), ({"node_count": 800.0}, "node_count"),
    ({"inlet_length": 1e-6}, "inlet_length"), ({"rigid": "yes"}, "rigid"),
])
def test_e12_refusals(changes, words):
    with pytest.raises(ValueError, match=words):
        plain(**changes)()


def test_e12_refusals_of_the_oil():
    with pytest.raises(ValueError, match="6.31e-5"):
        ehl.RoelandsViscosity(dynamic_viscosity=6e-5, pressure_viscosity_coefficient=2e-8)
    with pytest.raises(ValueError, match="pressure_viscosity_coefficient"):
        ehl.BarusViscosity(dynamic_viscosity=0.04, pressure_viscosity_coefficient=-1.0)
    with pytest.raises(TypeError):
        plain(force_per_depth="5e4 N/m")()



def test_a_matrix_that_is_not_finite_is_a_failed_step(monkeypatch):
    """The slopes of the flow overflow while the flow does not: Newton's method stops before the matrix is factored."""
    flow = ehl._Contact.flow

    def spoiled(self, *given):
        out = flow(self, *given)
        if len(out) > 2:
            out[2][np.triu_indices_from(out[2], 3)] = np.nan
        return out
    monkeypatch.setattr(ehl._Contact, "flow", spoiled)
    monkeypatch.setattr(np.linalg, "solve", lambda *given: pytest.fail("factored"))
    with pytest.raises(ehl.ElastohydrodynamicConvergenceError):
        contact.__wrapped__(20, 5, nodes=100)


def test_e12_no_unfinished_film_is_returned():
    """Beyond the limit of a constant density the call raises, says how far it came, and hands out no pressure."""
    with pytest.raises(ehl.ElastohydrodynamicConvergenceError) as stopped:
        plain(compressibility="none", node_count=100)()
    assert "of the central pressure" in str(stopped.value) or "pressure-viscosity coefficient" in str(stopped.value)
    assert not vars(stopped.value) and stopped.value.args == (str(stopped.value),)
