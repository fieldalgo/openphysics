# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.elastohydrodynamic.solve_point_contact against the criteria registered before it existed (P1 to P13;
docs/packages/galerkin/elastohydrodynamic.md). The criteria it does not meet are listed there; their numbers are held here by
test_the_registered_criteria_not_met. The quick tests of this file and of test_elastohydrodynamic.py take a minute together: a
case that repeats a stronger one, or that another quick test covers, is marked slow."""
import functools
import math
import warnings

import numpy as np
import pytest
from scipy import sparse
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import brentq

import ehl_point_residuals as residuals
from galerkin import elastohydrodynamic as ehl
from galerkin import thin_film
from thin_film_cases import grid

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.elastohydrodynamic.ElastohydrodynamicWarning",
                                        "ignore::galerkin.thin_film.ThinFilmWarning")

EP, RADIUS, ALPHA, MU = 2.2e11, 0.01, 2.2e-8, 0.04                                              # E' in Pa, Rx in m, alpha in 1/Pa, mu0 in Pa s


def inputs(m, l, d=1.0, law="roelands", *, alpha=ALPHA, mu=MU, modulus=EP, radius=RADIUS):
    """(arguments, the film of one Moes unit in m) of the contact (M, L) with D = Rx/Ry."""
    twice = ((l or 5) / (alpha * modulus)) ** 4                                                 # 2U
    speed, viscosity = 0.5 * twice * modulus * radius / mu, mu
    if l:
        viscosity = (ehl.RoelandsViscosity if law == "roelands" else ehl.BarusViscosity)(dynamic_viscosity=mu, pressure_viscosity_coefficient=alpha)
    return dict(reduced_radius=(radius, radius / d), force=m * modulus * radius**2 * twice**0.75, wall_velocity=(speed, speed), dynamic_viscosity=viscosity,
                youngs_modulus=(0.91 * modulus,) * 2, poisson_ratio=(0.3, 0.3),
                compressibility="none" if law == "barus" or not l else "dowson-higginson"), radius * math.sqrt(twice)


@functools.lru_cache(maxsize=None)
def contact(m, l, d=1.0, law="roelands", nodes=129, rigid=False, inlet=None):
    """(result, smallest and central film in Moes' units)."""
    data, unit = inputs(m, l, d, law)
    r = ehl.solve_point_contact(**data, node_count=nodes, rigid=rigid, inlet_length=inlet)
    return r, r.smallest_gap / unit, r.central_gap / unit


# -- the deflection ---------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("across", [1.0, 5.0])
def test_p1_hertz_pressure_flattens_the_contact(across):
    a, b, pressure, approach = ehl._hertz_ellipse(across, 1e-6, 1.0)
    counts, uneven = (16, 32, 64, 128), []
    for n in counts:
        x, y = np.arange(-n // 2 - 2, n // 2 + 3) * 2 * a / n, np.arange(n // 2 + 3) * 2 * b / n
        point = ehl._Point(x, y, across, 2 * pressure / math.pi, ehl._Oil(1.0, "none", 1.0))
        r = np.hypot(x[:, None] / a, y / b)
        film = point.film(np.sqrt(np.maximum(1 - r**2, 0)), 0.0)[r < 0.8] / approach
        uneven.append(np.ptp(film))
    assert uneven[2] <= 1e-2 and np.mean(film) == pytest.approx(1, abs=1e-3)
    assert -np.polyfit(np.log(counts), np.log(uneven), 1)[0] >= 1.1


def test_hertz_across_and_along_agree():
    a, b, pressure, approach = ehl._hertz_ellipse(4.0, 1e-6, 1.0)
    other = ehl._hertz_ellipse(0.25, 1e-6 / 16, 1.0)                                               # the same bodies seen from the other side, Rx four times
    np.testing.assert_allclose((other[1] * 4, other[0] * 4, other[2], other[3] * 4), (a, b, pressure, approach), rtol=1e-9)
    near, circle = ehl._hertz_ellipse(1 + 1e-6, 1e-6, 1.0), ehl._hertz_ellipse(1.0, 1e-6, 1.0)
    np.testing.assert_allclose(near, circle, rtol=1e-5)


@pytest.mark.parametrize("half", [True, False])
def test_p2_the_fourier_sum_is_the_direct_sum(half):
    rng = np.random.default_rng(5)
    x, y = np.linspace(-2, 1, 24), np.linspace(0, 1.5, 12) if half else np.linspace(-1.5, 1.5, 24)
    point = ehl._Point(x, y, 1.0, 1.0, ehl._Oil(1.0, "none", 1.0), half)
    p = rng.random(point.shape)
    whole = np.concatenate([p[:, :0:-1], p], axis=1) if half else p
    direct = residuals._summed(residuals.uniform_cells(*whole.shape, point.dx, point.dy), whole, np.ones(whole.shape, bool))
    np.testing.assert_allclose(point.bend(p), direct[:, -len(y):], rtol=1e-12)


# -- the film against the other engine of this project -----------------------------------------------------------------

def other_engine(r, border, speed, cells=(160, 80)):
    """(result, load) of galerkin.thin_film on the returned gap over half the rectangle, with the pressures ``border`` at its edges."""
    x, y = r.position_x, r.position_y
    gap, held = RectBivariateSpline(x, y, r.gap), RectBivariateSpline(x, y, border, kx=1, ky=1)
    mesh = grid(np.linspace(x[0], x[-1], cells[0] + 1), np.linspace(0, y[-1], cells[1] + 1))
    at = lambda p: held.ev(p[:, 0], p[:, 1])
    s = thin_film.solve_liquid_film(mesh, gap=lambda p: gap.ev(p[:, 0], p[:, 1]), dynamic_viscosity=MU, cavitation="reynolds", cavitation_pressure=0.0,
                                    prescribed_pressure={"left": at, "top": at, "right": 0.0}, wall_velocity={"lower": (speed, 0.0), "upper": (speed, 0.0)})
    area = 0.5 * (x[-1] - x[0]) * y[-1] / (cells[0] * cells[1])
    return s, 2 * area * float(np.sum(s.pressure[mesh.triangles].mean(axis=1)))


@pytest.mark.parametrize("d", [1.0, pytest.param(0.4, marks=pytest.mark.slow)])
@pytest.mark.parametrize("starved", [False, pytest.param(True, marks=pytest.mark.slow)])
def test_p3_rigid_bodies(d, starved):
    inlet = -2 * contact(20, 0, d, rigid=True)[0].position_x[0] if starved else None
    r = contact(20, 0, d, rigid=True, inlet=inlet)[0]
    assert (r.force_beyond_grid == 0) == starved
    assert other_engine(r, r.pressure, inputs(20, 0)[0]["wall_velocity"][0])[1] == pytest.approx(r.force - r.force_beyond_grid, rel=1e-2)


@pytest.mark.slow
@pytest.mark.parametrize("m", [20, 100])
def test_p4_elastic_bodies_with_constant_viscosity(m):
    r = contact(m, 0)[0]
    assert other_engine(r, r.pressure, inputs(m, 0)[0]["wall_velocity"][0])[1] == pytest.approx(r.force - r.force_beyond_grid, rel=2e-2)


@pytest.mark.slow
def test_p5_the_reduced_pressure_of_a_barus_oil():
    r = contact(30, 2, law="barus")[0]
    reduced = (1 - np.exp(-ALPHA * r.pressure)) / ALPHA
    s, load = other_engine(r, reduced, inputs(30, 2)[0]["wall_velocity"][0])
    cell = np.diff(r.position_x)[0] * np.diff(r.position_y)[0]
    assert s.pressure.max() == pytest.approx(reduced.max(), rel=2e-2)
    assert load == pytest.approx(cell * np.trapezoid(np.trapezoid(reduced)), rel=2e-2)


# -- published values -------------------------------------------------------------------------------------------------

KWEH = {"A": (0.0179, 1.48e-8, 1.268, 1.436), "B": (0.0024, 0.96e-8, 0.249, 0.288)}             # mu0, alpha; first-order limits of the four grids, um


@functools.lru_cache(maxsize=None)
def kweh(name, inlet=None):
    """(smallest, central film) over the limits of Nijenbanning, Venner and Moes's grids; ``inlet`` in half widths."""
    mu, alpha, smallest, central = KWEH[name]
    data = dict(reduced_radius=(0.01905, 0.1524), force=992.4, wall_velocity=(24.87, 24.87), youngs_modulus=(2.068e11,) * 2, poisson_ratio=(0.3, 0.3),
                dynamic_viscosity=ehl.BarusViscosity(dynamic_viscosity=mu, pressure_viscosity_coefficient=alpha), node_count=257)
    r = ehl.solve_point_contact(**data, inlet_length=None if inlet is None else inlet * 3.387324e-4)
    assert (r.load_parameter, r.material_parameter) == pytest.approx({"A": (221.56, 12.74), "B": (1000, 5)}[name], rel=1e-3)
    assert r.hertz_half_widths[0] == pytest.approx(3.387324e-4, rel=1e-5)
    return r.smallest_gap * 1e6 / smallest, r.central_gap * 1e6 / central


@pytest.mark.slow
def test_p6_the_elliptic_contact_b_of_nijenbanning_venner_and_moes():
    assert kweh("B") == pytest.approx((1, 1), abs=0.03)


@pytest.mark.slow
@pytest.mark.parametrize("name", KWEH)
def test_p6_on_the_domain_of_the_paper(name):
    """Found after the run of P6: their grid starts 2.5 half widths upstream, which starves case A."""
    assert kweh(name, 2.5) == pytest.approx((1, 1), abs=0.01)


CHEVALIER = {2: (1.35, 1.48, 1.80, 2.23), 5: (1.35, 1.57, 1.92, 2.42), 10: (1.35, 1.54, 1.87, 2.33)}


@pytest.mark.slow
@pytest.mark.parametrize("l", CHEVALIER)
def test_p7_central_over_smallest_film(l):
    got = [contact(m, l, nodes=257)[2] / contact(m, l, nodes=257)[1] for m in (10, 30, 100, 300)]
    np.testing.assert_allclose(got, CHEVALIER[l], rtol=0.05)


@pytest.mark.slow
def test_p7_with_constant_viscosity_cannot_be_decided():
    """The row L = 0, 1.26 at M = 10: with the density of the registration the ratio depends on the pressure, and so on a wall speed it left open."""
    ratios = {}
    for name, twice, density in (("stage 1", 1e-11, "dowson-higginson"), ("L = 2", (2 / (ALPHA * EP)) ** 4, "dowson-higginson"), ("no", 1e-11, "none")):
        speed = 0.5 * twice * EP * RADIUS / MU
        r = ehl.solve_point_contact(**{**inputs(10, 0)[0], "force": 10 * EP * RADIUS**2 * twice**0.75, "wall_velocity": (speed, speed),
                                       "compressibility": density}, node_count=257)
        ratios[name] = r.central_gap / r.smallest_gap / 1.26 - 1
    assert ratios == pytest.approx({"stage 1": 0.017, "L = 2": 0.058, "no": 0.078}, abs=0.003)


# -- the scheme -------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("d", [1.0, 0.3])
def test_p8_only_m_l_and_d_count(d):
    films = []
    for data in ({}, dict(alpha=1.2e-8, mu=0.09, modulus=1.1e11, radius=0.03)):
        arguments, unit = inputs(20, 2, d, "barus", **data)
        r = ehl.solve_point_contact(**arguments, node_count=33)
        films.append((r.smallest_gap / unit, r.central_gap / unit))
    np.testing.assert_allclose(*films, rtol=1e-8)


def limit(films):
    """(limit, order) of films on 33, 65, 129, 257 nodes by a fit."""
    from scipy.optimize import least_squares
    n = np.array([1.0, 2.0, 4.0, 8.0])
    fit = min((least_squares(lambda v: v[0] + v[1] * n ** -v[2] - films, (films[-1], films[0] - films[-1], q), x_scale=(1, 0.1, 1)) for q in (1, 2, 3)),
              key=lambda z: z.cost)
    return fit.x[0], fit.x[2]


@pytest.mark.slow
def test_p9_order_and_error_of_the_default_grid():
    smallest, central = np.array([contact(100, 5, nodes=n)[1:] for n in (33, 65, 129, 257)]).T
    end, order = limit(central)
    assert order >= 1.5 and central[2] == pytest.approx(end, rel=0.02)
    assert smallest[2] == pytest.approx(limit(smallest)[0], rel=0.02)


def test_p10_the_whole_rectangle_is_the_half(monkeypatch):
    calculate, seen = ehl._calculate_point, []
    monkeypatch.setattr(ehl, "_calculate_point", lambda *a, **k: seen.append(a) or calculate(*a, **k))
    ehl.solve_point_contact(**inputs(30, 5)[0], node_count=33)
    half, whole = calculate(*seen[0]), calculate(*seen[0], half=False)
    np.testing.assert_allclose(np.concatenate([half[1][:, :0:-1], half[1]], axis=1), whole[1], atol=1e-9 * half[1].max())


# -- P13: the returned solution against the equations -----------------------------------------------------------------

CASES = [(30, 2, 1.0), (100, 5, 1.0), (30, 10, 1.0), (100, 5, 0.2)]


@functools.lru_cache(maxsize=None)
def looked_at(case, nodes):
    """(film by uniform cells over the central film, film by bilinear pressure over the approach, flow left over)."""
    r, (data, _) = contact(*case, nodes=nodes)[0], inputs(*case)
    viscosity, density = residuals.oil("roelands", MU, ALPHA)
    uniform = residuals.film_error(r, data["reduced_radius"], EP, residuals.uniform_cells) / r.central_gap if nodes <= 65 else None
    bilinear = residuals.film_error(r, data["reduced_radius"], EP, residuals.bilinear_cells) / r.hertz_approach if nodes <= 129 else None
    return uniform, bilinear, residuals.flow_residual(r, viscosity, density, data["wall_velocity"][0], r.hertz_half_widths[0])[0]


def order(values, nodes):
    return -np.polyfit(np.log(nodes), np.log(values), 1)[0]


@pytest.mark.slow
@pytest.mark.parametrize("case", CASES)
def test_p13_the_film_is_that_of_the_pressure(case):
    assert looked_at(case, 65)[0] <= 1e-3
    assert order([looked_at(case, n)[1] for n in (33, 65)], (33, 65)) >= 1
    r = contact(*case, nodes=65)[0]
    assert r.pressure.min() == 0 and r.gap.min() > 0


@pytest.mark.slow
@pytest.mark.parametrize("case", CASES)
def test_p13_over_the_grids(case):
    assert order([looked_at(case, n)[1] for n in (33, 65, 129)], (33, 65, 129)) >= 1
    r, data = contact(*case)[0], inputs(*case)[0]
    assert residuals.simpson_force(r) + r.force_beyond_grid == pytest.approx(data["force"], rel=2e-3)


@pytest.mark.slow
def test_p13_the_flow_of_the_two_cases_that_meet_their_order():
    _, wanted = limit(np.array([contact(100, 5, nodes=n)[2] for n in (33, 65, 129, 257)]))
    for case in (CASES[0], CASES[3]):
        assert order([looked_at(case, n)[2] for n in (65, 129, 257)], (65, 129, 257)) >= 0.8 * wanted


@pytest.mark.slow
def test_the_registered_criteria_not_met():
    """Registered, not met; the numbers are held so that a change is seen."""
    assert kweh("A") == pytest.approx((1.049, 1.057), abs=0.005)                                      # P6: 3 %
    assert limit(np.array([contact(100, 5, nodes=n)[1] for n in (33, 65, 129, 257)]))[1] == pytest.approx(1.33, abs=0.1)      # P9: 1.5
    np.testing.assert_allclose([looked_at(c, 65)[1] for c in CASES], [1.35e-3, 1.77e-3, 5.79e-3, 1.53e-3], rtol=0.05)          # P13.1(b): 1e-3
    flow = [order([looked_at(c, n)[2] for n in (65, 129, 257)], (65, 129, 257)) for c in CASES[1:3]]
    np.testing.assert_allclose(flow, [1.46, 1.32], atol=0.1)                                          # P13.2: 0.8 of the scheme's 1.88


# -- warnings, refusals, the result -----------------------------------------------------------------------------------

def messages(**changes):
    data = {**inputs(30, 2)[0], "node_count": 33, **changes}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = ehl.solve_point_contact(**data)
    assert all(w.filename == __file__ for w in caught)
    return r, " | ".join(str(w.message) for w in caught)


def test_p11_each_warning_on_one_side_of_its_limit():
    r, text = messages()
    assert "starved" not in text and "z of the Roelands" not in text and "half width" not in text and r.validity["inlet_length_ratio"] is None
    assert "the grid ends" not in text and r.validity["edge_pressure_step"] < 2e-3
    assert ("sets the height" in r.statement) == (r.validity["spike_step"] > 0.5)
    a = r.hertz_half_widths[0]
    assert "starved" in messages(inlet_length=1.6 * a)[1] and "starved" not in messages(inlet_length=6 * a)[1]
    assert "z of the Roelands" in messages(dynamic_viscosity=ehl.RoelandsViscosity(dynamic_viscosity=0.001, pressure_viscosity_coefficient=2e-8),
                                            wall_velocity=(20.0, 20.0))[1]
    rubber = dict(youngs_modulus=(9.1e5,) * 2, wall_velocity=(1.0, 1.0), dynamic_viscosity=MU, force=0.15)
    soft = messages(**rubber)
    assert "half width" in soft[1] and soft[0].validity["contact_width_ratio"] > 0.1
    lost = messages(**{**inputs(1, 0)[0], "inlet_length": 40 * a})
    assert "too thin by about" in lost[1]


@pytest.mark.slow
def test_p11_a_thin_film_and_a_barus_oil_under_a_high_pressure():
    thin = messages(**{**inputs(1000, 5)[0], "node_count": 97})
    assert "may be several times this. Raise node_count; the next grid is 193" in thin[1] and thin[0].validity["grid_error"] > 0.03
    steep = messages(**{**inputs(30, 10)[0], "node_count": 65})
    assert steep[0].validity["spike_step"] > 0.5 and "sets the height of the pressure spike" in steep[0].statement and "spike" not in steep[1]
    barus = {**inputs(100, 10, law="barus")[0], "compressibility": "dowson-higginson"}
    assert "Barus law overstates" in messages(**barus)[1]


@pytest.mark.parametrize("changes, words", [
    ({"reduced_radius": 0.01}, "two radii"), ({"reduced_radius": (0.01, -0.02)}, "reduced_radius"), ({"force": 0.0}, "force"),
    ({"wall_velocity": (1.0, -1.0)}, "must not vanish"), ({"node_count": 64}, "odd"), ({"node_count": (129, 31)}, "at least 33"),
    ({"node_count": 65.0}, "whole numbers"), ({"inlet_length": 1e-6}, "inlet_length"), ({"youngs_modulus": None}, "poisson_ratio"),
    ({"compressibility": "water"}, "compressibility"), ({"rigid": 1}, "rigid"), ({"force": "3 N"}, "force")])
def test_p11_refusals(changes, words):
    with pytest.raises((ValueError, TypeError), match=words):
        ehl.solve_point_contact(**{**inputs(30, 2)[0], **changes})


def test_p11_no_unfinished_answer(monkeypatch):
    monkeypatch.setattr(ehl, "TIME_ITERATIONS", 2)
    monkeypatch.setattr(ehl, "TIME_STEPS", 2)
    with pytest.raises(ehl.ElastohydrodynamicConvergenceError, match="did not converge"):
        ehl.solve_point_contact(**inputs(30, 2)[0], node_count=65)


def on_the_last_grid(monkeypatch, name, change, count=33):
    """The method ``name`` of the grid with ``count`` nodes, wrapped by ``change(method, grid, *arguments)``."""
    method = getattr(ehl._Point, name)
    monkeypatch.setattr(ehl._Point, name, lambda self, *a: change(method, self, *a) if np.shape(a[0])[0] == count else method(self, *a))


def ripple(solve, grid, *a):
    p, *rest = solve(grid, *a)
    return np.maximum(p * (1 + 0.3 * (-1.0) ** np.add.outer(*map(np.arange, grid.shape))), 0), *rest


def thicker(solve, grid, *a):
    p, h0, *rest = solve(grid, *a)
    return p, h0 + 0.2 * grid.film(p, h0)[ehl._middle(grid)], *rest


@pytest.mark.parametrize("fault", [ripple, thicker, lambda solve, grid, p, h0, load, *a: solve(grid, p, h0, 0.8 * load, *a)],
                         ids=["a rippled pressure", "a thicker film", "a smaller load"])
def test_an_answer_that_breaks_the_equations_is_refused(monkeypatch, fault):
    """Faults that no warning told of once the pressure step had become a statement (amendment 7)."""
    on_the_last_grid(monkeypatch, "solve", fault)
    with pytest.raises(ehl.ElastohydrodynamicConvergenceError, match="unbalanced"):
        ehl.solve_point_contact(**inputs(30, 2)[0], node_count=33)


@pytest.mark.parametrize("force, speed, nodes", [
    pytest.param(2000, 1.05, 65, marks=pytest.mark.slow), pytest.param(300, 0.2, 65, marks=pytest.mark.slow),
    (50, 1.0, (129, 33)), (50, 1.0, (33, 129)), pytest.param(50, 1.0, 65, marks=pytest.mark.slow)])
def test_a_coarse_grid_in_either_direction_is_told(force, speed, nodes):
    """A review found films 28, 33 and 4 % too thin here without a warning: no grid coarser in both directions was solved."""
    oil = ehl.RoelandsViscosity(dynamic_viscosity=0.04, pressure_viscosity_coefficient=2.2e-8)
    with pytest.warns(ehl.ElastohydrodynamicWarning, match="[rR]aise node_count"):
        r = ehl.solve_point_contact(reduced_radius=(0.01, 0.01), force=force, wall_velocity=(speed, speed), dynamic_viscosity=oil,
                                    youngs_modulus=(2.1e11,) * 2, poisson_ratio=(0.3, 0.3), node_count=nodes)
    assert r.validity["grid_error"] is None or r.validity["grid_error"] > ehl.GRID_LIMIT


def test_a_film_of_molecules_warns_and_a_wrong_unit_is_named():
    def warned(solve, **data):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            r = solve(**data)
        return r.smallest_gap, any("no continuum" in str(w.message) for w in caught)
    data = dict(youngs_modulus=(2.1e11,) * 2, poisson_ratio=(0.3, 0.3), dynamic_viscosity=0.001)
    for speed, thin in ((1e-4, True), (1.0, False)):
        gap, told = warned(ehl.solve_line_contact, reduced_radius=0.01, force_per_depth=1e3, wall_velocity=(speed, speed), **data)
        assert told == thin == (gap < 1e-9), gap
    for law in (ehl.BarusViscosity, ehl.RoelandsViscosity):
        with pytest.raises(ValueError, match="1/GPa is 2.2e-8 1/Pa"):
            law(dynamic_viscosity=0.04, pressure_viscosity_coefficient=22)
    for solve, load in ((ehl.solve_line_contact, dict(reduced_radius=0.01, force_per_depth=1e3)),
                        (ehl.solve_point_contact, dict(reduced_radius=(0.01, 0.01), force=10.0))):
        with pytest.raises(ValueError, match="is 210 Pa, .* 210 GPa is 2.1e11 Pa"):
            solve(**load, **{**data, "youngs_modulus": (2.1e11, 210)}, wall_velocity=(1.0, 1.0))


def test_a_stop_names_both_grids(monkeypatch):
    """The first grid and the one fitted to its film can have as many nodes: "converged on 33 nodes and not on 33" said nothing."""
    monkeypatch.setattr(ehl._Point, "solve", lambda self, p, *a: None)
    with pytest.raises(ehl.ElastohydrodynamicConvergenceError, match="on 33 by 33 nodes and not on the next grid, 33 by 33 nodes fitted to the film"):
        ehl.solve_point_contact(**inputs(30, 2)[0], node_count=33)


def test_an_unconverged_answer_is_refused(monkeypatch):
    monkeypatch.setattr(ehl, "POINT_TOLERANCE", 1.0)
    with pytest.raises(ehl.ElastohydrodynamicConvergenceError, match="unbalanced"):
        ehl.solve_point_contact(**inputs(30, 2)[0], node_count=33)


@pytest.mark.parametrize("cut, nodes", [
    pytest.param(lambda x, y: (np.linspace(x[0], 0.7, len(x)), y), 33, id="outlet"),
    pytest.param(lambda x, y: (x, np.linspace(0, 0.7, len(y))), 65, id="side", marks=pytest.mark.slow)])
def test_a_grid_that_ends_inside_the_contact_warns(monkeypatch, cut, nodes):
    on_the_last_grid(monkeypatch, "__init__", lambda init, grid, x, y, *a: init(grid, *cut(x, y), *a), nodes)
    r, text = messages(node_count=nodes)
    assert "the grid ends inside the contact" in text and r.validity["edge_pressure_step"] > 0.1


#: contacts of the amended warning (amendment 6): Rx in m, Rx/Ry, Hertz pressure in Pa, speed in m/s, mu0 in Pa s, alpha in 1/Pa
THIN = (0.003, 1.0, 1.2e9, 0.05, 0.01, 1.5e-8)
USUAL = (0.01, 1.0, 1.2e9, 1.0, 0.04, 2.2e-8)


@pytest.mark.slow
@pytest.mark.parametrize("case, warned", [(THIN, True), (USUAL, False)])
def test_a_film_off_by_more_than_5_percent_warns(case, warned):
    """Amendment 6, two of its 134 contacts: against twice the nodes, the error of the film and whether it is told."""
    radius, d, pressure, speed, mu, alpha = case
    unit = ehl._hertz_ellipse(1 / d, 1e-6, 2.3e11)[2]
    data = dict(reduced_radius=(radius, radius / d), force=1e-6 * radius**2 * (pressure / unit) ** 3, wall_velocity=(speed, speed),
                youngs_modulus=(2.1e11,) * 2, poisson_ratio=(0.3, 0.3),
                dynamic_viscosity=ehl.RoelandsViscosity(dynamic_viscosity=mu, pressure_viscosity_coefficient=alpha))
    coarse, fine = (ehl.solve_point_contact(**data, node_count=n) for n in (129, 257))
    off = abs(coarse.smallest_gap / fine.smallest_gap - 1)
    assert (coarse.validity["grid_error"] > ehl.GRID_LIMIT) == warned == (off > 0.05), (off, coarse.validity["grid_error"])


#: Hamrock and Dowson, NASA TN "Part III", Tables V and VI: k, 1e6 W, 1e11 U, 1e6 smallest and central film over Rx, G = 4522
HAMROCK_DOWSON = {1: (1, 0.1106, 0.1683, 3.367, 6.860), 9: (6, 0.1106, 0.1683, 6.969, 8.657), 17: (6, 1.290, 0.1683, 5.657, 6.762),
                  18: (6, 0.7371, 0.08416, 3.926, 4.917), 31: (6, 0.7371, 5.050, 61.32, 71.25)}


@pytest.mark.slow
def test_five_of_the_tabulated_contacts_of_hamrock_and_dowson():
    """Reported, not judged: their grid was coarse and their own fit misses their values by up to 9.6 %."""
    modulus, radius, off = 2.28e11, 0.01111, {}
    for case, (k, w, u, smallest, central) in HAMROCK_DOWSON.items():
        across = 1.0 if k == 1 else brentq(lambda a: np.divide(*ehl._hertz_ellipse(a, 1e-6, 1.0)[1::-1]) - k, 1.001, 60)
        speed = u * 1e-11 * modulus * radius / MU
        r = ehl.solve_point_contact(
            reduced_radius=(radius, radius * across), force=w * 1e-6 * modulus * radius**2, wall_velocity=(speed, speed),
            dynamic_viscosity=ehl.RoelandsViscosity(dynamic_viscosity=MU, pressure_viscosity_coefficient=4522 / modulus),
            youngs_modulus=(0.91 * modulus,) * 2, poisson_ratio=(0.3, 0.3))
        off[case] = r.smallest_gap / radius * 1e6 / smallest - 1, r.central_gap / radius * 1e6 / central - 1
    assert max(abs(s) for s, _ in off.values()) < 0.12 and max(abs(c) for _, c in off.values()) < 0.20, off
    assert off[9] == pytest.approx((0.01, -0.02), abs=0.02)


def test_the_result_turned_round_and_its_friction():
    data = {**inputs(30, 2)[0], "node_count": 33}
    u = data["wall_velocity"][0]
    one = ehl.solve_point_contact(**{**data, "wall_velocity": (0.9 * u, 1.1 * u)})
    two = ehl.solve_point_contact(**{**data, "wall_velocity": (-0.9 * u, -1.1 * u)})
    np.testing.assert_allclose(two.pressure[::-1], one.pressure, rtol=1e-12)
    np.testing.assert_allclose(two.position_x[::-1], -one.position_x, rtol=1e-12)
    assert np.all(np.diff(two.position_x) > 0) and np.all(np.diff(two.position_y) > 0)
    friction = one.film_friction_force
    assert friction["lower"] > 0 > friction["upper"] and two.film_friction_force["lower"] == pytest.approx(-friction["lower"])
    # the pressure pushes the walls along x: int p dh/dx dA = -int h dp/dx dA, up to the oil at the border
    push = np.trapezoid(np.trapezoid(one.gap * np.gradient(one.pressure, one.position_x, axis=0), one.position_y), one.position_x)
    assert friction["lower"] + friction["upper"] == pytest.approx(-push, rel=0.05)
    assert one.film_fraction.max() == 1 and one.film_fraction[-1, 16] < 1
    assert set(one.UNITS) <= set(one.__dataclass_fields__) and not one.pressure.flags.writeable
    assert "smooth" in one.statement and one.force == pytest.approx(data["force"], rel=1e-9)


def test_a_matrix_that_is_not_finite_never_reaches_superlu(monkeypatch):
    """SuperLU may crash the process on NaN: Newton's method stops before that."""
    near = sparse.csr_matrix(np.array([[2.0, np.nan], [0.0, 1.0]]))
    monkeypatch.setattr(ehl, "splu", lambda a: pytest.fail("factored"))
    assert ehl._Point.linear(None, near, near, near, np.arange(2), np.ones(2), 0.0, np.ones(2)) is None
