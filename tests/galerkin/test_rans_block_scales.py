# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two RANS faults found by review (2026-12-23), with the cases that showed them.

1. The stopping test measured the momentum and continuity rows against one scale although their units differ: on
   the laminar air plate in mm-tonne-s the iteration ended after 3 steps with c_f(1 m) 34 times too large and no
   warning. Each block is now measured against its own largest term.
2. An outlet held only tangentially, (None, 0.0) on x = const, leaves the normal stress natural and so fixes the
   pressure, but a mean-zero gauge was added as if the domain were enclosed: the multiplier removed mass (a laminar
   channel carried 1.0 in and -0.15 out, wall shear 0.106 for Poiseuille's 0.3).
"""
import numpy as np
import pytest
from scipy.integrate import simpson

import rans_cases as rc
from galerkin import _rans_common
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.rans import solve_rans_spalart_allmaras_2d

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.rans.RansExperimentalWarning")

NU_AIR = 1.5e-5


def _laminar_plate(L=1.0, T=1.0, M=1.0):
    """The laminar air plate (rho 1.2, nu 1.5e-5, U = 1 m/s, nt = 0 at the inflow) on M1 in the units L, T, M."""
    base = rc.plate_mesh(1)
    mesh = Mesh(base.nodes * L, base.triangles, base.boundary, base.boundary_edges)
    nu, rho, U = NU_AIR * L * L / T, 1.2 * M / L ** 3, L / T
    r = solve_rans_spalart_allmaras_2d(
        mesh, mass_density=rho, dynamic_viscosity=rho * nu, wall_tags=("plate",),
        prescribed_velocity={"inflow": (U, 0.0), "symmetry": (None, 0.0)},
        prescribed_spalart_allmaras_working_variable={"inflow": 0.0}, initial_velocity=(U, 0.0),
        characteristic_velocity=U)
    x = r.wall_points["plate"][:, 0] / L
    return r.iteration_count, float(np.interp(1.0, x, r.skin_friction_coefficient["plate"])), r.velocity / U


@pytest.fixture(scope="module")
def si_plate():
    return _laminar_plate()


@pytest.mark.parametrize("units", [pytest.param((1e3, 1.0, 1e-3), id="mm-tonne-s"),
                                   pytest.param((1e3, 1.0, 1.0), id="mm-kg-s", marks=pytest.mark.slow)])
def test_laminar_plate_is_the_same_in_other_units(si_plate, units, record_property):
    steps, cf, velocity = _laminar_plate(*units)
    steps0, cf0, velocity0 = si_plate
    record_property("steps", (steps0, steps))
    record_property("cf", (cf0, cf))
    assert 0.9 * 2.5717e-3 < cf0 < 1.1 * 2.5717e-3           # Blasius 0.664 / sqrt(Re_x) at x = 1 m
    assert steps == steps0
    assert cf == pytest.approx(cf0, rel=1e-8)
    assert np.max(np.abs(velocity - velocity0)) <= 1e-8 * np.max(np.abs(velocity0))


def _channel(outlet):
    H, length, nu, mean = 1.0, 4.0, 0.05, 1.0
    mesh = rectangle_mesh(length, H, 32, 12)
    velocity = {"left": lambda x, y: np.stack([6 * mean * y * (H - y) / H ** 2, 0 * y], axis=-1)}
    if outlet is not None:
        velocity["right"] = outlet
    r = solve_rans_spalart_allmaras_2d(mesh, mass_density=1.0, dynamic_viscosity=nu, wall_tags=("bottom", "top"),
                                       prescribed_velocity=velocity,
                                       prescribed_spalart_allmaras_working_variable={"left": 0.0},
                                       initial_velocity=(mean, 0.0))
    ys = np.linspace(0.0, H, 201)
    flux = [float(simpson(r.evaluate(np.column_stack([np.full_like(ys, x), ys]))["velocity"][:, 0], x=ys))
            for x in (0.0, length / 2, length * (1 - 1e-12))]
    shear = float(np.interp(length / 2, r.wall_points["bottom"][:, 0], r.wall_shear_stress["bottom"]))
    return mesh, flux, shear, 6 * nu * mean / H


@pytest.mark.parametrize("outlet", [pytest.param((None, 0.0), id="tangential-only"),
                                    pytest.param(None, id="natural")])
def test_channel_outlet_keeps_the_mass_and_poiseuille_shear(outlet, record_property):
    mesh, flux, shear, poiseuille = _channel(outlet)
    record_property("flux", flux)
    record_property("shear", shear)
    assert flux == pytest.approx([1.0, 1.0, 1.0], rel=1e-6)     # fault detection: the fault lost 115 %
    assert shear == pytest.approx(poiseuille, rel=1e-6)


def test_an_outlet_held_only_tangentially_needs_no_gauge():
    mesh = rectangle_mesh(4.0, 1.0, 8, 4)

    def parabola(x, y):
        return np.stack([6 * y * (1 - y), 0 * y], axis=-1)

    def problem(right):
        return _rans_common.RansProblem(mesh, 1.0, 0.05, {"left": parabola, "right": right}, {"left": 0.0}, ("bottom", "top"),
                           None, None, None)
    assert problem(parabola).gauge          # enclosed: velocity held on every edge
    assert not problem((None, 0.0)).gauge   # the free u on x = 4 is the normal component: it fixes the pressure
    assert problem((0.0, None)).gauge       # the free v on x = 4 is tangential: it does not


# ----------------------------------------------------------------------------- the gauge's net flux and nearly
# axis-parallel edges (review of 2026-12-23): the gauge's multiplier took up a defect of the held boundary flux and
# removed mass silently, and an edge turned by 2e-9 counted as an outlet, which left the pressure undetermined

def _full(factor):
    return lambda x, y: np.stack([factor * 12 * y * (1 - y), 0 * y], axis=-1)        # 2.0 m^2/s on 0 < y < 1


def _half(factor):
    return lambda x, y: np.stack([factor * 1.5 * (1 - y ** 2), 0 * y], axis=-1)      # 1.0 m^2/s, wall at y = 1


def _solve_channel(velocity, walls, mesh=None):
    mesh = rectangle_mesh(8.0, 1.0, 32, 8) if mesh is None else mesh
    return solve_rans_spalart_allmaras_2d(mesh, mass_density=1.0, dynamic_viscosity=0.1, wall_tags=walls,
                                          prescribed_velocity=velocity,
                                          prescribed_spalart_allmaras_working_variable={"left": 0.0},
                                          initial_velocity=(1.0, 0.0))


@pytest.mark.parametrize("velocity,walls", [
    pytest.param({"left": _full(1.0), "right": (0.0, None)}, ("bottom", "top"), id="outlet-held-shut"),
    pytest.param({"left": _full(1.0), "right": _full(0.99)}, ("bottom", "top"), id="outlet-1-percent-short"),
    pytest.param({"left": _half(1.0), "right": _half(0.95), "bottom": (None, 0.0)}, ("top",),
                 id="half-channel-5-percent-short")])
def test_held_velocities_that_do_not_balance_are_refused_under_the_gauge(velocity, walls):
    with pytest.raises(ValueError, match="must carry zero net flux"):
        _solve_channel(velocity, walls)


def test_balanced_held_velocities_run_under_the_gauge():
    r = _solve_channel({"left": _full(1.0), "right": _full(1.0)}, ("bottom", "top"))
    shear = float(np.interp(4.0, r.wall_points["bottom"][:, 0], r.wall_shear_stress["bottom"]))
    assert shear == pytest.approx(0.1 * 12, rel=1e-6)                                # mu du/dy at the wall


def _turned_half_channel(theta):
    base = rectangle_mesh(8.0, 1.0, 32, 8)
    c, s = np.cos(theta), np.sin(theta)
    mesh = Mesh(np.asarray(base.nodes) @ np.array([[c, -s], [s, c]]).T, base.triangles, base.boundary,
                base.boundary_edges)

    def profile(x, y):                                       # along x, over the turned channel's width
        eta = np.clip(-x * s + y * c, 0.0, 1.0)
        u = np.where(np.abs(eta - 1) < 1e-9, 0.0, 1.5 * (1 - eta ** 2))
        return np.stack([u, 0 * u], axis=-1)
    return solve_rans_spalart_allmaras_2d(mesh, mass_density=1.0, dynamic_viscosity=0.05, wall_tags=("top",),
                                          prescribed_velocity={"left": profile, "right": profile, "bottom": (None, 0.0)},
                                          prescribed_spalart_allmaras_working_variable={"left": 0.0},
                                          initial_velocity=profile)


@pytest.mark.parametrize("theta", [pytest.param(1e-12, marks=pytest.mark.slow), 2e-9,
                                   pytest.param(1e-8, marks=pytest.mark.slow), 1e-6,
                                   pytest.param(1e-4, marks=pytest.mark.slow), 1e-3])
def test_a_slightly_turned_symmetry_line_keeps_the_gauge(theta, record_property):
    r = _turned_half_channel(theta)
    shear = np.asarray(r.wall_shear_stress["top"])
    record_property("shear", (float(shear.min()), float(shear.max())))
    assert np.all(np.abs(shear - 0.15) <= 3e-3 * 0.15)       # Poiseuille 2 mu U_max / H; the data are along x
    assert float(np.max(np.abs(r.pressure))) < 1.0


def test_a_symmetry_line_turned_beyond_the_tangential_bound_is_refused():
    with pytest.raises(ValueError, match="neither tangential"):
        _turned_half_channel(1e-2)


def _mixed_mesh(n_left=8, n_right=12, length=4.0, columns=9):
    """A channel mesh with 8 edges on the inlet and 12 on the outlet (Delaunay of graded columns)."""
    from scipy.spatial import Delaunay
    pts = []
    for i, x in enumerate(np.linspace(0, length, columns)):
        n = int(round(n_left + (n_right - n_left) * i / (columns - 1)))
        pts += [(x, y) for y in np.linspace(0, 1, n + 1)]
    pts = np.array(pts)

    def ccw(t):
        d1, d2 = pts[t[1]] - pts[t[0]], pts[t[2]] - pts[t[0]]
        return d1[0] * d2[1] - d1[1] * d2[0] > 0
    tri = np.array([t if ccw(t) else t[[0, 2, 1]] for t in Delaunay(pts).simplices])

    def side(mask, key):
        ids = np.flatnonzero(mask)
        ids = ids[np.argsort(pts[ids, key])]
        return np.stack([ids[:-1], ids[1:]], axis=1)
    edges = {"left": side(np.isclose(pts[:, 0], 0), 1), "right": side(np.isclose(pts[:, 0], length), 1),
             "bottom": side(np.isclose(pts[:, 1], 0), 0), "top": side(np.isclose(pts[:, 1], 1), 0)}
    return Mesh(pts, tri, {k: np.unique(v) for k, v in edges.items()}, edges)


def _power(factor):
    return lambda x, y: np.stack([factor * (2 * np.minimum(np.clip(y, 0, 1), np.clip(1 - y, 0, 1))) ** (1 / 7),
                                  0 * y], axis=-1)


_YS = np.linspace(0.0, 1.0, 401)
_TABLE = (2 * np.minimum(_YS, 1 - _YS)) ** (1 / 7)


@pytest.mark.parametrize("profile", [pytest.param(_power(1.0), id="power-1/7"),
                                     pytest.param(lambda x, y: np.stack([np.interp(y, _YS, _TABLE), 0 * y], axis=-1),
                                                  id="table")])
def test_a_non_polynomial_profile_on_unequal_edges_is_not_refused(profile):
    # review of 2026-12-23: the same analytic profile at both ends with 8 and 12 edges carries the 5-point
    # quadrature's error (1e-4 of 1.75) and was refused; the tolerance is now the 5- and 3-point difference
    p = _rans_common.RansProblem(_mixed_mesh(), 1.0, 0.05, {"left": profile, "right": profile}, {"left": 0.0}, ("bottom", "top"),
                    None, None, None)
    net, absolute, rounding, quadrature = p.held_flux()
    assert p.gauge and 0 < abs(net) <= quadrature


def test_a_profile_one_percent_short_on_unequal_edges_is_still_refused():
    p = _rans_common.RansProblem(_mixed_mesh(), 1.0, 0.05, {"left": _power(1.0), "right": _power(0.99)}, {"left": 0.0},
                    ("bottom", "top"), None, None, None)
    net, absolute, rounding, quadrature = p.held_flux()
    assert abs(net) > 10 * max(quadrature, 1e-12 * absolute, rounding)
