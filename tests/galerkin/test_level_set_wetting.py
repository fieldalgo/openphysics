"""galerkin.level_set: Navier slip on walls, Marangoni flow with a prescribed temperature and the static contact
angle (the wetting and Marangoni registration's W-b gates; the M-a and W-a gates run in the lab study).

WB0 a huge slip length gives the free-slip wall; WB1 two-fluid Couette with Navier slip on both walls holds the
linear closed form; N2 a zero temperature derivative changes nothing; WB-I injections (the slip coefficient doubled,
the slip term on the normal component). The split Marangoni load adds no net force. Refusals. The benchmark runs are
not in the suite. Cases in level_set_cases.py.
"""
import warnings

import numpy as np
import pytest

import level_set_cases as c
from galerkin import level_set as ls

NEW = dict(surface_tension_force="balanced", redistancing="p2_closest", newton_jacobian="reused")


@pytest.fixture
def inject():
    saved = dict(ls.INJECT)
    yield ls.INJECT
    ls.INJECT.clear()
    ls.INJECT.update(saved)


def _couette(n, slip, steps=20, **kw):
    """WB1's channel [0, 2] x [0, 1]: two identical fluids, sigma = 0, a vertical interface, walls at -1 and +1."""
    mesh = c.crossed_mesh(2*n, n, 2.0, 1.0)

    def profile(x, y):
        return np.stack([2*(y - 0.5)/(1 + 2*slip), 0*x], axis=-1)
    r = ls.solve_two_phase_flow(mesh, time=0.01*np.arange(steps + 1), initial_level_set=lambda x, y: x - 1.0,
                                mass_density=(1.0, 1.0), dynamic_viscosity=(1.0, 1.0), surface_tension=0.0,
                                prescribed_velocity={"left": profile, "right": profile}, slip_walls=["bottom", "top"],
                                navier_slip={"bottom": slip, "top": slip}, wall_velocity={"bottom": -1.0, "top": 1.0},
                                initial_velocity=profile, **NEW, **kw)
    exact = profile(*ls._Space(mesh).coords.T)
    return float(np.abs(r.velocity[-1] - exact).max())


@pytest.mark.parametrize("n", [16, pytest.param(32, marks=pytest.mark.slow)])
def test_wb1_navier_slip_couette_holds_the_linear_profile(n):
    assert _couette(n, 0.1) <= 1e-10


@pytest.mark.parametrize("name, value", [("slip_coefficient_scale", 2.0), ("slip_on_normal", True)])
def test_wb_injections_are_detected(inject, name, value):
    inject[name] = value
    assert _couette(16, 0.1, steps=3) >= 1e-3                           # 7e-2 and 0.30 after 3 steps


def _resting(n, steps=5, **kw):
    mesh = c.crossed_mesh(n, n, 2.0, 2.0)
    dt = 0.5*np.sqrt((2.0/n)**3/(2*np.pi))
    return ls.solve_two_phase_flow(mesh, time=dt*np.arange(steps + 1),
                                   initial_level_set=lambda x, y: np.hypot(x - 1, y - 1) - 0.25,
                                   mass_density=(1.0, 1.0), dynamic_viscosity=(1e-2, 1e-2), surface_tension=1.0,
                                   slip_walls=["left", "right", "bottom", "top"], **NEW, **kw)


def test_wb0_huge_slip_length_is_the_free_slip_wall():
    free = _resting(20)
    slipping = _resting(20, navier_slip={tag: 1e12 for tag in ("left", "right", "bottom", "top")})
    scale = np.abs(free.velocity).max()
    assert np.abs(slipping.velocity - free.velocity).max() <= 1e-9*scale


def test_n2_zero_temperature_derivative_changes_nothing():
    plain = _resting(20, steps=2)
    marangoni = _resting(20, steps=2, surface_tension_temperature_derivative=0.0, reference_temperature=300.0,
                         temperature=lambda x, y, t: 300.0 + x)
    assert np.array_equal(plain.velocity, marangoni.velocity)
    assert np.array_equal(plain.level_set, marangoni.level_set)


def test_split_marangoni_load_adds_no_net_force():
    mesh = c.crossed_mesh(48, 24, 2.0, 1.0)
    space = ls._Space(mesh)
    phi = space.coords[:, 1] - 0.4
    flow = ls._TwoPhase(mesh, {"bottom": (0.0, 0.0), "top": (0.0, 0.0)}, ["left", "right"])
    eps = 1.5*space.h
    delta = ls.heaviside(space.at_quadrature(phi), eps)[1]
    g = space.gradient_at_quadrature(phi)
    normal = g/np.linalg.norm(g, axis=2)[..., None]
    sigma_q = 0.5 - 0.06*space.points[..., 0]
    load, sigma_bar = flow.marangoni_load(space, phi, sigma_q, eps, delta, normal)
    varying = load - flow.balanced_load(space, phi, sigma_bar, eps)
    assert abs(varying[:space.n2].sum()) <= 1e-14 and abs(varying[space.n2:].sum()) <= 1e-14
    assert np.abs(varying).sum() > 1e-3


def test_wetting_and_marangoni_refusals():
    mesh = c.crossed_mesh(20, 20, 2.0, 2.0)
    kw = dict(time=[0.0, 1e-3], initial_level_set=lambda x, y: np.hypot(x - 1, y - 1) - 0.25,
              mass_density=(1.0, 1.0), dynamic_viscosity=(0.1, 0.1), surface_tension=1.0,
              slip_walls=["left", "right", "bottom", "top"])
    cases = [
        (dict(navier_slip={"bottom": 0.1}), "need surface_tension_force"),
        (dict(navier_slip={"bottom": 0.0}, **NEW), "navier_slip\\['bottom'\\] must be"),
        (dict(navier_slip={"inlet": 0.1}, **NEW), "must be a slip_walls tag"),
        (dict(wall_velocity={"bottom": 1.0}, **NEW), "wall_velocity needs navier_slip"),
        (dict(navier_slip={"bottom": 0.1}, wall_velocity={"top": 1.0}, **NEW), "needs a navier_slip length"),
        (dict(surface_tension_temperature_derivative=-1e-3, **NEW), "go together"),
        (dict(surface_tension_temperature_derivative=-1e-3, reference_temperature=300.0, temperature=300.0, **NEW),
         "temperature must be a callback"),
        (dict(surface_tension_temperature_derivative=-10.0, reference_temperature=300.0,
              temperature=lambda x, y, t: 300.0 + x, **NEW), "sigma\\(T\\) is <= 0"),
        # review: a number, a wrong shape or a NaN from the callback named the temperature only indirectly
        (dict(surface_tension_temperature_derivative=-1e-3, reference_temperature=300.0,
              temperature=lambda x, y, t: 300.0, **NEW), "shaped like x"),
        (dict(surface_tension_temperature_derivative=-1e-3, reference_temperature=300.0,
              temperature=lambda x, y, t: 300.0 + x[:, :1], **NEW), "shaped like x"),
        (dict(surface_tension_temperature_derivative=-1e-3, reference_temperature=300.0,
              temperature=lambda x, y, t: np.where(x > 1, np.nan, 300.0), **NEW), "not finite"),
        (dict(surface_tension_temperature_derivative=-1e-3, reference_temperature=300.0,
              temperature=lambda x, y, t: np.full(x.shape, "hot"), **NEW), "real numbers in K"),
        (dict(contact_angle={"bottom": 1.0}), "need surface_tension_force"),
        (dict(contact_angle={"inlet": 1.0}, **NEW), "must be a slip_walls tag"),
        (dict(contact_angle={"bottom": 60.0}, **NEW), "looks like degrees"),
        (dict(contact_angle={"bottom": 0.0}, **NEW), "must be in radians"),
        (dict(contact_angle={"bottom": 1.0}, surface_tension_temperature_derivative=-1e-3, reference_temperature=300.0,
              temperature=lambda x, y, t: 300.0 + x, **NEW), "not combined"),
    ]
    for changes, match in cases:
        with pytest.raises(ValueError, match=match):
            ls.solve_two_phase_flow(mesh, **dict(kw, **changes))


def test_short_slip_length_warns():
    mesh = c.crossed_mesh(20, 20, 2.0, 2.0)
    with pytest.warns(RuntimeWarning, match="not resolved by the mesh"):
        ls.solve_two_phase_flow(mesh, time=[0.0, 1e-3], initial_level_set=lambda x, y: np.hypot(x - 1, y - 1) - 0.25,
                                mass_density=(1.0, 1.0), dynamic_viscosity=(0.1, 0.1), surface_tension=1.0,
                                slip_walls=["left", "right", "bottom", "top"], navier_slip={"bottom": 1e-4}, **NEW)


def _start_warnings(level_set, **kw):
    mesh = c.crossed_mesh(40, 20, 2.0, 1.0)
    dt = 0.5*np.sqrt(0.05**3/(2*np.pi))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ls.solve_two_phase_flow(mesh, time=dt*np.arange(2), initial_level_set=level_set, mass_density=(1.0, 1.0),
                                dynamic_viscosity=(0.1, 0.1), surface_tension=1.0,
                                slip_walls=["left", "right", "bottom", "top"], **NEW, **kw)
    return [str(w.message) for w in caught if "no contact_angle" in str(w.message)]


def test_wt1_a_contour_on_a_slip_wall_without_contact_angle_warns():
    """Review WT1: the angle at a slip wall without contact_angle is not prescribed (a 60 degree cap drifts)."""
    cap = lambda x, y: np.hypot(x - 1, y + 0.1) - 0.3                     # noqa: E731
    found = _start_warnings(cap)
    assert found == [ls.WALL_WITHOUT_ANGLE_WARNING.format(tags="'bottom'", time=0.0)]
    assert _start_warnings(lambda x, y: np.hypot(x - 1, y - 0.5) - 0.2) == []
    assert _start_warnings(cap, contact_angle={"bottom": np.pi/3}) == []


def test_wt6_a_drop_that_falls_onto_a_slip_wall_warns_at_its_first_contact():
    """Review WT6: a drop that reaches a slip wall without contact_angle during the run warns once, naming the time
    of the first contact (here the lowest point, 0.015 above the floor at the start, touches it near t = 0.15 s)."""
    mesh = c.crossed_mesh(16, 16, 1.0, 1.0)
    bound = np.sqrt(0.75*(1/16)**3/(2*np.pi))
    t = np.linspace(0.0, 0.2, int(np.ceil(0.2/(0.9*bound))) + 1)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = ls.solve_two_phase_flow(mesh, time=t, initial_level_set=lambda x, y: np.hypot(x - 0.5, y - 0.215) - 0.2,
                                    mass_density=(1.0, 0.5), dynamic_viscosity=(0.05, 0.05), surface_tension=1.0,
                                    gravitational_acceleration=(0.0, -20.0),
                                    slip_walls=["left", "right", "bottom", "top"])
    found = [str(w.message) for w in caught if "no contact_angle" in str(w.message)]
    assert len(found) == 1 and found[0].startswith("the zero contour meets the slip wall(s) 'bottom'")
    first = next(k for k in range(len(t)) if ls._TwoPhase.contour_meets(_flow_for(mesh), "bottom", r.level_set[k]))
    assert first > 0 and f"first at t = {t[first]:.6g} s" in found[0]


def _flow_for(mesh):
    return ls._TwoPhase(mesh, None, ["left", "right", "bottom", "top"])


def _wall_cap(theta0, theta_e, steps, **kw):
    """The review's case: crossed_mesh(32, 16, 2, 1), a circular cap of area 0.045 pi on the bottom wall started at
    theta0, contact_angle theta_e, navier_slip 0.1, dt = 0.45 sqrt(h^3 / 2 pi); the warnings' messages."""
    mesh = c.crossed_mesh(32, 16, 2.0, 1.0)
    t0 = np.radians(theta0)
    radius = np.sqrt(0.045*np.pi/(t0 - np.sin(t0)*np.cos(t0)))
    dt = 0.45*np.sqrt((1/16)**3/(2*np.pi))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ls.solve_two_phase_flow(mesh, time=dt*np.arange(steps + 1),
                                initial_level_set=lambda x, y: np.hypot(x - 1, y + radius*np.cos(t0)) - radius,
                                mass_density=(1.0, 1.0), dynamic_viscosity=(0.1, 0.1), surface_tension=1.0,
                                slip_walls=["left", "right", "bottom", "top"], navier_slip={"bottom": 0.1},
                                contact_angle={"bottom": np.radians(theta_e)}, **NEW, **kw)
    keys = ("contact_angle[", "sags", "went from", "broke up")
    return [str(w.message) for w in caught if any(k in str(w.message) for k in keys)]


def test_contact_angle_outside_the_confirmed_range_warns():
    """Review: drops moving to 45, 120 and 135 degrees broke up at the wall without a warning; 60-110 degrees held."""
    assert _wall_cap(90.0, 45.0, 1) == [ls.CONTACT_ANGLE_RANGE_WARNING.format(tag="bottom", degrees=45.0)]
    assert _wall_cap(75.0, 75.0, 1) == []


def test_a_sagging_curve_at_the_contact_wall_warns_once(monkeypatch):
    """The sag warning's path: 90 -> 120 degrees breaks up at step 11 (a third contact point); its near-wall sag passes
    0.02 h at step 5 (lab). The limit is lowered here to reach it in 6 steps. A cap held at 75 degrees gives no
    warning (test_contact_angle_outside_the_confirmed_range_warns)."""
    monkeypatch.setattr(ls, "CONTACT_SAG_LIMIT", 0.02)
    found = [m for m in _wall_cap(90.0, 120.0, 6) if "sags" in m]
    assert len(found) == 1 and "'bottom'" in found[0] and "t = 0.0140253 s" in found[0]


def test_a_break_at_the_contact_wall_warns_at_its_step():
    """More contact points than twice the inside regions touching the wall: 90 -> 128 degrees gets more than two
    contact points for one drop at step 9 (lab, B5), and the warning names that step's time; a 75 degree cap stays
    quiet (above)."""
    dt = 0.45*np.sqrt((1/16)**3/(2*np.pi))
    found = [m for m in _wall_cap(90.0, 128.0, 9) if m.startswith("the interface broke up")]
    assert len(found) == 1 and f"at t = {9*dt:.6g} s:" in found[0] and "for 1 inside region(s)" in found[0]


def test_drops_that_merge_on_the_contact_wall_warn_once():
    """Two 60 degree caps whose bases touch merge at step 2 (four contact points become two); from there
    the result is not confirmed (the review's merged caps broke up). A single cap gives no such warning (above)."""
    mesh = c.crossed_mesh(32, 16, 2.0, 1.0)
    dt = 0.45*np.sqrt((1/16)**3/(2*np.pi))
    R, yc = 0.3, -0.3*np.cos(np.radians(60.0))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ls.solve_two_phase_flow(mesh, time=dt*np.arange(4),
                                initial_level_set=lambda x, y: np.minimum(np.hypot(x - 0.74, y - yc),
                                                                          np.hypot(x - 1.26, y - yc)) - R,
                                mass_density=(1.0, 1.0), dynamic_viscosity=(0.1, 0.1), surface_tension=1.0,
                                slip_walls=["left", "right", "bottom", "top"], navier_slip={"bottom": 0.1},
                                contact_angle={"bottom": np.radians(60.0)}, **NEW)
    merged = [str(w.message) for w in caught if "went from" in str(w.message)]
    assert merged == [ls.CONTACT_MERGE_WARNING.format(tag="bottom", before=4, after=2, time=2*dt)]


def test_bubbles_of_the_outside_phase_on_the_contact_wall_do_not_warn_of_a_break():
    """Review: two bubbles of the outside phase on the wall give four contact points for one inside region (the
    liquid around them) from the start; that is the wall's baseline, and only more than it warns."""
    mesh = c.crossed_mesh(32, 16, 2.0, 1.0)
    dt = 0.45*np.sqrt((1/16)**3/(2*np.pi))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ls.solve_two_phase_flow(mesh, time=dt*np.arange(3),
                                initial_level_set=lambda x, y: 0.2 - np.minimum(np.hypot(x - 0.6, y),
                                                                                np.hypot(x - 1.4, y)),
                                mass_density=(1.0, 1.0), dynamic_viscosity=(0.1, 0.1), surface_tension=1.0,
                                slip_walls=["left", "right", "bottom", "top"], navier_slip={"bottom": 0.1},
                                contact_angle={"bottom": np.radians(90.0)}, **NEW)
    assert [str(w.message) for w in caught if str(w.message).startswith("the interface broke up")] == []


def test_the_break_baseline_falls_when_the_extra_contact_points_go(monkeypatch):
    """Review: two bubbles of the outside phase (two contact points no inside region accounts for) that merge and then
    break up at the wall were hidden by the start's baseline. Here the count of inside regions is set by hand on a
    75 degree cap with its two contact points: an excess of 2 at the start, 0 after one step, 2 again after two."""
    counts = iter([0, 1, 0, 0])
    monkeypatch.setattr(ls, "_wall_regions", lambda *_: next(counts))
    found = [m for m in _wall_cap(75.0, 75.0, 3) if m.startswith("the interface broke up")]
    dt = 0.45*np.sqrt((1/16)**3/(2*np.pi))
    assert found == [ls.CONTACT_BREAK_WARNING.format(tag="bottom", time=2*dt, points=2, regions=0)]
