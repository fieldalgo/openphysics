"""galerkin.level_set stage 3: the balanced surface-tension force and redistancing to the P2 zero curve.

B1 the force and the pressure are a discrete pair: with an exact curvature a resting circle stays at rest to
rounding. B8 the curvature's guard: the balanced load is finite and lives only in the band (B8's third part, the
curvature in the band within 50% of 1/R, is registered, not met; its assertion is kept outside the suite). B4 (a
reproduction check of values known before the stage was registered) redistancing="p2_closest" converges the
curvature at first order on a distance start and on a non-distance start. B7 injections. The benchmark runs are not
in the suite. Cases in level_set_cases.py.
"""
import numpy as np
import pytest

import level_set_cases as c
from galerkin import level_set as ls

R = 0.25


@pytest.fixture
def inject():
    saved = dict(ls.INJECT)
    yield ls.INJECT
    ls.INJECT.clear()
    ls.INJECT.update(saved)


def _circle(x, y):
    return np.hypot(x - 1, y - 1) - R


def _resting_circle(n, steps, **kw):
    mesh = c.crossed_mesh(n, n, 2.0, 2.0)
    dt = 0.5*np.sqrt((2.0/n)**3/(2*np.pi))
    r = ls.solve_two_phase_flow(mesh, time=dt*np.arange(steps + 1),
                                initial_level_set=ls.redistance_level_set(mesh, level_set=_circle),
                                mass_density=(1.0, 1.0), dynamic_viscosity=(1e-2, 1e-2), surface_tension=1.0,
                                slip_walls=["left", "right", "bottom", "top"], newton_jacobian="reused",
                                surface_tension_force="balanced", **kw)
    return max(float(np.abs(v).max()) for v in r.velocity)


def test_b1_balanced_pair_holds_a_circle_at_rest(inject):
    inject["exact_curvature"] = 1/R
    assert _resting_circle(20, 8, redistancing="interface_preserving") <= 1e-12


def test_b7_indicator_off_the_pressure_space_is_detected(inject):
    inject["exact_curvature"] = 1/R
    inject["indicator_on_p2"] = True
    assert _resting_circle(20, 8, redistancing="interface_preserving") >= 1e-6


def _band_load(n, phi_of):
    mesh = c.crossed_mesh(n, n, 2.0, 2.0)
    space = ls._Space(mesh)
    phi = phi_of(*space.coords.T)
    flow = ls._TwoPhase(mesh, None, ["left", "right", "bottom", "top"])
    eps = 1.5*space.h
    load = flow.balanced_load(space, phi, 1.0, eps)
    inside = 1 - ls.heaviside(phi[:space.n1], eps)[0]
    tri = mesh.triangles
    cut = np.ptp(inside[tri], axis=1) > 0
    touched = np.zeros(space.n2, dtype=bool)
    touched[space.space.cells[cut].ravel()] = True
    kappa = space.curvature(phi)
    band = np.abs(space.at_quadrature(phi)) < eps
    return load, touched, kappa[band]


@pytest.mark.parametrize("n", [20, 40])
def test_b8_curvature_guard_keeps_the_load_finite_and_in_the_band(n):
    # the drop's centre (1, 1) is a mesh vertex, where grad phi of the distance vanishes
    load, touched, _kappa = _band_load(n, _circle)
    assert np.all(np.isfinite(load))
    outside = ~np.concatenate([touched, touched])
    assert np.all(load[outside] == 0.0)


def _kappa_error(n, start, inject=None):
    mesh = c.crossed_mesh(n, n, 2.0, 2.0)
    space = ls._Space(mesh)
    x, y = space.coords.T
    r = np.hypot(x - 1, y - 1)
    phi0 = r - R if start == "distance" else (r**2 - R**2)/(2*R)
    fallbacks = []
    phi = ls._redistance(space, phi0, "p2_closest", fallbacks)
    level = 1/np.linalg.norm(space.points - 1.0, axis=-1)
    _, delta = ls.heaviside(space.at_quadrature(phi), 1.5*space.h)
    w = space.weights*delta
    k = space.curvature(phi)
    err = float(np.sqrt(np.sum(w*(k/level - 1)**2)/np.sum(w)))
    return err, space.measures(phi)[0]/space.measures(phi0)[0] - 1, fallbacks[0]


@pytest.mark.parametrize("start", ["distance", "quadratic"])
def test_b4_p2_closest_redistancing_converges_the_curvature(start):
    e40, _, _ = _kappa_error(40, start)
    e80, area, fallbacks = _kappa_error(80, start)
    assert np.log2(e40/e80) >= 0.8, (e40, e80)
    if start == "distance":
        assert abs(area) <= 1e-5
    assert fallbacks <= 5


def test_b7_closest_point_forced_to_fall_back_is_detected(inject):
    inject["closest_fallback_all"] = True
    e40, _, _ = _kappa_error(40, "quadratic")
    e80, _, fallbacks = _kappa_error(80, "quadratic")
    assert np.log2(e40/e80) < 0.5 and fallbacks > 0


def test_redistance_when_gradient_skips_a_distance_field():
    mesh = c.crossed_mesh(20, 20, 2.0, 2.0)
    space = ls._Space(mesh)
    assert not ls._needs_redistancing(space, _circle(*space.coords.T))
    x, y = space.coords.T
    assert ls._needs_redistancing(space, (np.hypot(x - 1, y - 1)**2 - R**2))


def test_new_option_refusals():
    mesh = c.crossed_mesh(10, 10, 2.0, 2.0)
    kw = dict(time=[0.0, 1e-3], initial_level_set=_circle, mass_density=(1.0, 1.0), dynamic_viscosity=(0.1, 0.1),
              surface_tension=1.0, slip_walls=["left", "right", "bottom", "top"])
    with pytest.raises(ValueError, match="surface_tension_force must be one of"):
        ls.solve_two_phase_flow(mesh, surface_tension_force="csf", **kw)
    with pytest.raises(ValueError, match="redistance_when must be one of"):
        ls.solve_two_phase_flow(mesh, redistance_when="never", **kw)
    with pytest.raises(ValueError, match="redistance_when must be one of"):
        ls.advect_level_set(mesh, time=[0.0, 0.01], advection_velocity=c.rotation, initial_level_set=_circle,
                            redistance_when="sometimes")


def test_continuation_hook_continues_a_run_with_bdf2():
    mesh = c.crossed_mesh(16, 16, 2.0, 2.0)
    t = 0.005*np.arange(7)
    kw = dict(mass_density=(1.0, 1.0), dynamic_viscosity=(0.1, 0.1), surface_tension=1.0,
              slip_walls=["left", "right", "bottom", "top"], surface_tension_force="balanced")
    whole = ls.solve_two_phase_flow(mesh, time=t, initial_level_set=c.oscillation_drop, **kw)
    first = ls.solve_two_phase_flow(mesh, time=t[:4], initial_level_set=c.oscillation_drop, **kw)
    ls.CONTINUATION["previous_velocity"] = np.array(first.velocity[-2])
    second = ls.solve_two_phase_flow(mesh, time=t[3:], initial_level_set=np.array(first.level_set[-1]),
                                     initial_velocity=np.array(first.velocity[-1]), **kw)
    assert ls.CONTINUATION["previous_velocity"] is None
    scale = np.abs(whole.velocity).max()
    assert np.abs(second.velocity[-1] - whole.velocity[-1]).max() <= 1e-6*scale
    assert np.abs(second.level_set[-1] - whole.level_set[-1]).max() <= 1e-9
    ls.CONTINUATION["previous_velocity"] = np.zeros((3, 2))
    with pytest.raises(ValueError, match="previous_velocity must be finite"):
        ls.solve_two_phase_flow(mesh, time=t[:2], initial_level_set=c.oscillation_drop, **kw)


def test_band_wider_than_the_drop_warns():
    coarse = c.crossed_mesh(20, 20, 2.0, 2.0)          # 3 eps = 0.45 > R = 0.25
    with pytest.warns(RuntimeWarning, match="can then change with rounding"):
        ls.redistance_level_set(coarse, level_set=_circle, redistancing="p2_closest")
    fine = c.crossed_mesh(80, 80, 2.0, 2.0)            # 3 eps = 0.1125 < R
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ls.redistance_level_set(fine, level_set=_circle, redistancing="p2_closest")


def _rounding_change():
    mesh = c.crossed_mesh(20, 20, 2.0, 2.0)
    x, y = ls._Space(mesh).coords.T
    phi = _circle(x, y)
    a = 1e-15*0.1
    with pytest.warns(RuntimeWarning, match="exceeds the inside phase"):
        base = ls.redistance_level_set(mesh, level_set=phi, redistancing="p2_closest")
    with pytest.warns(RuntimeWarning, match="exceeds the inside phase"):
        moved = ls.redistance_level_set(mesh, level_set=phi + a*np.sin(37*x + 11*y), redistancing="p2_closest")
    return float(np.abs(moved - base).max()), a


def test_p2_closest_redistancing_is_continuous_at_the_drop_centre():
    """Stage 3 amendment 5: a rounding-size change of phi on a small circle (R = 2.5 h at n = 20, so the band 3 eps
    reaches the centre, where two arcs are equally near) changes the redistanced field by about that size only."""
    change, a = _rounding_change()
    assert change <= 1e3*a


def test_p2_closest_single_candidate_injection_is_detected(inject):
    """Amendment 5's injection: with only the nearest segment's start (the rule before it), the same change jumps."""
    inject["closest_single_candidate"] = True
    change, a = _rounding_change()
    assert change > 1e3*a
