"""galerkin.level_set: two-phase flow with surface tension (the checks registered before the code that are met here,
and regression pins of the coupled path).

L6 both phases at rest without surface tension stay exactly at rest; L11 determinism in one process and in a fresh
process; L12 refusals. The coupled path (advection, redistancing with area correction, variable density and
viscosity, surface tension, gravity, free slip) is pinned on a coarse rising-bubble run (Hysing et al. 2009 test
case 1 on a 20 x 40 crossed mesh to t = 0.05) and on the static bubble at n = 20: these pins are the code's own
values measured when it was written, with a stated tolerance; they are regression checks, not validation (the
judged benchmark runs are in the lab study, see the docs).
"""
import inspect
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import level_set_cases as c
from galerkin import level_set as ls

# measured with this code (see the docs); relative tolerance 1e-8. The values of "geometric" are those of the default until
# 2026-12-27, when the default became "interface_preserving", which does not move the interface
STATIC_BUBBLE_N20 = {"geometric": {"jump": 4.036611743286292, "max_speed": 0.16650736087028564},
                     "interface_preserving": {"jump": 4.034045463918258, "max_speed": 0.1468388092910395}}
HYSING_N20_T005 = {"geometric": {"centroid_y": 0.500662393770081, "rise_velocity": 0.024668146405852444,
                                 "circularity": 0.9997011418829943, "area": 0.196153399978997},
                   "interface_preserving": {"centroid_y": 0.5006405472620757, "rise_velocity": 0.02466336376369928,
                                            "circularity": 0.9997733080653309, "area": 0.196153399978997}}
PIN = 1e-8


def test_l6_rest_stays_rest():
    mesh, r = c.static_bubble(20, steps=3, sigma=0.0)
    assert not np.any(r.velocity) and not np.any(r.pressure)


def test_the_default_is_the_one_that_keeps_the_interface():
    """advect_level_set and redistance_level_set keep "geometric"."""
    default = {f: inspect.signature(getattr(ls, f)).parameters["redistancing"].default
               for f in ("solve_two_phase_flow", "advect_level_set", "redistance_level_set")}
    assert default == {"solve_two_phase_flow": "interface_preserving", "advect_level_set": "geometric", "redistance_level_set": "geometric"}


def test_geometric_redistancing_is_the_former_default_bit_for_bit(monkeypatch):
    """Every value the signed distance to the contour, written out here as the default did it until 2026-12-27."""
    def former(space, phi, method):
        distance = ls._distance(space.coords, space.segments(phi))
        return np.where(phi < 0, -distance, distance)
    _, named = c.static_bubble(16, steps=2, redistancing="geometric")
    monkeypatch.setattr(ls, "_redistance", former)
    _, before = c.static_bubble(16, steps=2)
    for name in ("velocity", "pressure", "level_set", "area", "centroid", "mean_velocity", "circularity"):
        assert np.array_equal(getattr(named, name), getattr(before, name)), name


@pytest.mark.parametrize("redistancing", ["geometric", None])
def test_static_bubble_regression_pin(redistancing):
    mesh, r = c.static_bubble(20, **({} if redistancing is None else {"redistancing": redistancing}))
    pin = STATIC_BUBBLE_N20[redistancing or "interface_preserving"]
    jump = c.pressure_jump(mesh, r)
    speed = float(np.abs(r.velocity[-1]).max())
    assert jump == pytest.approx(pin["jump"], rel=PIN)
    assert speed == pytest.approx(pin["max_speed"], rel=PIN)


@pytest.mark.parametrize("redistancing", ["geometric", None])
def test_rising_bubble_regression_pin(redistancing):
    mesh, r = c.hysing(20, 0.05, **({} if redistancing is None else {"redistancing": redistancing}))
    got = {"centroid_y": r.centroid[-1, 1], "rise_velocity": r.mean_velocity[-1, 1],
           "circularity": r.circularity[-1], "area": r.area[-1]}
    for key, value in HYSING_N20_T005[redistancing or "interface_preserving"].items():
        assert got[key] == pytest.approx(value, rel=PIN), key
    assert max(r.newton_residuals) <= 1e-10


def _bubble_bytes():
    mesh, r = c.static_bubble(20, steps=3)
    arrays = [r.time, r.velocity, r.pressure, r.level_set, r.area, r.centroid, r.mean_velocity, r.circularity]
    return b"".join(np.ascontiguousarray(a).tobytes() for a in arrays)


def test_l11_determinism_in_process_and_fresh_process():
    first = _bubble_bytes()
    assert first == _bubble_bytes()
    here = Path(__file__).resolve().parent
    code = ("import sys; sys.path.insert(0, %r); import test_level_set_flow as t; "
            "sys.stdout.buffer.write(t._bubble_bytes())" % str(here))
    assert subprocess.run([sys.executable, "-c", code], capture_output=True, check=True).stdout == first


def _flow(**changes):
    mesh = c.crossed_mesh(20, 20)
    walls = {tag: (0.0, 0.0) for tag in ("left", "right", "bottom", "top")}
    kwargs = dict(time=[0.0, 0.01], initial_level_set=c.circle(0.5, 0.5, 0.25), mass_density=(1.0, 1.0),
                  dynamic_viscosity=(0.1, 0.1), surface_tension=1.0, prescribed_velocity=walls)
    kwargs.update(changes)
    return mesh, kwargs


@pytest.mark.parametrize("changes, match", [
    (dict(mass_density=1.0), "must be a pair"),
    (dict(mass_density=(1.0, 0.0)), "mass_density"),
    (dict(dynamic_viscosity=(-1.0, 1.0)), "dynamic_viscosity"),
    (dict(surface_tension=-1.0), "surface_tension"),
    (dict(gravitational_acceleration=(0.0, 0.0, -9.8)), "two finite real components"),
    (dict(slip_walls="left"), "list of boundary tags"),
    (dict(slip_walls=["nowhere"]), "not a tag"),
    (dict(initial_velocity=np.zeros((3, 2))), "initial_velocity"),
    (dict(initial_level_set=lambda x, y: -1.0 + 0*x), "both phases"),
    (dict(time=[0.0, 0.01, 0.03]), "uniformly spaced"),
])
def test_l12_flow_refusals(changes, match):
    mesh, kwargs = _flow(**changes)
    with pytest.raises(ValueError, match=match):
        ls.solve_two_phase_flow(mesh, **kwargs)


def test_l12_mesh_and_wall_refusals():
    mesh, kwargs = _flow()
    with pytest.raises(ValueError, match="exceeds a tenth"):
        ls.solve_two_phase_flow(c.crossed_mesh(5, 5), **kwargs)
    slanted = c.crossed_mesh(20, 20)
    slanted.nodes[:, 0] += 0.1*slanted.nodes[:, 1]
    with pytest.raises(ValueError, match="parallel to the x or y axis"):
        ls.solve_two_phase_flow(slanted, **dict(kwargs, prescribed_velocity=None, slip_walls=["left"]))
    with pytest.raises(TypeError):
        ls.solve_two_phase_flow(mesh, **dict(kwargs, surface_tension="1"))
