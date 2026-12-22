"""galerkin.level_set stage 2: semi-implicit surface tension, interface-preserving redistancing and the reused Newton
Jacobian (the checks registered before the code that are met here; the long benchmark runs are not in the suite).

G1, the regression pin of the new options and G11 (i) are in test_level_set_stage2_bubble.py. G2 (the static bubble at
dt = 0.05, 100 steps) is registered, not met; its assertion is kept outside the suite. G5a the reused Jacobian
against the exact one (1e-8); G10 interface-preserving redistancing leaves the contour and the area unchanged; G11
(ii)-(iii) injections; G12 determinism, refusals and rest. Cases in level_set_cases.py.
"""
import functools
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import level_set_cases as c
from galerkin import level_set as ls


@pytest.fixture
def inject():
    saved = dict(ls.INJECT)
    yield ls.INJECT
    ls.INJECT.clear()
    ls.INJECT.update(saved)


@functools.lru_cache(maxsize=1)
def _exact():
    return c.hysing(20, 0.05, surface_tension_scheme="semi_implicit", newton_jacobian="exact")[1]


def _g5a():
    a = _exact()
    b = c.hysing(20, 0.05, surface_tension_scheme="semi_implicit", newton_jacobian="reused")[1]
    return max(float(np.abs(getattr(a, f) - getattr(b, f)).max()/np.abs(getattr(a, f)).max())
               for f in ("velocity", "pressure", "level_set", "area", "centroid", "mean_velocity", "circularity"))


def test_g5a_reused_jacobian_matches_the_exact_one():
    assert _g5a() <= 1e-8


def _identity(n, field):
    mesh = c.crossed_mesh(n, n)
    space = ls._Space(mesh)
    phi = field(*space.coords.T)
    new = ls.redistance_level_set(mesh, level_set=phi, redistancing="interface_preserving")
    s0, s1 = space.segments(phi), space.segments(new)
    change = float(np.abs(s1 - s0).max()) if s0.shape == s1.shape else np.inf
    return abs(space.measures(new)[0]/space.measures(phi)[0] - 1), change


def test_g10_interface_preserving_redistancing_keeps_the_contour():
    for n, field in ((32, c.d_field), (50, c.zalesak_exact)):
        area, segments = _identity(n, field)
        assert area <= 1e-13 and segments <= 1e-14, (n, area, segments)


def test_g11_ii_single_solve_is_detected(inject):
    inject["reused_single_solve"] = True
    assert _g5a() >= 1e-6


def test_g11_iii_geometric_redistancing_moves_the_contour(inject):
    inject["preserve_interface"] = False
    area, _segments = _identity(32, c.d_field)
    assert area >= 1e-6


def _bytes():
    mesh, r = c.static_bubble(20, steps=3, surface_tension_scheme="semi_implicit", newton_jacobian="reused",
                              redistancing="interface_preserving")
    return b"".join(np.ascontiguousarray(a).tobytes() for a in (r.velocity, r.pressure, r.level_set, r.area))


def test_g12_determinism():
    first = _bytes()
    assert first == _bytes()
    here = Path(__file__).resolve().parent
    code = ("import sys; sys.path.insert(0, %r); import test_level_set_stage2 as t; "
            "sys.stdout.buffer.write(t._bytes())" % str(here))
    assert subprocess.run([sys.executable, "-c", code], capture_output=True, check=True).stdout == first


def test_g12_rest_stays_rest_with_every_option():
    mesh, r = c.static_bubble(20, steps=3, sigma=0.0, surface_tension_scheme="semi_implicit", newton_jacobian="reused",
                              redistancing="interface_preserving")
    assert not np.any(r.velocity) and not np.any(r.pressure)


@pytest.mark.parametrize("changes, match", [
    (dict(surface_tension_scheme="implicit"), "surface_tension_scheme must be one of"),
    (dict(redistancing="fast_marching"), "redistancing must be one of"),
    (dict(newton_jacobian="frozen"), "newton_jacobian must be one of"),
    (dict(newton_jacobian=1), "newton_jacobian must be one of"),
])
def test_g12_option_refusals(changes, match):
    mesh = c.crossed_mesh(20, 20)
    walls = {tag: (0.0, 0.0) for tag in ("left", "right", "bottom", "top")}
    with pytest.raises(ValueError, match=match):
        ls.solve_two_phase_flow(mesh, time=[0.0, 0.01], initial_level_set=c.circle(0.5, 0.5, 0.25),
                                mass_density=(1.0, 1.0), dynamic_viscosity=(0.1, 0.1), surface_tension=1.0,
                                prescribed_velocity=walls, **changes)
    with pytest.raises(ValueError, match="redistancing must be one of"):
        ls.advect_level_set(mesh, time=[0.0, 0.01], advection_velocity=c.rotation,
                            initial_level_set=c.circle(0.5, 0.5, 0.25), redistancing="none")
