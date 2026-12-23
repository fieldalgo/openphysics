"""galerkin.level_set: the explicit capillary time-step bound is enforced. A resting drop (exact speed 0) grows
spurious currents without bound above sqrt(rho_mean h^3 / (2 pi sigma)); such a fixed step is refused with the
bound in the message, unless capillary_time_step="warn", which runs it with a warning. semi_implicit always warns."""
import warnings

import numpy as np
import pytest

import level_set_cases as c
from galerkin import level_set as ls

N = 20
BOUND = np.sqrt(1.0*(1.0/N)**3/(2*np.pi*1.0))      # rho_mean = 1, h = 1/20, sigma = 1


def _drop(factor, steps=3, **kw):
    mesh = c.crossed_mesh(N, N)
    walls = {tag: (0.0, 0.0) for tag in ("left", "right", "bottom", "top")}
    return ls.solve_two_phase_flow(mesh, time=factor*BOUND*np.arange(steps + 1),
                                   initial_level_set=c.circle(0.5, 0.5, 0.25), mass_density=(1.0, 1.0),
                                   dynamic_viscosity=(0.1, 0.1), surface_tension=1.0, prescribed_velocity=walls, **kw)


def test_a_step_above_the_capillary_bound_is_refused_with_the_bound():
    with pytest.raises(ValueError, match=f"at most {BOUND:.4g} s"):
        _drop(2.0)


def test_the_override_warns_and_runs():
    with pytest.warns(RuntimeWarning, match="exceeds the explicit capillary bound"):
        r = _drop(2.0, capillary_time_step="warn")
    assert np.all(np.isfinite(r.velocity))


def test_a_step_below_the_bound_runs_silently():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _drop(0.5)


def test_semi_implicit_above_the_bound_warns_instead():
    with pytest.warns(RuntimeWarning, match="delays that growth"):
        _drop(2.0, steps=2, surface_tension_scheme="semi_implicit")


def test_capillary_time_step_refusal():
    with pytest.raises(ValueError, match="capillary_time_step must be one of"):
        _drop(0.5, steps=1, capillary_time_step="ignore")
