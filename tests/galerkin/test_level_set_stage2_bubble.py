"""galerkin.level_set stage 2, G1: semi-implicit surface tension keeps the static bubble at the step dt = 0.01,
where the explicit scheme is unstable (stage-1 L5), within the stage-1 L5 thresholds: jump error <= 2e-2 and
capillary number <= 5e-3 at n = 40 after 10 steps; the regression pin of the three new options
together; and the G11 (i) injection (a flipped semi-implicit sign), which runs the static bubble at dt = 0.05.
Cases in level_set_cases.py.
"""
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


def test_g1_static_bubble_at_the_unstable_explicit_step():
    mesh, r = c.static_bubble(40, steps=10, dt=0.01, surface_tension_scheme="semi_implicit")
    jump = abs(c.pressure_jump(mesh, r) - 4)/4
    capillary = float(np.abs(r.velocity[-1]).max())*0.1
    assert jump <= 2e-2 and capillary <= 5e-3, (jump, capillary)


# the code's own values when written (regression pins of the new options, not validation), relative tolerance 1e-8.
# Taken again on 2026-12-25: this circle passes through mesh nodes, where the sign of a rounding error decided which nodes
# redistancing kept. The same bubble in five units of length spread by 4.5e-6 (centroid), 3.6e-5 (velocity) and 3.6e-7
# (circularity) before, and by 6e-15 since. The values before: 0.5006403883935885, 0.024664337272824955, 0.9997737794996746
STAGE2_PIN = {"centroid_y": 0.5006405470830414, "rise_velocity": 0.024663299594179074,
              "circularity": 0.9997733086438104, "area": 0.196153399978997}


def test_new_options_regression_pin():
    mesh, r = c.hysing(20, 0.05, surface_tension_scheme="semi_implicit", newton_jacobian="reused",
                       redistancing="interface_preserving")
    got = {"centroid_y": r.centroid[-1, 1], "rise_velocity": r.mean_velocity[-1, 1], "circularity": r.circularity[-1],
           "area": r.area[-1]}
    for key, value in STAGE2_PIN.items():
        assert got[key] == pytest.approx(value, rel=1e-8), key


@pytest.mark.slow
def test_g11_i_flipped_semi_implicit_term_is_detected(inject):
    inject["semi_implicit_sign"] = -1.0
    try:
        mesh, r = c.static_bubble(40, steps=100, dt=0.05, surface_tension_scheme="semi_implicit")
    except ls.TwoPhaseFlowConvergenceError:
        return
    capillary = np.array([float(np.abs(v).max()) for v in r.velocity[1:]])*0.1
    assert capillary.max() >= 10*5e-3 or not np.all(np.isfinite(capillary))
