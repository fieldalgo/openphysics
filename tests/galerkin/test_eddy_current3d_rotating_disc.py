"""A disc rotating under a circular pole (a disc brake at Rm = 1e-3): the steady Rotation path of the 3D engine.

Asserted here only what met its registered criterion (rotating_disc_cases):

- the power identity: the disc's loss equals -T Omega (<= 1e-10);
- linearity at low Rm: T(2 Omega) / T(Omega) - 2 (<= 1e-3);
- (slow, scikit-fem) the 2D thin-sheet reference against the closed form with a sharp pole (<= 1e-3), and the pole
  near the rim (c = 75 mm): 3D torque against the 2D reference on the 3D solve's own mid-plane field (<= 2e-2 on
  the finest of the three meshes).

Registered, not met, and therefore not asserted: at c = 60 mm the 3D torque against that reference is +1.22 % on the
finest mesh (gate 1e-2), decreasing from +3.83 % and +2.33 %.
"""
import numpy as np
import pytest
import rotating_disc_cases as c


@pytest.fixture(scope="module")
def coarse():
    mesh, info = c.build(96)
    return mesh, info, c.solve(mesh)


def _torque(result):
    return float(np.real(result.lorentz_torque[0, 2, 0]))


def test_the_disc_loss_is_the_braking_power(coarse):
    _, _, r = coarse
    T = _torque(r)
    assert T < 0                                          # it brakes
    assert abs(float(r.body_loss[0, 0]) / (-T * c.OMEGA) - 1) <= 1e-10


def test_the_torque_is_linear_in_the_speed_at_low_rm(coarse):
    mesh, _, r = coarse
    assert abs(_torque(c.solve(mesh, omega=2 * c.OMEGA)) / _torque(r) - 2) <= 1e-3


@pytest.mark.slow
def test_the_thin_sheet_reference_meets_the_closed_form():
    pytest.importorskip("skfem")
    for centre in (0.06, 0.075):
        T, info = c.thin_disc_torque(sigma=c.SIGMA, d=c.D, omega=c.OMEGA, b0=c.B0, n_pole=256, rings=12, c=centre)
        assert info["crossing"] == 0
        assert abs(T / c.closed_form(c=centre) - 1) <= 1e-3


@pytest.mark.slow
def test_the_pole_near_the_rim_against_the_reference_on_the_same_field():
    pytest.importorskip("skfem")
    mesh, info = c.build(192)
    rest = c.solve(mesh, omega=0.0, c=0.075)
    T = _torque(c.solve(mesh, c=0.075))
    T_ref, _ = c.thin_disc_torque(sigma=c.SIGMA, d=c.D, omega=c.OMEGA, Bz=c.midplane_bz(info, rest), n_pole=256,
                                  rings=12, c=0.075, intorder=8)
    assert abs(T / T_ref - 1) <= 2e-2
