# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi.solve_transient_fsi_2d: the restart safeguard of the coupling (checks registered 2026-12-22, stage 3).

On 3 steps of 0.01 s of the plate cavity of fsi_transient_cases:

- with nothing triggered, restarts=2 and restarts=0 give bit-identical results;
- an overshooting update injected into one attempt is recovered by a restart: the residual grows more than tenfold
  (x2), the solid's Newton step fails (x3) or the moved mesh inverts a triangle (x30). The step converges, and the
  final state matches the uninjected run within 1e-5 relative (coupling tolerance 1e-6). The restart is counted in
  coupling_restarts. (Post hoc, with the transpose transfer of the interface force, 2026-12-23: the registered x3
  overshoot now loads the solid's vertices with about 1000 times the step's force and trips its Newton step, the
  third restart cause, instead of the growth; x2 now exercises the growth. Each cause keeps a case.)
- an overshoot injected into every attempt exhausts the 2 restarts. The error names the step, the time, the last
  change and the count;
- a solid failure inside the coupling surfaces as FsiConvergenceError at that step, with the solid's error chained.
"""
import numpy as np
import pytest

import fsi_transient_cases as c
import galerkin.fsi as fsi
from galerkin.fsi import FsiConvergenceError, SolidConvergenceError, solve_transient_fsi_2d

WALL = {"left": (0.0, 0.0), "bottom": (0.0, 0.0), "top": (0.0, 0.0)}


@pytest.fixture(scope="module")
def cavity():
    mesh = c.plate_cavity()
    _solid, u0, _q = c.plate_start(mesh)
    kw = dict(mass_density=c.RHO_F, dynamic_viscosity=c.MU_F, prescribed_velocity=WALL, youngs_modulus=c.E_S,
              poisson_ratio=c.NU_S, solid_mass_density=c.RHO_S, prescribed_displacement={"clamp": (0.0, 0.0)},
              time=np.arange(4) * 0.01, initial_displacement=u0)
    return mesh, kw


@pytest.fixture(scope="module")
def plain(cavity):
    mesh, kw = cavity
    return solve_transient_fsi_2d(mesh, **kw)


def _arrays(result):
    return [np.asarray(result.solid.displacement), np.asarray(result.solid.velocity),
            np.asarray(result.flow.velocity), np.asarray(result.flow.pressure),
            np.asarray(result.interface_power_solid), np.asarray(result.interface_power_fluid)]


def test_without_a_trigger_the_safeguard_changes_no_bit(cavity, plain):
    mesh, kw = cavity
    registered = solve_transient_fsi_2d(mesh, **kw, restarts=0)
    assert plain.coupling_restarts == (0, 0, 0)
    assert registered.coupling_iterations == plain.coupling_iterations
    assert registered.coupling_histories == plain.coupling_histories
    for a, b in zip(_arrays(registered), _arrays(plain)):
        assert np.array_equal(a, b)


@pytest.mark.parametrize("scale, cause", [(2.0, "growth"), (3.0, "solid"), (30.0, "inversion")])
def test_an_injected_overshoot_is_recovered_by_one_restart(cavity, plain, monkeypatch, scale, cause):
    mesh, kw = cavity

    def overshoot(step, attempt, k, d):
        return d * scale if (step == 2 and attempt == 0 and k == 0) else d
    monkeypatch.setattr(fsi, "_update_hook", overshoot)
    result = solve_transient_fsi_2d(mesh, **kw)
    assert result.coupling_restarts == (0, 1, 0)
    history = result.coupling_histories[1]
    assert result.coupling_iterations[1] == len(history)
    if cause == "growth":
        assert history[1] > 10 * history[0]           # the grown residual is recorded, then the restart
    else:
        assert history[1] == history[0]               # the failed iterate computes no change; the restart repeats k = 0
    assert history[-1] <= 1e-6
    a = np.asarray(result.solid.displacement[-1])
    b = np.asarray(plain.solid.displacement[-1])
    assert np.max(np.abs(a - b)) <= 1e-5 * np.max(np.abs(b))


def test_an_overshoot_in_every_attempt_exhausts_the_restarts(cavity, monkeypatch):
    mesh, kw = cavity
    monkeypatch.setattr(fsi, "_update_hook", lambda step, attempt, k, d: d * 2.0 if (step == 2 and k == 0) else d)
    with pytest.raises(FsiConvergenceError, match=r"time step 2 \(t = 0\.02 s\): the interface residual grew "
                                                  r".*last change .*2 restarts of at most 2") as caught:
        solve_transient_fsi_2d(mesh, **kw)
    assert len(caught.value.history) == 6              # two iterates in each of the three attempts


def test_a_solid_failure_is_a_coupling_failure_at_that_step(cavity, monkeypatch):
    mesh, kw = cavity
    trial = fsi._Newmark.trial

    def failing(self, t_new, nodal, step):
        if step == 2:
            raise SolidConvergenceError("the St. Venant–Kirchhoff Newton iteration diverged (injected)")
        return trial(self, t_new, nodal, step)
    monkeypatch.setattr(fsi._Newmark, "trial", failing)
    for restarts in (0, 2):
        with pytest.raises(FsiConvergenceError, match=r"time step 2 \(t = 0\.02 s\) at the predictor: the solid step "
                                                      r"failed .*0 restarts of at most") as caught:
            solve_transient_fsi_2d(mesh, **kw, restarts=restarts)
        assert isinstance(caught.value.__cause__, SolidConvergenceError)


def test_restarts_must_be_a_nonnegative_integer(cavity):
    mesh, kw = cavity
    for bad in (-1, 1.5, True):
        with pytest.raises(ValueError, match="restarts must be an integer >= 0"):
            solve_transient_fsi_2d(mesh, **kw, restarts=bad)
    with pytest.raises(TypeError, match="restarts: SI numbers only"):
        solve_transient_fsi_2d(mesh, **kw, restarts="2")
