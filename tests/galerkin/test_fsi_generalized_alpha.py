# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi: generalized-alpha time integration of the solid (spectral_radius; checks registered 2026-12-22,
stage 4).

- D0: spectral_radius=None is today's Newmark step: the dynamic solver's arrays are bit-identical to those without
  the argument (the stage-3 coupled arrays are checked bit-identical by the study records and by the other test
  files, which pass unchanged).
- D1: the stage-2 E2 manufactured motion (exact in space with P2, so the error is the time error) at dt = 1/20,
  1/40, 1/80: order >= 1.8 at rho_inf = 1, 0.8, 0.5 and 0. rho_inf = 0.8 (the re-judging value, and below 1, where the first-order
  error below was seen) runs by default; 1, 0.5 and 0 are marked slow (about 15 s each) to keep the default run
  short.
- D2 (the part that holds): the highest mode of a small clamped bar, linearized at u = 0, started from rest with an
  acceleration along that mode (displacement about 1e-7 m: linear), at omega dt = 1000 and 20. The modal
  acceleration follows the exact one-step recurrence of the scheme for that mode, written before the run, to 1e-4
  (Newmark: its ratio stays at magnitude 1 +- 0.01, no damping). The registered band, consecutive ratios within
  +-0.03 of -rho_inf, is not met: the exact recurrence itself has ratios from -2.24 to 1.0 over these 20 steps,
  because generalized-alpha puts all three roots near -rho_inf (see docs/packages/galerkin/fsi.md).
- D2 post hoc check (accepted 2026-12-22 in place of the ill-posed band, the registered verdict staying not met):
  the solid follows the exact recurrence to 1e-4 at rho_inf = 0.8 and 0.5 and omega dt = 1000 and 20 (above), and the
  exact spectral radius at omega dt = 1000 is within +-0.03 of rho_inf.
- The first-order error of a first implementation (prescribed degrees of freedom in the inertia term at
  t_(n+1-alpha_m) instead of t_(n+1-alpha_f)) is caught by D1 at rho_inf < 1, whose E2 motion is prescribed on the
  whole boundary (orders 1.64, 1.42, 1.43 then).
"""
import numpy as np
import pytest
import scipy.linalg as la
import scipy.sparse as sp

import galerkin.fsi as fsi
import test_fsi_dynamics as stage2
from galerkin.fsi import solve_st_venant_kirchhoff_dynamic_2d
from galerkin.mesh import rectangle_mesh


def _e2(n, spectral_radius, pts=None, **extra):
    U, V, B = stage2._motion()
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    if pts is None:
        probe = solve_st_venant_kirchhoff_dynamic_2d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, mass_density=1.0,
                                                     time=np.array([0.0, 1.0]),
                                                     prescribed_displacement={k: (0.0, 0.0) for k in stage2.SIDES})
        pts = stage2._dofs(mesh, probe.edges)
    r = solve_st_venant_kirchhoff_dynamic_2d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, mass_density=1.0,
                                             time=np.arange(n + 1) / n,
                                             prescribed_displacement={k: U for k in stage2.SIDES},
                                             body_force_density=B, initial_velocity=V(pts[:, 0], pts[:, 1], 0.0),
                                             **({} if spectral_radius == "omitted" else
                                                {"spectral_radius": spectral_radius}), **extra)
    return r, float(np.max(np.abs(np.asarray(r.displacement)[-1] - U(pts[:, 0], pts[:, 1], 1.0)))), pts


def test_d0_none_is_the_newmark_step():
    a, _e, pts = _e2(20, "omitted")
    b, _e, _p = _e2(20, None, pts)
    for name in ("displacement", "velocity", "kinetic_energy", "strain_energy"):
        assert np.array_equal(np.asarray(getattr(a, name)), np.asarray(getattr(b, name))), name
    assert a.newton_iterations == b.newton_iterations


@pytest.mark.parametrize("rho", [pytest.param(1.0, marks=pytest.mark.slow), 0.8,
                                 pytest.param(0.5, marks=pytest.mark.slow), pytest.param(0.0, marks=pytest.mark.slow)])
def test_d1_second_order_at_every_spectral_radius(rho, record_property):
    errors, pts = [], None
    for n in (20, 40, 80):
        _r, e, pts = _e2(n, rho, pts)
        errors.append(e)
    order = float(np.log2(errors[1] / errors[2]))
    record_property("errors", errors)
    assert errors[0] > errors[1] > errors[2], errors
    assert order >= 1.8, (errors, order)


def _amplification(omega_dt, rho):
    """The one-step matrix of (u, dt v, dt^2 a) for u'' + omega^2 u = 0 (rho None: Newmark)."""
    am, af, gamma, beta = (0.0, 0.0, 0.5, 0.25) if rho is None else fsi._generalized_alpha(rho)
    w = omega_dt ** 2
    out = np.zeros((3, 3))
    for j, (u0, v0, a0) in enumerate(np.eye(3)):
        a1 = -(am * a0 + w * ((1 - af) * (u0 + v0 + (0.5 - beta) * a0) + af * u0)) / ((1 - am) + w * (1 - af) * beta)
        out[:, j] = [u0 + v0 + (0.5 - beta) * a0 + beta * a1, v0 + (1 - gamma) * a0 + gamma * a1, a1]
    return out


@pytest.fixture(scope="module")
def bar_mode():
    mesh = rectangle_mesh(1.0, 0.1, 4, 1)
    lam, mu = fsi._lame(1e6, 0.3)
    probe = fsi._Newmark(mesh, lam, mu, 1000.0, 1.0, {"left": (0.0, 0.0)}, None, 0.0, None, None)
    free = probe.free
    je = probe.solid.jacobian(np.zeros(probe.size)[probe.solid.dofs])
    k = sp.csr_matrix((je.ravel(), (probe.rows, probe.cols)), (probe.size, probe.size)).toarray()[np.ix_(free, free)]
    m = probe.M.toarray()[np.ix_(free, free)]
    w2, phi = la.eigh(k, m)
    return mesh, lam, mu, free, m, float(np.sqrt(w2[-1])), phi[:, -1]


@pytest.mark.parametrize("omega_dt", [1000.0, 20.0])
@pytest.mark.parametrize("rho", [None, 0.8, 0.5])
def test_d2_the_mode_follows_the_exact_recurrence(bar_mode, omega_dt, rho, record_property):
    mesh, lam, mu, free, m, omega, phi = bar_mode
    dt = omega_dt / omega
    stepper = fsi._Newmark(mesh, lam, mu, 1000.0, dt, {"left": (0.0, 0.0)}, None, 0.0, None, None,
                           spectral_radius=rho)
    start = np.zeros(stepper.size)
    start[free] = 1e-7 / (dt * dt) * phi / np.max(np.abs(phi))       # a displacement of about 1e-7 m: linear
    stepper.a = start
    q = [float(phi @ (m @ start[free]))]
    for k in range(1, 21):
        state = stepper.trial(k * dt, None, k)
        stepper.accept(state)
        q.append(float(phi @ (m @ stepper.a[free])))
    q = np.array(q)
    step, z, exact = _amplification(omega_dt, rho), np.array([0.0, 0.0, 1.0]), [1.0]
    for _ in range(20):
        z = step @ z
        exact.append(z[2])
    exact = q[0] * np.array(exact)
    deviation = float(np.max(np.abs(q - exact)) / np.max(np.abs(exact)))
    record_property("deviation", deviation)
    record_property("ratios", (q[1:] / q[:-1]).tolist())
    assert deviation <= 1e-4, deviation
    if rho is None and omega_dt == 1000.0:
        assert np.all(np.abs(np.abs(q[2:] / q[1:-1]) - 1.0) <= 0.01)      # Newmark: no decay


@pytest.mark.parametrize("rho", [0.8, 0.5])
def test_d2_post_hoc_the_exact_spectral_radius_at_omega_dt_1000(rho):
    radius = float(np.max(np.abs(np.linalg.eigvals(_amplification(1000.0, rho)))))
    assert abs(radius - rho) <= 0.03, radius


def test_spectral_radius_refusals():
    for bad in (-0.1, 1.5, float("nan"), True):
        with pytest.raises(ValueError, match="spectral_radius must be None"):
            _e2(2, bad)
    with pytest.raises(TypeError, match="spectral_radius"):
        _e2(2, "0.8")
