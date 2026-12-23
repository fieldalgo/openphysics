# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The moving-asymptotes update of the 3D topology optimization (criteria M1-M13, registered 2026-12-21).

optimize_compliance_3d(..., method="mma") replaces the optimality-criteria (OC) update by Svanberg's method
of moving asymptotes (galerkin._mma); the result gains optimality_residual, the relative first-order (KKT)
residual, and optimality_tolerance stops on it (reason "optimal"). The NLopt comparisons (M1's design, M2's
NLopt part, M7) are in test_crosscheck_nlopt_topology_mma.py. Here:
- M1: Svanberg's (1987) cantilever, f within 5e-4 of the published 1.340, constraint <= 1e-8.
- M2: the convex bar (Q3's setup) with MMA: within 1e-2 of C*, above the discrete lower bound, converged
  (design change 1e-3); 40 x 10 x 10 slow.
- M3: the Q6 cantilever 24 x 8 x 4 with MMA, iteration_limit=600: converged, volume within 1e-6, compliance
  rise <= 1e-3, KKT <= 5e-3, C <= 1,102.66 J (OC converged) x (1 + 1e-3).
- M4, M5 (slow): 48 x 16 x 8 with MMA; the design-change convergence was registered expecting it not met
  (printed, not asserted), the rest asserted; M5's compliance part (<= 5e-2) likewise printed.
- M8: method="oc" equals the default and the previous loop bit for bit (3D and 2D).
- M9: the KKT residual small at the convex optimum, large at the start, and equal to an independent
  re-implementation.
- M10: determinism. M11: refusals. M12: one MMA update against one OC update, median ratio <= 1.3.
M6 (r = 0.3 m) is a lab measurement.
"""
import hashlib
import time

import numpy as np
import pytest

from galerkin import _mma, _topology
from galerkin.mesh3d import box_mesh
from galerkin.topology_optimization3d import (METHODS, STOP_REASONS, _elastic_problem_3d,
                                              optimize_compliance_3d)
from test_topology_optimization3d import CANTILEVER, Q6, cantilever, clamped, cube_means, volumes

E0 = 200e9
MMA = dict(Q6, method="mma", iteration_limit=600)
OC_CONVERGED = 1102.66            # J, the convergence study's R5 (24 x 8 x 4, 479 updates)


def digest(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(a, dtype=np.float64).tobytes())
    return h.hexdigest()


# -- M1 ------------------------------------------------------------------------------------------------------

SVANBERG = np.array([61.0, 37.0, 19.0, 7.0, 1.0])


def svanberg():
    return _mma.minimize(lambda x: (0.0624*float(x.sum()), np.full(5, 0.0624)),
                         lambda x: (float(np.sum(SVANBERG/x**3)) - 1.0, -3*SVANBERG/x**4),
                         np.full(5, 5.0), np.full(5, 1e-3), np.full(5, 10.0))


def test_m1_svanberg_cantilever_published_optimum():
    x, f, g, iterations = svanberg()
    print(f"M1: f = {f:.7f}, g = {g:.2e}, x = {np.round(x, 5)}, {iterations} iterations")
    assert abs(f - 1.340) <= 5e-4
    assert g <= 1e-8
    assert np.max(np.abs(x - np.array([6.016, 5.309, 4.494, 3.502, 2.153]))) <= 1.5e-3   # published digits


# -- M2 ------------------------------------------------------------------------------------------------------

B, A, LB, FB = 1e6, 0.25, 2.0, 0.5


def bar_run(nx, tolerance=1e-3, load=B):
    mesh = box_mesh(2.0, 0.5, 0.5, nx, nx//4, nx//4)
    return mesh, optimize_compliance_3d(mesh, youngs_modulus=E0, poisson_ratio=0.0,
                                        prescribed_displacement=clamped(mesh), body_force_density=(load, 0.0, 0.0),
                                        volume_fraction=FB, filter_radius=2*LB/nx, penalization_exponent=1.0,
                                        minimum_stiffness_ratio=1e-9, move_limit=0.2, relative_tolerance=tolerance,
                                        iteration_limit=600, method="mma")


def bar_checks(nx):
    mesh, r = bar_run(nx)
    volume = r.volume_fraction*LB*A
    lower = (B*A*LB**2/2)**2/(E0*volume + 1e-9*E0*(LB*A - volume))
    assert np.all(r.compliance >= lower*(1 - 1e-12)), nx
    cstar = B**2*A*LB**3/(4*E0*FB)
    error = abs(r.compliance[-1]/cstar - 1)
    c = mesh.nodes[mesh.tets].mean(axis=1)
    v = volumes(mesh)
    target = 2*FB*(1 - c[:, 0]/LB)
    density = np.sum(v*np.abs(r.filtered_density - target))/np.sum(v*target)
    print(f"M2 nx = {nx}: |C/C* - 1| = {error:.2e}, L1 density {density:.2e}, {r.iteration_count} updates, "
          f"{r.reason}, KKT {r.optimality_residual[-1]:.2e}")
    assert r.reason == "converged"
    assert error <= 1e-2, (nx, error)
    return mesh, r, error, density


@pytest.fixture(scope="module")
def bar_coarse():
    return bar_checks(20)


def test_m2_convex_bar_coarse(bar_coarse):
    assert bar_coarse[2] <= 1e-2


def test_m9_residual_is_small_at_the_convex_optimum():
    """M9's threshold with a stricter stop. At M2's stop (1e-3) the run ends at 1.46e-2: registered, not met."""
    _, r = bar_run(20, tolerance=3e-4)
    print(f"M9 bar, stop 3e-4: {r.reason} after {r.iteration_count} updates, KKT {r.optimality_residual[-1]:.2e}")
    assert r.reason == "converged"
    assert r.optimality_residual[-1] <= 5e-3


def test_units_do_not_change_the_design():
    """The same cantilever in other sizes and under other loads: the same design (registered 1e-9).

    The regularization of MMA used to be added to dC/dx in joules: at 1 mm and 1 MPa, or 1 m and 1 Pa, it exceeded the
    gradient, and the run returned the uniform start as converged after one update."""
    reference = None
    for size, pressure in ((1.0, 1e6), (1.0, 1.0), (1e-3, 1e6), (1e-6, 1e6), (1e3, 1e6)):
        mesh = box_mesh(2*size, size, 0.5*size, 8, 4, 2)
        r = optimize_compliance_3d(mesh, youngs_modulus=210e9, poisson_ratio=0.3, method="mma", iteration_limit=30,
                                   prescribed_displacement=clamped(mesh), traction={"x1": (0.0, 0.0, -pressure)},
                                   volume_fraction=0.4, filter_radius=0.4*size)
        assert r.iteration_count > 5 and r.compliance[-1] < 0.5*r.compliance[0]
        reference = r.design_density if reference is None else reference
        assert np.max(np.abs(r.design_density - reference)) <= 1e-9, (size, pressure)


@pytest.mark.slow
def test_m2_convex_bar_fine(bar_coarse):
    _, _, error, density = bar_checks(40)
    assert error <= bar_coarse[2]
    assert density <= 5e-2


# -- M3, M10 -------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def q6_mma():
    mesh, bc = cantilever()
    return mesh, optimize_compliance_3d(mesh, prescribed_displacement=bc, **MMA), \
        optimize_compliance_3d(mesh, prescribed_displacement=bc, **MMA)


def test_m3_cantilever_coarse(q6_mma):
    mesh, r, _ = q6_mma
    c = r.compliance
    rise = float(np.max(c[1:]/c[:-1] - 1))
    print(f"M3: {r.reason} after {r.iteration_count} updates, C {c[-1]:.2f} J, KKT {r.optimality_residual[-1]:.2e}, "
          f"largest rise {rise:.2e}")
    assert r.reason == "converged" and r.relative_update[-1] <= 1e-2
    assert np.all(np.abs(r.volume_fraction - 0.3) <= 1e-6)
    assert rise <= 1e-3
    assert r.optimality_residual[-1] <= 5e-3
    assert c[-1] <= OC_CONVERGED*(1 + 1e-3)
    assert r.optimality_residual.shape == c.shape and r.optimality_residual[0] >= 0.5      # M9: far at the start


def test_m10_determinism(q6_mma):
    _, first, second = q6_mma
    assert digest(first.design_density, first.compliance, first.optimality_residual) == \
        digest(second.design_density, second.compliance, second.optimality_residual)


# -- M8 ------------------------------------------------------------------------------------------------------

def test_m8_oc_unchanged_3d():
    mesh, bc = cantilever(12, 4, 2)
    kw = dict(Q6, prescribed_displacement=bc, iteration_limit=40)
    default = optimize_compliance_3d(mesh, **kw)
    oc = optimize_compliance_3d(mesh, method="oc", **kw)
    problem = _elastic_problem_3d(mesh, E0, 0.3, bc, None, CANTILEVER["traction"], 0.15, 3.0, 1e-9)
    x, rho, u, history, volumes_, updates, reason = _topology.iterate(problem, 0.3, 0.2, 1e-2, 40)
    assert digest(default.design_density, default.compliance) == digest(oc.design_density, oc.compliance) == \
        digest(x, history)
    assert default.reason == reason and np.array_equal(default.relative_update, updates)


def test_m8_oc_unchanged_2d():
    from test_topology_optimization import MBB, mbb_problem
    from galerkin.topology_optimization import _elastic_problem, optimize_compliance
    mesh, bc = mbb_problem(60, 20)
    kw = dict(MBB, prescribed_displacement=bc, volume_fraction=0.5, filter_radius=0.08, iteration_limit=60)
    r = optimize_compliance(mesh, **kw)
    problem = _elastic_problem(mesh, E0, 0.3, "stress", bc, None, MBB["traction"], 0.08, 3.0, 1e-9)
    x, rho, u, history, *_ = _topology.iterate(problem, 0.5, 0.2, 1e-2, 60)
    assert digest(r.design_density, r.compliance_per_depth) == digest(x, history)


# -- M9 ------------------------------------------------------------------------------------------------------

def independent_kkt(volume_gradient, x, gradient):
    """The relative KKT residual written again: multiplier by least squares on the free set."""
    free = [j for j in range(len(x)) if 1e-9 < x[j] < 1 - 1e-9]
    lam = -sum(gradient[j]*volume_gradient[j] for j in free)/sum(volume_gradient[j]**2 for j in free)
    worst = 0.0
    for j in range(len(x)):
        r = gradient[j] + lam*volume_gradient[j]
        worst = max(worst, abs(r) if j in set(free) else (max(-r, 0.0) if x[j] <= 1e-9 else max(r, 0.0)))
    return worst/max(abs(g) for g in gradient)


def test_m9_kkt_residual_against_an_independent_implementation():
    mesh, bc = cantilever(6, 2, 2)
    problem = _elastic_problem_3d(mesh, E0, 0.3, bc, None, CANTILEVER["traction"], 0.6, 3.0, 1e-9)
    rng = np.random.default_rng(3)
    x = rng.uniform(0.0, 1.0, len(problem.areas))
    x[:10], x[10:20] = 0.0, 1.0                         # variables at both bounds
    _, gradient, _, _ = problem.evaluate(x)
    ours = _topology.optimality_residual(problem, x, gradient)
    theirs = independent_kkt(problem.volume_gradient, x, gradient)
    assert abs(ours/theirs - 1) <= 1e-12


# -- M11 -----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("change, kind, message", [
    (dict(method="MMA"), ValueError, "method"),
    (dict(method="gcmma"), ValueError, "method"),
    (dict(method=1), ValueError, "method"),
    (dict(optimality_tolerance="1e-3"), TypeError, "optimality_tolerance"),
    (dict(optimality_tolerance=0.0), ValueError, "optimality_tolerance"),
    (dict(optimality_tolerance=-1.0), ValueError, "optimality_tolerance"),
])
def test_m11_refusals(change, kind, message):
    mesh, bc = cantilever(6, 2, 2)
    with pytest.raises(kind, match=message):
        optimize_compliance_3d(mesh, prescribed_displacement=bc, **{**Q6, "filter_radius": 0.6,
                                                                    "iteration_limit": 1, **change})


def test_m11_constants_and_optimal_stop():
    assert METHODS == ("oc", "mma") and STOP_REASONS == ("converged", "optimal", "iteration_limit")
    mesh, bc = cantilever(6, 2, 2)
    r = optimize_compliance_3d(mesh, prescribed_displacement=bc, **{**MMA, "filter_radius": 0.6,
                                                                    "relative_tolerance": 1e-12,
                                                                    "optimality_tolerance": 5e-2})
    assert r.reason == "optimal" and r.optimality_residual[-1] <= 5e-2 < r.optimality_residual[-2]


# -- M12 -----------------------------------------------------------------------------------------------------

def test_m12_mma_update_cost_against_oc_on_48_16_8():
    """No absolute time: one MMA update against one OC update in the same process, alternating."""
    mesh, bc = cantilever(48, 16, 8)
    problem = _elastic_problem_3d(mesh, E0, 0.3, bc, None, CANTILEVER["traction"], 0.15, 3.0, 1e-9)
    x = np.full(len(problem.areas), 0.3)
    _, gradient, _, _ = problem.evaluate(x)
    asymptotes = _mma.Asymptotes(np.zeros_like(x), np.ones_like(x), initial=_topology.MMA_INITIAL_ASYMPTOTE)

    def timed(update):
        start = time.perf_counter()
        new = update()
        _, g, _, _ = problem.evaluate(new)
        _topology.optimality_residual(problem, new, g)
        return time.perf_counter() - start

    times = {"oc": [], "mma": []}
    for _ in range(3):
        times["oc"].append(timed(lambda: problem.oc_update(x, gradient, 0.3, 0.2)))
        times["mma"].append(timed(lambda: _mma.step_linear(x, gradient, problem.volume_gradient, 0.3, asymptotes,
                                                           0.2)))
    ratio = float(np.median(times["mma"])/np.median(times["oc"]))
    print(f"M12: OC {np.round(times['oc'], 3)} s, MMA {np.round(times['mma'], 3)} s, ratio {ratio:.3f}")
    assert ratio <= 1.3


# -- M4, M5 --------------------------------------------------------------------------------------------------

@pytest.mark.slow
def test_m4_m5_fine_mesh_and_refinement(q6_mma):
    _, coarse, _ = q6_mma
    mesh, bc = cantilever(48, 16, 8)
    r = optimize_compliance_3d(mesh, prescribed_displacement=bc, **dict(MMA, optimality_tolerance=5e-3))
    c = r.compliance
    rise = float(np.max(c[1:]/c[:-1] - 1))
    print(f"M4: {r.reason} after {r.iteration_count} updates, C {c[-1]:.2f} J, KKT {r.optimality_residual[-1]:.2e}, "
          f"last change {r.relative_update[-1]:.4f}, largest rise {rise:.2e}")
    # the design-change convergence on this mesh was registered expecting it not met: printed, not asserted
    assert r.reason == "optimal" and r.optimality_residual[-1] <= 5e-3
    assert np.all(np.abs(r.volume_fraction - 0.3) <= 1e-6)
    assert rise <= 1e-3
    ratio = c[-1]/coarse.compliance[-1]
    a = cube_means(None, r.filtered_density, 48, 16, 8).reshape(24, 2, 8, 2, 4, 2).mean(axis=(1, 3, 5))
    density = float(np.mean(np.abs(a - cube_means(None, coarse.filtered_density, 24, 8, 4))))
    print(f"M5: compliance fine/coarse - 1 = {ratio - 1:.3e}, density {density:.3f}")
    # the M5 compliance part (<= 5e-2) was registered expecting it not met: printed, not asserted
    assert density <= 0.10
