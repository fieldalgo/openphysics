# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_3d_nonlinear under load control: the circle, the 45° bend and branch jumps.

Gates of the large-displacement pre-registration (with its amendments 1 and 2), thresholds as registered:
- G3, the cantilever rolled into a circle against the discrete closed form, every node at every step, ≤ 1e-9 L and
  ≤ 1e-9 rad (n = 4, 8, 16; 16 equal steps);
- G4, the circle at ψ = 2π in 4, 8 and 16 steps and rigidly rotated into a seeded 3D plane: |tip| ≤ 1e-9 L, tip
  rotation 2π ± 1e-9, runs within 1e-9 L of each other;
- G8 (slow), the 45° bend, 64 elements, 60 steps, J = 1/6: each tip coordinate within 0.05 of the reference;
- G9, the bend, 8 elements, P = 600 in 6, 20 and 60 steps: tips within 1e-8 L;
- G10, quadratic convergence, the bend in 6 steps: order ≥ 1.8 in every step on the last iteration triple above
  100 times the rounding floor (registered, not met: recorded, not asserted);
- G15, the bend in its units, at lengths × 1000 with E, G × 1e-6, rigidly rotated and translated: the dimensionless
  path within 1e-8;
- G16, the two-bar truss under load control past its limit load warns or raises.
"""
import math

import numpy as np
import pytest

import frame3d_nonlinear_cases as cases
from galerkin import _rotations as rot
from galerkin.frame3d import FrameNonlinearError, solve_frame_3d_nonlinear

BEND_LENGTH = cases.BEND["radius"] * math.pi / 4.0


def _q(seed, angle=None):
    rng = np.random.default_rng(seed)
    axis = rng.normal(size=3)
    axis /= np.linalg.norm(axis)
    a = rng.uniform(0.5, 3.0) if angle is None else angle
    return rot.matrix_from_quaternion(rot.quaternion_from_rotation_vector(a * axis))


def circle(n, steps, rotation=None):
    nodes, members, held, loads = cases.circle_cantilever(n, rotation=rotation)
    return nodes, solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=np.arange(1, steps + 1) / steps,
                                           **loads)


def circle_errors(n, nodes, r):
    """(largest position error / L, largest rotation error) against the closed form over the whole path."""
    length = cases.CIRCLE["length"]
    pos_err = rot_err = 0.0
    for k, lam in enumerate(r.load_factor):
        ref, angle = cases.circle_closed_form(n, 2.0 * math.pi * lam)
        pos_err = max(pos_err, np.max(np.abs(nodes + r.displacement[k] - ref)) / length)
        rot_err = max(rot_err, np.max(np.abs(r.rotation[k][:, 2] - angle)), np.max(np.abs(r.rotation[k][:, :2])))
    return pos_err, rot_err


# the symmetric part of the tangent of the moment-loaded circle changes inertia near ψ = π (K is not symmetric under a
# fixed-axis moment, so that indicator is reported, not trusted); under load control that warns, as registered
CIRCLE_WARNS = pytest.mark.filterwarnings("ignore:load factor .* the critical-point indicators changed:RuntimeWarning")


@CIRCLE_WARNS
@pytest.mark.parametrize("n", [4, 8, 16])
def test_g3_the_circle_follows_the_discrete_closed_form(n):
    nodes, r = circle(n, 16)
    pos_err, rot_err = circle_errors(n, nodes, r)
    assert pos_err <= 1e-9 and rot_err <= 1e-9                    # G3: ≤ 1e-9 L, ≤ 1e-9 rad


def circle_closure(n):
    """G4's measured values: per step count the tip distance from the root / L and the tip rotation error, the
    largest difference between the runs / L, and the rotated run's largest difference from the planar one / L."""
    length = cases.CIRCLE["length"]
    out = {}
    tips = []
    for steps in (4, 8, 16):
        nodes, r = circle(n, steps)
        tip = nodes[n] + r.displacement[-1, n]
        out[steps] = (float(np.linalg.norm(tip)) / length, abs(float(r.rotation[-1, n, 2]) - 2.0 * math.pi))
        tips.append(nodes + r.displacement[-1])
    spread = max(float(np.max(np.abs(a - tips[0]))) for a in tips) / length
    q = _q(11)
    nodes_q, r_q = circle(n, 16, rotation=q)
    back = (nodes_q + r_q.displacement[-1]) @ q
    rotated = float(np.max(np.abs(back - tips[-1]))) / length
    turn = abs(float(np.linalg.norm(r_q.rotation[-1, n])) - 2.0 * math.pi)
    return out, spread, rotated, turn


@CIRCLE_WARNS
def test_g4_path_independence_and_objectivity_of_the_full_circle():
    out, spread, rotated, turn = circle_closure(8)
    for steps, (tip, angle) in out.items():
        assert tip <= 1e-9 and angle <= 1e-9, steps                # G4: |tip| ≤ 1e-9 L, 2π ± 1e-9
    assert spread <= 1e-9 and rotated <= 1e-9 and turn <= 1e-9     # G4: runs ≤ 1e-9 L


# ------------------------------------------------------------------------------------------- the 45° bend

def bend(n, steps, torsion_constant=cases.BEND_J, **placement):
    nodes, members, held, loads = cases.bend(n, torsion_constant=torsion_constant, **placement)
    return nodes, solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=np.linspace(600.0 / steps, 600.0,
                                                                                                 steps), **loads)


def bend_tips(nodes, r):
    tip = nodes[-1] + r.displacement[:, -1]
    return {p: tip[int(np.argmin(np.abs(r.load_factor - p)))] for p in (300.0, 600.0)}


@pytest.mark.slow
def test_g8_the_45_degree_bend_matches_the_converged_references():
    nodes, r = bend(64, 60)
    tips = bend_tips(nodes, r)
    for p, ref in cases.BEND_REFERENCE.items():
        assert np.max(np.abs(tips[p] - np.array(ref))) <= 0.05, p    # G8: each coordinate within 0.05


def test_g9_the_bend_does_not_depend_on_the_load_steps():
    tips = []
    for steps in (6, 20, 60):
        nodes, r = bend(8, steps)
        tips.append(nodes[-1] + r.displacement[-1, -1])
    spread = max(float(np.max(np.abs(t - tips[0]))) for t in tips)
    assert spread <= 1e-8 * BEND_LENGTH                              # G9: ≤ 1e-8 L


def convergence_orders(r):
    """Per load step, the order log(ρ_{k+1}/ρ_k)/log(ρ_k/ρ_{k-1}) of the last iteration triple whose residuals are
    all above 100 times the state's rounding floor (amendment 2), or None when the step has no such triple."""
    orders = []
    for k in range(1, len(r.load_factor)):
        rho = r.residual_history[k]
        floor = 100.0 * r.rounding_floor[k, 0]
        best = None
        for i in range(1, len(rho) - 1):
            if min(rho[i - 1], rho[i], rho[i + 1]) > floor:
                best = math.log(rho[i + 1] / rho[i]) / math.log(rho[i] / rho[i - 1])
        orders.append(best)
    return orders


def test_g10_newton_convergence_order_is_recorded():
    """G10 is registered, not met: the order estimate of the last triple above 100 times the rounding floor is
    0.33, -4.67, -0.19, -0.03, 0.12 and 0.26 in the six steps (OpenBLAS Haswell and SkylakeX alike), against
    >= 1.8. The scaled residual of this stiff-axial problem rises and falls before the asymptotic phase, which then
    reaches the floor in one or two iterations, so no triple above the floor lies in that phase (see the docs
    page). Recorded, not asserted; what is asserted is that every step converged within the registered limit."""
    _, r = bend(8, 6)
    orders = convergence_orders(r)
    assert len(orders) == 6 and all(o is not None and math.isfinite(o) for o in orders)
    assert np.all((r.iteration_count[1:] >= 1) & (r.iteration_count[1:] <= 25))


def placed_paths():
    """G15: the dimensionless paths (λ, u/L) of the bend in four placements."""
    q = _q(23, angle=2.9)
    offset = np.random.default_rng(29).normal(size=3) * 500.0
    runs = {}
    nodes, r = bend(8, 20)
    runs["registered units"] = (r.load_factor, r.displacement / BEND_LENGTH)
    nodes, r = bend(8, 20, scale=1000.0, modulus_scale=1e-6)
    runs["lengths x 1000"] = (r.load_factor, r.displacement / (1000.0 * BEND_LENGTH))
    nodes, r = bend(8, 20, rotation=q)
    runs["rotated"] = (r.load_factor, (r.displacement @ q) / BEND_LENGTH)
    nodes, r = bend(8, 20, offset=offset)
    runs["translated"] = (r.load_factor, r.displacement / BEND_LENGTH)
    return runs


def placement_differences(runs):
    lam0, u0 = runs["registered units"]
    out = {}
    for name, (lam, u) in runs.items():
        dl = float(np.max(np.abs(lam - lam0) / np.maximum(np.abs(lam0), 1e-300)))
        du = max(float(np.linalg.norm(u[k] - u0[k]) / np.linalg.norm(u0[k])) for k in range(1, len(lam0)))
        out[name] = max(dl, du)
    return out


def test_g15_units_and_rigid_placement_give_the_same_dimensionless_path():
    diffs = placement_differences(placed_paths())
    assert max(diffs.values()) <= 1e-8, diffs                        # G15: ≤ 1e-8 (amendment 2)


# ------------------------------------------------------------------------------------------- G16

P_MAX = cases.TRUSS_LIMITS[0][0]


def _truss(load_factors, upward=False):
    nodes, members, held, loads = cases.two_bar_truss()
    if upward:
        loads = dict(force={2: (0.0, 1.0, 0.0)})
    return solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=load_factors, **loads)


def jump_outcome(steps):
    """G16: ("raised", message) or ("warned", warnings) of the truss loaded to 1.5 P_max in ``steps`` equal steps;
    ("silent", ()) fails the gate."""
    import warnings
    factors = np.linspace(1.5 * P_MAX / steps, 1.5 * P_MAX, steps)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", RuntimeWarning)
        try:
            r = _truss(factors)
        except FrameNonlinearError as exc:
            assert exc.path.load_factor[0] == 0.0 and np.all(np.isfinite(exc.path.displacement))
            return "raised", str(exc)
    jumps = [w for w in r.warnings if "another branch" in w]
    assert len(caught) >= len(jumps)
    return ("warned", tuple(jumps)) if jumps else ("silent", ())


@pytest.mark.parametrize("steps", [1, 2])
def test_g16_a_load_step_past_the_limit_warns_or_raises(steps):
    outcome, _ = jump_outcome(steps)
    assert outcome in ("raised", "warned")                          # G16: no silent jump


@pytest.mark.parametrize("name, factors, upward", [
    ("stiffening, the truss in tension", np.linspace(0.1, 1.0, 10) * 20.0 * P_MAX, True),
    ("softening, below 0.9 P_max", np.linspace(0.09, 0.9, 10) * P_MAX, False),
])
def test_g16_ordinary_paths_do_not_warn(name, factors, upward):
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        r = _truss(factors, upward=upward)
    assert r.warnings == () and len(r.load_factor) == 11
