# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact2d Coulomb friction: fast checks.

Inclined rigid line (exact): a block whose top edge is pushed vertically onto a rigid line inclined by theta, with the
exact uniform stress applied on its sides, has a uniform exact state. It sticks when
G tan(theta) <= mu (lambda + 2G), with traction sigma_tn = G D_t / H and pressure (lambda + 2G)|D_n| / H, and slips
otherwise, uniformly by s = D_t - sign(D_t) mu (lambda + 2G)|D_n| / G, with tangential over normal force exactly mu.
(The textbook block-on-an-incline threshold tan(theta) = mu needs a block held only by gravity and contact, which this
first stage refuses; the displacement-driven block has the exact threshold above.) Registered tolerances: 1e-9, and
1e-10 for the full-slip force ratio. The mu = 0 path equals the frictionless solve within 1e-10. The Cattaneo-Mindlin
convergence study is in the documentation; test_crosscheck_skfem_contact2d_friction.py checks stored values.
"""
import numpy as np
import pytest

from galerkin import contact2d
from galerkin.contact2d import (ContactConvergenceError, ContactLoadStep2D, ContactPair2D, ElasticBody2D,
                                FrictionalContact2DResult, RigidSurface2D, solve_frictional_contact_2d,
                                solve_frictionless_contact_2d)
from galerkin.mesh import Mesh, rectangle_mesh

E, NU, MU, D, H = 1e9, 0.3, 0.2, 1e-4, 0.5
LAM, G = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))


def incline(theta_deg):
    th = np.deg2rad(theta_deg)
    t, n = np.array([np.cos(th), np.sin(th)]), np.array([-np.sin(th), np.cos(th)])
    m = rectangle_mesh(1.0, H, 6, 3)
    local = m.nodes.copy()
    mesh = Mesh(local[:, :1] * t + local[:, 1:] * n, m.triangles, m.boundary, m.boundary_edges)
    d = np.array([0.0, -D])
    dt, dn = d @ t, d @ n
    stick = G * abs(dt) <= MU * (LAM + 2 * G) * abs(dn)
    s = 0.0 if stick else dt - np.sign(dt) * MU * (LAM + 2 * G) * abs(dn) / G
    sig_loc = np.array([[LAM * dn / H, G * (dt - s) / H], [G * (dt - s) / H, (LAM + 2 * G) * dn / H]])
    rot = np.column_stack([t, n])
    sig = rot @ sig_loc @ rot.T
    fixed = {}
    for i in mesh.boundary["top"]:
        fixed[(int(i), 0)], fixed[(int(i), 1)] = d
    body = ElasticBody2D(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=fixed,
                         traction={"left": -(sig @ t), "right": sig @ t})
    line = RigidSurface2D([-0.5 * t, 1.5 * t])
    step = ContactLoadStep2D(bodies=[body], contact_pairs=[ContactPair2D((0, "bottom"), line)])
    exact_u = s * t * (1 - local[:, 1:] / H) + (local[:, 1:] / H) * d
    return step, dict(stick=stick, s=s, sigma=sig, t=t, n=n, u=exact_u, pressure=(LAM + 2 * G) * abs(dn) / H,
                      sigma_tn=sig_loc[0, 1])


@pytest.mark.parametrize("theta, sticks", [(33, True), (37, False)])
def test_inclined_line_exact_stick_and_slip(theta, sticks):
    step, ex = incline(theta)
    assert bool(ex["stick"]) is sticks
    r = solve_frictional_contact_2d([step], plane="strain", friction_coefficient=MU)
    assert isinstance(r, FrictionalContact2DResult)
    st = r.steps[0]
    c = st.contact[0]
    assert np.all(c.state == (1 if sticks else 2))
    assert np.abs(st.displacement[0] - ex["u"]).max() <= 1e-9 * np.abs(ex["u"]).max()
    s = ex["sigma"]
    assert np.abs(st.stress[0] - [s[0, 0], s[1, 1], s[0, 1]]).max() <= 1e-9 * ex["pressure"]
    assert np.abs(c.contact_pressure - ex["pressure"]).max() <= 1e-9 * ex["pressure"]
    # the slave tangent is (n_y, -n_x) of the block's outward normal -n, i.e. -t: lambda_T = sigma_tn
    assert np.abs(c.tangential_traction - ex["sigma_tn"]).max() <= 1e-9 * ex["pressure"]
    f = c.contact_force_per_depth
    ratio = abs(f @ ex["t"]) / abs(f @ ex["n"])
    if sticks:
        assert ratio < MU and np.abs(c.slip_increment).max() <= 1e-12 * D
    else:
        assert ratio == pytest.approx(MU, rel=1e-10)
        assert np.abs(c.slip_increment + ex["s"]).max() <= 1e-9 * abs(ex["s"])   # slave slip along -t
        assert np.all(c.tangential_traction * c.slip_increment <= 0)                # friction opposes slip


def test_zero_friction_equals_the_frictionless_solve():
    step, _ = incline(37)
    rf = solve_frictionless_contact_2d(step.bodies, step.contact_pairs, plane="strain")
    r0 = solve_frictional_contact_2d([step], plane="strain", friction_coefficient=0.0).steps[0]
    scale = np.abs(rf.displacement[0]).max()
    assert np.abs(r0.displacement[0] - rf.displacement[0]).max() <= 1e-10 * scale
    pmax = rf.contact[0].contact_pressure.max()
    assert np.abs(r0.contact[0].contact_pressure - rf.contact[0].contact_pressure).max() <= 1e-10 * pmax
    assert np.all(r0.contact[0].tangential_traction == 0)


def sheared_block(shifts, mu=0.3, size=1.0):
    """A block pressed on a rigid flat, then its top moved sideways by the given shifts (one load step each).

    ``size`` scales every length of the problem (the shifts too), in the same material."""
    m = rectangle_mesh(1.0 * size, 0.5 * size, 12, 6)

    def step(ux):
        fixed = {}
        for i in m.boundary["top"]:
            fixed[(int(i), 0)], fixed[(int(i), 1)] = ux * size, -1e-4 * size
        body = ElasticBody2D(m, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=fixed)
        return ContactLoadStep2D(bodies=[body], contact_pairs=[ContactPair2D((0, "bottom"),
                                                                             RigidSurface2D([[-size, 0.], [2. * size, 0.]]))])
    return solve_frictional_contact_2d([step(u) for u in shifts], plane="strain", friction_coefficient=mu)


def test_coulomb_admissibility_dissipation_and_gross_slip():
    r = sheared_block([0.0, 1e-5, 3e-5, 1e-4, 3e-4])
    ratios = []
    for st in r.steps:
        c = st.contact[0]
        umax = max(np.abs(u).max() for u in st.displacement)
        assert np.all(np.abs(c.tangential_traction) <= 0.3 * c.contact_pressure * (1 + 1e-12))
        slip, stick = c.state == 2, c.state == 1
        assert np.allclose(np.abs(c.tangential_traction[slip]), 0.3 * c.contact_pressure[slip], rtol=1e-12, atol=0)
        assert np.abs(c.slip_increment[stick]).max(initial=0) <= 1e-12 * umax
        assert np.all(c.tangential_traction * c.slip_increment <= 1e-12 * 0.3 * c.contact_pressure.max() * umax)
        total = (st.applied_force_per_depth[0] + st.reaction_force_per_depth[0] + st.contact_force_per_depth[0]).sum(0)
        assert np.abs(total).max() <= 1e-10 * np.abs(c.contact_force_per_depth).max()
        assert st.active_set_history[-1] == st.active_set_history[-2] and st.iterations <= 50
        ratios.append(abs(c.contact_force_per_depth[0] / c.contact_force_per_depth[1]))
    assert all(a < b for a, b in zip(ratios[:-1], ratios[1:-1]))           # partial slip grows
    assert ratios[-1] == pytest.approx(0.3, rel=1e-10)                         # gross slip: Q = mu P
    last = r.steps[-1].contact[0].state
    assert np.all(last[last > 0] == 2)                                         # every touching node slips
    assert np.allclose(r.steps[-1].contact[0].slip, sum(s.contact[0].slip_increment for s in r.steps))


def test_the_load_path_matters():
    there = sheared_block([0.0, 3e-5])
    back = sheared_block([0.0, 1e-4, 3e-5])
    q_there = there.steps[-1].contact[0].contact_force_per_depth[0]
    q_back = back.steps[-1].contact[0].contact_force_per_depth[0]
    assert abs(q_there - q_back) > 1e-3 * abs(q_there)                         # same final load, different state


@pytest.mark.parametrize("exponent", [-30, -10, 5, 10, 13])
def test_the_size_of_the_problem_does_not_change_the_answer(exponent):
    """The same blocks 2^exponent times as large (1e-9 to 8192): the same bits, because the factor is a power of two.

    With c = E / (shortest edge), which is not a pressure per weighted gap, the sets cycled from 32 times on."""
    shifts, size = [0.0, 1e-5, 3e-5, 1e-4, 3e-4], 2.0**exponent
    for path in (shifts, [0.0, 1e-4, 3e-5]):
        for a, b in zip(sheared_block(path).steps, sheared_block(path, size=size).steps):
            assert np.array_equal(a.displacement[0] * size, b.displacement[0])
            assert np.array_equal(a.contact[0].contact_pressure, b.contact[0].contact_pressure)
            assert np.array_equal(a.contact[0].tangential_traction, b.contact[0].tangential_traction)
            assert np.array_equal(a.contact[0].state, b.contact[0].state)


def test_per_pair_coefficients_and_refusals():
    step, _ = incline(33)
    r = solve_frictional_contact_2d([step], plane="strain", friction_coefficient=[MU])
    assert r.friction_coefficient == (MU,)
    with pytest.raises(ValueError, match="friction_coefficient"):
        solve_frictional_contact_2d([step], plane="strain", friction_coefficient=-0.1)
    with pytest.raises(ValueError, match="friction_coefficient"):
        solve_frictional_contact_2d([step], plane="strain", friction_coefficient=[0.1, 0.2])
    with pytest.raises(TypeError):
        solve_frictional_contact_2d([step], plane="strain", friction_coefficient="0.2")
    with pytest.raises(ValueError, match="at least one"):
        solve_frictional_contact_2d([], plane="strain", friction_coefficient=MU)
    other = rectangle_mesh(1.0, H, 5, 3)
    moved = ElasticBody2D(other, youngs_modulus=E, poisson_ratio=NU,
                          prescribed_displacement={(int(i), c): 0.0 for i in other.boundary["top"] for c in (0, 1)})
    bad = ContactLoadStep2D(bodies=[moved], contact_pairs=step.contact_pairs)
    with pytest.raises(ValueError, match="step 1"):
        solve_frictional_contact_2d([step, bad], plane="strain", friction_coefficient=MU)


def test_convergence_error_carries_the_history(monkeypatch):
    monkeypatch.setattr(contact2d, "MAX_ITERATIONS", 1)
    step, _ = incline(37)
    with pytest.raises(ContactConvergenceError) as info:
        solve_frictional_contact_2d([step], plane="strain", friction_coefficient=MU)
    assert len(info.value.active_set_history) >= 1
