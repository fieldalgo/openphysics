# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""J2 plasticity for explicit dynamics: the law and the point update (criteria P1 and P10-a of
docs/packages/galerkin/explicit_dynamics3d.md).

P1 compares the explicit point update with the implicit engine's (galerkin.finite_strain_plasticity3d) on 200
random paths of the deformation gradient: elastic ones, plastic ones and loaded-then-unloaded ones.
"""
import numpy as np
import pytest

from galerkin import _explicit_plasticity as xp
from galerkin import _finite_strain_j2 as fs

E, NU, SY, H = 200e3, 0.3, 200.0, 0.05*200e3
MU = E/(2*(1 + NU))
LAM = E*NU/((1 + NU)*(1 - 2*NU))
K = LAM + 2*MU/3


def _paths(count=200, seed=1):
    rng = np.random.default_rng(seed)
    for path in range(count):
        amp = rng.choice([0.0005, 0.003, 0.5/3])
        end = rng.uniform(-1, 1, (3, 3))*amp
        seq = [end*s for s in np.linspace(0, 1, 11)[1:]]
        if path % 3 == 2:
            seq += [end*s for s in np.linspace(1, 0.3, 11)[1:]]
        yield path % 3 == 2, seq


def _run(flow, seq):
    d, ep = np.zeros((1, 3, 3)), np.zeros(1)
    out, plastic = [], False
    for h in seq:
        tau, d, ep, jx, _, pl = xp.point_update(h[None], d, ep, np.array([MU]), flow)
        f_inv_t = np.swapaxes(np.linalg.inv(np.eye(3) + h[None]), 1, 2)
        out.append(((tau + (K*np.log1p(jx))[:, None, None]*np.eye(3)) @ f_inv_t, d.copy(), ep.copy()))
        plastic |= bool(pl[0])
    return out, plastic


def test_p1_point_update_matches_the_implicit_engine():
    flow = xp.FlowStress(xp.J2Plasticity(yield_stress=SY, hardening=xp.LinearHardening(isotropic_hardening_modulus=H), nodal_volume=False))
    kinds = dict(elastic=0, plastic=0, unloaded=0)
    worst = dict(stress=0.0, cp=0.0, cp_elastic=0.0, ep=0.0)
    for unloads, seq in _paths():
        ours, plastic = _run(flow, seq)
        dev, eq = np.zeros((1, 3, 3)), np.zeros(1)
        ref = []
        for h in seq:
            p, _, _, dev, eq, _, _ = fs.point_update(h[None], dev, eq, LAM, MU, SY, H, tangent=False)
            ref.append((p, dev.copy(), eq.copy()))
        p_scale = max(np.max(np.abs(r[0])) for r in ref)
        d_scale = max(np.max(np.abs(r[1])) for r in ref)
        for (p, d, ep), (pr, dr, er) in zip(ours, ref):
            worst["stress"] = max(worst["stress"], np.max(np.abs(p - pr))/p_scale)
            if d_scale > 1e-9:
                worst["cp"] = max(worst["cp"], np.max(np.abs(d - dr))/d_scale)
            else:
                worst["cp_elastic"] = max(worst["cp_elastic"], np.max(np.abs(d - dr)))
            if er[0] > 0:
                worst["ep"] = max(worst["ep"], abs(ep[0] - er[0])/er[0])
        kinds["unloaded" if plastic and unloads else ("plastic" if plastic else "elastic")] += 1
    # P1 (amendment 1): how many paths of each kind (recorded: 58 elastic, 92 plastic, 50 loaded then unloaded)
    assert min(kinds.values()) >= 40 and sum(kinds.values()) == 200, kinds
    # P1: P, Cp^-1 and ep within 1e-12 relative (P and Cp^-1 - I against their largest value on the path)
    assert worst["stress"] <= 1e-12 and worst["cp"] <= 1e-12 and worst["ep"] <= 1e-12, worst
    assert worst["cp_elastic"] <= 1e-15, worst


@pytest.mark.parametrize("hardening", [xp.VoceHardening(saturation_stress=0.0, saturation_rate=7.0, isotropic_hardening_modulus=H), xp.TabularHardening(equivalent_plastic_strain=[0.0, 1.0], flow_stress=[SY, SY + H])])
def test_p1_voce_without_saturation_and_a_one_segment_table_are_linear(hardening):
    linear = xp.FlowStress(xp.J2Plasticity(yield_stress=SY, hardening=xp.LinearHardening(isotropic_hardening_modulus=H), nodal_volume=False))
    other = xp.FlowStress(xp.J2Plasticity(yield_stress=SY, hardening=hardening, nodal_volume=False))
    worst = 0.0
    for _, seq in _paths(60, seed=4):
        a, _ = _run(linear, seq)
        b, _ = _run(other, seq)
        scale = max(np.max(np.abs(x[0])) for x in a)
        worst = max(worst, max(np.max(np.abs(x[0] - y[0]))/scale for x, y in zip(a, b)))
        worst = max(worst, max(abs(x[2][0] - y[2][0])/max(x[2][0], 1e-300) for x, y in zip(a, b) if x[2][0] > 0)
                    if any(x[2][0] > 0 for x in a) else 0.0)
    assert worst <= 1e-13, worst


@pytest.mark.parametrize("hardening", [xp.LinearHardening(isotropic_hardening_modulus=H), xp.VoceHardening(saturation_stress=80.0, saturation_rate=12.0, isotropic_hardening_modulus=300.0),
                                       xp.TabularHardening(equivalent_plastic_strain=[0.0, 0.01, 0.05, 0.2], flow_stress=[SY, 230.0, 260.0, 270.0])])
def test_the_return_lands_on_the_yield_surface_and_books_the_exact_work(hardening):
    flow = xp.FlowStress(xp.J2Plasticity(yield_stress=SY, hardening=hardening))
    rng = np.random.default_rng(9)
    q = rng.uniform(1.0, 40.0, 400)*SY
    ep = rng.uniform(0.0, 0.3, 400)
    mu = np.full(400, MU)
    q = np.maximum(q, 1.0001*np.sqrt(2/3)*flow.value(ep))
    dg = flow.multiplier(q, ep, mu)
    residual = q - 2*mu*dg - np.sqrt(2/3)*flow.value(ep + np.sqrt(2/3)*dg)
    assert np.all(dg > 0) and np.max(np.abs(residual)/q) <= 1e-12
    # the plastic work against a fine trapezoid sum of the flow stress
    e1 = ep + np.sqrt(2/3)*dg
    grid = np.linspace(0, 1, 20001)
    for a, b in zip(ep[:20], e1[:20]):
        x = a + (b - a)*grid
        assert abs(flow.work(a, b) - np.trapezoid(flow.value(x), x)) <= 1e-7*flow.work(a, b)


@pytest.mark.parametrize("make, message", [
    (lambda: xp.J2Plasticity(yield_stress=0.0), "yield_stress"),
    (lambda: xp.LinearHardening(isotropic_hardening_modulus=-1.0), "modulus"),
    (lambda: xp.VoceHardening(saturation_stress=10.0, saturation_rate=-1.0), "rate"),
    (lambda: xp.TabularHardening(equivalent_plastic_strain=[0.0, 0.2, 0.1], flow_stress=[1.0, 2.0, 3.0]), "increase strictly"),
    (lambda: xp.TabularHardening(equivalent_plastic_strain=[0.0, 0.1], flow_stress=[2.0, 1.0]), "must not decrease"),
    (lambda: xp.TabularHardening(equivalent_plastic_strain=[0.01, 0.1], flow_stress=[1.0, 2.0]), "start at 0"),
    (lambda: xp.J2Plasticity(yield_stress=1.0, hardening=xp.TabularHardening(equivalent_plastic_strain=[0.0, 0.1], flow_stress=[2.0, 3.0])), "must equal yield_stress"),
    (lambda: xp.J2Plasticity(yield_stress=1.0, hardening=3.0), "hardening must be"),
])
def test_p10a_bad_hardening_data_are_refused(make, message):
    with pytest.raises((ValueError, TypeError), match=message):
        make()


@pytest.mark.parametrize("hardening", [xp.LinearHardening(isotropic_hardening_modulus=H), xp.VoceHardening(saturation_stress=80.0, saturation_rate=12.0, isotropic_hardening_modulus=300.0),
                                       xp.TabularHardening(equivalent_plastic_strain=[0.0, 0.01, 0.05, 0.2], flow_stress=[SY, 230.0, 260.0, 270.0])])
def test_the_hardening_slope_equals_the_central_difference_of_the_flow_stress(hardening):
    # post hoc, after the judgement: injection P9-e (the Voce derivative doubled in the Newton step) leaves every
    # judged result unchanged, because the safeguarded Newton still reaches the same root. This check on the
    # derivative itself catches it (the doubled slope is off by 1.0).
    flow = xp.FlowStress(xp.J2Plasticity(yield_stress=SY, hardening=hardening))
    ep = np.random.default_rng(4).uniform(0.0, 0.3, 200)
    if isinstance(hardening, xp.TabularHardening):
        knots = hardening.equivalent_plastic_strain
        ep = ep[np.min(np.abs(ep[:, None] - knots[None, :]), axis=1) > 1e-4]
    d = 1e-6
    difference = (flow.value(ep + d) - flow.value(ep - d))/(2*d)
    scale = max(np.max(np.abs(difference)), 1.0)
    assert np.max(np.abs(flow.slope_at(ep) - difference)) <= 1e-6*scale


def test_a_table_return_past_a_knot_after_a_steep_segment_lands_on_the_yield_surface():
    # review item 5: the segment after a breakpoint was found from the breakpoint's strain recomputed as
    # ep + sqrt(2/3) dgamma, which can round below it and take the slope of the steep segment before; the return
    # then missed the yield surface by up to 3.4 % (465.2 against 450.0 MPa). The segment now comes from its index.
    hardening = xp.TabularHardening(equivalent_plastic_strain=[0.0, 1e-3, 0.2], flow_stress=[400e6, 450e6, 450.05e6])
    flow = xp.FlowStress(xp.J2Plasticity(yield_stress=400e6, hardening=hardening))
    mu = 43e9
    rng = np.random.default_rng(0)
    ep = np.where(rng.random(4000) < 0.5, 0.0, rng.uniform(0.0, 2e-3, 4000))
    q = np.sqrt(2/3)*flow.value(ep) + rng.uniform(0.0, 2.0, 4000)*mu*2e-3
    dg = flow.multiplier(q, ep, np.full(4000, mu))
    residual = q - 2*mu*dg - np.sqrt(2/3)*flow.value(ep + np.sqrt(2/3)*dg)
    assert np.all(dg > 0) and np.max(np.abs(residual)/q) <= 1e-12
