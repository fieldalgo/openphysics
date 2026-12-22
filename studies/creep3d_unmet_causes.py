# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Causes of three 3D-creep criteria recorded as registered, not met (docs/packages/galerkin/creep.md).

Diagnostic only: it asserts nothing and required CI never runs it. Run from the repository root:

    python studies/creep3d_unmet_causes.py b2      # the 1D reference, 200 vs 400 elements (about 15 minutes)
    python studies/creep3d_unmet_causes.py b3      # B3(b), the Anand global Newton order (seconds)
    python studies/creep3d_unmet_causes.py b7      # B7, the energy balance under step halving (about 1 minute)

b2: the reference at 100 to 1600 elements for both laws and the elastic B2(a) case (successive
differences, their orders, and 4 d(400/800) against d(200/400)), and an exactness check with a temperature
linear in r, whose exact field the P2 reference represents, also against the exact stress (post hoc).
b3: the original measurement (residuals above 1e-13 r0), larger load steps, and Anand's local stopping
tolerance scaled from 2 eps to 1e-10 (a patch of the private module constant inside this process only).
b7: the original measurement (12-tetrahedron bar, 10 * 2^k steps) extended to k = 6, the per-step residual
against -1/2 dsigma:depsilon_c V, a fit R = c1 dt + c2 dt^2, and the per-step reading of the criterion.
"""
import sys

import numpy as np

sys.path.insert(0, "tests/galerkin")

import creep3d_cylinder_cases as cyl  # noqa: E402
import test_creep3d as tc  # noqa: E402

from galerkin import _anand, _creep, _creep3d  # noqa: E402


def _rel(a, b):
    return float(np.max(np.abs(a - b)) / np.max(np.abs(b)))


def b2():
    probes = np.concatenate([np.hypot(*m.nodes[m.tets].mean(axis=1)[:, :2].T)
                             for m, _ in (cyl.quarter_cylinder(nr) for nr in (8, 16, 32))])
    elastic_t = lambda r, t: cyl.T_REF + cyl.SWING * (1.0 - (np.asarray(r) / cyl.B) ** 2)  # noqa: E731
    cases = [("garofalo", cyl.GAROFALO, None, {}), ("anand", cyl.ANAND, cyl.S0, {}),
             ("elastic", None, None, dict(temperature_fn=elastic_t, times=np.array([0.0, 1.0])))]
    for name, law, s0, kw in cases:
        sols = {}
        for n in (100, 200, 400, 800, 1600):
            try:
                sols[n] = cyl.Radial(n, law, s0, probes).run(**kw)[0]
            except RuntimeError as exc:
                print(f"{name}: N = {n}: {exc}; the sequence stops here", flush=True)
                break
        ns = sorted(sols)
        d = [_rel(sols[a], sols[b]) for a, b in zip(ns[:-1], ns[1:])]
        orders = np.log2(np.array(d[:-1]) / np.array(d[1:])) if len(d) > 1 else np.array([])
        labels = [f"{a}/{b}" for a, b in zip(ns[:-1], ns[1:])]
        print(f"{name}: differences " + ", ".join(f"{lab} {v:.3g}" for lab, v in zip(labels, d))
              + f"; orders {np.round(orders, 3)}", flush=True)
        if len(d) >= 3:
            print(f"   d(200/400) {d[1]:.3g} against 4 d(400/800) {4 * d[2]:.3g} (ratio {d[1] / (4 * d[2]):.3f})")
    linear = lambda r, t: cyl.T_REF + 100.0 * np.asarray(r) / cyl.B  # noqa: E731
    sols = {n: cyl.Radial(n, None, None, probes).run(temperature_fn=linear, times=np.array([0.0, 1.0]))[0]
            for n in (100, 200, 400)}
    print(f"linear temperature (exact in P2): d(100/200) {_rel(sols[100], sols[200]):.3g}, "
          f"d(200/400) {_rel(sols[200], sols[400]):.3g}")
    # post hoc: the same against the exact stress of a free solid cylinder, K = alpha E / (1 - nu)
    c, b, k = 100.0 / cyl.B, cyl.B, cyl.CTE * cyl.E / (1 - cyl.NU)
    exact = np.stack([k * c * (b - probes) / 3, k * c * (b - 2 * probes) / 3, k * c * (2 * b / 3 - probes)], axis=1)
    for n in (100, 200, 400):
        stress = sols[n][-1][:, :3]
        print(f"   (post hoc) N = {n} against the exact stress: {np.max(np.abs(stress - exact)) / np.max(np.abs(exact)):.3g}")


def _anand_block(stretch=1.0, gradient=1.0):
    t = np.array([0.0, 600.0])
    bt = tc.BLOCK_T.mean() + gradient * (tc.BLOCK_T - tc.BLOCK_T.mean())
    free = tc.CTE * (bt.mean() - tc.T_REF) * 4e-3
    law, s0 = tc.LAWS["anand"]
    h = _creep3d.solve_creep_history_3d(
        tc.BLOCK, time=t, temperature=np.broadcast_to(bt, (len(t), tc.BLOCK.num_nodes)), law=law,
        initial_resistance=s0, prescribed_displacement=tc.block_supports(np.array([free, free + stretch * 6e-6])),
        relative_tolerance=1e-10, **tc.ELASTIC)
    return np.array(h.residual_history[1])


def _describe(label, r):
    e = r / r[0]
    above = r[r > 1e-13 * r[0]]
    registered = np.log(above[2:] / above[1:-1]) / np.log(above[1:-1] / above[:-2])
    orders = np.log(e[2:] / e[1:-1]) / np.log(e[1:-1] / e[:-2])
    constants = e[1:] / e[:-1] ** 2
    print(f"{label}: r/r0 {np.array2string(e, precision=3)}; orders {np.round(orders, 3)}; "
          f"e_k+1/e_k^2 {np.array2string(constants, precision=3)}; last order above 1e-13 r0 {registered[-1]:.3f}")


def b3():
    for stretch in (1, 2, 4, 8):
        _describe(f"stretch increment x{stretch}", _anand_block(stretch=stretch))
    _describe("temperature gradient x2", _anand_block(gradient=2.0))
    base = _anand._EPS
    try:
        for label, factor in (("local stop 2 eps", 0.5), ("local stop 4 eps (as shipped)", 1.0),
                              ("local stop 1e-10", 1e-10 / (4 * base))):
            _anand._EPS = base * factor
            _describe(label, _anand_block())
    finally:
        _anand._EPS = base


def b7():
    compliance = np.linalg.inv(_creep.CreepSolid(tc.E, tc.NU, tc.CTE, tc.T_REF).elastic_tangent())
    volumes = np.abs(np.linalg.det(tc.BAR.nodes[tc.BAR.tets[:, 1:]] - tc.BAR.nodes[tc.BAR.tets[:, :1]])) / 6.0
    dts = 3600.0 / (10 * 2 ** np.arange(7))
    for name in ("garofalo", "anand"):
        coded, per_step, misfit, totals = [], [], [], []
        for k in range(7):
            t = np.linspace(0.0, 3600.0, 10 * 2 ** k + 1)
            h = tc.bar_history(name, t, end=tc.LENGTH * (tc.FREE + 1e-6 * t))
            force = h.reaction_force.reshape(len(t), -1)
            du = np.diff(h.displacement.reshape(len(t), -1), axis=0)
            dw = np.sum(0.5 * (force[1:] + force[:-1]) * du, axis=1)
            energy = 0.5 * np.einsum("kti,ij,ktj,t->k", h.stress, compliance, h.stress, volumes)
            dissipated = np.sum(h.dissipation * volumes, axis=1)
            work = dw.sum()
            coded.append(abs(work - energy[-1] - dissipated[-1]) / work)
            r = dw - np.diff(energy) - np.diff(dissipated)
            predicted = -0.5 * np.einsum("kti,kti,t->k", np.diff(h.stress, axis=0),
                                         np.diff(h.inelastic_strain, axis=0), volumes)
            misfit.append(np.max(np.abs(r - predicted)) / np.max(np.abs(r)))
            per_step.append(np.max(np.abs(r[1:]) / np.abs(dw[1:])))
            totals.append(abs(r.sum()) / work)
        c1, c2 = np.linalg.lstsq(np.c_[dts[2:], dts[2:] ** 2], np.array(totals[2:]), rcond=None)[0]
        model = c1 * dts + c2 * dts ** 2
        predicted_orders = np.log2(model[:-1] / model[1:])
        measured = tc.order(coded)
        print(f"{name}: residuals {np.array2string(np.array(coded), precision=3)}; orders {np.round(measured, 3)}")
        print(f"   per step, |r_n - (-1/2 dsigma:depsilon_c V)| / max |r_n| <= {max(misfit):.1e}")
        print(f"   fit c1 dt + c2 dt^2 (k = 2..6): c1 {c1:.3e}, c2 {c2:.3e}; its orders {np.round(predicted_orders, 3)}; "
              f"excess ratio {np.round((predicted_orders - 1) / (measured - 1), 3)}")
        print(f"   per-step reading max |r_n| / dW_n: orders {np.round(tc.order(per_step), 3)}")


if __name__ == "__main__":
    commands = {"b2": b2, "b3": b3, "b7": b7}
    for arg in sys.argv[1:] or ["b3", "b7"]:
        commands[arg]()
