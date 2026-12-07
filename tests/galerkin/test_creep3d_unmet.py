# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Registered criteria of 3D creep that the code does not meet, kept apart so they can be kept or removed.

Each test keeps its registered threshold. Measured on the commit that added them:
- B3(b) Anand: last observed Newton order 1.783 < 1.8 (residuals 774, 5.61, 0.196, 3.47e-3, 2.61e-6,
  1.72e-12).
- B7 energy-balance residual under step halving: orders 1.79, 1.42, 1.31, 1.20 (Garofalo) and 1.12, 1.19,
  1.31, 1.37 (Anand) against 1 +- 0.1.
- B2(a) 1D reference against Timoshenko: 3.3e-6 > 1e-8.
- B2 1D reference, 200 against 400 elements: 2.5e-5 (Garofalo), 7.1e-5 (Anand) > 1e-6.
Diagnosis after the result (does not replace the criterion): the P2 1D reference error is O(h^2)
(100/200/400 elements: 6.1e-5, 1.5e-5, 3.8e-6 against Timoshenko), so the registered 1D tolerances were
out of reach at 400 elements.
"""
import numpy as np
import pytest

from test_creep3d import BAR, CTE, E, LENGTH, NU, FREE, T_REF, bar_history, order
from test_creep3d import test_b3_global_newton_converges_quadratically as _b3
from test_creep3d_cylinder import B, SWING, Radial, _study, timoshenko

from galerkin import _creep as cr


def test_b3_global_newton_converges_quadratically_anand():
    _b3("anand")


@pytest.mark.parametrize("name", ["garofalo", "anand"])
def test_b7_dissipation_and_energy_balance(name):
    compliance = np.linalg.inv(cr.CreepSolid(E, NU, CTE, T_REF).elastic_tangent())
    volumes = np.abs(np.linalg.det(BAR.nodes[BAR.tets[:, 1:]] - BAR.nodes[BAR.tets[:, :1]])) / 6.0
    residuals = []
    for k in range(5):
        t = np.linspace(0.0, 3600.0, 10 * 2 ** k + 1)
        h = bar_history(name, t, end=LENGTH * (FREE + 1e-6 * t))
        assert np.all(h.dissipation >= 0.0) and np.all(np.diff(h.dissipation, axis=0) >= 0.0)
        force = h.reaction_force.reshape(len(t), -1)
        du = np.diff(h.displacement.reshape(len(t), -1), axis=0)
        work = np.sum(0.5 * (force[1:] + force[:-1]) * du)
        elastic = 0.5 * np.einsum("ti,ij,tj,t->", h.stress[-1], compliance, h.stress[-1], volumes)
        dissipated = np.sum(h.dissipation[-1] * volumes)
        residuals.append(abs(work - elastic - dissipated) / work)
    rates = order(residuals)
    assert np.all(np.abs(rates - 1.0) <= 0.1), (residuals, rates)


@pytest.mark.slow
def test_b2a_elastic_reference_matches_timoshenko():
    ref = Radial(400, None, None)
    ref.run(lambda r, t: T_REF + SWING * (1.0 - (np.asarray(r) / B) ** 2), times=np.array([0.0, 1.0]))
    _, _, stress = ref.last
    sr, st, sz = timoshenko(ref.r, SWING)
    scale = np.max(np.abs(sz))
    for got, want in ((stress[..., 0], sr), (stress[..., 1], st), (stress[..., 2], sz)):
        assert np.max(np.abs(got - want)) <= 1e-8 * scale, np.max(np.abs(got - want)) / scale


@pytest.mark.slow
@pytest.mark.parametrize("name", ["garofalo", "anand"])
def test_b2_radial_reference_is_converged(name):
    _, (stress, _), (stress_c, _) = _study(name)
    print(f"B2 {name}: 200 vs 400 elements {np.max(np.abs(stress_c - stress)) / np.max(np.abs(stress)):.3g}")
    assert np.max(np.abs(stress_c - stress)) <= 1e-6 * np.max(np.abs(stress))
