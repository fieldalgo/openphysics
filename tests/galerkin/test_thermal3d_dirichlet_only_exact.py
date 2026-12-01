# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady 3D heat with prescribed temperatures only, against exact answers.

A Dirichlet-only solve used to work in absolute temperature, so the reactions carried rounding of
about eps |K| |T| at T ~ 300 K whatever heat flowed. These three problems were refused by the
normalized heat balance gate (1e-10) before the solver always solved for the increment from a
reference temperature. Each has an exact answer that P1 elements reproduce: a constant, or a
temperature linear in x.

- One temperature (300 K on x0 of a unit cube): exactly 300 K everywhere, every reaction exactly 0.
- Rises of 1e-3, 1e-4 and 1e-6 K across a unit cube (290 K on x0, 290 K + rise on x1, k = 1 W/(m K)):
  T = 290 + rise x to 1e-12 K, the reaction into x1 and out of x0 to a relative 1e-12, and a
  balance of at most 1e-12. The reaction's exact answer is the represented spread
  (290.0 + rise) - 290.0, not ``rise``: 290 + rise is rounded on input (2.5e-9 relative at 1e-6 K).
- A 1 x 1 x 1e-3 m slab one element thick (300 K on x0, 340 K on x1): T = 300 + 40 x to 5e-9 K (an
  aspect ratio of 1000; this bound was written after the measurement, 2026-12-01: 2.934e-10 K with the
  default (SkylakeX) and the Haswell OpenBLAS kernels and 4.339e-10 K with Sandybridge, a margin of 11.5
  in the worst), the reaction k A dT / L = 0.04 W to a relative 1e-8.

Two mutations show the checks still bite on these problems once the reactions are exact:

- one free node moved by 1e-9 of the temperature spread after the solve fails the free-residual
  test (the residual is measured against the increment, about the rise, not against 290 K);
- one fixed row of the stiffness scaled by (1 + 1e-6), which scales that node's reaction alone,
  fails the heat balance test.
"""

import numpy as np
import pytest

import galerkin.thermal3d as thermal3d
from galerkin import box_mesh
from galerkin.kernels import dirichlet_from_faces
from galerkin.thermal3d import solve_steady_heat_3d


def faces(mesh, values):
    return dirichlet_from_faces(mesh, values)


def face_reaction(heat, mesh, name):
    nodes = np.unique(np.asarray(mesh.boundary[name]).ravel())
    return float(heat.reaction_heat_rate[nodes].sum())


def test_one_prescribed_temperature_gives_that_temperature_and_no_reaction():
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=1.0, prescribed_temperature=faces(mesh, {"x0": 300.0}))
    assert np.all(heat.temperature == 300.0)
    assert np.all(heat.reaction_heat_rate == 0.0)
    assert heat.relative_conservation_residual == 0.0


@pytest.mark.parametrize("rise", [1e-3, 1e-4, 1e-6])
def test_a_small_rise_across_a_cube_is_linear_with_its_exact_reactions(rise):
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=1.0,
                                prescribed_temperature=faces(mesh, {"x0": 290.0, "x1": 290.0 + rise}))
    exact = 290.0 + rise * mesh.nodes[:, 0]
    assert np.abs(heat.temperature - exact).max() <= 1e-12
    spread = (290.0 + rise) - 290.0                                            # the rise as represented
    assert abs(face_reaction(heat, mesh, "x1") - spread) <= 1e-12 * spread     # k A spread / L, into x1
    assert abs(face_reaction(heat, mesh, "x0") + spread) <= 1e-12 * spread     # and out of x0
    assert heat.relative_conservation_residual <= 1e-12


def test_a_slab_one_element_thick_is_linear_with_its_exact_reaction():
    mesh = box_mesh(1.0, 1.0, 1e-3, 4, 4, 1)
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=1.0,
                                prescribed_temperature=faces(mesh, {"x0": 300.0, "x1": 340.0}))
    exact = 300.0 + 40.0 * mesh.nodes[:, 0]
    assert np.abs(heat.temperature - exact).max() <= 5e-9
    flow = 1.0 * 1e-3 * 40.0 / 1.0                                             # k A dT / L, W
    assert abs(face_reaction(heat, mesh, "x1") - flow) <= 1e-8 * flow
    assert abs(face_reaction(heat, mesh, "x0") + flow) <= 1e-8 * flow


RISE = 1e-3


def rise_problem():
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    return mesh, faces(mesh, {"x0": 290.0, "x1": 290.0 + RISE})


def test_a_free_node_moved_by_1e_9_of_the_spread_fails_the_free_residual_test(monkeypatch):
    mesh, prescribed = rise_problem()
    solve = thermal3d._solve_dirichlet
    free = int(np.setdiff1d(np.arange(mesh.num_nodes), list(prescribed))[0])

    def moved(stiffness, rhs, fixed_values):
        increment = np.array(solve(stiffness, rhs, fixed_values), dtype=float)
        increment[free] += 1e-9 * RISE
        return increment

    monkeypatch.setattr(thermal3d, "_solve_dirichlet", moved)
    with pytest.raises(ValueError, match="free residual"):
        solve_steady_heat_3d(mesh, thermal_conductivity=1.0, prescribed_temperature=prescribed)


def test_one_reaction_scaled_by_1_plus_1e_6_fails_the_heat_balance_test(monkeypatch):
    mesh, prescribed = rise_problem()
    assemble = thermal3d._assemble_stiffness_3d
    node = int(np.unique(np.asarray(mesh.boundary["x1"]).ravel())[0])

    def scaled(mesh_, k):
        stiffness = assemble(mesh_, k).tocsr().copy()
        start, stop = stiffness.indptr[node], stiffness.indptr[node + 1]
        stiffness.data[start:stop] *= 1 + 1e-6                                   # that node's reaction alone
        return stiffness

    monkeypatch.setattr(thermal3d, "_assemble_stiffness_3d", scaled)
    with pytest.raises(ValueError, match="heat balance"):
        solve_steady_heat_3d(mesh, thermal_conductivity=1.0, prescribed_temperature=prescribed)
