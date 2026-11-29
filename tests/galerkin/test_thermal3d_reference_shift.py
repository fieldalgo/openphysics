# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady 3D heat solves for the increment from each component's reference temperature.

A Dirichlet-only solve used to work in absolute temperature. At T ~ 300 K the rounding of
K T (about eps |K| |T| per row) summed over the fixed rows left a reaction imbalance near
1e-15 W, so a small load failed the normalized heat balance gate (1e-10): 1 W/m^3 in a
10 x 10 x 1 mm plate (load 1e-7 W) gave a balance of 1.15e-8 and was refused, while the same
solve shifted to 0 K gave 6.6e-17. The 2D steady and transient 3D solvers already solve for
the increment; the steady 3D solver now does too, with or without natural boundary data.

Checks (pre-registered):

- small loads at 300 K pass with relative_conservation_residual <= 1e-14 and a reaction that
  returns the generated heat to a relative 1e-12, and equal the 0 K solve plus 300 K to
  1e-12 max|T|;
- the heat stage of a 3D Joule problem with a conductivity ratio of 1e4 and 1e6 (Joule heat
  2e-7 and 2e-9 W) passes with a balance <= 1e-14 (it was 8.3e-9 and 3.4e-7);
- a genuinely unbalanced system is still refused: a hidden non-conservative sink of 1e-6 of
  the stiffness diagonal fails the heat balance gate at 300 K and at 0 K.
"""

import numpy as np
import pytest
import scipy.sparse as sp

import galerkin.thermal3d as thermal3d
from galerkin import box_mesh
from galerkin.electric3d import solve_steady_electric_3d
from galerkin.kernels import dirichlet_from_faces
from galerkin.thermal3d import solve_steady_heat_3d

PLATE = (10e-3, 10e-3, 1e-3)                    # m


def plate(nz=2):
    return box_mesh(*PLATE, 10, 10, nz)


def _balanced(result, tolerance=1e-14):
    load, reaction = result.generated_heat_rate.sum(), result.reaction_heat_rate.sum()
    assert result.relative_conservation_residual <= tolerance, result.relative_conservation_residual
    assert abs(load + reaction) <= 1e-12 * abs(load), (load, reaction)


@pytest.mark.parametrize("source", [1.0, 1e-3])
def test_a_small_load_at_room_temperature_balances_like_the_shifted_solve(source):
    mesh = plate()
    hot = solve_steady_heat_3d(mesh, thermal_conductivity=1.0, heat_source_density=source,
                               prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 300.0}))
    cold = solve_steady_heat_3d(mesh, thermal_conductivity=1.0, heat_source_density=source,
                                prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 0.0}))
    _balanced(hot)
    _balanced(cold)
    assert np.max(np.abs(hot.temperature - (cold.temperature + 300.0))) <= 1e-12 * 300.0
    assert np.array_equal(hot.generated_heat_rate, cold.generated_heat_rate)


@pytest.mark.parametrize("ratio", [1e4, 1e6])
def test_the_heat_stage_of_a_high_contrast_joule_problem_balances(ratio):
    mesh = plate(nz=1)
    centroid_x = mesh.nodes[mesh.tets].mean(axis=1)[:, 0]
    sigma = np.where(centroid_x < 0.5 * PLATE[0], 1e6, 1e6 / ratio)
    electric = solve_steady_electric_3d(mesh, electrical_conductivity=sigma,
                                        prescribed_electric_potential={"x0": 0.0, "x1": 1e-3})
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=1.0, heat_source_density=electric.joule_power_density,
                                prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 300.0}))
    _balanced(heat)
    assert heat.generated_heat_rate.sum() < 1e-6       # the regime that was refused


@pytest.mark.parametrize("reference", [300.0, 0.0])
def test_a_non_conservative_system_is_still_refused(monkeypatch, reference):
    assemble = thermal3d._assemble_stiffness_3d

    def leaky(mesh, k):
        stiffness = assemble(mesh, k).tocsr()
        return stiffness + sp.diags(1e-6 * stiffness.diagonal())     # a hidden heat sink

    monkeypatch.setattr(thermal3d, "_assemble_stiffness_3d", leaky)
    mesh = plate()
    with pytest.raises(ValueError, match="heat balance"):
        solve_steady_heat_3d(mesh, thermal_conductivity=1.0, heat_source_density=1.0,
                             prescribed_temperature=dirichlet_from_faces(mesh, {"z0": reference}))
