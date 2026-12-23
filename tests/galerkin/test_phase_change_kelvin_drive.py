# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Phase change driven by a small temperature difference at a Kelvin level: the answer does not depend on it.

A strip at 300 K melts from one end, which convects to 300 K + dT. The melting range is 0.1 dT and the latent
heat scales with dT, so in theta = (T - 300 K) / dT the problem is the same for every dT. Newton's target was
measured against conduction and convection at the absolute temperature (about h x 300 K) while the drive is
h dT: below about 1e-4 K a step met the target long before it was solved, and the liquid fraction was off by
3e-2 to 4e-2, with the melted total right (no balance saw it). The target is now measured against the terms as
they drive the step, with the absolute terms only in the rounding floor, and a stall stops a step only at real
rounding. The fraction then follows the resolution eps 300 K / (0.1 dT) (measured: 5.1e-8 at 1e-5 K, 5.8e-7 at
1e-6 K). Where that resolution is worse than 1e-6 (dT of 1e-7 K and below at 300 K) the melting range is refused.
"""
import numpy as np
import pytest

from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.phase_change import solve_phase_change_heat, solve_phase_change_heat_regions

STRIP = rectangle_mesh(1.0, 0.1, 20, 1)
TIMES = np.linspace(0.0, 2.0, 41)
DIFFERENCES = [1e3, 1e2, 1e1, 1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8]


def _material(level, difference):
    return {"thermal_conductivity": 1.0, "volumetric_heat_capacity": 1.0, "volumetric_latent_heat": difference,
            "solidus_temperature": level + 0.45 * difference, "liquidus_temperature": level + 0.55 * difference}


def _one(level, difference):
    return solve_phase_change_heat(STRIP, **_material(level, difference), time=TIMES,
                                   initial_temperature=np.full(STRIP.num_nodes, level), prescribed_temperature={},
                                   convection={"left": (5.0, level + difference)})


def _regions(level, difference):
    mesh = Mesh(STRIP.nodes, STRIP.triangles, STRIP.boundary, STRIP.boundary_edges,
                regions=np.zeros(len(STRIP.triangles), dtype=int), region_names=["metal"])
    return solve_phase_change_heat_regions(mesh, regions={"metal": _material(level, difference)}, time=TIMES,
                                           initial_temperature=np.full(STRIP.num_nodes, level),
                                           prescribed_temperature={}, convection={"left": (5.0, level + difference)})


@pytest.mark.parametrize("solve", [_one, _regions], ids=["one material", "regions"])
def test_the_liquid_fraction_does_not_depend_on_the_drive_at_300_k(solve):
    scaled = solve(0.0, 1.0)
    assert float(np.asarray(scaled.liquid_fraction)[-1].sum()) == pytest.approx(42.0)     # it melts part way
    errors, refused = {}, []
    for difference in DIFFERENCES:
        try:
            result = solve(300.0, difference)
        except ValueError as error:
            assert "rounding" in str(error) and "liquid fraction" in str(error), str(error)
            refused.append(difference)
            continue
        errors[difference] = float(np.max(np.abs(np.asarray(result.liquid_fraction)
                                                 - np.asarray(scaled.liquid_fraction))))
    print("liquid fraction against the scaled answer:", {f"{d:g}": f"{e:.1e}" for d, e in errors.items()},
          "refused:", refused)
    assert all(e <= 1e-6 for e in errors.values()), errors
    assert refused == [1e-7, 1e-8] and min(errors) == 1e-6
