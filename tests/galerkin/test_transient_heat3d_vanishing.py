# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A long relaxation whose heat flows decay into the subnormal range.

A 1 ms pulse is followed by a geometric time grid to 1e5 s. With z0 fixed at the initial
temperature, the excess decays toward exactly zero, and the free residual test compared
subnormal rounding against 1e-10 of a subnormal scale. It stopped with "transient heat
solve failed the free residual tolerance on interval 92" at t = 188 s. The scale now has the
floor of the smallest normal double (as the 3D steady and the electric solves have), so the
threshold is never below 1e-10 * tiny, about 2.2e-318 W. Above the floor nothing changes.
"""
import numpy as np
import pytest

from galerkin import box_mesh
from galerkin._thermal3d import free_residual_failed
from galerkin.transient_heat3d import solve_transient_heat_3d

TINY = np.finfo(float).tiny


def test_relaxation_into_subnormal_flows_runs_to_the_end():
    side = 1e-4
    mesh = box_mesh(side, side, side, 3, 3, 3)
    times = np.concatenate([[0.0, 1e-3], np.geomspace(1e-2, 1e5, 150)])
    fixed = {int(n): 300.0 for n in mesh.boundary["z0"]}
    result = solve_transient_heat_3d(
        mesh, thermal_conductivity=130.0, volumetric_heat_capacity=1.63e6, time=times,
        initial_temperature=np.full(mesh.num_nodes, 300.0), prescribed_temperature=fixed,
        heat_source_density=lambda t: 1e12 if t < 1e-3 else 0.0)
    assert len(result.time) == len(times)
    excess = result.temperature - 300.0
    assert excess[1].max() > 30.0                                    # the pulse heated it
    np.testing.assert_allclose(result.temperature[-1], 300.0, rtol=0, atol=1e-12)   # it relaxed
    stored = result.stored_heat - result.stored_heat[-1]
    assert np.all(np.diff(stored[1:]) <= 1e-12 * stored[1])          # after the pulse it only cools
    # The per-interval ledger, generation + reaction - outward - storage, closes to within the
    # free residual (which the solve bounds at 1e-10 of its scale) and the rounding of the sums.
    free = np.ones(mesh.num_nodes, dtype=bool)
    free[list(fixed)] = False
    rates = (result.generated_heat_rate, result.reaction_heat_rate, -result.outward_prescribed_heat_rate,
             -result.outward_convective_heat_rate, -result.heat_storage_rate)
    imbalance = np.abs(sum(r.sum(axis=1) for r in rates))
    throughput = sum(np.abs(r).sum(axis=1) for r in rates)
    free_residual = np.abs(result.residual_heat_rate[:, free]).sum(axis=1)
    assert np.all(imbalance <= free_residual + 64 * np.finfo(float).eps * throughput + 1e-10 * TINY)


@pytest.mark.parametrize(("residual", "scale", "failed"), [
    (1e-299, 1e-290, True),      # far above the floor, a small normal scale: still refused
    (1e-301, 1e-290, False),
    (1e-9, 1.0, True),
    (1e-317, 1e-314, True),      # a subnormal scale: the floor is 1e-10 * tiny, about 2.2e-318
    (2e-323, 1.452e-313, False),  # interval 92 of the relaxation above
    (1e-320, 0.0, False),
    (0.0, np.inf, True),         # a nonfinite scale still fails
    (0.0, np.nan, True),
])
def test_free_residual_floor_is_not_a_blanket_pass(residual, scale, failed):
    assert free_residual_failed(np.array([residual, -residual / 2]), scale) is failed
