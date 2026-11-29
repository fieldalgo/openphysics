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


def consistent_mass(mesh, rho_c):
    """The P1 consistent mass, assembled here: rho c V / 20 (1 + delta_ij) on each tetrahedron."""
    mass = np.zeros((mesh.num_nodes, mesh.num_nodes))
    local = (np.ones((4, 4)) + np.eye(4)) / 20
    for tet, volume in zip(mesh.tets, mesh.volumes()):
        mass[np.ix_(tet, tet)] += rho_c * volume * local
    return mass


def test_the_reported_storage_follows_the_temperatures_into_the_subnormal_range():
    """The same relaxation about 0 K, so that the reported temperatures keep the subnormal increments
    (about 300 K they round away). On every interval the reported storage rate equals M (T1 - T0) / dt
    with M assembled here, within 1e-9 of the interval's largest storage and 8 subnormal ulps: a wrong
    time step or a wrong reported storage in the subnormal tail (interval 92 still stores 8e-321 W)
    shows up.

    Its limits: the check has teeth through interval 92 only, since from interval 93 on the storage is
    exactly 0 and a wrong factor on it changes nothing; and it holds the storage, not the temperatures,
    so a solve with a wrong step from interval 92 on that keeps its own storage consistent is held by
    the heater tests elsewhere, not here."""
    side, rho_c = 1e-4, 1.63e6
    mesh = box_mesh(side, side, side, 3, 3, 3)
    times = np.concatenate([[0.0, 1e-3], np.geomspace(1e-2, 1e5, 150)])
    fixed = {int(n): 0.0 for n in mesh.boundary["z0"]}
    result = solve_transient_heat_3d(
        mesh, thermal_conductivity=130.0, volumetric_heat_capacity=rho_c, time=times,
        initial_temperature=np.zeros(mesh.num_nodes), prescribed_temperature=fixed,
        heat_source_density=lambda t: 1e12 if t < 1e-3 else 0.0)
    temperature, dt = result.temperature, np.diff(times)
    expected = (consistent_mass(mesh, rho_c) @ (temperature[1:] - temperature[:-1]).T).T / dt[:, None]
    assert np.abs(expected[92]).max() > 0, "the check reaches into the subnormal tail"
    for i in range(len(dt)):
        allowed = 1e-9 * np.abs(expected[i]).max() + 8 * 5e-324
        assert np.abs(result.heat_storage_rate[i] - expected[i]).max() <= allowed, i


@pytest.mark.parametrize(("residual", "scale", "failed"), [
    (1e-299, 1e-290, True),      # far above the floor, a small normal scale: still refused
    (1e-301, 1e-290, False),
    (1e-9, 1.0, True),
    (1e-317, 1e-314, True),      # a subnormal scale: the floor is 1e-10 * tiny, about 2.2e-318
    (2e-323, 1.452e-313, False),  # interval 92 of the relaxation above
    (1e-320, 0.0, False),
    (0.0, np.inf, True),         # a nonfinite scale still fails
    (0.0, np.nan, True),
    (np.nan, 1.0, True),         # and so does a nonfinite residual (the solve raises before, too)
])
def test_free_residual_floor_is_not_a_blanket_pass(residual, scale, failed):
    assert free_residual_failed(np.array([residual, -residual / 2]), scale) is failed


def test_one_nonfinite_residual_entry_fails():
    assert free_residual_failed(np.array([np.nan, 1e-30]), 1.0) is True
    assert free_residual_failed(np.array([1e-30, np.inf]), 1.0) is True


def test_the_largest_residual_counts_whatever_its_sign():
    assert free_residual_failed(np.array([-1e-9, 1e-12]), 1.0) is True
    assert free_residual_failed(np.array([1e-12, -1e-9]), 1.0) is True
    assert free_residual_failed(np.array([-1e-11, 1e-12]), 1.0) is False
