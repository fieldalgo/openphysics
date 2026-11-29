# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""End-to-end transfer of a DC pulse and vertex temperatures into a quadratic joint."""
import numpy as np

from elastic_interface_heater_3d import heater, mean_patch_jump, solve_heater_interfaces


def test_pulse_and_cooldown_recover_the_small_finite_joint_moment():
    time = np.arange(129) / 64
    mesh, temperature, power, finite, perfect = solve_heater_interfaces(
        time, nx=6, ny=4, nz=3, sample_indices=[0, 64, 128], quadratic=True)
    assert temperature.shape == (129, mesh.linear_mesh.num_nodes)
    np.testing.assert_allclose(np.diff(time) @ power, 2., atol=1e-9, rtol=0.)
    tip, loads = heater.measure_heater_patch(mesh, finite)
    assert tip[0] == 0.
    np.testing.assert_allclose(mean_patch_jump(mesh, perfect), 0., atol=1e-15, rtol=0.)

    # Independent continuum-in-space approximations at the same 1/64 s thermal step:
    # the fourth-order brick switch-off moment and the refined quadratic
    # tetrahedral cooldown, displacement, and shear results in the user guide.
    moments = np.array([load.moment[1] for load in loads]) * 1e3  # N mm
    np.testing.assert_allclose(moments[1:], [-.0297323, .00327598], rtol=.05)
    np.testing.assert_allclose(tip[1] * 1e6, -.386097, rtol=.025)
    np.testing.assert_allclose(loads[1].force[0], -.521394, rtol=.015)
    assert loads[2].force[0] > 0.
