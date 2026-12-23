# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Phase change: the first prescribed temperature must equal the initial one, also for temperatures below 1 K.

Both are compared with a tolerance of 32 eps. Before the fix it was 32 eps of at least 1 K, so with
temperatures of about 1e-12 K (a rise measured from a reference, for example) a mismatch of 1e-3 of the rise
passed. It is now 32 eps of the largest temperature of the problem where that is below 1 K; above, it is unchanged.
"""
import numpy as np
import pytest

from galerkin.mesh import rectangle_mesh
from galerkin.phase_change import solve_phase_change_heat


@pytest.mark.parametrize("rise", [1.0, 1e-6, 1e-12])
def test_the_initial_temperature_agrees_with_the_prescribed_one(rise):
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    left = [int(i) for i in np.unique(mesh.boundary_edges["left"])]
    initial = np.where(mesh.nodes[:, 0] > 0, rise, 0.0)

    def solve(offset):
        return solve_phase_change_heat(
            mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, volumetric_latent_heat=0.0,
            solidus_temperature=2*rise, liquidus_temperature=3*rise, time=[0.0, 0.1, 0.2],
            initial_temperature=initial, prescribed_temperature={i: offset for i in left})

    with pytest.raises(ValueError, match="initial_temperature"):
        solve(1e-3*rise)
    solve(1e-16*rise)


@pytest.mark.parametrize("melting", [5.0, 1e-3])
def test_a_prescribed_oscillation_that_starts_at_rounding_noise_is_accepted(melting):
    """10 cos(2 t + pi/2) is 6e-16 at t = 0, beside an initial temperature of 0 (independent review, UN-1)."""
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    result = solve_phase_change_heat(
        mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, volumetric_latent_heat=0.0,
        solidus_temperature=melting, liquidus_temperature=2*melting, time=[0.0, 0.1, 0.2],
        initial_temperature=np.zeros(mesh.num_nodes),
        prescribed_temperature={int(i): lambda t: 10*np.cos(2*t + np.pi/2)
                                for i in np.unique(mesh.boundary_edges["left"])})
    assert np.min(result.temperature[-1]) < -1.0
