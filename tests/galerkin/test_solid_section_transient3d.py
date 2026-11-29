# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Time-indexed internal forces from the transient solid's elastic stress."""
import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D
from galerkin.structural_transient3d import solve_structural_transient_3d


def test_saved_section_force_and_moment_follow_an_axial_oscillator():
    nodes = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
    mesh = Mesh3D(nodes, np.array([[0, 1, 2, 3]]))
    held = {(i, j): 0. for i in range(4) for j in range(3) if (i, j) != (1, 0)}
    time = np.array([0., .15, .4, .52, .9])
    initial = np.zeros_like(nodes)
    initial[1, 0] = 1e-3
    result = solve_structural_transient_3d(mesh, youngs_modulus=12., poisson_ratio=0., mass_density=10.,
                                          time=time, prescribed_displacement=held, initial_displacement=initial,
                                          sample_indices=[0, 2, 4])
    # The one free axial DOF has M = rho/60 and K = E/6. Each midpoint
    # update advances its phase by 2 atan(omega dt/2).
    phase = np.r_[0., np.cumsum(2 * np.arctan(np.sqrt(12.) * np.diff(time) / 2))]
    mesh.nodes[:] += 20.  # the result retains the geometry used for the solve
    for i in result.sample_indices:
        cut = result.section_resultant(sample_index=i, position=[.25, 0., 0.], outward_normal=[2., 0., 0.])
        area = .5 * .75**2
        force = area * 12. * initial[1, 0] * np.cos(phase[i])
        np.testing.assert_allclose(cut.area, area, rtol=1e-12)
        np.testing.assert_allclose(cut.centroid, [.25, .25, .25], atol=2e-13)
        np.testing.assert_allclose(cut.force, [force, 0., 0.], atol=1e-13)
        np.testing.assert_allclose(cut.bending_moment, [0., .25 * force, -.25 * force], atol=1e-13)
        assert abs(cut.torsional_moment) < 1e-13
    for missing in (1, True, 2.5):
        with pytest.raises(ValueError, match="sample_index"):
            result.section_resultant(sample_index=missing, position=[.25, 0., 0.], outward_normal=[1., 0., 0.])
