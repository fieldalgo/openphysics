# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verify pointwise constitutive recovery independently of plane clipping."""
import numpy as np
import pytest

from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d
from test_bonded_thermoelasticity3d import BOND, layer_pair


@pytest.mark.parametrize("quadratic,midpoint_temperature", [(False, False), (True, False), (True, True)])
def test_pointwise_physical_stress_including_nonuniform_thermal_strain(quadratic, midpoint_temperature):
    linear = box_mesh(.75, .5, .25, 2, 1, 1)
    solid = QuadraticMesh3D.from_mesh(linear) if quadratic else linear
    xyz = solid.nodes
    young, nu, alpha = 120., .25, .008
    mu = young / (2 * (1 + nu))
    lam = young * nu / ((1 + nu) * (1 - 2 * nu))
    a = np.array([[.03, -.07, .13], [-.1, .1, .2], [-.04, .04, -.06]])
    # A linear deformation superposed on a true quadratic x-displacement.
    u = xyz @ a.T
    if quadratic:
        u[:, 0] += xyz[:, 0]**2 + xyz[:, 1] * xyz[:, 2]
    held = {(i, j): u[i, j] for i in range(len(u)) for j in range(3)}

    def rise(xyz):
        x, y, z = xyz.T
        return 7*x + 3*y - 2*z + (x*y + 2*z*z if midpoint_temperature else 0)

    temp_xyz = xyz if midpoint_temperature else linear.nodes
    temperature = np.array([300 + scale * rise(temp_xyz) for scale in (1., 2.)])
    history = solve_thermoelasticity_history_3d(
        solid, time=[0., 1.], temperature=temperature, stress_free_temperature=300.,
        linear_expansion_coefficient=alpha, youngs_modulus=young, poisson_ratio=nu,
        prescribed_displacement=held)
    points = np.array([[0., .3, .2, .5], [.12, .23, .34, .31], [0., 1., 0., 0.]])
    elements = np.array([0, 7, 7])
    xq = np.einsum("ea,eai->ei", points, linear.nodes[linear.tets[elements]])
    grad = np.tile(a, (len(xq), 1, 1))
    if quadratic:
        grad[:, 0] += np.column_stack((2*xq[:, 0], xq[:, 2], xq[:, 1]))
    strain = (grad + grad.swapaxes(1, 2)) / 2

    # The same fixed geometry is used for all rows and remains independent of
    # both the caller's mesh/temperature and the mutable public result arrays.
    old_metrics = [step.stress.copy() for step in history.steps]
    assert history.steps[0]._section_field.mesh is history.steps[1]._section_field.mesh
    linear.nodes[:] = 10.
    linear.tets[:] = 0
    temperature[:] = 999
    for scale, step, mean in zip((1., 2.), history.steps, old_metrics):
        step.displacement[:] = 42
        step.stress[:] = -1
        step.strain[:] = 3
        field = step._section_field
        elastic = strain - (scale * alpha * rise(xq))[:, None, None] * np.eye(3)
        exact = 2 * mu * elastic + lam * np.trace(elastic, axis1=1, axis2=2)[:, None, None] * np.eye(3)
        np.testing.assert_allclose(field.stress_at(elements, points), exact, atol=3e-13)
        # A positive degree-two tetrahedral rule exactly averages the stress
        # for both displacement spaces and either temperature resolution.
        bary = (1 - 1 / np.sqrt(5)) / 4 + np.eye(4) / np.sqrt(5)
        ids = np.repeat(np.arange(len(mean)), 4)
        at_quad = field.stress_at(ids, np.tile(bary, (len(mean), 1)))
        np.testing.assert_allclose(at_quad.reshape(-1, 4, 3, 3).mean(axis=1), mean, atol=3e-13)


@pytest.mark.parametrize("quadratic", [False, True])
def test_pointwise_stress_preserves_sub_ulp_elastic_extension(quadratic):
    mesh = layer_pair(1., 1., [.5, .5], 1, 1, 1)
    if quadratic:
        mesh = QuadraticMesh3D.from_mesh(mesh)
    offset, extension, k = 2.**18, 2.**-12, 1e-30
    held = {(i, a): offset for side in ("lower_z0", "upper_z1") for i in mesh.boundary[side]
            for a in range(3)}
    for i in mesh.boundary["upper_z1"]:
        held[i, 2] += extension
    state = solve_elasticity_3d(mesh, youngs_modulus=1., poisson_ratio=0.,
                                prescribed_displacement=held, interface_normal_stiffness={BOND: k},
                                interface_tangential_stiffness={BOND: k})
    # The body strains are much smaller than one ulp of world displacement.
    # A spring in series with a unit area, unit length bar transmits k*d/(1+k).
    regions = mesh.linear_mesh.regions if quadratic else mesh.regions
    for region in np.unique(regions):
        body_nodes = np.unique(mesh.tets[regions == region])
        assert np.ptp(state.displacement[body_nodes, 2]) == 0
    field = state._section_field
    ids = np.arange(len(field.mesh.tets))
    points = np.tile([.1, .3, .4, .2], (len(ids), 1))
    np.testing.assert_allclose(field.stress_at(ids, points)[:, 2, 2],
                               extension * k / (1+k), rtol=3e-12, atol=0.)


def test_unbonded_p1_rigid_translation_gives_zero_cell_and_point_stress():
    mesh = box_mesh(.73, .51, .37, 2, 2, 1)
    offset = [.8e8, -1.5e7, 9.e6]
    fixed = {(i, j): offset[j] for i in range(mesh.num_nodes) for j in range(3)}
    state = solve_elasticity_3d(mesh, youngs_modulus=70.e9, poisson_ratio=.27, prescribed_displacement=fixed)
    np.testing.assert_array_equal(state.stress, 0.)
    ids = np.arange(mesh.num_tets)
    stress = state._section_field.stress_at(ids, np.tile([.1, .2, .3, .4], (len(ids), 1)))
    np.testing.assert_array_equal(stress, state.stress)
