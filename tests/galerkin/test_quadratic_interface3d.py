# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Exact trace work, mixed perfect/spring supports and stiffness limits for Tet10."""
from unittest.mock import patch

import numpy as np
import pytest

from galerkin import _elasticity3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d
from test_bonded_thermoelasticity3d import BOND, layer_pair


def springs(pair, normal, tangent):
    return dict(interface_normal_stiffness={pair: normal}, interface_tangential_stiffness={pair: tangent})


def clamp(nodes, value=0.):
    return {(node, axis): value for node in nodes for axis in range(3)}


def test_quadratic_jump_facet_forces_and_third_degree_moment():
    mesh = QuadraticMesh3D.from_mesh(layer_pair(1., 1., [.5, .5], 2, 2, 1))
    fixed = clamp(range(mesh.num_nodes))
    top = np.unique(mesh.tets[mesh.linear_mesh.regions == 1])
    for node in top:
        x = mesh.nodes[node, 0]
        fixed[node, 0], fixed[node, 2] = x**2, 2*x**2
    result = solve_elasticity_3d(mesh, youngs_modulus=1., poisson_ratio=0., prescribed_displacement=fixed,
                                 **springs(BOND, 2., 3.))
    origin = [0., 0., .5]
    for tag, sign in zip(BOND, (1., -1.)):
        faces = mesh.tagged_faces[tag]
        rows = np.flatnonzero(mesh.nodes[faces, 0].min(axis=1) >= .5)
        cut = result.bond_resultant(tag, face_indices=rows, position=origin)
        # On the lower trace t=(3,0,4)x², so the cut includes both x²
        # and x³ moments and all six shape functions on each triangle.
        i2, i3 = (1.-.5**3)/3, (1.-.5**4)/4
        np.testing.assert_allclose(cut.force, sign*np.array([3*i2, 0., 4*i2]), atol=4e-15, rtol=0.)
        np.testing.assert_allclose(cut.moment, sign*np.array([2*i2, -4*i3, -1.5*i2]), atol=4e-15, rtol=0.)
        np.testing.assert_array_equal(cut.outward_normal, [0., 0., sign])
        assert cut.normal_force == pytest.approx(4*i2, abs=4e-15)
        assert cut.area == .5
        shift = np.array([2., -4., .5])
        shifted = result.bond_resultant(tag, face_indices=rows, position=origin+shift)
        np.testing.assert_allclose(shifted.moment, cut.moment-np.cross(shift,cut.force), atol=4e-15, rtol=0.)
    lower = mesh.boundary[BOND[0]]
    np.testing.assert_allclose(result.reaction_force[lower], -result.bond_force[lower], rtol=0., atol=0.)


def three_blocks():
    block = box_mesh(1., 1., .25, 2, 1, 1)
    tags = {f"b{i}_{tag}": faces+i*block.num_nodes
            for i in range(3) for tag, faces in block.tagged_faces.items()}
    mesh = Mesh3D(np.vstack([block.nodes + [0., 0., .25*i] for i in range(3)]),
                  np.vstack([block.tets + i*block.num_nodes for i in range(3)]), tagged_faces=tags)
    return QuadraticMesh3D.from_mesh(mesh)


def test_perfect_and_finite_in_series_with_only_one_exterior_support():
    mesh = three_blocks()
    tie, finite = ("b0_z1","b1_z0"), ("b2_z0","b1_z1")
    fixed = clamp(mesh.boundary["b0_z0"])
    state = solve_elasticity_3d(mesh, youngs_modulus=1., poisson_ratio=0., prescribed_displacement=fixed,
                                traction={"b2_z1": [0., 0., 1.]}, bonded_interfaces=[tie],
                                **springs(finite, 2., 3.))
    dz = mesh.nodes[:,2].copy()
    dz[np.unique(mesh.tets[2*len(mesh.tets)//3:])] += .5
    np.testing.assert_allclose(state.displacement[:,2], dz, rtol=5e-14, atol=5e-14)
    np.testing.assert_allclose(state.stress[:,2,2], 1., rtol=6e-14)
    np.testing.assert_allclose(state.reaction_force.sum(axis=0), [0.,0.,-1.], atol=4e-14)
    for tag, sign in ((tie[0],1), (tie[1],-1), (finite[0],-1), (finite[1],1)):
        rows = np.flatnonzero(mesh.nodes[mesh.tagged_faces[tag],0].min(axis=1) >= .5)
        load = state.bond_resultant(tag, face_indices=rows, position=[.5,.5,.375])
        np.testing.assert_allclose(load.force, [0.,0.,.5*sign], atol=3e-14, rtol=0.)
        np.testing.assert_allclose(load.moment, [0.,-.125*sign,0.], atol=3e-14, rtol=0.)


def test_finite_facets_keep_their_traction_next_to_a_perfectly_tied_edge():
    base = layer_pair(1., 1., [.5, .5], 2, 1, 1)
    tags = dict(base.tagged_faces)
    for side in BOND:
        triangles = tags.pop(side)
        left = base.nodes[triangles, 0].mean(axis=1) < .5
        tags[side+"_left"], tags[side+"_right"] = triangles[left], triangles[~left]
    mesh = QuadraticMesh3D.from_mesh(Mesh3D(base.nodes, base.tets, regions=base.regions,
                                     region_names=base.region_names, tagged_faces=tags))
    tie = tuple(tag+"_left" for tag in BOND)
    finite = tuple(tag+"_right" for tag in BOND)
    fixed = clamp(range(mesh.num_nodes))
    for node in np.unique(mesh.tets[base.regions == 1]):
        fixed[node, 2] = max(mesh.nodes[node, 0] - .5, 0.)**2
    for node in mesh.boundary[tie[1]]:
        for axis in range(3):
            del fixed[node, axis]
    result = solve_elasticity_3d(mesh, youngs_modulus=2., poisson_ratio=.25, prescribed_displacement=fixed,
                                 bonded_interfaces=[tie], **springs(finite, 3., 4.))
    # The finite jump is (x−1/2)². The two patch laws share vertices and
    # an edge midpoint. Only the finite facet traction enters its integral.
    for tag, sign in zip(finite, (1, -1)):
        measure = result.bond_resultant(tag, position=[.5, .5, .5])
        np.testing.assert_allclose(measure.force, [0., 0., sign/8], rtol=0., atol=1e-15)
        np.testing.assert_allclose(measure.moment, [0., -sign*3/64, 0.], rtol=0., atol=1e-15)
    with pytest.raises(ValueError, match="junction"):
        result.bond_resultant(tie[0], position=[.5, .5, .5])


@pytest.mark.parametrize("stiffness", [1e-50, 1e50])
def test_support_translation_and_repeated_thermal_solves_with_stiffness_contrast(stiffness):
    mesh = QuadraticMesh3D.from_mesh(layer_pair(1., 1., [.5, .5], 1, 1, 1))
    offset, extension = 2.**18, 2.**-12
    fixed = clamp(mesh.boundary["lower_z0"], offset)
    fixed.update(clamp(mesh.boundary["upper_z1"], offset))
    for node in mesh.boundary["upper_z1"]:
        fixed[node,2] += extension
    expected = extension/(1. + 1./stiffness)
    with patch.object(_elasticity3d, "splu", wraps=_elasticity3d.splu) as factors:
        history = solve_thermoelasticity_history_3d(
            mesh, time=[0., 1.], temperature=np.full((2,mesh.linear_mesh.num_nodes),300.),
            stress_free_temperature=300., linear_expansion_coefficient=0., youngs_modulus=1.,
            poisson_ratio=0., prescribed_displacement=fixed, **springs(BOND, stiffness, stiffness))
    assert factors.call_count == 1
    for result in history.steps:
        load = result.bond_resultant(BOND[0], position=[0.,0.,.5])
        np.testing.assert_allclose([load.normal_force, result.reaction_force[mesh.boundary["upper_z1"],2].sum()],
                                   expected, rtol=2e-10, atol=0.)
        np.testing.assert_allclose(result.stress[:,2,2], expected, rtol=2e-10, atol=0.)


def test_unresolvable_weak_support_and_duplicate_held_midpoint_are_rejected():
    mesh = QuadraticMesh3D.from_mesh(layer_pair(1., 1., [.5,.5], 1,1,1))
    fixed = clamp(mesh.boundary["lower_z0"])
    with pytest.raises(ValueError, match="singular|equilibrium|unresolved"):
        solve_elasticity_3d(mesh, youngs_modulus=1., poisson_ratio=0., prescribed_displacement=fixed,
                            traction={"upper_z1": [0.,0.,1.]}, **springs(BOND, 1e-25, 1e-25))
    top = mesh.tagged_faces[BOND[0]][0,3]
    others = mesh.boundary[BOND[1]]
    bottom, = others[np.all(mesh.nodes[others] == mesh.nodes[top],axis=1)]
    fixed[top,2] = fixed[bottom,2] = 0.
    with pytest.raises(ValueError, match="multiple supports"):
        solve_elasticity_3d(mesh, youngs_modulus=1., poisson_ratio=0., prescribed_displacement=fixed,
                            bonded_interfaces=[BOND])
