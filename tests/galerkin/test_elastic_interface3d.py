# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Analytical forces, work and displacements of a reversible elastic interface."""
import numpy as np
import pytest

from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d
from test_bonded_thermoelasticity3d import BOND, layer_pair


LENGTH, WIDTH = 0.04, 0.02
DEPTH = np.array([0.012, 0.008])
YOUNG = np.array([60e9, 120e9])
AREA = LENGTH * WIDTH
ROTATION = np.array([[2., 1., -2.], [-2., 2., -1.], [1., 2., 2.]]) / 3


def stiffness(normal, tangent, pair=BOND):
    return dict(interface_normal_stiffness={pair: normal}, interface_tangential_stiffness={pair: tangent})


def clamp(nodes):
    return {(node, axis): 0.0 for node in nodes for axis in range(3)}


@pytest.mark.parametrize(("kn", "kt"), [(2e9, 1e9), (2e11, 8e10), (2e15, 8e14)])
def test_rotated_interface_series_compliance_and_work(kn, kt):
    original = layer_pair(LENGTH, WIDTH, DEPTH, 4, 2, 2)
    faces = dict(original.tagged_faces)
    faces[BOND[1]] = np.roll(faces[BOND[1]][::-1], 1, axis=1)
    mesh = Mesh3D(original.nodes @ ROTATION.T, original.tets, regions=original.regions,
                  region_names=original.region_names, tagged_faces=faces)
    t = np.array([3e4, -2e4, -7.5e4])  # local shear stresses and normal stress (Pa)
    stress = np.array([[0., 0., t[0]], [0., 0., t[1]], [t[0], t[1], t[2]]])
    traction = {"upper_z1": ROTATION @ t}
    for layer in mesh.region_names:
        for axis, name in enumerate(("x", "y")):
            traction[f"{layer}_{name}1"] = ROTATION @ stress[:, axis]
            traction[f"{layer}_{name}0"] = -traction[f"{layer}_{name}1"]
    result = solve_elasticity_3d(
        mesh, youngs_modulus=dict(zip(mesh.region_names, YOUNG)), poisson_ratio=0.,
        prescribed_displacement=clamp(mesh.boundary["lower_z0"]), traction=traction, **stiffness(kn, kt),
    )
    # With nu=0, bulk engineering shear strain is tau/(E/2). The interface
    # adds an independent displacement jump in series between the two slopes.
    slopes = t * [2., 2., 1.] / YOUNG[:, None]
    jump = t / [kt, kt, kn]
    z = original.nodes[:, 2]
    upper = np.unique(mesh.tets[mesh.regions == 1])
    expected = z[:, None] * slopes[0]
    expected[upper] = DEPTH[0] * slopes[0] + jump + (z[upper] - DEPTH[0])[:, None] * slopes[1]
    np.testing.assert_allclose(result.displacement, expected @ ROTATION.T, rtol=1e-8, atol=2e-15)
    rotated_stress = ROTATION @ stress @ ROTATION.T
    np.testing.assert_allclose(result.stress, np.broadcast_to(rotated_stress, result.stress.shape),
                               rtol=1e-8, atol=1e-4)
    lower_trace, upper_trace = (mesh.boundary[tag] for tag in BOND)
    np.testing.assert_array_equal(mesh.nodes[lower_trace], mesh.nodes[upper_trace])
    measured_jump = result.displacement[upper_trace] - result.displacement[lower_trace]
    np.testing.assert_allclose(measured_jump, np.broadcast_to(ROTATION @ jump, measured_jump.shape),
                               rtol=1e-8, atol=1e-17)
    reference = ROTATION @ [LENGTH/2, WIDTH/2, DEPTH[0]]
    for sign, tag in zip((1, -1), BOND):
        load = result.bond_resultant(tag, position=reference)
        np.testing.assert_allclose(load.force, sign * AREA * (ROTATION @ t), rtol=1e-8, atol=1e-8)
        assert load.normal_force == pytest.approx(AREA * t[2], rel=1e-8)
        np.testing.assert_allclose(load.outward_normal, sign * ROTATION[:, 2], atol=1e-14)
        np.testing.assert_allclose(load.tangential_force, sign * AREA * (ROTATION[:, :2] @ t[:2]), atol=1e-8)
        np.testing.assert_allclose(load.moment, 0, atol=1e-9)
    bulk_energy = 0.5 * mesh.volumes() @ np.einsum("tij,tij->t", result.stress, result.strain)
    interface_energy = 0.5 * np.sum(result.bond_force[lower_trace] * measured_jump)
    assert bulk_energy == pytest.approx(0.5 * AREA * (DEPTH @ slopes) @ t, rel=1e-8, abs=0)
    assert interface_energy == pytest.approx(0.5 * AREA * jump @ t, rel=1e-8, abs=0)
    work = 0.5 * np.sum(result.applied_force * result.displacement)
    assert work == pytest.approx(bulk_energy + interface_energy, rel=1e-8, abs=0)


@pytest.mark.parametrize("kn", [2e9, 2e12, 2e15])
def test_constrained_thermal_history_drives_opening_and_compression(kn):
    mesh = layer_pair(LENGTH, WIDTH, DEPTH, 2, 1, 2)
    fixed = {(node, axis): 0.0 for node in range(mesh.num_nodes) for axis in (0, 1)}
    for tag in ("lower_z0", "upper_z1"):
        fixed.update({(node, 2): 0.0 for node in mesh.boundary[tag]})
    # In plane strain with nu=0, lateral restraints have no effect on sigma_zz.
    # First shrink the top layer, then heat both layers unequally, then cool.
    expansion = np.array([12e-6, 20e-6])
    temperature = np.array([[300., 300.], [300., 290.], [305., 330.], [300., 300.]])
    nodal = np.repeat(temperature, mesh.num_nodes // 2, axis=1)
    history = solve_thermoelasticity_history_3d(
        mesh, time=[0., 0.5, 1., 2.], temperature=nodal, stress_free_temperature=300.,
        linear_expansion_coefficient=dict(zip(mesh.region_names, expansion)), poisson_ratio=0.,
        youngs_modulus=dict(zip(mesh.region_names, YOUNG)), prescribed_displacement=fixed,
        **stiffness(kn, 1e12, BOND[::-1]),
    )
    # The free thermal length change plus the three elastic length changes sum to zero.
    compliance = np.sum(DEPTH / YOUNG) + 1/kn
    normal = -((temperature - 300) * expansion) @ DEPTH / compliance
    assert normal[1] > 0 > normal[2]
    for state, pressure in zip(history.steps, normal):
        a, b = (mesh.boundary[tag] for tag in BOND)
        np.testing.assert_allclose(state.stress[:, 2, 2], pressure, rtol=1e-8, atol=1e-3)
        np.testing.assert_allclose(state.displacement[b, 2] - state.displacement[a, 2], pressure/kn,
                                   rtol=1e-8, atol=1e-16)
        assert state.bond_force[a, 2].sum() == pytest.approx(AREA * pressure, rel=1e-8, abs=1e-8)
        assert state.reaction_force[mesh.boundary["upper_z1"], 2].sum() == pytest.approx(
            AREA * pressure, rel=1e-8, abs=1e-8)


def test_displacement_and_nonuniform_opening_converge_under_bending():
    # For q(x)=g*(x-L/2), sigma_zz=q, all other stresses zero. Thus d(u_z)/dz=q/E,
    # the interface jump is q/kn, and d(u_x)/dz=-d(u_z)/dx ensures zero shear strain.
    length, width, height, gradient = 1., 0.5, 0.25, 8.
    e0, e1, kn, kt = 2e6, 4e6, 5e6, 2e6
    errors = []
    for n in (1, 2, 4):
        box = layer_pair(length, width, [height, height], 4*n, 2*n, n)
        faces = dict(box.tagged_faces)
        traction = {}
        # Impose the exact mean of the prescribed normal pressure on each top facet.
        for i, tri in enumerate(faces.pop("upper_z1")):
            tag = f"top_{i}"
            faces[tag] = tri[None, :]
            traction[tag] = (0., 0., gradient * (box.nodes[tri, 0].mean() - length/2))
        mesh = Mesh3D(box.nodes, box.tets, regions=box.regions, region_names=box.region_names, tagged_faces=faces)
        state = solve_elasticity_3d(mesh, youngs_modulus={"lower": e0, "upper": e1}, poisson_ratio=0.,
                                    prescribed_displacement=clamp(mesh.boundary["lower_z0"]), traction=traction,
                                    **stiffness(kn, kt))
        x, _, z = mesh.nodes.T
        q = gradient * (x - length/2)
        exact = np.zeros_like(mesh.nodes)
        exact[:, 0], exact[:, 2] = -gradient*z**2/(2*e0), q*z/e0
        top = np.unique(mesh.tets[mesh.regions == 1])
        dz = z[top] - height
        compliance = height/e0 + 1/kn
        exact[top, 0] = -gradient * (height**2/(2*e0) + compliance*dz + dz**2/(2*e1))
        exact[top, 2] = q[top] * (compliance + dz/e1)
        a, b = (mesh.boundary[tag] for tag in BOND)
        expected_jump = q[a] / kn
        jump = state.displacement[b, 2] - state.displacement[a, 2]
        errors.append([np.linalg.norm(state.displacement - exact) / np.linalg.norm(exact),
                       np.linalg.norm(jump - expected_jump) / np.linalg.norm(expected_jump)])
    errors = np.asarray(errors)
    assert np.all(errors[1:] < 0.7 * errors[:-1]), errors
    assert np.all(errors[-1] < 0.025), errors


@pytest.mark.parametrize("relative_motion", [False, True])
def test_rigid_motions_prescribed_on_both_traces_work_and_nodal_forces(relative_motion):
    mesh = layer_pair(LENGTH, WIDTH, DEPTH, 4, 2, 1)
    center = np.array([LENGTH/2, WIDTH/2, DEPTH[0]])
    r = mesh.nodes - center
    # A common infinitesimal translation and rotation have zero strain and jump.
    imposed = [1e-5, -2e-5, 3e-5] + np.cross([0.0003, 0.0004, -0.0002], r)
    shift = np.array([2e-6, -3e-6, 5e-6]) * relative_motion
    rotation = np.array([4e-4, -3e-4, 2e-4]) * relative_motion
    upper = np.unique(mesh.tets[mesh.regions == 1])
    imposed[upper] += shift + np.cross(rotation, r[upper])
    kn, kt = 3e10, 7e9
    state = solve_elasticity_3d(
        mesh, youngs_modulus=4e9, poisson_ratio=0.25,
        prescribed_displacement={(node, axis): u for node, vector in enumerate(imposed) for axis, u in enumerate(vector)},
        traction={"lower_x0": (7e6, 0, 0)}, **stiffness(kn, kt),
    )
    np.testing.assert_allclose(state.stress, 0, atol=2e-7)
    np.testing.assert_allclose(state.reaction_force, -state.applied_force - state.bond_force, rtol=1e-12, atol=2e-10)
    np.testing.assert_allclose(state.residual_force, state.reaction_force + state.bond_force, rtol=1e-12, atol=2e-10)
    load = state.bond_resultant(BOND[0], position=center)
    ix, iy = AREA * LENGTH**2/12, AREA * WIDTH**2/12  # integrals of x² and y² about the face center
    expected_moment = [kn * rotation[0] * iy, kn * rotation[1] * ix, kt * rotation[2] * (ix + iy)]
    np.testing.assert_allclose(load.force, AREA * np.array([kt, kt, kn]) * shift, rtol=1e-11, atol=2e-10)
    np.testing.assert_allclose(load.moment, expected_moment, rtol=1e-11, atol=1e-11)
    expected_energy = 0.5 * (AREA * np.dot([kt, kt, kn], shift**2) + np.dot(rotation, expected_moment))
    # Both bodies move rigidly, so all the imposed work is spring energy.
    work = 0.5 * np.sum((state.reaction_force + state.applied_force) * imposed)
    assert work == pytest.approx(expected_energy, rel=1e-10, abs=1e-15)


@pytest.mark.parametrize("mode", ["confined_normal", "shear"])
def test_zero_thickness_equivalent_to_resolved_adhesive_layer(mode):
    # Same film idealization as the heater example. A laterally confined film
    # uses the longitudinal modulus for normal loading and G for simple shear.
    h0, film_thickness, h1 = 0.0015, 25e-6, 0.0005
    young = {"lower": 300e9, "film": 100e6, "upper": 130e9}
    poisson = {"lower": 0.22, "film": 0.25, "upper": 0.28}
    shear = {tag: e / (2 * (1 + poisson[tag])) for tag, e in young.items()}
    axial = {tag: e * (1 - poisson[tag]) / ((1 + poisson[tag]) * (1 - 2*poisson[tag])) for tag, e in young.items()}
    kn, kt = axial["film"] / film_thickness, shear["film"] / film_thickness
    split = layer_pair(0.01, 0.008, [h0, h1], 4, 2, 2)
    box = box_mesh(0.01, 0.008, 3., 4, 2, 6)
    nodes = box.nodes.copy()
    nodes[:, 2] = np.interp(nodes[:, 2], [0, 1, 2, 3], [0., h0, h0 + film_thickness, h0 + film_thickness + h1])
    region = box.nodes[box.tets, 2].mean(axis=1).astype(int)
    resolved = Mesh3D(nodes, box.tets, regions=region, region_names=["lower", "film", "upper"],
                      tagged_faces=box.tagged_faces)
    axis = 2 if mode == "confined_normal" else 0
    stress = -5e5 if mode == "confined_normal" else 2e5
    modulus = axial if mode == "confined_normal" else shear
    displacements = []
    for mesh in (resolved, split):
        explicit = mesh is resolved
        top = "z1" if explicit else "upper_z1"
        bottom = "z0" if explicit else "lower_z0"
        load = {top: np.eye(3)[axis] * stress}
        fixed = clamp(mesh.boundary[bottom])
        if mode == "confined_normal":
            fixed.update({(i, a): 0.0 for i in range(mesh.num_nodes) for a in (0, 1)})
        else:
            for prefix in ([""] if explicit else ["lower_", "upper_"]):
                load[prefix + "x0"] = (0., 0., -stress)
                load[prefix + "x1"] = (0., 0., stress)
        state = solve_elasticity_3d(
            mesh, youngs_modulus={tag: young[tag] for tag in mesh.region_names},
            poisson_ratio={tag: poisson[tag] for tag in mesh.region_names}, prescribed_displacement=fixed, traction=load,
            **({} if explicit else stiffness(kn, kt)),
        )
        displacements.append(state.displacement[mesh.boundary[top], axis].mean())
        np.testing.assert_allclose(state.stress[:, 2, axis], stress, rtol=1e-9, atol=1e-5)
    compliance = h0 / modulus["lower"] + film_thickness / modulus["film"] + h1 / modulus["upper"]
    np.testing.assert_allclose(displacements, stress * compliance, rtol=1e-9, atol=1e-15)


def test_exact_and_elastic_interfaces_in_series_transmit_same_load():
    height, young, pressure, kn = 0.01, 3e9, 2e4, 4e10
    box = box_mesh(LENGTH, WIDTH, height, 2, 2, 2)
    nodes = np.vstack([box.nodes + [0, 0, i*height] for i in range(3)])
    tets = np.vstack([box.tets + i*box.num_nodes for i in range(3)])
    faces = {f"{i}_{tag}": tri + i*box.num_nodes for i in range(3) for tag, tri in box.tagged_faces.items()}
    mesh = Mesh3D(nodes, tets, tagged_faces=faces)
    exact, spring = ("0_z1", "1_z0"), ("1_z1", "2_z0")
    state = solve_elasticity_3d(mesh, youngs_modulus=young, poisson_ratio=0.,
                                prescribed_displacement=clamp(mesh.boundary["0_z0"]),
                                traction={"2_z1": (0., 0., pressure)}, bonded_interfaces=[exact],
                                **stiffness(kn, 0.4*kn, spring))
    expected = nodes[:, 2] * (pressure/young)
    expected[2*box.num_nodes:] += pressure/kn
    np.testing.assert_allclose(state.displacement[:, 2], expected, rtol=1e-11, atol=1e-15)
    for pair in (exact, spring):
        for sign, tag in zip((1, -1), pair):
            resultant = state.bond_resultant(tag, position=np.zeros(3))
            np.testing.assert_allclose(resultant.force, [0., 0., sign * AREA * pressure], atol=1e-10)


@pytest.mark.parametrize("options", [
    {"interface_normal_stiffness": {BOND: 1e10}}, {"interface_tangential_stiffness": {BOND: 1e10}},
    stiffness(0., 1e10), stiffness(1e10, -1.), stiffness(1e10, np.inf), stiffness(True, 1e10),
    {"interface_normal_stiffness": {BOND: 1e10}, "interface_tangential_stiffness": {BOND[::-1]: 1e10}},
    stiffness(1e10, 1e10) | {"bonded_interfaces": [BOND]},
    stiffness(1e10, 1e10) | {"traction": {BOND[0]: (0, 0, 2.)}},
])
def test_rejects_invalid_or_overlapping_interfaces(options):
    mesh = layer_pair(LENGTH, WIDTH, DEPTH, 1, 1, 1)
    with pytest.raises(ValueError):
        solve_elasticity_3d(mesh, youngs_modulus=1e9, poisson_ratio=0.2,
                            prescribed_displacement=clamp(mesh.boundary["lower_z0"]), **options)


def test_positive_interface_stiffness_cannot_anchor_a_floating_assembly():
    mesh = layer_pair(LENGTH, WIDTH, DEPTH, 1, 1, 1)
    with pytest.raises(ValueError, match="rigid"):
        solve_elasticity_3d(mesh, youngs_modulus=1e9, poisson_ratio=0.2,
                            prescribed_displacement=clamp([0]), **stiffness(1e10, 1e10))
