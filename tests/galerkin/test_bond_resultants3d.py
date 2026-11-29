# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Forces and moments on planar bond patches with independent mechanical references."""
import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
from test_bonded_thermoelasticity3d import BOND, layer_pair


def solve(mesh, clamp, bonds, traction=None):
    return solve_thermoelasticity_3d(
        mesh, temperature=np.full(mesh.num_nodes, 300.0), stress_free_temperature=300.0,
        linear_expansion_coefficient=0.0, poisson_ratio=0.0, youngs_modulus=2e6,
        prescribed_displacement={(int(node), axis): 0.0 for node in clamp for axis in range(3)},
        traction=traction, bonded_interfaces=bonds,
    )


@pytest.fixture(scope="module")
def oblique_bond():
    length, width, height = 0.4, 0.2, 0.1
    original = layer_pair(length, width, [height, height], 4, 2, 1)
    rotation = np.array([[2., 1., -2.], [-2., 2., -1.], [1., 2., 2.]]) / 3
    translation = np.array([0.375, -0.6, 0.8])
    skew = 0.6
    local = original.nodes.copy()
    station = local[:, 0]**2 / length  # graded spacing on both traces
    local[:, 0] = station + skew * local[:, 1]
    faces = dict(original.tagged_faces)
    faces[BOND[1]] = np.roll(faces[BOND[1]][::-1], 1, axis=1)
    mesh = Mesh3D(local @ rotation.T + translation, original.tets, tagged_faces=faces)
    # The affine displacement producing this constant stress vanishes on the
    # bottom plane. Apply its exact tractions to the other external faces.
    stress = np.array([[0., 0., 220.], [0., 0., -130.], [220., -130., -400.]])
    traction = {"upper_z1": rotation @ stress[:, 2]}
    local_normals = {"x1": np.array([1., -skew, 0.]) / np.hypot(1, skew), "y1": np.array([0., 1., 0.])}
    for tag, normal in local_normals.items():
        for layer in ("lower", "upper"):
            traction[f"{layer}_{tag}"] = rotation @ stress @ normal
            traction[f"{layer}_{tag[0]}0"] = -traction[f"{layer}_{tag}"]
    result = solve(mesh, mesh.boundary["lower_z0"], [BOND], traction)
    return mesh, result, station, rotation, translation, skew, width, height, length, stress[:, 2]


def test_force_and_moment_on_rotated_unequal_area_patches(oblique_bond):
    mesh, result, station, rotation, translation, skew, width, height, length, traction = oblique_bond
    origin = np.array([0.2, -0.9, 0.7])
    delta = np.array([-0.07, 0.11, 0.23])
    cut = length / 4  # an interior mesh plane on the graded grid
    sides = []
    for sign, tag in zip((1, -1), BOND):
        centroid_station = station[mesh.tagged_faces[tag]].mean(axis=1)
        parts = []
        for lo, hi in ((0., cut), (cut, length)):
            selected = np.flatnonzero((lo < centroid_station) & (centroid_station < hi))
            patch = result.bond_resultant(tag, position=origin, face_indices=selected)
            area = width * (hi - lo)
            centroid = translation + rotation @ [(lo + hi)/2 + skew * width/2, width/2, height]
            force = sign * area * (rotation @ traction)
            outward = sign * rotation[:, 2]
            moment = np.cross(centroid - origin, force)
            assert patch.area == pytest.approx(area, rel=1e-13)
            np.testing.assert_allclose(patch.outward_normal, outward, rtol=0, atol=1e-13)
            np.testing.assert_allclose(patch.force, force, rtol=1e-11, atol=1e-12)
            assert patch.normal_force == pytest.approx(area * traction[2], rel=1e-11)
            np.testing.assert_allclose(patch.tangential_force, force - (force @ outward) * outward,
                                       rtol=1e-11, atol=1e-12)
            np.testing.assert_allclose(patch.moment, moment, rtol=1e-11, atol=1e-12)
            moved = result.bond_resultant(tag, position=origin + delta, face_indices=selected)
            np.testing.assert_allclose(moved.moment, patch.moment - np.cross(delta, patch.force), rtol=1e-11, atol=1e-12)
            parts.append(patch)
        whole = result.bond_resultant(tag, position=origin)
        for field in ("force", "moment", "normal_force", "tangential_force", "area"):
            np.testing.assert_allclose(getattr(parts[0], field) + getattr(parts[1], field), getattr(whole, field),
                                       rtol=1e-12, atol=1e-12)
        sides.append(whole)
    for field in ("outward_normal", "force", "moment", "tangential_force"):
        np.testing.assert_allclose(getattr(sides[0], field), -getattr(sides[1], field), rtol=1e-11, atol=1e-12)
    assert sides[0].normal_force == pytest.approx(sides[1].normal_force, rel=1e-11)


def test_pure_couple_and_convergence_under_affine_normal_traction():
    # Continuous solution (k = 8 Pa/m): sigma_zz = k*(x-1/2), all other
    # stresses vanish. With nu=0 the displacement u_z=k*(x-1/2)*z/E,
    # u_x=-k*z²/(2E) satisfies the bottom clamp and the free side faces.
    length, width, height = 1.0, 0.5, 0.25
    gradient = 8.0
    origin = np.array([length/2, width/2, height])
    exact_force_half = width * gradient * length**2 / 8
    exact_moment_y = -width * gradient * length**3 / 12
    errors = []
    for n in (1, 2, 4):
        box = layer_pair(length, width, [height, height], 4*n, 2*n, n)
        faces = dict(box.tagged_faces)
        top = faces.pop("upper_z1")
        centers = box.nodes[top].mean(axis=1)
        pressure = gradient * (centers[:, 0] - length/2)
        traction = {}
        # The loading API takes constant traction per tag: impose the exact
        # average pressure on each triangle. The discrete couple is known.
        for i, triangle in enumerate(top):
            tag = f"top_{i}"
            faces[tag] = triangle[None, :]
            traction[tag] = (0.0, 0.0, pressure[i])
        mesh = Mesh3D(box.nodes, box.tets, tagged_faces=faces)
        result = solve(mesh, mesh.boundary["lower_z0"], [BOND], traction)
        whole = result.bond_resultant(BOND[0], position=origin)
        area = length * width / len(top)
        face_load = np.zeros_like(centers)
        face_load[:, 2] = pressure * area
        discrete_moment = np.cross(centers - origin, face_load).sum(axis=0)
        np.testing.assert_allclose(whole.force, 0, atol=1e-12)
        np.testing.assert_allclose(whole.moment, discrete_moment, rtol=1e-11, atol=1e-12)
        tri_x = mesh.nodes[faces[BOND[0]], 0].mean(axis=1)
        right = result.bond_resultant(BOND[0], position=origin, face_indices=np.flatnonzero(tri_x > length/2))
        left = result.bond_resultant(BOND[0], position=origin, face_indices=np.flatnonzero(tri_x < length/2))
        np.testing.assert_allclose(right.moment + left.moment, whole.moment, rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(right.force + left.force, whole.force, rtol=1e-12, atol=1e-12)
        errors.append([abs(whole.moment[1]/exact_moment_y - 1), abs(right.normal_force/exact_force_half - 1),
                       abs(right.moment[1]/(0.5 * exact_moment_y) - 1)])
    errors = np.array(errors)
    assert np.all(errors[1:] < errors[:-1]), errors
    assert np.all(errors[-1] < 0.02), errors


@pytest.mark.parametrize("indices", [[], [-1], [0, 0], [9999], [0.5], [True]])
def test_rejects_invalid_face_indices(oblique_bond, indices):
    result = oblique_bond[1]
    with pytest.raises(ValueError):
        result.bond_resultant(BOND[0], position=[0, 0, 0], face_indices=indices)


def test_requires_a_bond_tag_and_finite_three_component_position(oblique_bond):
    result = oblique_bond[1]
    with pytest.raises(ValueError):
        result.bond_resultant("upper_z1", position=np.zeros(3))
    for position in ([0., 0.], [np.nan, 0., 0.]):
        with pytest.raises(ValueError):
            result.bond_resultant(BOND[0], position=position)


def test_nonplanar_bond_tag_has_no_single_outward_normal():
    layers = layer_pair(1, 1, [0.2, 0.2], 3, 2, 1)
    nodes = layers.nodes.copy()
    nodes[:, 2] += 0.1 * nodes[:, 0] * nodes[:, 1]
    mesh = Mesh3D(nodes, layers.tets, tagged_faces=layers.tagged_faces)
    result = solve(mesh, mesh.boundary["lower_z0"], [BOND])
    with pytest.raises(ValueError):
        result.bond_resultant(BOND[0], position=[0, 0, 0])


def test_only_selections_touching_a_multibody_junction_are_ambiguous():
    cube = box_mesh(1, 1, 1, 2, 2, 2)
    offsets = [[0, 0, 0], [1, 0, 0], [0, 1, 0]]
    nodes = np.vstack([cube.nodes + offset for offset in offsets])
    tets = np.vstack([cube.tets + i*cube.num_nodes for i in range(len(offsets))])
    faces = {f"{i}_{tag}": tris + i*cube.num_nodes for i in range(len(offsets))
             for tag, tris in cube.tagged_faces.items()}
    mesh = Mesh3D(nodes, tets, tagged_faces=faces)
    result = solve(mesh, mesh.boundary["0_z0"], [("0_x1", "1_x0"), ("0_y1", "2_y0")])
    with pytest.raises(ValueError):
        result.bond_resultant("0_x1", position=[1, 1, 0])
    away = np.flatnonzero(nodes[faces["0_x1"], 1].max(axis=1) < 1.0)
    patch = result.bond_resultant("0_x1", position=[1, 1, 0], face_indices=away)
    assert patch.area == pytest.approx(0.5)
    np.testing.assert_array_equal(patch.force, 0.0)


def test_oblique_bond_in_large_world_coordinates_resolves_real_folds(oblique_bond):
    original, result, station, rotation, *_ = oblique_bond
    expected = result.bond_resultant(BOND[0], position=np.zeros(3))
    shift = np.array([500000., -410000., 220000.])
    nodes = original.nodes + shift
    mesh = Mesh3D(nodes, original.tets.copy(), tagged_faces=original.tagged_faces)
    translated = solve(mesh, mesh.boundary["lower_z0"], [BOND]).bond_resultant(BOND[0], position=shift)
    assert translated.area == pytest.approx(expected.area, rel=1e-9)
    np.testing.assert_allclose(translated.outward_normal, expected.outward_normal, rtol=0., atol=1e-9)

    # A two-micrometre step in the upper part of this 0.4 m tag is resolved
    # in the same world coordinates. It must prevent a single normal result.
    bent = nodes + (station > 0.2)[:, None] * 2e-6 * rotation[:, 2]
    folded = Mesh3D(bent, original.tets.copy(), tagged_faces=original.tagged_faces)
    state = solve(folded, folded.boundary["lower_z0"], [BOND])
    with pytest.raises(ValueError, match="planar"):
        state.bond_resultant(BOND[0], position=shift)


def test_coordinate_roundoff_allowance_is_bounded_on_a_folded_bond():
    original = layer_pair(1., 1., [0.2, 0.2], 2, 2, 1)
    shift = np.array([0., 0., 1e11])
    nodes = original.nodes + shift
    # At this origin an uncapped eight-epsilon coordinate tolerance exceeds
    # the imposed, representable step. Its facet tilt is about 60 microradians.
    nodes[original.nodes[:, 0] > 0.5, 2] += 2 * np.spacing(shift[2])
    mesh = Mesh3D(nodes, original.tets.copy(), tagged_faces=original.tagged_faces)
    state = solve(mesh, mesh.boundary["lower_z0"], [BOND])
    with pytest.raises(ValueError, match="planar"):
        state.bond_resultant(BOND[0], position=shift)
