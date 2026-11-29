# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Oblique tetrahedral cuts, directed face ownership, and exact traction moments."""
from math import factorial, prod, sqrt

import numpy as np
import pytest

from galerkin._solid_section3d import measure_section
from galerkin.mesh3d import Mesh3D, box_mesh


def simplex():
    return Mesh3D(np.vstack((np.zeros(3), np.eye(3))), np.array([[0, 1, 2, 3]]))


def uniform(tensor):
    def stress(ids, barycentric):
        return np.broadcast_to(tensor, (len(ids), 3, 3))
    return stress


def test_cubic_moment_of_quadratic_traction_on_an_oblique_triangular_cut():
    mesh = simplex()
    height = .625
    position = [.125, .25, .25]
    n = np.ones(3) / sqrt(3)
    traction_axis = np.array([-3., 2., 7.])
    # A symmetric tensor with sigma*n = q(x,y,z)*traction_axis.
    tensor = np.outer(traction_axis, n) + np.outer(n, traction_axis) - (n @ traction_axis) * np.outer(n, n)
    terms = {(0, 0, 0): 2., (1, 0, 0): 4., (0, 1, 0): -2., (2, 0, 0): 8., (0, 1, 1): -6.}

    def field(ids, bary):
        points = np.einsum("ti,tij->tj", bary, mesh.nodes[mesh.tets[ids]])
        q = sum(coef * np.prod(points**powers, axis=1) for powers, coef in terms.items())
        return q[:, None, None] * tensor

    def mean_power(powers):
        # Uniform area coordinates of x+y+z=height follow Dirichlet(1,1,1).
        return 2 * prod(factorial(int(p)) for p in powers) * height**sum(powers) / factorial(2 + int(sum(powers)))

    area = sqrt(3) * height**2 / 2
    q = sum(c * mean_power(e) for e, c in terms.items())
    xq = np.array([sum(c * mean_power(e + delta) for e, c in terms.items()) for delta in np.eye(3, dtype=int)])
    result = measure_section(mesh, field, position=position, outward_normal=17*n)
    force = area * q * traction_axis
    moment = area * np.cross(xq - q*np.asarray(position), traction_axis)
    assert result["area"] == pytest.approx(area, rel=2e-15)
    np.testing.assert_allclose(result["centroid"], np.full(3, height/3), rtol=0., atol=3e-16)
    for key, expected in (("force", force), ("moment", moment), ("outward_normal", n),
                          ("normal_force", force @ n), ("tangential_force", force - (force @ n)*n),
                          ("torsional_moment", moment @ n), ("bending_moment", moment - (moment @ n)*n)):
        np.testing.assert_allclose(result[key], expected, rtol=5e-14, atol=2e-15)
        if isinstance(result[key], np.ndarray):
            assert not result[key].flags.writeable


@pytest.mark.parametrize("fraction", [.35, 1e-9])
def test_rectangular_four_edge_intersection_and_reversed_normal(fraction):
    mesh = simplex()
    position = [fraction, 0., 0.]
    normal = np.array([1., 1., 0.]) / sqrt(2)
    sigma = np.array([[2., 3., -1.], [3., 5., 4.], [-1., 4., 8.]])
    center = np.array([fraction/2, fraction/2, (1-fraction)/2])
    area = sqrt(2) * fraction * (1-fraction)
    origin = np.array([3., -2., 1.])
    for sign in (1., -1.):
        answer = measure_section(mesh, uniform(sigma), position=position, outward_normal=sign*normal,
                                 moment_origin=origin)
        expected = sign * area * (sigma @ normal)
        np.testing.assert_allclose(answer["area"], area, rtol=1e-14)
        np.testing.assert_allclose(answer["centroid"], center, rtol=5e-14, atol=1e-17)
        np.testing.assert_allclose(answer["force"], expected, rtol=1e-14)
        np.testing.assert_allclose(answer["moment"], np.cross(center-origin, expected), rtol=1e-14)


@pytest.mark.parametrize("split_ids", [False, True])
def test_facet_ownership_follows_outward_normal_even_across_split_material_traces(split_ids):
    face = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
    nodes = np.vstack((face, [0., 0., -1.], [0., 0., 1.], face)) if split_ids else np.vstack(
        (face, [0., 0., -1.], [0., 0., 1.]))
    upper = [5, 6, 7, 4] if split_ids else [0, 1, 2, 4]
    mesh = Mesh3D(nodes, np.array([[0, 1, 2, 3], upper]), regions=[0, 1], region_names=["base", "cap"])

    def field(ids, bary):
        return (3 + 8*ids)[:, None, None] * np.eye(3)

    for n, owner, expected in ((1., "base", 1.5), (-1., "cap", -5.5)):
        for regions in (None, owner, ("cap", "base")):
            r = measure_section(mesh, field, position=face[0], outward_normal=[0., 0., n], regions=regions)
            assert r["area"] == .5
            np.testing.assert_allclose(r["force"], [0., 0., expected], rtol=1e-15)
        with pytest.raises(ValueError, match="no positive area"):
            measure_section(mesh, field, position=face[0], outward_normal=[0., 0., n],
                            regions="base" if owner == "cap" else "cap")


def test_rotated_translated_face_and_moment_center_shift():
    mesh = box_mesh(.75, .5, 1., 3, 2, 4)
    rot = np.array([[2., 1., -2.], [-2., 2., -1.], [1., 2., 2.]]) / 3
    shift = np.array([2200., -800., 1400.])
    mapped = Mesh3D(mesh.nodes @ rot.T + shift, mesh.tets[::-1].copy())
    normal = np.array([0., 0., 1.])
    point = np.array([0., .125, .5])
    tensor = np.array([[2., 1., 3.], [1., 3., -4.], [3., -4., 1.]])
    original = measure_section(mesh, uniform(tensor), position=point, outward_normal=normal)
    moved = measure_section(mapped, uniform(rot@tensor@rot.T), position=rot@point+shift, outward_normal=rot@normal)
    assert abs(moved["area"]/original["area"] - 1) < 4e-12
    for key in ("force", "moment"):
        np.testing.assert_allclose(moved[key], rot@original[key], rtol=4e-12, atol=2e-12)
    np.testing.assert_allclose(moved["centroid"], rot@original["centroid"]+shift, atol=8e-13, rtol=0.)
    new_origin = np.array([-20., 13., 7.])
    shifted = measure_section(mesh, uniform(tensor), position=point, outward_normal=normal, moment_origin=new_origin)
    np.testing.assert_allclose(shifted["moment"], original["moment"]+np.cross(point-new_origin,original["force"]),
                               rtol=2e-15)


def test_edge_vertex_and_outside_contacts_have_no_section_area():
    mesh = simplex()
    for point, n in (([0,0,0], [-1,-1,-1]), ([0,0,0], [-1,-1,0]), ([2,0,0], [1,0,0])):
        with pytest.raises(ValueError, match="no positive area"):
            measure_section(mesh, uniform(np.eye(3)), position=point, outward_normal=n)


def test_distant_point_within_the_same_plane_preserves_a_local_cut():
    mesh = simplex()
    normal = [3., 3., 3.]
    common = dict(outward_normal=normal, moment_origin=[0., 0., 0.])
    local = measure_section(mesh, uniform(np.eye(3)), position=[0., 0., .5], **common)
    far = measure_section(mesh, uniform(np.eye(3)), position=[2.**52, -2.**52, .5], **common)
    for key in ("area", "centroid", "force", "moment"):
        np.testing.assert_array_equal(far[key], local[key])


def test_unresolvable_tilted_face_is_rejected_at_extreme_coordinate_scale():
    base = simplex()
    shift = np.full(3, 1e13)
    mesh = Mesh3D(base.nodes + shift, base.tets)
    # At these coordinates one representable z increment is already ~0.2%
    # of the cell. It cannot identify the side of the intended oblique facet.
    point = shift + [1., 0., np.spacing(shift[2])]
    with pytest.raises(ValueError, match="coordinate scale"):
        measure_section(mesh, uniform(np.eye(3)), position=point, outward_normal=[1., 1., 1.])


def test_section_batches_stress_evaluation_with_original_element_ids():
    mesh = box_mesh(1., 1., 1., 12, 12, 12)
    calls = []

    def field(ids, bary):
        calls.append(len(ids))
        assert len(ids) == len(bary)
        np.testing.assert_allclose(bary.sum(axis=1), 1., rtol=0., atol=2e-15)
        z = np.sum(bary * mesh.nodes[mesh.tets[ids],2], axis=1)
        np.testing.assert_allclose(z, .375, atol=3e-16, rtol=0.)
        return np.broadcast_to(np.eye(3), (len(ids), 3, 3))

    result = measure_section(mesh, field, position=[0., 0., .375], outward_normal=[0., 0., 1e-300])
    assert result["area"] == pytest.approx(1., rel=1e-14)
    assert len(calls) > 1 and max(calls) <= 7*2*1024


def test_cube_section_areas_match_projected_volume_derivative():
    mesh = box_mesh(1., 1., 1., 4, 3, 5)
    corners = np.array([[i, j, k] for i in (0., 1.) for j in (0., 1.) for k in (0., 1.)])
    signs = (-1.)**corners.sum(axis=1)
    # Inclusion/exclusion gives the volume of {a*x+b*y+c*z<t} in a cube
    # from eight translated right simplices. Differentiate and multiply by
    # the norm of the raw plane normal to obtain its physical section area.
    for coeff in (np.array([1., 2., 3.]), np.array([.25, 1., 2.]), np.array([2., 3., .8])):
        for threshold in (.25, 1., 1.75, 2.5, .85*coeff.sum()):
            expected = np.linalg.norm(coeff) * (signs @ np.maximum(threshold-corners@coeff, 0.)**2) / (2*np.prod(coeff))
            section = measure_section(mesh, uniform(np.eye(3)), position=[threshold/coeff[0], 0., 0.],
                                      outward_normal=coeff)
            assert section["area"] == pytest.approx(expected, rel=8e-14, abs=2e-15)


@pytest.mark.parametrize("name, invalid, error", [
    ("position", "1", TypeError), ("outward_normal", ["1", "0", "0"], TypeError),
    ("moment_origin", [1., np.inf, 2.], ValueError), ("position", [[0., 0., 0.]], ValueError),
    ("outward_normal", [0.,0.,0.], ValueError), ("outward_normal", [1.,np.nan,0.], ValueError),
    ("regions", 7, ValueError), ("regions", [], ValueError), ("regions", ["a","a"], ValueError),
    ("regions", "unknown", ValueError),
])
def test_invalid_section_parameters(name, invalid, error):
    options = dict(position=[.25,0.,0.], outward_normal=[1.,0.,0.])
    options[name] = invalid
    with pytest.raises(error):
        measure_section(simplex(), uniform(np.eye(3)), **options)
