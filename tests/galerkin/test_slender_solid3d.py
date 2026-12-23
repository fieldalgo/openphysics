# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``slender_solids``: tetrahedra too few or too long for a slender or thin solid to bend (registered 2026-12-23).

The four-node rule is measured on documents in tests/simcase/test_mechanics3d_p1_locking.py. Here: the geometry of the
rule, and the ten-node rule on a plate it was not chosen from, against the Navier series of a thin plate plus shear.
"""
import numpy as np
import pytest

from galerkin import QuadraticMesh3D
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D
from galerkin.slender_solid3d import slender_solids

CUTS = [(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)]


def box(L, W, t, n, m, k, origin=(0.0, 0.0, 0.0)):
    """n x m x k boxes, each cut into six tetrahedra."""
    x, y, z = (np.linspace(0, a, c + 1) for a, c in ((L, n), (W, m), (t, k)))
    nodes = np.array(np.meshgrid(x, y, z, indexing="ij")).reshape(3, -1).T + origin
    i, j, l = (a.ravel() for a in np.meshgrid(range(n), range(m), range(k), indexing="ij"))
    def at(a, b, c):
        return ((i + a) * (m + 1) + j + b) * (k + 1) + l + c
    cells = np.column_stack([at(*c) for c in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
                                              (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))])
    return Mesh3D(nodes, np.concatenate([cells[:, list(c)] for c in CUTS]))


def hold(mesh, axis, value, components=(0, 1, 2)):
    return {(int(n), c): 0.0 for n in np.flatnonzero(mesh.nodes[:, axis] == value) for c in components}


@pytest.mark.parametrize("scale", [1.0, 1e-6])
def test_a_cantilever_is_reported_with_its_lengths(scale):
    mesh = box(10 * scale, 4 * scale, 1 * scale, 40, 16, 4)
    solid, = slender_solids(mesh, hold(mesh, 0, 0.0))
    assert (solid.axis, solid.element_order) == (2, 1)
    np.testing.assert_allclose([solid.thickness, solid.reach, solid.element_extent, solid.advised_extent],
                               np.array([1, 10, 0.25, 0.125]) * scale, rtol=1e-12)
    assert solid.elements_across == pytest.approx(4)


def test_enough_elements_or_a_held_base_are_not_reported():
    fine = box(10, 1, 1, 60, 6, 6)
    assert slender_solids(fine, hold(fine, 0, 0.0)) == []
    plate = box(10, 10, 1, 10, 10, 1)
    assert slender_solids(plate, hold(plate, 2, 0.0)) == []
    cube = box(1, 1, 1, 2, 2, 2)
    assert slender_solids(cube, hold(cube, 0, 0.0)) == []
    for thin in (plate, cube):
        q = QuadraticMesh3D.from_mesh(thin)
        assert slender_solids(q, hold(q, 2, 0.0)) == []


def test_each_solid_is_read_alone_and_the_worst_comes_first():
    a, b = box(10, 1, 1, 40, 4, 4), box(10, 1, 1, 20, 2, 2, origin=(0, 5, 0))
    cube = box(1, 1, 1, 2, 2, 2, origin=(0, 9, 0))
    offsets = np.cumsum([0, a.num_nodes, b.num_nodes])
    mesh = Mesh3D(np.vstack([m.nodes for m in (a, b, cube)]),
                  np.vstack([m.tets + o for m, o in zip((a, b, cube), offsets)]))
    found = slender_solids(mesh, hold(mesh, 0, 0.0))
    assert [round(s.elements_across, 9) for s in found] == [2, 4]


def test_nonzero_prescribed_displacements_are_supports_and_other_meshes_are_refused():
    mesh = box(10, 1, 1, 10, 1, 1)
    assert len(slender_solids(mesh, {k: 1e-6 for k in hold(mesh, 0, 0.0)})) == 1
    with pytest.raises(TypeError, match="Mesh3D or QuadraticMesh3D"):
        slender_solids(mesh.nodes, {})


def thin_plate(a, b, t):
    """Centre deflection of a simply supported a x b plate (E 1, nu 0) under pressure 1: Navier's series, with the
    shear deflection M/(kappa G t), M the Marcus moment."""
    m, n = np.meshgrid(np.arange(1, 400, 2), np.arange(1, 400, 2))
    s = (m / a) ** 2 + (n / b) ** 2
    q = 16 / (np.pi ** 2 * m * n) * np.sin(m * np.pi / 2) * np.sin(n * np.pi / 2)
    D, shear = t ** 3 / 12, 5 / 6 * 0.5 * t
    return float((q / (np.pi ** 4 * s ** 2 * D) + q / (np.pi ** 2 * s * shear)).sum())


@pytest.mark.parametrize("reach", [30, 80])
@pytest.mark.parametrize("coarse", [True, False])
def test_long_ten_node_elements_on_a_plate_are_reported_when_they_are_wrong(reach, coarse):
    """A quarter of a 2:1 plate of thickness 1, simply supported, nu 0: size^2 / (thickness reach) of 2 to 3 and near 0.5."""
    size = np.sqrt(reach * (2.5 if coarse else 0.5))
    n, m = round(2 * reach / size), int(np.ceil(reach / size))
    mesh = QuadraticMesh3D.from_mesh(box(2 * reach, reach, 1, n, m, 1))
    fixed = {**hold(mesh, 0, 0.0, (0,)), **hold(mesh, 1, 0.0, (1,)),
             **hold(mesh, 0, 2.0 * reach, (1, 2)), **hold(mesh, 1, float(reach), (0, 2))}
    result = solve_elasticity_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.0, prescribed_displacement=fixed,
                                 body_force_density=(0, 0, -1.0))
    centre = np.flatnonzero((mesh.nodes[:, 0] == 0) & (mesh.nodes[:, 1] == 0))
    error = -result.displacement[centre, 2].mean() / thin_plate(4 * reach, 2 * reach, 1) - 1
    found = slender_solids(mesh, fixed)
    print(f"plate reach {reach}, {n} x {m} elements: ratio {(2 * reach / n) ** 2 / reach:.2f}, error {error:+.1%}")
    if coarse:
        assert len(found) == 1 and 2 <= found[0].plate_ratio <= 3 and error < -0.05
        assert found[0].advised_extent == pytest.approx(np.sqrt(reach)) and found[0].element_order == 2
    else:
        assert found == [] and abs(error) < 0.07


def test_ten_node_bars_are_not_reported():
    mesh = QuadraticMesh3D.from_mesh(box(100, 1, 1, 8, 1, 1))
    assert slender_solids(mesh, hold(mesh, 0, 0.0)) == []
