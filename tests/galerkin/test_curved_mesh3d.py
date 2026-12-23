# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Curved ten-node tetrahedra (``CurvedMesh3D``): geometry, elasticity, thermo-elasticity and steady heat.

What must hold on any curved mesh is checked on a box whose edge nodes are moved at random (its skin too): exact
volumes, a uniform strain and a uniform temperature gradient reproduced to rounding, a rotation without stress, free
thermal expansion without stress. A quarter tube under inner pressure (Lame) shows what curving is for: with edge
nodes on the circles the error falls much faster than with straight edges. scikit-fem assembles the same mesh with the
same points as an independent reference.
"""
import math

import numpy as np
import pytest

from galerkin import CurvedMesh3D, Mesh3D, QuadraticMesh3D, box_mesh
from galerkin._curved_shapes import face_points
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

E, NU = 2e11, 0.3
STEEL = dict(youngs_modulus=E, poisson_ratio=NU)


def warped(cells=3, amount=0.02, seed=0):
    quad = QuadraticMesh3D.from_mesh(box_mesh(1.0, 1.0, 1.0, cells, cells, cells))
    middle = quad.nodes[quad.linear_mesh.num_nodes:]
    return quad, CurvedMesh3D(quad, middle + np.random.default_rng(seed).uniform(-amount, amount, middle.shape))


def skin(mesh):
    return np.unique(mesh.lift_faces(mesh.linear_mesh.boundary_faces()))


def held(mesh, displacement):
    return {(int(n), k): displacement[n, k] for n in skin(mesh) for k in range(3)}


def tube(rings, turns, layers=1, inner=1.0, outer=1.5, height=0.5):
    """A quarter tube: straight-sided quadratic mesh, and its edge nodes moved onto the cylinders through them."""
    box = box_mesh(1.0, 1.0, height, rings, turns, layers)
    r, t = inner + (outer - inner) * box.nodes[:, 0], math.pi / 2 * box.nodes[:, 1]
    nodes = np.column_stack((r * np.cos(t), r * np.sin(t), box.nodes[:, 2]))
    quad = QuadraticMesh3D.from_mesh(Mesh3D(nodes, box.tets, tagged_faces=dict(box.tagged_faces)))
    ends = quad.edges.T
    r, t = (r[ends].mean(axis=0), t[ends].mean(axis=0))
    return quad, np.column_stack((r * np.cos(t), r * np.sin(t), nodes[ends, 2].mean(axis=0)))


def test_the_nodes_keep_the_numbering_and_the_volumes_are_exact():
    quad, mesh = warped()
    assert np.array_equal(mesh.nodes[:quad.linear_mesh.num_nodes], quad.linear_mesh.nodes)
    assert np.array_equal(mesh.tets, quad.tets) and mesh.num_nodes == quad.num_nodes
    straight = CurvedMesh3D(quad, quad.nodes[quad.linear_mesh.num_nodes:])
    assert straight.volumes() == pytest.approx(quad.linear_mesh.volumes(), rel=1e-12)
    # the divergence theorem over the curved skin, an independent route to the volume
    faces = np.concatenate([quad.tagged_faces[tag] for tag in quad.tagged_faces])          # wound outward
    x, area = face_points(mesh, faces, _triangle_points(24))
    assert np.einsum("fqi,fqi->fq", x, area).mean(axis=1).sum() / 3 == pytest.approx(mesh.volumes().sum(), rel=2e-4)
    assert mesh.shape_volumes().sum(axis=1) == pytest.approx(mesh.volumes(), rel=1e-12)


def _triangle_points(n):
    """Centroids of the n^2 equal triangles of a triangle."""
    out = [((i + 1 / 3) / n, (j + 1 / 3) / n) for i in range(n) for j in range(n - i)]
    out += [((i + 2 / 3) / n, (j + 2 / 3) / n) for i in range(n - 1) for j in range(n - 1 - i)]
    a = np.array(out)
    return np.column_stack((1 - a.sum(axis=1), a))


def test_a_folded_element_is_refused():
    quad = QuadraticMesh3D.from_mesh(box_mesh(1.0, 1.0, 1.0, 1, 1, 1))
    middle = quad.nodes[quad.linear_mesh.num_nodes:].copy()
    a, b = quad.linear_mesh.nodes[quad.edges[0]]
    middle[0] = a + 0.95 * (b - a)
    with pytest.raises(ValueError, match="not proved free of folds"):
        CurvedMesh3D(quad, middle)


def test_wrong_input_is_refused():
    quad = QuadraticMesh3D.from_mesh(box_mesh(1.0, 1.0, 1.0, 1, 1, 1))
    with pytest.raises(TypeError, match="QuadraticMesh3D"):
        CurvedMesh3D(quad.linear_mesh, np.zeros((len(quad.edges), 3)))
    with pytest.raises(ValueError, match="one row per edge"):
        CurvedMesh3D(quad, np.zeros((len(quad.edges) - 1, 3)))


def test_solvers_that_integrate_straight_elements_refuse_the_type():
    """The point of a type of its own: no solver takes a curved mesh for a straight one."""
    from galerkin.structural_modes3d import solve_structural_modes_3d
    _, mesh = warped(1)
    assert not isinstance(mesh, QuadraticMesh3D)
    with pytest.raises(TypeError):
        solve_structural_modes_3d(mesh, youngs_modulus=E, poisson_ratio=NU, density=7800.0, num_modes=1,
                                  prescribed_displacement={})


def test_an_anisotropic_solid_or_a_solid_without_a_material_is_refused():
    from galerkin.anisotropic_material import isotropic_elasticity_tensor
    _, mesh = warped(1)
    tensor = isotropic_elasticity_tensor(youngs_modulus=E, poisson_ratio=NU)
    fixed = held(mesh, np.zeros((mesh.num_nodes, 3)))
    with pytest.raises(ValueError, match="a CurvedMesh3D takes youngs_modulus and poisson_ratio"):
        solve_elasticity_3d(mesh, elasticity_tensor=tensor, prescribed_displacement=fixed)
    with pytest.raises(ValueError, match="a CurvedMesh3D takes youngs_modulus and poisson_ratio"):
        solve_thermoelasticity_3d(mesh, elasticity_tensor=tensor, prescribed_displacement=fixed,
                                  temperature=np.full(mesh.num_nodes, 300.0), stress_free_temperature=293.15,
                                  linear_expansion_coefficient=1e-5)
    with pytest.raises(ValueError, match="poisson_ratio missing"):
        solve_elasticity_3d(mesh, youngs_modulus=E, prescribed_displacement=fixed)


GRADIENT = np.array([[1, 0.2, -0.4], [0.3, -0.7, 0.5], [0.1, 0.6, 0.8]]) * 1e-3


def test_a_uniform_strain_is_exact_on_any_curved_mesh():
    _, mesh = warped()
    exact = mesh.nodes @ GRADIENT.T
    out = solve_elasticity_3d(mesh, prescribed_displacement=held(mesh, exact), **STEEL)
    assert np.abs(out.displacement - exact).max() <= 1e-13 * np.abs(exact).max()
    strain = (GRADIENT + GRADIENT.T) / 2
    stress = E / (1 + NU) * (strain + NU / (1 - 2 * NU) * np.trace(strain) * np.eye(3))
    assert np.abs(out.strain - strain).max() <= 1e-15
    assert np.abs(out.stress - stress).max() <= 1e-12 * np.abs(stress).max()


def test_a_rotation_has_no_stress():
    _, mesh = warped()
    turn = np.array([[0, -1, 0.5], [1, 0, -0.3], [-0.5, 0.3, 0]]) * 1e-3
    out = solve_elasticity_3d(mesh, prescribed_displacement=held(mesh, mesh.nodes @ turn.T), **STEEL)
    assert np.abs(out.stress).max() <= 1e-12 * E * 1e-3


def test_free_expansion_has_no_stress():
    _, mesh = warped()
    alpha, rise = 1e-5, 100.0
    at = lambda *p: int(np.argmin(np.linalg.norm(mesh.linear_mesh.nodes - p, axis=1)))
    pins = {(at(0, 0, 0), 0): 0.0, (at(0, 0, 0), 1): 0.0, (at(0, 0, 0), 2): 0.0, (at(1, 0, 0), 1): 0.0,
            (at(1, 0, 0), 2): 0.0, (at(0, 1, 0), 2): 0.0}
    out = solve_thermoelasticity_3d(mesh, temperature=np.full(mesh.num_nodes, 300.0 + rise), stress_free_temperature=300.0,
                                    linear_expansion_coefficient=alpha, prescribed_displacement=pins, **STEEL)
    assert np.abs(out.stress).max() <= 1e-10 * E * alpha * rise
    assert out.displacement == pytest.approx(alpha * rise * mesh.nodes, abs=1e-13)


def test_loads_and_reactions_balance_on_curved_faces():
    quad, mesh = warped()
    fixed = {(int(n), k): 0.0 for n in mesh.boundary["x0"] for k in range(3)}
    pressure = lambda points, normals: -2e6 * normals
    out = solve_elasticity_3d(mesh, prescribed_displacement=fixed, traction={"x1": (1e6, 0, 0), "y1": pressure},
                              body_force_density=(0, 0, -7e4), **STEEL)
    scale = np.abs(out.applied_force).sum()
    assert np.abs((out.applied_force + out.reaction_force).sum(axis=0)).max() <= 1e-13 * scale
    x1 = solve_elasticity_3d(mesh, prescribed_displacement=fixed, traction={"x1": (1e6, 0, 0)}, **STEEL).applied_force
    points, area = face_points(mesh, mesh.tagged_faces["x1"], _triangle_points(12))
    assert x1[:, 0].sum() == pytest.approx(1e6 * np.linalg.norm(area, axis=2).mean(axis=1).sum(), rel=1e-4)


def test_a_uniform_temperature_gradient_is_exact_and_heat_balances():
    _, mesh = warped()
    slope = np.array([10.0, -4.0, 7.0])
    exact = 300 + mesh.nodes @ slope
    out = solve_steady_heat_3d(mesh, thermal_conductivity=5.0, prescribed_temperature={int(n): exact[n] for n in skin(mesh)},
                               element_order=2)
    assert np.abs(out.full_temperature - exact).max() <= 1e-11
    assert out.heat_flux == pytest.approx(np.broadcast_to(-5.0 * slope, out.heat_flux.shape), rel=1e-11)
    out = solve_steady_heat_3d(mesh, thermal_conductivity=5.0, prescribed_temperature={"x0": 300.0}, element_order=2,
                               heat_source_density=1e3, inward_heat_flux={"x1": 50.0}, convection={"y1": (10.0, 290.0)})
    assert out.full_generated_heat_rate.sum() == pytest.approx(1e3 * mesh.volumes().sum(), rel=1e-12)
    assert out.relative_conservation_residual <= 1e-12


def test_edge_nodes_at_the_middle_give_the_straight_answer():
    quad, _ = warped()
    mesh = CurvedMesh3D(quad, quad.nodes[quad.linear_mesh.num_nodes:])
    fixed = {(int(n), k): 0.0 for n in quad.boundary["x0"] for k in range(3)}
    loads = dict(prescribed_displacement=fixed, traction={"x1": (1e6, 2e6, -3e6)}, **STEEL)
    a, b = solve_elasticity_3d(quad, **loads), solve_elasticity_3d(mesh, **loads)
    assert np.abs(a.displacement - b.displacement).max() <= 1e-12 * np.abs(a.displacement).max()
    assert np.abs(a.stress - b.stress).max() <= 1e-10 * np.abs(a.stress).max()


def lame_work_error(rings, turns, curved):
    """The relative error of the pressure's work: the mean radial displacement of the bore, weighted by area."""
    quad, on = tube(rings, turns)
    mesh = CurvedMesh3D(quad, on) if curved else quad
    pressure, a, b, height = 1e8, 1.0, 1.5, 0.5
    fixed = {(int(n), 2): 0.0 for tag in ("z0", "z1") for n in mesh.boundary[tag]}
    fixed |= {(int(n), 1): 0.0 for n in mesh.boundary["y0"]} | {(int(n), 0): 0.0 for n in mesh.boundary["y1"]}
    out = solve_elasticity_3d(mesh, prescribed_displacement=fixed,
                              traction={"x0": lambda points, normals: -pressure * normals}, **STEEL)
    radial = (1 + NU) * pressure * a ** 2 / (E * (b ** 2 - a ** 2)) * ((1 - 2 * NU) * a + b ** 2 / a)
    return (out.applied_force * out.displacement).sum() / (math.pi / 2 * a * height * pressure * radial) - 1


def test_a_curved_tube_under_pressure_converges_faster_than_its_polygon():
    """Straight edges keep the polygon's error, order 2: halving the elements divides it by 4. On the circles the
    order is that of the quadratic field, 4 for a work; 8 leaves room for these coarse meshes."""
    straight, curved = ([abs(lame_work_error(r, t, k)) for r, t in ((1, 4), (2, 8))] for k in (False, True))
    assert 3 <= straight[0] / straight[1] <= 5
    assert curved[0] / curved[1] >= 8
    assert curved[0] < straight[1] / 5


def test_scikit_fem_gives_the_same_displacement_with_the_same_points():
    skfem = pytest.importorskip("skfem")
    from skfem.helpers import ddot, sym_grad, trace
    from galerkin._curved_bulk3d import BARY, WEIGHTS
    quad, on = tube(2, 4)
    mesh = CurvedMesh3D(quad, on)
    n = quad.linear_mesh.num_nodes
    flat = skfem.MeshTet(quad.linear_mesh.nodes.T, quad.linear_mesh.tets.T)
    key = lambda e: np.sort(e, axis=0)[0] * n + np.sort(e, axis=0)[1]
    order = np.argsort(key(quad.edges.T))
    mine = n + order[np.searchsorted(key(quad.edges.T)[order], key(flat.edges))]
    place = flat.p, mesh.nodes[mine].T
    curved = skfem.MeshTet2.from_mesh(flat)
    edge_dofs = skfem.Basis(flat, skfem.ElementTetP2()).edge_dofs[0]
    x = curved.doflocs.copy()
    x[:, edge_dofs] = place[1]
    basis = skfem.Basis(skfem.MeshTet2(x, curved.t), skfem.ElementVector(skfem.ElementTetP2()),
                        quadrature=(BARY[:, 1:].T, WEIGHTS / 6))
    lam, mu = E * NU / (1 + NU) / (1 - 2 * NU), E / 2 / (1 + NU)
    K = skfem.BilinearForm(lambda u, v, w: 2 * mu * ddot(sym_grad(u), sym_grad(v))
                           + lam * trace(sym_grad(u)) * trace(sym_grad(v))).assemble(basis)
    dofs = np.empty((mesh.num_nodes, 3), int)
    dofs[:n], dofs[mine] = basis.nodal_dofs.T, basis.edge_dofs.T
    pull = np.zeros(K.shape[0])
    fixed, given = [], {}
    for tag, value in (("y0", 0.0), ("y1", 1e-3)):
        for node in mesh.boundary[tag]:
            for k in range(3):
                pull[dofs[node, k]] = value * (k == 0)
                fixed.append(dofs[node, k])
                given[int(node), k] = value * (k == 0)
    reference = skfem.solve(*skfem.condense(K, np.zeros(K.shape[0]), x=pull, D=np.unique(fixed)))[dofs]
    ours = solve_elasticity_3d(mesh, prescribed_displacement=given, **STEEL).displacement
    assert np.abs(ours - reference).max() <= 1e-10 * np.abs(reference).max()


def test_face_integrals_agree_with_a_fine_rule_and_close_the_body():
    _, mesh = warped()
    faces = np.concatenate([mesh.tagged_faces[tag] for tag in mesh.tagged_faces])                      # wound outward
    points = _triangle_points(24)
    lam = points
    pairs = [(0, 1), (1, 2), (2, 0)]
    shape = np.column_stack((lam * (2 * lam - 1), *(4 * lam[:, i] * lam[:, j] for i, j in pairs)))
    measure = np.linalg.norm(face_points(mesh, faces, points)[1], axis=2) / len(points)
    size = mesh.face_shape_areas(faces).sum(axis=1).max()
    assert np.abs(mesh.face_shape_areas(faces) - measure @ shape).max() < 1e-3 * size
    products = np.einsum("fq,qi,qj->fij", measure, shape, shape)
    assert np.abs(mesh.face_shape_products(faces) - products).max() < 1e-3 * size
    assert mesh.face_shape_products(faces).sum(axis=2) == pytest.approx(mesh.face_shape_areas(faces), abs=1e-14)
    assert np.abs(mesh.face_area_vectors(faces).sum(axis=0)).max() < 1e-14                               # a closed skin
