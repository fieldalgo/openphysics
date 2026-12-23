# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.hyperelasticity3d: the St. Venant-Kirchhoff model and the vertex load of solve_hyperelastic_3d.

Gates registered before the model was written (2026-12-23, steady 3D fluid-structure interaction, gates U):
- U1 homogeneous uniaxial stretch a = 1.2 of a unit cube on rollers, laterally free: the lateral stretch b solves
  S22 = 0 (a scalar root) and the end reaction is a S11 within 1e-10 relative;
- U2 the tangent against central differences of the stress, within 1e-6 relative;
- U3 at a strain of 1e-6 the displacement is the one of solve_elasticity_3d within 1e-3 relative;
- U-small: a homogeneous stretch of strain 1e-10 converges and its reaction is the linear one within 1e-6
  relative (the strain is formed from the displacement gradient, so it keeps its digits);
- U4 a vertex load equal to the consistent load of a uniform traction gives the traction's solution within
  1e-12 relative.
"""
import numpy as np
import pytest
from scipy.optimize import brentq

from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.hyperelasticity3d import StVenantKirchhoff, solve_hyperelastic_3d, st_venant_kirchhoff_stress
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

E, NU = 2.0e5, 0.3
MU, LAM = E / (2 * (1 + NU)), E * NU / ((1 + NU) * (1 - 2 * NU))
SVK = StVenantKirchhoff()


def _rollers(mesh, stretch):
    """u_x = 0 on X = 0 and (stretch - 1) on X = 1, u_y = 0 on Y = 0, u_z = 0 on Z = 0; the sides are free."""
    X = mesh.nodes
    held = {}
    for axis in range(3):
        for n in np.flatnonzero(np.abs(X[:, axis]) < 1e-12):
            held[(int(n), axis)] = 0.0
    for n in np.flatnonzero(np.abs(X[:, 0] - 1) < 1e-12):
        held[(int(n), 0)] = stretch - 1.0
    return held


def _end_reaction(mesh, result):
    return float(result.reaction_force[np.abs(mesh.nodes[:, 0] - 1) < 1e-12, 0].sum())


def _uniaxial_closed_form(a):
    """a S11 of St. Venant-Kirchhoff under F = diag(a, b, b) with b the root of S22(b) = 0."""
    e11 = (a * a - 1) / 2

    def s22(b):
        e22 = (b * b - 1) / 2
        return LAM * (e11 + 2 * e22) + 2 * MU * e22
    b = brentq(s22, 0.5, 1.0 + 1e-9, xtol=1e-15, rtol=4 * np.finfo(float).eps)
    e22 = (b * b - 1) / 2
    return a * (LAM * (e11 + 2 * e22) + 2 * MU * e11), b


def test_u1_uniaxial_stretch_has_the_closed_form_reaction(record_property):
    mesh = QuadraticMesh3D(box_mesh(1.0, 1.0, 1.0, 2, 2, 2))
    a = 1.2
    result = solve_hyperelastic_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_rollers(mesh, a),
                                   model=SVK, load_steps=4, relative_tolerance=1e-12)
    expected, b = _uniaxial_closed_form(a)
    error = abs(_end_reaction(mesh, result) / expected - 1)
    record_property("relative_error", error)
    assert error <= 1e-10, error
    lateral = np.max(np.abs(result.displacement[:, 1] - (b - 1) * mesh.nodes[:, 1]))
    assert lateral <= 1e-10 * abs(b - 1), lateral


def test_u2_tangent_matches_central_differences(record_property):
    rng = np.random.default_rng(20261223)
    worst = 0.0
    for _ in range(4):
        h = 0.2 * rng.standard_normal((3, 3))
        _w, _p, tangent = st_venant_kirchhoff_stress(h, MU, LAM, tangent=True)
        step = 1e-6
        numeric = np.zeros_like(tangent)
        for k in range(3):
            for ell in range(3):
                d = np.zeros((3, 3))
                d[k, ell] = step
                numeric[:, :, k, ell] = (st_venant_kirchhoff_stress(h + d, MU, LAM)[1]
                                         - st_venant_kirchhoff_stress(h - d, MU, LAM)[1]) / (2 * step)
        worst = max(worst, float(np.max(np.abs(numeric - tangent)) / np.max(np.abs(tangent))))
        assert np.allclose(tangent, np.einsum("iJkL->kLiJ", tangent), rtol=0, atol=1e-12 * np.max(np.abs(tangent)))
    record_property("relative_error", worst)
    assert worst <= 1e-6, worst


def test_u2_energy_and_stress_are_consistent():
    rng = np.random.default_rng(7)
    h = 0.1 * rng.standard_normal((3, 3))
    _w, p = st_venant_kirchhoff_stress(h, MU, LAM)
    step = 1e-6
    numeric = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            d = np.zeros((3, 3))
            d[i, j] = step
            numeric[i, j] = (st_venant_kirchhoff_stress(h + d, MU, LAM)[0]
                             - st_venant_kirchhoff_stress(h - d, MU, LAM)[0]) / (2 * step)
    assert np.max(np.abs(numeric - p)) <= 1e-6 * np.max(np.abs(p))


def test_u3_small_strain_is_linear_elasticity(record_property):
    mesh = QuadraticMesh3D(box_mesh(1.0, 0.5, 0.5, 4, 2, 2))
    X = mesh.nodes
    clamp = {(int(n), c): 0.0 for n in np.flatnonzero(np.abs(X[:, 0]) < 1e-12) for c in range(3)}
    traction = {"x1": (1e-6 * E, 0.3e-6 * E, -0.2e-6 * E)}
    svk = solve_hyperelastic_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=clamp, model=SVK,
                                traction=traction, load_steps=1)
    linear = solve_elasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=clamp,
                                 traction=traction)
    error = float(np.max(np.abs(svk.displacement - linear.displacement)) / np.max(np.abs(linear.displacement)))
    record_property("relative_error", error)
    assert error <= 1e-3, error


def test_u_small_strain_of_1e_10_keeps_its_digits(record_property):
    mesh = QuadraticMesh3D(box_mesh(1.0, 1.0, 1.0, 2, 2, 2))
    strain = 1e-10
    result = solve_hyperelastic_3d(mesh, youngs_modulus=E, poisson_ratio=NU,
                                   prescribed_displacement=_rollers(mesh, 1.0 + strain), model=SVK, load_steps=1)
    error = abs(_end_reaction(mesh, result) / (E * strain) - 1)
    record_property("relative_error", error)
    assert error <= 1e-6, error


@pytest.mark.parametrize("model", [None, SVK], ids=["neo-hookean", "svk"])
def test_u4_vertex_load_is_the_consistent_traction_load(model, record_property):
    mesh = box_mesh(1.0, 0.5, 0.5, 4, 2, 2)
    X = mesh.nodes
    clamp = {(int(n), c): 0.0 for n in np.flatnonzero(np.abs(X[:, 0]) < 1e-12) for c in range(3)}
    t = np.array([1e-3 * E, 0.4e-3 * E, 0.1e-3 * E])
    faces = mesh.tagged_faces["x1"]
    p = X[faces]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    load = np.zeros((mesh.num_nodes, 3))
    np.add.at(load, faces, area[:, None, None] * t / 3)
    force = {int(n): tuple(load[n]) for n in np.unique(faces)}
    common = dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=clamp, model=model, load_steps=2)
    by_traction = solve_hyperelastic_3d(mesh, traction={"x1": tuple(t)}, **common)
    by_vertices = solve_hyperelastic_3d(mesh, force=force, **common)
    error = float(np.max(np.abs(by_vertices.displacement - by_traction.displacement))
                  / np.max(np.abs(by_traction.displacement)))
    record_property("relative_error", error)
    assert error <= 1e-12, error
    assert np.max(np.abs(by_vertices.applied_force - by_traction.applied_force)) <= 1e-12 * np.max(np.abs(load))


def test_vertex_load_scales_with_the_load_factor_and_balances_the_reactions():
    mesh = QuadraticMesh3D(box_mesh(1.0, 0.5, 0.5, 2, 1, 1))
    X = mesh.nodes
    clamp = {(int(n), c): 0.0 for n in np.flatnonzero(np.abs(X[:, 0]) < 1e-12) for c in range(3)}
    tip = int(np.flatnonzero((np.abs(X[:, 0] - 1) < 1e-12) & (np.abs(X[:, 1]) < 1e-12)
                             & (np.abs(X[:, 2]) < 1e-12))[0])
    f = (0.0, -1e-2 * E, 0.0)
    result = solve_hyperelastic_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=clamp, model=SVK,
                                   force={tip: f}, load_steps=3)
    assert np.allclose(result.applied_force[tip], f, rtol=0, atol=0)
    total = result.reaction_force.sum(axis=0) + result.applied_force.sum(axis=0)
    assert np.max(np.abs(total)) <= 1e-9 * abs(f[1])


@pytest.mark.parametrize("force,words", [
    ({0.5: (1.0, 0.0, 0.0)}, "integer"),
    ({10 ** 6: (1.0, 0.0, 0.0)}, "not a node"),
    ({0: (1.0, 0.0)}, "three components"),
    ({0: (np.nan, 0.0, 0.0)}, "finite"),
    ([(0, (1.0, 0.0, 0.0))], "map node"),
], ids=["float-key", "out-of-range", "two-components", "nan", "list"])
def test_vertex_load_refusals(force, words):
    mesh = QuadraticMesh3D(box_mesh(1.0, 1.0, 1.0, 1, 1, 1))
    X = mesh.nodes
    clamp = {(int(n), c): 0.0 for n in np.flatnonzero(np.abs(X[:, 0]) < 1e-12) for c in range(3)}
    with pytest.raises(ValueError, match=words):
        solve_hyperelastic_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=clamp, model=SVK,
                              force=force)


def test_vertex_load_refuses_text():
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    clamp = {(int(n), c): 0.0 for n in np.flatnonzero(np.abs(mesh.nodes[:, 0]) < 1e-12) for c in range(3)}
    with pytest.raises(TypeError):
        solve_hyperelastic_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=clamp,
                              force={1: "1 N"})


def test_nodal_forces_at_midpoints_are_the_consistent_traction_load(record_property):
    """On ten-node tetrahedra the consistent load of a uniform traction sits on the face midpoints (area/3 each, zero
    at the corners); given as nodal forces it gives the traction's solution."""
    mesh = QuadraticMesh3D(box_mesh(1.0, 0.5, 0.5, 2, 1, 1))
    X = mesh.nodes
    clamp = {(int(n), c): 0.0 for n in np.flatnonzero(np.abs(X[:, 0]) < 1e-12) for c in range(3)}
    t = np.array([1e-3 * E, 0.4e-3 * E, 0.1e-3 * E])
    faces = mesh.tagged_faces["x1"]
    corners = X[faces[:, :3]]
    area = 0.5 * np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1)
    load = np.zeros((mesh.num_nodes, 3))
    np.add.at(load, faces[:, 3:], area[:, None, None] * t / 3)
    force = {int(n): tuple(load[n]) for n in np.unique(faces[:, 3:])}
    common = dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=clamp, model=SVK, load_steps=2)
    a = solve_hyperelastic_3d(mesh, traction={"x1": tuple(t)}, **common)
    b = solve_hyperelastic_3d(mesh, force=force, **common)
    error = float(np.max(np.abs(a.displacement - b.displacement)) / np.max(np.abs(a.displacement)))
    record_property("relative_error", error)
    assert error <= 1e-12, error
