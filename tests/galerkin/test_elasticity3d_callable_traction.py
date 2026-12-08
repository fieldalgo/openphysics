# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Callable traction on 3D elasticity faces (P1 and P2).

``traction={tag: field}`` with ``field(points (Q, 3), outward_normals (Q, 3)) -> (Q, 3)`` in Pa is integrated
with Dunavant's degree-6 rule (exact for a polynomial traction of degree up to 5 on P1 and 4 on P2 faces). Gates:
the engine load against an independent 8 x 8 Gauss-Duffy triangle rule of sum N_i t within 1e-10 relative, for
polynomial tractions of degree 3 and 4 (within the rule's exact range); patch 1 (a linear displacement, constant traction sigma n) and patch 2
(u = (yz, xz, xy), traction linear on each face) reproduced by P2 at n = 2 and 4 within 1e-12 (patch 2 on P1 is
reported only); the constant-vector path unchanged.
"""
import json

import numpy as np
import pytest

from galerkin import _elasticity3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

YOUNG, NU = 70e9, 0.3
MU = YOUNG/(2*(1 + NU))
LAM = YOUNG*NU/((1 + NU)*(1 - 2*NU))
FACES = ("x0", "x1", "y0", "y1", "z0", "z1")


def skewed(n):
    """A box with an affine map, so no face is axis-aligned."""
    box = box_mesh(1.0, 0.8, 0.6, n, n, n)
    affine = np.array([[1.0, -0.18, 0.23], [0.32, 0.95, 0.0], [0.04, 0.14, 1.12]])
    return Mesh3D(box.nodes @ affine.T, box.tets, tagged_faces=box.tagged_faces)


def stress_of(gradient):
    strain = 0.5*(gradient + np.swapaxes(gradient, -1, -2))
    return 2*MU*strain + LAM*np.trace(strain, axis1=-2, axis2=-1)[..., None, None]*np.eye(3)


# patch 1: u = G x (linear), constant stress
G1 = 1e-4*np.array([[1.0, 0.3, -0.2], [0.1, -0.5, 0.4], [0.25, 0.15, 0.7]])
SIGMA1 = stress_of(G1)


def u1(x):
    return x @ G1.T


def t1(points, normals):
    return normals @ SIGMA1.T


# patch 2: u = (yz, xz, xy), traceless strain, sigma = 2 mu eps linear in x, zero body force
SCALE2 = 1e-4


def u2(x):
    return SCALE2*np.column_stack([x[:, 1]*x[:, 2], x[:, 0]*x[:, 2], x[:, 0]*x[:, 1]])


def sigma2(x):
    eps = np.zeros((len(x), 3, 3))
    eps[:, 0, 1] = eps[:, 1, 0] = x[:, 2]
    eps[:, 0, 2] = eps[:, 2, 0] = x[:, 1]
    eps[:, 1, 2] = eps[:, 2, 1] = x[:, 0]
    return 2*MU*SCALE2*eps


def t2(points, normals):
    return np.einsum("qij,qj->qi", sigma2(points), normals)


def solve_patch(mesh, exact, field):
    """Prescribe the exact displacement on x0 (all components), traction on every other face."""
    held = {(int(n), a): float(exact(mesh.nodes[[n]])[0, a]) for n in np.unique(mesh.tagged_faces["x0"]) for a in range(3)}
    return solve_elasticity_3d(mesh, youngs_modulus=YOUNG, poisson_ratio=NU, prescribed_displacement=held,
                               traction={tag: field for tag in FACES if tag != "x0"})


@pytest.mark.parametrize("n", [2, 4])
@pytest.mark.parametrize("patch", ["patch1", "patch2"])
def test_p2_reproduces_the_patches(patch, n, record_property):
    mesh = QuadraticMesh3D.from_mesh(skewed(n))
    exact, field = (u1, t1) if patch == "patch1" else (u2, t2)
    result = solve_patch(mesh, exact, field)
    expected = exact(mesh.nodes)
    error = float(np.max(np.abs(result.displacement - expected))/np.max(np.abs(expected)))
    record_property(f"{patch}_p2_{n}", json.dumps(error))
    assert error <= 1e-12, error


@pytest.mark.parametrize("n", [2, 4])
def test_p1_patches(n, record_property):
    """Patch 1 exact on P1 (gated); patch 2 reported only (P1 cannot represent a quadratic field)."""
    mesh = skewed(n)
    errors = {}
    for patch, exact, field in (("patch1", u1, t1), ("patch2", u2, t2)):
        result = solve_patch(mesh, exact, field)
        expected = exact(mesh.nodes)
        errors[patch] = float(np.max(np.abs(result.displacement - expected))/np.max(np.abs(expected)))
    record_property(f"p1_{n}", json.dumps(errors))
    assert errors["patch1"] <= 1e-12, errors


def duffy_8x8():
    x, w = np.polynomial.legendre.leggauss(8)
    x, w = (x + 1)/2, w/2
    a, b = np.meshgrid(x, x, indexing="ij")
    bary = np.stack([(1 - a)*(1 - b), a, (1 - a)*b], axis=-1).reshape(-1, 3)
    weights = (2*w[:, None]*w[None, :]*(1 - a)).ravel()
    return bary, weights


def reference_load(mesh, tag, field, quadratic):
    """sum N_i t over the tag's faces with the 8 x 8 Gauss-Duffy rule and normals from the face winding check."""
    faces = mesh.tagged_faces[tag]
    corners = faces[:, :3]
    bary, weights = duffy_8x8()
    p = mesh.nodes[corners]
    cross = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    area = np.linalg.norm(cross, axis=1)/2
    normal = cross/np.linalg.norm(cross, axis=1)[:, None]
    center = mesh.nodes.mean(axis=0)
    normal *= np.sign(np.einsum("fi,fi->f", normal, p.mean(axis=1) - center))[:, None]    # convex box: outward
    load = np.zeros((len(mesh.nodes), 3))
    for f in range(len(faces)):
        points = bary @ p[f]
        values = field(points, np.repeat(normal[f][None], len(points), axis=0))
        if quadratic:
            lam = bary
            shape = np.concatenate([lam*(2*lam - 1), 4*np.stack([lam[:, 0]*lam[:, 1], lam[:, 1]*lam[:, 2],
                                                                   lam[:, 2]*lam[:, 0]], axis=1)], axis=1)
        else:
            shape = bary
        np.add.at(load, faces[f], area[f]*np.einsum("q,qi,qd->id", weights, shape, values))
    return load


def smooth(points, normals):
    """A traction of total degree 4 (exact for both rules with N_i of degree <= 2) plus a normal part."""
    x, y, z = points.T
    return np.column_stack([1e6*(1 + x*x*y*z), 2e5*(y**4 - x*z), -3e5*(z*z*x + 1)]) + 1e5*normals


def cubic(points, normals):
    """A traction of total degree 3."""
    x, y, z = points.T
    return np.column_stack([2e6*x*y*z - 1e5, 3e5*(x**3 - y*z), 1e6*z*z*y]) + 4e5*normals


@pytest.mark.parametrize("field", [cubic, smooth], ids=["degree3", "degree4"])
@pytest.mark.parametrize("quadratic", [False, True])
def test_load_against_an_independent_rule(quadratic, field, record_property):
    linear = skewed(2)
    mesh = QuadraticMesh3D.from_mesh(linear) if quadratic else linear
    tets = mesh.tets[:, :4]
    worst = 0.0
    for tag in FACES:
        engine = _elasticity3d.callable_traction_load(mesh.nodes, tets, mesh.tagged_faces[tag], field,
                                                      quadratic=quadratic)
        reference = reference_load(mesh, tag, field, quadratic)
        worst = max(worst, float(np.max(np.abs(engine - reference))/np.max(np.abs(reference))))
    record_property(f"load_{'p2' if quadratic else 'p1'}_{field.__name__}", json.dumps(worst))
    assert worst <= 1e-10, worst


@pytest.mark.parametrize("quadratic", [False, True])
def test_a_constant_callable_equals_the_constant_vector(quadratic):
    linear = skewed(2)
    mesh = QuadraticMesh3D.from_mesh(linear) if quadratic else linear
    vector = np.array([1e6, -2e5, 3e5])
    held = {(int(n), a): 0.0 for n in np.unique(mesh.tagged_faces["x0"]) for a in range(3)}
    common = dict(youngs_modulus=YOUNG, poisson_ratio=NU, prescribed_displacement=held)
    by_vector = solve_elasticity_3d(mesh, traction={"x1": vector}, **common)
    by_field = solve_elasticity_3d(mesh, traction={"x1": lambda p, n: np.tile(vector, (len(p), 1))}, **common)
    np.testing.assert_allclose(by_field.applied_force, by_vector.applied_force, rtol=0,
                               atol=1e-12*np.max(np.abs(by_vector.applied_force)))


def test_a_callback_is_called_once_and_its_shape_is_checked():
    mesh = skewed(1)
    held = {(int(n), a): 0.0 for n in np.unique(mesh.tagged_faces["x0"]) for a in range(3)}
    calls = []

    def field(points, normals):
        calls.append((points.shape, normals.shape))
        assert np.allclose(np.linalg.norm(normals, axis=1), 1.0)
        return np.zeros_like(points)

    solve_elasticity_3d(mesh, youngs_modulus=YOUNG, poisson_ratio=NU, prescribed_displacement=held,
                        traction={"x1": field})
    assert len(calls) == 1 and calls[0][0] == (12*len(mesh.tagged_faces["x1"]), 3)
    with pytest.raises(ValueError, match="traction callback"):
        solve_elasticity_3d(mesh, youngs_modulus=YOUNG, poisson_ratio=NU, prescribed_displacement=held,
                            traction={"x1": lambda p, n: np.zeros((len(p), 2))})
    with pytest.raises(ValueError, match="traction callback"):
        solve_elasticity_3d(mesh, youngs_modulus=YOUNG, poisson_ratio=NU, prescribed_displacement=held,
                            traction={"x1": lambda p, n: np.full_like(p, np.nan)})


def test_outward_normals_point_out_of_the_box():
    mesh = skewed(2)
    center = mesh.nodes.mean(axis=0)
    for tag in FACES:
        faces = mesh.tagged_faces[tag]
        reversed_faces = faces[:, ::-1]                          # the winding does not decide the direction
        for f in (faces, reversed_faces):
            normals = _elasticity3d.outward_normals(mesh.nodes, mesh.tets, f)
            assert np.all(np.einsum("fi,fi->f", normals, mesh.nodes[f].mean(axis=1) - center) > 0)
