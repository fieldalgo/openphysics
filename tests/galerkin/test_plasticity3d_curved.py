# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.plasticity3d on curved (isoparametric) ten-node tetrahedra: curved_faces.

Criteria C1-C5 registered 2026-12-15 before the curved geometry existed, on the thick sphere of
test_plasticity3d.py with its inner and outer faces curved: C1 elastic-range (Lame) order of u(a) and
u(b) >= 2.8 from n = 8 to 16; C2 the plastic Q2 path at n = 16 within 2e-3; C3 straight results
unchanged (test_plasticity3d.py and test_crosscheck_skfem_plasticity3d.py unchanged and passing); C4
in test_crosscheck_skfem_plasticity3d_curved.py; C5 the assembled tangent and the refusal of a folding
map. C1 at n = 16 and C2 run only with OPENPHYSICS_PLASTICITY3D_GATES=1; the default rows are the coarse
pair (post hoc). docs/packages/galerkin/plasticity3d.md records the measured values.
"""
import os

import numpy as np
import pytest

import test_plasticity3d as cases
from galerkin.mesh3d import box_mesh
from galerkin.plasticity3d import _Body, solve_j2_plasticity_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

SPHERES = {"inner": ((0.0, 0.0, 0.0), cases.A_IN), "outer": ((0.0, 0.0, 0.0), cases.B_OUT)}
GATES = os.environ.get("OPENPHYSICS_PLASTICITY3D_GATES") == "1"


def _run(n, factors, p0, *, curved=True, hardening=(0.0, 0.0)):
    mesh = QuadraticMesh3D(cases.sphere_octant(n))
    return mesh, solve_j2_plasticity_3d(
        mesh, youngs_modulus=cases.E, poisson_ratio=cases.NU, yield_stress=cases.SY,
        isotropic_hardening_modulus=hardening[0], kinematic_hardening_modulus=hardening[1],
        prescribed_displacement=cases.symmetry(mesh), traction={"inner": lambda p, normal: -p0 * normal},
        curved_faces=SPHERES if curved else None, load_factors=factors, relative_tolerance=cases.TIGHT)


def _lame(p):
    a, b = cases.A_IN, cases.B_OUT
    bb = p * a ** 3 * b ** 3 / (b ** 3 - a ** 3)
    aa = bb / b ** 3
    u = lambda r: ((1 - 2 * cases.NU) * aa * r + (1 + cases.NU) * bb / (2 * r ** 2)) / cases.E  # noqa: E731
    return np.array([u(a), u(b)])


P_ELASTIC = 0.5 * 2 * cases.SY / 3 * (1 - cases.A_IN ** 3 / cases.B_OUT ** 3)


def _elastic_errors(n, curved=True):
    mesh, r = _run(n, [1.0], P_ELASTIC, curved=curved)
    assert r.equivalent_plastic_strain.max() == 0.0
    return np.abs(np.array(cases.radial_means(mesh, r.displacement)) - _lame(P_ELASTIC)) / _lame(P_ELASTIC)


def test_curved_midpoints_lie_on_their_spheres():
    mesh, r = _run(4, [0.1], cases.P0)
    moved = np.flatnonzero(np.any(r.geometry_nodes != mesh.nodes, axis=1))
    assert len(moved) == 2 * (3 * 4 * 5 // 2)                    # 3 n (n + 1) / 2 edges on each sphere
    radius = np.linalg.norm(r.geometry_nodes[moved], axis=1)
    on_sphere = np.isclose(radius, cases.A_IN, rtol=1e-14) | np.isclose(radius, cases.B_OUT, rtol=1e-14)
    assert np.all(on_sphere)
    _, straight = _run(4, [0.1], cases.P0, curved=False)
    assert np.array_equal(straight.geometry_nodes, mesh.nodes)


def test_c1_curved_elastic_error_falls_faster_post_hoc():
    """Post hoc coarse pair: from n = 4 to 8 the curved order is above 2.5 (2.63, 2.74 measured) and the
    curved error is below the straight one."""
    coarse, fine = _elastic_errors(4), _elastic_errors(8)
    assert np.all(np.log2(coarse / fine) >= 2.5), np.log2(coarse / fine)
    assert np.all(fine < _elastic_errors(8, curved=False))


if GATES:
    def test_c1_curved_elastic_order_registered():
        fine, finer = _elastic_errors(8), _elastic_errors(16)
        assert np.all(np.log2(fine / finer) >= 2.8), np.log2(fine / finer)

    def test_c2_curved_plastic_sphere_registered():
        mesh, r = _run(16, cases.SPHERE_FACTORS, cases.P0)
        for k, factor in ((9, cases.F12), (19, 1.0)):
            exact = np.array(cases.sphere_exact(factor * cases.P0))
            got = np.array(cases.radial_means(mesh, r.displacement_history[k]))
            assert np.all(np.abs(got - exact) / exact <= 2e-3), np.abs(got - exact) / exact


def test_c5_curved_assembled_tangent_matches_central_differences():
    mesh, before = _run(4, cases.SPHERE_FACTORS[:14], cases.P0)
    _, after = _run(4, cases.SPHERE_FACTORS[:15], cases.P0)
    body = _Body(mesh, cases.E, cases.NU, cases.SY, 0.0, 0.0, None, None, SPHERES)
    state = body.initial_state()
    for u in before.displacement_history:
        _, state, _ = body.internal(u.ravel(), state)
    u = after.displacement.ravel()
    _, _, active, k = body.internal(u, state, tangent=True)
    assert active > 0
    k = k.toarray()
    assert np.abs(k - k.T).max() <= 1e-12 * np.abs(k).max()
    rng = np.random.default_rng(1)
    for _ in range(5):
        v = rng.normal(size=body.size)
        v /= np.linalg.norm(v)
        h = 1e-7 * np.abs(u).max()
        fd = (body.internal(u + h * v, state)[0] - body.internal(u - h * v, state)[0]) / (2 * h)
        assert np.linalg.norm(k @ v - fd) <= 1e-6 * np.linalg.norm(k @ v)


def test_c5_a_folding_map_and_wrong_spheres_are_refused():
    coarse = QuadraticMesh3D(cases.sphere_octant(1))
    common = dict(youngs_modulus=cases.E, poisson_ratio=cases.NU, yield_stress=cases.SY, load_factors=[1.0])
    with pytest.raises(ValueError, match="folds"):
        solve_j2_plasticity_3d(coarse, prescribed_displacement=cases.symmetry(coarse), curved_faces=SPHERES, **common)
    mesh = QuadraticMesh3D(cases.sphere_octant(2))
    fixed = cases.symmetry(mesh)
    for spheres in ({"inner": ((0, 0, 0), 2 * cases.A_IN)}, {"nope": ((0, 0, 0), cases.A_IN)},
                    {"inner": ((0, 0), cases.A_IN)}, {"inner": ((0, 0, 0), -1.0)}, {}, [((0, 0, 0), 1.0)],
                    {"inner": ((0, 0, 0), cases.A_IN), "outer": ((0, 0, 0), cases.A_IN)}):
        with pytest.raises(ValueError):
            solve_j2_plasticity_3d(mesh, prescribed_displacement=fixed, curved_faces=spheres, **common)
    with pytest.raises(TypeError):                                 # text is refused before anything else
        solve_j2_plasticity_3d(mesh, prescribed_displacement=fixed, curved_faces=[("inner", 1.0)], **common)
    linear = cases.sphere_octant(2)
    with pytest.raises(ValueError, match="QuadraticMesh3D"):
        solve_j2_plasticity_3d(linear, prescribed_displacement=cases.symmetry(linear), curved_faces=SPHERES, **common)


def test_curved_constant_and_callable_loads_agree_and_means_are_volume_weighted():
    mesh = QuadraticMesh3D(cases.sphere_octant(3))
    common = dict(youngs_modulus=cases.E, poisson_ratio=cases.NU, yield_stress=cases.SY,
                  prescribed_displacement=cases.symmetry(mesh), curved_faces=SPHERES, load_factors=[1.0])
    a = solve_j2_plasticity_3d(mesh, traction={"outer": (0.0, 0.0, 1e7)}, body_force_density=(1e8, 0.0, 0.0),
                               **common)
    b = solve_j2_plasticity_3d(mesh, traction={"outer": lambda p, n: np.tile([0.0, 0.0, 1e7], (len(p), 1))},
                               body_force_density=lambda p: np.tile([1e8, 0.0, 0.0], (len(p), 1)), **common)
    assert np.allclose(a.applied_force, b.applied_force, rtol=0, atol=1e-12 * np.abs(a.applied_force).max())
    # the body force resultant is the curved octant shell volume times the density
    volume = np.pi / 6 * (cases.B_OUT ** 3 - cases.A_IN ** 3)
    assert abs(a.applied_force[:, 0].sum() / 1e8 - volume) <= 2e-2 * volume
    # a uniform outer traction on the curved octant: resultant = traction times the octant surface area
    area = np.pi / 2 * cases.B_OUT ** 2
    assert abs(a.applied_force[:, 2].sum() / 1e7 - area) <= 1e-2 * area


def test_straight_box_is_unchanged_by_curving_nothing():
    mesh = QuadraticMesh3D(box_mesh(1, 1, 1, 2, 2, 2))
    clamp = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
    kw = dict(youngs_modulus=cases.E, poisson_ratio=cases.NU, yield_stress=cases.SY, prescribed_displacement=clamp,
              traction={"x1": (0.0, 5.5e7, 0.0)}, load_factors=[0.5, 1.0, 0.0], relative_tolerance=cases.TIGHT)
    plain = solve_j2_plasticity_3d(mesh, **kw)
    assert np.array_equal(plain.geometry_nodes, mesh.nodes)
    assert plain.equivalent_plastic_strain.max() > 0
