# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form oblique cuts of prescribed solid fields, including quadratic thermal stress."""
import numpy as np
import pytest

from galerkin import QuadraticMesh3D
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d


def _prescribe(u):
    return {(n, a): u[n, a] for n in range(len(u)) for a in range(3)}


def test_oblique_section_of_quadratic_temperature_and_displacement():
    lx, ly, lz = .08, .044, .026
    mesh = QuadraticMesh3D.from_mesh(box_mesh(lx, ly, lz, 3, 2, 2))
    young, nu, alpha = 87e9, .23, 12e-6
    mu = young / (2 * (1 + nu))
    lam = 2 * mu * nu / (1 - 2 * nu)

    def rise(x, y, z):
        return 8 + 190 * x + 2.4e4 * y**2 - 3.5e4 * x * z

    x, y, z = mesh.nodes.T
    # Displacement in metres, Hessian entries in 1/m. All shear components vary.
    u = np.stack([.016*x*y + .007*z*z, -.011*y*z + .009*x*x, .021*z*x - .006*y*y], axis=1)
    result = solve_thermoelasticity_3d(
        mesh, temperature=302 + rise(x, y, z), stress_free_temperature=302, linear_expansion_coefficient=alpha,
        youngs_modulus=young, poisson_ratio=nu, prescribed_displacement=_prescribe(u))
    # z=h+a*x+b*y stays strictly between the top and bottom faces. Its
    # footprint in xy is exactly the whole rectangle, independent of tetrahedra.
    h, a, b = .00937, .106, -.073
    pos = np.array([0., 0., h])
    origin = np.array([-.013, .012, .033])
    raw = np.array([-a, -b, 1.])
    normal = raw / np.linalg.norm(raw)
    roots, weights = np.polynomial.legendre.leggauss(5)
    xx, yy = np.meshgrid(lx * (roots + 1) / 2, ly * (roots + 1) / 2)
    xyz = np.column_stack((xx.ravel(), yy.ravel(), (h + a * xx + b * yy).ravel()))
    w = np.outer(weights, weights).ravel() * lx * ly * np.linalg.norm(raw) / 4
    grad = np.array([[[.016*y, .016*x, .014*z], [.018*x, -.011*z, -.011*y],
                      [.021*z, -.012*y, .021*x]] for x, y, z in xyz])
    strain = .5 * (grad + grad.transpose(0, 2, 1)) - (alpha * rise(*xyz.T))[:, None, None] * np.eye(3)
    sigma = 2 * mu * strain + lam * np.trace(strain, axis1=1, axis2=2)[:, None, None] * np.eye(3)
    for n in [normal, -normal]:
        traction = sigma @ n
        force = w @ traction
        for ref in (None, origin):
            kw = {} if ref is None else {"moment_origin": ref}
            section = result.section_resultant(position=pos, outward_normal=3.7 * n, **kw)
            moment = w @ np.cross(xyz - (pos if ref is None else ref), traction)
            assert section.area == pytest.approx(w.sum(), rel=1e-12)
            np.testing.assert_allclose(section.centroid, w @ xyz / w.sum(), rtol=0, atol=1e-13)
            np.testing.assert_allclose(section.outward_normal, n, rtol=0, atol=1e-13)
            for measured, expected in ((section.force, force), (section.tangential_force, force - n * (force @ n)),
                                       (section.moment, moment), (section.bending_moment, moment - n * (moment @ n))):
                np.testing.assert_allclose(measured, expected, rtol=0., atol=1e-11 * max(abs(expected)))
            assert section.normal_force == pytest.approx(force @ n, rel=1e-11)
            assert section.torsional_moment == pytest.approx(moment @ n, rel=1e-11)


def test_material_face_reports_stress_from_the_selected_halfspace():
    box = box_mesh(.04, .025, .015, 2, 1, 1)
    young = {"soft": 22e9, "stiff": 107e9}
    region = (box.nodes[box.tets, 0].mean(axis=1) > .02).astype(int)
    mesh = Mesh3D(box.nodes, box.tets, regions=region, region_names=list(young), tagged_faces=box.tagged_faces)
    strain = 1.7e-4
    u = np.zeros_like(mesh.nodes)
    u[:, 0] = strain * mesh.nodes[:, 0]
    # All nodes are held deliberately. Normal stresses differ across the face.
    result = solve_elasticity_3d(mesh, youngs_modulus=young, poisson_ratio=0., prescribed_displacement=_prescribe(u))
    origin = np.array([-.001, .031, .012])
    center = np.array([.02, .0125, .0075])
    for sign, material in ((1., "soft"), (-1., "stiff")):
        n = np.array([sign, 0., 0.])
        force = n * (.025 * .015 * young[material] * strain)
        for regions in (None, material):
            cut = result.section_resultant(position=center, outward_normal=n, moment_origin=origin, regions=regions)
            assert cut.area == pytest.approx(.025 * .015, rel=1e-12)
            np.testing.assert_allclose(cut.force, force, rtol=1e-12, atol=1e-10)
            np.testing.assert_allclose(cut.moment, np.cross(center - origin, force), rtol=1e-12, atol=1e-11)
