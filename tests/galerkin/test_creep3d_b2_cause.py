# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Why B2(b) converges slowly: criteria C1-C3, registered with the parent session before the code.

Question: is the order 0.75-0.88 of the elastic 3D cylinder against Timoshenko (i) the pre-asymptotic
range of P1's first-order stress convergence, or (ii) a difference between the compared models?
Analysis before the results: with the B2 supports the generalized-plane-strain field is an exact 3D
elasticity solution, so only the polygonal outer face and the element-mean temperature differ, both
O(h^2); the prediction is (i). Reading registered with the criteria: C1(a) and C1(b) both met -> (i);
C1(a) stress order still < 0.9 at 32 -> 64 with C1(b) met -> a P1-side cause (mesh structure);
both not met -> look at the model comparison (ii).

- C1 Timoshenko cylinder (no creep, dT = 100 K), quarter-cylinder meshes nr = 8, 16, 32, 64:
  (a) P1 (_creep3d, tied top face): element-mean stress L2 order >= 0.9 at 32 -> 64, nodal displacement
      L2 order >= 1.8 at 32 -> 64 (slow);
  (b) P2 (solve_thermoelasticity_3d on QuadraticMesh3D, top u_z prescribed to its exact value
      eps0 H, eps0 = alpha dT / 2), nr = 8, 16, 32: stress order >= 1.8 at 16 -> 32 (slow).
- C2 Saint-Venant pure bending of a half cylinder (the half x >= 0, -90..90 degrees, so that x = 0 is its
  symmetry plane; the registration's "0-180 degrees" named the span, not the start; length 2b, nr layers),
  exact displacement on both ends, lateral face traction free (also on the polygon: sigma = sigma_zz
  e_z e_z): (a) P2 at nr = 8 within 1e-9 relative; (b) P1 at nr = 8, 16, 32, stress order 1 +- 0.1 at
  16 -> 32 (not slow, as registered).
- C3 creep coupling: B2 with Garofalo at nr = 8, 16, 32, 64 against a 1600-element 1D reference on the
  same backward Euler grid; order >= 0.9 at 32 -> 64 (slow).
Small SI values compared with pytest.approx carry abs=0.
"""
import numpy as np
import pytest

from galerkin import _creep3d as c3
from galerkin.mesh3d import Mesh3D
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from test_creep3d_cylinder import GAROFALO, Radial, _errors, run_3d

E, NU, CTE, T_REF = 50e9, 0.35, 22e-6, 298.15
B = 1e-3
D_T = 100.0


def cylinder(nr, sectors, layers, length, start=0.0):
    """Rings k = 1..nr of sectors * k + 1 nodes over start..start + sectors * 45 degrees, ``layers`` layers
    of prisms over [0, length], each prism in 3 tetrahedra (sorted-vertex split, conforming)."""
    span = sectors * np.pi / 4
    points, rings = [(0.0, 0.0)], [[0]]
    for k in range(1, nr + 1):
        ring = []
        count = sectors * k
        for j in range(count + 1):
            angle = start + span * j / count
            r = B * k / nr
            x, y = r * np.cos(angle), r * np.sin(angle)
            if np.isclose(abs(angle), np.pi / 2):
                x = 0.0
            if np.isclose(angle, 0.0) or np.isclose(angle, np.pi):
                y = 0.0
            ring.append(len(points))
            points.append((x, y))
        rings.append(ring)
    triangles = []
    for k in range(1, nr + 1):
        inner, outer = rings[k - 1], rings[k]
        if len(inner) == 1:
            triangles += [(inner[0], outer[j], outer[j + 1]) for j in range(len(outer) - 1)]
            continue
        ai, ao = np.linspace(0, 1, len(inner)), np.linspace(0, 1, len(outer))
        i = j = 0
        while i < len(inner) - 1 or j < len(outer) - 1:
            if j < len(outer) - 1 and (i == len(inner) - 1 or ao[j + 1] <= ai[i + 1]):
                triangles.append((inner[i], outer[j], outer[j + 1]))
                j += 1
            else:
                triangles.append((inner[i], outer[j], inner[i + 1]))
                i += 1
    xy = np.array(points)
    n = len(xy)
    z = np.linspace(0.0, length, layers + 1)
    nodes = np.vstack([np.column_stack([xy, np.full(n, zk)]) for zk in z])
    tets = []
    for layer in range(layers):
        off = layer * n
        for tri in triangles:
            a, b, c = sorted(tri)
            a, b, c = a + off, b + off, c + off
            A, Bt, C = a + n, b + n, c + n
            tets += [(a, b, c, C), (a, b, Bt, C), (a, A, Bt, C)]
    tets = np.array(tets)
    p = nodes[tets]
    vol = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])
    flip = vol < 0
    tets[flip, 0], tets[flip, 1] = tets[flip, 1].copy(), tets[flip, 0].copy()
    return Mesh3D(nodes, tets)


def order(errors):
    e = np.asarray(errors)
    return np.log2(e[:-1] / e[1:])


def volumes(mesh):
    return np.abs(np.linalg.det(mesh.nodes[mesh.tets[:, 1:4]] - mesh.nodes[mesh.tets[:, :1]])) / 6.0


# exact fields ------------------------------------------------------------------------------------

def timoshenko_stress(r):
    c = CTE * E * D_T / (1 - NU)
    rho = (r / B) ** 2
    return c * (rho - 1) / 4, c * (3 * rho - 1) / 4, c * (rho - 0.5)


def timoshenko_displacement(points):
    """u_r = r eps_theta and u_z = eps0 z from Hooke's law on the exact stresses."""
    r = np.hypot(points[:, 0], points[:, 1])
    sr, st, sz = timoshenko_stress(r)
    temperature = D_T * (1 - (r / B) ** 2)
    eps_t = (st - NU * (sr + sz)) / E + CTE * temperature
    eps0 = CTE * D_T / 2
    with np.errstate(invalid="ignore", divide="ignore"):
        cos = np.where(r > 0, points[:, 0] / np.where(r > 0, r, 1.0), 0.0)
        sin = np.where(r > 0, points[:, 1] / np.where(r > 0, r, 1.0), 0.0)
    ur = r * eps_t
    return np.column_stack([ur * cos, ur * sin, eps0 * points[:, 2]])


def stress_errors(mesh, stress, centroid):
    """Element-mean sigma_zz and hoop against the exact values at the centroid: relative L2, the larger."""
    r = np.hypot(centroid[:, 0], centroid[:, 1])
    phi = np.arctan2(centroid[:, 1], centroid[:, 0])
    sin, cos = np.sin(phi), np.cos(phi)
    hoop = stress[:, 0, 0] * sin ** 2 + stress[:, 1, 1] * cos ** 2 - 2 * stress[:, 0, 1] * sin * cos
    _, st, sz = timoshenko_stress(r)
    vol = volumes(mesh)
    out = []
    for got, want in ((stress[:, 2, 2], sz), (hoop, st)):
        out.append(np.sqrt(np.sum(vol * (got - want) ** 2) / np.sum(vol * want ** 2)))
    return max(out)


def quarter_supports(nodes, height, top_value=None):
    x, y, z = nodes.T
    fixed = {}
    for i in range(len(nodes)):
        if x[i] == 0.0:
            fixed[(i, 0)] = 0.0
        if y[i] == 0.0:
            fixed[(i, 1)] = 0.0
        if z[i] == 0.0:
            fixed[(i, 2)] = 0.0
        if top_value is not None and z[i] == height:
            fixed[(i, 2)] = top_value
    return fixed


# C1 ----------------------------------------------------------------------------------------------

@pytest.mark.slow
def test_c1a_p1_timoshenko_cylinder():
    stress_e, disp_e = [], []
    for nr in (8, 16, 32, 64):
        height = B / nr
        mesh = cylinder(nr, 2, 1, height)
        r = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
        temperature = T_REF + D_T * (1 - (r / B) ** 2)
        top = np.flatnonzero(mesh.nodes[:, 2] == height)
        h = c3.solve_creep_history_3d(mesh, time=[0.0, 1.0], temperature=[temperature, temperature],
                                      youngs_modulus=E, poisson_ratio=NU, linear_expansion_coefficient=CTE,
                                      stress_free_temperature=T_REF, law=None,
                                      prescribed_displacement=quarter_supports(mesh.nodes, height), tied=[(top, 2)],
                                      relative_tolerance=1e-12)
        stress = c3._creep.from_mandel(h.stress[0])
        stress_e.append(stress_errors(mesh, stress, mesh.nodes[mesh.tets].mean(axis=1)))
        exact = timoshenko_displacement(mesh.nodes)
        disp_e.append(np.sqrt(np.sum((h.displacement[0] - exact) ** 2) / np.sum(exact ** 2)))
    print(f"C1(a) stress {stress_e} orders {order(stress_e)}; displacement {disp_e} orders {order(disp_e)}")
    assert order(stress_e)[-1] >= 0.9, (stress_e, order(stress_e))
    assert order(disp_e)[-1] >= 1.8, (disp_e, order(disp_e))


@pytest.mark.slow
def test_c1b_p2_timoshenko_cylinder():
    from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
    errors = []
    for nr in (8, 16, 32):
        height = B / nr
        mesh = QuadraticMesh3D.from_mesh(cylinder(nr, 2, 1, height))
        r = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
        temperature = T_REF + D_T * (1 - (r / B) ** 2)
        fixed = quarter_supports(mesh.nodes, height, top_value=CTE * D_T / 2 * height)
        result = solve_thermoelasticity_3d(mesh, temperature=temperature, stress_free_temperature=T_REF,
                                           linear_expansion_coefficient=CTE, youngs_modulus=E, poisson_ratio=NU,
                                           prescribed_displacement=fixed)
        linear = mesh.linear_mesh
        errors.append(stress_errors(linear, result.stress, linear.nodes[linear.tets].mean(axis=1)))
    print(f"C1(b) P2 stress {errors} orders {order(errors)}")
    assert order(errors)[-1] >= 1.8, (errors, order(errors))


# C2 ----------------------------------------------------------------------------------------------

KAPPA = 2.0                        # 1/m


def bending_displacement(p):
    x, y, z = p.T
    return np.column_stack([-NU * KAPPA * x * y, -KAPPA * z ** 2 / 2 - NU * KAPPA * (y ** 2 - x ** 2) / 2, KAPPA * y * z])


def bending(mesh, solve_mesh):
    from galerkin.elasticity3d import solve_elasticity_3d
    nodes = solve_mesh.nodes
    exact = bending_displacement(nodes)
    length = nodes[:, 2].max()
    fixed = {}
    for i in np.flatnonzero((nodes[:, 2] == 0.0) | (nodes[:, 2] == length)):
        for c in range(3):
            fixed[(int(i), c)] = float(exact[i, c])
    for i in np.flatnonzero(nodes[:, 0] == 0.0):
        fixed[(int(i), 0)] = 0.0
    result = solve_elasticity_3d(solve_mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=fixed)
    centroid = mesh.nodes[mesh.tets].mean(axis=1)
    want = np.zeros((mesh.num_tets, 3, 3))
    want[:, 2, 2] = E * KAPPA * centroid[:, 1]
    vol = volumes(mesh)
    diff = np.sum((result.stress - want) ** 2, axis=(1, 2))
    return np.sqrt(np.sum(vol * diff) / np.sum(vol * want[:, 2, 2] ** 2))


def test_c2a_p2_reproduces_pure_bending():
    linear = cylinder(8, 4, 8, 2 * B, start=-np.pi / 2)
    error = bending(linear, QuadraticMesh3D.from_mesh(linear))
    print(f"C2(a) P2 bending error {error}")
    assert error <= 1e-9, error


def test_c2b_p1_pure_bending_is_first_order():
    errors = []
    for nr in (8, 16, 32):
        mesh = cylinder(nr, 4, nr, 2 * B, start=-np.pi / 2)
        errors.append(bending(mesh, mesh))
    print(f"C2(b) P1 bending {errors} orders {order(errors)}")
    assert abs(order(errors)[-1] - 1.0) <= 0.1, (errors, order(errors))


# C3 ----------------------------------------------------------------------------------------------

@pytest.mark.slow
def test_c3_creep_cylinder_order_at_finer_meshes():
    runs = [run_3d(nr, GAROFALO, None) for nr in (8, 16, 32, 64)]
    probes = np.concatenate([np.hypot(*m.nodes[m.tets].mean(axis=1)[:, :2].T) for m, _ in runs])
    stress, p = Radial(1600, GAROFALO, None, probes).run()
    errors, start = [], 0
    for mesh, h in runs:
        sl = slice(start, start + mesh.num_tets)
        start += mesh.num_tets
        errors.append(_errors(mesh, h, stress[:, sl], p[:, sl]))
    print(f"C3 errors {errors} orders {order(errors)}")
    assert order(errors)[-1] >= 0.9, (errors, order(errors))
