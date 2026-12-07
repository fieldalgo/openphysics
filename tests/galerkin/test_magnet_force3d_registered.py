# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D magnets and force: the registered criteria that were NOT met, asserted unchanged.

Registered before any code (the pre-registration, 2026-12-07). Each test fails on purpose with the measured value in its
docstring; none is weakened, skipped or marked xfail. Own commit at the branch tip, out of batches.
The P2 and P3 series solve four meshes each (up to 155,678 unknowns; about 8 minutes alone).
"""
import numpy as np
import pytest
from scipy.optimize import brentq

from galerkin.magnetostatics3d import magnetic_force_3d, solve_magnetostatics_3d
from galerkin.mesh3d import Mesh3D
from magnetostatics3d_cases import (dipole_force, dipole_vector_potential, gmsh_command, magnet_spheres_mesh,
                                    sphere_moment)

needs_gmsh = pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
A_R, BR = 0.1, np.array([0.0, 0.0, 1.2])
M = sphere_moment(A_R, BR)
S = (1.0, 0.8, 0.63, 0.5)


def _extrapolate(h, q):
    (h1, h2, h3), (q1, q2, q3) = h[-3:], q[-3:]
    gap = lambda p: (q1 - q2) / (h1 ** p - h2 ** p) - (q2 - q3) / (h2 ** p - h3 ** p)
    grid = np.linspace(0.2, 6, 300)
    vals = [gap(p) for p in grid]
    roots = [brentq(gap, x, y) for x, y, u, v in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]) if u * v < 0]
    if not roots:
        return None
    p = roots[0]
    return q3 - (q2 - q3) / (h2 ** p - h3 ** p) * h3 ** p


def _series(case, thickness):
    out = []
    for s in S:
        if case == "P2":
            c, cb = (0, 0, 0.35), (0, 0, 0)
            mesh = magnet_spheres_mesh([cb, c], A_R, (-.3, -.3, -.3), (.3, .3, .65), s)
            A1, A2 = dipole_vector_potential(M, cb), dipole_vector_potential(M, c)
            kw = dict(flux_walls=["x0", "x1", "y0", "y1", "z0", "z1"], wall_vector_potential=lambda p: A1(p) + A2(p),
                      permanent_magnet={"sphere0": (BR, 1.0), "sphere1": (BR, 1.0)})
            body = "sphere1"
        else:
            c, ci = (0, 0, 0.2), (0, 0, -0.2)
            mesh = magnet_spheres_mesh([c], A_R, (-.3, -.3, 0.0), (.3, .3, .5), s)
            A1, A2 = dipole_vector_potential(M, c), dipole_vector_potential(np.array([-M[0], -M[1], M[2]]), ci)
            kw = dict(flux_walls=["x0", "x1", "y0", "y1", "z1"], wall_vector_potential=lambda p: A1(p) + A2(p),
                      permanent_magnet={"sphere0": (BR, 1.0)})
            body = "sphere0"
        r = solve_magnetostatics_3d(mesh, current_density=np.zeros((mesh.num_tets, 3)), **kw)
        out.append(magnetic_force_3d(r, body=body, thickness=thickness).force[2])
    return out


def _check(values, ref):
    e = [v / ref - 1 for v in values]
    orders = [np.log(abs(e[i] / e[i + 1])) / np.log(S[i] / S[i + 1]) for i in range(3)]
    assert min(orders[-2:]) >= 1.0, f"last two orders {np.round(orders[-2:], 2)}"
    q = _extrapolate(list(S), values)
    assert q is not None, "no extrapolation fit"
    assert abs(q / ref - 1) <= 5e-3


@needs_gmsh
@pytest.mark.parametrize("thickness", [0.03, 0.06])
def test_p2_orders_and_extrapolation(thickness):
    """Registered: last two orders >= 1.0, extrapolation within 5e-3. Measured 0.03 m: orders 30.0,
    -25.8, extrapolated -1.35e-2; 0.06 m: 4.41, -2.16, no fit (forces -598, -659, -640, -634 N)."""
    _check(_series("P2", thickness), dipole_force(M, (0, 0, 0), M, (0, 0, 0.35))[2])


@needs_gmsh
@pytest.mark.parametrize("thickness", [0.03, 0.06])
def test_p3_extrapolation(thickness):
    """Registered: extrapolation within 5e-3. Measured: no fit for either shell (orders of the last
    two pairs are met: 2.75, 11.6 and 4.16, 2.44)."""
    _check(_series("P3", thickness), dipole_force(np.array([-M[0], -M[1], M[2]]), (0, 0, -0.2), M, (0, 0, 0.2))[2])


@needs_gmsh
def test_p4_virtual_work_force():
    """Registered: the shell force equals the central difference of the discrete functional to 1e-6
    relative. Measured 1.6e-6 for P4, whose force is zero by symmetry (|F| = 9.1 N, |tau|/a = 2e4 N)."""
    B0 = np.array([0.5, 0.0, 0.0])
    mesh = magnet_spheres_mesh([(0, 0, 0)], A_R, (-.3, -.3, -.3), (.3, .3, .3), 1.0)
    A1 = dipole_vector_potential(M, (0, 0, 0))
    kw = dict(flux_walls=["x0", "x1", "y0", "y1", "z0", "z1"],
              wall_vector_potential=lambda p: 0.5 * np.cross(np.broadcast_to(B0, p.shape), p) + A1(p),
              permanent_magnet={"sphere0": (BR, 1.0)})
    J = np.zeros((mesh.num_tets, 3))
    f = magnetic_force_3d(solve_magnetostatics_3d(mesh, current_density=J, **kw), body="sphere0", thickness=0.03)
    g = np.asarray(f.shell_weight)
    fd = []
    for k in range(3):
        D = {}
        for d in (1e-4 * A_R, 5e-5 * A_R):
            vals = []
            for sgn in (1, -1):
                nodes = mesh.nodes.copy()
                nodes[:, k] += sgn * d * g
                m2 = Mesh3D(nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names,
                            tagged_faces=mesh.tagged_faces)
                rr = solve_magnetostatics_3d(m2, current_density=J, **kw)
                vals.append(rr.magnetic_energy - rr.source_work)
            D[d] = -(vals[0] - vals[1]) / (2 * d)
        fd.append((4 * D[5e-5 * A_R] - D[1e-4 * A_R]) / 3)
    assert np.abs(np.array(fd) - f.force).max() <= 1e-6 * np.abs(f.force).max()
