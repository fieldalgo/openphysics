# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""X1 of the beams/frames pre-registration: a slender cantilever (L/h = 20, square) as a Timoshenko frame member and
as a 3D P2 solid (galerkin.elasticity3d), clamped face against clamped node, a uniform shear traction against the
end force. The beam's tip deflection must lie within 1.0 % of the finer solid's centroid deflection; the solid's
change between the two meshes is reported (registered <= 0.5 %)."""
import numpy as np

from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.frame3d import Member, rectangle_section, solve_frame_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

E, NU = 210e9, 0.3
G = E / (2 * (1 + NU))
H, P = 0.1, 1e3
L = 20 * H


def _solid(nx, ny):
    mesh = QuadraticMesh3D.from_mesh(box_mesh(L, H, H, nx, ny, ny))
    nodes = mesh.nodes
    clamped = np.flatnonzero(np.isclose(nodes[:, 0], 0.0))
    held = {(int(i), c): 0.0 for i in clamped for c in range(3)}
    r = solve_elasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=held,
                            traction={"x1": (0.0, -P / H ** 2, 0.0)})
    tip = np.flatnonzero(np.isclose(nodes[:, 0], L) & np.isclose(nodes[:, 1], H / 2) & np.isclose(nodes[:, 2], H / 2))
    return float(np.asarray(r.displacement)[tip[0], 1])


def test_x1_slender_cantilever_against_the_3d_solid():
    sec = rectangle_section(width=H, height=H, poisson_ratio=NU)
    n = 8
    x = np.column_stack([np.linspace(0.0, L, n + 1), np.full(n + 1, H / 2), np.full(n + 1, H / 2)])
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0)) for i in range(n)]
    beam = solve_frame_3d(x, members, held={0: "clamped"}, force={n: (0.0, -P, 0.0)}).displacement[n, 1]
    coarse, fine = _solid(40, 2), _solid(80, 4)
    assert abs(beam / fine - 1.0) <= 1.0e-2
    assert abs(fine / coarse - 1.0) <= 0.5e-2
