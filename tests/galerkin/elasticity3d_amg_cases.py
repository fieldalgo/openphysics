# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The systems of the static 3D elastic ``preconditioner="amg"`` tests (test_elasticity3d_amg.py), also run by
the measurement script that sets the iteration-count bounds; imported, not collected.

- ``weak(n)``: W, a 10 mm steel cube (``box_mesh`` n x n x n), z0 held in every component, a body force and a
  uniform traction on z1; ``WEAK_SIZES`` are the registered n.
- ``kelvin(n)``: K, Kelvin's point force (``refsol.elasticity3d.kelvin_point_force``, the K1 data of the refsol
  convergence test: E 1, nu 0.3) on the unit cube, every boundary node prescribed from the exact field.
- ``lame(n)``: L, the thick cylinder in plane strain (``refsol.elasticity3d.thick_cylinder``), a quarter of the
  annulus 0.5 <= rho <= 1, height 1: ``box_mesh`` mapped to (rho, theta, z) with straight-sided tetrahedra;
  u_y = 0 on theta = 0, u_x = 0 on theta = 90 degrees, u_z = 0 on both ends (supports of one component),
  internal gauge pressure 1 as a traction, E 1, nu 0.3.

Each returns ``(mesh, keywords, exact)``: the arguments of ``solve_elasticity_3d`` other than the mesh, and the
exact displacement at the nodes (None for W).
"""
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from refsol import elasticity3d as refsol

STEEL = {"youngs_modulus": 200e9, "poisson_ratio": 0.3}
WEAK_SIZES = (16, 24, 32, 40, 48)
KELVIN_SIZES = (16, 24)
LAME_SIZES = (12, 24)
E, NU = 1.0, 0.3
KELVIN_FORCE, KELVIN_POSITION = (0.3, -0.7, 1.1), (-1.0, -1.0, -1.0)
LAME_RADIUS, LAME_PRESSURE = (0.5, 1.0), 1.0


def weak(n):
    mesh = box_mesh(0.01, 0.01, 0.01, n, n, n)
    face = np.flatnonzero(mesh.nodes[:, 2] <= 1e-12)
    keywords = dict(STEEL, prescribed_displacement={(int(i), c): 0.0 for i in face for c in range(3)},
                    body_force_density=(0.0, 3e4, -7.8e4), traction={"z1": (1e6, 0.0, -2e6)})
    return mesh, keywords, None


def kelvin(n):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    exact = refsol.kelvin_point_force(mesh.nodes, youngs_modulus=E, poisson_ratio=NU, force=KELVIN_FORCE,
                                      position=KELVIN_POSITION).displacement
    boundary = np.unique(np.concatenate([np.asarray(v, dtype=np.int64) for v in mesh.boundary.values()]))
    keywords = dict(youngs_modulus=E, poisson_ratio=NU,
                    prescribed_displacement={(int(i), c): float(exact[i, c]) for i in boundary for c in range(3)})
    return mesh, keywords, exact


def lame(n):
    """n radial, 2 n circumferential and n axial divisions."""
    base = box_mesh(1.0, 1.0, 1.0, n, 2 * n, n)
    s, t, w = base.nodes.T
    inner, outer = LAME_RADIUS
    rho, theta = inner + (outer - inner) * s, 0.5 * np.pi * t
    nodes = np.column_stack([rho * np.cos(theta), rho * np.sin(theta), w])
    on = {tag: np.asarray(ids, dtype=np.int64) for tag, ids in base.boundary.items()}
    nodes[on["y1"], 0] = 0.0                              # theta = 90 degrees exactly on the plane x = 0
    nodes[on["y0"], 1] = 0.0
    mesh = Mesh3D(nodes, base.tets, boundary=base.boundary, tagged_faces=base.tagged_faces)
    exact = refsol.thick_cylinder(nodes, radius=LAME_RADIUS, youngs_modulus=E, poisson_ratio=NU,
                                  gauge_pressure=(LAME_PRESSURE, 0.0), ends="plane strain").displacement
    prescribed = {(int(i), 1): 0.0 for i in on["y0"]}
    prescribed.update({(int(i), 0): 0.0 for i in on["y1"]})
    prescribed.update({(int(i), 2): 0.0 for tag in ("z0", "z1") for i in on[tag]})

    def pressure(points, normals):
        return -LAME_PRESSURE * normals                    # t = sigma n = -p n on the inner wall
    keywords = dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=prescribed,
                    traction={"x0": pressure})
    return mesh, keywords, exact
