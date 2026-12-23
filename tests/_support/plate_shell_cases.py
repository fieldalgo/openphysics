# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes and supports shared by the plate and shell frequency and buckling tests.

The registered meshes take about seven minutes on one core; their rows are defined only with OPENPHYSICS_PLATE_SHELL_FULL=1.
"""
import os

import numpy as np
from scipy.sparse.linalg import splu

from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import parametric_shell_mesh

FULL = os.environ.get("OPENPHYSICS_PLATE_SHELL_FULL") == "1"


def full(*rows):
    """The rows with OPENPHYSICS_PLATE_SHELL_FULL=1, else none."""
    return rows if FULL else ()


SIDES = ("left", "right", "top", "bottom")
SIMPLE = dict.fromkeys(SIDES, "simply_supported")
CLAMPED = dict.fromkeys(SIDES, "clamped")
#: one eighth of a cylinder with shear diaphragms: the end x = 0, the middle and two symmetry planes. It holds the
#: modes with an odd number of half waves along the axis and an even number of waves around.
EIGHTH = {"left": ("uy", "uz", "rx"), "right": ("ux", "ry", "rz"), "bottom": ("uz", "rx", "ry"),
          "top": ("uy", "rx", "rz")}
WHOLE = {"left": ("uy", "uz", "rx"), "right": ("uy", "uz", "rx"), "ring": "ux"}
OCTANT = {"right": ("uz", "rx", "ry"), "bottom": ("uy", "rx", "rz"), "top": ("ux", "ry", "rz")}


def order(coarse, fine):
    return np.log2(np.max(np.abs(coarse)) / np.max(np.abs(fine)))


def eighth_cylinder(nx, ny, length, scale=1.0):
    return parametric_shell_mesh(
        lambda p: scale * np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1), u_range=(0, length / 2),
        v_range=(0, np.pi / 2), nx=nx, ny=ny)


def whole_cylinder(nx, ny, length=2.0):
    """A closed cylinder; the tag "ring" holds the circle at half length (nx even)."""
    mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1),
                                 u_range=(0, length), v_range=(0, 2 * np.pi), nx=nx, ny=ny)
    edges = np.unique(np.sort(mesh.triangles[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
    mesh.boundary_edges["ring"] = edges[np.all(np.abs(mesh.nodes[edges][..., 0] - length / 2) < 1e-9, axis=1)]
    return mesh


def octant(n):
    return parametric_shell_mesh(
        lambda p: np.stack([np.sin(p[:, 0]) * np.cos(p[:, 1]), np.sin(p[:, 0]) * np.sin(p[:, 1]), np.cos(p[:, 0])], 1),
        u_range=(0, np.pi / 2), v_range=(0, np.pi / 2), nx=n, ny=n)


def cross_ply(angles, h):
    return [OrthotropicPly(thickness=h / len(angles), youngs_modulus=(25.0, 1.0), poisson_ratio=0.25,
                           shear_modulus=(0.5, 0.5, 0.2), rotation=np.deg2rad(a)) for a in angles]


def cross_ply_section(angles, h):
    """A, B, D, A_s of 0/90 plies of the material above, summed here for the Navier reference."""
    den = 1 - 0.25 ** 2 / 25
    zero = np.array([[25, 0.25, 0], [0.25, 1, 0], [0, 0, 0.5 * den]]) / den
    z = np.linspace(-h / 2, h / 2, len(angles) + 1)
    out = [np.zeros((3, 3)) for _ in range(3)] + [np.zeros((2, 2))]
    for angle, lo, hi in zip(angles, z[:-1], z[1:]):
        q, s = (zero, np.diag([0.5, 0.2])) if angle == 0 else (zero[[1, 0, 2]][:, [1, 0, 2]], np.diag([0.2, 0.5]))
        for i in range(3):
            out[i] += q * (hi ** (i + 1) - lo ** (i + 1)) / (i + 1)
        out[3] += 5 / 6 * s * (hi - lo)
    return dict(a_mat=out[0], b_mat=out[1], d_mat=out[2], s_mat=out[3])


def negative_pivots(matrix):
    """The number of negative eigenvalues of a symmetric matrix, from a sparse factorization without pivoting."""
    lu = splu(matrix.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
    assert np.array_equal(lu.perm_r, lu.perm_c), "the factorization pivoted, so its diagonal does not give the inertia"
    return int(np.sum(lu.U.diagonal() < 0))
