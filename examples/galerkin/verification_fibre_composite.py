# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Effective elastic constants of boron fibres in aluminium.

A square array of fibres (E = 379.3 GPa, nu = 0.1) fills 47 % of an aluminium matrix (68.3 GPa, 0.3). Published: C. T. Sun and R. S. Vaidya (1996), as quoted
by arXiv:1703.03930, Table 3, renamed so that 1 lies along the fibres (the table has them along 3): E1 = 214 GPa, E2 = 143 GPa, G12 = 54.2 GPa, G23 = 45.7
GPa, nu12 = 0.195, nu23 = 0.253. Other authors in that table differ by up to 15 % in the shear moduli.

One cell with one fibre and one layer of elements is enough, because nothing changes along the fibres.

    python examples/galerkin/verification_fibre_composite.py [--quick | --smoke]
"""
import numpy as np

from galerkin.homogenization import homogenize_elasticity
from galerkin.mesh3d import Mesh3D
from verification_common import extruded, run

TITLE = "Boron fibres in aluminium: effective constants"
REFERENCE = {"E1": (214.0, "GPa"), "E2": (143.0, "GPa"), "G12": (54.2, "GPa"), "G23": (45.7, "GPa"), "nu12": (0.195, ""), "nu23": (0.253, "")}
LADDER = (16, 32, 64)                       # cells around the fibre
CI_LADDER = LADDER[:2]
FRACTION = 0.47


def cell(n):
    """A unit square with a fibre in its middle: rings of n quadrilaterals between the centre, the fibre and the sides."""
    side = np.linspace(-0.5, 0.5, n//4 + 1)[:-1]
    half = np.full(n//4, 0.5)
    rim = np.concatenate([np.column_stack(pair) for pair in ((half, side), (-side, half), (-half, -side), (side, -half))])
    direction = rim/np.linalg.norm(rim, axis=1)[:, None]
    angle = np.unwrap(np.arctan2(*direction.T[::-1]))
    turn = np.diff(np.append(angle, angle[0] + 2*np.pi))
    circle = direction*np.sqrt(FRACTION/(0.5*np.sum(np.sin(turn))))       # the polygon has the area of the fibre
    inside, outside = n//8, n//8
    rings = [circle*k/inside for k in range(1, inside + 1)] + [circle + (rim - circle)*k/outside for k in range(1, outside + 1)]
    nodes = np.vstack([[(0.0, 0.0)]] + rings)
    j = np.arange(n)
    after = (j + 1) % n
    triangles, fibre = [np.column_stack([np.zeros(n, int), 1 + j, 1 + after])], [np.ones(n, bool)]
    for k in range(len(rings) - 1):
        a, b = 1 + k*n, 1 + (k + 1)*n
        triangles += [np.column_stack([a + j, b + j, b + after]), np.column_stack([a + j, b + after, a + after])]
        fibre += [np.full(2*n, k + 1 < inside)]
    return nodes, np.vstack(triangles), np.concatenate(fibre)


def solve(n):
    section, triangles, fibre = cell(n)
    nodes, tets, plane = extruded(section, triangles, np.array([0.0, 4.0/n]))
    mesh = Mesh3D(nodes, tets, regions=fibre[plane].astype(int), region_names=['aluminium', 'boron'])
    stiffness = homogenize_elasticity(mesh, youngs_modulus={'aluminium': 68.3e9, 'boron': 379.3e9},
                                      poisson_ratio={'aluminium': 0.3, 'boron': 0.1}).elasticity_tensor
    s = np.linalg.inv(stiffness)            # xx, yy, zz, yz, xz, xy; the fibres run along z
    return {"E1": float(1e-9/s[2, 2]), "E2": float(1e-9/s[0, 0]), "G12": float(1e-9/s[4, 4]), "G23": float(1e-9/s[5, 5]),
            "nu12": float(-s[0, 2]/s[2, 2]), "nu23": float(-s[0, 1]/s[0, 0])}


if __name__ == '__main__':
    run(globals())
