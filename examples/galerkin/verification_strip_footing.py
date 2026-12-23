# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Bearing capacity of a strip footing on weightless soil (Prandtl's problem with friction).

A smooth strip of width B is pushed into soil with cohesion c, a friction angle of 20 degrees and associated flow. The collapse pressure is
Nc c with Nc = cot(phi) (tan^2(pi/4 + phi/2) e^(pi tan(phi)) - 1) = 14.83, the value 14.8 of J. Salencon, C. R. Mecanique 330
(2002), Fig. 4. The Drucker-Prager cone that matches Mohr-Coulomb in plane strain gives the same collapse load.

Half of the soil, 6 B wide and 5 B deep, is a slab one cell thick held in plane strain. The settlement is prescribed, so the mean pressure
rises to a plateau.

    python examples/galerkin/verification_strip_footing.py [--quick | --smoke]
"""
import numpy as np

from galerkin.drucker_prager3d import solve_drucker_prager_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from verification_common import carved_box, run

TITLE = "Bearing capacity of a strip footing"
FRICTION = np.radians(20.0)
CAPACITY = (np.tan(np.pi/4 + FRICTION/2)**2*np.exp(np.pi*np.tan(FRICTION)) - 1)/np.tan(FRICTION)
REFERENCE = {"bearing capacity": (CAPACITY, "c"), "pressure at 80 % of the settlement": (CAPACITY, "c")}
LADDER = (4, 8, 16)                         # cells in the width B at the edge of the footing
CI_LADDER = LADDER[:1]
SMOKE_LEVEL = 2
WIDTH, REACH, DEPTH, COHESION, SETTLEMENT, STEPS = 1.0, 6.0, 5.0, 1e4, 0.06, 30


def growing(length, first, ratio=1.3):
    """Cells from ``first`` on, each ``ratio`` times larger, scaled to fill ``length``."""
    count = int(np.ceil(np.log(1 + length/first*(ratio - 1))/np.log(ratio)))
    edge = np.concatenate([[0.0], np.cumsum(ratio**np.arange(count))])
    return edge*length/edge[-1]


def solve(n):
    size = WIDTH/n
    x = np.concatenate([np.linspace(0.0, WIDTH/2, n//2 + 1), WIDTH/2 + growing(REACH - WIDTH/2, size)[1:]])
    mesh = QuadraticMesh3D.from_mesh(carved_box(x, (0.0, size), -growing(DEPTH, size)[::-1], lambda p: np.ones(len(p), bool)))
    on = lambda axis, value: np.abs(mesh.nodes[:, axis] - value) < 1e-9
    held = {(int(i), 1): 0.0 for i in range(len(mesh.nodes))}                    # plane strain
    held |= {(int(i), 0): 0.0 for i in np.flatnonzero(on(0, 0.0) | on(0, REACH))}
    held |= {(int(i), c): 0.0 for i in np.flatnonzero(on(2, -DEPTH)) for c in (0, 2)}
    footing = np.flatnonzero(on(2, 0.0) & (mesh.nodes[:, 0] < WIDTH/2 + 1e-9))
    held |= {(int(i), 2): -SETTLEMENT*WIDTH for i in footing}
    result = solve_drucker_prager_3d(mesh, youngs_modulus=2000*COHESION, poisson_ratio=0.3, friction_angle=FRICTION,
                                     dilation_angle=FRICTION, cohesion=COHESION, cone='plane_strain',
                                     prescribed_displacement=held, load_factors=np.arange(1, STEPS + 1)/STEPS)
    pressure = -result.reaction_force_history[:, footing, 2].sum(axis=1)/(WIDTH/2*size*COHESION)
    return {"bearing capacity": float(pressure[-1]),
            "pressure at 80 % of the settlement": float(pressure[int(round(0.8*STEPS)) - 1])}


if __name__ == '__main__':
    run(globals())
