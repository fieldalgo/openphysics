# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Resonances of an L-shaped microwave cavity (Dauge's "thick L-shape").

The cavity is the square (-1, 1)^2 without its quarter [0, 1]^2, one unit deep, with perfectly conducting walls. Published
values are k^2 = (2 pi f/c)^2 of the first five modes: 9.63972, 11.34523, 13.40364, 15.19725 and 19.50933 (M. Durufle's table for
M. Dauge's Maxwell benchmarks, math.u-bordeaux.fr/~durufle/eigenvalue.php; domain as in arXiv:2512.15314, section 6.2).

The electric field is infinite at the inner edge, which slows the convergence of some of the modes.

    python examples/galerkin/verification_l_cavity_maxwell.py [--quick | --smoke]
"""
import numpy as np
from scipy.constants import c as LIGHT

from galerkin.cavity import solve_cavity
from galerkin.mesh3d import Mesh3D, tag_faces_by_node_sets
from verification_common import carved_box, run

TITLE = "Maxwell eigenvalues of the thick L-shape"
REFERENCE = {f"k^2 of mode {i + 1}": (value, "1/m^2")
             for i, value in enumerate((9.63972, 11.34523, 13.40364, 15.19725, 19.50933))}
LADDER = (4, 8, 12)                         # elements per unit length
CI_LADDER = LADDER[:1]


def wavenumbers_squared(mesh, count, target):
    """k^2 of the ``count`` modes nearest to ``target``, ascending; every outer face conducts."""
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=tag_faces_by_node_sets(mesh, {'wall': np.arange(mesh.num_nodes)}))
    return solve_cavity(mesh, mode_count=count, target_frequency=LIGHT*np.sqrt(target)/(2*np.pi)).wavenumber_squared


def solve(n):
    x = np.linspace(-1.0, 1.0, 2*n + 1)
    mesh = carved_box(x, x, np.linspace(0.0, 1.0, n + 1), lambda p: ~((p[:, 0] > 0) & (p[:, 1] > 0)))
    values = wavenumbers_squared(mesh, 5, 12.0)
    return {name: float(value) for name, value in zip(REFERENCE, values)}


if __name__ == '__main__':
    run(globals())
