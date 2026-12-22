# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Resonances of a microwave cavity with a Fichera corner.

The cavity is the cube (-1, 1)^3 without its eighth [0, 1]^3, with perfectly conducting walls: three inner edges meet in one
inner corner. No exact values are known. Published values of k^2 = (2 pi f/c)^2: 3.2199, 5.88042 (twice), 10.6854 and
10.6938 (twice), computed by M. Durufle for M. Dauge's Maxwell benchmarks (math.u-bordeaux.fr/~durufle/eigenvalue.php and
arXiv:2512.15314, Table 1); the first is given with four reliable digits.

    python examples/galerkin/verification_fichera_cavity.py [--quick | --smoke]
"""
import numpy as np

from verification_common import carved_box, run
from verification_l_cavity_maxwell import wavenumbers_squared

TITLE = "Maxwell eigenvalues of the Fichera corner"
REFERENCE = {f"k^2 of mode {i + 1}": (value, "1/m^2")
             for i, value in enumerate((3.2199, 5.88042, 5.88042, 10.6854, 10.6938, 10.6938))}
LADDER = (4, 8, 12)                         # elements per unit length
CI_LADDER = LADDER[:1]


def solve(n):
    x = np.linspace(-1.0, 1.0, 2*n + 1)
    mesh = carved_box(x, x, x, lambda p: ~(p > 0).all(axis=1))
    return {name: float(value) for name, value in zip(REFERENCE, wavenumbers_squared(mesh, 6, 6.0))}


if __name__ == '__main__':
    run(globals())
