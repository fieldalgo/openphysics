# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The assembly of the 2D Navier–Stokes system (galerkin._navier_stokes_common) keeps what does not change between two
matrices; the answers must be those of assembling everything each time, bit for bit."""
import numpy as np
import pytest
import scipy.sparse as sp

import stokes_cases
from galerkin._navier_stokes_common import NavierStokes


def _system(n=5):
    return NavierStokes(stokes_cases.box_mesh(1.0, 1.0, n, n), 2.0, 1.0, {"left": (1.0, 0.0)}, None, None)


def _from_triplets(system, blocks):
    cells, n2 = system.space.cells, system.n2
    rows = np.concatenate([(np.repeat(cells, 6, axis=1) + c * n2).ravel() for c, _d in blocks])
    cols = np.concatenate([(np.tile(cells, (1, 6)) + d * n2).ravel() for _c, d in blocks])
    return sp.csr_matrix((np.concatenate([block.ravel() for block in blocks.values()]), (rows, cols)), (2 * n2, 2 * n2))


@pytest.mark.parametrize("where", [[(0, 0), (1, 1)], [(0, 0), (0, 1), (1, 0), (1, 1)], [(0, 0), (1, 1), (0, 1), (1, 0)]])
def test_a_matrix_has_the_bits_of_the_conversion_from_triplets(where):
    system, random = _system(), np.random.default_rng(5)
    for _ in range(2):                                             # the second is made from the kept pattern
        # sums of numbers of very different size depend on the order in which they are added
        blocks = {place: random.normal(size=(len(system.t), 6, 6)) * 10.0 ** random.integers(-9, 9, (len(system.t), 6, 6))
                  for place in where}
        matrix, expected = system._matrix(blocks), _from_triplets(system, blocks)
        for name in ("data", "indices", "indptr"):
            assert np.array_equal(getattr(matrix, name), getattr(expected, name)), name
        matrix.indices[:] = 0                                      # a matrix does not share the kept arrays
        matrix.indptr[:] = 0


def test_what_is_kept_follows_the_density_and_the_matrices():
    system = _system()
    u = np.random.default_rng(6).normal(size=2 * system.n2)
    first, part = system.oseen(u), system.newton_part(u)
    system.weights_rho = 4.0 * system.weights_rho
    assert np.array_equal(system.oseen(u).data, 4.0 * first.data)
    assert np.array_equal(system.newton_part(u).data, 4.0 * part.data)
    assert np.array_equal(system._absolute("A").data, np.abs(system.A.data))
    system.A = -3.0 * system.A
    assert np.array_equal(system._absolute("A").data, np.abs(system.A.data))
