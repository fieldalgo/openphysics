# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buckling3d against stored load factors of an independent scikit-fem 12.0.2 solution.

The same two P2 meshes (checked by hash): S1, the L/b = 20 pinned column at n = 2 (6075 components, 101
held), and S2, a plate t = 5 mm on 10 x 10 x 1 cells (3969 components, 243 held). The scikit-fem side
built its own prestress, K and K_sigma (integration order 4, exact to degree >= 3) and solved the pencil
densely. Each side's round-off floor is the largest relative change of each factor over random node
renumberings (here seeds 11, 22, 33, 44, 55; scikit-fem's seven seeds are stored). Criterion, fixed
before either side computed a factor: a factor is comparable when 10 x (sum of both floors) <= 1e-8,
and then the relative difference must be <= 1e-8.
"""
import numpy as np
import pytest

import buckling3d_cases as C
from galerkin.mesh3d import box_mesh

pytestmark = pytest.mark.slow

SKFEM = {"S1": [40794.329190543736, 40798.08456997877, 159376.72220418684],
         "S2": [8791202.42943371, 13792884.576087467, 24413106.256754357]}
SKFEM_FLOOR = {"S1": [2.024727457734935e-11, 9.898798721360198e-12, 1.2130801979751283e-12],
               "S2": [4.4854157466783985e-12, 5.616476475908432e-13, 1.641910013002141e-13]}
HASHES = {"S1": "af47261a7087a0fc16db36bba32417c4ba7521359a65248f590f6eec5353c36e",
          "S2": "3fcff0b5bafd05b8ff199c82640bc6db26611910b9edef92288429f724dd93f6"}
MESHES = {"S1": lambda: box_mesh(0.01, 0.01, 0.2, 2, 2, 40), "S2": lambda: box_mesh(0.1, 0.1, 0.005, 10, 10, 1)}


def solve(key, mesh):
    case = C.column_case(20, 2, "pinned-pinned", mesh=mesh) if key == "S1" else C.plate_case(0.005, 10, mesh=mesh)
    return case[1].load_factor[:3]


@pytest.mark.parametrize("key", ["S1", "S2"])
def test_the_load_factors_equal_scikit_fem_s(key):
    mesh = MESHES[key]()
    assert C.mesh_hash(mesh) == HASHES[key]
    ours = solve(key, mesh)
    floor = np.max([np.abs(solve(key, C.renumbered(mesh, seed)) / ours - 1) for seed in (11, 22, 33, 44, 55)], axis=0)
    bound = 10 * (floor + np.array(SKFEM_FLOOR[key]))
    assert np.all(bound <= 1e-8), bound
    rel = np.abs(ours / np.array(SKFEM[key]) - 1)
    assert np.all(rel <= 1e-8), rel
