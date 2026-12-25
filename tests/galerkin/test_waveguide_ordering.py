# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``core.solve.pencil_factor`` of a vector mode search: a symmetric factor that fails, or that solves wrongly, gives way to
the default one. That both give the same modes is in test_reused_factors.py."""
import numpy as np
import pytest

import galerkin._waveguide_kernels as wk
import galerkin.core.solve as core_solve
from galerkin.mesh import rectangle_mesh


def modes():
    mesh = rectangle_mesh(2.0, 1.5, 24, 18)
    centre = mesh.nodes[mesh.triangles].mean(axis=1)
    core = (abs(centre[:, 0] - 1.0) < 0.3) & (abs(centre[:, 1] - 0.75) < 0.2)
    return wk.solve_modes(mesh, np.where(core, 12.0 + 0.02j, 2.1 + 0j), 2 * np.pi / 1.55, 2.5, num_modes=3)[0]


@pytest.mark.parametrize("fault", ["none", "wrong", "singular"])
def test_a_symmetric_factor_that_fails_gives_way(fault, monkeypatch):
    before, used, scipy_linalg = modes(), [], core_solve.spla

    class Spoiled:
        def __getattr__(self, name):
            return getattr(scipy_linalg, name)

        def splu(self, matrix, **options):
            used.append(options.get("permc_spec"))
            if used[-1] == "MMD_AT_PLUS_A" and fault == "singular":
                raise RuntimeError("Factor is exactly singular")
            if used[-1] == "MMD_AT_PLUS_A" and fault == "wrong":
                matrix = (matrix * (1 + 1e-9)).tocsc()
            return scipy_linalg.splu(matrix, **options)
    monkeypatch.setattr(core_solve, "spla", Spoiled())
    after = modes()
    pair = ["MMD_AT_PLUS_A"] + ([None] if fault != "none" else [])
    assert used == pair * 2                                    # the pencil and its nodal block
    np.testing.assert_allclose(after, before, rtol=1e-11)
