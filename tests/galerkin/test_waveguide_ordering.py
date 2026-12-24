# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The factor of the vector mode search: large pencils in the symmetric minimum-degree order, the rest as before.

Both orders give the same modes; a symmetric factor that fails, or that solves wrongly, gives way to the earlier one.
"""
import numpy as np
import pytest

import galerkin._waveguide_kernels as wk
from galerkin.mesh import rectangle_mesh


def modes(lossy=True):
    mesh = rectangle_mesh(2.0, 1.5, 24, 18)
    centre = mesh.nodes[mesh.triangles].mean(axis=1)
    core = (abs(centre[:, 0] - 1.0) < 0.3) & (abs(centre[:, 1] - 0.75) < 0.2)
    eps = np.where(core, 12.0 + 0.02j * lossy, 2.1 + 0j)
    return wk.solve_modes(mesh, eps if lossy else eps.real, 2 * np.pi / 1.55, 2.5, num_modes=3)[0]


@pytest.fixture
def factors(monkeypatch):
    """The options of every factor of a pencil (the largest matrices), in order."""
    used, scipy_linalg = [], wk.spla

    class Watched:
        def __getattr__(self, name):
            return getattr(scipy_linalg, name)

        def splu(self, matrix, **options):
            used.append(options.get("permc_spec"))
            return scipy_linalg.splu(matrix, **options)
    monkeypatch.setattr(wk, "spla", Watched())
    return used


@pytest.mark.parametrize("lossy", [True, False])
def test_the_modes_do_not_depend_on_the_order(lossy, factors, monkeypatch):
    before = modes(lossy)
    assert "MMD_AT_PLUS_A" not in factors                      # below the limit nothing changes
    monkeypatch.setattr(wk, "SYMMETRIC_ORDER_UNKNOWNS", 0)
    after = modes(lossy)
    assert factors.count("MMD_AT_PLUS_A") == 1
    np.testing.assert_allclose(after, before, rtol=1e-11)


@pytest.mark.parametrize("fault", ["wrong", "singular"])
def test_a_symmetric_factor_that_fails_gives_way(fault, factors, monkeypatch):
    before = modes()
    monkeypatch.setattr(wk, "SYMMETRIC_ORDER_UNKNOWNS", 0)
    watched = type(wk.spla).splu

    def spoiled(self, matrix, **options):
        if options.get("permc_spec") == "MMD_AT_PLUS_A":
            if fault == "singular":
                raise RuntimeError("Factor is exactly singular")
            return watched(self, (matrix * (1 + 1e-9)).tocsc(), **options)
        return watched(self, matrix, **options)
    monkeypatch.setattr(type(wk.spla), "splu", spoiled)
    np.testing.assert_array_equal(modes(), before)
