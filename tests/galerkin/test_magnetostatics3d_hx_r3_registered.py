# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D magnetostatics with solver="hx-pcg", the projected iteration: the pre-registered criterion that
was NOT met on the held-out set, asserted unchanged. The test fails on purpose with the measured
values in its docstring; it is not weakened, skipped or marked xfail. Own commit at the branch tip,
out of batches.
"""
import pytest

from galerkin.magnetostatics3d import curl_current_density, solve_magnetostatics_3d
from magnetostatics3d_cases import toroid_field, toroid_mesh

pytest.importorskip("pyamg")


def test_held_out_toroid_without_walls_n24():
    """Registered (c) on the held-out set: the path is "hx-pcg" (at least one accepted correction).
    Measured on the T1 toroid in the Kuhn box without flux walls, n = 24 (mesh SHA-256 8829eadb...,
    58,752 tetrahedra, 72,785 free edges): "direct-fallback". The first projected iteration converges
    in 31 iterations; the kernel projection of the residual before the correction round does not
    reach its acceptance target within its passes, so no correction runs and the solve falls back to
    the direct path. B and L then equal the direct solve's. The other held-out meshes and n = 18 of
    this case stayed on the hx-pcg path."""
    mesh = toroid_mesh(24)
    r = solve_magnetostatics_3d(mesh, current_density=curl_current_density(mesh, toroid_field), solver="hx-pcg")
    assert r.solver_info["path"] == "hx-pcg", r.solver_info
    assert r.solver_info["corrections"] >= 1, r.solver_info
