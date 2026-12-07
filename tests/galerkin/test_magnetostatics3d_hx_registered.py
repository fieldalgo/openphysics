# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D magnetostatics with solver="hx-pcg": the pre-registered criterion that was NOT met, asserted
unchanged. The test fails on purpose with the measured values in its docstring; it is not weakened,
skipped or marked xfail. Own commit at the branch tip, out of batches.
"""
import pytest

from galerkin.magnetostatics3d import curl_current_density, solve_magnetostatics_3d
from magnetostatics3d_cases import gmsh_command, solenoid_mesh, solenoid_winding_field

pytest.importorskip("pyamg")


@pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
@pytest.mark.parametrize("s", [1.0, 0.8, 0.63, 0.5])
def test_h2_solenoid_path(s):
    """Registered (c): the path is "hx-pcg" on every mesh. Measured on the S1 solenoid without flux
    walls: "direct-fallback" at all four meshes (the first iteration stops after 18, 7, 30, 32
    iterations); B and L then equal the direct solve's. Diagnosis after the result: with four AMG
    levels the preconditioner is not symmetric or positive definite (u.Mu < 0 for a random u)."""
    mesh = solenoid_mesh(s)
    r = solve_magnetostatics_3d(mesh, current_density=curl_current_density(mesh, solenoid_winding_field),
                                solver="hx-pcg")
    assert r.solver_info["path"] == "hx-pcg", r.solver_info
