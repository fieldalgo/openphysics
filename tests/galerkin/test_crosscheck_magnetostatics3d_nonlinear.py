# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.magnetostatics3d (nonlinear B-H) against a stored scikit-fem value: registration
revision 2, item 6 (same discretization, gate 1e-8 on Lambda).

The record is an independent scikit-fem assembly of the same discrete problem (lowest-order Nedelec
on the registered coarsest M1 mesh, the T1 toroid source around a Froehlich core, flux walls,
tree-cotree gauge, its own closed-form material and energy Newton). The mesh hash is asserted first,
then galerkin solves the case and Lambda = b.a/I is compared.

On Linux the Gmsh mesh is built and pinned by its hash, as registered. Gmsh does not promise the same mesh on
another OS, so on macOS and Windows the test solves on the registered mesh stored in
``platform_values/toroid_core_m1.npz`` (asserted to hash to the same pin): it exercises the solver on the Linux
mesh there, not that platform's Gmsh path, whose counts are recorded, not asserted. The gate is unchanged.
"""
from pathlib import Path

import numpy as np
import pytest

from reference_loader import load_reference
from galerkin.magnetostatics import FrohlichBH
from galerkin.magnetostatics3d import curl_current_density, solve_magnetostatics_3d
from magnetostatics3d_cases import BOX_WALLS, gmsh_command, toroid_core_mesh, toroid_field
from platform_values import registered_mesh3d

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
STORED_MESH = Path(__file__).parent / "platform_values" / "toroid_core_m1.npz"
MESH_SHA256 = "5d3d9d3917eea4059c2bf0984f31738a4dda6d731fe82b8c1636d4c52c3e1c71"


@pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
def test_stored_skfem_nonlinear_toroid_core(record_property):
    ref = load_reference(HERE / "magnetostatics3d_nonlinear_toroid_core_m1.json")
    record, inputs = ref.record, ref.inputs
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_magnetostatics3d_nonlinear.py"]
    assert {v["name"]: v["unit"] for v in record["values"]}["Lambda"] == "Wb"
    assert MESH_SHA256 in inputs["mesh"]
    mesh = registered_mesh3d(lambda: toroid_core_mesh(0.1), MESH_SHA256, STORED_MESH, record_property, "m1")
    current = float(inputs["current_A"])
    material = inputs["material"]
    curve = FrohlichBH(initial_relative_permeability=material["mu_i"], saturation_flux_density=material["B_s_T"])
    J = curl_current_density(mesh, lambda p: toroid_field(p, current=current))
    r = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, magnetic_material={"core": curve})
    lam = float(r.load @ r.vector_potential) / current
    stored = float(np.asarray(ref.arrays["Lambda"]).ravel()[0])
    difference = abs(lam / stored - 1)
    record_property("lambda_relative_difference", difference)
    assert difference <= 1e-8
