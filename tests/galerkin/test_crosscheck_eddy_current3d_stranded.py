# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.eddy_current3d stranded coils against a stored scikit-fem value: the registered blind
independent point of the stranded-coil study (S1, delta/a = 0.5, s = 1; same discretization, gate 1e-8).

The record is an independent scikit-fem Whitney-edge solve of the same discrete problem (the
registered Gmsh mesh, the source w_h = curl Pi T by 6-point edge integrals, natural outer boundary,
a spanning-tree gauge outside the core, direct complex solve). The mesh hash is asserted first, then
galerkin solves the case and the per-length impedance Z' = j omega (b . a)/H is compared. Measured
at registration: 8.3e-13 (the record's rounding floor 2.3e-11).
"""
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import mu_0

from reference_loader import load_reference
from galerkin.core.spaces import EdgeSpace3D
from galerkin.eddy_current3d import StrandedCoil, region_conductivity, solve_eddy_current_3d
from galerkin.magnetostatics3d import curl_current_density
from magnetostatics3d_cases import (SOLENOID, gmsh_command, mesh_sha256, solenoid_mesh,
                                    solenoid_winding_field)

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
MESH_SHA256 = "0acda3ed90f0f6f7bfe009344096fe8ea2ceb8c8f72a2d9c633fb10712378d59"


@pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
def test_stored_skfem_stranded_solenoid(record_property):
    ref = load_reference(HERE / "eddy_current3d_stranded_s1.json")
    record, inputs = ref.record, ref.inputs
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_eddy_current3d_stranded.py"]
    assert {v["name"]: v["unit"] for v in record["values"]}["impedance_per_length"] == "ohm/m"
    mesh = solenoid_mesh(1.0)
    assert mesh_sha256(mesh) == MESH_SHA256 == inputs["mesh"]["sha256"]
    g = SOLENOID
    sigma, delta = float(inputs["material"]["core_conductivity_s_per_m"]), float(inputs["frequency"]["skin_depth_m"])
    assert (sigma, delta, float(inputs["winding"]["turns_per_m"])) == (g["sigma"], 0.5 * g["a"], g["n"])
    height = float(np.ptp(mesh.nodes[:, 2]))
    assert height == float(inputs["slab_height_m"])
    omega = 2 / (mu_0 * sigma * delta ** 2)
    w = curl_current_density(mesh, solenoid_winding_field)
    r = solve_eddy_current_3d(mesh, angular_frequency=omega,
                              electrical_conductivity=region_conductivity(mesh, {"core": sigma}),
                              stranded_coils=(StrandedCoil(w, 0.0),))
    counts = np.asarray(ref.arrays["mesh_counts"]).ravel()
    solve = np.asarray(ref.arrays["solve_counts"]).ravel()
    assert (mesh.num_tets, int((mesh.regions == 0).sum())) == (int(counts[0]), int(counts[1]))
    assert (EdgeSpace3D(mesh).num_edges, len(r.gauge.cotree_edges)) == (int(solve[0]), int(solve[1]))
    z = complex(r.impedance[0, 0]) / height
    stored = np.asarray(ref.arrays["impedance_per_length"]).ravel()
    zs = complex(stored[0], stored[1])
    difference = abs(z - zs) / abs(zs)
    record_property("impedance_relative_difference", difference)
    assert difference <= 1e-8
