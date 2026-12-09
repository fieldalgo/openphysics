# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.magnetostatics3d permanent magnets against a stored scikit-fem value: the registered
independent value of the 3D magnet study (P1 sphere, coarsest mesh; same discretization, gate 1e-8).

The record is an independent scikit-fem assembly of the same discrete problem (lowest-order Nedelec,
magnet load int nu B_r . curl v, dipole wall data by 6-point edge integrals, tree-cotree gauge,
direct solve). The mesh hash is asserted first, then galerkin solves the case and the volume-weighted
mean B_z over the sphere tetrahedra is compared.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

from reference_loader import load_reference
from galerkin.core.tets import tet_gradients
from galerkin.magnetostatics3d import solve_magnetostatics_3d
from magnetostatics3d_cases import dipole_vector_potential, gmsh_command, magnet_spheres_mesh, sphere_moment

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
MESH_SHA256 = "1a0769f39718118a6adb5992804c82fa2e9a7c44715fe7bab5d7b53ed173a1b2"


@pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
def test_stored_skfem_magnet_sphere(record_property):
    ref = load_reference(HERE / "magnets3d_sphere_p1_s1.json")
    record, inputs = ref.record, ref.inputs
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_magnets3d.py"]
    assert {v["name"]: v["unit"] for v in record["values"]}["mean_Bz"] == "T"
    a = 0.1
    mesh = magnet_spheres_mesh([(0, 0, 0)], a, (-0.3, -0.3, -0.3), (0.3, 0.3, 0.3), 1.0)
    digest = hashlib.sha256(np.ascontiguousarray(mesh.nodes, dtype="<f8").tobytes()
                            + np.ascontiguousarray(mesh.tets, dtype="<i8").tobytes()).hexdigest()
    assert digest == MESH_SHA256 and MESH_SHA256 in inputs["mesh"]
    br = np.asarray(inputs["B_r_T"], dtype=float)
    assert float(inputs["mu_rec"]) == 1.0
    r = solve_magnetostatics_3d(mesh, current_density=np.zeros((mesh.num_tets, 3)),
                                flux_walls=["x0", "x1", "y0", "y1", "z0", "z1"],
                                wall_vector_potential=dipole_vector_potential(sphere_moment(a, br), (0, 0, 0)),
                                permanent_magnet={"sphere0": (br, 1.0)})
    _, vol = tet_gradients(mesh)
    inside = mesh.regions == 0
    assert int(inside.sum()) == inputs["mesh_size"]["sphere_tets"]
    mean = float(np.sum(vol[inside] * r.magnetic_flux_density[inside, 2]) / vol[inside].sum())
    stored = float(np.asarray(ref.arrays["mean_Bz"]).ravel()[0])
    difference = abs(mean / stored - 1)
    record_property("mean_Bz_relative_difference", difference)
    assert difference <= 1e-8
