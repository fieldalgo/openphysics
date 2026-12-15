# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.hyperelasticity3d against stored scikit-fem values (same mesh, material, loads and P2 rule).

Criterion H5, registered 2026-12-15 before the solver existed; the record was stored before it too.
Compressible Neo-Hookean cantilever box_mesh(1, 0.2, 0.2, 10, 2, 2), x0 clamped, nominal traction
(0, 0, -4e3) Pa on x1, E = 1e6 Pa, nu = 0.3, 5 equal load steps, P1 and straight P2. scikit-fem's
intorder 2 tetrahedral rule is the solver's P2 four-point rule (points equal to 1.1e-16, equal
weights), so the P2 threshold is the P1 one: displacement at every node, total strain energy and the
clamped-face reaction resultant agree to 1e-8 relative. Measured: P1 1.3e-15, 6.1e-15, 9.1e-15;
P2 2.3e-15, 1.7e-15, 5.9e-15. The mesh is checked first by the SHA-256 of its node (<f8) and
tetrahedron (<i8) arrays; values are matched at coordinate keys rounded to 1e-12.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

from galerkin.hyperelasticity3d import solve_neo_hookean_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from reference_loader import load_reference

RECORD = Path(__file__).parent / "reference_values" / "scikit-fem" / "hyperelastic3d_neo_hookean_cantilever.json"
SAME = 1e-8


def _sha(array, dtype):
    return hashlib.sha256(np.ascontiguousarray(array, dtype).tobytes()).hexdigest()


def _keys(points):
    return [tuple(np.round(p, 12) + 0.0) for p in points]


@pytest.fixture(scope="module")
def reference():
    return load_reference(RECORD)


@pytest.mark.parametrize("order", [1, 2])
def test_h5_matches_stored_scikit_fem_values(reference, order):
    linear = box_mesh(1.0, 0.2, 0.2, 10, 2, 2)
    mesh_inputs = reference.inputs["mesh"]
    assert _sha(linear.nodes, "<f8") == mesh_inputs["nodes_sha256_f8"]
    assert _sha(linear.tets, "<i8") == mesh_inputs["tets_sha256_i8"]
    mesh = linear if order == 1 else QuadraticMesh3D(linear)
    clamp = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
    r = solve_neo_hookean_3d(mesh, youngs_modulus=1.0e6, poisson_ratio=0.3, prescribed_displacement=clamp,
                             traction={"x1": (0.0, 0.0, -4.0e3)}, load_steps=5, relative_tolerance=1e-13)
    arrays = reference.arrays
    ours = dict(zip(_keys(mesh.nodes), r.displacement))
    stored_points = arrays[f"coordinates_P{order}"]
    assert len(stored_points) == mesh.num_nodes
    stored = arrays[f"displacement_P{order}"]
    got = np.array([ours[key] for key in _keys(stored_points)])
    assert np.abs(got - stored).max() <= SAME * np.abs(stored).max()
    energy = arrays[f"strain_energy_P{order}"][0]
    assert abs(r.strain_energy - energy) <= SAME * energy
    reaction = arrays[f"reaction_x0_P{order}"]
    assert np.abs(r.reaction_force.sum(axis=0) - reaction).max() <= SAME * np.abs(reaction).max()
