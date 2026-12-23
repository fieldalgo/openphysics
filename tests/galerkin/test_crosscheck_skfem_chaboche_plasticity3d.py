# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.chaboche_plasticity3d against stored scikit-fem values (criterion X1).

A thick sphere octant (n = 3, straight ten-node tetrahedra) is loaded by an inner pressure and partly
unloaded. The stored values come from scikit-fem forms and assembly with their own point update, tangent
and Newton iteration; the generator does not import the product.
"""
import hashlib
from pathlib import Path

import numpy as np

import test_plasticity3d as sphere
from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from reference_loader import load_reference
from test_chaboche_plasticity3d import MODEL

RECORDS = Path(__file__).parent/"reference_values"/"scikit-fem"


def test_x1_matches_stored_scikit_fem_values():
    stored = load_reference(RECORDS/"chaboche_pressurised_sphere.json")
    linear = sphere.sphere_octant(3)
    for name, array in (("nodes_sha256_f8", linear.nodes.astype("<f8")), ("tets_sha256_i8", linear.tets.astype("<i8"))):
        assert hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest() == stored.inputs["mesh"][name]
    mesh, values = QuadraticMesh3D(linear), stored.arrays
    pressure = stored.inputs["pressure_Pa"]
    r = solve_chaboche_plasticity_3d(
        mesh, **MODEL.inputs, prescribed_displacement=sphere.symmetry(mesh), load_factors=values["load_factors"],
        traction={"inner": lambda p, normal: -pressure*normal}, relative_tolerance=1e-13)
    distance = np.linalg.norm(mesh.nodes[:, None] - values["coordinates"][None], axis=2)
    index = distance.argmin(axis=0)
    assert np.max(distance[index, np.arange(len(index))]) < 1e-12 and np.unique(index).size == mesh.num_nodes
    held = np.zeros((mesh.num_nodes, 3), dtype=bool)
    held[tuple(np.array(list(sphere.symmetry(mesh))).T)] = True
    for label, k in (("peak", 3), ("end", 5)):
        internal = (r.reaction_force_history[k] + r.load_factor[k]*r.applied_force*held).sum(axis=0)
        for ours, name in ((r.displacement_history[k][index], "displacement"),
                           (r.equivalent_plastic_strain_history[k], "equivalent_plastic_strain"),
                           (internal, "reaction")):
            reference = values[f"{name}_{label}"]
            assert np.max(np.abs(ours - reference)) <= 1e-8*np.max(np.abs(values[f"{name}_peak"])), (name, label)
    assert np.max(np.abs(r.plastic_strain - values["plastic_strain_end"])) <= 1e-8*np.max(np.abs(values["plastic_strain_end"]))
