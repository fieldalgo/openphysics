# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""X1: galerkin.fracture3d against stored scikit-fem 12.0.2 values on the same meshes.

The record (reference_values/scikit-fem/fracture3d_crack_front.json) holds two small P2 meshes, the displacement of a
scikit-fem solve on them and J, K_I, K_II, K_III along a quarter-circular and a straight front under mixed loading. Its
integrals are coded in Cartesian axes with automatic derivatives of the auxiliary fields, so the curvature terms and the
end-face integral of the product are checked by code that does not contain them. Registered thresholds: displacement
1e-8, J and K 1e-7, relative to the largest value. Code-to-code evidence by one author, not evidence of convergence.
"""
from pathlib import Path
import warnings

import numpy as np
import pytest

from crack_cases import straight_displacement
from reference_loader import load_reference
from galerkin import QuadraticMesh3D
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.fracture3d import CrackClosureWarning, crack_front_integrals
from galerkin.mesh3d import Mesh3D

RECORD = Path(__file__).parent / "reference_values" / "scikit-fem" / "fracture3d_crack_front.json"
TURN = np.array([[1.0, 0, 0], [0, 0, 1], [0, -1, 0]])          # the straight case's axes to (e1, e2, e3) = (x, z, -y)


@pytest.fixture(scope="module")
def reference():
    return load_reference(RECORD)


def _mesh(nodes, tets, tag_of):
    """The stored mesh with its exterior faces tagged; the crack faces lie in z = 0 and belong to the side their
    tetrahedron is on."""
    bare = Mesh3D(nodes, np.array(tets))
    height = {}
    for tet in bare.tets:
        for skip in range(4):
            height.setdefault(tuple(sorted(np.delete(tet, skip))), []).append(nodes[tet, 2].mean())
    faces = {}
    for face in bare.outward_boundary_faces():
        p = nodes[face]
        side = height[tuple(sorted(face))][0]
        tag = ("upper" if side > 0 else "lower") if np.all(p[:, 2] == 0) else tag_of(p)
        faces.setdefault(tag, []).append(face)
    return Mesh3D(nodes, bare.tets, tagged_faces={t: np.array(f) for t, f in faces.items()}).check()


def _circular(v, inputs):
    def tag_of(p):
        return "top" if np.all(p[:, 2] == 2.5) else "base" if np.all(p[:, 2] == -2.5) else "side"
    mesh = QuadraticMesh3D.from_mesh(_mesh(v["circular_vertices"], v["circular_tetrahedra"], tag_of))
    held = {(int(n), axis): 0.0 for n in np.unique(mesh.tagged_faces["base"]) for axis in range(3)}
    return mesh, held, {"top": tuple(inputs["circular_top_traction"])}


def _straight(v, inputs):
    def tag_of(p):
        return "end" if np.ptp(p[:, 1]) == 0 else "outer"
    mesh = QuadraticMesh3D.from_mesh(_mesh(v["straight_vertices"], v["straight_tetrahedra"], tag_of))
    local = mesh.nodes @ TURN.T
    theta = np.arctan2(local[:, 1], local[:, 0])
    low = np.unique(mesh.tagged_faces["lower"])
    theta[low[local[low, 0] < 0]] = -np.pi
    u = straight_displacement(local, theta, inputs["straight_stress_intensity_factors"], 1 / 2.6, 0.3) @ TURN
    return mesh, {(int(n), a): u[n, a] for n in np.unique(mesh.tagged_faces["outer"]) for a in range(3)}, None


@pytest.mark.parametrize("name, build", [("circular", _circular), ("straight", _straight)])
def test_the_stored_scikit_fem_values(reference, name, build):
    v, inputs = reference.arrays, reference.inputs
    mesh, held, traction = build(v, inputs)
    material = inputs["material"]
    result = solve_elasticity_3d(mesh, prescribed_displacement=held, traction=traction, **material)
    count, edges = mesh.linear_mesh.num_nodes, np.sort(v[f"{name}_edges"], axis=1)
    stored = np.empty_like(result.displacement)
    stored[:count] = v[f"{name}_displacement_vertices"]
    order = np.lexsort(edges.T[::-1])
    assert np.array_equal(edges[order], mesh.edges)
    stored[count:] = v[f"{name}_displacement_edges"][order]
    difference = np.abs(result.displacement - stored).max() / np.abs(stored).max()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", CrackClosureWarning)
        front = crack_front_integrals(result, mesh, crack_faces=("upper", "lower"), traction=traction,
                                      integration_annulus_radii=[inputs["integration_annulus_radii"]], **material)
    assert front.front_nodes.tolist() == v[f"{name}_front"].tolist()
    k = np.column_stack([front.opening_stress_intensity_factor[0], front.sliding_stress_intensity_factor[0],
                         front.tearing_stress_intensity_factor[0]])
    j_gap = np.abs(front.j_integral[0] - v[f"{name}_j_integral"]).max() / v[f"{name}_j_integral"].max()
    k_gap = np.abs(k - v[f"{name}_stress_intensity_factors"]).max() / np.abs(k).max()
    print(f"\nX1 {name}: displacement {difference:.1e}, J {j_gap:.1e}, K {k_gap:.1e}")
    assert difference <= 1e-8 and j_gap <= 1e-7 and k_gap <= 1e-7
