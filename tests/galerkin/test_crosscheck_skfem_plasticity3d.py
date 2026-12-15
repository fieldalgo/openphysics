# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.plasticity3d against stored scikit-fem values (same mesh, material, loads and P2 rule).

Criterion Q5, registered 2026-12-15 before the solver existed; the record was stored before it too.
Thick sphere octant n = 8 (test_plasticity3d.sphere_octant), E = 200 GPa, nu = 0.3, sigma_y = 250 MPa,
H_iso = 10 GPa, H_kin = 5 GPa, inner pressure load factors 0.1 .. 1.0 and back to 0.0 of p0. The
displacement at every node, the element-mean equivalent plastic strain and the internal force on the
constrained component of each symmetry plane agree to 1e-8 of the largest stored value, at the peak and
after unloading, for P1 and P2. The stored reaction is the internal force on the constrained
components; it equals the solver's reaction_force plus the load factor times applied_force there.
Measured: P1 3.1e-15, 1.7e-15, 5.6e-16; P2 1.0e-14, 8.5e-15, 1.4e-15 (worst of peak and unloaded).
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import test_plasticity3d as cases
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
SAME = 1e-8


def _keys(points):
    return [tuple(np.round(p, 12) + 0.0) for p in points]


@pytest.fixture(scope="module")
def reference():
    return load_reference(HERE / "plasticity3d_j2_pressurised_sphere.json")


@pytest.mark.parametrize("order", [1, 2])
def test_q5_matches_stored_scikit_fem_values(reference, order):
    linear = cases.sphere_octant(8)
    mesh_inputs = reference.inputs["mesh"]
    assert hashlib.sha256(np.ascontiguousarray(linear.nodes, "<f8").tobytes()).hexdigest() == mesh_inputs["nodes_sha256_f8"]
    assert hashlib.sha256(np.ascontiguousarray(linear.tets, "<i8").tobytes()).hexdigest() == mesh_inputs["tets_sha256_i8"]
    arrays = reference.arrays
    factors = arrays["load_factors"]
    p0 = float(reference.inputs["load"].split("p0 = ")[1].split(" Pa")[0])
    mesh, r = cases.sphere_run(8, order, list(factors), hardening=cases.HARD, p0=p0)
    assert isinstance(mesh, QuadraticMesh3D) == (order == 2)
    ours = {key: k for k, key in enumerate(_keys(mesh.nodes))}
    stored_points = arrays[f"coordinates_P{order}"]
    assert len(stored_points) == mesh.num_nodes
    index = [ours[key] for key in _keys(stored_points)]
    constrained = np.zeros((mesh.num_nodes, 3), dtype=bool)
    for node, comp in cases.symmetry(mesh):
        constrained[node, comp] = True
    for label, k in (("peak", 9), ("unloaded", 19)):
        assert r.load_factor[k] == factors[k]
        stored = arrays[f"displacement_{label}_P{order}"]
        assert np.abs(r.displacement_history[k][index] - stored).max() <= SAME * np.abs(stored).max()
        ep = arrays[f"equivalent_plastic_strain_{label}_P{order}"]
        assert np.abs(r.equivalent_plastic_strain_history[k] - ep).max() <= SAME * np.abs(ep).max()
        internal = r.reaction_force_history[k] + factors[k] * r.applied_force * constrained
        scale = np.abs(arrays[f"reaction_peak_P{order}"]).max()
        assert np.abs(internal.sum(axis=0) - arrays[f"reaction_{label}_P{order}"]).max() <= SAME * scale
