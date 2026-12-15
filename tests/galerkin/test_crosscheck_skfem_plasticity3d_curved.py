# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.plasticity3d with curved_faces against stored scikit-fem values on curved P2 tetrahedra.

Criterion C4, registered 2026-12-15 before the curved geometry existed; the record was stored before it
too. The Q5 case of test_crosscheck_skfem_plasticity3d.py (sphere octant n = 8, hardening, loading to
p0 and unloading) with the inner and outer faces on their spheres: scikit-fem's MeshTet2 with the edge
midpoints of those faces moved radially, ElementTetP2 isoparametric, intorder 2 (the same four-point
rule). Displacement at every node (matched at the curved coordinates), the equal-weight mean over the
four points of the equivalent plastic strain (the stored quantity; the solver's own mean is
|det J|-weighted) and the internal force on the constrained component of each symmetry plane agree to
1e-8. Measured: 2.2e-14, 2.0e-14, 3.4e-15.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import test_plasticity3d as cases
from galerkin.plasticity3d import _Body
from reference_loader import load_reference
from test_plasticity3d_curved import SPHERES, _run

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
SAME = 1e-8


@pytest.fixture(scope="module")
def reference():
    return load_reference(HERE / "plasticity3d_j2_pressurised_sphere_curved.json")


def test_c4_matches_stored_scikit_fem_curved_values(reference):
    linear = cases.sphere_octant(8)
    mesh_inputs = reference.inputs["mesh"]
    assert hashlib.sha256(np.ascontiguousarray(linear.nodes, "<f8").tobytes()).hexdigest() == mesh_inputs["nodes_sha256_f8"]
    assert hashlib.sha256(np.ascontiguousarray(linear.tets, "<i8").tobytes()).hexdigest() == mesh_inputs["tets_sha256_i8"]
    arrays = reference.arrays
    factors = arrays["load_factors"]
    p0 = float(reference.inputs["load"].split("p0 = ")[1].split(" Pa")[0])
    mesh, r = _run(8, list(factors), p0, hardening=cases.HARD)
    keys = {tuple(np.round(p, 12) + 0.0): k for k, p in enumerate(r.geometry_nodes)}
    stored_points = arrays["coordinates_P2"]
    assert len(stored_points) == mesh.num_nodes
    index = [keys[tuple(np.round(p, 12) + 0.0)] for p in stored_points]
    body = _Body(mesh, cases.E, cases.NU, cases.SY, *cases.HARD, None, None, SPHERES)
    state = body.initial_state()
    equal_weight = []
    for u in r.displacement_history:
        _, state, _ = body.internal(u.ravel(), state)
        equal_weight.append(state.equivalent.mean(axis=1))
    constrained = np.zeros((mesh.num_nodes, 3), dtype=bool)
    for node, comp in cases.symmetry(mesh):
        constrained[node, comp] = True
    for label, k in (("peak", 9), ("unloaded", 19)):
        assert r.load_factor[k] == factors[k]
        stored = arrays[f"displacement_{label}_P2"]
        assert np.abs(r.displacement_history[k][index] - stored).max() <= SAME * np.abs(stored).max()
        ep = arrays[f"equivalent_plastic_strain_{label}_P2"]
        assert np.abs(equal_weight[k] - ep).max() <= SAME * np.abs(ep).max()
        internal = (r.reaction_force_history[k] + factors[k] * r.applied_force * constrained).sum(axis=0)
        assert np.abs(internal - arrays[f"reaction_{label}_P2"]).max() <= SAME * np.abs(arrays["reaction_peak_P2"]).max()
