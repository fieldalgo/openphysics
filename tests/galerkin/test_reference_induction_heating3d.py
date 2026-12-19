# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""X: galerkin.induction_heating3d against stored scikit-fem 12.0.2 values (registered criterion X).

The record (reference_values/scikit-fem/induction_heating3d_xe1.json) is an independent scikit-fem solve of
X-E1 3D at mu_r = 1, delta/a = 0.3, level 0: ElementTetN0 eddy currents with eps M on the air instead of a tree
gauge, the winding load from its own N0 interpolant, the element loss density by its own quadrature and an
ElementTetP1 heat solve, on the registered ring-slab mesh rebuilt from the recorded radial grid. Registered
thresholds (the eps M gauge bias dominates): max |dq| / max q, max |dT| / (max T - T_D) and the total loss, each
<= 1e-6. The record holds q on the conducting tetrahedra and T on the bottom-layer nodes in the mesh rule's
construction order, which is integer and the same on every platform; the canonical mesh hash is asserted on Linux,
where the record was made (libm's sin and cos may move the last bits of the ring nodes elsewhere). Code-to-code
evidence by the same author on both sides, not analytical or convergence evidence.
"""
import hashlib
from pathlib import Path

import numpy as np

import induction_heating3d_cases as cases
from platform_values import ON_LINUX
from reference_loader import load_reference
from galerkin.eddy_current3d import solve_eddy_current_3d
from galerkin.induction_heating3d import solve_steady_induction_heat_3d

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
THRESHOLD = 1e-6


def _canonical_hash(mesh):
    v = mesh.nodes[mesh.tets]
    v = np.take_along_axis(v, np.lexsort((v[..., 2], v[..., 1], v[..., 0]), axis=1)[..., None], axis=1).reshape(-1, 12)
    v = v[np.lexsort(v.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(v, dtype="<f8").tobytes()).hexdigest()


def test_xe1_level0_matches_stored_scikit_fem_values(record_property):
    ref = load_reference(HERE / "induction_heating3d_xe1.json")
    inputs, arrays = ref.inputs, ref.arrays
    assert ref.record["comparison"] == "same-discretization"
    mesh, rs, _ = cases.xe1_mesh(0.3, 0)
    assert [float.fromhex(x) for x in inputs["radii_hex"]] == list(rs)       # the same radial grid, bit for bit
    assert int(inputs["n_theta"]) == cases.THETA0 and int(inputs["tetrahedra"]) == mesh.num_tets
    if ON_LINUX:
        assert _canonical_hash(mesh) == inputs["canonical_hash"]
    kw = cases.xe1_eddy(mesh, 1.0, 0.3)
    eddy = solve_eddy_current_3d(mesh, **kw)
    result = solve_steady_induction_heat_3d(mesh, eddy_current_result=eddy,
                                            electrical_conductivity=kw["electrical_conductivity"],
                                            current=[cases.CURRENT], **cases.xe1_thermal(mesh))
    conducting = np.asarray(mesh.regions) == 0
    bottom = np.arange(mesh.num_nodes // 2)
    assert np.all(mesh.nodes[bottom, 2] == 0.0)
    q_ref, t_ref = np.asarray(arrays["loss_density"]), np.asarray(arrays["temperature"])
    assert q_ref.shape == (int(conducting.sum()),) and t_ref.shape == bottom.shape
    q = np.asarray(result.loss_density)[conducting]
    t = np.asarray(result.thermal.temperature)[bottom]
    measured = {
        "loss_density": float(np.max(abs(q - q_ref)) / np.max(q_ref)),
        "temperature": float(np.max(abs(t - t_ref)) / (t_ref.max() - cases.T_WALL)),
        "induced_power": abs(result.induced_power / float(np.asarray(arrays["induced_power"])[0]) - 1),
    }
    record_property("induction_heating3d_xe1_stored", measured)
    for name, value in measured.items():
        assert value <= THRESHOLD, (name, value)
