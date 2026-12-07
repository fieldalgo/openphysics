# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.maxwell3d against stored scikit-fem values on the same mesh with the same discretization.

The record is an independent scikit-fem ElementTetN0 assembly of the TE10-driven rectangular waveguide
with a lossy block (eps_r = 2.0 + 0.1i for centroid z in (0.01, 0.03)) on the m = 6 Kuhn mesh. The
canonical mesh hash in the record is checked first; then S11 and S21 agree within the record's 1e-10
relative, and the line integral of E along every edge (oriented from the lexicographically smaller
endpoint, edges matched by endpoint coordinates to 1e-12) within 1e-10 of the largest magnitude.
"""
from pathlib import Path

import numpy as np

from reference_loader import load_reference
from galerkin.core.spaces import EdgeSpace3D
from galerkin.maxwell3d import solve_time_harmonic_electric_field_3d
from test_maxwell3d import canonical_sha256, guide

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"


def test_driven_lossy_waveguide_against_stored_scikit_fem():
    ref = load_reference(HERE / "maxwell3d_driven_lossy_m6.json")
    limits = ref.inputs["thresholds"]
    mesh = guide(6, slab=True)
    assert canonical_sha256(mesh) == ref.inputs["mesh"].rsplit(" ", 1)[-1]
    res = solve_time_harmonic_electric_field_3d(mesh, frequency=ref.inputs["frequency_hz"],
                                                relative_permittivity={"vacuum": 1.0, "slab": 2.0 + 0.1j},
                                                port_faces=["z0", "z1"], driven_port="z0")
    s11_ref = complex(np.asarray(ref.arrays["S11"]).ravel()[0])
    s21_ref = complex(np.asarray(ref.arrays["S21"]).ravel()[0])
    d11 = abs(res.scattering_parameter[0] - s11_ref) / abs(s11_ref)
    d21 = abs(res.scattering_parameter[1] - s21_ref) / abs(s21_ref)

    space = EdgeSpace3D(mesh)
    p0, p1 = mesh.nodes[space.edges[:, 0]], mesh.nodes[space.edges[:, 1]]
    values = np.asarray(res.electric_field_line_integral)
    swap = np.array([tuple(a) > tuple(b) for a, b in zip(p0, p1)])
    low, high = np.where(swap[:, None], p1, p0), np.where(swap[:, None], p0, p1)
    mine = {tuple(np.round(np.concatenate([lo, hi]), 12)): (-v if s else v)
            for lo, hi, v, s in zip(low, high, values, swap)}
    lower, upper = np.asarray(ref.arrays["edge_lower_endpoint"]), np.asarray(ref.arrays["edge_upper_endpoint"])
    stored = np.asarray(ref.arrays["edge_integral"])
    assert len(stored) == len(mine) == space.num_edges
    keys = [tuple(np.round(np.concatenate([lo, hi]), 12)) for lo, hi in zip(lower, upper)]
    assert len(set(keys)) == len(keys) and set(keys) == set(mine)
    matched = np.array([mine[k] for k in keys])
    de = float(np.max(np.abs(matched - stored)) / np.max(np.abs(stored)))
    print(f"S11 {d11:.2e}, S21 {d21:.2e}, edge integrals {de:.2e}")
    assert d11 <= limits["S11_relative"]
    assert d21 <= limits["S21_relative"]
    assert de <= limits["edge_integral_relative_to_max_magnitude"]
