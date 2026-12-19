# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.maxwell3d with a perfectly matched layer against stored scikit-fem values (criterion X1).

The record is an independent scikit-fem ElementTetN0 assembly of the TE10 waveguide terminated by a layer on its
z1 end (case W1 of test_maxwell3d_pml.py, target continuous reflection 0.1) on the m = 3 Kuhn mesh, with the
Grundmann-Moeller degree-5 points as its volume quadrature. The canonical mesh hash in the record is checked
first; then S11 agrees within the record's 1e-8 relative, and the line integral of E along every edge (oriented
from the lexicographically smaller endpoint, edges matched by endpoint coordinates to 1e-12) within 1e-8 of the
largest magnitude.
"""
from pathlib import Path

import numpy as np

from reference_loader import load_reference
from galerkin.core.spaces import EdgeSpace3D
from galerkin.maxwell3d import solve_time_harmonic_electric_field_3d
from test_maxwell3d import canonical_sha256
from test_maxwell3d_pml import layer, mesh

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"


def test_pml_waveguide_against_stored_scikit_fem():
    ref = load_reference(HERE / "maxwell3d_pml_waveguide_m3.json")
    limits = ref.inputs["thresholds"]
    guide = mesh(3)
    assert canonical_sha256(guide) == ref.inputs["mesh"].rsplit(" ", 1)[-1]
    pml = layer(ref.inputs["target_continuous_reflection"])
    assert abs(pml.pml_absorption_rate["z1"] - ref.inputs["sigma_max_per_s"]) <= 1e-12 * ref.inputs["sigma_max_per_s"]
    res = solve_time_harmonic_electric_field_3d(guide, frequency=ref.inputs["frequency_hz"], relative_permittivity=1.0,
                                                port_faces=["z0"], driven_port="z0", pml=pml)
    s11_ref = complex(np.asarray(ref.arrays["S11"]).ravel()[0])
    d11 = abs(res.scattering_parameter[0] - s11_ref) / abs(s11_ref)

    space = EdgeSpace3D(guide)
    p0, p1 = guide.nodes[space.edges[:, 0]], guide.nodes[space.edges[:, 1]]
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
    print(f"X1: S11 {d11:.2e}, edge integrals {de:.2e}")
    assert d11 <= limits["S11_relative"]
    assert de <= limits["edge_integral_relative_to_max_magnitude"]
