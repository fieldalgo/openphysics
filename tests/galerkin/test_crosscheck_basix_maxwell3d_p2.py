# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.maxwell3d with element_order = 2 against stored basix values on the same mesh and space.

The record is an independent assembly with basix 0.11.0's first-kind degree-2 Nedelec basis tables of
the TE10-driven rectangular waveguide with a lossy block (eps_r = 2.0 + 0.1i for centroid z in
(0.01, 0.03)) on the m = 4 Kuhn mesh. The same discrete space solved with a different basis gives the
same Galerkin solution, so S and the field agree to rounding. The canonical mesh hash in the record is
checked first; then S11 and S21 agree within 1e-10 relative and E at every tetrahedron centroid (matched
by coordinates to 1e-12) within 1e-10 of the largest magnitude, the threshold stated in the record.
"""
from pathlib import Path

import numpy as np

from reference_loader import load_reference
from galerkin.maxwell3d import solve_time_harmonic_electric_field_3d
from test_maxwell3d import canonical_sha256, guide

HERE = Path(__file__).parent / "reference_values" / "fenics-basix"
THRESHOLD = 1e-10        # the record's role: max(1e-10, 10 x (engine floor + independent floor)) = 1e-10


def test_second_order_lossy_waveguide_against_stored_basix():
    ref = load_reference(HERE / "maxwell3d_p2_lossy_m4.json")
    mesh = guide(4, slab=True)
    assert canonical_sha256(mesh) == ref.inputs["mesh"].rsplit(" ", 1)[-1]
    res = solve_time_harmonic_electric_field_3d(mesh, frequency=ref.inputs["frequency_hz"],
                                                relative_permittivity={"vacuum": 1.0, "slab": 2.0 + 0.1j},
                                                port_faces=["z0", "z1"], driven_port="z0", element_order=2)
    s11_ref = complex(np.asarray(ref.arrays["S11"]).ravel()[0])
    s21_ref = complex(np.asarray(ref.arrays["S21"]).ravel()[0])
    d11 = abs(res.scattering_parameter[0] - s11_ref) / abs(s11_ref)
    d21 = abs(res.scattering_parameter[1] - s21_ref) / abs(s21_ref)

    centroids = mesh.nodes[mesh.tets].mean(axis=1)
    mine = {tuple(np.round(c, 12)): e for c, e in zip(centroids, np.asarray(res.electric_field))}
    stored_c, stored_e = np.asarray(ref.arrays["centroids"]), np.asarray(ref.arrays["electric_field"])
    keys = [tuple(np.round(c, 12)) for c in stored_c]
    assert len(stored_e) == len(mine) == mesh.num_tets and len(set(keys)) == len(keys) and set(keys) == set(mine)
    matched = np.array([mine[k] for k in keys])
    de = float(np.max(np.abs(matched - stored_e)) / np.max(np.abs(stored_e)))
    print(f"S11 {d11:.2e}, S21 {d21:.2e}, centroid E {de:.2e}")
    assert d11 <= THRESHOLD
    assert d21 <= THRESHOLD
    assert de <= THRESHOLD
