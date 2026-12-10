# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.permanent_magnet_3d.cylinder against stored quadrature of the face-charge Coulomb integral (M3b).

The stored record (reference_values/mpmath/cylinder_coulomb_fields.json) holds H (A/m) for the cylinder a = h = 5 mm,
B_r = 1.2 T at 50 points (25 outside, 25 inside, drawn with a seed of their own), integrated directly over the
charged end discs in mpmath (Gauss-Legendre on 16 x 16 panels at 50 digits), with two error estimates per point
(8 against 16 panels at 30 digits; 30 against 50 digits on the same rule) and the difference to an independent
tanh-sinh quadrature at four points. Gates fixed before the comparison:
- the reference first: every point decidable (sum of the two estimates <= 1e-13; at least 40 decidable points
  are required) and the cross difference <= 1e-14 at the four points, i.e. far below the gate under test;
- then the product, at the decidable points: |H - H_ref| / |H_ref| <= 1e-12.
The product is not evaluated unless the reference conditions hold.
"""
from pathlib import Path

import numpy as np
from reference_loader import load_reference

from refsol import permanent_magnet_3d as pm

HERE = Path(__file__).resolve().parent
DECIDABLE, CROSS, GATE = 1e-13, 1e-14, 1e-12


def test_cylinder_against_the_coulomb_integral():
    ref = load_reference(HERE / "reference_values/mpmath/cylinder_coulomb_fields.json")
    a = {k: np.asarray(v) for k, v in ref.arrays.items()}
    u = a["coulomb_method_error"] + a["coulomb_rounding_error"]
    decidable = u <= DECIDABLE
    assert decidable.sum() >= 40, ("reference undecidable", float(u.max()))
    assert np.all(a["coulomb_cross_difference"] <= CROSS), ("reference defect", a["coulomb_cross_difference"])
    assert float(a["coulomb_mu0"][0]) == pm.MU0, "mu0 differs from the stored reference's"
    ours = pm.cylinder(a["coulomb_points"], radius=float(a["coulomb_radius"][0]),
                       length=2 * float(a["coulomb_half_length"][0]), position=(0.0, 0.0, 0.0),
                       remanent_flux_density=a["coulomb_remanent_flux_density"]).magnetic_field
    ref_h = a["coulomb_H"]
    err = np.linalg.norm(ours - ref_h, axis=1) / np.linalg.norm(ref_h, axis=1)
    print("Coulomb integral: decidable", int(decidable.sum()), "worst reference estimate", float(u.max()),
          "worst cross difference", float(a["coulomb_cross_difference"].max()), "max error", float(err[decidable].max()))
    assert float(err[decidable].max()) <= GATE
