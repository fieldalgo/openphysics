# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.permanent_magnet_3d.cylinder against stored magpylib 6.3.0 values (code-to-code, judged points).

The stored record (reference_values/magpylib/cylinder_fields.json) holds magpylib's B (T) and H (A/m) for three
axially magnetized cylinders (radius 5 mm, half-length 1, 5, 20 mm, B_r = 1.2 T) at the points of
cylinder_points.json, generated in a separate environment. magpylib is never imported here.

Gate, fixed before the values were compared: at the judged points (outside, inside and axis sets), the largest
|ours - magpylib|/|magpylib| per field <= 1.9958e-12 (B) and 2.0070e-12 (H), ten times the sum of the two
implementations' round-off floors (translation and the axis-preserving cube rotations). The small-rho and
edge-circle points are compared and printed only.
"""
from pathlib import Path

import numpy as np
from reference_loader import load_reference

from refsol import permanent_magnet_3d as pm

HERE = Path(__file__).resolve().parent
GATES = {"B": 1.9958e-12, "H": 2.0070e-12}
SETS = {0: "outside", 1: "inside", 2: "axis", 3: "small_rho", 4: "edge"}


def test_cylinder_fields_against_magpylib():
    ref = load_reference(HERE / "reference_values/magpylib/cylinder_fields.json")
    a = ref.arrays
    judged_err = {"B": 0.0, "H": 0.0}
    report = {}
    judged_count = 0
    for n in range(3):
        x = np.asarray(a[f"cylinder{n}_points"])
        judged = np.asarray(a[f"cylinder{n}_judged"]) == 1
        sets = np.asarray(a[f"cylinder{n}_set"])
        judged_count += int(judged.sum())
        ours = pm.cylinder(x, radius=float(np.asarray(a[f"cylinder{n}_radius"]).ravel()[0]),
                           length=2 * float(np.asarray(a[f"cylinder{n}_half_length"]).ravel()[0]),
                           position=(0.0, 0.0, 0.0), remanent_flux_density=a[f"cylinder{n}_remanent_flux_density"])
        for name, mine, theirs in (("B", ours.magnetic_flux_density, a[f"cylinder{n}_B"]),
                                   ("H", ours.magnetic_field, a[f"cylinder{n}_H"])):
            theirs = np.asarray(theirs)
            e = np.linalg.norm(mine - theirs, axis=1) / np.linalg.norm(theirs, axis=1)
            judged_err[name] = max(judged_err[name], float(e[judged].max()))
            for code, label in SETS.items():
                pick = (sets == code) & ~judged
                if pick.any():
                    report[(label, name)] = max(report.get((label, name), 0.0), float(e[pick].max()))
    print("magpylib cylinder: judged", judged_count, "max", judged_err, "gates", GATES, "report", report)
    assert judged_count > 0
    for name in ("B", "H"):
        assert judged_err[name] <= GATES[name], (name, judged_err, GATES)
