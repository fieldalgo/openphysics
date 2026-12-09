# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.permanent_magnet_3d.cuboid against stored magpylib 6.3.0 values (code-to-code, judged points).

The stored record (reference_values/magpylib/cuboid_fields.json) holds magpylib's B (T) and H (A/m) for six blocks of
1, r1, r2 times L = 0.01 m with B_r = 1.2 T, at 200 points each (outside, inside and near the surface), generated in a
separate environment from the rule in the record's inputs. magpylib is never imported here.

Gate, fixed before the values were stored: at the judged points (at least 0.05 L from each of the 12 infinite edge
lines), max |ours - magpylib|/|magpylib| per field <= max(1e-12, 10 (floor_magpylib + floor_refsol)). floor_magpylib
is the record's round-off floor of that field (translation and the 23 non-identity proper cube rotations, fields
rotated back); floor_refsol = 9.9e-16 is the same floor measured for refsol (B 9.89e-16, H 9.67e-16 on the same
points, rounded up). Points that are not judged are compared and printed only.
"""
from pathlib import Path

import numpy as np
from reference_loader import load_reference

from refsol import permanent_magnet_3d as pm

HERE = Path(__file__).resolve().parent
FLOOR_REFSOL = 9.9e-16


def test_cuboid_fields_against_magpylib():
    ref = load_reference(HERE / "reference_values/magpylib/cuboid_fields.json")
    floor_b, floor_h = (float(v) for v in ref.arrays["floor_B_H_max_relative"])
    gates = {"B": max(1e-12, 10 * (floor_b + FLOOR_REFSOL)), "H": max(1e-12, 10 * (floor_h + FLOOR_REFSOL))}
    judged_err = {"B": 0.0, "H": 0.0}
    other_err = {"B": 0.0, "H": 0.0}
    judged_count = 0
    for n in range(int(ref.inputs["cuboids"])):
        a = ref.arrays
        x = np.asarray(a[f"cuboid{n}_points"])
        judged = np.asarray(a[f"cuboid{n}_judged"]) == 1
        judged_count += int(judged.sum())
        ours = pm.cuboid(x, box_size=a[f"cuboid{n}_box_size"], position=ref.inputs["position"],
                         remanent_flux_density=a[f"cuboid{n}_remanent_flux_density"])
        for name, mine, theirs in (("B", ours.magnetic_flux_density, a[f"cuboid{n}_B"]),
                                   ("H", ours.magnetic_field, a[f"cuboid{n}_H"])):
            theirs = np.asarray(theirs)
            e = np.linalg.norm(mine - theirs, axis=1) / np.linalg.norm(theirs, axis=1)
            judged_err[name] = max(judged_err[name], float(e[judged].max()))
            if (~judged).any():
                other_err[name] = max(other_err[name], float(e[~judged].max()))
    print("magpylib cuboid: judged", judged_count, "max", judged_err, "gates", gates, "not judged (report)", other_err)
    assert judged_count > 0
    for name in ("B", "H"):
        assert judged_err[name] <= gates[name], (name, judged_err, gates)
