# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The warned-import and joint-stress corpus (cad_warning_joint_cases.json) recomputed apart from any
implementation: the two tubes' exact stresses by plane-strain Lame, the JS bounds from them by the rule the cases
state, and the mesh numbers. Registered cases are not run here."""
import json
import math
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent
W = json.loads((HERE / "cad_warning_joint_cases.json").read_text(encoding="utf-8"))
C = {c["id"]: c for c in W["cases"]}
T = W["exact"]["two_tubes"]


def lame_tubes():
    """von Mises (MPa) of two bonded tubes under inner pressure, plane strain."""
    a, c, b = T["radii_mm"]
    p, nu = T["inner_pressure_pa"] / 1e6, T["poisson_ratio"]
    lm = [(e / 1e6 * nu / (1 + nu) / (1 - 2 * nu), e / 1e6 / 2 / (1 + nu)) for e in T["young_modulus_pa"]]
    (l1, m1), (l2, m2) = lm
    m = np.array([[2 * (l1 + m1), -2 * m1 / a**2, 0, 0], [0, 0, 2 * (l2 + m2), -2 * m2 / b**2],
                  [c, 1 / c, -c, -1 / c], [2 * (l1 + m1), -2 * m1 / c**2, -2 * (l2 + m2), 2 * m2 / c**2]])
    a1, b1, a2, b2 = np.linalg.solve(m, [-p, 0, 0, 0])

    def vm(r, side):
        ca, cb, l, mu = (a1, b1, l1, m1) if side == 0 else (a2, b2, l2, m2)
        sr, st, sz = 2 * (l + mu) * ca - 2 * mu * cb / r**2, 2 * (l + mu) * ca + 2 * mu * cb / r**2, 2 * l * ca
        return math.sqrt(((sr - st) ** 2 + (st - sz) ** 2 + (sz - sr) ** 2) / 2)
    return vm


def test_ids_and_status():
    assert [c["id"] for c in W["cases"]] == ["WR1", "WR2", "WR3", "WR4", "WR5", "JS1", "JS2", "JS3", "JS4"]
    assert all(c["status"] == "registered" and c["why"] for c in W["cases"])
    assert C["WR5"]["expect"]["opens"] is True and C["WR5"]["expect"]["refused"] is False


def test_exact_values():
    vm, ex = lame_tubes(), T["von_mises_mpa"]
    assert vm(10.0, 0) == pytest.approx(ex["bore"], abs=1e-6)
    assert vm(12.5, 0) == pytest.approx(ex["joint_inner"], abs=1e-6)
    assert vm(12.5, 1) == pytest.approx(ex["joint_outer"], abs=1e-6)


def test_mesh_numbers():
    s = C["JS1"]["setup"]
    assert s["h_mm"] == pytest.approx(math.sqrt(15**2 + 15**2 + 4**2) / 20, abs=1e-6)
    assert s["curve_tolerance_mm"] == pytest.approx(1.05 * (2 * math.pi * 10 / 16) ** 2 / 80, abs=1e-6)


@pytest.mark.parametrize("cid, e", [("JS1", 0.15), ("JS2", 0.05)])
def test_joint_bounds(cid, e):
    vm, h, x = lame_tubes(), C["JS1"]["setup"]["h_mm"], C[cid]["expect"]
    assert x["inner_mean_mpa"] == pytest.approx([(1 - e) * vm(12.5, 0), (1 + e) * vm(12.5 - h, 0)], abs=1e-3)
    assert x["outer_mean_mpa"] == pytest.approx([(1 - e) * vm(12.5 + h, 1), (1 + e) * vm(12.5, 1)], abs=1e-3)
    mixed = 180.0                                  # averaging across the joint: about 180 MPa on both sides
    assert not x["inner_mean_mpa"][0] <= mixed <= x["inner_mean_mpa"][1]
    assert not x["outer_mean_mpa"][0] <= mixed <= x["outer_mean_mpa"][1]
