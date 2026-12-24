# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acceptance of galerkin.buckling3d on rectangular plates with a hard simple support, against Mindlin's load.

A plate a = 0.2 m by b = 0.1 m (a/b = 2), t/b = 0.03 and 0.06, under N_x = 1 N/m (tractions +-1/t on the x
faces). The prestress supports hold only the rigid motions, so the uniform sigma_xx = -1/t satisfies them.
The buckling supports are a hard simple support: on the faces x = 0 and x = a every node has u_z = u_y = 0,
on y = 0 and y = b every node has u_z = u_x = 0. P2 on 2m x m x 2 cells, m = 8, 16, 32, checked by hash.

Reference: the first-order shear deformation (Mindlin) load of a simply supported plate,
N_M(m, n) = N_K(m, n) / (1 + pi^2 D (alpha^2 + beta^2) / (kappa G t)) with N_K = pi^2 D (alpha^2 + beta^2)^2 /
alpha^2, alpha = m/a, beta = n/b, kappa = 5/6 (Wang, Reddy and Lee, Shear Deformable Beams and Plates, 2000;
Reddy, Theory and Analysis of Elastic Plates and Shells, 2007); the lowest is the (2, 1) mode.

Criteria fixed before the first run: at m = 32 within 0.5 % (t/b = 0.03) or 1 % (0.06) of the reference,
order >= 3 over the three meshes, and the mode with two half waves along x and one along y. Replacing the
support by w = 0 alone (a soft support), or scaling sigma0 by 1.02, must break the accuracy band. Since 2026-12-24
these two are solved at m = 16, where the right plate is already inside the band (asserted), instead of m = 32.
"""
import hashlib
import math

import numpy as np
import pytest

from galerkin import buckling3d
from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

pytestmark = pytest.mark.slow

E, NU, KAPPA = 200e9, 0.3, 5 / 6
G = E / (2 * (1 + NU))
A_LEN, B_LEN = 0.2, 0.1
CASES = {"t/b=0.03": (0.03, 5e-3), "t/b=0.06": (0.06, 1e-2)}
HASHES = {("t/b=0.03", 8): "f73d3a8d97687cc35d1c14c406c07f6a458f482e772d0ca840c324d5a1667047",
          ("t/b=0.03", 16): "5bc28c467b3566b75e8d1bc8ed651638fb3ca1e87bf94439d0b5f639507a5b30",
          ("t/b=0.03", 32): "6fc21337700a604cda54f6f105dbc18ef30a9b5334fd0fb5ee50ac19a7d84169",
          ("t/b=0.06", 8): "f791ddb8ec5fc8c139339b52e173ad3558f50374388b40d044156ed792c12cc9",
          ("t/b=0.06", 16): "f3bfbf7405d999c2b408006be74d4e29eebbec28fd75b08849407aa4c1147cff",
          ("t/b=0.06", 32): "b327d32f25c88611bff20146928338a7cbcbfbc487097fd23bbcb4e4b0dc5176"}


def mindlin(t):
    """The lowest Mindlin load over m <= 6, n <= 3, and its (m, n)."""
    D = E * t ** 3 / (12 * (1 - NU ** 2))
    best = []
    for m in range(1, 7):
        for n in range(1, 4):
            al, be = m / A_LEN, n / B_LEN
            nk = math.pi ** 2 * D * (al ** 2 + be ** 2) ** 2 / al ** 2
            best.append((nk / (1 + math.pi ** 2 * D * (al ** 2 + be ** 2) / (KAPPA * G * t)), (m, n)))
    return min(best)


def on_plane(nodes, axis, value):
    return np.flatnonzero(np.abs(nodes[:, axis] - value) <= 1e-12 * A_LEN)


def at(nodes, x, y, z):
    d = np.linalg.norm(nodes - np.array([x, y, z]), axis=1)
    i = int(np.argmin(d))
    assert d[i] <= 1e-12 * A_LEN
    return i


def plate(key, cells, support="hard"):
    t = CASES[key][0] * B_LEN
    base = box_mesh(A_LEN, B_LEN, t, 2 * cells, cells, 2)
    digest = hashlib.sha256(np.ascontiguousarray(base.nodes, dtype="<f8").tobytes()
                            + np.ascontiguousarray(base.tets, dtype="<i8").tobytes()).hexdigest()
    assert digest == HASHES[(key, cells)]
    m = QuadraticMesh3D.from_mesh(base)
    nodes = m.nodes
    x0, x1 = on_plane(nodes, 0, 0.0), on_plane(nodes, 0, A_LEN)
    y0, y1 = on_plane(nodes, 1, 0.0), on_plane(nodes, 1, B_LEN)
    o, ax = at(nodes, 0, 0, 0), at(nodes, A_LEN, 0, 0)
    pre = {(o, 0): 0.0, (o, 1): 0.0, (o, 2): 0.0, (ax, 1): 0.0, (ax, 2): 0.0, (at(nodes, 0, B_LEN, 0), 2): 0.0}
    buck = {(int(i), 2): 0.0 for i in np.concatenate([x0, x1, y0, y1])}
    if support == "hard":
        buck.update({(int(i), 1): 0.0 for i in np.concatenate([x0, x1])})
        buck.update({(int(i), 0): 0.0 for i in np.concatenate([y0, y1])})
    else:
        buck.update({(o, 0): 0.0, (o, 1): 0.0, (ax, 1): 0.0})
    r = solve_linear_buckling_3d(m, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=buck,
                                 prestress_displacement=pre, traction={"x0": (1 / t, 0, 0), "x1": (-1 / t, 0, 0)},
                                 mode_count=3)
    return m, r


@pytest.fixture(scope="module")
def solved():
    return {key: {cells: plate(key, cells) for cells in (8, 16, 32)} for key in CASES}


def test_the_reference_mode_is_two_half_waves_along_the_long_side():
    for ratio, _ in CASES.values():
        assert mindlin(ratio * B_LEN)[1] == (2, 1)


@pytest.mark.parametrize("key", list(CASES))
def test_the_finest_mesh_is_within_the_band_of_mindlin(solved, key):
    ratio, band = CASES[key]
    rel = solved[key][32][1].load_factor[0] / mindlin(ratio * B_LEN)[0] - 1
    assert abs(rel) <= band, rel


@pytest.mark.parametrize("key", list(CASES))
def test_the_plates_converge_at_order_three_or_more(solved, key):
    lam = [solved[key][cells][1].load_factor[0] for cells in (8, 16, 32)]
    d1, d2 = abs(lam[0] - lam[1]), abs(lam[1] - lam[2])
    assert d1 > 0 and d2 > 0
    assert math.log2(d1 / d2) >= 3, math.log2(d1 / d2)


@pytest.mark.parametrize("key", list(CASES))
def test_the_mode_has_two_half_waves_along_x_and_one_along_y(solved, key):
    m, r = solved[key][32]
    t, nodes = CASES[key][0] * B_LEN, m.nodes
    mid = np.abs(nodes[:, 2] - t / 2) <= 1e-12 * A_LEN
    w = r.buckling_displacement[0][:, 2]
    counts = []
    for axis, other, value in ((0, 1, B_LEN / 2), (1, 0, A_LEN / 4)):
        sel = np.flatnonzero(mid & (np.abs(nodes[:, other] - value) <= 1e-12 * A_LEN))
        vals = w[sel[np.argsort(nodes[sel, axis])]]
        vals = vals[np.abs(vals) > 1e-9]
        counts.append(int(np.sum(np.diff(np.sign(vals)) != 0)))
    assert counts == [1, 0]


def assert_only_the_defect_breaks_the_band(solved, key, defective):
    """At m = 16 the right plate is inside the band and the defective one outside it."""
    ratio, band = CASES[key]
    right, wrong = (r.load_factor[0] / mindlin(ratio * B_LEN)[0] - 1 for r in (solved[key][16][1], defective))
    print(f"{key} at m = 16: {right:.3e} right, {wrong:.3e} with the defect, band {band}")
    assert abs(right) <= band, right
    assert abs(wrong) > band, wrong


@pytest.mark.parametrize("key", list(CASES))
def test_a_soft_support_breaks_the_band(solved, key):
    assert_only_the_defect_breaks_the_band(solved, key, plate(key, 16, support="soft")[1])


@pytest.mark.parametrize("key", list(CASES))
def test_a_wrong_prestress_scale_breaks_the_band(solved, key, monkeypatch):
    original = buckling3d.prestress_state

    def scaled(*a, **k):
        sigma, static = original(*a, **k)
        return 1.02 * sigma, static

    monkeypatch.setattr(buckling3d, "prestress_state", scaled)
    assert_only_the_defect_breaks_the_band(solved, key, plate(key, 16)[1])
