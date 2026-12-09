# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Retry of the cylinder checks M2 and M4 (H x n) on two new point sets, registered before this run.

The first registration's M2 and M4 H x n missed (kept as recorded): M2's axis series stopped one order too early
for rho = 1e-3 a, and M4's side points, built in double precision, lay up to 6.7e-19 m off the surface while the
two sides were taken 1e-30 L apart. The module is unchanged. On two new, previously unevaluated point sets
(cylinder_points_retry1.json: seed 20261210, a = 3 mm, h = 0.6, 4, 15 mm; cylinder_points_retry2.json: seed 88213,
a = 4.5 mm, h = 2, 9, 27 mm; hashes below):
M2' rho <= 1e-3 a against the axis series one order further, B_z = f - rho^2 f''/4 + rho^4 f''''/64,
    B_rho = -rho f'/2 + rho^3 f'''/16 - rho^5 f^(5)/384: B_z <= 1e-13, B_rho <= 1e-12 of |series|; at the mid-plane
    points (z = 0, series exactly 0) |B_rho| <= 1e-18 B_r (29 and 30 such points, asserted);
M4' H x n continuous at 100 face points per case (the M4 rule, face seed = set seed + 4) with the side points formed
    at 50 digits exactly on the surface from the drawn phi and z, both sides 1e-30 L off: <= 1e-12 of |H_out|;
    B.n reported;
M1 and M6 on the new points: reported only (rules as in test_permanent_magnet_3d_cylinder.py).
"""

import hashlib
import json
import math
import random
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest

import test_permanent_magnet_3d_cylinder as T

HERE = Path(__file__).resolve().parent
SETS = {
    "retry1": ("cylinder_points_retry1.json", "1435390b51fd19b43c47b5c0a8e7df4e37670f387692779c81db4259fe2ac8cd", 29),
    "retry2": ("cylinder_points_retry2.json", "4dd3335c90b2bad7d2e24675d7653348d05fc0a47159204967833085f0ab57e8", 30),
}


def load(name):
    file, sha, _ = SETS[name]
    raw = (HERE / file).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == sha
    return json.loads(raw)


@pytest.mark.parametrize("name", sorted(SETS))
def test_m2_prime_small_rho_against_the_longer_series(name):
    d = load(name)
    br = d["remanent_flux_density"]
    worst = dict(bz=0.0, brho=0.0, brho_midplane=0.0)
    count = 0
    for case in d["cases"]:
        a, h = case["radius"], case["half_length"]
        f = T.axis_f(a, h, br)
        pts = [p for p in case["points"]["small_rho"] if math.hypot(p[0], p[1]) <= 1e-3 * a]
        b = T.call(np.array(pts), case, br).magnetic_flux_density
        for p, v in zip(pts, b):
            z = mp.mpf(p[2])
            rho = mp.mpf(math.hypot(p[0], p[1]))
            der = [mp.diff(f, z, n) for n in range(6)]
            s_z = der[0] - rho ** 2 / 4 * der[2] + rho ** 4 / 64 * der[4]
            s_rho = -rho / 2 * der[1] + rho ** 3 / 16 * der[3] - rho ** 5 / 384 * der[5]
            v_rho = (v[0] * p[0] + v[1] * p[1]) / float(rho)
            worst["bz"] = max(worst["bz"], float(abs(v[2] - s_z) / abs(s_z)))
            if p[2] == 0.0:
                worst["brho_midplane"] = max(worst["brho_midplane"], float(abs(v_rho) / br))
                count += 1
            else:
                worst["brho"] = max(worst["brho"], float(abs(v_rho - s_rho) / abs(s_rho)))
    print("M2'", name, worst, "mid-plane points", count)
    assert count == SETS[name][2]
    assert worst["bz"] <= 1e-13 and worst["brho"] <= 1e-12 and worst["brho_midplane"] <= 1e-18, worst


@pytest.mark.parametrize("name", sorted(SETS))
def test_m4_prime_tangential_h_with_exact_surface_points(name):
    d = load(name)
    br = d["remanent_flux_density"]
    rng = random.Random(d["seed"] + 4)
    worst = dict(hxn=0.0, bn=0.0)
    for case in d["cases"]:
        a, h, L = case["radius"], case["half_length"], case["L"]
        off = mp.mpf(1e-30) * mp.mpf(L)
        for p, kind in T.face_points(rng, a, h, L, 100):
            if kind == "end":
                q = [mp.mpf(v) for v in p]
                n = [mp.mpf(0), mp.mpf(0), mp.mpf(1 if p[2] > 0 else -1)]
            else:
                phi = mp.atan2(mp.mpf(p[1]), mp.mpf(p[0]))
                q = [mp.mpf(a) * mp.cos(phi), mp.mpf(a) * mp.sin(phi), mp.mpf(p[2])]
                n = [mp.cos(phi), mp.sin(phi), mp.mpf(0)]
            out_p = [q[i] + off * n[i] for i in range(3)]
            in_p = [q[i] - off * n[i] for i in range(3)]
            b_out, b_in = T.rewrite_b_mp(out_p, a, h, br), T.rewrite_b_mp(in_p, a, h, br)
            h_out, h_in = T.rewrite_h(out_p, a, h, br, False), T.rewrite_h(in_p, a, h, br, True)
            dh = [h_out[i] - h_in[i] for i in range(3)]
            hxn = [dh[1] * n[2] - dh[2] * n[1], dh[2] * n[0] - dh[0] * n[2], dh[0] * n[1] - dh[1] * n[0]]
            worst["hxn"] = max(worst["hxn"], float(T.norm(hxn) / T.norm(h_out)))
            bn = sum((b_out[i] - b_in[i]) * n[i] for i in range(3))
            worst["bn"] = max(worst["bn"], float(abs(bn) / T.norm(b_out)))
    print("M4'", name, worst)
    assert worst["hxn"] <= 1e-12, worst


@pytest.mark.parametrize("name", sorted(SETS))
def test_m1_m6_report_on_new_points(name):
    d = load(name)
    br = d["remanent_flux_density"]
    m1 = m6 = 0.0
    for case in d["cases"]:
        a, h = case["radius"], case["half_length"]
        f = T.axis_f(a, h, br)
        axis = np.array(case["points"]["axis"])
        for p, b in zip(axis, T.call(axis, case, br).magnetic_flux_density):
            exact = f(mp.mpf(float(p[2])))
            m1 = max(m1, float(abs(b[2] - exact) / max(abs(exact), 1e-6 * br)), float(math.hypot(b[0], b[1]) / br))
        for pts in case["points"].values():
            r = T.call(np.array(pts), case, br)
            for p, b, hv in zip(pts, r.magnetic_flux_density, r.magnetic_field):
                q = [mp.mpf(float(v)) for v in p]
                rb, rh = T.rewrite_b_mp(q, a, h, br), T.rewrite_h(q, a, h, br, T.inside(p, a, h))
                eb = T.norm([mp.mpf(float(b[i])) - rb[i] for i in range(3)]) / max(T.norm(rb), 1e-6 * br)
                eh = T.norm([mp.mpf(float(hv[i])) - rh[i] for i in range(3)]) / max(T.norm(rh), 1e-6 * br / T.MU0)
                m6 = max(m6, float(eb), float(eh))
    print("M1 report", name, m1, "M6 report", name, m6)
