# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.permanent_magnet_3d.cylinder against independent references; gates fixed before the results.

Three cylinders of radius a = 5 mm and half-length h = 1, 5, 20 mm (B_r = 1.2 T along +z), L = max(2a, 2h). The
point sets are fixed in cylinder_points.json (sha256 below): per case 100 outside and 50 inside points (at least
0.05 L from the surface), the axis, small rho (10^-3 .. 10^-12 a) and 80 points around the edge circles. Relative
errors use the floor 1e-6 B_r (1e-6 B_r/mu0 for H) where a value can be near 0.
M1  on the axis against B_z = (B_r/2) [(z + h)/sqrt((z + h)^2 + a^2) - (z - h)/sqrt((z - h)^2 + a^2)] and
    B_x = B_y = 0 (H = B/mu0 - M inside): <= 1e-13;
M2  rho <= 1e-3 a against the axis series B_z = f - rho^2 f''/4, B_rho = -rho f'/2 + rho^3 f'''/16 (f = B_z on the
    axis, derivatives at 50 digits): <= 1e-13 (B_z), <= 1e-12 of |series| (B_rho); at the 30 mid-plane points
    (z = 0, series exactly 0; revision before results) |B_rho| <= 1e-18 B_r;
M3  against the face-charge Coulomb integral over the two end discs by mpmath quadrature (30 digits, n x n panels in
    (r, phi) per disc, n = 8 and 16; the 25 first outside and 25 first inside points of h = 5 mm): <= 1e-12 of |H|;
    a point whose two quadratures differ by more than 1e-13 is undecidable (not a pass), and with fewer than 40
    decidable points M3 as a whole is undecidable (slow);
M4  div B = 0, curl H = 0 at the outside and inside points (fourth-order differences, h = 1e-8 L, in the rewrite):
    <= 1e-12 of |B|/r (|H|/r); B.n and H x n continuous at 100 face points per case 0.05 L or more from the edge
    circles (both sides 1e-30 L off the surface in the rewrite): <= 1e-12;
M5  far field against the dipole M V at d = 10, 20, 40 L along (0.6, -0.5, 0.7): observed order on the last pair
    >= 1.9 (predicted 2); a cylinder with length/diameter sqrt(3)/2 (octupole 0, predicted 4) is reported;
M6  against the rewrite at every fixed point: <= 1e-13 (the rewrite is this file's own transcription of the same
    closed form into Carlson integrals at 50 digits: a check of precision and transcription, not of the formula).
"""

import hashlib
import json
import math
import random
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest

from refsol import permanent_magnet_3d as pm

mp.mp.dps = 50
HERE = Path(__file__).resolve().parent
POINTS = HERE / "cylinder_points.json"
POINTS_SHA256 = "850f81f972ea23f564048eb40502b7d9d3970ba0401e6b499a8ab76026cd7dad"
MU0 = mp.mpf(pm.MU0)


def data():
    raw = POINTS.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == POINTS_SHA256
    return json.loads(raw)


# ---- the 50-digit rewrite (Carlson forms of the same closed form) ----------------------------------------------------

def rewrite_b_mp(p, a, h, br):
    """B at the mpf point p (coordinates relative to the centre) at 50 digits."""
    x, y, z = p
    rho = mp.sqrt(x * x + y * y)
    a, h, br = (mp.mpf(float(v)) for v in (a, h, br))
    gamma = (a - rho) / (a + rho)
    sr = sz = 0
    for zz, sign in ((z + h, 1), (z - h, -1)):
        q2 = zz * zz + (a + rho) ** 2
        kc2 = (zz * zz + (a - rho) ** 2) / q2
        q = mp.sqrt(q2)
        k = mp.elliprf(0, kc2, 1)
        c_rho = k - mp.mpf(2) / 3 * mp.elliprd(0, kc2, 1)
        c_z = k + gamma * (1 - gamma) / 3 * mp.elliprj(0, kc2, 1, gamma * gamma) if gamma != 0 else k
        sr += sign * a / q * c_rho
        sz += sign * zz / q * c_z
    b_rho, b_z = br / mp.pi * sr, br / mp.pi * a / (a + rho) * sz
    if rho == 0:
        return [mp.mpf(0), mp.mpf(0), b_z]
    return [b_rho * x / rho, b_rho * y / rho, b_z]


def inside(p, a, h):
    return math.hypot(p[0], p[1]) < a and abs(p[2]) < h


def rewrite_h(p, a, h, br, mp_inside):
    b = rewrite_b_mp(p, a, h, br)
    hv = [v / MU0 for v in b]
    if mp_inside:
        hv[2] -= mp.mpf(float(br)) / MU0
    return hv


def axis_f(a, h, br):
    a, h, br = (mp.mpf(float(v)) for v in (a, h, br))
    return lambda t: br / 2 * ((t + h) / mp.sqrt((t + h) ** 2 + a ** 2) - (t - h) / mp.sqrt((t - h) ** 2 + a ** 2))


def norm(v):
    return mp.sqrt(sum(c * c for c in v))


def call(x, case, br):
    return pm.cylinder(x, radius=case["radius"], length=2 * case["half_length"], position=(0, 0, 0),
                       remanent_flux_density=(0, 0, br))


# ---- M1, M2 -----------------------------------------------------------------------------------------------------------

def test_m1_axis_against_the_textbook_formula():
    d = data()
    br = d["remanent_flux_density"]
    worst = dict(bz=0.0, bxy=0.0, hz=0.0)
    for case in d["cases"]:
        a, h = case["radius"], case["half_length"]
        x = np.array(case["points"]["axis"])
        r = call(x, case, br)
        f = axis_f(a, h, br)
        for p, b, hv in zip(x, r.magnetic_flux_density, r.magnetic_field):
            exact = f(mp.mpf(float(p[2])))
            worst["bz"] = max(worst["bz"], float(abs(b[2] - exact) / max(abs(exact), 1e-6 * br)))
            worst["bxy"] = max(worst["bxy"], float(math.hypot(b[0], b[1]) / br))
            h_exact = (exact - (br if inside(p, a, h) else 0)) / MU0
            worst["hz"] = max(worst["hz"], float(abs(hv[2] - h_exact) / max(abs(h_exact), 1e-6 * br / MU0)))
    print("M1", worst)
    assert max(worst.values()) <= 1e-13, worst


def test_m2_small_rho_against_the_axis_series():
    d = data()
    br = d["remanent_flux_density"]
    worst = dict(bz=0.0, brho=0.0, brho_midplane=0.0)
    count = 0
    for case in d["cases"]:
        a, h = case["radius"], case["half_length"]
        pts = [p for p in case["points"]["small_rho"] if math.hypot(p[0], p[1]) <= 1e-3 * a]
        r = call(np.array(pts), case, br)
        f = axis_f(a, h, br)
        for p, b in zip(pts, r.magnetic_flux_density):
            z = mp.mpf(float(p[2]))
            rho = math.hypot(p[0], p[1])
            f0, d1, d2, d3 = (mp.diff(f, z, n) for n in range(4))
            s_z = f0 - mp.mpf(rho) ** 2 / 4 * d2
            s_rho = -mp.mpf(rho) / 2 * d1 + mp.mpf(rho) ** 3 / 16 * d3
            b_rho = (b[0] * p[0] + b[1] * p[1]) / rho
            worst["bz"] = max(worst["bz"], float(abs(b[2] - s_z) / max(abs(s_z), 1e-6 * br)))
            if p[2] == 0.0:                             # mid-plane: the series is exactly 0 (revision before results)
                worst["brho_midplane"] = max(worst["brho_midplane"], float(abs(b_rho) / br))
                count += 1
            else:
                worst["brho"] = max(worst["brho"], float(abs(b_rho - s_rho) / abs(s_rho)))
    print("M2", worst, "mid-plane points", count)
    assert count == 30
    assert worst["bz"] <= 1e-13 and worst["brho"] <= 1e-12 and worst["brho_midplane"] <= 1e-18, worst


# ---- M3 ---------------------------------------------------------------------------------------------------------------

def coulomb_h(p, a, h, br, n, dps=30):
    with mp.workdps(dps):
        a, h, sigma = mp.mpf(a), mp.mpf(h), mp.mpf(br) / MU0
        x, y, z = (mp.mpf(float(v)) for v in p)
        rs = mp.linspace(0, a, n + 1)
        ps = mp.linspace(-mp.pi, mp.pi, n + 1)
        out = [mp.mpf(0)] * 3
        for zf, s in ((h, 1), (-h, -1)):
            for comp in range(3):
                def f(r, phi, comp=comp, zf=zf):
                    dx, dy, dz = x - r * mp.cos(phi), y - r * mp.sin(phi), z - zf
                    d3 = (dx * dx + dy * dy + dz * dz) ** mp.mpf(1.5)
                    return (dx, dy, dz)[comp] / d3 * r
                out[comp] += s * sigma / (4 * mp.pi) * mp.quad(f, rs, ps)
        return out


@pytest.mark.slow
def test_m3_against_the_coulomb_integral():
    d = data()
    br = d["remanent_flux_density"]
    case = next(c for c in d["cases"] if c["half_length"] == 0.005)
    a, h = case["radius"], case["half_length"]
    pts = case["points"]["outside"][:25] + case["points"]["inside"][:25]
    r = call(np.array(pts), case, br)
    counts = {"pass": 0, "undecidable": 0, "fail": 0}
    worst = 0.0
    for p, hv in zip(pts, r.magnetic_field):
        coarse, fine = coulomb_h(p, a, h, br, 8), coulomb_h(p, a, h, br, 16)
        floor = float(norm([u - v for u, v in zip(coarse, fine)]) / norm(fine))
        err = float(norm([mp.mpf(float(u)) - v for u, v in zip(hv, fine)]) / norm(fine))
        if floor > 1e-13:
            counts["undecidable"] += 1
            continue
        worst = max(worst, err)
        counts["pass" if err <= 1e-12 else "fail"] += 1
    print("M3", counts, worst)
    decidable = counts["pass"] + counts["fail"]
    assert decidable >= 40, ("M3 undecidable as a whole", counts)
    assert counts["fail"] == 0 and counts["undecidable"] == 0, (counts, worst)


# ---- M4 ---------------------------------------------------------------------------------------------------------------

def jacobian(field, p, step):
    jac = []
    for e in range(3):
        def g(t):
            q = [mp.mpf(float(v)) for v in p]
            q[e] += t
            return field(q)
        f2, f1, m1, m2 = g(2 * step), g(step), g(-step), g(-2 * step)
        jac.append([(-f2[i] + 8 * f1[i] - 8 * m1[i] + m2[i]) / (12 * step) for i in range(3)])
    return jac                                          # jac[e][i] = d field_i / d x_e


def face_points(rng, a, h, L, n):
    out = []
    while len(out) < n:
        if len(out) % 2 == 0:                           # end face
            r, phi = a * math.sqrt(rng.random()), rng.uniform(-math.pi, math.pi)
            if a - r < 0.05 * L:
                continue
            out.append(([r * math.cos(phi), r * math.sin(phi), rng.choice([-h, h])], "end"))
        else:                                           # side
            phi, z = rng.uniform(-math.pi, math.pi), rng.uniform(-h, h)
            if h - abs(z) < 0.05 * L:
                continue
            out.append(([a * math.cos(phi), a * math.sin(phi), z], "side"))
    return out


def test_m4_differential_identities_and_face_conditions():
    d = data()
    br = d["remanent_flux_density"]
    rng = random.Random(d["seed"] + 4)
    worst = dict(div=0.0, curl=0.0, bn=0.0, hxn=0.0)
    for case in d["cases"]:
        a, h, L = case["radius"], case["half_length"], case["L"]
        step = mp.mpf(1e-8) * mp.mpf(L)
        for p in case["points"]["outside"] + case["points"]["inside"]:
            ins = inside(p, a, h)
            r = mp.mpf(float(np.linalg.norm(p))) or mp.mpf(L)
            jb = jacobian(lambda q: rewrite_b_mp(q, a, h, br), p, step)
            jh = jacobian(lambda q: rewrite_h(q, a, h, br, ins), p, step)
            b = rewrite_b_mp([mp.mpf(float(v)) for v in p], a, h, br)
            hv = rewrite_h([mp.mpf(float(v)) for v in p], a, h, br, ins)
            div = jb[0][0] + jb[1][1] + jb[2][2]
            curl = [jh[1][2] - jh[2][1], jh[2][0] - jh[0][2], jh[0][1] - jh[1][0]]
            worst["div"] = max(worst["div"], float(abs(div) / (norm(b) / r)))
            worst["curl"] = max(worst["curl"], float(norm(curl) / (norm(hv) / r)))
        off = mp.mpf(1e-30) * mp.mpf(L)
        for p, kind in face_points(rng, a, h, L, 100):
            q = [mp.mpf(v) for v in p]
            if kind == "end":
                n = [mp.mpf(0), mp.mpf(0), mp.mpf(1 if p[2] > 0 else -1)]
            else:
                rho = mp.sqrt(q[0] ** 2 + q[1] ** 2)
                n = [q[0] / rho, q[1] / rho, mp.mpf(0)]
            out_p = [q[i] + off * n[i] for i in range(3)]
            in_p = [q[i] - off * n[i] for i in range(3)]
            b_out, b_in = rewrite_b_mp(out_p, a, h, br), rewrite_b_mp(in_p, a, h, br)
            h_out, h_in = rewrite_h(out_p, a, h, br, False), rewrite_h(in_p, a, h, br, True)
            bn = sum((b_out[i] - b_in[i]) * n[i] for i in range(3))
            dh = [h_out[i] - h_in[i] for i in range(3)]
            hxn = [dh[1] * n[2] - dh[2] * n[1], dh[2] * n[0] - dh[0] * n[2], dh[0] * n[1] - dh[1] * n[0]]
            worst["bn"] = max(worst["bn"], float(abs(bn) / norm(b_out)))
            worst["hxn"] = max(worst["hxn"], float(norm(hxn) / norm(h_out)))
    print("M4", worst)
    assert max(worst.values()) <= 1e-12, worst


# ---- M5 ---------------------------------------------------------------------------------------------------------------

def far_errors(a, h, br):
    L = max(2 * a, 2 * h)
    u = np.array([0.6, -0.5, 0.7]) / np.linalg.norm([0.6, -0.5, 0.7])
    m = [mp.mpf(0), mp.mpf(0), mp.mpf(br) / MU0 * mp.pi * mp.mpf(a) ** 2 * 2 * mp.mpf(h)]
    errs = []
    for dist in (10, 20, 40):
        p = dist * L * u
        b = pm.cylinder([p], radius=a, length=2 * h, position=(0, 0, 0),
                        remanent_flux_density=(0, 0, br)).magnetic_flux_density[0]
        x = [mp.mpf(float(v)) for v in p]
        r = norm(x)
        mdotx = sum(m[i] * x[i] for i in range(3))
        dip = [MU0 / (4 * mp.pi) * (3 * x[i] * mdotx / r ** 5 - m[i] / r ** 3) for i in range(3)]
        errs.append(float(norm([mp.mpf(float(b[i])) - dip[i] for i in range(3)]) / norm(dip)))
    return errs, [math.log2(errs[0] / errs[1]), math.log2(errs[1] / errs[2])]


def test_m5_far_field_against_the_dipole():
    d = data()
    br = d["remanent_flux_density"]
    orders = []
    for case in d["cases"]:
        errs, o = far_errors(case["radius"], case["half_length"], br)
        print("M5", case["half_length"], errs, o)
        orders.append(o[-1])
    a = d["cases"][0]["radius"]
    errs, o = far_errors(a, math.sqrt(3) / 2 * a, br)
    print("M5 report, length/diameter sqrt(3)/2 (predicted 4):", errs, o)
    assert min(orders) >= 1.9, orders


# ---- M6 ---------------------------------------------------------------------------------------------------------------

def test_m6_against_the_rewrite():
    d = data()
    br = d["remanent_flux_density"]
    worst = {}
    edge = {}
    for case in d["cases"]:
        a, h, L = case["radius"], case["half_length"], case["L"]
        for name, pts in case["points"].items():
            r = call(np.array(pts), case, br)
            for p, b, hv in zip(pts, r.magnetic_flux_density, r.magnetic_field):
                ins = inside(p, a, h)
                q = [mp.mpf(float(v)) for v in p]
                rb, rh = rewrite_b_mp(q, a, h, br), rewrite_h(q, a, h, br, ins)
                eb = float(norm([mp.mpf(float(b[i])) - rb[i] for i in range(3)]) / max(norm(rb), 1e-6 * br))
                eh = float(norm([mp.mpf(float(hv[i])) - rh[i] for i in range(3)]) /
                           max(norm(rh), 1e-6 * br / MU0))
                worst[name] = max(worst.get(name, 0.0), eb, eh)
                if name == "edge":
                    dist = round(math.log10(math.hypot(math.hypot(p[0], p[1]) - a, abs(p[2]) - h) / L))
                    edge[dist] = max(edge.get(dist, 0.0), eb, eh)
    print("M6", worst, "edge by log10(distance/L):", dict(sorted(edge.items())))
    assert max(worst.values()) <= 1e-13, worst


# ---- refusals ---------------------------------------------------------------------------------------------------------

def test_cylinder_refusals():
    base = dict(radius=0.005, length=0.01, position=(0, 0, 0), remanent_flux_density=(0, 0, 1.2))
    with pytest.raises(ValueError, match="radius"):
        pm.cylinder([[1, 0, 0]], **{**base, "radius": 0.0})
    with pytest.raises(ValueError, match="length"):
        pm.cylinder([[1, 0, 0]], **{**base, "length": -1.0})
    with pytest.raises(ValueError, match="finite"):
        pm.cylinder([[1, 0, 0]], **{**base, "remanent_flux_density": (0, 0, np.nan)})
    with pytest.raises(TypeError, match="SI numbers only"):
        pm.cylinder([[1, 0, 0]], **{**base, "radius": "5 mm"})
    with pytest.raises(ValueError, match="mu_rec != 1"):
        pm.cylinder([[1, 0, 0]], **base, recoil_relative_permeability=1.05)
    with pytest.raises(ValueError, match="along the cylinder's axis"):
        pm.cylinder([[1, 0, 0]], **{**base, "remanent_flux_density": (0.1, 0, 1.2)})
    for p in ([0.005, 0.0, 0.0], [0.0, 0.0, 0.005], [0.005, 0.0, 0.005], [0.003, 0.0, -0.005]):  # side, end, edge
        with pytest.raises(ValueError, match="surface"):
            pm.cylinder([p], **base)
