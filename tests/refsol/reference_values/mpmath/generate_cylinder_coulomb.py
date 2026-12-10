# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored mpmath reference of the face-charge Coulomb integral for an axially magnetized cylinder.

The field H of a uniformly magnetized cylinder (radius a = 5 mm, half-length h = 5 mm, B_r = 1.2 T along +z,
centred at the origin) is the Coulomb field of the surface charges +-B_r/mu0 on its two end discs. This script
integrates that field directly (no closed form) at 50 points and stores the result with its error estimates. It
uses only mpmath and the standard library (no openphysics package, NumPy or SciPy), so the reference is
independent of the product's closed form; mu0 is the value the product takes from SciPy (written below).

Points: random.Random(20261209), L = max(2a, 2h) = 10 mm; 25 outside (|p| <= 10 L, at least 0.05 L from the
surface), then 25 inside (at least 0.05 L from the surface), then one spare outside and one spare inside point
(not stored); the point text is identified by its SHA-256.
Per point, G(n, dps) is Gauss-Legendre with 48 points per direction on each of n x n panels in (r, phi) per end
disc, at dps decimal digits:
  Q8 = G(8, 30), Q16 = G(16, 30), R = G(16, 50) (stored, rounded to binary64);
  method error estimate |Q8 - Q16| / |Q16|; rounding estimate |Q16 - R| / |R|;
  at points 0, 13, 27 and 49 also C = tanh-sinh quadrature (mpmath.quad) on 8 x 8 panels at 30 digits, an
  independent rule, and the cross difference |C - R| / |R|.

Install the pinned mpmath into its own environment, then run (about 25 minutes with 4 processes):

    python -m pip install --no-deps --require-hashes -r tests/galerkin/reference_values/mpmath/requirements.txt
    python tests/refsol/reference_values/mpmath/generate_cylinder_coulomb.py OUTPUT.json --processes 4

The output is a complete openphysics.reference-values/1 record.
"""
import argparse
import datetime
import hashlib
import json
import math
import multiprocessing
import platform
import random
import resource
import struct
import sys
import time
from pathlib import Path

import mpmath as mp

SCHEMA = "openphysics.reference-values/1"
CONSUMER = "tests/refsol/test_reference_mpmath_cylinder_coulomb.py"
SEED = 20261209
A, H, B_R = 0.005, 0.005, 1.2
MU0 = 1.25663706127e-06          # scipy.constants.mu_0 (SciPy 1.18.1, CODATA 2022), the product's value
POINTS_SHA256 = "6f350219cc6c51bb65bcfbd68d506f9fdf188492a5bd75850d575dbbdaff9c14"
CROSS = (0, 13, 27, 49)


def points_text():
    L = max(2 * A, 2 * H)
    rng = random.Random(SEED)

    def surface_distance(rho, z):
        dr, dz = rho - A, abs(z) - H
        if dr < 0 and dz < 0:
            return -max(dr, dz)
        return math.hypot(max(dr, 0.0), max(dz, 0.0))

    def outside():
        while True:
            p = [rng.uniform(-10 * L, 10 * L) for _ in range(3)]
            rho, z = math.hypot(p[0], p[1]), p[2]
            if not (rho < A and abs(z) < H) and math.dist(p, [0, 0, 0]) <= 10 * L and \
                    surface_distance(rho, z) >= 0.05 * L:
                return p

    def inside():
        while True:
            rho, z = A * math.sqrt(rng.random()), rng.uniform(-H, H)
            if surface_distance(rho, z) >= 0.05 * L:
                phi = rng.uniform(-math.pi, math.pi)
                return [rho * math.cos(phi), rho * math.sin(phi), z]

    out_pts = [outside() for _ in range(25)]
    in_pts = [inside() for _ in range(25)]
    trial = {"outside": outside(), "inside": inside()}
    data = {"seed": SEED, "radius": A, "half_length": H, "L": L, "remanent_flux_density": B_R,
            "points": out_pts + in_pts, "trial": trial,
            "note": "indices 0-24 outside, 25-49 inside; trial points are never judged"}
    return json.dumps(data, indent=1, sort_keys=True) + "\n"


def disc_nodes(a, n):
    gl = mp.calculus.quadrature.GaussLegendre(mp.mp)
    base = gl.calc_nodes(5, mp.mp.prec)
    assert len(base) == 48
    rs = mp.linspace(0, a, n + 1)
    ps = mp.linspace(-mp.pi, mp.pi, n + 1)
    nodes = []
    for i in range(n):
        for j in range(n):
            hr, cr = (rs[i + 1] - rs[i]) / 2, (rs[i + 1] + rs[i]) / 2
            hp, cp = (ps[j + 1] - ps[j]) / 2, (ps[j + 1] + ps[j]) / 2
            for xr, wr in base:
                r = cr + hr * xr
                for xp, wp in base:
                    phi = cp + hp * xp
                    nodes.append((r * mp.cos(phi), r * mp.sin(phi), wr * wp * hr * hp * r))
    return nodes


def gl_h(p, h, sigma, nodes):
    x, y, z = (mp.mpf(float(v)) for v in p)
    out = [mp.mpf(0)] * 3
    for zf, s in ((h, 1), (-h, -1)):
        dz = z - zf
        acc = [mp.mpf(0)] * 3
        for xn, yn, w in nodes:
            dx, dy = x - xn, y - yn
            d2 = dx * dx + dy * dy + dz * dz
            f = w / (d2 * mp.sqrt(d2))
            acc[0] += dx * f
            acc[1] += dy * f
            acc[2] += dz * f
        out = [out[c] + s * sigma / (4 * mp.pi) * acc[c] for c in range(3)]
    return out


def tanh_sinh_h(p, n, dps=30):
    with mp.workdps(dps):
        a, h, sigma = mp.mpf(A), mp.mpf(H), mp.mpf(B_R) / mp.mpf(MU0)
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


_NODES = {}


def _init():
    for n, dps in ((8, 30), (16, 30), (16, 50)):
        with mp.workdps(dps):
            _NODES[(n, dps)] = disc_nodes(mp.mpf(A), n)


def _g(p, n, dps):
    with mp.workdps(dps):
        return gl_h(p, mp.mpf(H), mp.mpf(B_R) / mp.mpf(MU0), _NODES[(n, dps)])


def _rel(u, v):
    with mp.workdps(60):
        return mp.sqrt(sum((mp.mpf(a) - mp.mpf(b)) ** 2 for a, b in zip(u, v))) / mp.sqrt(sum(mp.mpf(b) ** 2 for b in v))


def point(args):
    i, p = args
    q8, q16, r = _g(p, 8, 30), _g(p, 16, 30), _g(p, 16, 50)
    row = {"index": i, "Q8": [mp.nstr(c, 30) for c in q8], "Q16": [mp.nstr(c, 30) for c in q16],
           "R": [mp.nstr(c, 50) for c in r]}
    if i in CROSS:
        row["C"] = [mp.nstr(c, 30) for c in tanh_sinh_h(p, 8)]
    return row


def digest(arrays):
    hsh = hashlib.sha256()
    for name, (shape, flat) in sorted(arrays.items()):
        for part in (name, "<f8", repr(tuple(shape))):
            hsh.update(part.encode() + b"\0")
        hsh.update(struct.pack("<%dd" % len(flat), *flat))
    return hsh.hexdigest()


def canonical(v):
    return json.dumps(v, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def build(processes, product_commit):
    text = points_text()
    assert hashlib.sha256(text.encode()).hexdigest() == POINTS_SHA256, "point rule changed"
    pts = json.loads(text)["points"]
    t0 = time.time()
    with multiprocessing.Pool(processes, initializer=_init) as pool:
        rows = sorted(pool.map(point, list(enumerate(pts)), chunksize=1), key=lambda r: r["index"])
    compute_s = time.time() - t0
    peak = max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    eps = [float(_rel(r["Q8"], r["Q16"])) for r in rows]
    rho = [float(_rel(r["Q16"], r["R"])) for r in rows]
    cross = [float(_rel(rows[i]["C"], rows[i]["R"])) for i in CROSS]
    arrays, specs = {}, []

    def add(name, unit, shape, flat):
        flat = [float(v) for v in flat]
        assert all(math.isfinite(v) for v in flat), name
        arrays[name] = (shape, flat)
        data = flat if len(shape) == 1 else [flat[k * shape[1]:(k + 1) * shape[1]] for k in range(shape[0])]
        specs.append({"name": name, "unit": unit, "dtype": "<f8", "shape": list(shape), "data": data})

    add("coulomb_radius", "m", [1], [A])
    add("coulomb_half_length", "m", [1], [H])
    add("coulomb_remanent_flux_density", "T", [3], [0.0, 0.0, B_R])
    add("coulomb_mu0", "H/m", [1], [MU0])
    add("coulomb_points", "m", [50, 3], [v for p in pts for v in p])
    add("coulomb_H", "A/m", [50, 3], [float(mp.mpf(c)) for r in rows for c in r["R"]])
    add("coulomb_method_error", "1", [50], eps)
    add("coulomb_rounding_error", "1", [50], rho)
    add("coulomb_cross_index", "1", [4], list(CROSS))
    add("coulomb_cross_difference", "1", [4], cross)
    inputs = {
        "case": "Axially magnetized cylinder, H from the face-charge Coulomb integral over the end discs",
        "radius_m": A, "half_length_m": H, "remanent_flux_density_T": B_R, "mu0_H_per_m": MU0,
        "convention": "cylinder centred at the origin, axis along z, magnetization (0, 0, B_r/mu0), recoil relative permeability 1",
        "points_rule": "random.Random(20261209), L = 10 mm: 25 outside then 25 inside, then two spare points not stored; rebuilt by the generator",
        "points_text_sha256": POINTS_SHA256,
        "quadrature": "Gauss-Legendre, 48 points per direction per panel; Q8 = 8 x 8 panels at 30 digits, Q16 = 16 x 16 at 30, stored H = 16 x 16 at 50 digits",
        "cross_check": "tanh-sinh mpmath.quad on 8 x 8 panels at 30 digits at points 0, 13, 27, 49",
        "decidable": "method error + rounding error <= 1e-13",
    }
    vsha = digest(arrays)
    gen = Path(__file__).resolve()
    gen_sha = hashlib.sha256(gen.read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")).hexdigest()
    worst_u = max(e + r for e, r in zip(eps, rho))
    return rows, {
        "schema": SCHEMA, "case": "mpmath_cylinder_coulomb_fields",
        "physics": "magnetostatics of an axially magnetized cylinder: H (A/m) at points inside and outside from the Coulomb integral of the end-face charges",
        "comparison": "different-discretization",
        "role": "independent quadrature of the defining integral; the consumer asserts the reference conditions (every point decidable, cross difference <= 1e-14) before it evaluates the product, then |H - H_ref|/|H_ref| <= 1e-12",
        "references": [{
            "tool": "mpmath", "version": mp.__version__,
            "build": "unmodified pure-Python wheel sha256:a0b2b9fe80bbcd81a6647ff13108738cfb482d481d826cc0e02f5b35e5c88d2c",
            "modified": {"value": False, "description": "Unmodified published mpmath wheel; no third-party source copied into the product."},
            "license": "BSD-3-Clause", "source": f"https://github.com/mpmath/mpmath/tree/{mp.__version__}",
            "install": {"kind": "hash-verified local wheel in a separate isolated environment",
                        "command": "python -m pip install --no-deps --require-hashes -r tests/galerkin/reference_values/mpmath/requirements.txt",
                        "lock": "tests/galerkin/reference_values/mpmath/requirements.txt"},
            "settings": {"decimal_precisions": [30, 50], "input_conversion": "binary64 inputs converted exactly to multiprecision",
                         "backend": "python"},
            "discretization": {"kind": "Gauss-Legendre on n x n (r, phi) panels per end disc, 48 points per direction",
                               "panels": [8, 16], "decimal_precisions": [30, 50],
                               "cross_check": "tanh-sinh on 8 x 8 panels at 30 digits, 4 points"},
            "arrays": ["coulomb_*"],
            "execution": "separate-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "shared_math": "the face-charge Coulomb integral that defines the field; no product code, closed form or quadrature"},
        }],
        "generator": {"path": "tests/refsol/reference_values/mpmath/generate_cylinder_coulomb.py", "sha256": gen_sha,
                      "command": "python tests/refsol/reference_values/mpmath/generate_cylinder_coulomb.py OUTPUT.json --processes 4",
                      "product_commit": product_commit, "clean": False},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": None, "os": platform.system(), "cpu": platform.machine(),
                        "dtype": "mpmath 30/50 decimal digits; stored little-endian binary64",
                        "backend/device": "Python multiprecision on CPU"},
        "cost": {"compile_s": None, "compute_s": compute_s, "wall_time_s": None, "peak_rss_mb": peak / 1024,
                 "threads": 1, "not_measured": ["compile time", "end-to-end wall time"]},
        "inputs": inputs,
        "matched": ["radius, half-length, centre, remanence and mu0 conventions of the product's cylinder field"],
        "not_matched": ["closed form (the product's elliptic-integral form against direct quadrature of the defining integral)"],
        "reference_self_check": [
            f"method error + rounding error at most {worst_u:.3e} over the 50 points (decidable when <= 1e-13)",
            f"cross difference against tanh-sinh at points 0, 13, 27, 49 at most {max(cross):.3e} (<= 1e-14)"],
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows", "B (H only; B = mu0 (H + M) adds no independent check)"],
        "values": specs, "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"environment.numpy": "pure-mpmath generator; NumPy is not imported",
                         "cost.compile_s": "no compile step; source: generator output",
                         "cost.wall_time_s": "not timed end to end; source: generator output"},
        "regeneration": [],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("output")
    ap.add_argument("--processes", type=int, default=4)
    ap.add_argument("--product-commit", default="unknown")
    ap.add_argument("--rows", help="also write the per-point multiprecision rows (JSON lines) here")
    args = ap.parse_args(argv)
    rows, record = build(args.processes, args.product_commit)
    if args.rows:
        Path(args.rows).write_text("".join(json.dumps(r) + "\n" for r in rows), encoding="utf-8")
    Path(args.output).write_text(json.dumps(record, indent=1, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
