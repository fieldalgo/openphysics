# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored magpylib reference of the axially magnetised cylinder fields.

magpylib's closed-form Cylinder (magpylib.magnet.Cylinder) evaluated at a fixed point set, held here as plain
numbers: this script imports only magpylib, NumPy and SciPy (no openphysics package), so the reference stays
independent. Three cylinders of radius a = 5 mm and half-lengths h = 1, 5 and 20 mm, centred at the origin with
the axis along z, polarisation (0, 0, 1.2 T). The points follow a fixed rule (seed 20261208), rebuilt here and
identified by the SHA-256 of their JSON text: per cylinder, with L = max(2a, 2h),
  - outside: 100 points at least 0.05 L from the surface and within 10 L of the centre (judged)
  - inside: 50 points at least 0.05 L from the surface (judged)
  - axis: points on the axis, z in [-5 L, 5 L] in 40 steps, at least 1e-3 L off the end planes (judged)
  - small rho: rho = 10^-k a, k = 3..12, at five heights (reported only)
  - edge: 80 points around both edge circles at distance 10^-k L, k = 2..6, outside the magnet (reported only)
Round-off floor: a translation and the 7 non-identity proper rotations of the cube group that map the axis to
+-z, each moving the points, the magnet position and the polarisation together and rotating the fields back;
the maximum relative change of B and of H over the judged points is stored with the values.

Install the pinned environment beside this file into its own virtual environment, then run from this directory:

    python -m pip install --require-hashes --only-binary :all: -r requirements.txt
    python generate_cylinder_fields.py OUTPUT.json [--product-commit SHA]

The output is a complete openphysics.reference-values/1 record. Nothing is written into the repository unless
OUTPUT.json is the record's path there.
"""
import argparse
import datetime
import hashlib
import json
import math
import platform
import random
import sys
from pathlib import Path

import magpylib as magpy
import numpy as np
import scipy

SCHEMA = "openphysics.reference-values/1"
CONSUMER = "tests/refsol/test_reference_magpylib_cylinder.py"
POINTS_SHA256 = "850f81f972ea23f564048eb40502b7d9d3970ba0401e6b499a8ab76026cd7dad"
SEED, RADIUS, HALF, B_R = 20261208, 0.005, (0.001, 0.005, 0.02), 1.2
SETS = ("outside", "inside", "axis", "small_rho", "edge")
JUDGED = ("outside", "inside", "axis")


def points_text():
    """The point rule; returns the JSON text whose SHA-256 identifies the inputs."""
    rng = random.Random(SEED)
    a = RADIUS

    def surface_distance(rho, z, h):
        dr, dz = rho - a, abs(z) - h
        if dr < 0 and dz < 0:
            return -max(dr, dz)
        return math.hypot(max(dr, 0.0), max(dz, 0.0))

    def xyz(rho, z):
        phi = rng.uniform(-math.pi, math.pi)
        return [rho * math.cos(phi), rho * math.sin(phi), z]

    cases = []
    for h in HALF:
        L = max(2 * a, 2 * h)
        sets = {"outside": [], "inside": [], "axis": [], "small_rho": [], "edge": []}
        while len(sets["outside"]) < 100:
            p = [rng.uniform(-10 * L, 10 * L) for _ in range(3)]
            rho, z = math.hypot(p[0], p[1]), p[2]
            inside = rho < a and abs(z) < h
            if not inside and math.dist(p, [0, 0, 0]) <= 10 * L and surface_distance(rho, z, h) >= 0.05 * L:
                sets["outside"].append(p)
        while len(sets["inside"]) < 50:
            rho, z = a * math.sqrt(rng.random()), rng.uniform(-h, h)
            if surface_distance(rho, z, h) >= 0.05 * L:
                sets["inside"].append(xyz(rho, z))
        for i in range(41):
            z = -5 * L + i * 10 * L / 40
            if abs(abs(z) - h) >= 1e-3 * L:
                sets["axis"].append([0.0, 0.0, z])
        for k in range(3, 13):
            for z in (-3 * h - L, -0.5 * h, 0.0, 0.7 * h, 2 * h + L):
                sets["small_rho"].append(xyz(a * 10.0 ** -k, z))
        for zs in (h, -h):
            for k in range(2, 7):
                d = L * 10.0 ** -k
                for j in range(8):
                    t = math.radians(-80 + j * 250 / 7)
                    rho, z = a + d * math.cos(t), zs + math.copysign(d * math.sin(t), zs)
                    sets["edge"].append(xyz(rho, z))
        cases.append({"radius": a, "half_length": h, "L": L, "points": sets})
    out = {"seed": SEED, "remanent_flux_density": B_R, "axis": "z, magnetization along +z, centre at the origin",
           "cases": cases}
    return json.dumps(out, indent=1, sort_keys=True) + "\n"


def rotations():
    mats = {"z90": [[0, -1, 0], [1, 0, 0], [0, 0, 1]], "z180": [[-1, 0, 0], [0, -1, 0], [0, 0, 1]],
            "z270": [[0, 1, 0], [-1, 0, 0], [0, 0, 1]], "x180": [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
            "y180": [[-1, 0, 0], [0, 1, 0], [0, 0, -1]], "xy180": [[0, 1, 0], [1, 0, 0], [0, 0, -1]],
            "x-y180": [[0, -1, 0], [-1, 0, 0], [0, 0, -1]]}
    return {k: np.array(v, dtype=float) for k, v in mats.items()}


def fields(h, P, R=None, t=None):
    Rm = np.eye(3) if R is None else R
    tv = np.zeros(3) if t is None else t
    pol = Rm @ np.array([0.0, 0.0, B_R])
    mag = magpy.magnet.Cylinder(dimension=(2 * RADIUS, 2 * h), polarization=tuple(pol), position=tuple(tv))
    Pv = P @ Rm.T + tv
    return np.atleast_2d(mag.getB(Pv)) @ Rm, np.atleast_2d(mag.getH(Pv)) @ Rm


def digest(arrays):
    hsh = hashlib.sha256()
    for name, a in sorted(arrays.items()):
        a = np.asarray(a)
        for part in (name, a.dtype.str, repr(a.shape)):
            hsh.update(part.encode() + b"\0")
        hsh.update(a.tobytes(order="C"))
    return hsh.hexdigest()


def canonical(v):
    return json.dumps(v, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def build(product_commit):
    text = points_text()
    assert hashlib.sha256(text.encode()).hexdigest() == POINTS_SHA256, "point rule changed"
    data = json.loads(text)
    arrays, specs, counts = {}, [], {}
    floors = {"B": 0.0, "H": 0.0}

    def add(name, unit, a):
        a = np.ascontiguousarray(np.asarray(a, dtype="<f8"))
        assert np.all(np.isfinite(a)), name
        arrays[name] = a
        specs.append({"name": name, "unit": unit, "dtype": "<f8", "shape": list(a.shape), "data": a.tolist()})

    for i, c in enumerate(data["cases"]):
        h = c["half_length"]
        P = np.array([p for s in SETS for p in c["points"][s]], dtype=float)
        set_id = np.array([k for k, s in enumerate(SETS) for _ in c["points"][s]], dtype=float)
        judged = np.isin(set_id, [SETS.index(s) for s in JUDGED]).astype(float)
        # one magpylib call per point set: magpylib's vectorised evaluation can differ in the last bit with the
        # batch it is given, so the batches are fixed here (one per set, in set order)
        parts = [fields(h, np.array(c["points"][s], dtype=float)) for s in SETS]
        B = np.vstack([b for b, _ in parts])
        H = np.vstack([q for _, q in parts])
        Pj = P[judged == 1]
        B0, H0 = fields(h, Pj)
        variants = [(None, np.array([0.37, -0.21, 0.53]) * c["L"])] + [(R, None) for R in rotations().values()]
        for R, t in variants:
            Bv, Hv = fields(h, Pj, R, t)
            floors["B"] = max(floors["B"], float(np.max(np.linalg.norm(Bv - B0, axis=1) / np.linalg.norm(B0, axis=1))))
            floors["H"] = max(floors["H"], float(np.max(np.linalg.norm(Hv - H0, axis=1) / np.linalg.norm(H0, axis=1))))
        add(f"cylinder{i}_radius", "m", [RADIUS])
        add(f"cylinder{i}_half_length", "m", [h])
        add(f"cylinder{i}_remanent_flux_density", "T", [0.0, 0.0, B_R])
        add(f"cylinder{i}_points", "m", P)
        add(f"cylinder{i}_set", "1", set_id)
        add(f"cylinder{i}_judged", "1", judged)
        add(f"cylinder{i}_B", "T", B)
        add(f"cylinder{i}_H", "A/m", H)
        counts[f"cylinder{i}"] = {s: len(c["points"][s]) for s in SETS}
    add("floor_B_H_max_relative", "1", [floors["B"], floors["H"]])
    inputs = {
        "case": "Axially magnetised cylinders, pointwise B and H from an independent closed form",
        "cylinders": 3, "radius_m": RADIUS, "half_lengths_m": list(HALF), "remanent_flux_density_T": B_R,
        "convention": "cylinder centred at the origin, axis along z, polarisation (0, 0, B_r), recoil relative permeability 1",
        "points_rule": "random.Random(20261208), per cylinder L = max(2a, 2h): outside 100, inside 50, axis (41 or 39), small rho 50, edge 80; rebuilt by the generator",
        "points_text_sha256": POINTS_SHA256,
        "set_codes": {str(k): s for k, s in enumerate(SETS)},
        "judged": "1 for the outside, inside and axis points; small rho and edge points are report-only",
        "counts": counts, "mu0": "scipy.constants.mu_0",
    }
    vsha = digest(arrays)
    gen = Path(__file__).resolve()
    gen_sha = hashlib.sha256(gen.read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")).hexdigest()
    return {
        "schema": SCHEMA, "case": "magpylib_cylinder_fields",
        "physics": "magnetostatics of axially magnetised cylinders: B (T) and H (A/m) at points inside, outside and on the axis",
        "comparison": "different-discretization",
        "role": "report-only code-to-code value from an independent closed-form implementation; the judged-point comparison is asserted by the consumer with threshold max(1e-12, 10 x (floor_magpylib + floor_refsol)) per field",
        "references": [{
            "tool": "magpylib", "version": magpy.__version__, "build": f"PyPI wheel magpylib-{magpy.__version__} (pure Python)",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/magpylib/magpylib",
            "install": {"kind": "pip", "command": "python -m pip install --require-hashes --only-binary :all: -r requirements.txt",
                        "lock": "tests/refsol/reference_values/magpylib/requirements.txt"},
            "settings": {"object": "magpylib.magnet.Cylinder(dimension=(2a, 2h), polarization=(0, 0, B_r), position=centre)",
                         "fields": "getB (T), getH (A/m); magpylib takes mu0 from scipy.constants.mu_0",
                         "floor": "translation and the 7 non-identity proper cube rotations mapping the axis to +-z, fields rotated back; max relative change over judged points"},
            "discretization": {"kind": "closed-form field of a homogeneously polarised cylinder (no mesh)"},
            "arrays": ["cylinder*", "floor_B_H_max_relative"],
            "execution": "separate-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "points generated by the generator from the stated rule; no openphysics code imported"},
        }],
        "generator": {"path": "tests/refsol/reference_values/magpylib/generate_cylinder_fields.py", "sha256": gen_sha,
                      "command": "python generate_cylinder_fields.py OUTPUT.json --product-commit SHA",
                      "product_commit": product_commit, "clean": True},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64", "backend/device": f"cpu, SciPy {scipy.__version__}"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": None, "peak_rss_mb": None, "threads": None,
                 "not_measured": ["compile time", "compute time", "wall time", "peak memory", "BLAS thread count"]},
        "inputs": inputs,
        "matched": ["radius, half-length, centre and remanence conventions of the product's cylinder field", "the shared point rule (SHA-256 of its JSON text)"],
        "not_matched": ["closed-form implementation (magpylib against the product's)"],
        "reference_self_check": [f"round-off floor over 8 variants on the judged points: B {floors['B']:.3e}, H {floors['H']:.3e} relative at most"],
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows", "magpylib force and torque (not compared)"],
        "values": specs, "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "no compile step; source: generator output",
                         "cost.compute_s": "not timed; source: generator output",
                         "cost.wall_time_s": "not timed; source: generator output",
                         "cost.peak_rss_mb": "not measured; source: generator output",
                         "cost.threads": "BLAS threads left at the default and not logged; source: generator output"},
        "regeneration": [],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("output")
    ap.add_argument("--product-commit", default="unknown")
    args = ap.parse_args(argv)
    record = build(args.product_commit)
    Path(args.output).write_text(json.dumps(record, indent=1, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
