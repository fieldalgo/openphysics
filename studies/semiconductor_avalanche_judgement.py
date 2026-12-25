# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered impact-ionisation runs of galerkin.semiconductor too long for the tests, at their registered
sizes: A1 and A4 on three levels, A2, the held-out graded junction, the contact-edge check, the predictions P3 and P4,
amendment 3's M1/M4 at three gates, M3 on the transistor, M6 on the finest level, M5 with 2.5 nm cells, the sharp-corner check's K1 and K1b, the
held-out annulus and the square corner R4. Each case writes its record (its numbers, the UTC date and the commit) to
``tests/galerkin/data/semiconductor_avalanche_records.json``; the tests run one case per gate against
these records and check the registered gates on them.

    python studies/semiconductor_avalanche_judgement.py CASE [CASE ...]   # from the repository root
    python studies/semiconductor_avalanche_judgement.py --list

Cases and their times on one core (2026-12-25): a1 (10 min), a2 (after a1), graded (7 min), contact (2 min), p3
(5 min), p4 (4 min), m1 (9 min), m3 (8 min), m6 (13 min), m5 (7 min), annulus-40 (20 min), annulus-20 (110 min),
r4-40 (11 min), r4-20 (39 min), r4-10 (about 3 h).
"""
import datetime
import json
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "tests" / "galerkin"), str(ROOT / "tests" / "simcase"), str(ROOT / "tests" / "_support")]
import semiconductor_avalanche_cases as R  # noqa: E402
import test_semiconductor_avalanche as T  # noqa: E402

RECORDS = T.RECORDS


def commit():
    try:
        return subprocess.run(["git", "rev-parse", "--short=12", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                              check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


ENGINE_FILES = ("packages/galerkin/src/galerkin/_drift_diffusion.py", "packages/galerkin/src/galerkin/semiconductor.py")


def engine():
    """sha256 of the engine's two files (a record is stale once they differ)."""
    import hashlib
    return {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in ENGINE_FILES}


def store(case, values):
    """Write a case's record under a lock (several cases may run at once, one process each)."""
    import fcntl
    import tempfile
    RECORDS.parent.mkdir(parents=True, exist_ok=True)
    with open(Path(tempfile.gettempdir()) / "semiconductor_avalanche_records.lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        records = json.loads(RECORDS.read_text(encoding="utf-8")) if RECORDS.is_file() else {}
        records[case] = {**values, "date": datetime.datetime.now(datetime.timezone.utc).date().isoformat(),
                         "commit": commit(), "engine": engine()}
        RECORDS.write_text(json.dumps(dict(sorted(records.items())), indent=1) + "\n", encoding="utf-8")
    print(case, json.dumps(values)[:400], flush=True)


def a1():
    for level in T.LEVELS:
        case = T.a1_case(level)
        store(f"a1 level {level}", {"values": case["M"], **{k: v for k, v in case.items() if k != "M"}})
    a2 = T.a2_case()
    store("a2", {"values": [a2["V_BR"], a2["relative"], a2["reference_line"]]})


def graded():
    for level in T.LEVELS:
        case = T.graded_case(level)
        store(f"graded level {level}", {"values": case["M"], "V_BR": case["V_BR"]})


def contact():
    store("contact", T.contact_case())


def p3():
    store("p3", T.p3_case())


def p4():
    store("p4", T.p4_case())


def m1():
    for gate in (1.0, 2.0, 3.0):
        store(f"m1 gate {gate:g} V", T.m1_case(gate))


def m3():
    store("m3 transistor", {"blocks": T.m3_case()})


def m6():
    store(f"m6 level {T.LEVELS[-1]}", T.m6_case(T.LEVELS[-1]))


def k1():
    import test_semiconductor2d as S
    store("k1 corner 40 nm", S.k1_case())


def k1b():
    import test_semiconductor2d as S
    store("k1b corner 10 nm", S.k1b_case())


def m5():
    import test_semiconductor2d as S
    same, ratio = S.m5_case("2.5e-09 m")
    store("m5 2.5 nm", {"same_bits": bool(same), "ratio": ratio})


ANNULUS_TARGETS = {2: -31.1562, 5: -34.6531, 10: -35.5865, 20: -36.0230}
ANNULUS_V_BR = -36.4420


def annulus(h):
    """The held-out quarter annulus (amendment 2): unstructured Delaunay mesh, graded radial p+ (r_j 1 um), M at the
    reference's M 2, 5, 10, 20 biases and V_BR from the 1/M line at 5, 10, 20 against the cylindrical root."""
    from galerkin.semiconductor import solve_drift_diffusion
    c = R.CylindricalJunction()
    mesh = R.quarter_annulus_mesh(c.inner, c.outer, h, (0.8e-6, 3.5e-6))
    ion = dict(zip(("electron_a", "electron_b", "hole_a", "hole_b"), c.coefficients))
    kw = dict(relative_permittivity=11.7, temperature=300.0, intrinsic_carrier_concentration=1e16, electron_mobility=0.14,
              hole_mobility=0.045, electron_lifetime=1e-7, hole_lifetime=1e-7,
              donor_concentration=lambda x, y: np.full_like(x, c.n_d),
              acceptor_concentration=lambda x, y: c.n_a * np.exp(-(np.hypot(x, y) / c.spread) ** 2),
              ohmic_contacts={"anode": list(ANNULUS_TARGETS.values()), "cathode": 0.0}, bias_step=1.0)
    off = solve_drift_diffusion(mesh, **kw)
    on = solve_drift_diffusion(mesh, impact_ionisation=ion, **kw)
    M = np.array([b.inward_current_per_depth["anode"] / a.inward_current_per_depth["anode"] for a, b in zip(off, on)])
    slope, intercept = np.polyfit(list(ANNULUS_TARGETS.values())[1:], 1 / M[1:], 1)
    store(f"annulus {h * 1e9:g} nm", {"values": M.tolist(), "errors": (M / np.array(list(ANNULUS_TARGETS)) - 1).tolist(),
                                      "V_BR": -intercept / slope, "relative": -intercept / slope / ANNULUS_V_BR - 1,
                                      "nodes": len(mesh.nodes)})


def r4(h):
    """The square p+ corner (amendment 2's R4, the registered measure): V_BR from the 1/M line through the biases
    where the ionisation integral along the diagonal field line of the engine's psi is 0.8, 0.9, 0.95, against the
    integral's root."""
    from dataclasses import replace
    from scipy.interpolate import LinearNDInterpolator
    from scipy.optimize import brentq
    from galerkin.mesh import Mesh, rectangle_mesh
    from galerkin.semiconductor import solve_drift_diffusion
    j = replace(R.Junction(), n_a=1e24, n_d=3e22)
    a, L = 1e-6, 4e-6
    fine = np.arange(a - 0.3e-6, a + 1.4e-6 + h / 2, h)
    lo = np.linspace(0, a - 0.3e-6, 8)[:-1]
    hi = (a + 1.4e-6) + np.cumsum(np.geomspace(h, 0.4e-6, 12))
    x = np.unique(np.concatenate([lo, fine, hi[hi < L], [L]]))
    base = rectangle_mesh(1.0, 1.0, len(x) - 1, len(x) - 1)
    col = np.rint(base.nodes[:, 0] * (len(x) - 1)).astype(int)
    row = np.rint(base.nodes[:, 1] * (len(x) - 1)).astype(int)
    nodes = np.column_stack([x[col], x[row]])
    X, Y = nodes.T
    anode = np.flatnonzero(((X == 0) & (Y <= a / 2)) | ((Y == 0) & (X <= a / 2)))
    cathode = np.flatnonzero(np.isclose(X, L) | np.isclose(Y, L))
    mesh = Mesh(nodes, base.triangles, {"anode": anode, "cathode": cathode})
    ion = dict(zip(("electron_a", "electron_b", "hole_a", "hole_b"), j.coefficients))
    inside = lambda x, y: (x <= a) & (y <= a)                                         # noqa: E731
    common = dict(relative_permittivity=11.7, temperature=300.0, intrinsic_carrier_concentration=1e16,
                  electron_mobility=0.14, hole_mobility=0.045, electron_lifetime=1e-7, hole_lifetime=1e-7,
                  donor_concentration=lambda x, y: np.where(inside(x, y), 0.0, j.n_d),
                  acceptor_concentration=lambda x, y: np.where(inside(x, y), j.n_a, 0.0), bias_step=1.0)

    def integral(result):
        f = LinearNDInterpolator(nodes, result.electric_potential)
        s = np.linspace(0.6e-6, L * 0.95, 6001) * np.sqrt(2)
        psi = f(s / np.sqrt(2), s / np.sqrt(2))
        return R.multiplication(j, s, np.abs(np.gradient(psi, s)))[1]
    volts = [-14.0, -16.0, -17.0, -18.0, -19.0, -20.0]
    I = [integral(r) for r in solve_drift_diffusion(mesh, ohmic_contacts={"anode": volts, "cathode": 0.0}, **common)]
    root = brentq(lambda v: np.interp(-v, [-u for u in volts], I) - 1.0, volts[0], volts[-1])
    pts = [float(np.interp(target, I, volts)) for target in (0.8, 0.9, 0.95)]
    off = solve_drift_diffusion(mesh, ohmic_contacts={"anode": pts, "cathode": 0.0}, **common)
    on = solve_drift_diffusion(mesh, ohmic_contacts={"anode": pts, "cathode": 0.0}, impact_ionisation=ion, **common)
    M = np.array([b.inward_current_per_depth["anode"] / c.inward_current_per_depth["anode"] for c, b in zip(off, on)])
    slope, intercept = np.polyfit(pts, 1 / M, 1)
    store(f"r4 {h * 1e9:g} nm", {"values": M.tolist(), "biases": pts, "V_BR": -intercept / slope, "integral_root": root,
                                 "relative": (-intercept / slope) / root - 1, "nodes": len(nodes)})


CASES = {"a1": a1, "graded": graded, "contact": contact, "p3": p3, "p4": p4, "m1": m1, "m3": m3, "m6": m6, "m5": m5, "k1": k1, "k1b": k1b,
         "annulus-40": lambda: annulus(40e-9), "annulus-20": lambda: annulus(20e-9),
         "r4-40": lambda: r4(40e-9), "r4-20": lambda: r4(20e-9), "r4-10": lambda: r4(10e-9)}

if __name__ == "__main__":
    names = sys.argv[1:]
    if not names or names == ["--list"]:
        print("\n".join(CASES))
        sys.exit(0 if names else 2)
    unknown = [n for n in names if n not in CASES]
    if unknown:
        sys.exit(f"unknown case(s) {unknown}; --list names them")
    warnings.simplefilter("ignore")
    for name in names:
        t = time.time()
        CASES[name]()
        print(f"{name}: {time.time() - t:.0f} s", flush=True)
