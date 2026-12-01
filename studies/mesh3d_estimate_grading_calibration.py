# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Calibrate the 3D mesh estimate under a distance grading, before any acceptance case.

A ``mesh.controls`` distance grading (``near``, ``far``, ``refinement_distance`` on a region
selection of a ``3d`` component) reaches meshloom as a size field f. The estimate becomes

    T = 6.3 integral(dV / s^3),  s = min(h_r, 1.2 lfs, c f_g),

that is, the estimate without the grading plus 6.3 integral(1 / min(s0, c f_g)^3 - 1 / s0^3) with
s0 = min(h_r, 1.2 lfs) (``simcase.mesh3d_grading.excess``). f_g is the grading with its slope capped
at g: the same ramp with refinement_distance replaced by max(refinement_distance, |far - near| / g).

Calibration set (um):
- A1-A9: a 20 um box centred in a 200 um cube of one material at 40 um, graded from the box with
  near 1, 2, 4 and refinement_distance 50, 100, 200, far 40.
- B1-B9: the same with far 20 (the grading caps the size everywhere).
- S1-S3: a 300 / 10 / 300 um stack at 40 um with a 20 um box through the 10 um layer, graded from
  the box with near 1, 2, 4, far 40, refinement_distance 100 (the thin-layer term and the grading
  act together).

History (pre-registered on 2026-11-29).

First form, FAILED. One constant, s = min(h_r, 1.2 lfs, c f), fitted by least squares on the
relative residual (built - T(c)) / built over the 21 cases, with the stop criterion fixed
beforehand: built / T in [0.67, 1.5] for every case, or the work stops. Result: c = 1.03 and built /
T = 0.848-2.052; A7 (near 4, far 40, distance 50) at 2.052 is outside. The work stopped there.
Cause: the mesher does not coarsen as steeply as a short refinement distance asks. Mean edge length
over the requested size, away from the box: 1.18-1.29 at a requested slope of 0.2 (distance 200),
0.64-0.87 at 0.36-0.39 and 0.04-0.42 at 0.72-0.78. meshloom defines no gradation bound of its own
(its size field is an octree read by trilinear interpolation with no slope limit; PRACTICAL_RATIO
1.4 and GUARANTEED_RATIO 2.0 are radius-edge bounds).

Re-registration (the only one, accepted 2026-11-29): the capped form above. (c, g) are fitted
jointly by least squares on the relative residual of the same 21 cases, g in [0.25, 0.60] and c in
[0.80, 1.30], frozen at 2 significant figures; a fit on a bound of either interval is a stop.
Because this set chose the form, a second set, not measured before the freeze, checks it with the
same criterion (``--check``; a miss is a stop):
- K1-K3: a 20 um box centred in a 400 um cube at 60 um, near 3, far 60, refinement_distance 60, 150
  and 400.
- K4: a 40 um box centred in a 200 um cube at 40 um, near 2, far 30, refinement_distance 80.
- K5 (needs the estimate's terms beside a finer region): K-style 20 um box in the 200 um
  cube at 40 um, near 2, far 40, refinement_distance 100, with a second box [20, 60]^3 at 10 um. The
  two terms are added as they are (where both act on one volume the sum counts it twice).

What was seen before which freeze, so that blind and non-blind results can be told apart:
- Before (c, g) were frozen: the 21 calibration cases (all of them, under both forms), and, by
  mistake, the estimate at c = 1 without a cap of Studio card 1 graded from its via with near 2 and
  near 1.5 um (far 40, distance 200): 39,185 and 54,676, against 34,766 and 47,156 built. Those two
  card-1 cases are therefore reported as non-blind wherever they appear.
- Also known before the freeze: the built count, 86,406, of card 1 graded with near 1 um (far 40,
  distance 200), from the design study's prototype. Its estimate was not computed before the freeze.
- Not built and not estimated before the freeze: K1-K5, and card 1 graded from ``SiO2`` (near 3,
  far 40, distance 150).

The same meshes give the size check's numbers: at points at a known distance from the selection,
the mean edge length of the tetrahedra whose centroid lies within twice the target size of the
point, over the target min(h_r, f_g) (``local_edge_length``).

Run from the repository root: ``python studies/mesh3d_estimate_grading_calibration.py`` (the fit) or
``... --check`` (K1-K4, and K5 where the estimate has the terms beside a finer region), or
``... --first-form`` (the calibration set under the first form, one constant and no cap, which
failed its criterion: 0.848-2.052).
"""
import json
import sys
import time

import numpy as np
from scipy.optimize import minimize_scalar

from simcase import build_mesh3d
from simcase import geometry_engine3d as engine
from simcase import mesh3d_grading

LIMIT = 3_000_000                      # a calibration case may exceed the default limit
UM = 1e-6


def _doc(features, domain, near, far, distance):
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    return {"openphysics": "0.3", "name": "grading calibration",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "um", "domain": dict(zip(keys, domain)),
                "background": {"material": "m"}, "features": features}}},
            "mesh": {"element_size": "40 um", "element_count_limit": LIMIT,
                     "controls": [{"select": {"feature": "b"}, "near": f"{near} um", "far": f"{far} um",
                                   "refinement_distance": f"{distance} um"}]}}


def box_in_cube(near, far, distance, *, cube=200, half=10, size=40, extra=()):
    lo, hi = cube / 2 - half, cube / 2 + half
    box = {"name": "b", "type": "box", "xmin": lo, "xmax": hi, "ymin": lo, "ymax": hi, "zmin": lo, "zmax": hi,
           "material": "m"}
    doc = _doc([box, *extra], (0, cube, 0, cube, 0, cube), near, far, distance)
    doc["mesh"]["element_size"] = f"{size} um"
    return doc


def box_in_stack(near, far, distance):
    layers = [{"name": n, "thickness": t, "material": m} for n, t, m in (("a", 300, "lower"), ("s", 10, "slab"),
                                                                         ("t", 300, "upper"))]
    box = {"name": "b", "type": "box", "xmin": 90, "xmax": 110, "ymin": 90, "ymax": 110, "zmin": 300, "zmax": 310,
           "material": "pin"}
    return _doc([{"name": "stack", "type": "layers", "z0": 0, "layers": layers}, box], (0, 200, 0, 200, 0, 610),
                near, far, distance)


CASES = ([(f"A{3 * i + j + 1}", box_in_cube(near, 40, distance), (100, 100, 100), near, 40, distance)
          for i, near in enumerate((1, 2, 4)) for j, distance in enumerate((50, 100, 200))]
         + [(f"B{3 * i + j + 1}", box_in_cube(near, 20, distance), (100, 100, 100), near, 20, distance)
            for i, near in enumerate((1, 2, 4)) for j, distance in enumerate((50, 100, 200))]
         + [(f"S{i + 1}", box_in_stack(near, 40, 100), (100, 100, 305), near, 40, 100)
            for i, near in enumerate((1, 2, 4))])


FINE = {"name": "fine", "type": "box", "xmin": 20, "xmax": 60, "ymin": 20, "ymax": 60, "zmin": 20, "zmax": 60,
        "material": "m", "element_size": "10 um"}
CHECKS = [("K1", box_in_cube(3, 60, 60, cube=400, size=60)), ("K2", box_in_cube(3, 60, 150, cube=400, size=60)),
          ("K3", box_in_cube(3, 60, 400, cube=400, size=60)), ("K4", box_in_cube(2, 30, 80, half=20)),
          ("K5", box_in_cube(2, 40, 100, extra=(FINE,)))]


def parts(doc):
    """The estimate without the grading, and the grading's term as a function of (c, g)."""
    cx, comp, handoff, _info = engine._prepare(doc)
    opts = engine._mesh_options(doc, comp)
    gradings = mesh3d_grading.resolve(cx, comp, opts["gradings"])
    sizes = handoff.h if isinstance(handoff.h, dict) else dict.fromkeys(
        (c.region for c in cx.cells if not c.void), handoff.h)
    base = handoff.estimate - 6.3 * mesh3d_grading.excess(cx, sizes, gradings)
    return base, lambda c, g: 6.3 * mesh3d_grading.excess(cx, sizes, gradings, c, g)


def local_edge_length(mesh, point, radius):
    """The mean edge length of the tetrahedra whose centroid lies within ``radius`` of ``point`` (m)."""
    nodes, tets = np.asarray(mesh.nodes), np.asarray(mesh.tets)
    corners = nodes[tets]
    near = np.linalg.norm(corners.mean(axis=1) - np.asarray(point), axis=1) <= radius
    if not near.any():
        return float("nan")
    c = corners[near]
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    return float(np.mean([np.linalg.norm(c[:, a] - c[:, b], axis=1) for a, b in pairs]))


def size_ratios(mesh, centre, near, far, distance, g=None):
    """Mean edge length over the target size at the selection's centre and at 0.25, 0.5 and 1 times
    the refinement distance from its +x face (where that lies inside the domain). With ``g`` the
    target is the capped grading's."""
    if g is not None:
        distance = max(distance, abs(far - near) / g)
    out = []
    for d in (None, 0.25 * distance, 0.5 * distance, distance):
        x = centre[0] if d is None else 110 + d
        if x > 190:
            continue
        target = min(40.0, near if d is None else near + (far - near) * min(d / distance, 1.0)) * UM
        point = np.array([x, centre[1], centre[2]]) * UM
        out.append(local_edge_length(mesh, point, 2 * target) / target)
    return out


def fit(rows, terms):
    """(c, g) on the 2-significant-figure lattice minimising the sum of squared relative residuals."""
    def residual(c, g):
        return sum(((r["built"] - b - t(c, g)) / r["built"]) ** 2 for r, (b, t) in zip(rows, terms))
    coarse = []
    for g in np.arange(0.25, 0.601, 0.05):
        found = minimize_scalar(lambda c: residual(c, g), bounds=(0.80, 1.30), method="bounded",
                                options={"xatol": 2e-3})
        coarse.append((found.fun, round(float(found.x), 2), round(float(g), 2)))
        print(json.dumps({"g": coarse[-1][2], "c": coarse[-1][1], "residual": round(found.fun, 4)}), flush=True)
    _, c0, g0 = min(coarse)
    lattice = [(residual(c, g), c, g)
               for g in sorted({round(min(max(g0 + k / 100, 0.25), 0.60), 2) for k in range(-4, 5)})
               for c in sorted({round(min(max(c0 + k / 100, 0.80), 1.30), 2) for k in range(-3, 4)})]
    best = min(lattice)
    return best[1], best[2], best[0]


def check():
    """K1-K5 once, under the frozen constants: built / estimate, criterion [0.67, 1.5]."""
    from simcase import estimate_mesh3d
    transition = hasattr(engine, "transition_measures")
    for name, doc in CHECKS:
        if name == "K5" and not transition:
            print("K5: not measured here: this estimate has no terms beside a finer region")
            continue
        estimate = estimate_mesh3d(doc).tetrahedra
        t0 = time.perf_counter()
        built = len(build_mesh3d(doc).mesh.tets)
        ratio = built / estimate
        print(json.dumps({"case": name, "estimate": estimate, "built": built, "ratio": round(ratio, 3),
                          "seconds": round(time.perf_counter() - t0, 1),
                          "in_band": 0.67 <= ratio <= 1.5}), flush=True)


FIRST_FORM_FACTOR = 1.03        # the one constant of the first form, as fitted then; it had no slope cap


def main(first_form=False):
    rows, terms, meshes = [], [], []
    for name, doc, centre, near, far, distance in CASES:
        base, term = parts(doc)
        t0 = time.perf_counter()
        mesh = build_mesh3d(doc).mesh
        seconds = time.perf_counter() - t0
        rows.append({"case": name, "near": near, "far": far, "distance": distance, "base": round(base),
                     "built": len(mesh.tets), "seconds": round(seconds, 1)})
        terms.append((base, term))
        meshes.append(mesh)
        print(json.dumps(rows[-1]), flush=True)
    if first_form:
        # the form that failed its stop criterion: T = 6.3 integral(dV / min(s0, c f)^3), f the document's
        # own grading (no cap; a cap of 1e9 leaves every refinement_distance as written)
        ratios = {r["case"]: r["built"] / (b + t(FIRST_FORM_FACTOR, 1e9)) for r, (b, t) in zip(rows, terms)}
        worst = max(ratios, key=ratios.get)
        print(json.dumps({"form": "one constant, no cap", "c": FIRST_FORM_FACTOR,
                          "built_over_estimate": [round(min(ratios.values()), 3), round(max(ratios.values()), 3)],
                          "worst": worst, "criterion": [0.67, 1.5],
                          "met": all(0.67 <= v <= 1.5 for v in ratios.values())}))
        return
    c, g, residual = fit(rows, terms)
    on_bound = c in (0.80, 1.30) or g in (0.25, 0.60)
    ratios = [r["built"] / (b + t(c, g)) for r, (b, t) in zip(rows, terms)]
    print(json.dumps({"c": c, "g": g, "residual": round(residual, 4), "on_a_bound": on_bound,
                      "built_over_estimate": [round(min(ratios), 3), round(max(ratios), 3)]}))
    for (name, _doc, centre, near, far, distance), r, ratio, mesh in zip(CASES, rows, ratios, meshes):
        # the stack's thin layer has its own, smaller size: the size check reads the cube cases
        edges = [round(x, 3) for x in size_ratios(mesh, centre, near, far, distance, g)] if name[0] in "AB" else []
        print(f"{name}: built / estimate = {ratio:.3f}; relative residual {(r['built'] - r['built'] / ratio) / r['built']:+.3f}"
              f"; edge / capped size {edges}")


if __name__ == "__main__":
    check() if sys.argv[1:] == ["--check"] else main(first_form=sys.argv[1:] == ["--first-form"])
