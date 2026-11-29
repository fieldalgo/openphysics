# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Calibrate the interface-transition term of the 3D mesh estimate (c_t), before any acceptance case.

The estimate T = 6.3 (sum(V_r / h_r^3) + thin excess) under-counts a region whose size is much finer
than a neighbour's: meshloom triangulates their shared face at the fine size and grades the coarse
side back up from it, and that transition layer is not counted. The proposed term adds, for every
meshed face between regions with h_f < h_c,

    6.3 * c_t * A_face * (1 / h_f^2 - 1 / h_c^2)

and is zero when h_f = h_c. c_t is fitted once, by least squares through the origin on the residual
built - estimate, on this calibration set alone (pre-registered with the coordinator, 2026-11-29),
then frozen. The acceptance cases (G-3: card 1 with oxide and via controls; G-4: a Cu box in a Si
block and card 1's via alone controlled) are not measured here.

Calibration set:
- C1-C3: a box [0.3, 0.7]^3 mm controlled to h_f inside the block [0, 1]^3 mm at h_c = 0.2 mm, with
  h_c / h_f = 4, 8 and 16. The interface is the box's six faces, 0.96 mm^2.
- C4: a 10 um slab controlled to 5 um between two 300 um layers at 40 um, footprint 200 um x 200 um.
  The interface is the slab's two faces, 2 x 0.04 mm^2.

First result (2026-11-29, recorded): the single-term form above, fitted on C1-C4, gave
c_t = 1.2461 and built / (estimate + term) = 1.677, 1.206, 0.970 and 1.217. The fit was poor (C1
outside [0.67, 1.5]); the box excess grew as h_f^-1.2 to h_f^-1.4, not h_f^-2.

Re-registration (the only one, accepted 2026-11-29). Split by region, the fine interiors drift
(1.16 to 0.83 of 6.3 V / h_f^3), and the coarse-side excess is a face term plus an edge term:

    T = 6.3 [sum V_r / h_r^3 + thin excess + a sum_F A_F (1/h_r^2 - 1/h_c^2) + b sum_e L_e (1/h_r - 1/h_c,e)]

over the meshed faces F of a region r whose other side is a coarser meshed region (h_c), and the
edges e where two non-coplanar such faces of r meet (h_c,e the smaller neighbour size). The set adds
C5 (the 0.4 mm box at 0.025 mm in a 2.6 mm block, coarse side 5.5 h_c) and C6 (a 10 um slab at
2.5 um in the 40 um stack). a and b: least squares without intercept on the relative residual
(built - estimate - a X1 - b X2) / built over C1-C6, frozen at 3 significant figures. Self-check:
built / new estimate in [0.67, 1.5] for every case, or the fix stops.

Run from the repository root: ``python studies/mesh3d_estimate_transition_calibration.py``.
"""
import json
import time

import simcase
from simcase import build_mesh3d

LIMIT = 3_000_000                      # a calibration case may exceed the default limit


def box_in_block(h_f_mm, lo=0, hi=1):
    return {"openphysics": "0.3", "name": "calibration box in block",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": lo, "xmax": hi, "ymin": lo, "ymax": hi, "zmin": lo, "zmax": hi},
                "background": {"material": "m"},
                "features": [{"name": "b", "type": "box", "xmin": 0.3, "xmax": 0.7, "ymin": 0.3, "ymax": 0.7,
                              "zmin": 0.3, "zmax": 0.7, "material": "n"}]}}},
            "materials": {"m": {"thermal_conductivity": "1 W/(m K)"}, "n": {"thermal_conductivity": "2 W/(m K)"}},
            "mesh": {"element_size": "0.2 mm", "element_count_limit": LIMIT,
                     "controls": [{"select": "b", "element_size": f"{h_f_mm} mm"}]}}


def slab_in_stack(h_f_um=5):
    return {"openphysics": "0.3", "name": "calibration slab in stack",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "um",
                "domain": {"xmin": 0, "xmax": 200, "ymin": 0, "ymax": 200, "zmin": 0, "zmax": 610},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                    {"name": "a", "thickness": 300, "material": "lower"},
                    {"name": "s", "thickness": 10, "material": "slab"},
                    {"name": "b", "thickness": 300, "material": "upper"}]},
                    # a second feature, so the component takes the meshloom route, not the extrude route
                    {"name": "dot", "type": "box", "xmin": 0, "xmax": 40, "ymin": 0, "ymax": 40,
                     "zmin": 0, "zmax": 40, "material": "lower"}]}}},
            "materials": {"lower": {"thermal_conductivity": "1 W/(m K)"},
                          "slab": {"thermal_conductivity": "2 W/(m K)"},
                          "upper": {"thermal_conductivity": "3 W/(m K)"}},
            "mesh": {"element_size": "40 um", "element_count_limit": LIMIT,
                     "controls": [{"select": "slab", "element_size": f"{h_f_um} um"}]}}


BOX_AREA, BOX_EDGES = 6 * 0.4e-3 ** 2, 12 * 0.4e-3     # m^2, m: the box's faces and edges
SLAB_AREA = 2 * (200e-6) ** 2                         # its edges lie on the domain walls: none count
# name, document, interface area, exposed edge length, h_f, h_c (m)
CASES = [("C1", box_in_block(0.05), BOX_AREA, BOX_EDGES, 0.05e-3, 0.2e-3),
         ("C2", box_in_block(0.025), BOX_AREA, BOX_EDGES, 0.025e-3, 0.2e-3),
         ("C3", box_in_block(0.0125), BOX_AREA, BOX_EDGES, 0.0125e-3, 0.2e-3),
         ("C4", slab_in_stack(5), SLAB_AREA, 0.0, 5e-6, 40e-6),
         ("C5", box_in_block(0.025, -0.8, 1.8), BOX_AREA, BOX_EDGES, 0.025e-3, 0.2e-3),
         ("C6", slab_in_stack(2.5), SLAB_AREA, 0.0, 2.5e-6, 40e-6)]


def fit(rows):
    """a, b minimising sum(((built - estimate - a X1 - b X2) / built)^2), no intercept."""
    import numpy as np
    w = np.array([1 / r["built"] for r in rows])
    x = np.array([[r["X1"], r["X2"]] for r in rows]) * w[:, None]
    y = np.array([r["built"] - r["estimate"] for r in rows]) * w
    return np.linalg.lstsq(x, y, rcond=None)[0]


def main():
    rows = []
    for name, doc, area, edges, h_f, h_c in CASES:
        estimate = simcase.estimate_mesh3d(doc).tetrahedra
        t0 = time.perf_counter()
        built = len(build_mesh3d(doc).mesh.tets)
        seconds = time.perf_counter() - t0
        rows.append({"case": name, "estimate": estimate, "built": built, "ratio": built / estimate,
                     "X1": 6.3 * area * (1 / h_f**2 - 1 / h_c**2), "X2": 6.3 * edges * (1 / h_f - 1 / h_c),
                     "seconds": round(seconds, 1)})
        print(json.dumps(rows[-1]))
    a, b = (float(f"{v:.3g}") for v in fit(rows))
    print(json.dumps({"a": a, "b": b}))
    for r in rows:
        print(f"{r['case']}: built / new estimate = {r['built'] / (r['estimate'] + a * r['X1'] + b * r['X2']):.3f}")

if __name__ == "__main__":
    main()
