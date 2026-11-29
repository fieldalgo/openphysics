# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio card 1 with box features that split the Si around the via: the accuracy they buy.

``thermal.steady3d`` on card 1 ("Via in a layer stack") is about 8 % low with the card's 40 um mesh
against the scikit-fem P2 reference of ``tests/simcase/test_crosscheck_skfem_thermal_steady3d.py``,
and refining the oxide and via alone leaves 1.2 %: the rest is the spreading resistance in the Si
next to the via. A distance grading from the via is the control for that
(docs/packages/simcase/thermal_steady3d.md, X3). This study measures the alternative that needs no
grading: boxes of Si around the via with their own ``element_size``, so that the mesh grades
toward it.

A shell (m, d, h) is three boxes inserted before the via, each with ``element_size`` h: Si below
(the via's footprint widened by m, z from 500 - d to 500 um), an SiO2 ring (z 500 to 510) and
Si (top) above (z 510 to 510 + d). The via takes the innermost h.

The pitfall this study also shows: a box is its own region, and ``heat_source_density`` is keyed by
region. Each top-side box must be listed there. A box left out gets no source, and the heat rate
through ``z0`` falls short of the 4 W source total by exactly its volume share (``--forget``).

The reference values are the L2 values that the test above prints and gates (G0); they are copied
here so that the study needs no reference tool. The errors are diagnostic, not acceptance gates.

Run from the repository root: ``python studies/thermal_steady3d_card1_box_shells.py``.
"""
import copy
import json
import sys
import time
from pathlib import Path

import numpy as np

import simcase
from simcase import Document, run

CARD1 = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
UM = 1e-6
T0 = 300.0
Z_TOP = 510 * UM
SOURCE_TOTAL = 4.0                         # W: 1e12 W/m^3 over 200 um x 200 um x 100 um
# scikit-fem P2, level L2 (139,725 dofs), rises above 300 K in kelvin: Tmax, the mean of the top
# layer, the via top centre (100, 100, 510) um and the interface corner (0, 0, 510) um
REFERENCE = {"q1": 896.678587, "q2": 881.736976, "q3": 651.033663, "q4": 868.433444}
PROBES = {"q3": (100, 100, 510), "q4": (0, 0, 510)}
# name, shells (margin, depth, size in um), outermost first
CASES = [("the card", []),
         ("one shell (5, 5, 2)", [(5, 5, 2)]),
         ("one shell (10, 10, 2)", [(10, 10, 2)]),
         ("two shells (20, 20, 5) (5, 5, 2)", [(20, 20, 5), (5, 5, 2)]),
         ("two shells (20, 20, 4) (6, 6, 2)", [(20, 20, 4), (6, 6, 2)])]


def document(shells, forget_source=False):
    doc = json.loads(CARD1.read_text(encoding="utf-8"))
    if not shells:
        return doc
    doc = copy.deepcopy(doc)
    features = doc["geometry"]["components"]["stack3d"]["features"]
    source = doc["physics"]["heat"]["heat_source_density"]
    extra = []
    for i, (margin, depth, size) in enumerate(shells):
        lo, hi = 90 - margin, 110 + margin
        for name, material, z0, z1 in ((f"sub{i}", "Si", 500 - depth, 500), (f"ox{i}", "SiO2", 500, 510),
                                       (f"top{i}", "Si (top)", 510, 510 + depth)):
            extra.append({"name": name, "type": "box", "xmin": lo, "xmax": hi, "ymin": lo, "ymax": hi,
                          "zmin": z0, "zmax": z1, "material": material, "element_size": f"{size} um"})
            if material == "Si (top)" and not forget_source:
                source[name] = source["Si (top)"]           # a box is its own region
    features[1:1] = extra                                    # after the stack, before the via (the later wins)
    features[-1]["element_size"] = f"{shells[-1][2]} um"
    return doc


def quantities(result):
    nodes, tets = np.asarray(result.mesh.nodes), np.asarray(result.mesh.tets)
    rise = np.asarray(result.temperature) - T0
    corners = nodes[tets]
    volume = np.abs(np.einsum("ij,ij->i", corners[:, 1] - corners[:, 0],
                              np.cross(corners[:, 2] - corners[:, 0], corners[:, 3] - corners[:, 0]))) / 6
    top = corners[:, :, 2].mean(axis=1) > Z_TOP
    out = {"q1": float(rise.max()),
           "q2": float((volume[top] * rise[tets[top]].mean(axis=1)).sum() / volume[top].sum())}
    for name, point in PROBES.items():
        a = nodes[tets[:, 0]]
        m = np.stack([nodes[tets[:, i]] - a for i in (1, 2, 3)], axis=2)
        lam = np.linalg.solve(m, (np.array(point) * UM - a)[..., None])[..., 0]
        bary = np.column_stack([1 - lam.sum(axis=1), lam])
        inside = np.flatnonzero(bary.min(axis=1) >= -1e-9)[0]
        out[name] = float(bary[inside] @ rise[tets[inside]])
    return out


def measure(name, doc):
    t0 = time.perf_counter()
    result = run(Document.from_dict(doc), verbose=False)
    seconds = time.perf_counter() - t0
    values = quantities(result)
    gaps = {k: abs(values[k] - REFERENCE[k]) / REFERENCE[k] for k in REFERENCE}
    outward = -result.heat_rates_by_boundary()["z0"]
    row = {"case": name, "tetrahedra": len(result.mesh.tets), "seconds": round(seconds, 1),
           "e": {k: float(f"{v:.3e}") for k, v in gaps.items()}, "max_e": float(f"{max(gaps.values()):.3e}"),
           "heat_rate_z0_W": outward, "heat_balance": float(f"{abs(outward - SOURCE_TOTAL) / SOURCE_TOTAL:.1e}")}
    print(json.dumps(row), flush=True)
    return row


def main():
    if sys.argv[1:] == ["--forget"]:
        # the pitfall: the top-side box is not listed in heat_source_density
        row = measure("one shell (10, 10, 2), its top box left out of the source", document([(10, 10, 2)], True))
        share = 40 * 40 * 10 / (200 * 200 * 100)
        print(f"the box holds {share:.4f} of the sourced volume; the heat rate is short by {row['heat_balance']}")
        return
    for name, shells in CASES:
        measure(name, document(shells))


if __name__ == "__main__":
    main()
