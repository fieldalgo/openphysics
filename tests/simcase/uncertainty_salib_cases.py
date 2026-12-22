# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Sobol and Morris designs of gate G11 and simcase.uncertainty's outputs on them, in SALib's layouts.

studies/uncertainty_salib_reference.py stores SALib's estimates on these outputs, and
test_uncertainty_salib.py recomputes them. They live here because the installed-package test run
copies tests/ but not studies/.

SALib's Sobol layout per base row j: A_j, AB_1j, ..., AB_dj, B_j (Saltelli 2010 without second order).
"""
from __future__ import annotations

import hashlib

CASES = {
    "ishigami": {"samples": 1024, "replicates": 2, "seed": 41},
    "g_function": {"samples": 1024, "replicates": 2, "seed": 42},
}
MORRIS = {"trajectories": 64, "levels": 4, "seed": 43}


def digest(values) -> str:
    import numpy as np
    return hashlib.sha256(np.ascontiguousarray(np.asarray(values, dtype="<f8")).tobytes()).hexdigest()


def export() -> dict:
    """simcase's outputs in SALib's layouts, and simcase's own estimates (for the record)."""
    import numpy as np
    import uncertainty_models as M
    from simcase import uncertainty
    models = {"ishigami": (M.ISHIGAMI_INPUTS, M.ishigami), "g_function": (M.G_INPUTS, M.g_function)}
    out = {"sobol": {}, "morris": None}
    for name, c in CASES.items():
        inputs, f = models[name]
        r = uncertainty({"inputs": inputs, "outputs": [{"name": "y"}], "max_runs": 10_000_000,
                         "design": {"method": "sobol", "samples": c["samples"], "replicates": c["replicates"],
                                    "seed": c["seed"]}, "analysis": {"sobol_indices": True}}, model=f)
        d, n = len(inputs), c["samples"]
        ys = np.array([s["outputs"]["y"] for s in r.samples])
        parts = ["A", "B", *[f"AB{i}" for i in range(d)]]
        replicates = []
        for rep in range(c["replicates"]):
            block = ys[rep * len(parts) * n:(rep + 1) * len(parts) * n].reshape(len(parts), n)
            a, b, ab = block[0], block[1], block[2:]
            layout = np.column_stack([a, *ab, b]).reshape(-1)          # A_j, AB_1j..AB_dj, B_j
            replicates.append({"Y": layout.tolist(), "sha256": digest(layout)})
        out["sobol"][name] = {"d": d, "replicates": replicates,
                              "simcase": {x["name"]: {"first": r.sobol_indices["y"][x["name"]]["first"]["replicates"],
                                                      "total": r.sobol_indices["y"][x["name"]]["total"]["replicates"]}
                                          for x in inputs}}
    r = uncertainty({"inputs": M.G_INPUTS, "outputs": [{"name": "y"}],
                     "design": {"method": "sobol", "samples": 2, "replicates": 2, "seed": MORRIS["seed"]},
                     "analysis": {"morris": {"trajectories": MORRIS["trajectories"], "levels": MORRIS["levels"]}}},
                    model=M.g_function)
    steps = [s for s in r.samples if s["part"] == "morris"]
    x = np.array([[v["si"] for v in s["inputs"].values()] for s in steps])
    y = np.array([s["outputs"]["y"] for s in steps])
    out["morris"] = {"X": x.tolist(), "Y": y.tolist(), "sha256": digest(np.concatenate([x.ravel(), y])),
                     "simcase": r.morris["y"]}
    return out
