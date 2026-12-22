# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""SALib 1.6.0's estimates on simcase.uncertainty's own outputs: the stored values of gate G11.

Two steps, in two environments (SALib is not a dependency of any package or requirement file):

    python studies/uncertainty_salib_reference.py export  out.json          # this checkout's environment
    python studies/uncertainty_salib_reference.py salib   out.json ref.json # an environment with SALib 1.6.0

``export`` runs the G2 (Ishigami) and G3 (g-function) Sobol designs and the G3 Morris design through
``simcase.uncertainty`` (tests/simcase/uncertainty_salib_cases.py, which the test also uses) and writes every
replicate's outputs in SALib's layouts, with the SHA-256 of each array. ``salib`` runs SALib's
``sobol.analyze`` (``calc_second_order=False``) on each replicate and ``morris.analyze`` on the
trajectories, and writes tests/simcase/uncertainty_salib_reference.json: the arrays' digests, SALib's
version and its S1, ST, mu, mu_star and sigma. The test recomputes the outputs, checks the digests and
compares simcase's estimates with SALib's.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests" / "simcase"))
from uncertainty_salib_cases import MORRIS, digest, export  # noqa: E402


def salib(exported: dict) -> dict:
    from importlib.metadata import version

    import numpy as np
    from SALib.analyze import morris, sobol
    ref = {"salib": version("SALib"), "numpy": version("numpy"), "sobol": {}, "morris": None}
    for name, case in exported["sobol"].items():
        d = case["d"]
        problem = {"num_vars": d, "names": [f"x{i + 1}" for i in range(d)], "bounds": [[0, 1]] * d}
        reps = []
        for rep in case["replicates"]:
            y = np.asarray(rep["Y"], dtype=np.float64)
            assert digest(y) == rep["sha256"]
            si = sobol.analyze(problem, y, calc_second_order=False, print_to_console=False, seed=1)
            reps.append({"sha256": rep["sha256"], "S1": [float(v) for v in si["S1"]],
                         "ST": [float(v) for v in si["ST"]]})
        ref["sobol"][name] = reps
    m = exported["morris"]
    x, y = np.asarray(m["X"]), np.asarray(m["Y"])
    d = x.shape[1]
    problem = {"num_vars": d, "names": [f"x{i + 1}" for i in range(d)], "bounds": [[0, 1]] * d}
    found = morris.analyze(problem, x, y, num_levels=MORRIS["levels"], print_to_console=False, seed=1)
    ref["morris"] = {"sha256": m["sha256"], "mu": [float(v) for v in found["mu"]],
                     "mu_star": [float(v) for v in found["mu_star"]], "sigma": [float(v) for v in found["sigma"]]}
    return ref


if __name__ == "__main__":
    step = sys.argv[1]
    if step == "export":
        Path(sys.argv[2]).write_text(json.dumps(export()), encoding="utf-8")
    elif step == "salib":
        result = salib(json.loads(Path(sys.argv[2]).read_text(encoding="utf-8")))
        Path(sys.argv[3]).write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    else:
        raise SystemExit("usage: export OUT | salib EXPORTED REF")
