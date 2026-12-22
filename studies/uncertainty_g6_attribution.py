# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Where G6's standard deviation miss comes from: the slab's exact output as a callable, with G6's
registered design (Latin hypercube, N = 256, R = 4), over many seeds.

T_max = T0 + q L / k exactly for the P1 slab (G6 checks every sample to 3.8e-12), so a callable with the
same SI distributions draws the same samples as the document and gives the same statistics. Over the
seeds this separates the estimator's bias (the mean of std / sigma_Y - 1) from its spread (their
standard deviation). Seed 31 is G6's own seed. Run from the repository root:

    python studies/uncertainty_g6_attribution.py [seeds]
"""
from __future__ import annotations

import json
import math
import sys

import numpy as np

from simcase import uncertainty

K = 50.0
INPUTS = [
    {"name": "T0", "distribution": {"type": "normal", "mean": 300.0, "std": 2.0}},
    {"name": "q", "distribution": {"type": "lognormal", "median": 1e5, "sigma_log": 0.1}},
    {"name": "L", "distribution": {"type": "uniform", "lower": 0.008, "upper": 0.012}},
]


def slab(x):
    return {"T_max": x["T0"] + x["q"] * x["L"] / K}


def exact_sigma() -> float:
    s = 0.1
    eq, eq2 = 1e5 * math.exp(s ** 2 / 2), 1e10 * math.exp(2 * s ** 2)
    el, el2 = 0.01, (0.008 ** 2 + 0.008 * 0.012 + 0.012 ** 2) / 3
    return math.sqrt(4.0 + eq2 * el2 / K ** 2 - (eq * el / K) ** 2)


def main(seeds: int = 400) -> dict:
    sigma = exact_sigma()
    errors, replicate_errors = [], []
    for seed in range(1, seeds + 1):
        r = uncertainty({"inputs": INPUTS, "outputs": [{"name": "T_max"}],
                         "design": {"method": "latin_hypercube", "samples": 256, "replicates": 4, "seed": seed}},
                        model=slab)
        std = r.statistics["T_max"]["std"]
        errors.append(std["value"] / sigma - 1)
        replicate_errors.extend(v / sigma - 1 for v in std["replicates"])
    e = np.array(errors)
    out = {"design": "latin_hypercube N = 256, R = 4", "seeds": seeds, "sigma_exact": sigma,
           "bias": float(e.mean()), "bias_standard_error": float(e.std(ddof=1) / math.sqrt(len(e))),
           "spread": float(e.std(ddof=1)), "replicate_spread": float(np.std(replicate_errors, ddof=1)),
           "abs_quantiles": {q: float(np.quantile(np.abs(e), float(q))) for q in ("0.5", "0.9", "0.95")},
           "fraction_over_0.02": float(np.mean(np.abs(e) > 0.02)), "seed_31": float(e[30])}
    return out


if __name__ == "__main__":
    print(json.dumps(main(int(sys.argv[1]) if len(sys.argv) > 1 else 400), indent=1))
