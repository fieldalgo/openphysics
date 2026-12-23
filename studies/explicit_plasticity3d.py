# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit dynamics with J2 plasticity: the judged runs too long for CI (docs/packages/galerkin/explicit_dynamics3d.md,
validation of plasticity).

Diagnostic only: it asserts nothing and required CI never runs it. Each record is one JSON line on stdout. Run from
the repository root with one BLAS thread:

    OPENBLAS_NUM_THREADS=1 python studies/explicit_plasticity3d.py p3        # P3 at 16 x 32 cells, both variants (about 17 minutes)
    OPENBLAS_NUM_THREADS=1 python studies/explicit_plasticity3d.py p5 8      # P5, the Taylor bar at R0/h = 8 (hours)
    OPENBLAS_NUM_THREADS=1 python studies/explicit_plasticity3d.py p5 12     # P5 at R0/h = 12 (many hours)
    OPENBLAS_NUM_THREADS=1 python studies/explicit_plasticity3d.py abaqus 8  # the Abaqus benchmark 1.3.10 variant
    OPENBLAS_NUM_THREADS=1 python studies/explicit_plasticity3d.py freebar   # the P4 report in uniaxial stress (7 minutes)
"""
import json
import sys

sys.path.insert(0, "tests/galerkin")

import explicit_plasticity_cases as cases  # noqa: E402


def main(argv):
    which = argv[0] if argv else ""
    if which == "p3":
        for nodal in (True, False):
            yield dict(case="p3", **cases.limit_load(16, nodal))
    elif which in ("p5", "abaqus") and len(argv) > 1:
        case = cases.TAYLOR if which == "p5" else cases.TAYLOR_ABAQUS
        yield dict(case=which, **cases.taylor_bar(int(argv[1]), case))
    elif which == "freebar":
        for cells in (200, 400, 800):
            yield dict(case="freebar", **cases.free_bar_waves(cells))
    else:
        raise SystemExit("usage: explicit_plasticity3d.py p3 | p5 CELLS | abaqus CELLS | freebar")


if __name__ == "__main__":
    for record in main(sys.argv[1:]):
        print(json.dumps(record, default=float), flush=True)
