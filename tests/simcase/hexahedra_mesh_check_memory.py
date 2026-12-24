# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The peak memory of ``results.mesh_check`` on hexahedra, for the constants of ``simcase.hexahedra_mesh_check.MEMORY``.

One document per process, as ``solid_mesh_check_memory.py`` does it for tetrahedra (its shapes and its reading of the peak, Linux):

    python tests/simcase/hexahedra_mesh_check_memory.py 2 cube 2.0 iteration
    python tests/simcase/hexahedra_mesh_check_memory.py set calibration      # or: set gate"""

import json
import subprocess
import sys
import time

from solid_mesh_check_memory import SHAPES, document

SHAPES.update(block=(10, 8, 12))
#: the constants were fitted to these points only (2026-12-24): the first ten, then the ten of a first gate and four more, because three
#: factorisations of that gate went above the first constants (2,956 MiB for 2,239, 2,268 for 1,615 and 1,353 for 1,225; the fill of the
#: factors depends on the grid, not on its size alone)
CALIBRATION = [(1, "cube", 1.0, "iteration"), (1, "cube", 0.5, "iteration"), (1, "cube", 0.4, "iteration"),
               (1, "cube", 1.0, "factorisation"), (1, "cube", 0.8, "factorisation"),
               (2, "cube", 2.0, "iteration"), (2, "cube", 1.25, "iteration"), (2, "cube", 1.0, "iteration"),
               (2, "cube", 2.0, "factorisation"), (2, "cube", 1.7, "factorisation"),
               (1, "cube", 0.63, "iteration"), (1, "plate", 0.75, "iteration"), (1, "cube", 0.9, "factorisation"),
               (1, "plate", 1.0, "factorisation"), (1, "bar", 1.0, "factorisation"), (2, "cube", 1.45, "iteration"),
               (2, "plate", 1.5, "iteration"), (2, "cube", 2.5, "factorisation"), (2, "plate", 3.0, "factorisation"),
               (2, "bar", 2.0, "factorisation"),
               (1, "cube", 0.95, "factorisation"), (1, "bar", 1.2, "factorisation"), (2, "cube", 1.45, "factorisation"),
               (2, "bar", 1.5, "factorisation")]
#: the second gate, fixed before any of them was run and after the constants
GATE = [(1, "block", 1.0, "factorisation"), (1, "block", 0.85, "factorisation"), (1, "plate", 1.25, "factorisation"),
        (1, "bar", 0.8, "factorisation"), (1, "block", 0.5, "iteration"), (2, "block", 2.0, "factorisation"),
        (2, "block", 1.6, "factorisation"), (2, "plate", 2.0, "factorisation"), (2, "bar", 1.2, "factorisation"),
        (2, "block", 1.2, "iteration")]


def point(order, shape, size, way):
    from galerkin import hexahedra as engine
    from simcase import Document, hexahedra_mesh_check as check, run
    own, plans = check.plan, []

    def plan(*a):
        plans.append((own(*a), a))
        with open("/proc/self/clear_refs", "w", encoding="ascii") as f:
            f.write("5")
        return plans[-1][0]
    check.plan = plan
    second = check._second
    check._second = lambda solve, again, finer, planned: second(lambda d, b, _direct: solve(d, b, way == "factorisation"), again, finer,
                                                                planned)
    check.solid.TOO_FAR = check.solid.FAR = float("inf")                # the bodies are held at one end; the way is set here
    engine.REACH_LIMIT = -1.0 if way == "factorisation" else float("inf")
    d = document("elasticity", shape, size, False, "extrude")
    d["mesh"]["element_type"], d["physics"]["p"]["element_order"] = "hexahedron", order
    start = time.perf_counter()
    run(Document.from_dict(d), verbose=False)
    seconds = time.perf_counter() - start
    with open("/proc/self/status", encoding="ascii") as f:
        peak = next(int(line.split()[1]) / 1024 for line in f if line.startswith("VmHWM"))
    p, (_blocks, _order, _nodes, slender, _reach) = plans[0]
    return {"order": order, "shape": shape, "size": size, "way": way, "n": p.n, "cells": p.cells, "slender": round(slender, 3), "peak_mib": round(peak),
            "estimate_mib": round(check.megabytes(order, way, p.n, slender)), "seconds": round(seconds, 1)}


if __name__ == "__main__":
    if sys.argv[1] == "set":
        for case in CALIBRATION if sys.argv[2] == "calibration" else GATE:
            subprocess.run([sys.executable, __file__, *map(str, case)], check=False)
    else:
        print(json.dumps(point(int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), sys.argv[4])), flush=True)
