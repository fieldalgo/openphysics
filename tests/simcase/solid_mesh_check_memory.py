# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The peak memory of ``results.mesh_check`` on 3D documents, for the constants of ``simcase.solid_mesh_check.MEMORY``.

One document per process: a body of one material on the extrude route (or, with ``--route mesh``, meshloom's), solved with its
check. It prints one JSON line: the peak resident memory of the process from the start of the second solve (VmHWM, set back to
the present by writing 5 to /proc/self/clear_refs, Linux), the estimate for the way it was solved, and the time.

    python tests/simcase/solid_mesh_check_memory.py heat cube 1.0            # iteration
    python tests/simcase/solid_mesh_check_memory.py heat cube 2.0 --factorise    # radiation: Newton's method factorises
    python tests/simcase/solid_mesh_check_memory.py elasticity bar 0.5 [--factorise]

``set`` runs the calibration points or the gate points of 2026-12-23 one after another: ``... set calibration``."""

import argparse
import json
import subprocess
import sys
import time

SHAPES = {"cube": (10, 10, 10), "plate": (30, 30, 3), "bar": (60, 6, 6)}
#: the constants were fitted to these points only (2026-12-23); the elastic plate was refused, since its iteration is not accepted and
#: a factorisation would pass the limit, so 15 points were measured
CALIBRATION = [
    ("heat", "cube", 1.0, 0), ("heat", "cube", 0.6, 0), ("heat", "cube", 0.42, 0), ("heat", "plate", 0.75, 0), ("heat", "bar", 0.6, 0),
    ("heat", "cube", 1.7, 1), ("heat", "cube", 1.2, 1), ("heat", "cube", 0.8, 1), ("heat", "bar", 0.9, 1),
    ("elasticity", "cube", 1.7, 0), ("elasticity", "cube", 1.0, 0), ("elasticity", "cube", 0.6, 0), ("elasticity", "plate", 0.9, 0),
    ("elasticity", "cube", 1.7, 1), ("elasticity", "cube", 1.2, 1), ("elasticity", "cube", 1.0, 1)]
#: gate G17, fixed before any of them was run and after the constants
GATE = [
    ("heat", "cube", 0.7, 0, "mesh"), ("heat", "plate", 0.6, 0), ("heat", "bar", 0.7, 0, "mesh"), ("heat", "cube", 0.38, 0),
    ("heat", "cube", 0.75, 1, "mesh"), ("heat", "plate", 1.1, 1), ("heat", "bar", 1.0, 1, "mesh"),
    ("elasticity", "cube", 0.75, 0, "mesh"), ("elasticity", "cube", 0.5, 0), ("elasticity", "cube", 0.65, 0, "mesh"),
    ("elasticity", "plate", 1.4, 0),
    ("elasticity", "cube", 0.75, 1, "mesh"), ("elasticity", "plate", 1.4, 1), ("elasticity", "bar", 1.0, 1, "mesh")]


def document(kind, shape, size, factorise, route):
    x, y, z = SHAPES[shape]
    first, last = ("left", "right") if route == "extrude" else ("x0", "x1")
    if route == "extrude":
        features = [{"name": "stack", "type": "layers", "z0": 0, "layers": [{"name": "one", "thickness": z, "material": "m"}]}]
    else:
        features = []
    component = {"dimension": "3d", "length_unit": "mm", "background": {"material": "m"}, "features": features,
                 "domain": dict(xmin=0, xmax=x, ymin=0, ymax=y, zmin=0, zmax=z)}
    if kind == "heat":
        material = {"thermal_conductivity": "10 W/(m K)"}
        physics = {"type": "thermal.steady3d", "prescribed_temperature": {first: "300 K"},
                   "convection": {last: {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "350 K"}},
                   "heat_source_density": "1e5 W/m^3"}
        if factorise:
            physics["radiation"] = {"z1": {"emissivity": 0.8, "ambient_temperature": "400 K"}}
    else:
        material = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}
        physics = {"type": "mechanics.elasticity3d", "supports": {first: "fixed"}, "traction": {last: ["0 Pa", "0 Pa", "-1 MPa"]}}
    return {"openphysics": "0.3", "name": "memory", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"m": material}, "mesh": {"element_size": f"{size} mm", "element_count_limit": 5_000_000},
            "physics": {"p": physics}, "results": {"mesh_check": True}}


def point(kind, shape, size, factorise, route):
    from simcase import Document, run, solid_mesh_check as check
    own = check.plan
    plans = []

    def plan(*a):
        plans.append(own(*a))
        with open("/proc/self/clear_refs", "w", encoding="ascii") as f:
            f.write("5")
        return plans[-1]
    check.plan = plan
    solve, ways = check._solve_again, []

    def solve_again(second, d, m, b, size):
        def noted(d, m, b, direct):
            ways.append("factorisation" if direct else "iteration")
            return second(d, m, b, direct)
        if kind == "elasticity" and factorise:                # as after an iteration that was not accepted
            return noted(d, m, b, True)
        return solve(noted, d, m, b, size)
    check._solve_again = solve_again
    if kind == "elasticity" and factorise:
        import galerkin._elasticity3d as engine
        engine.REACH_LIMIT = -1.0
    start = time.perf_counter()
    run(Document.from_dict(document(kind, shape, size, factorise, route)), verbose=False)
    seconds = time.perf_counter() - start
    with open("/proc/self/status", encoding="ascii") as f:
        peak = next(int(line.split()[1]) / 1024 for line in f if line.startswith("VmHWM"))
    p, way = plans[0], ways[-1]
    return {"kind": kind, "shape": shape, "size": size, "route": route, "way": way, "n": p.n, "nodes": p.nodes,
            "tetrahedra": p.tetrahedra, "peak_mib": round(peak), "estimate_mib": round(p.need(way)),
            "seconds": round(seconds, 1)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("kind", choices=("heat", "elasticity", "set"))
    parser.add_argument("shape", choices=(*SHAPES, "calibration", "gate"))
    parser.add_argument("size", type=float, nargs="?")
    parser.add_argument("--factorise", action="store_true")
    parser.add_argument("--route", choices=("extrude", "mesh"), default="extrude")
    a = parser.parse_args()
    if a.kind == "set":
        for kind, shape, size, factorise, *route in (CALIBRATION if a.shape == "calibration" else GATE):
            subprocess.run([sys.executable, __file__, kind, shape, str(size), *(["--factorise"] if factorise else []),
                            "--route", *(route or ["extrude"])], check=False)
    else:
        print(json.dumps(point(a.kind, a.shape, a.size, a.factorise, a.route)), flush=True)
