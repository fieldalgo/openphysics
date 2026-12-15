# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.thermoelastic3d`` at ``element_order: 2``: the registered checks too large for a test file.

Run from the repository root in the pinned environment.

- ``card2``: TQ4's XS4-P2, card 2's geometry at 0.1 m (builder route, 23,427 tetrahedra, 109,287 ten-node
  unknowns) against scikit-fem's ten-node tetrahedra on the same mesh, with the gates and the record of
  ``tests/simcase/test_crosscheck_skfem_thermoelastic3d_p2.py`` (about 6 minutes on one thread).
- ``strip``: TQ8, the TS5 three-layer strip (``test_mechanics_thermoelastic3d_study.py``) at element_order 1
  and 2: the curvature fitted on the top face against ``refsol.bimetal.curvature``, at 0.4 mm (both orders)
  and 0.2 mm (element_order 2).
- ``cube SIZE MODE``: one point of TQ9's size ladder in this process: the compact 10 mm steel cube (z0 fixed
  at 350 K, stress free at 300 K, meshloom box) at element_order 2 and element_size SIZE mm, every elastic
  system factored (MODE ``factored``: the iteration threshold lifted) or solved by the iteration alone
  (``iterated``: direct_fallback off), the size bounds lifted. It prints the unknowns, the elastic solve's
  seconds and the process's peak memory (VmHWM, Linux). Run one fresh process per point.
"""
import copy
import json
import sys
import time

sys.path[:0] = ["tests/simcase", "tests", "tests/_support", "tests/galerkin"]


def card2():
    import test_crosscheck_skfem_thermoelastic3d as xs
    import test_crosscheck_skfem_thermoelastic3d_p2 as x2
    x2._xs("thermoelastic3d-p2-card2-builder-inward-flux", xs.xs4(), xs._card2_classes)


def strip():
    import numpy as np
    import test_mechanics_thermoelastic3d_study as s5
    from refsol.bimetal import curvature
    from simcase import Document, run
    reference = curvature(thickness=[t * 1e-3 for _n, t, _e, _a in s5.LAYERS],
                          youngs_modulus=[e for *_x, e, _a in s5.LAYERS],
                          linear_expansion_coefficient=[a for *_x, a in s5.LAYERS],
                          temperature_change=s5.DT).curvature
    for size, order in (("0.4 mm", 1), ("0.4 mm", 2), ("0.2 mm", 2)):
        doc = copy.deepcopy(s5.strip(size))
        doc["physics"]["s"]["element_order"] = order
        t0 = time.perf_counter()
        result = run(Document.from_dict(doc), verbose=False)
        x = np.asarray(result.node_coordinates)
        top = np.isclose(x[:, 2], x[:, 2].max()) & (x[:, 0] <= s5.L / 2 * 1e-3)
        a = np.column_stack([np.ones(top.sum()), -x[top, 0] ** 2 / 2, -x[top, 1] ** 2 / 2])
        coef, *_ = np.linalg.lstsq(a, np.asarray(result.displacement)[top, 2], rcond=None)
        print(json.dumps({"element_size": size, "element_order": order, "tetrahedra": int(result.mesh.num_tets),
                          "curvature": float(coef[1]), "reference": reference,
                          "error": abs(float(coef[1]) - reference) / abs(reference),
                          "seconds": round(time.perf_counter() - t0, 1)}), flush=True)


def cube(size, mode):
    import simcase.mechanics3d as m3
    m3.MAXIMUM_UNKNOWNS_P2 = 10 ** 9
    if mode == "factored":
        import galerkin._spd_solve as spd
        spd.ITERATIVE_ABOVE = 10 ** 12
        m3.MAXIMUM_FACTORED_UNKNOWNS_P2 = 10 ** 9
    elif mode == "iterated":
        m3.MAXIMUM_FACTORED_UNKNOWNS_P2 = 0
    else:
        raise SystemExit("MODE is factored or iterated")
    import galerkin.thermoelasticity3d as te
    inner, clock = te.solve_thermoelasticity_3d, {}

    def timed(*args, **kwargs):
        t0 = time.perf_counter()
        out = inner(*args, **kwargs)
        clock["elastic"] = time.perf_counter() - t0
        return out
    te.solve_thermoelasticity_3d = timed
    from simcase import Document, run
    box = {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10}
    doc = {"openphysics": "0.3", "name": "P2 cube", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "domain": box, "background": {"material": None},
        "features": [{"name": "cube", "type": "box", **box, "material": "steel"}]}}},
        "materials": {"steel": {"thermal_conductivity": "50 W/(m K)", "youngs_modulus": "200 GPa",
                                "poisson_ratio": 0.3, "linear_expansion_coefficient": "12 ppm/K"}},
        "physics": {"s": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                          "prescribed_temperature": {"z0": "350 K"}, "supports": {"z0": "fixed"},
                          "element_order": 2}},
        "mesh": {"element_size": f"{size} mm", "element_count_limit": 5_000_000}}
    t0 = time.perf_counter()
    try:
        result = run(Document.from_dict(doc), verbose=False)
        row = {"ok": True, "tetrahedra": int(result.mesh.num_tets), "unknowns": 3 * len(result.node_coordinates)}
    except Exception as exc:                        # recorded: an iteration that is not accepted, for example
        row = {"ok": False, "error": f"{type(exc).__name__}: {str(exc)[:200]}"}
    peak = None
    with open("/proc/self/status", encoding="ascii") as f:
        for line in f:
            if line.startswith("VmHWM"):
                peak = int(line.split()[1]) / 1024
    print(json.dumps({"element_size_mm": float(size), "mode": mode, **row,
                      "elastic_s": round(clock.get("elastic", float("nan")), 2),
                      "run_s": round(time.perf_counter() - t0, 2), "peak_mib": peak}), flush=True)


if __name__ == "__main__":
    command = sys.argv[1] if len(sys.argv) > 1 else ""
    if command == "card2":
        card2()
    elif command == "strip":
        strip()
    elif command == "cube" and len(sys.argv) == 4:
        cube(sys.argv[2], sys.argv[3])
    else:
        raise SystemExit(__doc__)
