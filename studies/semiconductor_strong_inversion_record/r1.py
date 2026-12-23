# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Gate R1 of the strong-inversion stopping rule (record): the G10 MOS strip at gates 1 and 2 V, levels 1, 2, 4."""
import sys, time
import numpy as np
sys.path.insert(0, 'tests/galerkin')
import test_semiconductor as T
cases = [tuple(float(x) for x in a.split(",")) for a in sys.argv[1:]] or [(3.9, 0.0)]
for eps_ox, phi_ms in cases:
    errors = {}
    for level in (1, 2, 4):
        t = time.time()
        try:
            mesh, sweep, interface = T.mos_solve(level, [1.0, 2.0], phi_ms, eps_ox)
        except Exception as exc:
            print(f"{eps_ox}/{phi_ms} level {level}: {type(exc).__name__}: {str(exc)[:220]}", flush=True)
            continue
        for g, r in zip((1.0, 2.0), sweep):
            err = abs(r.electric_potential[interface].mean() - T.mos_surface_potential_exact(g, phi_ms, eps_ox))
            errors.setdefault(g, []).append(err)
            s = r.solver
            print(f"{eps_ox}/{phi_ms} level {level} gate {g}: err {err:.3e} V its {s['iterations']} level_stop {s['level_stop']} "
                  f"refined {s['refined_steps']} ls {s['line_search_steps']} uncert {s['free_level_uncertainty']} islands {[(l['carrier'], l['nodes']) for l in s['free_levels']][:3]} "
                  f"{time.time()-t:.0f}s", flush=True)
    print(eps_ox, phi_ms, {g: ["%.2e" % e for e in v] for g, v in errors.items()}, flush=True)
