# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D magnetostatics with solver="hx-pcg" against the direct solve: the pre-registered stage-1 gates
that were met (fixed before results; amendments A1 and A1b recorded before the registered runs).

H1, the T1 toroid in the Kuhn box (all walls): (a) max |B_hx - B_direct| <= 1e-10 max |B_direct|;
(b) the linkage and energy inductances within 1e-10; (c) the path is "hx-pcg" (no fallback).
Records: n = 14 B 7.0e-14, L 1.9e-14 / 2.5e-14, 48 iterations; n = 28 B 4.9e-13, L 1.8e-13 /
3.5e-13, 59 iterations; n = 42 B 1.6e-12, L 1.9e-14 / 9.1e-14, 72 iterations (357,702 free edges;
its direct reference takes 605 s and 10.2 GB, so it is in the documentation, not in this file).
(d) two fresh single-thread processes give the same B bytes, iterations, corrections and levels
(H1 n = 14; the H2 s = 1 check was met too, on its fallback path).
The H2 criterion (c) was not met at stage 1 (direct fallback); after the projected iteration and the
rounding floor it was met, with the other registered meshes, in test_magnetostatics3d_hx_floor.py.
"""
import json
import os
import subprocess
import sys
import textwrap

import pytest

from galerkin.magnetostatics3d import curl_current_density, solve_magnetostatics_3d
from magnetostatics3d_cases import BOX_WALLS, toroid_field, toroid_mesh

pytest.importorskip("pyamg")


def _compare(n):
    mesh = toroid_mesh(n)
    J = curl_current_density(mesh, toroid_field)
    d = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS)
    h = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, solver="hx-pcg")
    assert h.solver_info["path"] == "hx-pcg"
    dB = abs(h.magnetic_flux_density - d.magnetic_flux_density).max() / abs(d.magnetic_flux_density).max()
    assert dB <= 1e-10
    assert abs(h.source_work / d.source_work - 1) <= 1e-10
    assert abs(h.magnetic_energy / d.magnetic_energy - 1) <= 1e-10


def test_h1_toroid_n14():
    _compare(14)


@pytest.mark.slow
def test_h1_toroid_n28():
    _compare(28)


def test_d_two_fresh_single_thread_processes_agree_bitwise():
    code = textwrap.dedent("""
        import sys, json, hashlib, numpy as np
        sys.path[:0] = [p for p in sys.argv[1:]]
        from magnetostatics3d_cases import BOX_WALLS, toroid_field, toroid_mesh
        from galerkin.magnetostatics3d import curl_current_density, solve_magnetostatics_3d
        m = toroid_mesh(14)
        r = solve_magnetostatics_3d(m, current_density=curl_current_density(m, toroid_field),
                                    flux_walls=BOX_WALLS, solver="hx-pcg")
        i = r.solver_info
        print(json.dumps({"sha": hashlib.sha256(np.ascontiguousarray(r.magnetic_flux_density, dtype="<f8").tobytes()).hexdigest(),
                          "iterations": i["iterations"], "corrections": i["corrections"], "levels": i["levels"],
                          "path": i["path"]}))
    """)
    here = os.path.dirname(__file__)
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p),
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    runs = []
    for _ in range(2):
        out = subprocess.run([sys.executable, "-c", code, here, os.path.join(here, "..", "_support")],
                             capture_output=True, text=True, env=env, timeout=600)
        assert out.returncode == 0, out.stderr[-2000:]
        runs.append(json.loads(out.stdout.strip().splitlines()[-1]))
    assert runs[0] == runs[1] and runs[0]["path"] == "hx-pcg"
