# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Registered attempt on the MINRES iteration-growth gate with the exact scalar factor for the velocity block.

The growth gate failed with the incomplete factor at drop 1e-4, fill 10 (D2: 118, 145, 590 at n = 4, 8, 16), and
its retry at drop 1e-6, fill 30 also failed (N1: 129, 163, 467). A diagnosis after those results found flat
counts with the exact component Laplacian. This attempt factors the same mu-weighted scalar P2 stiffness with drop
tolerance 0 and fill factor 1000; the system keeps the symmetric-gradient viscous term, and everything else is
unchanged. The judgement case is the duct of aspect b = 0.75 (N1) at n = 4, 8 and 16; memory is judged on the
square duct (D1 b = 1) at n = 16. Mesh hashes were recorded before any solve with this factor.

Every solve runs in a child process started by a wrapper process that starts only that child; the peak RSS is the
wrapper's RUSAGE_CHILDREN ru_maxrss (KiB on Linux) / 1024**2, in GiB. The child limits its address space to 12 GiB;
a child that dies for memory makes the attempt not evaluable (not a failed gate). One BLAS thread,
np.random.seed(0) before each solve, relative_tolerance 1e-10 with the restart rule.

Gates:
- discrimination: with the old factor, the N1 total at n = 16 is more than 3 times the total at n = 4; otherwise N1
  cannot tell the factors apart and the attempt is not evaluable;
- every factor of the new run has nnz(L) / nnz(S) < 500 (the fill cap never limits it);
- 4': the restart-rule total at n = 16 is at most 3 times the total at n = 4;
- 4'': the first-call count at n = 16 is at most 2 times the first-call count at n = 8;
- the true residual is at most 1e-9 at every level;
- D1 b = 1, n = 16: peak RSS at most 4 GiB, and converged.
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from process_memory import child_env

N1_N16 = ("be786a150171a997dc0072ff7bd3d0e8be2861fcebde13b6b65263eb599201a0",
          "4a331f285716df76850bac60cbd75ee0e48d8be29ddf5bc81e1af2176909ac02",
          "67fef725844422c3fc543e52e588ed3668f4fea4e7b8f995cff9f21840f75fd6")
D1_B1_N16 = ("979f09a04f3ad170a382e5ca4c9f20d7a955b20eedf95ed9d47d214c0dbcb563",
             "588a730c069c97b66de82065f936e21449ffb0a9f96e7b35d251054e4c7396a4",
             "86dc0393f6be6c49d7402526bae6978bb80f0204e9391ab83422c4a717677640")
NEW, OLD = (0.0, 1000), (1e-4, 10)

_CHILD = r"""
import json, resource, sys, time
resource.setrlimit(resource.RLIMIT_AS, (12*1024**3, 12*1024**3))
import numpy as np
import test_stokes3d as d1, test_stokes3d_minres as m
from galerkin import _stokes3d_iterative as iterative
from galerkin.stokes3d import solve_stokes_3d
case, n, drop, fill = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
iterative.DROP_TOLERANCE, iterative.FILL_FACTOR = drop, fill
if case == "N1":
    mesh, kwargs = m._duct(n, 0.75)
else:
    mesh = d1.duct_mesh(n, 1.0)
    kwargs = dict(dynamic_viscosity=d1.MU, prescribed_velocity=d1.DUCT_WALLS, traction=d1.duct_traction(1.0))
hashes = m._hashes(mesh)
np.random.seed(0)
start = time.perf_counter()
solve_stokes_3d(mesh, solver="minres", relative_tolerance=m.TOLERANCE, **kwargs)
print(json.dumps({"hashes": hashes, "factor": [iterative.DROP_TOLERANCE, iterative.FILL_FACTOR],
                  "total": iterative.LAST["iterations"], "calls": iterative.LAST["calls"],
                  "factors": iterative.LAST["factors"], "residual_2": iterative.LAST["residual"],
                  "seconds": time.perf_counter() - start}))
"""

_WRAPPER = r"""
import json, resource, subprocess, sys
done = subprocess.run([sys.executable, "-c"] + sys.argv[1:], capture_output=True, text=True)
rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/1024**2
print(json.dumps({"returncode": done.returncode, "peak_rss_gib": rss, "stdout": done.stdout[-4000:],
                  "stderr": done.stderr[-4000:]}))
"""


def run(case, n, factor):
    env = child_env()  # process_memory's folder, which test_stokes3d imports
    env.update(PYTHONPATH=os.pathsep.join([str(Path(__file__).parent), env["PYTHONPATH"]]),
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    done = subprocess.run([sys.executable, "-c", _WRAPPER, _CHILD, case, str(n), repr(factor[0]), str(factor[1])],
                          capture_output=True, text=True, env=env, check=True)
    wrapped = json.loads(done.stdout.strip().splitlines()[-1])
    if wrapped["returncode"] != 0:
        memory = wrapped["returncode"] < 0 or "MemoryError" in wrapped["stderr"]
        label = "not run (memory): not evaluable" if memory else "child failed"
        pytest.fail(f"{label}: {case} n = {n} {factor}: {wrapped['stderr'][-1500:]}")
    row = json.loads(wrapped["stdout"].strip().splitlines()[-1])
    row["peak_rss_gib"] = wrapped["peak_rss_gib"]
    return row


@pytest.mark.slow
def test_exact_scalar_factor(record_property):
    import test_stokes3d_minres as m
    old = {n: run("N1", n, OLD) for n in (4, 16)}
    record_property("old_factor", old)
    new = {n: run("N1", n, NEW) for n in (4, 8, 16)}
    record_property("new_factor", new)
    square = run("D1", 16, NEW)
    record_property("square_duct_n16", square)
    assert tuple(old[4]["hashes"]) == tuple(new[4]["hashes"]) == m.NEW_HASHES["N1 b0.75 n4"]
    assert tuple(new[8]["hashes"]) == m.NEW_HASHES["N1 b0.75 n8"]
    assert tuple(old[16]["hashes"]) == tuple(new[16]["hashes"]) == N1_N16
    assert tuple(square["hashes"]) == D1_B1_N16
    assert old[16]["total"] > 3*old[4]["total"], ("not evaluable: the old factor meets 4' on N1", old)
    for row in (*new.values(), square):
        assert all(nnz_l < 500*nnz_s for nnz_s, nnz_l in row["factors"]), row["factors"]
    assert new[16]["total"] <= 3*new[4]["total"], new
    assert new[16]["calls"][0] <= 2*new[8]["calls"][0], new
    assert all(row["residual_2"] <= 1e-9 for row in new.values()), new
    assert square["peak_rss_gib"] <= 4 and square["residual_2"] <= 1e-9, square
