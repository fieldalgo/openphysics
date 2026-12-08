# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Registered retry of the MINRES iteration-growth gate with the velocity-block factor at drop 1e-6, fill 30.

The first growth gate failed on D2 (118, 145, 590 iterations at n = 4, 8, 16), and a diagnosis after that result
traced it to the incomplete factor. The new factor was registered after seeing D2, so D2 does not judge it. The
judgement case is the duct of aspect b = 0.75 (N1) at n = 4, 8 and 16. Its n = 16 mesh was hashed before any solve.
Every level runs in a fresh subprocess on one BLAS thread, with relative_tolerance = 1e-10.

Gates:
- 4': the restart-rule total at n = 16 is at most 3 times the total at n = 4.
- 4'': the first-call count at n = 16 is at most 2 times the first-call count at n = 8.
- At n = 16, the peak RSS is at most 4 GB and the true residual at most 1e-9.

Gates 1-3 at n = 4 and 8 are those of test_stokes3d_minres.test_agreement_with_the_direct_solve.
The old factor (drop 1e-4, fill 10) runs on the same cases for comparison. If it also met 4', N1 could not tell the
factors apart and the retry would be inconclusive, so that condition is asserted as well.
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

N16_HASHES = ("be786a150171a997dc0072ff7bd3d0e8be2861fcebde13b6b65263eb599201a0",
              "4a331f285716df76850bac60cbd75ee0e48d8be29ddf5bc81e1af2176909ac02",
              "67fef725844422c3fc543e52e588ed3668f4fea4e7b8f995cff9f21840f75fd6")

_CHILD = r"""
import json, resource, sys, time
import test_stokes3d_minres as m
from galerkin import _stokes3d_iterative as iterative
from galerkin.stokes3d import solve_stokes_3d
n, drop, fill = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
iterative.DROP_TOLERANCE, iterative.FILL_FACTOR = drop, fill
mesh, kwargs = m._duct(n, 0.75)
hashes = m._hashes(mesh)
start = time.perf_counter()
solve_stokes_3d(mesh, solver="minres", relative_tolerance=m.TOLERANCE, **kwargs)
print(json.dumps({"hashes": hashes, "total": iterative.LAST["iterations"], "calls": iterative.LAST["calls"],
                  "residual_2": iterative.LAST["residual"], "seconds": time.perf_counter() - start,
                  "peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024}))
"""


def run(n, drop, fill):
    here = str(Path(__file__).parent)
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([here, os.environ.get("PYTHONPATH", "")]),
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    done = subprocess.run([sys.executable, "-c", _CHILD, str(n), repr(drop), str(fill)], capture_output=True,
                          text=True, env=env, check=True)
    return json.loads(done.stdout.strip().splitlines()[-1])


@pytest.mark.slow
def test_iteration_growth_retry(record_property):
    import test_stokes3d_minres as m
    new = {n: run(n, 1e-6, 30) for n in (4, 8, 16)}
    old = {n: run(n, 1e-4, 10) for n in (4, 8, 16)}
    record_property("new_factor", new)
    record_property("old_factor", old)
    assert tuple(new[4]["hashes"]) == m.NEW_HASHES["N1 b0.75 n4"]
    assert tuple(new[8]["hashes"]) == m.NEW_HASHES["N1 b0.75 n8"]
    assert tuple(new[16]["hashes"]) == N16_HASHES
    assert old[16]["total"] > 3*old[4]["total"], ("inconclusive: the old factor meets 4' on N1", old)
    assert new[16]["total"] <= 3*new[4]["total"], new
    assert new[16]["calls"][0] <= 2*new[8]["calls"][0], new
    assert new[16]["peak_rss_mb"] <= 4096 and new[16]["residual_2"] <= 1e-9, new[16]
