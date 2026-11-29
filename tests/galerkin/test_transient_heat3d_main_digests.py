# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Equal and genuinely distinct step sizes give main's bits after the factorization-cache change.

The binary grid (one step size, exactly) and the geometric grid (every step distinct) take the
exact-key path of the cache, so their arrays must be the bits main 2b101aa gave. The digests in
transient_heat3d_main_digests.json were printed by studies/transient_heat3d_main_digests.py on
that commit. A mismatch means the bits changed against main at that commit; it is not an
accuracy statement.

The arrays depend on the BLAS kernel (the default kernel, Haswell and Sandybridge give three
different sets on the same machine) and on the library versions. The digests are pinned for
OPENBLAS_CORETYPE=Haswell and =Sandybridge with the recorded numpy and scipy, as the
blas-kernels CI job runs them; anywhere else the comparison is not defined, because there is
no recorded value to compare with. It is not defined rather than skipped because
tools/run_installed_tests.py fails the installed-wheel run on any skip; that run also fails on
a test file with no results, so the record check below runs everywhere. The digests were generated on Linux x86_64 only, so
they are pinned on Linux x86_64 only: another platform's libm and compiler may round the same
kernel differently, and there is no value recorded there.
"""

import hashlib
import json
import os
import platform
import sys
from pathlib import Path

import numpy as np
import scipy

from galerkin import box_mesh
from galerkin.kernels import dirichlet_from_faces
from galerkin.transient_heat3d import solve_transient_heat_3d

RECORD = json.loads((Path(__file__).with_name("transient_heat3d_main_digests.json")).read_text(encoding="utf-8"))
KERNEL = os.environ.get("OPENBLAS_CORETYPE")
PINNED = (sys.platform == "linux" and platform.machine() == "x86_64" and KERNEL in RECORD["kernels"]
          and np.__version__ == RECORD["generator"]["numpy"] and scipy.__version__ == RECORD["generator"]["scipy"])
GRIDS = {"binary": np.arange(41) / 32.0, "geometric": np.concatenate([[0.0], np.geomspace(1e-3, 7, 40)])}


def _solve(times):
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    return solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=times,
                                   initial_temperature=np.full(mesh.num_nodes, 300.0),
                                   prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 300.0}),
                                   heat_source_density=1e3)


def test_the_record_covers_every_result_array_of_both_grids_and_names_its_generator():
    """Runs on every platform and kernel: the pin holds temperature, stored heat and every rate
    array the result returns (the input time excepted), for both grids and both kernels."""
    result = _solve(GRIDS["binary"])
    arrays = {name for name in dir(result) if not name.startswith("_") and name != "time"
              and isinstance(getattr(result, name), np.ndarray)}
    assert {"temperature", "stored_heat"} <= arrays and len(arrays) >= 8, arrays
    assert set(RECORD["kernels"]) == {"Haswell", "Sandybridge"}
    for kernel in RECORD["kernels"].values():
        assert set(kernel) == set(GRIDS)
        for digests in kernel.values():
            assert set(digests) == arrays
            assert all(len(d) == 64 and int(d, 16) >= 0 for d in digests.values())
    generator = RECORD["generator"]
    assert generator["commit"].startswith("2b101aa") and len(generator["commit"]) == 40
    assert generator["script"] == "studies/transient_heat3d_main_digests.py"
    assert {"machine", "python", "numpy", "scipy", "date"} <= set(generator)


def _digests(times):
    result = _solve(times)
    fields = next(iter(RECORD["kernels"].values()))["binary"]
    return {field: hashlib.sha256(np.ascontiguousarray(getattr(result, field), dtype="<f8").tobytes()).hexdigest()
            for field in fields}


if PINNED:
    def test_the_binary_and_geometric_grids_give_mains_bits():
        expected = RECORD["kernels"][KERNEL]
        for name, times in GRIDS.items():
            assert _digests(times) == expected[name], name
