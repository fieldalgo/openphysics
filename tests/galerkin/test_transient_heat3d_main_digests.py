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
blas-kernels CI job runs them; anywhere else the test is not defined (not skipped), because
there is no recorded value to compare with. The digests were generated on Linux x86_64 only, so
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
PINNED = (sys.platform == "linux" and platform.machine() == "x86_64" and KERNEL in RECORD["kernels"] and np.__version__ == RECORD["generator"]["numpy"]
          and scipy.__version__ == RECORD["generator"]["scipy"])
GRIDS = {"binary": np.arange(41) / 32.0, "geometric": np.concatenate([[0.0], np.geomspace(1e-3, 7, 40)])}


def _digests(times):
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    result = solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=times,
                                     initial_temperature=np.full(mesh.num_nodes, 300.0),
                                     prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 300.0}),
                                     heat_source_density=1e3)
    fields = next(iter(RECORD["kernels"].values()))["binary"]
    return {field: hashlib.sha256(np.ascontiguousarray(getattr(result, field), dtype="<f8").tobytes()).hexdigest()
            for field in fields}


if PINNED:
    def test_the_binary_and_geometric_grids_give_mains_bits():
        expected = RECORD["kernels"][KERNEL]
        for name, times in GRIDS.items():
            assert _digests(times) == expected[name], name
