# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Report SHA-256 digests of the 3D transient heat result arrays against main 2b101aa's record.

studies/transient_heat3d_main_digests.json holds the digests this script printed on main 2b101aa
(before the factorization-cache change) under OPENBLAS_CORETYPE=Haswell and =Sandybridge with
OPENBLAS_L2_SIZE=2048 and one BLAS thread, on the machine and NumPy CPU dispatch it names. They
record bits, not accuracy, and they are not a CI gate: the arrays depend on the OpenBLAS kernel and
on NumPy's CPU dispatch (np.geomspace(1e-3, 7, 40) differs in 3 of 40 entries by 1 ulp between
its AVX-512 and AVX2 paths, so the geometric grid's input differs). A match is reported only
where the kernel, the dispatch and the library versions are the record's. The test suite checks
instead that exact-key grids perform the previous code's operations
(tests/galerkin/test_transient_heat3d_factorizations.py).

    OPENBLAS_CORETYPE=Haswell OPENBLAS_L2_SIZE=2048 OPENBLAS_NUM_THREADS=1 \\
        python studies/transient_heat3d_main_digests.py
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
for package in sorted((ROOT / "packages").iterdir()):
    if (package / "src").is_dir():
        sys.path.insert(0, str(package / "src"))

import numpy as np  # noqa: E402
import scipy  # noqa: E402
from numpy._core._multiarray_umath import __cpu_dispatch__, __cpu_features__  # noqa: E402

from galerkin import box_mesh  # noqa: E402
from galerkin.kernels import dirichlet_from_faces  # noqa: E402
from galerkin.transient_heat3d import solve_transient_heat_3d  # noqa: E402

RECORD = Path(__file__).with_name("transient_heat3d_main_digests.json")
GRIDS = {"binary": np.arange(41) / 32.0, "geometric": np.concatenate([[0.0], np.geomspace(1e-3, 7, 40)])}
FIELDS = ("temperature", "generated_heat_rate", "outward_prescribed_heat_rate", "outward_convective_heat_rate",
          "reaction_heat_rate", "heat_storage_rate", "residual_heat_rate", "stored_heat")


def digests():
    """{grid: {field: SHA-256 of the little-endian float64 bytes}} on box_mesh 4^3, Dirichlet 300 K on z0."""
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    out = {}
    for name, times in GRIDS.items():
        result = solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=times,
                                         initial_temperature=np.full(mesh.num_nodes, 300.0),
                                         prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 300.0}),
                                         heat_source_density=1e3)
        out[name] = {field: hashlib.sha256(np.ascontiguousarray(getattr(result, field), dtype="<f8").tobytes()).hexdigest()
                     for field in FIELDS}
    return out


def main():
    record = json.loads(RECORD.read_text(encoding="utf-8"))
    kernel = os.environ.get("OPENBLAS_CORETYPE")
    dispatch = [name for name in __cpu_dispatch__ if __cpu_features__.get(name)]
    generator = record["generator"]
    same_setting = (kernel in record["kernels"] and dispatch == generator["numpy_cpu_dispatch"]
                    and np.__version__ == generator["numpy"] and scipy.__version__ == generator["scipy"])
    now = digests()
    report = {"openblas_coretype": kernel, "numpy": np.__version__, "scipy": scipy.__version__,
              "numpy_cpu_dispatch": dispatch, "record_setting": same_setting, "digests": now}
    if kernel in record["kernels"]:
        stored = record["kernels"][kernel]
        report["fields_matching_the_record"] = {grid: sum(now[grid][f] == stored[grid][f] for f in FIELDS)
                                                for grid in GRIDS}
    print(json.dumps(report, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
