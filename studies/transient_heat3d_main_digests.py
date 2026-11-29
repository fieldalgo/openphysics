# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Print SHA-256 digests of the 3D transient heat result arrays for the binary and geometric grids.

The digests in tests/galerkin/transient_heat3d_main_digests.json were printed by this script on
main 2b101aa (before the factorization-cache change of #488) under OPENBLAS_CORETYPE=Haswell and
=Sandybridge with OPENBLAS_L2_SIZE=2048 and one BLAS thread, as the blas-kernels CI job runs.
They pin bits, not accuracy: the arrays depend on the BLAS kernel and the library versions.

    OPENBLAS_CORETYPE=Haswell OPENBLAS_L2_SIZE=2048 OPENBLAS_NUM_THREADS=1 \
        python studies/transient_heat3d_main_digests.py
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
for package in sorted((ROOT / "packages").iterdir()):
    if (package / "src").is_dir():
        sys.path.insert(0, str(package / "src"))

import numpy as np  # noqa: E402

from galerkin import box_mesh  # noqa: E402
from galerkin.kernels import dirichlet_from_faces  # noqa: E402
from galerkin.transient_heat3d import solve_transient_heat_3d  # noqa: E402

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


if __name__ == "__main__":
    print(json.dumps(digests(), indent=1, sort_keys=True))
