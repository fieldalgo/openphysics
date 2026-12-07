# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Registered reduced-heat clauses that are not met, asserted as written (kept out of the batch).

R2 (four regions in a 2 x 2 checkerboard, k_i in [0.1, 10], h in [1, 100] on z1, a 1e6 W/m^3 source in
r1): the registration predicted exponential decay with N <= 40 and gated N <= 60 for a relative tolerance
of 1e-6 with the default max_basis. The greedy reaches max_basis 60 at a training bound of 4.0e-3, and
the build is refused. Diagnosis after the results: an X-weighted POD of the same 512 training snapshots
leaves 8.8e-5 of the energy at N = 60, so no linear space of that size reaches 1e-6 on this case.
"""
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.reduced_heat3d import build_reduced_steady_heat_3d

NAMES = ["r1", "r2", "r3", "r4"]


def checkerboard(n=16):
    box = box_mesh(1.0, 1.0, 0.25, n, n, n//4)
    centroid = box.nodes[box.tets].mean(axis=1)
    labels = (centroid[:, 0] > 0.5).astype(int) + 2*(centroid[:, 1] > 0.5).astype(int)
    return Mesh3D(box.nodes, box.tets, regions=labels, region_names=NAMES, tagged_faces=box.tagged_faces)


R2_RANGE = {"thermal_conductivity": {n: (0.1, 10.0) for n in NAMES}, "heat_transfer_coefficient": {"z1": (1.0, 100.0)}}
R2_SOURCE = {"r1": 1e6, "r2": 0.0, "r3": 0.0, "r4": 0.0}


def test_r2_reaches_the_tolerance_within_the_default_max_basis():
    mesh = checkerboard()
    model = build_reduced_steady_heat_3d(mesh, parameter_range=R2_RANGE,
                                         prescribed_temperature={int(i): 300.0 for i in mesh.boundary["z0"]},
                                         heat_source_density=R2_SOURCE, ambient_temperature={"z1": 290.0})
    assert model.reduced_basis_size <= 60
