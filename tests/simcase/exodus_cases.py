# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The Exodus cases of test_exodus_vtu.py: meshes M1-M3 with their variables, and the canonical arrays the
stored VTK and meshio readings are digests of (tests/simcase/data/exodus/readings.json)."""

import hashlib

import numpy as np

from test_mesh_formats import MESHES

TIMES = [0.0, 0.25, 1.5e-3 + 1 / 3]


def case(name):
    """``(mesh, times, point_data, cell_data)`` of mesh ``name``: two nodal and two element variables of seeded
    random float64 over three times, with one NaN and one subnormal value. The meshes are the frozen ones of
    test_mesh_formats (data/exodus/meshes_m1_m2.npz), the same on every platform."""
    mesh = MESHES[name]()
    rng = np.random.default_rng(20261220)
    steps, nodes, tets = len(TIMES), len(mesh.nodes), len(mesh.tetrahedra)
    point_data = {"temperature": rng.normal(300.0, 20.0, (steps, nodes)), "potential": rng.normal(0.0, 1e-3, (steps, nodes))}
    cell_data = {"von_mises": rng.normal(1e8, 1e7, (steps, tets)), "power_density": rng.normal(0.0, 1.0, (steps, tets))}
    point_data["temperature"][1, 3] = np.nan
    cell_data["power_density"][2, 5] = 5e-324
    return mesh, list(TIMES), point_data, cell_data


def digest(values, dtype):
    """sha256 of the C-ordered little-endian bytes of ``values`` as ``dtype`` (``<f8`` or ``<i8``)."""
    return hashlib.sha256(np.ascontiguousarray(np.asarray(values, dtype=dtype)).tobytes()).hexdigest()


def sorted_triples(faces):
    """Faces as sorted node triples, rows sorted: a winding- and order-free face set."""
    rows = np.sort(np.asarray(faces, dtype=np.int64).reshape(-1, 3), axis=1)
    return rows[np.lexsort(rows.T[::-1])] if len(rows) else rows
