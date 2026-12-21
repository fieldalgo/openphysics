# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""disk_mesh and layered_annulus_mesh keep their output when called as before.

The digests below were computed from these functions before they took a ``diagonals`` keyword. The integer arrays
(triangles, regions, boundary nodes and edges) are hashed byte for byte; the node coordinates come from cos and sin,
whose last bits may differ between platforms' maths libraries, so they are hashed after rounding to 1e-10 of the
mesh's outer radius.
"""

import hashlib

import numpy as np
import pytest
from galerkin.mesh import disk_mesh, layered_annulus_mesh

CASES = [
    ("disk", ([20e-3, 24e-3, 25e-3], [8, 4, 2], 96, ["rotor_iron", "magnet", "rotor_gap"]),
     "DISK0"),
    ("disk", ([1.0], 3, 7, None), "DISK1"),
    ("disk", ((4, 8, 24), (4, 4, 16), 32, None), "DISK2"),
    ("annulus", (25e-3, [26e-3, 30e-3, 40e-3], [2, 4, 5], 96, ["stator_gap", "band", "yoke"]), "ANN0"),
    ("annulus", (1.0, [2.0], 1, 5, None), "ANN1"),
    ("annulus", (0.5, [0.7, 1.3], [3, 2], 384, None), "ANN2"),
]


def digest(mesh):
    h = hashlib.sha256()
    scale = float(np.abs(mesh.nodes).max())
    nodes = np.rint(mesh.nodes/(1e-10*scale)).astype(np.int64)
    for a in (nodes, mesh.triangles.astype(np.int64), mesh.regions.astype(np.int64)):
        a = np.ascontiguousarray(a)
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    for key in sorted(mesh.boundary):
        h.update(key.encode())
        h.update(np.ascontiguousarray(mesh.boundary[key], dtype=np.int64).tobytes())
        h.update(np.ascontiguousarray(mesh.boundary_edges[key], dtype=np.int64).tobytes())
    h.update(repr(list(mesh.region_names)).encode())
    return h.hexdigest()


def build(kind, args):
    return (disk_mesh if kind == "disk" else layered_annulus_mesh)(*args)


@pytest.mark.parametrize("kind, args, expected", CASES, ids=[c[2] for c in CASES])
def test_default_polar_meshes_are_unchanged(kind, args, expected):
    assert digest(build(kind, args)) == DIGESTS[expected]


DIGESTS = {
    "DISK0": "88db36379f9cd13cfc2e649979b70db8eb6342e4820bbf7c5b3f19eedf7ea916",
    "DISK1": "16dd4c26c1f96f4d74aa87c7a63b284f752122d6f9f5fc435bc08c012a2eedb0",
    "DISK2": "92a3aec77e35341e4fababe871d9dcf86b5363eca24ed12a61fee8e70bfb0d12",
    "ANN0": "ebe149ee71af89930df142376d39f13c351a81537744348d49194d8db9ae367f",
    "ANN1": "bede743e26019b6390de580320ac0d5c2420217a2b37a3f055524de2ed259b8f",
    "ANN2": "abf4c5bb4cdc1ae54ec6aeac88e129c8528352186a09cd9ce012afb954482d68",
}
