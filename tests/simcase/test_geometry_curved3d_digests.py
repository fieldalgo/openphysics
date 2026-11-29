# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""G-RP2: slice 5's hand-offs and meshes, recorded before the region-point fix.

The fix for regions with no interior point among the five fixed candidates (review of #487,
finding 1) keeps those candidates first, so every document where they succeed must keep its
hand-off and its mesh bit for bit. This file records, before the fix, for G1c's 25 pull-request
seeds, the slice 5 SCOPE cases and the P6 coax at h = 0.2 m:

- the hand-off digest: SHA-256 of the region points, the facets, the points (pm-free metres) and
  the sizes passed to meshloom;
- the mesh digest: SHA-256 of the nodes and tetrahedra meshloom returns.

``geometry3d_slice5_digests.json`` was written once by ``python tests/simcase/test_geometry_curved3d_digests.py
--record`` at the commit that adds this file; the tests compare against it and never rewrite it.
"""

import hashlib
import json
import struct
import sys
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent))
import test_geometry_curved3d as T  # noqa: E402
from simcase.geometry_engine3d import build_mesh3d  # noqa: E402

DIGESTS = Path(__file__).with_name("geometry3d_slice5_digests.json")


def handoff_digest(ho) -> str:
    h = hashlib.sha256()
    for p in ho.points:
        h.update(struct.pack("<3d", *map(float, p)))
    h.update(repr(ho.facets).encode())
    h.update(repr(ho.locked).encode())
    h.update(repr(ho.region_points).encode())
    h.update(repr(sorted(ho.h.items()) if isinstance(ho.h, dict) else ho.h).encode())
    h.update(repr(ho.max_points).encode())
    return h.hexdigest()


def mesh_digest(mesh) -> str:
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(np.asarray(mesh.nodes, dtype=float)).tobytes())
    h.update(np.ascontiguousarray(np.asarray(mesh.tets, dtype=np.int64)).tobytes())
    h.update(repr(list(mesh.region_names)).encode())
    h.update(np.ascontiguousarray(np.asarray(mesh.regions, dtype=np.int64)).tobytes())
    return h.hexdigest()


def documents() -> dict:
    out = {f"G1c seed {s}": T.g1c_doc(s)[0] for s in range(0, 200, 8)}
    for case in sorted(T.SCOPE):
        out[f"SCOPE {case}"] = T.s1.doc(T.SCOPE[case], domain=(0, T.GRID[0], 0, T.GRID[1], 0, T.GRID[2]),
                                        background="bg", size="0.25 mm")
    out["P6 coax h 0.2"] = T.e6(0.2)
    return out


def digests(doc) -> dict:
    result = build_mesh3d(doc)
    return {"handoff": handoff_digest(result.handoff), "mesh": mesh_digest(result.mesh)}


def _meshable(doc) -> bool:
    try:
        build_mesh3d(doc)
    except Exception:          # a G1c seed whose every region is void, refused by name in G1c
        return False
    return True


NAMES = list(documents())


@pytest.mark.parametrize("name", NAMES)
def test_g_rp2_hand_offs_and_meshes_are_unchanged(name):
    recorded = json.loads(DIGESTS.read_text(encoding="utf-8"))
    doc = documents()[name]
    if recorded[name] is None:
        assert not _meshable(doc), f"{name}: refused when recorded, meshes now"
        return
    assert digests(doc) == recorded[name], name


if __name__ == "__main__" and sys.argv[1:] == ["--record"]:
    out = {}
    for name, doc in documents().items():
        out[name] = digests(doc) if _meshable(doc) else None
        print(name, out[name])
    DIGESTS.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n", encoding="utf-8")
