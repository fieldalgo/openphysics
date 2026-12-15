# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""solve_electric3d's exterior faces, vectorized: the same faces and windings as the per-face loop they
replace, on a mesh whose conducting part is a sub-mesh (an insulating region leaves faces between the
regions exterior only there), so that the electric solve is unchanged bit for bit."""
import numpy as np

from galerkin.mesh3d import box_mesh

from simcase.joule3d import _exterior_faces


def loop(sub_tets, xyz):
    """The loop of solve_electric3d before it was vectorized, kept as the reference."""
    opposite = ((1, 2, 3, 0), (0, 3, 2, 1), (0, 1, 3, 2), (0, 2, 1, 3))
    count, wound = {}, {}
    for t in sub_tets:
        for a, b, c, d in opposite:
            f = (t[a], t[b], t[c])
            key = tuple(sorted(f))
            count[key] = count.get(key, 0) + 1
            p0, p1, p2 = xyz[list(f)]
            out = np.dot(np.cross(p1 - p0, p2 - p0), xyz[t[d]] - p0) < 0
            wound[key] = f if out else (f[0], f[2], f[1])
    exterior = {k for k, n in count.items() if n == 1}
    return exterior, {k: wound[k] for k in exterior}


def test_the_exterior_faces_are_the_loops():
    mesh = box_mesh(2.0, 1.0, 0.5, 6, 3, 2)
    rng = np.random.default_rng(3)
    nodes = np.asarray(mesh.nodes, dtype=float) + rng.normal(scale=0.02, size=(mesh.num_nodes, 3))
    tets = np.asarray(mesh.tets, dtype=np.int64)
    keep = nodes[tets].mean(axis=1)[:, 0] < 1.3                  # the conducting part, a sub-mesh
    used = np.unique(tets[keep])
    local = np.full(len(nodes), -1, dtype=np.int64)
    local[used] = np.arange(len(used))
    sub, xyz = local[tets[keep]], nodes[used]
    exterior, wound = _exterior_faces(sub, xyz)
    ref_exterior, ref_wound = loop(sub, xyz)
    assert exterior == ref_exterior and len(exterior) > 0
    assert {k: wound[k] for k in exterior} == {k: tuple(int(x) for x in v) for k, v in ref_wound.items()}
    assert [wound[k] for k in sorted(exterior)] == [tuple(int(x) for x in ref_wound[k]) for k in sorted(ref_exterior)]
