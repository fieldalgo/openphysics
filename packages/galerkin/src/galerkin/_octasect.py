"""A Mesh3D split into eight: the finer mesh of the rest onset's extrapolation (galerkin.buoyant_flow3d).

The same split as simcase's mesh check (simcase.buoyant3d_mesh_check.octasect), which imports only the public API."""

import numpy as np

from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D


def octasect(mesh):
    """``mesh`` (galerkin.Mesh3D) with every tetrahedron cut into eight at its edge midpoints: the nodes are the P2
    nodes of ``mesh``, the inner octahedron split along its shortest diagonal; tagged and interior faces are cut into
    four, regions kept."""
    q = QuadraticMesh3D(mesh)
    nodes, t10 = np.asarray(q.nodes, dtype=float), np.asarray(q.tets, dtype=np.int64)
    v0, v1, v2, v3, m01, m12, m20, m03, m13, m23 = t10.T
    corners = [np.column_stack(c) for c in ((v0, m01, m20, m03), (v1, m12, m01, m13), (v2, m20, m12, m23),
                                            (v3, m03, m23, m13))]
    diagonals = np.column_stack([np.linalg.norm(nodes[a] - nodes[b], axis=1)
                                 for a, b in ((m01, m23), (m12, m03), (m20, m13))])
    choice = np.argmin(diagonals, axis=1)
    inner = np.zeros((len(t10), 4, 4), dtype=np.int64)
    for c, (a, b, ring) in enumerate(((m01, m23, (m12, m20, m03, m13)), (m12, m03, (m01, m13, m23, m20)),
                                      (m20, m13, (m01, m12, m23, m03)))):
        chosen = choice == c
        for i in range(4):
            inner[chosen, i] = np.column_stack([a, b, ring[i], ring[(i + 1) % 4]])[chosen]
    tets = np.concatenate([np.stack(corners, axis=1), inner], axis=1).reshape(-1, 4)
    x = nodes[tets]
    signed = np.einsum("ij,ij->i", x[:, 1] - x[:, 0], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]))
    y = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.tets)]
    wanted = np.repeat(np.sign(np.einsum("ij,ij->i", y[:, 1] - y[:, 0],
                                         np.cross(y[:, 2] - y[:, 0], y[:, 3] - y[:, 0]))), 8)
    flip = np.sign(signed) != wanted
    tets[flip] = tets[flip][:, [1, 0, 2, 3]]

    def quartered(faces):
        f0, f1, f2, f3, f4, f5 = np.asarray(q.lift_faces(np.asarray(faces)), dtype=np.int64).T
        return np.concatenate([np.column_stack(c) for c in ((f0, f3, f5), (f3, f1, f4), (f5, f4, f2), (f3, f4, f5))])
    tagged = {tag: quartered(f) for tag, f in mesh.tagged_faces.items()}
    interior = {tag: quartered(f) for tag, f in (getattr(mesh, "interior_faces", None) or {}).items()}
    return Mesh3D(nodes.copy(), tets, regions=np.repeat(np.asarray(mesh.regions), 8),
                  region_names=list(mesh.region_names), tagged_faces=tagged, interior_faces=interior or None)
