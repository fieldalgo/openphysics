# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""What the tests of Studio's 3D chain share: the outer surface of a mesh found without Studio's code."""

import numpy as np


def surface_of(mesh):
    """The outer faces of a mesh and the tetrahedron of each, found the slow way: a face is outer when one
    tetrahedron has it. Studio's own ``Surface`` is not used, so a test that compares with this is independent of it."""
    faces = np.asarray(mesh.outward_boundary_faces())
    owner_of = {}
    for index, tet in enumerate(np.asarray(mesh.tets)):
        for a, b, c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            owner_of.setdefault(frozenset((int(tet[a]), int(tet[b]), int(tet[c]))), []).append(index)
    owner = np.array([owner_of[frozenset(map(int, face))][0] for face in faces])
    assert all(len(owner_of[frozenset(map(int, face))]) == 1 for face in faces)
    return faces, owner
