# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Straight-sided, ten-node tetrahedra with globally shared edge midpoints."""

from types import MappingProxyType

import numpy as np

from .core.checks import readonly_copy
from .mesh3d import Mesh3D

__all__ = ["QuadraticMesh3D", "TET10_EDGES"]

# The first three edges are also the tri6 ordering for an oriented corner triple.
TET10_EDGES = np.array([(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)])
TET10_EDGES.flags.writeable = False
_TRI_EDGES = TET10_EDGES[:3]


class QuadraticMesh3D:
    """A straight-sided P2 mesh lifted from an oriented linear tetrahedral mesh.

    Original vertex IDs precede the midpoints of unique edges sorted by their
    endpoint IDs. A tetrahedron lists vertices 0,1,2,3 then midpoints of edges
    01,12,20,03,13,23. An outward-wound face lists 0,1,2 then 01,12,20.
    Coincident vertices on distinct material traces retain distinct IDs.
    ``tagged_faces`` and ``interior_faces`` hold the lifted (F, 6) faces.
    """

    @classmethod
    def from_mesh(cls, mesh: Mesh3D) -> "QuadraticMesh3D":
        """Snapshot a Mesh3D with metre coordinates and append its edge midpoints."""
        return cls(mesh)

    def __init__(self, mesh: Mesh3D):
        if not isinstance(mesh, Mesh3D):
            raise TypeError("QuadraticMesh3D requires a galerkin.Mesh3D")
        mesh.check()
        if not np.isfinite(mesh.nodes).all():
            raise ValueError("quadratic mesh coordinates must be finite")
        # Keep the linear geometry and material tags consistent with the lifted
        # mesh even if the caller subsequently edits the original Mesh3D.
        self.linear_mesh = Mesh3D(
            readonly_copy(mesh.nodes), mesh.tets.copy(),
            boundary={k: readonly_copy(v) for k, v in mesh.boundary.items()},
            regions=None if mesh.regions is None else readonly_copy(mesh.regions),
            region_names=mesh.region_names,
            tagged_faces={k: readonly_copy(v) for k, v in mesh.tagged_faces.items()},
            interfaces={k: readonly_copy(v) for k, v in mesh.interfaces.items()},
            interface_names=mesh.interface_names,
            interior_faces={k: readonly_copy(v) for k, v in mesh.interior_faces.items()})
        linear = self.linear_mesh
        linear.tets.flags.writeable = False
        pairs = np.sort(linear.tets[:, TET10_EDGES].reshape(-1, 2), axis=1)
        self.edges, inverse = np.unique(pairs, axis=0, return_inverse=True)
        self._edge_keys = self.edges[:, 0] * np.int64(linear.num_nodes) + self.edges[:, 1]
        a, b = linear.nodes[self.edges.T]
        with np.errstate(over="ignore"):
            midpoints = (a + b) / 2
        overflow = ~np.isfinite(midpoints)
        midpoints[overflow] = a[overflow] / 2 + b[overflow] / 2
        if np.any(np.all(midpoints == a, axis=1) | np.all(midpoints == b, axis=1)):
            raise ValueError("a quadratic tetrahedron edge midpoint coincides with an endpoint "
                             "at the supplied coordinate precision")
        self.nodes = np.vstack((linear.nodes, midpoints))
        self.tets = np.column_stack((linear.tets, linear.num_nodes + inverse.reshape(-1, 6)))
        faces = {tag: self.lift_faces(f) for tag, f in linear.tagged_faces.items()}
        interior = {tag: self.lift_faces(f) for tag, f in linear.interior_faces.items()}
        boundary = {tag: np.unique(f) for tag, f in faces.items()}
        if linear.boundary and not faces:
            # A node-only boundary may describe a line or a single vertex.
            # Promote only edges which actually lie on the exterior.
            exterior_edges = self.lift_faces(linear.boundary_faces())[:, 3:]
            exterior_edge_ids = np.unique(exterior_edges) - linear.num_nodes
            for tag, ids in linear.boundary.items():
                if ids.ndim != 1 or np.any((ids < 0) | (ids >= linear.num_nodes)):
                    raise ValueError(f"invalid node IDs in boundary {tag!r}")
                selected = np.isin(self.edges[exterior_edge_ids], ids).all(axis=1)
                boundary[tag] = np.union1d(ids, linear.num_nodes + exterior_edge_ids[selected])
        for array in (self.edges, self.nodes, self.tets, *faces.values(), *interior.values(), *boundary.values()):
            array.flags.writeable = False
        self.tagged_faces = MappingProxyType(faces)
        self.interior_faces = MappingProxyType(interior)
        self.boundary = MappingProxyType(boundary)

    def lift_faces(self, triangles):
        """Append edge nodes to integer corner triples (F, 3), preserving winding."""
        faces = np.asarray(triangles)
        if (faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in "iu"
                or np.any(faces < 0) or np.any(faces >= self.linear_mesh.num_nodes)):
            raise ValueError("faces must be an (F, 3) array of valid vertex IDs")
        faces = faces.astype(np.intp, copy=False)
        pairs = np.sort(faces[:, _TRI_EDGES], axis=2)
        keys = pairs[:, :, 0] * np.int64(self.linear_mesh.num_nodes) + pairs[:, :, 1]
        mids = np.searchsorted(self._edge_keys, keys)
        if np.any(mids >= len(self.edges)) or np.any(self._edge_keys[mids] != keys):
            raise ValueError("a face edge does not belong to the linear mesh")
        return np.column_stack((faces, self.linear_mesh.num_nodes + mids))

    @property
    def num_nodes(self) -> int:
        """Number of vertex and midpoint nodes."""
        return len(self.nodes)

    @property
    def num_tets(self) -> int:
        """Number of quadratic tetrahedra."""
        return len(self.tets)
