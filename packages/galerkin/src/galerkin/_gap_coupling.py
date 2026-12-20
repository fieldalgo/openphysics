# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Gap edges of a planar body facing a rigid isothermal wall across a gas gap.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules). galerkin.thermal_mechanical.solve_gap_coupled_thermoelasticity
uses it.

On each tagged boundary edge (a, b) with outward unit normal n, the gap at an endpoint is
g = g0 - u.n, held per edge endpoint, G (E, 2), so a node at a corner between two gap
edges carries one value per edge. The heat transfer coefficient is constant on each edge,
h = k_gas / mean(G[e]): the nodal P1 displacement differs between the two ends of an edge
at the element scale (where the exact gap may be uniform), and the edge mean filters it.
"""
import numpy as np
from scipy.spatial import cKDTree

#: two-point Gauss rule on [0, 1]
GAUSS_S = np.array([0.5 - 0.5 / np.sqrt(3.0), 0.5 + 0.5 / np.sqrt(3.0)])
GAUSS_W = np.array([0.5, 0.5])


class GapEdges:
    """The gap edges of one tag: nodes (E, 2), outward normals (E, 2), lengths (E,)."""

    def __init__(self, mesh, tag, gas_conductivity, initial_gap, wall_temperature):
        edges = np.asarray(mesh.boundary_edges[tag], dtype=np.int64).reshape(-1, 2)
        p = np.asarray(mesh.nodes, dtype=float)
        tris = np.asarray(mesh.triangles, dtype=np.int64)
        owner = {}
        for t, tri in enumerate(tris):
            for j in range(3):
                key = frozenset((int(tri[j]), int(tri[(j + 1) % 3])))
                owner.setdefault(key, []).append(int(tri[(j + 2) % 3]))
        normals = np.empty((len(edges), 2))
        for e, (a, b) in enumerate(edges):
            third = owner.get(frozenset((int(a), int(b))), [])
            if len(third) != 1:
                raise ValueError(f"gap_conductance tag {tag!r}: edge ({a}, {b}) is not an exterior edge of one triangle")
            d = p[b] - p[a]
            n = np.array([d[1], -d[0]]) / np.hypot(d[0], d[1])
            if np.dot(n, p[third[0]] - p[a]) > 0:
                n = -n
            normals[e] = n
        self.tag = tag
        self.edges = edges
        self.normals = normals
        self.start = p[edges[:, 0]]
        self.vector = p[edges[:, 1]] - p[edges[:, 0]]
        self.length = np.hypot(self.vector[:, 0], self.vector[:, 1])
        self.gas_conductivity = gas_conductivity
        self.initial_gap = initial_gap
        self.wall_temperature = wall_temperature
        self._tree = cKDTree(self.start + 0.5 * self.vector)

    def gap_of(self, displacement):
        """Endpoint gaps (E, 2): g0 - u(node).n of each edge, for nodal displacement (N, 2)."""
        u = np.asarray(displacement, dtype=float)
        un = np.einsum('ejc,ec->ej', u[self.edges], self.normals)
        return self.initial_gap - un

    def locate(self, points):
        """Edge index and parameter s of each point (Q, 2) lying on one of the edges."""
        points = np.asarray(points, dtype=float)
        k = min(4, len(self.edges))
        _, candidates = self._tree.query(points, k=k)
        candidates = np.asarray(candidates).reshape(len(points), k)
        rel = points[:, None, :] - self.start[candidates]
        vec = self.vector[candidates]
        s = np.clip(np.einsum('qkc,qkc->qk', rel, vec) / np.einsum('qkc,qkc->qk', vec, vec), 0.0, 1.0)
        distance = np.hypot(*(rel - s[..., None] * vec).transpose(2, 0, 1))
        best = np.argmin(distance, axis=1)
        rows = np.arange(len(points))
        edge, s, off = candidates[rows, best], s[rows, best], distance[rows, best]
        if np.any(off > 1e-9 * self.length[edge]):
            raise ValueError(f"gap_conductance tag {self.tag!r}: a boundary point is not on a gap edge")
        return edge, s

    @staticmethod
    def edge_gap(gap):
        """The gap of each edge (E,): the mean of its endpoint gaps, exact where both ends agree."""
        g = np.asarray(gap, dtype=float)
        return 0.5 * (g[:, 0] + g[:, 1])

    def coefficient(self, gap):
        """The convection callback h(points, normals) = k_gas / g for endpoint gaps (E, 2)."""
        coefficient = self.gas_conductivity / self.edge_gap(gap)

        def h(points, normals):
            edge, _ = self.locate(points)
            return coefficient[edge]
        return h

    def nodal_heat(self, gap, temperature, num_nodes):
        """Nodal heat (N,) of the edges for the gap (E, 2): the Gauss integral of h (T - T_wall) phi_i."""
        t = np.asarray(temperature, dtype=float)[self.edges]
        out = np.zeros(num_nodes)
        h = self.gas_conductivity / self.edge_gap(gap)
        for s, w in zip(GAUSS_S, GAUSS_W):
            flux = h * (t[:, 0] + s * (t[:, 1] - t[:, 0]) - self.wall_temperature) * w * self.length
            np.add.at(out, self.edges[:, 0], (1.0 - s) * flux)
            np.add.at(out, self.edges[:, 1], s * flux)
        return out
