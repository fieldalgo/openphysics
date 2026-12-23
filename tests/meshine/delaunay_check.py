# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent conforming-Delaunay check of a meshine TriMesh, on all elements and on each region's elements.

An interior edge is Delaunay when the cotangents of its two opposite angles sum to at least ``-tol`` times the
largest cotangent of the mesh; an edge with one triangle (the outer boundary, or a region interface seen from one
region) when its one opposite cotangent is. Checking each region's elements on their own makes every interface edge
a one-sided edge of each region, so each side's angle must be at most 90 degrees. This does not use meshine's code.
"""
import numpy as np

TOL = 1e-12


def cotangents(nodes, triangles):
    p = nodes[triangles]
    u = p[:, [1, 2, 0]] - p
    v = p[:, [2, 0, 1]] - p
    cross = u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0]
    return np.einsum("tkd,tkd->tk", u, v) / cross


def edge_values(nodes, triangles):
    """Per edge, its opposite cotangent (one triangle) or cotangent sum (two), relative to the largest |cotangent|."""
    c = cotangents(nodes, triangles)
    pairs = np.sort(np.stack([triangles[:, [1, 2, 0]], triangles[:, [2, 0, 1]]], -1), -1).reshape(-1, 2)
    edges, inverse = np.unique(pairs, axis=0, return_inverse=True)
    return np.bincount(inverse.ravel(), c.ravel(), minlength=len(edges)) / np.max(np.abs(c))


def bad_edges(nodes, triangles, tol=TOL):
    """Number of edges of ``triangles`` that are not conforming Delaunay."""
    if not len(triangles):
        return 0
    return int(np.sum(edge_values(nodes, triangles) < -tol))


def violations(mesh, tol=TOL):
    """(bad edges over all elements, bad edges summed over the regions' own elements)."""
    total = bad_edges(mesh.nodes, mesh.triangles, tol)
    regions = np.asarray(mesh.regions)
    per_region = sum(bad_edges(mesh.nodes, mesh.triangles[regions == r], tol) for r in np.unique(regions))
    return total, per_region


def worst(mesh):
    """The most negative relative edge value, over all elements and over each region's own elements (0 if none)."""
    regions = np.asarray(mesh.regions)
    values = [edge_values(mesh.nodes, mesh.triangles)]
    values += [edge_values(mesh.nodes, mesh.triangles[regions == r]) for r in np.unique(regions)]
    return float(min(0.0, *(v.min() for v in values if len(v))))
