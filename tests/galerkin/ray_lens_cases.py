# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A glass ellipsoid (or sphere) in a box of air: meshes, a bundle of rays, and their exact paths without a mesh.

The box [-1, 1]^3 is cut into n^3 cubes of six tetrahedra; the cube |x|_inf = 1/2 is drawn onto the sphere of radius
1/2, fading out to the box and to the centre, and everything is then scaled along the axes. Vertices of the surface
lie on it exactly. ``jitter`` moves the grid's vertices first, within the surface where they belong to it.
"""
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh, tag_faces_by_node_sets

RADIUS, GLASS = 0.5, 1.5
#: distance of the paraxial focus of the sphere from its centre, n R / (2 (n - 1))
FOCUS = GLASS * RADIUS / (2 * (GLASS - 1))


def lens_mesh(n, scale=(1.0, 1.0, 1.0), jitter=0.0, seed=1):
    box = box_mesh(2.0, 2.0, 2.0, n, n, n)
    x = box.nodes - 1.0
    inside = (np.abs(x[box.tets].mean(axis=1)).max(axis=1) < RADIUS).astype(int)
    if jitter:
        move = np.random.default_rng(seed).uniform(-jitter, jitter, x.shape) * 2.0 / n
        fixed = np.isclose(np.abs(x), RADIUS) | np.isclose(np.abs(x), 1.0)
        x = np.where(fixed, x, x + move)
    rho, r = np.abs(x).max(axis=1), np.linalg.norm(x, axis=1)
    pull = np.where(rho <= RADIUS, rho / RADIUS, (1.0 - rho) / (1.0 - RADIUS))
    x = x * (1.0 - pull + pull * np.divide(rho, r, out=np.ones_like(r), where=r > 0))[:, None]
    mesh = Mesh3D(x * np.asarray(scale), box.tets, box.boundary, regions=inside, region_names=["air", "glass"])
    assert mesh.volumes().min() > 0
    mesh.tagged_faces = tag_faces_by_node_sets(mesh, box.boundary)
    return mesh


def bundle(count=40, seed=7):
    """Rays from x = -0.9 towards the lens, at most R/2 off the axis at x = 0, tilted by up to 0.05."""
    rng = np.random.default_rng(seed)
    radius, angle = 0.5 * RADIUS * np.sqrt(rng.uniform(0, 1, count)), rng.uniform(0, 2 * np.pi, count)
    d = np.column_stack([np.ones(count), rng.uniform(-0.05, 0.05, (count, 2))])
    centre = np.column_stack([np.zeros(count), radius * np.cos(angle), radius * np.sin(angle)])
    return centre - 0.9 * d, d / np.linalg.norm(d, axis=1)[:, None]


def exact_trace(x, d, scale=(1.0, 1.0, 1.0)):
    """Position and direction after the two refractions, from the quadratic of each intersection."""
    s = np.asarray(scale) * RADIUS

    def refract(d, normal, ratio):
        c = np.sum(d * normal, axis=1)[:, None]
        return ratio * d + (np.sqrt(1 - ratio ** 2 * (1 - c ** 2)) - ratio * c) * normal

    def crossing(x, d, sign):
        a, b, c = np.sum((d / s) ** 2, 1), np.sum(x * d / s ** 2, 1), np.sum((x / s) ** 2, 1) - 1
        return x + ((-b + sign * np.sqrt(b * b - a * c)) / a)[:, None] * d

    def outward(x):
        n = x / s ** 2
        return n / np.linalg.norm(n, axis=1)[:, None]
    x = crossing(x, d, -1)
    d = refract(d, -outward(x), 1 / GLASS)
    x = crossing(x, d, +1)
    return x, refract(d, outward(x), GLASS)


def at_plane(x, d, plane=FOCUS):
    return x + ((plane - x[:, 0]) / d[:, 0])[:, None] * d


def surface_normal(scale=(1.0, 1.0, 1.0)):
    return lambda p: p / np.asarray(scale) ** 2


def fitted_order(errors):
    """The slope of log error against log h over the last three meshes, each half as coarse as the one before."""
    e = np.log2(np.asarray(errors)[-3:])
    return float(-np.polyfit(np.arange(3), e, 1)[0])
