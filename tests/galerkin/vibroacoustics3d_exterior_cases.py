# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes, materials and errors of the exterior vibro-acoustics tests and study (no closed form, no solver call)."""
import numpy as np

import acoustics3d_boundary_cases as cases
from elastic_shell_in_fluid import ElasticShell
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

STEEL = {"youngs_modulus": 210e9, "poisson_ratio": 0.3, "mass_density": 7800.0}
POLYMER = {"youngs_modulus": 3e9, "poisson_ratio": 0.35, "mass_density": 1200.0}
WATER = {"fluid_mass_density": 1000.0, "speed_of_sound": 1500.0}
AIR = {"fluid_mass_density": 1.2, "speed_of_sound": 343.0}


def hertz(ka, fluid):
    return ka * fluid["speed_of_sound"] / (2.0 * np.pi)


def reference(solid, fluid, ka, inner=0.8):
    return ElasticShell(1.0, inner, solid["youngs_modulus"], solid["poisson_ratio"], solid["mass_density"],
                        fluid["fluid_mass_density"], fluid["speed_of_sound"], ka * fluid["speed_of_sound"])


def sphere_solid(m, layers, inner=0.8, quadratic=True):
    """The shell inner < r < 1 (or, with inner = 0, the solid sphere) on cases.sphere_mesh(m), ``layers`` thick."""
    nodes, faces = cases.sphere_mesh(m)
    count = len(nodes)
    radii = np.linspace(inner, 1.0, layers + 1)
    if inner == 0.0:
        radii = radii[1:]
    points = np.concatenate([r * nodes for r in radii])
    low = np.sort(faces, axis=1)
    tets = [np.concatenate([np.stack([low[:, 0], low[:, 1], low[:, 2], low[:, 2] + count], 1),
                            np.stack([low[:, 0], low[:, 1], low[:, 1] + count, low[:, 2] + count], 1),
                            np.stack([low[:, 0], low[:, 0] + count, low[:, 1] + count, low[:, 2] + count], 1)])
            + n * count for n in range(len(radii) - 1)]
    if inner == 0.0:
        tets.append(np.column_stack([low, np.full(len(low), len(points))]))
        points = np.concatenate([points, np.zeros((1, 3))])
    tets = np.concatenate(tets)
    corner = points[tets]
    turned = np.linalg.det(corner[:, 1:] - corner[:, :1]) < 0
    tets[turned] = tets[turned][:, [1, 0, 2, 3]]
    tags = {"wet": faces + (len(radii) - 1) * count}
    if inner:
        tags["cavity"] = faces[:, ::-1]
    mesh = Mesh3D(points, tets, tagged_faces=tags)
    return QuadraticMesh3D.from_mesh(mesh) if quadratic else mesh


def boxes(parts, quadratic=True):
    """One mesh of separate boxes or L-shaped bodies: (corner, edge lengths, cells, cut) each; ``cut`` removes the
    quarter x > half, y > half. Faces are tagged "0", "1", ... by body."""
    nodes, tets, tags, start = [], [], {}, 0
    for n, (corner, size, cells, cut) in enumerate(parts):
        block = box_mesh(*size, *cells)
        keep = block.tets
        if cut:
            centre = block.nodes[keep].mean(axis=1)
            keep = keep[~((centre[:, 0] > size[0] / 2) & (centre[:, 1] > size[1] / 2))]
        used, local = np.unique(keep, return_inverse=True)
        part = Mesh3D(block.nodes[used] + np.asarray(corner, dtype=float), local.reshape(-1, 4))
        nodes.append(part.nodes)
        tets.append(part.tets + start)
        tags[str(n)] = part.outward_boundary_faces() + start
        start += part.num_nodes
    mesh = Mesh3D(np.concatenate(nodes), np.concatenate(tets), tagged_faces=tags)
    return QuadraticMesh3D.from_mesh(mesh) if quadratic else mesh


def errors(result, pressure, radial, index=0):
    """Relative L2 errors of the wet pressure and the radial displacement of a sphere against nodal values."""
    nodes, triangles = result.surface.nodes, result.surface.triangles
    moved = np.einsum("ni,ni->n", result.displacement[index][result.wet_nodes], nodes)
    return (cases.relative_error(nodes, triangles, result.acoustic_pressure[index], pressure),
            cases.relative_error(nodes, triangles, moved, radial))
