# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Focal length of a Cooke triplet from traced rays.

Three lenses of radii 22.01359, -435.76044, -22.21328, 20.29192, 79.68360 and -18.39533 mm, 3.25896, 6.00755, 0.99997, 4.75041 and
2.95208 mm apart, with refractive indices 1.6226085614 (outer lenses) and 1.6236551229 (middle lens). The prescription and its focal length, 49.99978
mm at 0.55 um, are those of the sample lens in the documentation of Optiland; the indices follow from the glass data it uses.

Rays parallel to the axis are followed through a tetrahedral mesh of the lenses and of the air between them. The normals are those of the
exact spheres. ``matrices`` is the paraxial answer, ``sequential`` traces a ray from sphere to sphere without a mesh.

    python examples/galerkin/verification_cooke_triplet.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.ray_tracing import trace_rays_3d
from verification_common import run

TITLE = "Focal length of a Cooke triplet"
MM = 1e-3
RADII = np.array([22.01359, -435.76044, -22.21328, 20.29192, 79.68360, -18.39533])*MM
GAPS = np.array([3.25896, 6.00755, 0.99997, 4.75041, 2.95208])*MM
OUTER, MIDDLE = 1.6226085614, 1.6236551229
MEDIA = (1.0, OUTER, 1.0, MIDDLE, 1.0, OUTER, 1.0)
NAMES = ('before', 'lens 1', 'gap 1', 'lens 2', 'gap 2', 'lens 3', 'behind')
VERTEX = np.concatenate([[0.0], np.cumsum(GAPS)])
HEIGHTS = (1e-3, 1e-2, 1.0, 3.0)            # mm from the axis
REACH = 3.2*MM                              # half width of the mesh
AZIMUTH = np.array([np.cos(0.65), np.sin(0.65)])                    # off the mesh lines
LADDER = (8, 16, 32)                        # cells across the mesh
CI_LADDER = LADDER[:2]


def sag(k, square):
    """Height of surface k over its vertex at the squared distance ``square`` from the axis."""
    return square/(RADII[k]*(1 + np.sqrt(1 - square/RADII[k]**2)))


def matrices():
    """(focal length, distance from the last surface to the focus) in mm from ray matrices."""
    y, angle = 1.0, 0.0                     # angle is the index times the slope
    for k, radius in enumerate(RADII):
        angle -= y*(MEDIA[k + 1] - MEDIA[k])/radius
        if k < 5:
            y += angle/MEDIA[k + 1]*GAPS[k]
    return -1.0/angle/MM, -y/angle/MM


def sequential(height):
    """Where a ray that enters at ``height`` (mm) crosses the axis, in mm behind the last surface."""
    point, along = np.array([height*MM, -MM]), np.array([0.0, 1.0])
    for k, radius in enumerate(RADII):
        centre = np.array([0.0, VERTEX[k] + radius])
        offset = point - centre
        half = along @ offset
        root = np.sqrt(half**2 - offset @ offset + radius**2)
        point = point + along*(-half - np.sign(radius)*root)
        normal = (point - centre)/radius                    # against the ray for both signs
        ratio, cosine = MEDIA[k]/MEDIA[k + 1], -normal @ along
        along = ratio*along + (ratio*cosine - np.sqrt(1 - ratio**2*(1 - cosine**2)))*normal
    return (point[1] - VERTEX[-1] - point[0]*along[1]/along[0])/MM


REFERENCE = {"focal length": (49.99978, "mm")} | {f"axis crossing, height {h:g} mm": (sequential(h), "mm") for h in HEIGHTS[2:]}


def lenses(n):
    """A box mesh bent onto the six spheres, one layer of cells to a medium, finer towards the axis."""
    box = box_mesh(1.0, 1.0, 1.0, n, n, 7)
    t = 2*np.rint(box.nodes[:, :2]*n)/n - 1
    across = REACH*t*np.abs(t)
    layer = np.rint(box.nodes[:, 2]*7).astype(int)
    square = (across**2).sum(axis=1)
    height = np.choose(layer, [np.full(len(square), -2*MM)] + [VERTEX[k] + sag(k, square) for k in range(6)]
                       + [np.full(len(square), VERTEX[-1] + 2*MM)])
    region = layer[box.tets].min(axis=1)
    return Mesh3D(np.column_stack([across, height]), box.tets, tagged_faces=box.tagged_faces, regions=region, region_names=list(NAMES))


def solve(n):
    heights = np.array(HEIGHTS)*MM
    start = np.column_stack([heights[:, None]*AZIMUTH, np.full(len(heights), -1.9*MM)])

    def sphere(k):
        return lambda points: points - np.array([0.0, 0.0, VERTEX[k] + RADII[k]])
    result = trace_rays_3d(lenses(n), position=start, ray_direction=(0.0, 0.0, 1.0), refractive_index=dict(zip(NAMES, MEDIA)),
                           surface_normals={(NAMES[k], NAMES[k + 1]): sphere(k) for k in range(6)})
    out, along = result.position[:, :2] @ AZIMUTH, result.ray_direction
    slope = along[:, :2] @ AZIMUTH/along[:, 2]
    crossing = (result.position[:, 2] - VERTEX[-1] - out/slope)/MM
    values = {"focal length": float(-heights[0]/slope[0]/MM), "focal length, height 0.01 mm": float(-heights[1]/slope[1]/MM)}
    return values | {f"axis crossing, height {h:g} mm": float(c) for h, c in zip(HEIGHTS[2:], crossing[2:])}


if __name__ == '__main__':
    run(globals())
    print("ray matrices: focal length %.8f mm, focus %.8f mm behind the last surface" % matrices())
