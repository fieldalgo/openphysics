# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Focal lengths of a cemented achromatic doublet.

Newport's PAC052 joins a crown (N-BK7, 5.0 mm) and a flint lens (N-SF5, 2.17 mm); the radii are 60.741, -44.710 and -133.104 mm. **Compared with the
manufacturer's design data:** focal length 100 mm, back focal length 96.5 mm and front focal length 98.8 mm. The indices follow from Schott's Sellmeier
coefficients as listed by refractiveindex.info. Rays 0.5 mm from the axis are traced from both sides through the mesh, at 589 nm.

    python examples/galerkin/verification_achromatic_doublet.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.ray_tracing import trace_rays_3d
from verification_common import run

TITLE = "Cemented achromatic doublet"
REFERENCE_KIND = "design data"
REFERENCE = {"focal length": (100.0, "mm"), "back focal length": (96.5, "mm"), "front focal length": (98.8, "mm")}
LADDER = (4, 8, 16)                         # cells across half the width
CI_LADDER = LADDER[:2]
MM, HALF, HEIGHT = 1e-3, 4e-3, 0.5e-3
RADII, VERTICES = (60.741e-3, -44.710e-3, -133.104e-3), (0.0, 5.0e-3, 7.17e-3)
GLASSES = {"crown": (1.03961212, 0.00600069867, 0.231792344, 0.0200179144, 1.01046945, 103.560653),
           "flint": (1.52481889, 0.011254756, 0.187085527, 0.0588995392, 1.42729015, 129.141675)}


def index(glass, wavelength):
    """Sellmeier's formula, the wavelength in um."""
    c, w = GLASSES[glass], wavelength**2
    return float(np.sqrt(1 + sum(c[i]*w/(w - c[i + 1]) for i in (0, 2, 4))))


def sphere(k, x, y):
    """Height of surface k over the point (x, y)."""
    r = RADII[k]
    return VERTICES[k] + r - np.sign(r)*np.sqrt(r**2 - x**2 - y**2)


def lens(n):
    """A square column around the axis: one layer of cells in the air on either side, n/2 in each glass, following the three spheres."""
    cells = [1, n//2, n//2, 1]
    box = box_mesh(1.0, 1.0, 1.0, 2*n, 2*n, sum(cells))
    x, y = (2*box.nodes[:, :2].T - 1)*HALF
    layer = np.rint(box.nodes[:, 2]*sum(cells)).astype(int)
    heights = [np.full(len(x), -1*MM), *(sphere(k, x, y) for k in range(3)), np.full(len(x), VERTICES[-1] + 1*MM)]
    z = np.zeros(len(x))
    for first, count, low, top in zip(np.cumsum([0, *cells]), cells, heights, heights[1:]):
        here = (layer >= first) & (layer <= first + count)
        z[here] = (low + (top - low)*(layer - first)/count)[here]
    middle = box.nodes[box.tets].mean(axis=1)[:, 2]*sum(cells)
    region = np.array([0, 1, 2, 0])[np.searchsorted(np.cumsum(cells), middle)]
    return Mesh3D(np.column_stack([x, y, z]), box.tets, regions=region, region_names=["air", "crown", "flint"], tagged_faces=box.tagged_faces)


def solve(n):
    mesh = lens(n)
    normal = lambda k: (lambda points: points - [0.0, 0.0, VERTICES[k] + RADII[k]])
    surfaces = {("air", "crown"): normal(0), ("crown", "flint"): normal(1), ("air", "flint"): normal(2)}

    def focus(wavelength, forward=True):
        """(focal length, distance of the focus from the last vertex) in mm."""
        start, way = ([HEIGHT, 0, -0.5*MM], 1.0) if forward else ([HEIGHT, 0, VERTICES[-1] + 0.5*MM], -1.0)
        ray = trace_rays_3d(mesh, position=[start], ray_direction=(0.0, 0.0, way), surface_normals=surfaces,
                            refractive_index={"air": 1.0, **{g: index(g, wavelength) for g in GLASSES}})
        (x, _, z), (dx, _, dz) = ray.position[0], ray.ray_direction[0]
        crossing = z - x*dz/dx
        return -HEIGHT/dx/MM*abs(dz), (crossing - VERTICES[-1] if forward else VERTICES[0] - crossing)/MM
    (focal, back), (_, front) = focus(0.589), focus(0.589, forward=False)
    return {"focal length": float(focal), "back focal length": float(back), "front focal length": float(front),
            "back focal length, 656.3 nm minus 486.1 nm": float(focus(0.6563)[1] - focus(0.4861)[1])}


if __name__ == '__main__':
    run(globals())
