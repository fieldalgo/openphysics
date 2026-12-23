# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Thermal expansion of an aluminium alloy filled with ceramic spheres.

AlSi12 (70 GPa, 0.35, 23.7e-6 /K) holds spheres of alumina (380 GPa, 0.22, 6.5e-6 /K) or silicon carbide (410 GPa, 0.15, 4.0e-6 /K). Reference: arXiv:2605.10957, tables 2 and 3,
finite elements on cells with 50 spheres at random, the most even packing. **Another program's solution, with another arrangement:** here one sphere sits in the middle of a
cube, a regular array.

    python examples/galerkin/verification_filled_alloy.py [--quick | --smoke]
"""
import numpy as np

from galerkin.homogenization import homogenize_thermal_expansion, mirror_octant_cell
from galerkin.mesh3d import Mesh3D
from verification_common import run

TITLE = "Thermal expansion of a filled alloy"
REFERENCE_KIND = "another program"
FILLERS = {"alumina": (380e9, 0.22, 6.5e-6), "silicon carbide": (410e9, 0.15, 4.0e-6)}
ALLOY = (70e9, 0.35, 23.7e-6)
#: (filler, volume fraction): (expansion in 1e-6 /K, bulk modulus in GPa)
CASES = {("alumina", 0.1): (21.592, 84.580), ("alumina", 0.2): (19.586, 92.259), ("alumina", 0.3): (17.664, 101.044),
         ("silicon carbide", 0.3): (16.883, 98.228)}
NAMES = {case: f"{100*case[1]:.0f} % {case[0]}" for case in CASES}
REFERENCE = {name: value for case, pair in CASES.items() for name, value in
             ((f"expansion, {NAMES[case]}", (pair[0], "1e-6 /K")), (f"bulk modulus, {NAMES[case]}", (pair[1], "GPa")))}
LADDER = (8, 16, 24)                        # elements along the cell
CI_LADDER = LADDER[:2]


def block(corner, shape):
    """Nodes and hexahedra of a block whose points are corner(u, v, w), u, v and w from 0 to 1."""
    grid = np.stack(np.meshgrid(*(np.linspace(0, 1, n + 1) for n in shape), indexing='ij'), axis=-1).reshape(-1, 3)
    i, j, k = (v.ravel() for v in np.meshgrid(*(np.arange(n) for n in shape), indexing='ij'))
    at = lambda a, b, c: ((i + a)*(shape[1] + 1) + j + b)*(shape[2] + 1) + k + c
    return corner(*grid.T), np.column_stack([at(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)])


def octant(fraction, n):
    """The lower octant of a unit cell with a sphere in the cell's middle: a cube inside the sphere, three blocks from it to the sphere and three on to the cell's faces.
    Each hexahedron is cut into 12 tetrahedra around its middle. The radius makes the volume of the filler exact on the mesh."""
    k = n//8
    parts, volume = [], 0.0
    for radius in (1.0, None):
        r = 1.0 if radius else (fraction/8/volume)**(1/3)
        core = r/2
        ball = lambda u, v: r*np.array([np.ones_like(u), u, v])/np.sqrt(1 + u**2 + v**2)
        face = lambda s, u, v: s*np.array([np.ones_like(u), u, v])
        blocks = [(block(lambda u, v, w: core*np.column_stack([u, v, w]), (2*k,)*3), 1)]
        for axis in range(3):
            turn = lambda p, axis=axis: np.roll(p, axis, axis=0).T
            blocks.append((block(lambda u, v, w: turn((1 - w)*face(core, u, v) + w*ball(u, v)), (2*k, 2*k, k)), 1))
            if not radius:
                blocks.append((block(lambda u, v, w: turn((1 - w)*ball(u, v) + w*face(0.5, u, v)), (2*k, 2*k, k)), 0))
        parts, regions, count = [], [], 0
        for (nodes, cells), region in blocks:
            parts.append((nodes, cells + count))
            regions.append(np.full(len(cells), region))
            count += len(nodes)
        nodes, cells = np.vstack([p for p, _ in parts]), np.vstack([c for _, c in parts])
        _, first, same = np.unique(np.round(nodes, 9), axis=0, return_index=True, return_inverse=True)
        nodes, cells, regions = nodes[first], same.reshape(-1)[cells], np.concatenate(regions)
        middle = len(nodes) + np.arange(len(cells))
        nodes, tets = np.vstack([nodes, nodes[cells].mean(axis=1)]), []
        for a, b, c, d in ((0, 1, 3, 2), (4, 5, 7, 6), (0, 1, 5, 4), (2, 3, 7, 6), (0, 2, 6, 4), (1, 3, 7, 5)):
            quad = cells[:, [a, b, c, d]]   # cut from its lowest node, so that two neighbours cut their common face alike
            quad = np.take_along_axis(quad, (np.argmin(quad, axis=1)[:, None] + np.arange(4)) % 4, axis=1)
            tets += [np.column_stack([quad[:, [0, 1, 2]], middle]), np.column_stack([quad[:, [0, 2, 3]], middle])]
        tets, regions = np.vstack(tets), np.tile(regions, 12)
        det = np.linalg.det(nodes[tets[:, 1:]] - nodes[tets[:, :1]])
        tets[det < 0] = tets[det < 0][:, [0, 1, 3, 2]]
        volume = np.abs(det[regions == 1]).sum()/6
    return Mesh3D(0.5 - nodes, tets[:, [0, 1, 3, 2]], regions=regions, region_names=["alloy", "filler"])


def expansion(cell, filler):
    phases = dict(zip(("youngs_modulus", "poisson_ratio", "linear_expansion_coefficient"),
                      ({"alloy": a, "filler": f} for a, f in zip(ALLOY, FILLERS[filler]))))
    result = homogenize_thermal_expansion(cell, **phases)
    return float(result.linear_expansion_coefficient[:3].mean()*1e6), float(result.elasticity_tensor[:3, :3].mean()/1e9)


def solve(n, cases=tuple(CASES)):
    values = {}
    for case in cases:
        values[f"expansion, {NAMES[case]}"], values[f"bulk modulus, {NAMES[case]}"] = expansion(mirror_octant_cell(octant(case[1], n)), case[0])
    return values


if __name__ == '__main__':
    run(globals())
