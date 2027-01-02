# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two bars with a short thin neck between them, as a ``Mesh3D``."""
import numpy as np

from galerkin import Mesh3D, box_mesh


def necked_bar(bar, neck, section):
    """``bar``: the length of each, ``neck``: (length, width, thickness), ``section``: (width, height) of the bars, in metres; and
    the vertices of the bars without the neck's own, (N,) bool."""
    (length, width, thickness), (wide, high) = neck, section
    x = np.r_[np.linspace(0, bar, 7), np.linspace(bar, bar + length, 9)[1:], np.linspace(bar + length, 2*bar + length, 7)[1:]]
    y = np.r_[0, np.linspace((wide - width)/2, (wide + width)/2, 4), wide]
    z = np.r_[0, (high - thickness)/2, (high + thickness)/2, high]
    box = box_mesh(1, 1, 1, len(x) - 1, len(y) - 1, len(z) - 1)
    nodes = np.column_stack([line[np.rint(box.nodes[:, k]*(len(line) - 1)).astype(int)] for k, line in enumerate((x, y, z))])
    middle = nodes[box.tets].mean(axis=1) - (bar + length/2, wide/2, high/2)
    kept = (np.abs(middle[:, 0]) > length/2) | ((np.abs(middle[:, 1]) < width/2) & (np.abs(middle[:, 2]) < thickness/2))
    used, tets = np.unique(box.tets[kept], return_inverse=True)
    nodes, tets = nodes[used], tets.reshape(-1, 4)
    return Mesh3D(nodes, tets, regions=np.zeros(len(tets), dtype=int), region_names=["a"]), np.abs(nodes[:, 0] - bar - length/2) > .4999*length
