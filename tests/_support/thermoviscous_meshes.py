"""Graded structured meshes for the thermoviscous acoustics tests: every corner triangle has a vertex inside."""
import numpy as np

from galerkin.mesh import Mesh


def grid_mesh(x, y, keep=None):
    """Triangles on the tensor grid x by y; ``keep`` (nx, ny) bool drops cells. Exterior edges are tagged by
    ``left``, ``right``, ``bottom``, ``top`` on the bounding box and ``inner`` elsewhere.

    The diagonal of each cell runs from the corner of the box quadrant it lies in, so that no triangle has its three
    vertices on two sides of the box."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    nx, ny = len(x) - 1, len(y) - 1
    keep = np.ones((nx, ny), dtype=bool) if keep is None else keep
    nodes = np.array([(a, b) for b in y for a in x])
    i, j = (v[keep] for v in np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij"))
    a = j * (nx + 1) + i
    b, c, d = a + 1, a + nx + 2, a + nx + 1
    rising = (i < nx / 2) == (j < ny / 2)
    tri = np.concatenate([np.stack([a, b, np.where(rising, c, d)], 1), np.stack([np.where(rising, a, b), c, d], 1)])
    used, tri = np.unique(tri, return_inverse=True)
    nodes, tri = nodes[used], tri.reshape(-1, 3)
    edges = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    edges, count = np.unique(edges, axis=0, return_counts=True)
    edges = edges[count == 1]
    sides = {"left": (0, x[0]), "right": (0, x[-1]), "bottom": (1, y[0]), "top": (1, y[-1])}
    tags, rest = {}, np.ones(len(edges), dtype=bool)
    for name, (axis, value) in sides.items():
        on = np.all(nodes[edges][:, :, axis] == value, axis=1)
        tags[name], rest = edges[on], rest & ~on
    if rest.any():
        tags["inner"] = edges[rest]
    return Mesh(nodes, tri, {}, {k: v for k, v in tags.items() if len(v)})


def graded(length, first, growth=1.5, largest=np.inf, least=4):
    """Points from 0 to ``length``. The cell at ``length`` is ``first`` high; the others grow away from it by a common
    ratio, at most ``growth``, up to ``largest``. Uniform with ``least`` cells when that many are not reached."""
    def cells(n, ratio):
        return np.minimum(first * ratio ** np.arange(n), largest)

    n = 1
    while cells(n, growth).sum() < length * (1 - 1e-12):
        n += 1
    if n < least:
        return np.linspace(0.0, length, least + 1)
    low, high = 0.0, growth
    for _ in range(80):
        middle = (low + high) / 2
        low, high = (middle, high) if cells(n, middle).sum() < length else (low, middle)
    out = length - np.concatenate([[0.0], np.cumsum(cells(n, high))])[::-1]
    out[0], out[-1] = 0.0, length
    return out
