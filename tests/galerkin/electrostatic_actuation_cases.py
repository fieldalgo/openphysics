# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Models of the electrostatic actuation tests (galerkin.electrostatic_actuation), lengths in metres."""
import warnings
from functools import lru_cache

import numpy as np

from galerkin import Mesh


def tensor(xs, ys, region, tags, keep=None):
    """A tensor mesh with regions 0 "solid" and 1 "gap" and tagged edges: tags {name: test(x, y) of an edge}."""
    from electrostatic_force_cases import grid
    m = grid(xs, ys, keep, region, ("solid", "gap"))
    p, t = np.asarray(m.nodes), np.asarray(m.triangles)
    e = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    e, inverse, counts = np.unique(e, axis=0, return_inverse=True, return_counts=True)
    solid = np.bincount(inverse.reshape(-1), weights=np.tile(np.asarray(m.regions) == 0, 3)) > 0
    q = p[e]
    edges = {}
    for name, (where, of_solid) in tags.items():
        hit = np.all(where(q[..., 0], q[..., 1]), axis=1) & (counts == 1) & (solid == of_solid)
        edges[name] = e[hit]
    return Mesh(p, t, {k: np.unique(v) for k, v in edges.items()}, edges, m.regions, ("solid", "gap"))


def column(H, g, width=0.5, n=2, scale=1.0):
    """An elastic column (height H, rollers on its sides, held at the top) over a gap g: exact in P2."""
    s, tol = scale, 1e-9*g*scale
    ys = np.concatenate([np.linspace(-g, 0, n + 1), np.linspace(0, H, n + 1)[1:]])*s
    sides = lambda x, y: (x < tol) | (x > width*s - tol)                       # noqa: E731
    m = tensor(np.linspace(0, width, n + 1)*s, ys, lambda x, y: (y < 0).astype(int),
               {"sides": (sides, True), "walls": (sides, False), "top": (lambda x, y: y > H*s - tol, True),
                "ground": (lambda x, y: y < -g*s + tol, False)})
    return m, dict(ground=m.boundary["ground"], prescribed_displacement={"sides": (0, None), "top": (0, 0)},
                   sliding_boundary="walls")


def clamped_beam(h, g, nx, ny=2, ng=2, L=1.0, scale=1.0):
    """A clamped-clamped beam of thickness h over a full-length ground at distance g."""
    s, tol = scale, 1e-6*min(h, g)*scale
    ys = np.concatenate([np.linspace(-g, 0, ng + 1), np.linspace(0, h, ny + 1)[1:]])*s
    m = tensor(np.linspace(0, L, nx + 1)*s, ys, lambda x, y: (y < 0).astype(int),
               {"clamps": (lambda x, y: (x < tol) | (x > L*s - tol), True), "ground": (lambda x, y: y < -g*s + tol, False)})
    return m, dict(ground=m.boundary["ground"], prescribed_displacement={"clamps": (0, 0)})


def _towards_ends(length, first, coarse, ratio=2.0):
    """Points of [0, length]: steps growing by ``ratio`` from ``first`` at both ends up to ``coarse``."""
    steps, half = [], length/2
    s = first
    while sum(steps) + s < half and s < coarse:
        steps.append(s)
        s *= ratio
    rest = half - sum(steps)
    n = max(1, int(np.ceil(rest/coarse - 1e-9)))
    left = np.concatenate([[0.0], np.cumsum(steps + [rest/n]*n)])
    left[-1] = half
    return np.concatenate([left, length - left[-2::-1]])


def graded_beam(h, g, level, L=1.0, scale=1.0):
    """The clamped-clamped beam on a mesh graded into the corners at the clamps, where the stress is singular;
    ``level`` = 1, 2, 3 halves the smallest and the largest element each time."""
    s, tol = scale, 1e-6*min(h, g)*scale
    first = h/4**level
    ys = np.concatenate([-g + np.linspace(0, g, level + 2)[:-1], _towards_ends(h, first, h/(2*level))])*s
    xs = _towards_ends(L, first, min(L/(12*level), 4*h/level))*s
    m = tensor(xs, ys, lambda x, y: (y < 0).astype(int),
               {"clamps": (lambda x, y: (x < tol) | (x > L*s - tol), True), "ground": (lambda x, y: y < -g*s + tol, False)})
    return m, dict(ground=m.boundary["ground"], prescribed_displacement={"clamps": (0, 0)})


def cantilever(h, g, level, L=1.0, scale=1.0):
    """A cantilever clamped at x = 0 over a longer ground, with air beyond its tip and above it (6 h and 3 h)."""
    s, tol = scale, 1e-6*min(h, g)*scale
    first = h/4**level
    gap = -g + _towards_ends(g, min(first, g/(2*level)), g/(2*level))
    above = h + np.cumsum(np.concatenate([[0.0], first*2.0**np.arange(40)]))
    above = np.append(above[above < 2*h], [2.5*h, 4*h])
    beyond = L + above - h
    beyond = np.append(beyond[:-1], [L + 3.5*h, L + 6*h])
    ys = np.concatenate([gap[:-1], _towards_ends(h, first, h/(2*level)), above[1:]])*s
    xs = np.concatenate([_towards_ends(L, first, min(L/(12*level), 4*h/level)), beyond[1:]])*s
    solid = lambda x, y: (y > 0) & (y < h*s) & (x < L*s)                       # noqa: E731
    m = tensor(xs, ys, lambda x, y: (~solid(x, y)).astype(int),
               {"clamp": (lambda x, y: x < tol, True), "ground": (lambda x, y: y < -g*s + tol, False)})
    return m, dict(ground=m.boundary["ground"], prescribed_displacement={"clamp": (0, 0)})


def beside(first, second, gap=1.0):
    """Two separate models of the same tags in one mesh, the second to the right of the first."""
    (a, ca), (b, _cb) = first, second
    n, shift = len(a.nodes), np.asarray(a.nodes)[:, 0].max() + gap - np.asarray(b.nodes)[:, 0].min()
    edges = {k: np.concatenate([v, b.boundary_edges[k] + n]) for k, v in a.boundary_edges.items()}
    mesh = Mesh(np.concatenate([a.nodes, np.asarray(b.nodes) + [shift, 0.0]]), np.concatenate([a.triangles, b.triangles + n]),
                {k: np.unique(v) for k, v in edges.items()}, edges, np.concatenate([a.regions, b.regions]), a.region_names)
    return mesh, {**ca, "ground": mesh.boundary["ground"]}


def uneven_layer(scale=1.0):
    """A layer as thick as its gap (1 mm) on a mesh whose inner nodes are moved at random: single elements give way at 0.822 of
    the voltage maximum, the solid at 0.871."""
    m, conditions = column(1e-3, 1e-3, width=2e-3, n=6, scale=scale)
    x = np.asarray(m.nodes)/(1e-3*scale)
    move = np.random.default_rng(1).uniform(-0.05, 0.05, x.shape)*[2, 1]
    move[(x[:, 0] < 1e-6) | (x[:, 0] > 2 - 1e-6)] = 0.0
    move[(np.abs(x[:, 1]) < 1e-6) | (np.abs(x[:, 1]) > 1 - 1e-6), 1] = 0.0
    return Mesh((x + move)*1e-3*scale, m.triangles, m.boundary, m.boundary_edges, m.regions, m.region_names), conditions


@lru_cache(maxsize=None)
def plate_on_a_post(half=False, n=1, post=1.0):
    """A plate (12 x 2, 1 above the ground) hanging from a thin post (2 post x 9), in plane strain: it tilts. half: cut at x = 0."""
    def refined(points):
        return np.unique(np.concatenate([np.linspace(a, b, n + 1) for a, b in zip(points, points[1:])]))
    right, ys = refined([0, post, 3, 6, 8]), refined([0, 0.25, 0.5, 0.75, 1, 2, 3, 6, 9, 12])
    tags = {"top": (lambda x, y: y > 12 - 1e-9, True), "ground": (lambda x, y: y < 1e-9, False)}
    held = {"top": (0, 0)}
    if half:
        tags.update(cut=(lambda x, y: x < 1e-9, True), below=(lambda x, y: x < 1e-9, False))
        held["cut"] = (0, None)
    mesh = tensor(right if half else np.concatenate([-right[:0:-1], right]), ys, lambda x, y: np.where(
        ((abs(x) < 6) & (y > 1) & (y < 3)) | ((abs(x) < post) & (y > 3)), 0, 1), tags)
    return mesh, dict(youngs_modulus=1.6e11, poisson_ratio=0.22, ground=mesh.boundary["ground"], prescribed_displacement=held,
                      sliding_boundary=("below",) if half else ())


def plate_beside_long_cells(air, overhang=(3.5, 6), thickness=2, above=(6, 9, 12)):
    """The plate on a post on a few nodes, mirrored at x = 0 so that it does not lean, with one cell ``air`` long beside it."""
    xs, ys = np.array([0, 1, *overhang, 6 + air]), np.array([0, 0.5, 1, 1 + thickness, *above])
    p = np.stack(np.meshgrid(xs, ys, indexing="ij"), -1).reshape(-1, 2)
    i = np.arange(len(p)).reshape(len(xs), len(ys))
    a, b, c, d = i[:-1, :-1].ravel(), i[1:, :-1].ravel(), i[1:, 1:].ravel(), i[:-1, 1:].ravel()
    t = np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])
    off = p[:, 0] > 0
    image = np.where(off, len(p) + np.cumsum(off) - 1, np.arange(len(p)))
    p, t = np.vstack([p, p[off]*[-1, 1]]), np.vstack([t, image[t][:, [0, 2, 1]]])
    x, y = p[t].mean(axis=1).T
    solid = ((abs(x) < 6) & (y > 1) & (y < 1 + thickness)) | ((abs(x) < 1) & (y > 1 + thickness))
    e = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    e, first, count = np.unique(e, axis=0, return_index=True, return_counts=True)
    of_solid, height = np.tile(solid, 3)[first], p[e][:, :, 1]
    edges = {"held": e[(count == 1) & of_solid & (height > ys[-1] - 1e-9).all(axis=1)],
             "ground": e[(count == 1) & ~of_solid & (height < 1e-9).all(axis=1)]}
    mesh = Mesh(p, t, {k: np.unique(v) for k, v in edges.items()}, edges, np.where(solid, 0, 1), ("solid", "gap"))
    return mesh, dict(youngs_modulus=1.6e11, poisson_ratio=0.22, ground=mesh.boundary["ground"], prescribed_displacement={"held": (0, 0)})


def layer_over_one_cell(g=1.7, across=6):
    """A layer 1 thick and 2 wide between planes of symmetry, over a gap g with one cell across it."""
    mesh = tensor(np.linspace(0, 2, across + 1), [-g, 0, 1/3, 2/3, 1], lambda x, y: np.where(y > 0, 0, 1), {
        "top": (lambda x, y: y > 1 - 1e-9, True), "ground": (lambda x, y: y < -g + 1e-9, False), "left": (lambda x, y: x < 1e-9, True),
        "right": (lambda x, y: x > 2 - 1e-9, True), "sides": (lambda x, y: (x < 1e-9) | (x > 2 - 1e-9), False)})
    return mesh, dict(youngs_modulus=1e6, poisson_ratio=0.3, ground=mesh.boundary["ground"], sliding_boundary=("sides",),
                      prescribed_displacement={"top": (0, 0), "left": (0, None), "right": (0, None)})


def _held_and_grounded(xs, ys, solid, held, ground):
    mesh = tensor(xs, ys, lambda x, y: np.where(solid(x, y), 0, 1), {"held": (held, True), "ground": (ground, False)})
    return mesh, dict(youngs_modulus=1.6e11, poisson_ratio=0.22, ground=mesh.boundary["ground"], prescribed_displacement={"held": (0, 0)})


def comb_finger():
    """An upright bar (2 x 11) on a thin neck (1 x 6), midway between two grounded walls, each 1 away: it moves sideways."""
    return _held_and_grounded([-2, -1.5, -1, -0.5, 0.5, 1, 1.5, 2], [0, 2, 4, 6, 8, 11, 14, 17, 18], lambda x, y: (
        (abs(x) < 1) & (y > 6) & (y < 17)) | ((abs(x) < 0.5) & (y <= 6)), lambda x, y: y < 1e-9, lambda x, y: (abs(x) > 2 - 1e-9) & (y > 5.9))


def two_plates():
    """Two plates on posts 2 and 1 wide over one ground: the one on the thin post tilts first."""
    def plate(x, y, middle, half):
        return (abs(x - middle) < 6) & (y > 1) & (y < 3) | (abs(x - middle) < half) & (y > 3)
    return _held_and_grounded([-8, -6, -3, -1, 1, 3, 6, 8, 10, 13, 15.5, 16.5, 19, 22, 24], [0, 0.25, 0.5, 0.75, 1, 2, 3, 6, 9, 12],
                              lambda x, y: plate(x, y, 0, 1) | plate(x, y, 16, 0.5), lambda x, y: y > 12 - 1e-9, lambda x, y: y < 1e-9)


def shared_path(model, *arguments, youngs_modulus=1e6, poisson_ratio=0.3, maximum_travel, options=()):
    """(curve of ``model(*arguments)``, its warnings as text), computed once for all the tests that look at it."""
    from galerkin.electrostatic_actuation import electrostatic_actuation_path_2d
    m, conditions = model(*arguments)
    with warnings.catch_warnings(record=True) as raised:
        warnings.simplefilter("always")
        path = electrostatic_actuation_path_2d(m, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                                               maximum_travel=maximum_travel, **conditions, **dict(options))
    return path, tuple(str(w.message) for w in raised if issubclass(w.category, RuntimeWarning))
