# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``RoundSurfaceWarning``: a tetrahedral mesh from a file whose flat faces may stand for a round surface.

A mesh file holds flat faces and not the surface they were made from. Where faces join smoothly (their normals turn by less than
``FEATURE``) and their nodes lie on a round surface, the body between the faces and the surface is missing: 10 % of a ball at 0.6
of its radius per element. ``check_round_surfaces`` estimates it for every region from the normals at the nodes, and exactly where
all nodes of a smooth part lie on one sphere, cylinder or cone. The file cannot say whether a polygon was meant, so the warning
only says «if». It reads the mesh and changes nothing. Internal module, consistent units."""
import math
import warnings

import numpy as np

__all__ = ["RoundSurfaceWarning", "check_round_surfaces"]

#: faces whose normals turn by more than this (rad) meet at an edge that was drawn: below the 40 degrees of a prism of nine sides
FEATURE = math.radians(39.0)
#: up to this turn (rad) such an edge can also be a coarse round surface (a hole of five sides or more)
COARSE = math.radians(75.0)
#: the share of a region's volume below which nothing is said
LIMIT = 0.02
#: nodes on a sphere, cylinder or cone, as a share of its size
ON_SURFACE = 1e-5
_OUTWARD = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])


class RoundSurfaceWarning(UserWarning):
    """The flat faces of a mesh read from a file cut off over 2 % of a region, if they stand for a round surface."""


def _region_faces(tets, regions):
    """``(faces, region)`` of the surface of every region, wound outward from it: the outside and the borders between regions."""
    size = int(tets.max()) + 1
    nodes = np.sort(tets, axis=1)                                    # so the nodes of every face are in order as well
    first, second, third = (nodes[:, k].reshape(-1) for k in ([1, 0, 0, 0], [2, 2, 1, 1], [3, 3, 3, 2]))
    if size < 2_000_000:                                             # the three fit in one int64
        key = (first * size + second) * size + third
        order = np.argsort(key)
        same = key[order[1:]] == key[order[:-1]]
    else:
        order = np.lexsort((third, second, first))
        same = np.logical_and.reduce([k[order[1:]] == k[order[:-1]] for k in (first, second, third)])
    twin = np.flatnonzero(same)
    cell = order // 4
    inner = twin[regions[cell[twin]] == regions[cell[twin + 1]]]
    keep = np.ones(len(order), dtype=bool)
    keep[inner] = keep[inner + 1] = False
    at = order[keep]
    cell, missing = at // 4, nodes[at // 4, at % 4]                  # the node of the tetrahedron that the face leaves out
    slot = (tets[cell] == missing[:, None]).argmax(axis=1)
    return tets[cell[:, None], _OUTWARD[slot]], regions[cell]


def _smooth_parts(nodes, faces, normals, regions):
    """``(parts, dents, ridges)``: the label of every face's smoothly joined part, and the regions with an edge that turns by ``FEATURE``
    to ``COARSE`` inwards (as in a coarse hole) and outwards (as on a coarse bar)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    edges = np.sort(np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1)
    owner = np.tile(np.arange(len(faces)), 3)
    order = np.lexsort((edges[:, 0], edges[:, 1], regions[owner]))
    key = np.column_stack([regions[owner], edges])[order]
    new = np.flatnonzero(np.r_[True, (key[1:] != key[:-1]).any(axis=1)])
    pair = new[np.diff(np.r_[new, len(key)]) == 2]                           # an edge of more faces is a contact, not a bend
    a, b = owner[order[pair]], owner[order[pair + 1]]
    turn = np.einsum("ij,ij->i", normals[a], normals[b])
    smooth, coarse = turn > math.cos(FEATURE), (turn <= math.cos(FEATURE)) & (turn > math.cos(COARSE))
    p, q = a[coarse], b[coarse]
    inwards = np.einsum("ij,ij->i", normals[p], nodes[faces[q]].mean(axis=1) - nodes[faces[p]].mean(axis=1)) > 0
    a, b = a[smooth], b[smooth]
    parts = connected_components(coo_matrix((np.ones(len(a)), (a, b)), shape=(len(faces),) * 2), directed=False)[1]
    return parts, set(regions[p[inwards]].tolist()), set(regions[p[~inwards]].tolist())


def _added(nodes, faces, normals, areas, parts):
    """The volume (F,) that a quadratic patch through the nodes, normal to the averaged normals there, adds to each flat face."""
    corners, back = np.unique(np.column_stack([np.tile(parts, 3), faces.T.reshape(-1)]), axis=0, return_inverse=True)
    back = back.reshape(3, -1)
    p, at = nodes[faces], np.zeros((len(corners), 3))
    for k in range(3):
        u, v = p[:, (k + 1) % 3] - p[:, k], p[:, (k + 2) % 3] - p[:, k]
        angle = np.arctan2(np.linalg.norm(np.cross(u, v), axis=1), np.einsum("ij,ij->i", u, v))
        np.add.at(at, back[k], normals * angle[:, None])
    at /= np.maximum(np.linalg.norm(at, axis=1), 1e-300)[:, None]
    out = np.zeros(len(faces))
    for k in range(3):
        a, b = at[back[k]], at[back[(k + 1) % 3]]
        edge = p[:, (k + 1) % 3] - p[:, k]
        bulge = (np.einsum("ij,ij->i", edge, b)[:, None] * b - np.einsum("ij,ij->i", edge, a)[:, None] * a) / 8
        out += np.einsum("ij,ij->i", bulge, normals) * areas / 3
    return out


def _shape(nodes, faces, normals, areas):
    """``(words, volume)`` of the sphere, cylinder or cone on which all nodes of a smooth part lie, or None. The volume is what
    lies between the faces and the surface: missing from a body inside it (> 0), or too much in a body around it (< 0)."""
    from scipy.optimize import least_squares
    used = np.unique(faces)
    v = nodes[used]
    middle, size = v.mean(axis=0), np.ptp(v, axis=0).max()
    if len(v) < 10:
        return None
    v, p = (v - middle) / size, (nodes[faces] - middle) / size
    some = v[np.linspace(0, len(v) - 1, min(len(v), 2000)).astype(int)]

    def off(t, x):
        z = t[:3] / np.linalg.norm(t[:3])
        w = x - t[3:6]
        h = w @ z
        return np.linalg.norm(w - h[:, None] * z, axis=1) - t[6] - t[7] * h
    lean = normals - (normals * areas[:, None]).sum(axis=0) / areas.sum()
    axes = [np.linalg.svd(lean, full_matrices=False)[2][2], *np.linalg.svd(some, full_matrices=False)[2][[0, 2]]]
    fits = [least_squares(off, np.r_[z, 0, 0, 0, 0.5, 0], args=(some,), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=200).x for z in axes]
    t = min(fits, key=lambda q: np.abs(off(q, some)).max())
    if np.abs(off(t, v)).max() <= ON_SURFACE:                        # before the sphere: two rings of a prism lie on one too
        z = t[:3] / np.linalg.norm(t[:3])
        across = np.linalg.svd(z[None])[2][1:]
        w = p - t[3:6]
        h, q = w @ z, w @ across.T
        turn = np.arctan2(q[:, :, 1], q[:, :, 0])
        turn = turn - turn[:, :1]
        turn -= 2 * math.pi * np.round(turn / (2 * math.pi))
        up = h - h[:, :1]
        covered = np.abs(turn[:, 1] * up[:, 2] - turn[:, 2] * up[:, 1]) / 2
        r = t[6] + t[7] * h
        squares = (np.einsum("ij,ij->i", r, r) + r.sum(axis=1) ** 2) / 12
        half = np.cross(w[:, 1] - w[:, 0], w[:, 2] - w[:, 0]) / 2
        inside = np.einsum("ij,ij->i", half @ across.T, q.mean(axis=1)).sum() / 2
        cut = math.copysign((covered * squares).sum() / 2 - abs(inside), inside)
        words = f"a cylinder of radius {abs(t[6]) * size:.4g} m" if abs(t[7]) < 1e-4 else "a cone"
        return words, cut * size ** 3
    c = np.linalg.lstsq(np.column_stack([2 * v, np.ones(len(v))]), (v ** 2).sum(axis=1), rcond=None)[0]
    radius = math.sqrt(max(c[3] + c[:3] @ c[:3], 0.0))
    if radius and np.abs(np.linalg.norm(v - c[:3], axis=1) - radius).max() <= ON_SURFACE * max(radius, 1.0):
        w = p - c[:3]
        u = w / np.linalg.norm(w, axis=2, keepdims=True)
        dot = [np.einsum("ij,ij->i", u[:, k], u[:, (k + 1) % 3]) for k in range(3)]
        angle = 2 * np.arctan2(np.einsum("ij,ij->i", np.cross(u[:, 0], u[:, 1]), u[:, 2]), 1 + sum(dot))
        inside = np.einsum("ij,ij->i", np.cross(w[:, 0], w[:, 1]), w[:, 2]).sum() / 6
        cut = math.copysign(abs(angle.sum()) * radius ** 3 / 3 - abs(inside), inside)
        return f"a sphere of radius {radius * size:.4g} m", cut * size ** 3
    return None


def check_round_surfaces(nodes, tets, regions=None, region_names=None, *, where, stacklevel=3) -> None:
    """Warn (``RoundSurfaceWarning``) of the regions whose volume the flat faces change by over 2 %, if they stand for a round
    surface. ``where``: the reader's name, first in the message."""
    nodes, tets = np.asarray(nodes, dtype=float), np.asarray(tets, dtype=np.int64)
    if not len(tets):
        return
    regions = np.zeros(len(tets), dtype=np.int64) if regions is None else np.asarray(regions, dtype=np.int64)
    p = nodes[tets]
    signed = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0]) / 6
    if (signed < 0).any():
        tets = np.where((signed < 0)[:, None], tets[:, [0, 1, 3, 2]], tets)
    faces, of = _region_faces(tets, regions)
    p = nodes[faces]
    cross = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    double = np.linalg.norm(cross, axis=1)
    if not (np.isfinite(double).all() and (double > 0).all()):
        return                                                       # a broken mesh: its own checks speak
    normals, areas = cross / double[:, None], double / 2
    parts, dents, ridges = _smooth_parts(nodes, faces, normals, of)
    added = _added(nodes, faces, normals, areas, parts)
    low = of.min()
    volume = np.bincount(regions - low, weights=np.abs(signed))
    change = np.bincount(of - low, weights=added, minlength=len(volume))
    said, twice = [], True
    for k in np.flatnonzero(np.abs(change) > LIMIT * volume):
        mine = np.flatnonzero(of - low == k)
        share = np.bincount(parts[mine], weights=added[mine])
        extent = np.bincount(parts[mine], weights=areas[mine])
        known, total, shares = [], change[k], share.copy()
        for q in np.argsort(-extent)[:min(12, np.count_nonzero(extent))]:   # by area: a coarse part may be estimated as nothing
            own = mine[parts[mine] == q]
            if np.ptp(normals[own], axis=0).max() < 1e-6:
                continue                                             # plane
            found = _shape(nodes, faces[own], normals[own], areas[own])
            if found is not None:
                known.append(found[0])
                total += found[1] - share[q]
                shares[q] = found[1]
            elif abs(share[q]) > 0.02 * np.abs(share).sum():
                known, total, shares = [], change[k], share
                break
        if abs(total) <= LIMIT * volume[k]:
            continue
        name = "the mesh" if region_names is None or len(volume) == 1 else f"region {region_names[k + low]!r}" if k + low >= 0 else \
            "the part outside every region"
        way = "smaller" if total > 0 else "larger"
        percent = 100 * abs(total) / (volume[k] + total)
        uncounted = k + low in (dents if total > 0 else ridges)
        against = np.abs(shares[shares * total < 0]).sum()
        twice &= not uncounted and against < 0.1 * np.abs(shares).sum()
        if known:
            some = sorted(set(known), key=known.index)
            text = (f"{name}: the nodes of {'its smooth faces lie' if len(some) == 1 else 'its smooth parts lie'} on "
                    f"{', '.join(some[:3])}{' and others' if len(some) > 3 else ''}. If that surface was meant and not a polygon, the "
                    f"mesh is {percent:.2g} % {way} in volume than the shape")
        else:
            text = (f"{name}: its flat faces join at small angles. If they stand for a round surface, the mesh is about {max(percent, 1):.0f} % "
                    f"{way} in volume than the shape (estimated from the angles alone; coarse meshes lose more than this)")
        if uncounted:
            text += (f". Not counted: faces that meet at {math.degrees(FEATURE):.0f} to {math.degrees(COARSE):.0f} degrees; if they stand for a round "
                     f"{'hole' if total > 0 else 'outside'} as well, that acts the other way: the whole difference can be less than this, or the mesh "
                     f"{'larger' if total > 0 else 'smaller'} than the shape")
        said.append(text)
    if said:
        more = f" (and {len(said) - 3} more regions)" if len(said) > 3 else ""
        warnings.warn(f"{where}: {'; '.join(said[:3])}{more}. Heat, charge and mass are off by as much"
                      f"{', and the flow through a pipe or the stiffness of a bar by twice as much' if twice else ''}; a finer mesh of the surface helps", RoundSurfaceWarning, stacklevel=stacklevel)
