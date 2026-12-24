# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CURVED-VOLUME``: a cylinder or a sphere that its flat mesh faces make smaller than it is drawn.

The nodes of a sampled surface lie on it, so the body inside loses the volume between the faces and the surface: 39 % of a
sphere smaller than an element, 7.5 % of such a cylinder. Every total over the body (heat, charge, mass) loses as much.
The loss is measured on the mesh; the advised element size is the largest at which meshloom's own sampling keeps it below
the limit. A solve that curves the faces of a spherical hole (ten-node tetrahedra with edge midpoints on the sphere) is
judged on those faces: 0.22 % where the flat ones lose 12.7 %."""
import functools
import math

import numpy as np

#: the share of a curved body's volume that its mesh may miss without a word
LOSS_LIMIT = 0.02


def missing(kind, faces, nodes, centre, radius) -> float:
    """The share of the volume behind the mesh ``faces`` (F, 3) of one curved surface that they cut off: a whole sphere, or
    the part of a cylinder (axis z) at the heights of the faces. ``nodes`` in m, ``centre`` (x, y) or (x, y, z)."""
    d = len(centre)
    p = np.asarray(nodes, dtype=float)[np.asarray(faces, dtype=np.int64)][:, :, :]
    p = np.concatenate([p[:, :, :d] - np.asarray(centre, dtype=float), p[:, :, d:]], axis=2)
    normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]) / 2
    inside = np.abs(np.einsum("fi,fi->f", normal[:, :d], p[:, :, :d].mean(axis=1))).sum() / d
    if kind == "sphere":
        return 1.0 - inside / (4.0 * math.pi / 3.0 * radius ** 3)
    angle = np.arctan2(p[:, :, 1], p[:, :, 0])
    angle = angle - angle[:, :1]
    angle -= 2 * math.pi * np.round(angle / (2 * math.pi))
    z = p[:, :, 2] - p[:, :1, 2]
    turned = np.abs(angle[:, 1] * z[:, 2] - angle[:, 2] * z[:, 1]).sum() / 2             # 2 pi times the height covered
    return 1.0 - inside / (turned * radius ** 2 / 2)


#: Dunavant's six-point rule on the triangle, exact to degree 4: barycentric coordinates and weights (sum 1)
_RULE = [(np.roll((1 - 2 * a, a, a), i), w) for a, w in ((0.445948490915965, 0.223381589678011),
                                                       (0.091576213509771, 0.109951743655322)) for i in range(3)]


def missing_curved(faces, nodes, centre, radius) -> float:
    """``missing`` of a sphere whose faces are six-node triangles with the edge midpoints moved onto it."""
    p = (np.asarray(nodes, dtype=float)[np.asarray(faces, dtype=np.int64)] - np.asarray(centre, dtype=float)) / radius
    middle = p + p[:, [1, 2, 0]]                                                     # of the edges 01, 12, 20
    x = np.concatenate([p, middle / np.linalg.norm(middle, axis=2, keepdims=True)], axis=1)
    inside = 0.0
    for (a, b, c), weight in _RULE:
        shape = (a * (2 * a - 1), b * (2 * b - 1), c * (2 * c - 1), 4 * a * b, 4 * b * c, 4 * c * a)
        along_b = (1 - 4 * a, 4 * b - 1, 0, 4 * (a - b), 4 * c, -4 * c)
        along_c = (1 - 4 * a, 0, 4 * c - 1, -4 * b, 4 * b, 4 * (a - c))
        at, u, v = (np.einsum("i,fij->fj", np.asarray(q, dtype=float), x) for q in (shape, along_b, along_c))
        inside += weight / 6 * np.abs(np.einsum("fj,fj->f", at, np.cross(u, v))).sum()
    return 1.0 - inside / (4.0 * math.pi / 3.0)


@functools.lru_cache(maxsize=None)
def _sphere_loss(frequency, curved=False) -> float:
    from meshloom import builder
    out = builder.sphere_patch((0.0, 0.0, 0.0), 1.0, frequency=frequency)
    faces, points = out["triangles"], np.asarray(out["points"])
    return missing_curved(faces, points, (0.0, 0.0, 0.0), 1.0) if curved else missing("sphere", faces, points, (0.0, 0.0, 0.0), 1.0)


def _cylinder_loss(segments) -> float:
    """Of a side whose rings are turned by half a step: a prismatoid between two regular polygons."""
    ring = segments / 2 * math.sin(2 * math.pi / segments)
    middle = segments * math.cos(math.pi / (2 * segments)) ** 2 * math.sin(math.pi / segments)
    return 1.0 - (ring / 3 + 2 * middle / 3) / math.pi


def enough(kind, radius, curved=False) -> float:
    """An element size (m) at which meshloom samples the surface finely enough, rounded down to two digits."""
    from meshloom import builder
    count = builder.sphere_frequency if kind == "sphere" else builder.circle_segments
    loss = functools.partial(_sphere_loss, curved=curved) if kind == "sphere" else _cylinder_loss
    low, high = 0.05 * radius, 2.0 * radius
    for _ in range(50):
        h = 0.5 * (low + high)
        low, high = (h, high) if loss(count(radius, h)) <= LOSS_LIMIT else (low, h)
    step = 10.0 ** (math.floor(math.log10(low)) - 1)
    return math.floor(low / step) * step


def notes(comp, surfaces, provenance, nodes, curved=False) -> list:
    """``W-CURVED-VOLUME`` of a mesh. ``surfaces``: ``(kind, part name, feature index, centre, radius)`` in m. Bodies of one
    kind, radius and loss share one warning, at the first of them. ``curved``: the solve curves these faces (spheres)."""
    from physmat.units import Diagnostic
    groups = {}
    for kind, part, index, centre, radius in surfaces:
        faces = provenance.get(part)
        if faces is None or not len(faces):
            continue
        loss = missing_curved(faces, nodes, centre, radius) if curved else missing(kind, faces, nodes, centre, radius)
        if loss > LOSS_LIMIT:
            groups.setdefault((kind, radius, round(loss, 3), comp.features[index].material is None), []).append((index, loss))
    out = []
    for (kind, radius, _loss, void), bodies in groups.items():
        index, loss = bodies[0]
        names = [comp.features[i].id for i, _ in bodies]
        many = len(names) > 1
        who = ", ".join(repr(n) for n in names[:4]) + (f" and {len(names) - 4} more" if len(names) > 4 else "")
        what = f"{'the holes' if void and many else 'the hole' if void else kind + 's' if many else kind} {who}"
        out.append(Diagnostic("W-CURVED-VOLUME", f"geometry.components.{comp.name}.features[{index}]", (
            f"{what} (radius {radius:.4g} m) {'have' if many else 'has'} {100 * loss:.3g} % less volume in the mesh than "
            f"drawn: its surface is made of {'curved' if curved else 'flat'} faces about as long as the elements beside it. "
            + ("The body around it is larger by as much. " if void else "Heat, charge and mass summed over it are short by "
               "as much. ") +
            f"An element size of {enough(kind, radius, curved):.2g} m there (mesh.element_size, or element_size of a region beside "
            f"the surface) keeps this below {100 * LOSS_LIMIT:g} %")))
    return out
