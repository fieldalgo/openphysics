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

#: the share of a curved body's volume, or of the answer that depends on it (``reaches``), that its mesh may miss without a word
LOSS_LIMIT = 0.02
FLOW = frozenset({"flow.stokes3d", "flow.navier_stokes3d", "flow.transient_navier_stokes3d", "thermal.conjugate3d"})
INDUCED = frozenset({"em.eddy_current3d", "em.transient_eddy3d", "em.induction_heating3d", "em.moving_conductor3d"})
_BAR = ("Its stiffness in bending and torsion is short by about {answer} %, "
        "its axial stiffness and its mass by about {volume} %. ")
#: mechanics whose answers follow the volume itself: the share of a fibre or an inclusion
BY_VOLUME = frozenset({"mechanics.homogenization3d", "mechanics.topology3d"})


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


def _aligned(faces, nodes) -> bool:
    """Whether every face of a cylinder's side has an edge along the axis (``mesh.cylinder_rings: "aligned"``): a true prism."""
    p = np.asarray(nodes, dtype=float)[np.asarray(faces, dtype=np.int64)][:, :, :2]
    return bool((p == p[:, [1, 2, 0]]).all(axis=2).any(axis=1).all())


def _cylinder_loss(segments, aligned=False) -> float:
    """Of a side whose rings are turned by half a step, a prismatoid between two regular polygons; of a prism, ``aligned``."""
    ring = segments / 2 * math.sin(2 * math.pi / segments)
    if aligned:
        return 1.0 - ring / math.pi
    middle = segments * math.cos(math.pi / (2 * segments)) ** 2 * math.sin(math.pi / segments)
    return 1.0 - (ring / 3 + 2 * middle / 3) / math.pi


def enough(kind, radius, curved=False, limit=LOSS_LIMIT, aligned=False) -> float:
    """An element size (m) at which meshloom samples the surface finely enough, rounded down to two digits."""
    from meshloom import builder
    count = builder.sphere_frequency if kind == "sphere" else builder.circle_segments
    loss = functools.partial(_sphere_loss, curved=curved) if kind == "sphere" else functools.partial(
        _cylinder_loss, aligned=aligned)
    low, high = 0.05 * radius, 2.0 * radius
    for _ in range(50):
        h = 0.5 * (low + high)
        low, high = (h, high) if loss(count(radius, h)) <= limit else (low, h)
    step = 10.0 ** (math.floor(math.log10(low)) - 1)
    return math.floor(low / step) * step


def surfaces(comp) -> list:
    """``(kind, part name, feature index, centre, radius)`` in m of the cylinders and spheres of a 3D component."""
    out = []
    for i, f in enumerate(comp.features):
        if f.type in ("cylinder", "sphere"):
            keys, part = (("cx", "cy"), "side") if f.type == "cylinder" else (("cx", "cy", "cz"), "surface")
            out.append((f.type, f"{f.id}.{part}", i, tuple(float(f.data[k]) * 1e-12 for k in keys), float(f.data["r"]) * 1e-12))
    return out


def _free(mesh, faces, alike) -> bool:
    """Whether over half of a side's area has no material like the body's behind it: the outside, a void, or a region whose index
    is not in ``alike``. The body's own region counts as alike, so exactly one tetrahedron of the two may be."""
    corners = np.sort(np.asarray(mesh.tets)[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    faces = np.asarray(faces, dtype=np.int64)
    size = len(mesh.nodes)
    key = lambda f: (f[:, 0].astype(np.int64) * size + f[:, 1]) * size + f[:, 2]         # noqa: E731
    wanted, back = np.unique(key(np.sort(faces, axis=1)), return_inverse=True)
    at = np.searchsorted(wanted, own := key(corners))
    hit = np.flatnonzero((at < len(wanted)) & (wanted[np.minimum(at, len(wanted) - 1)] == own))
    regions = np.zeros(len(mesh.tets), dtype=int) if mesh.regions is None else np.asarray(mesh.regions)
    same = np.bincount(at[hit], weights=np.isin(regions[hit // 4], list(alike)), minlength=len(wanted))[back]
    p = np.asarray(mesh.nodes)[faces]
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    return bool(area[same < 2].sum() > area.sum() / 2)


def _bore(comp, index) -> int | None:
    """The feature index of the widest void cylinder on the whole axis of a cylinder: the inside of a tube."""
    d, found = comp.features[index].data, None
    for i, f in enumerate(comp.features):
        if (i > index and f.type == "cylinder" and f.material is None and (f.data["cx"], f.data["cy"]) == (d["cx"], d["cy"])
                and f.data["r"] < d["r"] and f.data["zmin"] <= d["zmin"] and f.data["zmax"] >= d["zmax"]
                and (found is None or f.data["r"] > comp.features[found].data["r"])):
            found = i
    return found


def _tube(outside, inside, ratio) -> tuple:
    """The change of a tube's second moment and of its section, from the losses of its two sides and the ratio of its radii."""
    return 2 * (ratio ** 4 * inside - outside) / (1 - ratio ** 4), (ratio ** 2 * inside - outside) / (1 - ratio ** 2)


def _enough_tube(outer, inner, aligned) -> float:
    """An element size (m) at which both changes of a tube stay within the limit, two digits."""
    from meshloom.builder import circle_segments
    h = 0.9 * outer
    while True:
        step = 10.0 ** (math.floor(math.log10(h)) - 1)
        size = math.floor(h / step) * step
        change = _tube(*(_cylinder_loss(circle_segments(r, size), aligned) for r in (outer, inner)), inner / outer)
        if max(map(abs, change)) <= LOSS_LIMIT or size < 0.02 * outer:
            return size
        h *= 0.95


def reaches(doc, mesh, provenance) -> dict:
    """``{feature index: (factor, sentence)}``: where the answer of the document's physics does not change by the
    lost volume itself. An answer that goes as radius ** p loses p / 2 of it on a cylinder and p / 3 on a sphere: the flow of a
    round pipe has p = 4, the loss of currents that a slow field induces p = 4 and 5 (less in a thin skin), the focal distance of a
    ball or rod lens p = 1, the bending and torsional stiffness of a bar p = 4. A body that lies in more of the same (a cylinder in
    a solid block, in a fluid, in a conductor) has no such answer of its own (``_free``)."""
    from .thermal3d import _curved_regions
    comp, materials = doc.component, doc.si.get("materials") or {}
    placed, names = _curved_regions(comp), list(mesh.region_names or ())
    out = {}

    def take(kinds, takes, factors, sentence):
        """The bodies of ``kinds`` whose material ``takes``, not inside others that do."""
        alike = {n for n, name in enumerate(names) if takes(materials.get(placed.get(name)) or {})}
        for i, f in enumerate(comp.features):
            part = f"{f.id}.{'side' if f.type == 'cylinder' else 'surface'}"
            if (f.type in kinds and f.material is not None and takes(materials.get(f.material) or {})
                    and len(faces := provenance.get(part, ())) and _free(mesh, faces, alike)):
                out[i] = (factors[f.type], sentence)

    for p in doc.si["physics"].values():
        kind = p["type"]
        if kind in FLOW:
            take(("cylinder",), lambda m: "dynamic_viscosity" in m, {"cylinder": 2.0},
                 "The flow at a given pressure drop is short by about {answer} %. ")
        elif kind == "em.rays3d":
            for i, f in enumerate(comp.features):
                if f.type in ("cylinder", "sphere") and f.material is not None:
                    out[i] = (1 / 2 if f.type == "cylinder" else 1 / 3, "The distance at which it focuses rays is short by about {answer} %. ")
        elif kind.startswith(("mechanics.", "piezoelectric.")) and kind not in BY_VOLUME:
            take(("cylinder",), lambda m: True, {"cylinder": 2.0},
                 _BAR)
        elif kind in INDUCED:
            driven = {c.get("region") for c in (p.get("conductors") or {}).values()}         # their current is given, not induced
            take(("cylinder", "sphere"), lambda m: bool(m.get("electrical_conductivity")), {"cylinder": 2.0, "sphere": 5 / 3},
                 "The loss of the currents induced in it is short by up to about {answer} %. ")
            for i in [i for i in out if comp.features[i].region in driven]:
                del out[i]
    return out


def judged(doc, found, provenance, mesh, curved=False) -> list:
    """The mesher's diagnostics ``found`` with ``W-CURVED-VOLUME`` judged for the document's physics. ``curved``: the solve curves
    the faces of the spherical holes."""
    if not surfaces(doc.component):
        return list(found)
    reach = reaches(doc, mesh, provenance)
    if not reach and not curved:
        return list(found)
    return [d for d in found if d.code != "W-CURVED-VOLUME"] + notes(doc.component, provenance, mesh.nodes, reach, curved)


def notes(comp, provenance, nodes, reach=None, curved=False) -> list:
    """``W-CURVED-VOLUME`` of a mesh whose faces on each surface are ``provenance[part]``. Bodies of one kind, radius and loss
    share one warning, at the first of them. ``reach``, ``curved``: see ``reaches`` and ``judged``."""
    from physmat.units import Diagnostic
    groups, tubes = {}, []
    for kind, part, index, centre, radius in surfaces(comp):
        faces = provenance.get(part)
        if faces is None or not len(faces):
            continue
        void = comp.features[index].material is None
        rounded = curved and void and kind == "sphere"
        loss = missing_curved(faces, nodes, centre, radius) if rounded else missing(kind, faces, nodes, centre, radius)
        factor, what = (reach or {}).get(index, (1.0, None))
        prism = kind == "cylinder" and _aligned(faces, nodes)
        bore = _bore(comp, index) if what is _BAR else None
        if bore is not None and (inside := provenance.get(f"{comp.features[bore].id}.side")) is not None and len(inside):
            inner = float(comp.features[bore].data["r"]) * 1e-12
            change = _tube(loss, missing("cylinder", inside, nodes, centre, inner), inner / radius)
            if max(map(abs, change)) > LOSS_LIMIT:
                tubes.append((index, loss, radius, change, _enough_tube(radius, inner, prism)))
        elif loss * factor > LOSS_LIMIT:
            groups.setdefault((kind, radius, round(loss, 3), void, rounded, factor, what, prism), []).append((index, loss))
    out = []
    for (kind, radius, _loss, void, rounded, factor, what, prism), bodies in groups.items():
        index, loss = bodies[0]
        names = [comp.features[i].id for i, _ in bodies]
        many = len(names) > 1
        who = ", ".join(repr(n) for n in names[:4]) + (f" and {len(names) - 4} more" if len(names) > 4 else "")
        body = f"{'the holes' if void and many else 'the hole' if void else kind + 's' if many else kind} {who}"
        limit = LOSS_LIMIT / factor
        out.append(Diagnostic("W-CURVED-VOLUME", f"geometry.components.{comp.name}.features[{index}]", (
            f"{body} (radius {radius:.4g} m) {'have' if many else 'has'} {100 * loss:.3g} % less volume in the mesh than "
            f"drawn: its surface is made of {'curved' if rounded else 'flat'} faces about as long as the elements beside it. "
            + ("The body around it is larger by as much. " if void else what.format(answer=f"{100 * factor * loss:.2g}", volume=f"{100 * loss:.2g}")
               if what else "Heat, charge and mass summed over it are short by as much, and a body that surrounds it is larger by that volume. ") +
            f"An element size of {enough(kind, radius, rounded, limit, prism):.2g} m there (mesh.element_size, or element_size of a "
            f"region beside {'it, not of the hole itself' if void else 'the surface'}) keeps the lost volume below {100 * limit:.2g} %")))
    for index, loss, radius, (bending, section), size in tubes:
        out.append(Diagnostic("W-CURVED-VOLUME", f"geometry.components.{comp.name}.features[{index}]", (
            f"cylinder {comp.features[index].id!r} (radius {radius:.4g} m) with its bore: both sides are made of flat faces about as long "
            f"as the elements beside them, which changes its stiffness in bending and torsion by about {100 * bending:+.2g} % and its "
            f"axial stiffness and its mass by about {100 * section:+.2g} %. An element size of {size:.2g} m there (mesh.element_size, or "
            f"element_size of a region beside the surface) keeps both within {100 * LOSS_LIMIT:g} %")))
    return out
