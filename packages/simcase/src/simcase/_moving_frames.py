# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Porous absorbers whose frame moves in ``acoustics.thermoviscous2d`` and ``acoustics.pressure3d`` documents: how the frame sits on its
walls (``frame_mounting``), airtight sheets glued to it (``bonded_sheets``), and the results. The regions, with ``"frame": "moving"``, are in
``_porous_absorbers``; the equations are ``galerkin.porous_acoustics.MovingFrame``'s."""
import math
import re

import numpy as np

from .diagnostics import DocumentError
from ._porous_absorbers import moving, named

KEYS = ("frame_mounting", "bonded_sheets")
#: what a 3D result says of its fields
SAVED = ("solved on ten-node tetrahedra with the frame's displacement; the fields hold the values at the vertices and are linear between them, coarser "
         "than the solution, whose powers, means and coefficients are taken before that")


def _refuse(message, path, code="E-CONTRACT"):
    raise DocumentError(f"{path}: {message}", path=path, code=code)


def _none_moves(p, path):
    """Whether no frame moves, where neither key may stand."""
    if moving(p):
        return False
    for key in KEYS:
        if p.get(key):
            _refuse('belongs to a region of porous_regions with "frame": "moving", and there is none', f"{path}.{key}")
    return True


def _check_mass(entry, at):
    value = entry["surface_mass_density"]
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not (value > 0 and math.isfinite(value)):
        _refuse("one finite number above 0", f"{at}.surface_mass_density", "E-DOMAIN")


def validate(h, p, path, layers):
    """Every check before meshing. ``h`` is the region hand-off, ``layers`` the plates and screens of the document."""
    from .em_axisymmetric import boundary_choices, check_boundary_name, interior_selections
    regions = moving(p)
    if _none_moves(p, path):
        return
    rc, inside = h.complex(), interior_selections(h)
    allowed, axis = boundary_choices(h)
    exterior = set(rc.exterior_curves())
    beside = lambda i: {rc.cells[k].region for k in (rc.curves[i].left, rc.curves[i].right) if k is not None and k >= 0}
    of = lambda name: set(rc.selections[name][1]) if name in rc.selections else {i for i in exterior if rc.curves[i].tag == name}
    touched = {i for i in exterior if beside(i) & regions and (axis is None or rc.curves[i].tag != axis)}     # the axis needs nothing
    open_ends = {i: name for key in ("prescribed_acoustic_pressure", "specific_acoustic_impedance") for name in p.get(key) or {} for i in of(name)}
    owner = {}
    for name in p.get("frame_mounting") or {}:
        at = f"{path}.frame_mounting.{name}"
        check_boundary_name(name, at, allowed, axis, what="frame_mounting", interior=inside)
        own = of(name) & touched
        if not own:
            _refuse(f"no moving frame touches {name!r}", at)
        for i in own:
            if i in open_ends:
                _refuse(f"{open_ends[i]!r} has a pressure or an impedance beside the moving frame, where the frame is free", at)
            if owner.setdefault(i, name) != name:
                _refuse(f"{name!r} and {owner[i]!r} share a part of the frame's wall", at)
    left = sorted(touched - set(owner) - set(open_ends))
    if left:
        names = sorted({rc.curves[i].tag or "outer" for i in left} | {n for n in rc.selections if n not in inside and set(left) & set(rc.selections[n][1])})
        _refuse(f"a moving frame touches a wall that has no entry (on {', '.join(map(repr, names))}): \"bonded\" where it is glued, \"sliding\" on a symmetry line or "
                "where it slides", f"{path}.frame_mounting", "E-KEY-MISSING")
    taken = {i: (key, name) for key, name, _entry in layers for i in of(name)}
    for name, entry in (p.get("bonded_sheets") or {}).items():
        at = f"{path}.bonded_sheets.{name}"
        if name in allowed or name not in inside:
            _refuse(f"{name!r} is not a boundary selection between two regions (such selections here: {sorted(inside) or 'none'})", at, "E-SELECTION-UNKNOWN")
        _check_mass(entry, at)
        for i in of(name):
            pair = beside(i)
            if i in exterior or len(pair & regions) != 1 or pair & set(p["porous_regions"]) != pair & regions:
                _refuse(f"{name!r} must lie between a region with a moving frame and the gas", at)
            if taken.setdefault(i, ("bonded_sheets", name)) != ("bonded_sheets", name):
                _refuse(f"{name!r} and {taken[i][1]!r} of {taken[i][0]} share a part", at)


def covers(p, tags=None):
    """(surface_mass_density, frame_contact) of the engine: the glued sheets, and the cloths and plates on a moving frame. ``tags`` {key: prefix}
    of their names on a 3D mesh."""
    name_of = lambda key, name: (tags or {}).get(key, "") + name
    mass = {name_of("bonded_sheets", name): float(entry["surface_mass_density"]) for name, entry in (p.get("bonded_sheets") or {}).items()}
    contact = {name_of("perforated_plates", name): entry["frame_contact"] for name, entry in (p.get("perforated_plates") or {}).items() if "frame_contact" in entry}
    for name, entry in (p.get("acoustic_screens") or {}).items():
        if "frame_contact" in entry:                                      # glued to the frame, which carries it
            contact[name_of("acoustic_screens", name)] = "carried"
            if "surface_mass_density" in entry:
                mass[name_of("acoustic_screens", name)] = float(entry["surface_mass_density"])
    return {"surface_mass_density": mass or None, "frame_contact": contact or None}


def arguments(p):
    """The engine's arguments of the mounting and the covers, {} without a moving frame."""
    if not moving(p):
        return {}
    held = p.get("frame_mounting") or {}
    return {"bonded_walls": tuple(n for n, how in held.items() if how == "bonded"), "sliding_walls": tuple(n for n, how in held.items() if how == "sliding"),
            **covers(p)}


def more_unknowns(b, mesh, p):
    """The displacement's unknowns: two at every P2 node of the regions whose frame moves."""
    cells = named(mesh.regions, list(mesh.region_names), moving(p))
    return 2 * len(np.unique(np.asarray(b.space.cells)[cells]))


def refusal(exc, path):
    """The refusals the engine makes after meshing, at the key they belong to."""
    text = re.sub(r"'(?:acoustic:[^']*\+)?frame:([^']*)'", r"'\1'", str(exc))            # the tags of ``tagged3d``
    if any(word in text for word in ("bonded_walls", "sliding_walls", "two walls that hold", "a curved wall")):
        raise DocumentError(f"{path}.frame_mounting: {text}", path=f"{path}.frame_mounting", code="E-CONTRACT") from exc


def summary(p):
    """The mounting and the sheets as the document gives them."""
    from .results_common import value_object as vo
    out = {"frame_mounting": dict(p.get("frame_mounting") or {})}
    if p.get("bonded_sheets"):
        out["bonded_sheets"] = {name: {**({"between": list(e["between"])} if "between" in e else {}), "surface_mass_density": vo(float(e["surface_mass_density"]), "surface_mass_density")} for name, e in p["bonded_sheets"].items()}
    return out


# ----------------------------------------------------------------------------- acoustics.pressure3d

def validate3d(p, path, check_name):
    """The checks of a 3D document before meshing, beside those of ``_perforated_plates.validate3d`` on ``between``. ``check_name(name, where)`` refuses a
    name that is no boundary."""
    if _none_moves(p, path):
        return
    for name in p.get("frame_mounting") or {}:
        check_name(name, f"{path}.frame_mounting.{name}")
    for name, entry in (p.get("bonded_sheets") or {}).items():
        at = f"{path}.bonded_sheets.{name}"
        _check_mass(entry, at)
        pair = set(entry["between"])
        if len(pair & moving(p)) != 1 or pair & set(p["porous_regions"]) != pair & moving(p):
            _refuse(f"{name!r} must lie between a region with a moving frame and the gas", f"{at}.between")


def _face_numbers(faces, nodes):
    """One number per face, whatever the order of its corners."""
    a, b, c = np.sort(np.asarray(faces, dtype=np.int64).reshape(-1, 3), axis=1).T
    return (a * nodes + b) * nodes + c


def tagged3d(mesh, p, path, conditions, faces_of):
    """The mounting on the mesh of a 3D document: ({tag: faces} in place of ``conditions``, {tag: the condition's own tag}, {tag: "bonded" or "sliding"}).

    ``conditions`` {tag: faces} of the acoustic conditions, ``faces_of(name)`` the faces of a boundary. galerkin tags a face once, so a
    condition's faces beside a frame part from the rest of them, under the condition's tag and the wall's."""
    n = int(mesh.num_nodes)
    tets = np.asarray(mesh.tets)[named(mesh.regions, list(mesh.region_names), moving(p))]
    skin = np.unique(np.concatenate([_face_numbers(np.delete(tets, k, axis=1), n) for k in range(4)]))
    outside = np.asarray(mesh.outward_boundary_faces())
    beside = np.intersect1d(_face_numbers(outside, n), skin)
    free = [_face_numbers(conditions[f"acoustic:{b}"], n) for key in ("prescribed_acoustic_pressure", "specific_acoustic_impedance") for b in p.get(key) or {}]
    free, owner = np.concatenate([np.zeros(0, dtype=np.int64), *free]), {}
    for name in p.get("frame_mounting") or {}:
        at, own = f"{path}.frame_mounting.{name}", np.intersect1d(_face_numbers(faces_of(name), n), beside)
        if not len(own):
            _refuse(f"no moving frame touches {name!r}", at)
        if np.isin(own, free).any():
            _refuse(f"{name!r} has a pressure or an impedance beside the moving frame, where the frame is free", at)
        for other, theirs in owner.items():
            if np.isin(own, theirs).any():
                _refuse(f"{name!r} and {other!r} share a part of the frame's wall", at)
        owner[name] = own
    left = np.setdiff1d(beside, np.concatenate([free, *owner.values()]))
    if len(left):
        names = sorted(tag for tag, faces in mesh.tagged_faces.items() if np.isin(_face_numbers(faces, n), left).any())
        x, y, z = np.asarray(mesh.nodes)[outside[np.isin(_face_numbers(outside, n), left)][0]].mean(axis=0) * 1e3
        _refuse(f"a moving frame touches a wall that has no entry (on {', '.join(map(repr, names)) or 'an unnamed face'}, near ({x:.4g}, {y:.4g}, {z:.4g}) mm): "
                "\"bonded\" where it is glued, \"sliding\" on a symmetry plane or where it slides", f"{path}.frame_mounting", "E-KEY-MISSING")
    tags, source, held, taken = {}, {}, {}, np.concatenate([np.zeros(0, dtype=np.int64), *owner.values()])
    for tag, faces in conditions.items():
        key = _face_numbers(faces, n)
        for name, on in ((None, ~np.isin(key, taken)), *((name, np.isin(key, own)) for name, own in owner.items())):
            if on.any():
                part = tag if name is None else f"{tag}+frame:{name}"
                tags[part], source[part] = np.asarray(faces)[on], tag
                if name is not None:
                    held[part] = p["frame_mounting"][name]
    driven = np.concatenate([np.zeros(0, dtype=np.int64), *(_face_numbers(faces, n) for faces in conditions.values())])
    for name, own in owner.items():
        faces = outside[np.isin(_face_numbers(outside, n), np.setdiff1d(own, driven))]
        if len(faces):
            tags[f"frame:{name}"], held[f"frame:{name}"] = faces, p["frame_mounting"][name]
    return tags, source, held


def unknowns3d(mesh, p):
    """The unknowns of a 3D document with a moving frame: a pressure at every vertex and edge, three displacements at those of the frames."""
    n = int(mesh.num_nodes)

    def nodes(tets):
        pairs = np.sort(tets[:, [0, 1, 1, 2, 2, 0, 0, 3, 1, 3, 2, 3]].reshape(-1, 2), axis=1).astype(np.int64)
        return len(np.unique(tets)) + len(np.unique(pairs[:, 0] * n + pairs[:, 1]))
    tets = np.asarray(mesh.tets)
    return nodes(tets) + 3 * nodes(tets[named(mesh.regions, list(mesh.region_names), moving(p))])


def check_size3d(mesh, p):
    from galerkin.acoustics3d import MAX_MOVING_FRAME_UNKNOWNS as most, moving_frame_cost
    count = unknowns3d(mesh, p)
    if count > most:
        _refuse(f"{count:,} unknowns, a pressure per node and three displacements per node of the moving frame on ten-node tetrahedra; the limit is {most:,}. "
                f"It would take {moving_frame_cost(count)}. Use a larger mesh.element_size, a part of the model between sliding walls (a panel with two planes of symmetry needs a quarter), or a planar or axisymmetric acoustics.thermoviscous2d document",
                "mesh.element_size", "E-MESH-COUNT")


class AtVertices:
    """The fields of one solve on ten-node tetrahedra, at the vertices of ``opened``, the four-node mesh with the same cuts."""

    def __init__(self, solved, opened, cells):
        """``cells`` (T, 10) are the tetrahedra in the numbering of ``solved``."""
        self.solved, self.cells, self.tets = solved, np.asarray(cells), np.asarray(opened.tets)
        self.at = np.empty(int(opened.num_nodes), dtype=np.int64)
        self.at[self.tets] = self.cells[:, :4]
        self.acoustic_pressure, self.frame_displacement = solved.acoustic_pressure[self.at], solved.frame_displacement[self.at]

    def face_means(self, faces):
        """(F,) the mean pressure on ``faces`` (F, 3): that of a quadratic is the mean of its values at the midpoints."""
        n = len(self.at)
        ends = self.tets[:, [0, 1, 1, 2, 2, 0, 0, 3, 1, 3, 2, 3]].reshape(-1, 2).astype(np.int64)
        key, first = np.unique(ends.min(axis=1) * n + ends.max(axis=1), return_index=True)
        middle = self.cells[:, 4:].ravel()[first]
        pairs = np.sort(np.asarray(faces)[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1).astype(np.int64)
        return self.solved.acoustic_pressure[middle[np.searchsorted(key, pairs[:, 0] * n + pairs[:, 1])]].reshape(-1, 3).mean(axis=1)
