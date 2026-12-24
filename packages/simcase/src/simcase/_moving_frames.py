# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Porous absorbers whose frame moves in planar ``acoustics.thermoviscous2d`` documents: how the frame sits on its walls
(``frame_mounting``), airtight sheets glued to it (``bonded_sheets``), and the results. The regions, with ``"frame": "moving"``, are in
``_porous_absorbers``; the equations are ``galerkin.porous_acoustics.MovingFrame``'s."""
import math

import numpy as np

from .diagnostics import DocumentError
from ._porous_absorbers import moving, named

KEYS = ("frame_mounting", "bonded_sheets")


def _refuse(message, path, code="E-CONTRACT"):
    raise DocumentError(f"{path}: {message}", path=path, code=code)


def validate(h, p, path, axisymmetric, layers):
    """Every check before meshing. ``h`` is the region hand-off, ``layers`` the plates and screens of the document."""
    from .em_axisymmetric import boundary_choices, check_boundary_name, interior_selections
    regions = moving(p)
    if not regions:
        for key in KEYS:
            if p.get(key):
                _refuse('belongs to a region of porous_regions with "frame": "moving", and there is none', f"{path}.{key}")
        return
    if axisymmetric:
        _refuse("a moving frame is solved in a planar component (dimension 2d) only", f"{path}.porous_regions.{sorted(regions)[0]}.frame")
    rc, inside = h.complex(), interior_selections(h)
    allowed, axis = boundary_choices(h)
    exterior = set(rc.exterior_curves())
    beside = lambda i: {rc.cells[k].region for k in (rc.curves[i].left, rc.curves[i].right) if k is not None and k >= 0}
    of = lambda name: set(rc.selections[name][1]) if name in rc.selections else {i for i in exterior if rc.curves[i].tag == name}
    touched = {i for i in exterior if beside(i) & regions}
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
        value = entry["surface_mass_density"]
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not (value > 0 and math.isfinite(value)):
            _refuse("one finite number above 0", f"{at}.surface_mass_density", "E-DOMAIN")
        for i in of(name):
            pair = beside(i)
            if i in exterior or len(pair & regions) != 1 or pair & set(p["porous_regions"]) != pair & regions:
                _refuse(f"{name!r} must lie between a region with a moving frame and the gas", at)
            if taken.setdefault(i, ("bonded_sheets", name)) != ("bonded_sheets", name):
                _refuse(f"{name!r} and {taken[i][1]!r} of {taken[i][0]} share a part", at)


def arguments(p):
    """The engine's arguments of the mounting and the sheets, {} without a moving frame."""
    if not moving(p):
        return {}
    held = p.get("frame_mounting") or {}
    return {"bonded_walls": tuple(n for n, how in held.items() if how == "bonded"), "sliding_walls": tuple(n for n, how in held.items() if how == "sliding"),
            "surface_mass_density": {name: float(entry["surface_mass_density"]) for name, entry in (p.get("bonded_sheets") or {}).items()} or None}


def more_unknowns(b, mesh, p):
    """The displacement's unknowns: two at every P2 node of the regions whose frame moves."""
    cells = named(mesh.regions, list(mesh.region_names), moving(p))
    return 2 * len(np.unique(np.asarray(b.space.cells)[cells]))


def refusal(exc, path):
    """The refusals the engine makes after meshing, at the key they belong to."""
    text = str(exc)
    if any(word in text for word in ("bonded_walls", "sliding_walls", "two walls that hold")):
        raise DocumentError(f"{path}.frame_mounting: {text}", path=f"{path}.frame_mounting", code="E-CONTRACT") from exc


def summary(p):
    """The mounting and the sheets as the document gives them."""
    from .results_common import value_object as vo
    out = {"frame_mounting": dict(p.get("frame_mounting") or {})}
    if p.get("bonded_sheets"):
        out["bonded_sheets"] = {name: {"surface_mass_density": vo(float(e["surface_mass_density"]), "surface_mass_density")} for name, e in p["bonded_sheets"].items()}
    return out
