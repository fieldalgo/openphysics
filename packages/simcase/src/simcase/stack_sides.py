# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``W-TOP-IS-A-SIDE``: a stack of layers whose sides ``top`` and ``bottom`` may be meant as its upper and lower face.

The layers of a 3D component that holds one ``layers`` feature are stacked along z, so its upper face is ``z1`` and
its lower face ``z0``; ``top`` and ``bottom`` are the sides at the domain's ymax and ymin. A load given to ``top`` is
on that side, and the answer says nothing of it. The document cannot tell what was meant; two patterns are reported,
once at each key that names a side:

- the physics names ``top`` or ``bottom`` and never ``z0`` or ``z1``;
- a key other than supports (by word, or by component as ``prescribed_displacement``) names one of ``top`` and ``bottom``, but neither the other nor the end it may be meant as
  (``z1`` for ``top``, ``z0`` for ``bottom``): ``top`` alone, or ``z0`` with ``top``, where one of the two was mended.

Not found: supports on ``bottom`` alone with the load on ``z1``, which is also a cantilever held at a side. Not
judged: a physics entry whose ``gravitational_acceleration`` points along y only (thermal.buoyant3d), where ``top`` and
``bottom`` are the upper and lower faces by its own gravity. Reported though it is meant: one side of
a model cut at its planes of symmetry, such as ``z0``, ``right`` and ``top`` cooled and ``z1`` heated.
"""

from __future__ import annotations

from physmat.units import Diagnostic

CODE = "W-TOP-IS-A-SIDE"
SIDES = {"bottom": ("ymin", "z0", "lower"), "top": ("ymax", "z1", "upper")}
ENDS = frozenset({"z0", "z1"})
#: keys of the 3D kinds below which the document's own names stand (a region, a coil, a pair, a point, a bolt), not boundaries
OWN_NAMES = frozenset({"heat_source_density", "narrow_ducts", "coils", "conductors", "contact", "initial_displacement",
                       "initial_velocity", "response_points", "material_axes", "releases", "elements", "motion", "bolts", "joints", "links",
                       "springs", "point_masses", "inputs", "outputs", "interfaces", "semi_axes",
                       "load_cases", "observation_points", "porous_regions", "perforated_plates", "acoustic_screens", "bonded_sheets",
                       "wheel_body_force_density", "initial_temperature", "translation"})
#: keys whose text is a boundary even when a region has the same name
BOUNDARY_TEXTS = frozenset({"boundary", "boundaries"})
#: what the walls of a duct do to particles: a duct is not a stack, and its floor is where gravity points
WALLS = frozenset({"wall_actions"})


def _named(value, path, own):
    """``(path of the key, the boundary name)`` of every side or end that ``value`` names; ``own``: the region and
    feature names of the component, which a text may mean instead."""
    if path and path[-1] in WALLS:
        return
    if isinstance(value, dict):
        key = path[-1] if path else None
        for k, v in value.items():
            if key not in OWN_NAMES and (k in SIDES or k in ENDS):
                yield path, k
            yield from _named(v, path + (k,), own)
    elif isinstance(value, list):
        for v in value:
            yield from _named(v, path, own)
    elif isinstance(value, str) and (value in SIDES or value in ENDS) and (value not in own or path[-1] in BOUNDARY_TEXTS):
        yield path, value


def named_faces(physics, own=()) -> dict:
    """``{key path: the names of its sides and ends}`` over the physics entries, in the document's order."""
    out: dict = {}
    for path, name in _named(physics, (), frozenset(own)):
        out.setdefault(path, set()).add(name)
    return out


def _supports(path) -> bool:
    """A key that holds the body: supports by word or, by component, ``prescribed_displacement``."""
    return path[-1].endswith(("supports", "prescribed_displacement", "prestress_displacement"))


def _together(path):
    """The key judged as one: ``inputs`` for the ``boundary`` of each input, which are the entries of one ``convection`` elsewhere."""
    return path[:-2] if len(path) > 2 and path[-1] == "boundary" else path


def _gravity_along_y(entry) -> bool:
    """A physics entry whose gravitational_acceleration has a nonzero y component and none other."""
    g = entry.get("gravitational_acceleration") if isinstance(entry, dict) else None
    if not isinstance(g, (list, tuple)) or len(g) != 3:
        return False
    try:
        x, y, z = (float(str(c).split()[0]) for c in g)
    except (ValueError, IndexError):
        return False
    return y != 0 and x == 0 and z == 0


def side_warnings(model, physics) -> list[tuple[str, Diagnostic]]:
    """``(the component's path, whose accept acknowledges it, the warning)`` of a parsed geometry (``GeometryModel``) and the authored ``physics`` block."""
    solids = [c for c in model.components.values() if c.dimension == "3d"]
    if len(solids) != 1 or not isinstance(physics, dict):
        return []
    physics = {k: v for k, v in physics.items() if not _gravity_along_y(v)}
    (comp,) = solids
    if len(comp.features) != 1 or comp.features[0].type != "layers":
        return []
    f = comp.features[0]
    if any("footprint" in lay for lay in f.data["layers"]):
        return []
    faces = named_faces(physics, {f.id} | {lay.get("region") or lay.get("material") for lay in f.data["layers"]})
    no_end = not any(names & ENDS for names in faces.values())
    where, out, group = f"geometry.components.{comp.name}", [], {}
    for path, names in faces.items():
        group.setdefault(_together(path), set()).update(names)
    for path, names in faces.items():
        sides, near = sorted(names & SIDES.keys()), group[_together(path)]
        if sides and (no_end or (len(near & SIDES.keys()) == 1 and SIDES[sides[0]][1] not in near and not _supports(path))):
            what = " and ".join(f"{s!r} is the side at y = {comp.to_unit(comp.domain[SIDES[s][0]]):.15g} {comp.length_unit}"
                                for s in sides)
            ends = " and ".join(f"write {SIDES[s][1]!r} for its {SIDES[s][2]} face" for s in sides)
            out.append((where, Diagnostic(CODE, ".".join(("physics", *path)), f"{what}: the layers are stacked along z; {ends}. "
                                  f'If the side is meant, write "accept": {{"{CODE}": "<reason>"}} in {where}.')))
    return out
