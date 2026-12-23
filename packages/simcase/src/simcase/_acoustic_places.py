# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Where a planar or axisymmetric ``acoustics.thermoviscous2d`` document can hold a perforated plate, a screen or an airtight sheet,
and which walls a moving frame would touch: for an editor, which offers these instead of asking for names.

Only the geometry and the names in the physics entry are read, so a document whose values are still missing or wrong has its
places too."""
import copy

LAYERS = ("perforated_plates", "acoustic_screens", "bonded_sheets")
#: a gas that every check accepts; the places do not depend on it
_GAS = {"source": "a stand-in; only the geometry is read", "mass_density": "1.2 kg/m^3", "speed_of_sound": "343 m/s", "dynamic_viscosity": "1.8e-5 Pa s",
        "thermal_conductivity": "0.026 W/(m K)", "specific_heat_capacity": "1006 J/(kg K)"}


def _geometry(tree):
    """The hand-off of the document's geometry with one gas in every region that is no void."""
    from .schema import Document
    from .thermal_regions import handoff_03
    geometry = copy.deepcopy(tree["geometry"])
    for component in geometry["components"].values():
        for item in [component["background"], *(component.get("features") or [])]:
            if item.get("material") is not None:
                item["material"] = "gas"
    entry = {"type": "acoustics.thermoviscous2d", "wall_model": "boundary_layer", "ambient_temperature": "293.15 K", "frequency": "100 Hz",
             "outward_normal_velocity": {"top": "1 m/s"}}
    return handoff_03(Document.from_dict({"openphysics": "0.3", "name": "places", "geometry": geometry, "materials": {"gas": _GAS},
                                          "physics": {"sound": entry}, "mesh": {"element_size": "1 mm"}, "study": {"type": "single"},
                                          "results": {"save_fields": False, "plots": False}}))


def acoustic_places(doc):
    """``{"places", "walls", "area_share"}`` of an ``acoustics.thermoviscous2d`` document, a ``Document`` or its dict.

    ``places``: every boundary between two regions, and every boundary selection inside the gas that is not one of those,
    ``{"between": [region, region] or None, "selection": its name in the geometry or None, "held": [key, name] or None}``;
    ``held`` is the plate, screen or sheet that lies on it or on a part of it. ``walls``: {region: [boundary names]} that a
    moving frame of the region needs in ``frame_mounting``: the parts of its outline on the outside of the gas, without those
    that have a pressure or an impedance. ``area_share``: {region: its share of the domain's area}."""
    from .em_axisymmetric import boundary_choices, interior_selections
    tree = doc if isinstance(doc, dict) else doc.data
    p = next(iter(tree["physics"].values()))
    h = _geometry(tree)
    rc, inside = h.complex(), interior_selections(h)
    exterior = set(rc.exterior_curves())
    region = lambda k: None if k is None or k < 0 or rc.cells[k].material is None else rc.cells[k].region
    beside = [{region(c.left), region(c.right)} - {None} for c in rc.curves]
    chosen = {name: set(rc.selections[name][1]) for name in sorted(inside)}
    held = [(key, name, chosen[name]) for key in LAYERS for name in p.get(key) or {} if name in chosen]
    holder = lambda curves: next(([key, name] for key, name, own in held if own & curves), None)
    pairs = {}
    for i, both in enumerate(beside):
        if len(both) == 2 and i not in exterior:
            pairs.setdefault(tuple(sorted(both)), set()).add(i)
    places, used = [], set()
    for pair, curves in sorted(pairs.items()):
        same = [name for name, own in chosen.items() if own == curves]
        used |= set(same)
        at = holder(curves)
        name = at[1] if at and at[1] in same else same[0] if same else None
        places.append({"between": list(pair), "selection": name, "held": at})
    for name, own in chosen.items():
        both = {frozenset(beside[i]) for i in own}
        if name not in used:
            places.append({"between": sorted(both.pop()) if len(both) == 1 else None, "selection": name, "held": holder(own)})
    allowed, _axis = boundary_choices(h)
    of = lambda name: set(rc.selections[name][1]) if name in rc.selections else {i for i in exterior if rc.curves[i].tag == name}
    ends = {i for key in ("prescribed_acoustic_pressure", "specific_acoustic_impedance") for name in p.get(key) or {} for i in of(name)}
    walls, regions = {}, {c.region for c in rc.cells if c.material is not None}
    for name in sorted(regions):
        walls[name] = _cover({i for i in exterior if name in beside[i]}, ends, [*(p.get("frame_mounting") or {}), *sorted(allowed - set(rc.selections)),
                                                                                *sorted(allowed & set(rc.selections))], of)
    domain = rc.domain
    whole = (domain["xmax"] - domain["xmin"]) * (domain["ymax"] - domain["ymin"])
    return {"places": places, "walls": walls, "area_share": {name: float(rc.area_of_region(name) / whole) for name in sorted(regions)}}


def _cover(touched, ends, names, of):
    """Names that hold every curve of ``touched`` outside ``ends`` once, the first of ``names`` first."""
    left, out = touched - ends, []
    for name in names:
        own = of(name) & touched
        if own and own <= left and name not in out:
            out.append(name)
            left -= own
    return out
