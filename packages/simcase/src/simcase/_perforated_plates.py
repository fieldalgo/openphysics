# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Perforated plates inside the gas of ``acoustics.thermoviscous2d`` and ``acoustics.pressure3d`` documents: the key
``perforated_plates``, its checks and its results. The plate is ``galerkin.perforated_plates.PerforatedPlate``. In 2D an entry's name is
a boundary selection between two regions; in 3D its ``between`` names the two, since a stack of layers has no selections.

``layers`` lists the plates together with the ``acoustic_screens`` of ``_acoustic_screens``: both lie, are meshed and are cut alike."""
import copy
import math
import warnings

import numpy as np

from . import _acoustic_screens as screens
from .diagnostics import DocumentError
from ._porous_absorbers import accepted, moving as porous_moving, note

COMPUTED, GIVEN = "computed_sharp_edges", "given_factors"
#: area of a hole over the square of the spacing, open share = this times (diameter / spacing)^2
PATTERNS = {"square": math.pi / 4, "triangular": math.pi / (2 * math.sqrt(3))}
#: open share above which the computed end factors are refused: the largest they were checked at
LARGEST_COMPUTED_SHARE = 0.08
#: the runs behind the computed factors: x = diameter sqrt(omega rho / 4 eta), open share, thickness over diameter
COMPUTED_X, COMPUTED_SHARE, LEAST_THICKNESS = (0.3, 30.0), (0.01, 0.04), 0.5
#: x below which the literature's end mass, 0.85 rho d psi, is more than about 5 % too small for Z
LITERATURE_MASS_X = 10.0
#: spacing over wavelength; spacings across a plate; hole diameters over the viscous length of an absorber in contact
LARGEST_SPACING, LEAST_SPACINGS, LEAST_PORES = 0.1, 3.0, 4.0
#: the level at which a warning comes: resistance added by jets over the linear one. A choice of this package
ADDED_RESISTANCE = 0.1
#: Temiz et al., J. Sound Vib. 366, 418 (2016), eqs. 13 and 15a: contraction of the jet, the two constants of the fit, and
#: the range of x of its data
CONTRACTION, FIT, FITTED_X = 0.7, (0.06, 3.74), (0.75, 8.0)


def _refuse(message, path, code="E-CONTRACT"):
    raise DocumentError(f"{path}: {message}", path=path, code=code)


def _say(doc, code, path, name, message, key="perforated_plates"):
    """A warning of the plate ``name``, acknowledged by its own ``accept``."""
    note(doc, code, f"{path}.{key}.{name}", message, accepted(doc, path, key, name))


def layers(p):
    """[(key, name, entry)] of the plates and the screens, not of ``bonded_sheets``, which belong to a moving frame."""
    return [(key, name, entry) for key in ("perforated_plates", "acoustic_screens") for name, entry in (p.get(key) or {}).items()]


def cuts(p):
    """``layers`` and, in 3D, the ``bonded_sheets`` too: everything the mesh is cut open along."""
    return layers(p) + [("bonded_sheets", name, entry) for name, entry in (p.get("bonded_sheets") or {}).items()]


def _between(allowed):
    """The slots of ``between`` in an entry: required where ``allowed``, else refused."""
    if allowed:
        return lambda e: [{"pattern": f"{e}.between", "kind": "structural", "forms": ["LIST"], "required": True}, {"pattern": f"{e}.between[]", "kind": "string"}]
    return lambda e: [{"pattern": f"{e}.between", "kind": "refused", "code": "E-CONTRACT", "message":
                       "in 2D the entry's name is itself a boundary selection between two regions; between belongs to acoustics.pressure3d"}]


def slots(p, between=False):
    """``between``: the 3D form, whose entries name the two regions themselves."""
    e = f"{p}.perforated_plates.*"
    q = lambda key, **extra: {"pattern": f"{e}.{key}", "kind": "quantity", "quantity": key, "forms": ["QS", "AV"], **extra}
    bare = lambda key: {"pattern": f"{e}.{key}", "kind": "quantity", "quantity": key, "forms": ["BD", "AV"]}
    return [{"pattern": f"{p}.perforated_plates", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": e, "kind": "structural", "forms": ["OBJECT"]},
            q("hole_diameter", required=True), q("plate_thickness", required=True), bare("open_area_ratio"), q("hole_spacing"),
            {"pattern": f"{e}.hole_pattern", "kind": "enum", "values": list(PATTERNS)},
            {"pattern": f"{e}.hole_ends", "kind": "enum", "values": [COMPUTED, GIVEN], "required": True},
            bare("end_resistance_factor"), bare("end_mass_factor"), {"pattern": f"{e}.porous_contact", "kind": "bool"},
            {"pattern": f"{e}.frame_contact", "kind": "enum", "values": list(screens.CONTACTS)},
            {"pattern": f"{e}.accept", "kind": "accept"},
            *_between(between)(e), *screens.slots(p, _between(between))]


# ----------------------------------------------------------------------------- the plate

def open_area_ratio(entry):
    if "open_area_ratio" in entry:
        return float(entry["open_area_ratio"])
    return PATTERNS[entry["hole_pattern"]] * (float(entry["hole_diameter"]) / float(entry["hole_spacing"])) ** 2


def spacing(entry):
    """Centre to centre: as given, or of the square pattern with this open share."""
    if "hole_spacing" in entry:
        return float(entry["hole_spacing"])
    return float(entry["hole_diameter"]) * math.sqrt(PATTERNS["square"] / open_area_ratio(entry))


def plate(entry, dynamic_viscosity):
    from galerkin import perforated_plates as engine
    computed = entry["hole_ends"] == COMPUTED
    mass = entry.get("end_mass_factor")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", engine.PerforatedPlateWarning)              # ``validate`` has noted it
        return engine.PerforatedPlate(
            hole_diameter=float(entry["hole_diameter"]), plate_thickness=float(entry["plate_thickness"]),
            open_area_ratio=open_area_ratio(entry), dynamic_viscosity=dynamic_viscosity,
            end_resistance_factor=(engine.computed_sharp_edge_end_resistance_factor if computed else
                                   float(entry["end_resistance_factor"])),
            end_mass_factor=(engine.computed_sharp_edge_end_mass_factor if computed else None if mass is None else float(mass)),
            porous_contact=touches(entry))


def plates(p, gas):
    """``{boundary: PerforatedPlate}`` of the document's entry ``p``, its holes filled with ``gas``."""
    return {name: plate(entry, gas["dynamic_viscosity"]) for name, entry in (p.get("perforated_plates") or {}).items()}


# ----------------------------------------------------------------------------- validation

def validate(doc, h, p, path, gas, frequencies):
    """Every check before meshing. ``h`` is the region hand-off, ``gas`` the document's gas."""
    from .em_axisymmetric import boundary_choices, interior_selections
    entries = layers(p)
    if entries and p["wall_model"] != "boundary_layer":
        _refuse('the resolved model takes no perforated plate or screen; use "wall_model": "boundary_layer"', f"{path}.{entries[0][0]}")
    allowed, axis = boundary_choices(h)
    inside, rc, owner = interior_selections(h), h.complex() if entries else None, {}
    for key, name, entry in entries:
        where = f"{path}.{key}.{name}"
        if name in allowed or name == axis:
            _refuse(f"{name!r} is a boundary of the gas; a plate or a screen lies inside it, on a selection between two regions, such as "
                    '{"boundary": {"between": ["cavity", "background"]}}. The end of the gas takes specific_acoustic_impedance', where)
        if name not in inside:
            _refuse(f"{name!r} is not a boundary selection between two regions (such selections here: {sorted(inside) or 'none'})", where,
                    "E-SELECTION-UNKNOWN")
        curves = rc.selections[name][1]
        if set(curves) & set(rc.exterior_curves()):
            _refuse(f"a part of {name!r} is a boundary of the gas or of a void; a plate or a screen has gas or an absorber on both sides", where)
        for i in curves:
            if owner.setdefault(i, (key, name)) != (key, name):
                _refuse(f"{name!r} and {owner[i][1]!r} of {owner[i][0]} share a part; one plate or screen lies at one place", where)
        beside = [[rc.cells[k].region for k in (rc.curves[i].left, rc.curves[i].right)] for i in curves]
        _check_frame_contact(key, name, entry, where, beside, p)
        if key == "acoustic_screens":
            screens.check_entry(entry, where)
            screens.check_frame(doc, p, path, name, entry, sum(beside, []), frequencies)
            continue
        _check_entry(entry, where)
        _check_contact(entry, where, beside, p, {c.region: c.material for c in rc.cells})
        _check_range(doc, path, name, entry, gas, frequencies)


def _check_entry(entry, where):
    for key in ("hole_diameter", "plate_thickness", "hole_spacing", "open_area_ratio", "end_resistance_factor", "end_mass_factor"):
        if key not in entry:
            continue
        value, factor = entry[key], key.startswith("end_")
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0 or value == 0 and not factor:
            _refuse("one finite number, " + ("not negative" if factor else "above 0"), f"{where}.{key}", "E-DOMAIN")
    ways = [key for key in ("open_area_ratio", "hole_spacing") if key in entry]
    if len(ways) != 1:
        _refuse("give open_area_ratio, or hole_spacing with hole_pattern" + (", not both" if ways else ""), where,
                "E-CONTRACT" if ways else "E-KEY-MISSING")
    if ways == ["open_area_ratio"]:
        if "hole_pattern" in entry:
            _refuse("hole_pattern goes with hole_spacing; open_area_ratio needs none", f"{where}.hole_pattern")
        if entry["open_area_ratio"] >= PATTERNS["triangular"]:
            _refuse(f"the open share of the plate is below {PATTERNS['triangular']:.4f}, where round holes touch", f"{where}.open_area_ratio",
                    "E-DOMAIN")
    else:
        if "hole_pattern" not in entry:
            _refuse("hole_spacing needs it: square or triangular", f"{where}.hole_pattern", "E-KEY-MISSING")
        if entry["hole_spacing"] <= entry["hole_diameter"]:
            _refuse(f"{entry['hole_spacing']:.4g} m, centre to centre, is not above the hole_diameter, {entry['hole_diameter']:.4g} m: the "
                    "holes would touch", f"{where}.hole_spacing", "E-DOMAIN")
    if entry["hole_ends"] == COMPUTED:
        for key in ("end_resistance_factor", "end_mass_factor"):
            if key in entry:
                _refuse(f'"hole_ends": "{COMPUTED}" gives it; with a value of your own write "{GIVEN}"', f"{where}.{key}")
        share = open_area_ratio(entry)
        if share > LARGEST_COMPUTED_SHARE * (1 + 1e-9):
            at = f"{where}.{ways[0]}"
            _refuse(f'the open share is {share:.4g}; "{COMPUTED}" was checked up to {LARGEST_COMPUTED_SHARE:g}. For a more open plate give '
                    f'end_resistance_factor, and end_mass_factor if known, with "hole_ends": "{GIVEN}"', at, "E-DOMAIN")
    elif "end_resistance_factor" not in entry:
        _refuse(f'"hole_ends": "{GIVEN}" needs it (published values run from 1 to 8)', f"{where}.end_resistance_factor", "E-KEY-MISSING")


def _check_frame_contact(key, name, entry, where, beside, p):
    """How a plate or a screen meets a moving frame. ``beside``: the two regions at every piece of it."""
    moving, absorbers, at = porous_moving(p), set(p.get("porous_regions") or {}), f"{where}.frame_contact"
    held, screen = sorted(moving & set(sum(map(list, beside), []))), key == "acoustic_screens"
    if not held:
        if "frame_contact" in entry:
            _refuse('no region with "frame": "moving" lies beside it', at)
        return
    if any(len(moving & set(pair)) != 1 for pair in beside) or len(held) > 1:
        _refuse(f"it lies on the moving frame of {held[0]!r} with only a part of it, or between two moving frames: give each part a place of its own", where)
    if screen and "specific_acoustic_impedance" not in entry:
        _refuse("without a specific_acoustic_impedance it is airtight: such a sheet, glued to a moving frame, goes into bonded_sheets", where)
    if "frame_contact" not in entry:
        _refuse(f"it lies on the moving frame of {held[0]!r}. " + ('"bonded" for a cloth that is glued to it and moves with it; one that stands off is drawn with its gap'
                if screen else '"bonded" for a plate at rest that the frame is glued to, "gap" for one at rest with a narrow gap, not drawn, before a free frame'), at, "E-KEY-MISSING")
    if screen:
        if entry["frame_contact"] != "bonded":
            _refuse('a cloth on a moving frame is "bonded" to it; one that stands off is drawn with its gap', at)
        if any(set(pair) - moving & absorbers for pair in beside):
            _refuse(f"{name!r} must lie between a region with a moving frame and the gas", where)
    elif "porous_contact" in entry:
        _refuse("on a moving frame frame_contact says it: the holes end in the pores where it is bonded, in the gas of the gap where it is not", f"{where}.porous_contact")


def touches(entry):
    """Whether the absorber beside a plate touches it, as written or by its ``frame_contact``; None without either."""
    return entry["frame_contact"] == "bonded" if "frame_contact" in entry else entry.get("porous_contact")


def _check_contact(entry, where, beside, p, material_of):
    """``beside``: the two regions at every curve of the plate."""
    absorbers = p.get("porous_regions") or {}
    kinds = {tuple(sorted((material_of[r], absorbers[r]["model"]) for r in pair if r in absorbers)) for pair in beside}
    touching = sorted({r for pair in beside for r in pair if r in absorbers})
    at = f"{where}.porous_contact"
    if touching and touches(entry) is None:
        _refuse(f"the plate lies on the porous region {', '.join(map(repr, touching))}: write true when the absorber touches it, which can multiply its "
                "resistance, or false when a gap of about a hole diameter or more, not drawn, is between them", at, "E-KEY-MISSING")
    if "porous_contact" in entry and not touching:
        _refuse("no porous region lies beside this plate", at)
    if touches(entry) and len(kinds) > 1:
        _refuse("the absorbers beside the plate change along it, so it has no single impedance: give each part a selection of its own", at)


def _check_range(doc, path, name, entry, gas, frequencies):
    say = lambda message: _say(doc, "W-PERFORATED-PLATE-RANGE", path, name, message)
    from galerkin.perforated_plates import LARGEST_THICKNESS, NARROWEST_HOLE, hole_wavelength
    d, h, share, step = float(entry["hole_diameter"]), float(entry["plate_thickness"]), open_area_ratio(entry), spacing(entry)
    computed, literature = entry["hole_ends"] == COMPUTED, entry["hole_ends"] == GIVEN and "end_mass_factor" not in entry
    x = {f: _x(d, f, gas) for f in (min(frequencies), max(frequencies))}
    if d < NARROWEST_HOLE:
        say(f"hole_diameter, {d * 1e6:.3g} um, is under ten mean free paths of air at 1 atm: the gas slips along the walls, which the "
            "model leaves out")
    if computed:
        for f, value in x.items():
            if not COMPUTED_X[0] * (1 - 1e-9) <= value <= COMPUTED_X[1] * (1 + 1e-9):
                say(f"at {f:.6g} Hz x = hole_diameter sqrt(omega rho / (4 eta)) is {value:.3g}, outside {COMPUTED_X[0]:g} to {COMPUTED_X[1]:g}, the runs "
                    "behind the computed hole ends")
        if not COMPUTED_SHARE[0] * (1 - 1e-9) <= share <= COMPUTED_SHARE[1] * (1 + 1e-9):
            say(f"the open share, {share:.3g}, is outside {COMPUTED_SHARE[0]:g} to {COMPUTED_SHARE[1]:g}, the runs behind the computed hole ends")
        if h < LEAST_THICKNESS * d * (1 - 1e-9):
            say(f"plate_thickness is {h / d:.3g} hole diameters; the computed hole ends were checked from {LEAST_THICKNESS:g} on, where the two ends do not "
                "disturb each other")
    if literature:
        f = min(frequencies)
        if x[f] < LITERATURE_MASS_X:
            say(f"without end_mass_factor the literature's end mass is used, which is too small for narrow holes: at {f:.6g} Hz x is {x[f]:.3g}, and "
                "below 10 the impedance was found up to 10 % off")
        if share > LARGEST_COMPUTED_SHARE * (1 + 1e-9):
            say(f"without end_mass_factor the literature's end mass is used; it was not checked here above an open share of {LARGEST_COMPUTED_SHARE:g} "
                f"(this plate: {share:.3g})")
    f = max(frequencies)
    wave = hole_wavelength(plate(entry, gas["dynamic_viscosity"]), 2 * math.pi * f, gas["mass_density"], gas["speed_of_sound"])
    if h > LARGEST_THICKNESS * wave * (1 + 1e-9):
        say(f"plate_thickness, {h * 1e3:.3g} mm, is {h / wave:.3g} times the wavelength of the sound in the holes at {f:.6g} Hz, {wave * 1e3:.3g} mm (at most "
            f"{LARGEST_THICKNESS:g}): the model lets the gas in a hole move as one piece")
    if step > LARGEST_SPACING * gas["speed_of_sound"] / f * (1 + 1e-9):
        say(f"at {f:.6g} Hz the holes, {step * 1e3:.3g} mm apart, are more than {LARGEST_SPACING:g} wavelengths apart: the plate is no uniform surface "
            "for the sound")


def check_pores(doc, p, path, h):
    """Holes about as narrow as the pores of an absorber that touches the plate."""
    rc = h.complex()
    _check_pores(doc, p, path, {c.region: c.material for c in rc.cells},
                 lambda name: {rc.cells[k].region for i in rc.selections[name][1] for k in (rc.curves[i].left, rc.curves[i].right)})


def _check_pores(doc, p, path, material_of, beside):
    records = doc.si.get("materials") or {}
    for name, entry in (p.get("perforated_plates") or {}).items():
        if not touches(entry):
            continue
        for region in sorted(beside(name)):
            length = (records.get(material_of[region]) or {}).get("viscous_characteristic_length")
            if region in (p.get("porous_regions") or {}) and length and entry["hole_diameter"] < LEAST_PORES * length * (1 - 1e-9):
                _say(doc, "W-PERFORATED-PLATE-RANGE", path, name,
                     f"hole_diameter is {entry['hole_diameter'] / length:.3g} times the viscous_characteristic_length of the absorber {region!r} that touches "
                     f"the plate (at least {LEAST_PORES:g}): a hole meets single pores, not the absorber's mean properties")


# ----------------------------------------------------------------------------- 3D

#: the engine's name of a plate or a screen on the mesh, apart from the names of its outer faces
TAGS = {"perforated_plates": "plate:", "acoustic_screens": "screen:", "bonded_sheets": "sheet:"}
TAG, SCREEN_TAG, SHEET_TAG = TAGS.values()


def gas3d(doc, p, regions, entry):
    """The record of the gas in the holes: the material beside the plate, for an absorber the gas in its pores."""
    region = entry["between"][0]
    return doc.si["materials"][(p.get("porous_regions") or {}).get(region, {}).get("gas", regions[region])]


def validate3d(doc, regions, p, path, frequencies):
    """Every check before meshing. ``regions`` {region: material} are the meshed ones."""
    records, owner = doc.si["materials"], {}
    for key, name, entry in cuts(p):
        where, pair = f"{path}.{key}.{name}", entry["between"]
        at = f"{where}.between"
        if len(pair) != 2 or pair[0] == pair[1]:
            _refuse("names two different regions, such as [\"gas\", \"foam\"]. In a stack of layers a region is a material, so for the same gas on both "
                    "sides give one of the layers a second material record with the same values", at)
        for region in pair:
            if region not in regions:
                _refuse(f"{region!r} is not a region of the component (its regions: {', '.join(sorted(regions))})", at, "E-SELECTION-UNKNOWN")
            if key == "perforated_plates" and region in (p.get("narrow_ducts") or {}):
                _refuse(f"region {region!r} is in narrow_ducts; the end of a hole inside a narrow duct is not modelled", at)
        if owner.setdefault(frozenset(pair), (key, name)) != (key, name):
            _refuse(f"{name!r} and {owner[frozenset(pair)][1]!r} of {owner[frozenset(pair)][0]} lie between the same regions; one plate or screen lies at one place", at)
        if key == "bonded_sheets":                                                 # the rest is ``_moving_frames.validate3d``'s
            continue
        _check_frame_contact(key, name, entry, where, [pair], p)
        if key == "acoustic_screens":
            screens.check_entry(entry, where)
            screens.check_frame(doc, p, path, name, entry, pair, frequencies)
            continue
        sides = [(p.get("porous_regions") or {}).get(region, {}).get("gas", regions[region]) for region in pair]
        for gas in sides:
            value = records[gas].get("dynamic_viscosity")
            if value is None:
                _refuse(f"the holes of plate {name!r} need the gas's dynamic_viscosity", f"materials.{gas}.dynamic_viscosity", "E-PROPERTY-MISSING")
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not (value > 0 and math.isfinite(value)):
                _refuse("one constant value above 0", f"materials.{gas}.dynamic_viscosity", "E-DOMAIN")
        for what in ("mass_density", "speed_of_sound", "dynamic_viscosity"):
            if records[sides[0]][what] != records[sides[1]][what]:
                _refuse(f"{sides[0]!r} and {sides[1]!r} differ in {what}; the holes hold one gas", at)
        _check_entry(entry, where)
        _check_contact(entry, where, [pair], p, regions)
        _check_range(doc, path, name, entry, records[sides[0]], frequencies)
    _check_pores(doc, p, path, regions, lambda name: p["perforated_plates"][name]["between"])


def plates3d(doc, p, regions):
    """``{tag on the mesh: PerforatedPlate}``."""
    return {TAG + name: plate(entry, gas3d(doc, p, regions, entry)["dynamic_viscosity"]) for name, entry in (p.get("perforated_plates") or {}).items()}


def tagged3d(mesh, p, path):
    """A shallow copy of ``mesh`` with the faces between the two regions of every plate, screen and bonded sheet among its ``interior_faces``."""
    faces = dict(mesh.interior_faces)
    for key, name, entry in cuts(p):
        one, two = entry["between"]
        held = [np.asarray(f).reshape(-1, 3) for pair, f in mesh.interfaces.items() if set(pair) == {one, two}]
        if not sum(map(len, held)):
            _refuse(f"the regions {one!r} and {two!r} share no face", f"{path}.{key}.{name}.between", "E-SELECTION-UNKNOWN")
        faces[TAGS[key] + name] = np.concatenate(held)
    out = copy.copy(mesh)
    out.interior_faces = faces
    return out


def opened3d(mesh, p, path):
    """``mesh`` cut along its plates, screens and bonded sheets: the namespace of ``galerkin.kernels.cut_along_interfaces_3d``."""
    from galerkin.kernels import cut_along_interfaces_3d
    at = f"{path}.{cuts(p)[0][0]}"
    try:
        return cut_along_interfaces_3d(mesh, None, [TAGS[key] + name for key, name, _entry in cuts(p)], at)
    except ValueError as exc:
        raise DocumentError(str(exc), path=at, code="E-CONTRACT") from exc


def _edges(faces):
    """((3 F, 2) sorted node pairs)."""
    faces = np.asarray(faces)
    return np.sort(np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1)


def check_shape3d(doc, mesh, p, path):
    """A plate that ends in the gas, where linear elements are poor, and one with too few holes across for its mean properties: four times
    its area over its perimeter, the side of a square, stands for its width."""
    n = int(mesh.num_nodes)
    key = lambda edges: edges[:, 0].astype(np.int64) * n + edges[:, 1]
    outside = np.unique(key(_edges(mesh.outward_boundary_faces())))
    everywhere = {TAGS[kind] + name: key(_edges(mesh.interior_faces[TAGS[kind] + name])) for kind, name, _entry in layers(p)}
    for kind, name, entry in layers(p):
        own = TAGS[kind] + name
        edges, q = everywhere[own], np.asarray(mesh.nodes)[mesh.interior_faces[own]]
        area = float(np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1).sum() / 2)
        once = [e[c == 1] for e, c in [np.unique(edges, return_counts=True)]][0]
        ends = np.stack([once // n, once % n], axis=1)
        length = np.linalg.norm(np.asarray(mesh.nodes)[ends[:, 0]] - np.asarray(mesh.nodes)[ends[:, 1]], axis=1)
        others = [e for other, e in everywhere.items() if other != own]
        free = ~np.isin(once, outside) & ~np.isin(once, np.concatenate(others) if others else [])
        if length[free].sum() > 0:
            _say(doc, "W-PERFORATED-PLATE-RIM", path, name,
                 f"{length[free].sum() * 1e3:.3g} mm of its rim end inside the gas. The pressure jump dies out there like the square root of the distance, and these "
                 "linear elements leave the triangles in its corners open: the loss there can be several percent off. Let it reach the walls, or "
                 "solve a planar or axisymmetric acoustics.thermoviscous2d document", kind)
        if kind != "perforated_plates":
            continue
        width = 4 * area / length.sum() if len(length) else math.inf
        if width < LEAST_SPACINGS * spacing(entry) * (1 - 1e-9):
            _say(doc, "W-PERFORATED-PLATE-RANGE", path, name,
                 f"the plate is about {width * 1e3:.3g} mm wide, {width / spacing(entry):.3g} times the distance between its holes (at least {LEAST_SPACINGS:g}): "
                 "too few holes for the mean of many")


# ----------------------------------------------------------------------------- after meshing

def with_layer_edges(mesh, p, path):
    """``mesh`` with the edges of the plates and screens as tags, and the same mesh cut along them with {name: its two sides}."""
    from galerkin.kernels import cut_along_interfaces
    from galerkin.mesh import Mesh
    entries = layers(p) + [("bonded_sheets", name, entry) for name, entry in (p.get("bonded_sheets") or {}).items()]
    if not entries:
        return mesh, mesh, None
    edges, held = dict(mesh.boundary_edges), mesh.selection_edges or {}
    for key, name, _entry in entries:
        edges[name] = np.asarray(held.get(name, ()), dtype=int).reshape(-1, 2)
        if not len(edges[name]):
            _refuse(f"no mesh edge lies on {name!r}", f"{path}.{key}.{name}", "E-SELECTION-UNKNOWN")
    out = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, edges, mesh.regions, mesh.region_names,
               provenance_edges=mesh.provenance_edges, selection_edges=mesh.selection_edges)
    try:
        cut, sides = cut_along_interfaces(out, [name for _key, name, _entry in entries], f"{path}.{entries[0][0]}")
    except ValueError as exc:
        raise DocumentError(str(exc), path=f"{path}.{entries[0][0]}", code="E-CONTRACT") from exc
    return out, cut, sides


def sides_of(mesh, p):
    """{plate or screen: its two sides} of the engine's cut mesh, whose tags list one side after the other."""
    return {name: tuple(np.split(np.asarray(mesh.boundary_edges[name]), 2)) for name in (*(n for _key, n, _entry in layers(p)), *(p.get("bonded_sheets") or {}))} or None


def check_width(doc, mesh, p, path, axisymmetric):
    """Too few holes across a plate for its mean properties. A disc about the axis counts with its diameter."""
    nodes = np.asarray(mesh.nodes)
    for name, entry in (p.get("perforated_plates") or {}).items():
        q = nodes[np.asarray(mesh.boundary_edges[name])]
        width = float(np.linalg.norm(q[:, 1] - q[:, 0], axis=1).sum())
        if axisymmetric and q[..., 0].min() <= 1e-9 * nodes[:, 0].max():
            width *= 2
        if width < LEAST_SPACINGS * spacing(entry) * (1 - 1e-9):
            _say(doc, "W-PERFORATED-PLATE-RANGE", path, name,
                 f"the plate is {width * 1e3:.3g} mm wide, {width / spacing(entry):.3g} times the distance between its holes (at least {LEAST_SPACINGS:g}): "
                 "too few holes for the mean of many")


# ----------------------------------------------------------------------------- the level

def _x(diameter, frequency, gas):
    return diameter * math.sqrt(2 * math.pi * frequency * gas["mass_density"] / (4 * gas["dynamic_viscosity"]))


def velocity_limit(entry, frequency, gas):
    """The peak velocity in the holes (m/s) at which jets add ``ADDED_RESISTANCE`` of the linear resistance R of a hole: the
    positive root u of rho u / (2 C^2) / (1 + 2 A omega d / u) = share R, A = 1 + 0.06 exp(3.74 / x), x at least 0.75."""
    d, omega, rho = float(entry["hole_diameter"]), 2 * math.pi * frequency, gas["mass_density"]
    from galerkin.perforated_plates import PerforatedPlateWarning
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PerforatedPlateWarning)
        z = plate(entry, gas["dynamic_viscosity"]).transfer_impedance(frequency=frequency, mass_density=rho)
    q = CONTRACTION ** 2 * ADDED_RESISTANCE * open_area_ratio(entry) * z.real / rho
    a = 1 + FIT[0] * math.exp(FIT[1] / max(_x(d, frequency, gas), FITTED_X[0]))
    return q + math.sqrt(q * q + 4 * q * a * omega * d)


def levels(b, p, gas, frequencies, solved):
    """{plate: (largest peak velocity in a hole, its limit)}, (F,) each. ``b`` is the kernel's boundary of the cut mesh."""
    return {name: level(entry, gas, frequencies, *b.interfaces[name][1:], [s.acoustic_pressure for s in solved],
                        [s.interior_transfer_impedance[name] for s in solved]) for name, entry in (p.get("perforated_plates") or {}).items()}


def level(entry, gas, frequencies, one, two, pressures, impedances):
    """(largest peak velocity in a hole, its limit), (F,) each, of the plate between the nodes ``one`` and ``two``."""
    rows = [(float(np.abs(q[one] - q[two]).max() / abs(z) / open_area_ratio(entry)), velocity_limit(entry, float(f), gas))
            for f, q, z in zip(frequencies, pressures, impedances)]
    return tuple(np.array(rows).T)


def check_levels(doc, p, path, gas, frequencies, found):
    for name, (velocity, limit) in found.items():
        over = np.flatnonzero(velocity > limit)
        if not len(over):
            continue
        j = int(over[np.argmax((velocity / limit)[over])])
        f, x = frequencies[j], _x(float(p["perforated_plates"][name]["hole_diameter"]), frequencies[j], gas)
        _say(doc, "W-PERFORATED-PLATE-LEVEL", path, name,
             f"at {f:.6g} Hz the gas in the holes moves at up to {velocity[j]:.3g} m/s (peak). Above {limit[j]:.3g} m/s jets add more than "
             f"{100 * ADDED_RESISTANCE:g} % to the resistance of a sharp-edged hole, which this linear model leaves out: the drive would have to be "
             f"{velocity[j] / limit[j]:.3g} times smaller" + (f" ({len(over)} of {len(frequencies)} frequencies are above their limit)" if len(over) > 1 else "")
             + (f". The measurements behind this limit end at x = {FITTED_X[1]:g}; here x is {x:.3g}" if x > FITTED_X[1] else ""))


# ----------------------------------------------------------------------------- results

def summary(p):
    """Per plate what the document gives and what follows from it."""
    from .results_common import value_object as vo
    out = {}
    for name, entry in (p.get("perforated_plates") or {}).items():
        row = {key: vo(float(entry[key]), key) for key in ("hole_diameter", "plate_thickness")}
        row.update(open_area_ratio=vo(open_area_ratio(entry), "open_area_ratio"), hole_spacing=vo(spacing(entry), "hole_spacing"),
                   hole_pattern=entry.get("hole_pattern", "square"), hole_ends=entry["hole_ends"])
        row.update({key: vo(float(entry[key]), key) for key in ("end_resistance_factor", "end_mass_factor") if key in entry})
        if "porous_contact" in entry:
            row["porous_contact"] = bool(entry["porous_contact"])
        if "frame_contact" in entry:
            row["frame_contact"] = entry["frame_contact"]
        out[name] = row
    return out
