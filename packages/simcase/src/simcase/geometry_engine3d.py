# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The 3D region complex of boxes, slab layers and extrudes, and its meshloom hand-off (stage 5,
slices 1 and 2).

This module implements the stage 5 compile conditions of the geometry document contract
(``docs/packages/simcase/geometry_document.md``) for the features slices 1 and 2 take: ``box``,
the slab layers of ``layers`` features (a layer with a material and no footprint, a box over
the domain's x-y extent between its exact z levels) and ``extrude`` of a rect, trapezoid or
polygon profile. Every one is a vertical prism. The footprints of all prisms go once through the
stage 2 exact 2D engine (``simcase.geometry_engine``) with every boundary kept, so each fine 2D
cell carries the exact set of prisms whose footprint contains it; cutting the component at every
distinct z level, the region of a fine cell in a slab is that of the last prism active there
(later wins), which is the slab's 2D later-wins arrangement. Horizontal faces lie where the
regions above and below differ, vertical faces where the regions on the two sides of a fine
curve differ; faces of equal sides and provenance are merged, except that a sloped side is one
quad per fine curve (split at every 2D vertex, so no point has to be put into a sloped edge
after rounding). Derived points (trapezoid corners, intersections of sloped edges) stay exact
rationals until the hand-off.

``build_mesh3d`` hands the complex to ``meshloom.generate3d`` (rule H1: metres, each pm value
rounded once) and returns the shared ``galerkin.Mesh3D`` with the contract's default tags
(``x0``-``z1`` on the domain faces, ``void`` elsewhere) or ``boundary_tags``, the new field
``provenance_faces`` and the resolved selections. The route is **experimental** until meshloom's
own acceptance. Everything else a ``3d`` component may hold is refused by name
(``E-3D-COMBINATION``); a component holding one ``layers`` feature keeps the ``meshine.extrude``
route (``geometry_document.layer_stack``).

The complex is built with the standard library and exact rationals only; NumPy is used for the
mesh arrays after meshing.
"""

from __future__ import annotations

import bisect
import importlib.util
import json
import math
import re
from dataclasses import dataclass, field, replace
from fractions import Fraction
from functools import lru_cache

from .geometry_document import written  # noqa: F401  (E.written: the refusals' value text)
from .geometry_document import (_MISSING, MESHER_RELATIVE_TOLERANCE, PM_PER_M, Component, Feature, GeometryError,
                                GeometryModel, _keys, _pick, _Reader, any_members, parse, refuse_empty, small_feature_error)

__all__ = ["Complex3D", "Cell3D", "Face3D", "Mesh3DResult", "Mesh3DError", "evaluate3d", "display_complex3d",
           "build_mesh3d",
           "SIDE_TAGS", "VOID_TAG", "TETRAHEDRA_PER_VOLUME", "DEFAULT_ELEMENT_COUNT_LIMIT"]

#: the default tags of the domain faces (contract: default tags, 3D through meshloom)
SIDE_TAGS = ("x0", "x1", "y0", "y1", "z0", "z1")
#: the default tag of every other exterior face
VOID_TAG = "void"
#: tetrahedra per s^3 of volume in the estimate T = 6.3 * integral(dV / s^3)
TETRAHEDRA_PER_VOLUME = 6.3
#: the estimate's element size near thin features: s = min(h, LFS_SIZE_FACTOR * lfs), lfs the
#: distance to the second-nearest meshed face along a grid line (calibrated; see ``_thin_excess``)
LFS_SIZE_FACTOR = 1.2
#: the estimate's transition terms on the coarse side of a face between regions of different size:
#: a * sum A_F (1/h_f^2 - 1/h_c^2) + b * sum L_e (1/h_f - 1/h_c) (``_transition_excess``). Fitted once on
#: their own calibration set and frozen (studies/mesh3d_estimate_transition_calibration.py, 2026-11-29)
TRANSITION_FACE = 1.54
TRANSITION_EDGE = 6.7
#: faces closer than this fraction of the domain diagonal count as one in ``_thin_excess``: such a
#: sliver (above the mesher tolerance 3e-8) is where meshloom may not return, and no count applies
LFS_FLOOR = 1e-6
#: ``mesh.element_count_limit`` when the document gives none (the 2D estimate's default)
DEFAULT_ELEMENT_COUNT_LIMIT = 600000
#: tetrahedra per point, at least, in the meshes meshloom builds here: the limit counts tetrahedra and
#: meshloom's ``max_points`` counts the points it inserts, so meshloom gets ``point_cap(limit)``. A
#: thin part whose points alone would give more tetrahedra than the limit is then refused by
#: meshloom's checks before refinement (thin facet, thin gap, thin strips), or when refinement passes
#: the cap, instead of meshing for minutes and being refused for its count. Measured 2026-12-02 on
#: the W1 documents and the count-limit cards (3.30 to 5.60 per inserted point, 1,483 to 142,246
#: tetrahedra) and on 120 captured simcase meshes over 1,000 tetrahedra (3.07 or more per node);
#: larger meshes have more per point (5.6 to 5.8 above 140,000), a mesh of a few hundred fewer (2.78 at
#: 345), so a limit within a few percent of such a small mesh's count can be met by the cap first.
TETRAHEDRA_PER_POINT_FLOOR = 3
#: tetrahedra a covered face strip costs, per (area / width^2), i.e. per (length / width) of the strip:
#: where a feature's face ends inside a coplanar face of a later feature, the provenance contract keeps
#: the covered part a separate face, a strip as wide as the offset, and meshloom meshes it at that width.
#: Measured 2026-12-02 on 13 face-overlap documents (two boxes, overlap 0.002-0.02 mm, lengths 1.5-6
#: mm, three orientations and heights): (tetrahedra - the same document without the overlap) /
#: sum(A / w^2) = 60.6 to 77.9. 60 is under every one, so the check counts no more than the mesh has.
COVERED_STRIP_TETRAHEDRA = 60
CODE = "E-3D-COMBINATION"
#: the keys of a ``mesh.controls`` distance grading, given together (``mesh3d_grading``)
GRADING_KEYS = ("near", "far", "refinement_distance")
#: ``Face3D.axis`` of a vertical face that is not axis-aligned (a sloped extrude side)
SLOPED = 3

# rect parts of the 2D engine -> box parts (the engine names a rect's sides bottom, right, top, left)
_RECT_PART = {"bottom": "y0", "right": "x1", "top": "y1", "left": "x0"}
# the 2D engine's part names of an extrude's profile -> the extrude's side names (contract A4: a rect or
# trapezoid's bottom and top become y0 and y1; a polygon keeps its edge names)
_PROFILE_PARTS = {"rect": {"bottom": "y0", "right": "right", "top": "y1", "left": "left"},
                  "trapezoid": {"bottom": "y0", "right": "right", "top": "y1", "left": "left"},
                  "polygon": None}
#: what a 3d component takes on the meshloom route (stage 5, slice 2)


class Mesh3DError(GeometryError):
    """meshloom could not mesh the complex. ``cause`` is meshloom's error, ``facets`` the
    hand-off facets it names and ``provenance`` their provenance names."""

    def __init__(self, message, *, cause=None, facets=(), provenance=(), path=None):
        super().__init__(message, path=path)
        self.cause = cause
        self.facets = tuple(facets)
        self.provenance = tuple(provenance)


def _refuse(message: str, path: str, code: str = CODE):
    raise GeometryError(message, path=path, code=code)


#: the types whose documents must name a background material, so the void background of ``layers_hint`` is refused
BACKGROUND_TYPES = frozenset({"em.driven3d", "em.cavity3d"})
#: the types that lay a grid of their own on the component's box: they run without meshloom
OWN_GRID_TYPES = frozenset({"flow.mhd3d", "mechanics.crack3d"})


def layers_hint(comp, document=None) -> str:
    """How to write ``comp`` so that ``meshine.extrude`` meshes it without meshloom, or "": only for a plain box,
    a component whose background material fills the domain with no feature, selection or boundary tag. The extrude
    route takes nothing else that is not already one slab ``layers`` feature. ``document`` is the document that
    holds ``comp``: one of ``BACKGROUND_TYPES`` gets no hint."""
    physics = (getattr(document, "data", document) or {}).get("physics")
    if any(isinstance(p, dict) and p.get("type") in BACKGROUND_TYPES
           for p in (physics.values() if isinstance(physics, dict) else ())):
        return ""
    material = (getattr(comp, "background", None) or {}).get("material")
    if not isinstance(material, str) or comp.features or comp.selections or comp.boundary_tags:
        return ""
    z0, thickness = (json.dumps(comp.to_unit(k)) for k in (comp.domain["zmin"], comp.domain["zmax"] - comp.domain["zmin"]))
    return (". This plain box needs no meshloom as one layers feature: \"background\": {\"material\": null}, "
            f"\"features\": [{{\"name\": \"stack\", \"type\": \"layers\", \"z0\": {z0}, \"layers\": [{{\"name\": \"body\", "
            f"\"thickness\": {thickness}, \"material\": {json.dumps(material, ensure_ascii=False)}}}]}}]. "
            "Its sides are then named left, right, bottom and top instead of x0, x1, y0 and y1; z0 and z1 keep their "
            "names, and the region is named after its material instead of background")


def grid_hint(comp, document=None) -> str:
    """How a body of boxes and slab layers runs on a grid of hexahedra without meshloom, or "": for the types that take the
    grid, and for steady heat, which ``mechanics.thermoelastic3d`` solves on it."""
    from . import mesh3d_hexahedra as grid3
    physics = (getattr(document, "data", document) or {}).get("physics")
    types = {p.get("type") for p in (physics.values() if isinstance(physics, dict) else ()) if isinstance(p, dict)}
    if not comp.features or not types or not grid3.fits(comp):
        return ""
    grid = 'on a grid of hexahedra: "mesh": {"element_type": "hexahedron", ...} and "element_order": 2 in the physics entry'
    if types <= set(grid3.KINDS):
        return f". A body of boxes needs no meshloom {grid}"
    if types == {"thermal.steady3d"}:
        return (f". The temperatures of a body of boxes need no meshloom as mechanics.thermoelastic3d {grid}; "
                "python -m simcase example circuit_board_cooling is one")
    return ""


def _fewer_cells(comp, document) -> str:
    """What the refusal of too many tetrahedra adds for a body of boxes: cells of a grid may be flat in a thin layer."""
    if ((getattr(document, "data", document) or {}).get("mesh") or {}).get("controls"):
        return ""                                               # the grid takes no mesh.controls, whose fine cells may be the reason
    hint = grid_hint(comp, document)
    return "" if not hint else ". Thin layers need far fewer cells" + (
        hint.replace(". A body of boxes needs no meshloom", "") if hint.startswith(". A body")
        else hint.replace(". The temperatures of a body of boxes need no meshloom as", " for the same temperatures as"))


def mesher_missing(document) -> list:
    """The diagnostic ``W-MESHER-MISSING`` for each ``3d`` component of a version 1 geometry block that meshes through meshloom
    while meshloom is not installed: ``run`` will refuse it (``need_meshloom``). ``simcase validate`` adds it. None for a
    document of ``OWN_GRID_TYPES`` only."""
    if importlib.util.find_spec("meshloom") is not None:
        return []
    from physmat.units import Diagnostic

    from .mesh3d_estimate import route_of
    data = getattr(document, "data", document)
    if data["geometry"].get("version") != 1:
        return []
    if (data.get("mesh") or {}).get("element_type") == "hexahedron":
        return []                                           # a grid of hexahedra needs no mesher
    types = {p.get("type") for p in (data.get("physics") or {}).values() if isinstance(p, dict)}
    if types and types <= OWN_GRID_TYPES:
        return []
    return [Diagnostic("W-MESHER-MISSING", f"geometry.components.{comp.name}",
                       f"run will refuse this component: {_missing_words(comp, data)}")
            for comp in parse(data).components.values() if comp.dimension == "3d" and route_of(comp) != "extrude"]


def _missing_words(comp, document=None) -> str:
    return ("meshing it needs meshloom, which is not installed (build it from source: packages/meshloom of "
            f"github.com/fieldalgo/openphysics){layers_hint(comp, document) or grid_hint(comp, document)}")


def need_meshloom(comp: Component, document=None):
    """meshloom, or the refusal by name when it is not installed (it is no simcase dependency): ``E-CONTRACT``
    at the component, the words of the display's refusal (``display_shapes3d``). ``build_mesh3d`` gives it
    after its pre-mesh refusals; the builder and general routes' estimates, which sample with meshloom, too."""
    try:
        import meshloom
    except ModuleNotFoundError as exc:
        if exc.name != "meshloom":
            raise
        raise GeometryError(f"component {comp.name!r}: {_missing_words(comp, document)}", path=f"geometry.components.{comp.name}",
                            code="E-CONTRACT") from None
    return meshloom


# ----------------------------------------------------------------------------- prisms

@dataclass(frozen=True)
class _Prism:
    feature_index: int
    feature_id: str
    prefix: str                     # provenance prefix: the box id, or "<id>.<layer>"
    kind: str                       # "box", "slab", "extrude" or "footprint" (a footprint layer's feature)
    region: str
    material: object                # a name, or None for void
    mesh_size: int | None
    bounds: tuple                   # (x0, x1, y0, y1, z0, z1) in pm, as written (an extrude: its profile's box)
    profile: object = None          # an extrude's profile: (type, data without "type", part names edge by edge)
    side_prefix: str | None = None  # a footprint prism's sides: "<id>.<layer>.<footprint feature id>"

    @property
    def profiled(self) -> bool:
        """The prism's footprint is a profile (an extrude, or a feature of a footprint layer)."""
        return self.kind in ("extrude", "footprint")

    def side(self, name: str) -> str:
        """A profiled prism's side by its profile part name, as written: an edge the user named z0 or z1 is
        that side, never a cap (``part`` takes z0 and z1 as the caps)."""
        return f"{self.side_prefix if self.kind == 'footprint' else self.prefix}.{name}"

    def part(self, name: str) -> str:
        if self.kind in ("box", "layer"):
            return f"{self.prefix}.{name}"
        if self.kind == "footprint":
            if name in ("z0", "z1"):
                return f"{self.prefix}.{'bottom' if name == 'z0' else 'top'}"
            return f"{self.side_prefix}.{name}"
        if self.kind == "extrude":
            if name in ("z0", "z1"):
                return f"{self.prefix}.{'bottom' if name == 'z0' else 'top'}"
            return f"{self.prefix}.{name}"
        if name in ("z0", "z1"):
            return f"{self.prefix}.{'bottom' if name == 'z0' else 'top'}"
        return f"{self.prefix}.domain.{name}"


def _feature_path(comp: Component, i: int) -> str:
    return f"geometry.components.{comp.name}.features[{i}]"


def _prisms(comp: Component, *, lone_layers: bool, skip: tuple = ()) -> list[_Prism]:
    """The prisms of a component's features in list order; ``skip`` names feature types left out
    (the cylinders and spheres of ``geometry_curved3d``, which keeps their indices)."""
    dom = comp.domain
    out = []
    for i, f in enumerate(comp.features):
        path = _feature_path(comp, i)
        if f.type in skip:
            continue
        if f.type == "box":
            d = f.data
            out.append(_Prism(i, f.id, f.id, "box", f.region, f.material, f.mesh_size,
                              tuple(d[k] for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"))))
        elif f.type == "layers":
            layers = f.data["layers"]
            if lone_layers and any("footprint" in lay for lay in layers):
                _refuse(f"layers {f.name!r} has footprint layers; the meshloom route takes slab layers only "
                        "(a lone layers feature takes the meshine.extrude route)", path)
            z = f.data["z0"]
            for lay in layers:
                z1 = z + lay["thickness"]
                if "footprint" in lay:
                    out += _footprint_prisms(comp, i, f, lay, z, z1)
                    z = z1
                    continue
                material = lay["material"]
                region = lay.get("region") or (material if material is not None else f"{f.id}.{lay['name']}")
                out.append(_Prism(i, f.id, f"{f.id}.{lay['name']}", "slab", region, material, f.mesh_size,
                                  (dom["xmin"], dom["xmax"], dom["ymin"], dom["ymax"], z, z1)))
                z = z1
        elif f.type == "extrude":
            prof = dict(f.data["profile"])
            t = prof.pop("type")
            if t not in _PROFILE_PARTS:
                from .geometry_builders3d import TAKEN
                _refuse(f"extrude {f.name!r} is not taken yet in a 3d component (an extruded circle is a cylinder); "
                        f"{TAKEN}", path)
            pts, parts = _profile_points(t, prof)
            xs, ys = [p[0] for p in pts], [p[1] for p in pts]
            out.append(_Prism(i, f.id, f.id, "extrude", f.region, f.material, f.mesh_size,
                              (min(xs), max(xs), min(ys), max(ys), f.data["zmin"], f.data["zmax"]),
                              (t, prof, parts)))
        else:
            from .geometry_builders3d import STAGED
            _refuse(f"{f.type} {f.name!r} {STAGED}", path)
    _check_regions(comp, out)
    if comp.matched_layer:                  # last: it takes the place of every meshed region (``_Builder.run``)
        from .matched_layer import PREFIX, boxes
        out += [_Prism(-1, PREFIX + side, PREFIX + side, "layer", PREFIX + side, comp.background.get("material"),
                       comp.background.get("mesh_size"), b) for side, b in boxes(comp)]
    return out


_FOOTPRINT_TAKEN = ("rect", "trapezoid", "polygon")


def _footprint_prisms(comp: Component, i: int, f, lay: dict, z0: int, z1: int) -> list[_Prism]:
    """A footprint layer as a later-wins stack of prisms over ``[z0, z1]`` (stage 5, slice 5b): one over
    the domain's x-y extent for the footprint's background, then one per footprint feature in the
    footprint's own order. Each takes the layer's ``map`` entry for its region, else the region's own
    material (null: void), named by the explicit ``region``, else the material, as
    ``geometry_document.layer_stack`` names extrude-route cells. Later-wins over the stack is the
    footprint's own 2D later-wins arrangement, so the slab is the extruder's region x layer table.
    Taken footprint features: rect, trapezoid and polygon; anything else is refused by name."""
    path = _feature_path(comp, i)
    name = lay["footprint"]
    fp = comp.footprints[name]
    if fp.finalize == "imprint":
        _refuse(f'layers {f.name!r}: footprint {name!r} uses finalize "imprint"; beside other features a footprint '
                'layer takes "later_wins" only', path)
    for g in fp.features:
        if g.type == "segment":
            _refuse(f"layers {f.name!r}: footprint {name!r} has segment {g.name!r}; beside other features a "
                    "footprint layer takes no segments yet", path)
        if g.type not in _FOOTPRINT_TAKEN:
            _refuse(f"layers {f.name!r}: footprint {name!r} has {g.type} {g.name!r}; beside other features a "
                    "footprint layer takes rect, trapezoid and polygon features only", path)
    mp = lay["map"] or {}
    prefix = f"{f.id}.{lay['name']}"
    dom = comp.domain

    def cell(region_name, own):
        material, region = mp.get(region_name, (own, None))
        if material is None or material is _MISSING:
            return prefix, None
        return region or material, material

    own_bg = fp.background.get("material")
    region, material = cell("background", own_bg) if own_bg is not None else (prefix, None)
    out = [_Prism(i, f.id, prefix, "slab", region, material, f.mesh_size,
                  (dom["xmin"], dom["xmax"], dom["ymin"], dom["ymax"], z0, z1))]
    for g in fp.features:
        own = next((x.material for x in fp.features if x.region == g.region), None)
        region, material = cell(g.region, own)
        prof = dict(g.data)
        pts, _ = _profile_points(g.type, prof)
        parts = ["bottom", "right", "top", "left"] if g.type != "polygon" else list(prof["edges"])
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        out.append(_Prism(i, f.id, prefix, "footprint", region, material, f.mesh_size,
                          (min(xs), max(xs), min(ys), max(ys), z0, z1), (g.type, prof, parts),
                          side_prefix=f"{prefix}.{g.id}"))
    return out


def _profile_points(t: str, d: dict):
    """The corners (pm, exact) and part names, edge by edge, of a rect, trapezoid or polygon profile,
    in the 2D engine's order (a rect or trapezoid: bottom, right, top, left; contract A4 names the
    bottom and top y0 and y1)."""
    if t == "rect":
        x, y, w, h = d["x"], d["y"], d["w"], d["h"]
        return [(x, y), (x + w, y), (x + w, y + h), (x, y + h)], ["y0", "right", "y1", "left"]
    if t == "trapezoid":
        cx, y, w, h, wt = (Fraction(d[k]) for k in ("cx", "y", "w", "h", "w_top"))
        pts = [(cx - w / 2, y), (cx + w / 2, y), (cx + wt / 2, y + h), (cx - wt / 2, y + h)]
        return [(_ex(x), _ex(y)) for x, y in pts], ["y0", "right", "y1", "left"]
    return [tuple(p) for p in d["points"]], list(d["edges"])


def _ex(q):
    """An exact rational as an int when it is one (so integer geometry keeps its integer form)."""
    q = Fraction(q)
    return int(q) if q.denominator == 1 else q


def _check_regions(comp: Component, prisms: list[_Prism]) -> None:
    """One material per region, across boxes, slab layers and the background (the contract's
    region rules; a slab layer's region is its ``region``, otherwise its material name)."""
    material_of: dict = {}
    bg = comp.background.get("material", _MISSING)
    material_of["background"] = (bg, "background")
    name_of = {f.name: f for f in comp.features if f.type != "layers"}
    for p in prisms:
        if p.kind in ("slab", "footprint") and p.material is not None:
            path = _feature_path(comp, p.feature_index)
            if p.region == "background":
                _refuse(f"{path}: layer {p.prefix!r} takes the region name 'background', which is reserved", path,
                        "E-CONTRACT")
            other = name_of.get(p.region)
            if other is not None and other.region != p.region:
                _refuse(f"{path}: the region {p.region!r} of layer {p.prefix!r} equals the name of feature "
                        f"{other.name!r}, which is not in that region", path, "E-CONTRACT")
        seen = material_of.setdefault(p.region, (p.material, p.prefix))
        if seen[0] != p.material:
            path = _feature_path(comp, p.feature_index)
            _refuse(f"{path}: region {p.region!r} merges {seen[1]!r} and {p.prefix!r}, whose materials differ", path,
                    "E-CONTRACT")


# ----------------------------------------------------------------------------- the complex

@dataclass
class Cell3D:
    """One volume of the complex: a fine 2D cell times one slab."""

    index: int
    region: str
    material: object                # a name, None for void, or the missing marker (homogeneous body)
    feature: str                    # owning feature id, or "background"
    feature_index: int              # -1 for the background
    provenance: str                 # "<id>" of a box, "<id>.<layer>" of a slab layer, "background"
    mesh_size: int | None           # pm
    fine: int                       # the 2D cell
    slab: int                       # z between levels[slab] and levels[slab + 1]
    volume: int                     # pm^3, exact

    @property
    def void(self) -> bool:
        return self.material is None

    @property
    def feature_indices(self) -> frozenset:
        return frozenset({self.feature_index})


@dataclass
class Face3D:
    """A planar face of the complex: a polygon in an axis-aligned plane, or a vertical quad of a
    sloped extrude side, with its two sides."""

    index: int
    axis: int                       # 0, 1, 2: the face lies in the plane coordinate[axis] == coord; SLOPED: see plane
    coord: object                   # pm (exact); None for a sloped face
    loops: list                     # [outer, hole, ...]; each a list of (x, y, z) pm points
    provenance: frozenset
    minus: frozenset                # cells on the side of smaller coordinate[axis] (empty: outside the domain)
    plus: frozenset
    exterior: bool                  # one side is outside the domain or void (a face of the mesh boundary)
    tag: str | None = None          # mesh tag of an exterior face
    area: object = 0                # pm^2, exact (a sloped face: the float of its exact area)
    plane: tuple | None = None      # a sloped face: (nx, ny, d), its plane nx*x + ny*y == d (pm, exact)

    @property
    def sides(self):
        return self.minus, self.plus


@dataclass
class Complex3D:
    component: str
    domain: dict
    levels: list                    # distinct z levels, pm
    cells: list
    faces: list
    selections: dict                # name -> ("region" | "boundary", frozenset of cell or face indices)
    prisms: list = field(repr=False, default_factory=list)
    _plan: object = field(repr=False, default=None)        # the 2D complex of the footprints
    _component: object = field(repr=False, default=None)
    _rectilinear: bool = field(repr=False, default=True)   # every fine curve is axis-aligned
    _vertex_names: list = field(repr=False, default_factory=list)   # per 2D vertex, its curves' names by axis held
    absent: list = field(repr=False, default_factory=list)  # (path, words) of what "optional" let match nothing
    #: ``[(side, material, provenance)]`` of what a matched layer replaced
    layer_materials: list = field(repr=False, default_factory=list)

    def region_names(self) -> list[str]:
        """Regions in feature order, the background last (as in 2D)."""
        first: dict = {}
        for c in self.cells:
            key = len(self.prisms) + 1 if c.feature_index < 0 else c.feature_index
            first[c.region] = min(first.get(c.region, key), key)
        return sorted(first, key=first.get)

    def volume_of_region(self, region: str) -> int:
        """Exact pm^3."""
        return sum(c.volume for c in self.cells if c.region == region)

    def faces_with(self, provenance: str) -> list[int]:
        return [f.index for f in self.faces if provenance in f.provenance]

    def exterior_faces(self) -> list[int]:
        return [f.index for f in self.faces if f.exterior]

    def select(self, expr, where: str | None = None) -> tuple[str, frozenset]:
        """``("region", cells)`` or ``("boundary", faces)`` of a ``mesh.controls`` target. A refusal's
        words start with ``where``: by default ``mesh.controls: select <expr>``; a caller that names the
        entry (a distance grading's ``mesh.controls[i]``) passes its own."""
        if isinstance(expr, str) and expr in self.selections:
            return self.selections[expr]
        comp = self._component
        where = f"mesh.controls: select {expr!r}" if where is None else where
        try:
            kind, chosen = "region", frozenset(_resolve_region(self, comp, expr, where, ()))
        except GeometryError as region_error:
            try:
                kind, chosen = "boundary", frozenset(_resolve_boundary(self, comp, expr, where, ()))
            except GeometryError:
                raise region_error from None
        _refuse_empty(self, comp, expr, kind, chosen, where, optional=None)
        return kind, chosen


def evaluate3d(model: GeometryModel, component: str | None = None) -> Complex3D:
    """The 3D region complex of a ``3d`` component of boxes and slab layers (stage 5, slice 1).

    A component holding one ``layers`` feature is refused here: it keeps the ``meshine.extrude``
    route (``simcase.geometry_document.layer_stack``)."""
    return _evaluate(_pick(model, component), through_meshloom=False)


def display_complex3d(model: GeometryModel, component: str | None = None) -> Complex3D:
    """The exact 3D complex of any ``3d`` component slice 1 takes, for display: ``evaluate3d``'s
    complex, and for a component holding one ``layers`` feature of slab layers (which is meshed on
    the ``meshine.extrude`` route) the same complex the meshloom route would build. It meshes nothing
    and does not change what ``build_mesh3d`` does or refuses.

    ``model`` is what ``simcase.parse_geometry`` returns; ``component`` names the component, and may
    be left out when the model has exactly one ``3d`` component (2d footprint components beside it
    are allowed). An unknown name, a ``2d`` or axisymmetric component, and an omitted name with no
    or several ``3d`` components are refused by name (``E-CONTRACT`` at
    ``geometry.components.<name>``)."""
    comps = model.components
    if component is None:
        three = [n for n, c in comps.items() if c.dimension == "3d"]
        if len(three) != 1:
            raise GeometryError(f"name a 3d component: the model has {len(three)} ({three}); components "
                                f"{sorted(comps)}", path="geometry.components")
        component = three[0]
    if component not in comps:
        raise GeometryError(f"geometry.components.{component}: no component {component!r}; the model has "
                            f"{sorted(comps)}", path=f"geometry.components.{component}")
    comp = comps[component]
    if comp.dimension != "3d":
        raise GeometryError(f"geometry.components.{component}: component {component!r} is {comp.dimension}; "
                            "display_complex3d takes a 3d component (2d and axisymmetric components go through "
                            "simcase.evaluate_geometry)", path=f"geometry.components.{component}.dimension")
    return _evaluate(comp, through_meshloom=True)


def _evaluate(comp: Component, *, through_meshloom: bool, lone_footprint: bool = False) -> Complex3D:
    if comp.dimension != "3d":
        raise GeometryError(f"component {comp.name!r}: the 3D engine takes 3d components; 2d and axisymmetric "
                            "ones go through simcase.geometry_engine")
    from . import geometry_builders3d as builders
    if builders.has_curved(comp):
        if builders.builder_shape(comp) is None:   # general cylinders and spheres: their exact complex
            from . import geometry_curved3d as curved
            return curved.analyse(comp, {"controls": [], "size": None, "element_count_limit": 0})[1]
        shape, _ = builders.recognise(comp)
        _refuse(f"component {comp.name!r} holds sampled surfaces (meshloom builder.{shape}): the exact 3D complex "
                "of a sampled surface is not built yet; simcase.build_mesh3d meshes the component",
                f"geometry.components.{comp.name}")
    lone = len(comp.features) == 1 and comp.features[0].type == "layers" and not comp.matched_layer
    if lone and not through_meshloom:
        path = _feature_path(comp, 0)
        _refuse(f"layers {comp.features[0].name!r} is the component's only feature: a 3d component holding one "
                "layers feature takes the meshine.extrude route (simcase.geometry_document.layer_stack)", path,
                "E-CONTRACT")
    prisms = _prisms(comp, lone_layers=lone and not lone_footprint)
    return _prism_build(comp, prisms)


def _prism_build(comp: Component, prisms, extra_levels=()) -> Complex3D:
    """The prism complex of the component (``_Builder.run``), for every route that builds one. A
    refusal raised inside without a path (an internal one: a cell without a triangulation) is placed
    at the component; one that has its own path (a selection, a feature) keeps it."""
    try:
        return _Builder(comp, prisms).run(extra_levels=extra_levels)
    except GeometryError as exc:
        _place(exc, f"geometry.components.{comp.name}")
        raise


def _place(exc: GeometryError, path: str) -> None:
    """Give a refusal raised without a path its path; its class, words and code stay."""
    if exc.path:
        return
    exc.path = path
    exc.diagnostics = tuple(replace(d, path=path) if not d.path else d for d in exc.diagnostics)


class _Builder:
    def __init__(self, comp: Component, prisms: list[_Prism]):
        self.comp = comp
        self.P = prisms
        d = comp.domain
        self.dom = (d["xmin"], d["xmax"], d["ymin"], d["ymax"], d["zmin"], d["zmax"])

    # -- the footprints through the 2D engine ------------------------------------

    def _plan(self):
        from .geometry_engine import evaluate_component
        x0, x1, y0, y1 = self.dom[:4]
        feats = [Feature(f"p{k}", f"p{k}", f"p{k}", p.profile[0], "m", None, p.profile[1]) if p.profiled
                 else Feature(f"p{k}", f"p{k}", f"p{k}", "rect", "m", None,
                              {"x": p.bounds[0], "y": p.bounds[2], "w": p.bounds[1] - p.bounds[0],
                               "h": p.bounds[3] - p.bounds[2]}) for k, p in enumerate(self.P)]
        plan = Component(self.comp.name, "2d", {"xmin": x0, "xmax": x1, "ymin": y0, "ymax": y1}, {"material": "m"},
                         feats, "imprint", {}, [], self.comp.length_unit, self.comp.pm_per_unit)
        return evaluate_component(plan)

    def _names(self, engine_provenance, slab=None) -> frozenset:
        """The 3D provenance of a fine curve's engine names, keeping prisms active in ``slab``."""
        out = set()
        for name in engine_provenance:
            fid, part = name.split(".", 1)
            if fid == "domain":
                out.add(f"domain.{_RECT_PART[part]}")
                continue
            k = int(fid[1:])
            if slab is None or self.active(k, slab):
                p = self.P[k]
                if p.profiled:
                    table = _PROFILE_PARTS[p.profile[0]] if p.kind == "extrude" else None
                    out.add(p.side(part if table is None else table[part]))
                else:
                    out.add(p.part(_RECT_PART[part]))
        return frozenset(out)

    def active(self, k: int, s: int) -> bool:
        b = self.P[k].bounds
        return b[4] <= self.levels[s] and b[5] >= self.levels[s + 1]

    # -- the build ---------------------------------------------------------------------

    def run(self, extra_levels=()) -> Complex3D:
        """The complex; ``extra_levels`` (pm) are cut too (the cylinder ends of ``geometry_curved3d``)."""
        comp, P = self.comp, self.P
        zmin, zmax = self.dom[4], self.dom[5]
        levels = {zmin, zmax}
        for z in [z for p in P for z in p.bounds[4:]] + list(extra_levels):
            if zmin < z < zmax:
                levels.add(z)
        self.levels = L = sorted(levels)
        nslab = len(L) - 1
        rc = self._plan()
        self.rc = rc
        V = _plan_vertices(rc)
        self.V = V
        self.rectilinear = all(V[k.a][0] == V[k.b][0] or V[k.a][1] == V[k.b][1] for k in rc.curves)
        # the ends of sloped curves: an axis-aligned face is not merged across one, and a horizontal
        # loop keeps one, so a sloped quad's vertical edge meets other faces in their edges only
        self.keep = frozenset(V[v] for k in rc.curves if V[k.a][0] != V[k.b][0] and V[k.a][1] != V[k.b][1]
                              for v in (k.a, k.b))
        ncell = len(rc.cells)
        bg = comp.background.get("material", _MISSING)

        # owner of each (fine cell, slab): the last active prism containing the cell, or -1
        owner = [[-1] * nslab for _ in range(ncell)]
        replaced: dict = {}
        for c in rc.cells:
            members = sorted(m for m in c.membership if m >= 0)
            for s in range(nslab):
                layer = None
                for k in reversed(members):
                    if self.active(k, s):
                        if P[k].kind == "layer":
                            layer = k if layer is None else layer
                            continue
                        owner[c.index][s] = k
                        break
                if layer is not None:       # a matched layer takes the place of what is meshed; a void stays
                    k = owner[c.index][s]
                    under, name = (bg, "background") if k < 0 else (P[k].material, P[k].prefix)
                    if under is not None:
                        replaced.setdefault((P[layer].region, under, name))
                        owner[c.index][s] = layer
        self.owner = owner

        # cells
        area = self._fine_areas()
        cells: list[Cell3D] = []
        cell_at: dict = {}
        for c in rc.cells:
            for s in range(nslab):
                k = owner[c.index][s]
                if k < 0:
                    region, material, fid, fi, prov, size = ("background", bg, "background", -1, "background",
                                                             comp.background.get("mesh_size"))
                else:
                    p = P[k]
                    region, material, fid, fi, prov, size = (p.region, p.material, p.feature_id, p.feature_index,
                                                             p.prefix, p.mesh_size)
                idx = len(cells)
                cells.append(Cell3D(idx, region, material, fid, fi, prov, size, c.index, s,
                                    area[c.index] * (L[s + 1] - L[s])))
                cell_at[(c.index, s)] = idx
        self.cells, self.cell_at = cells, cell_at

        def side(ci, s):
            """(region, feature index, void) of a fine cell in a slab; None outside the domain."""
            if ci is None or s < 0 or s >= nslab:
                return None
            cell = cells[cell_at[(ci, s)]]
            return (cell.region, cell.feature_index, cell.void)

        faces: list[Face3D] = []
        self._horizontal(faces, side)
        self._vertical(faces, side)
        self.faces = faces
        cx = Complex3D(comp.name, dict(comp.domain), list(L), cells, faces, {}, list(P), rc, comp,
                       self.rectilinear, self._vertex_names())
        cx.layer_materials = [(region.split(":", 1)[1], material, name) for region, material, name in replaced]
        _default_tags(cx)
        _apply_boundary_tags(cx, comp)
        cx.selections = _resolve_selections(cx, comp)
        return cx

    def _fine_areas(self) -> list[int]:
        """Exact area of every fine cell (pm^2), by the shoelace formula over its loops."""
        out = []
        for c in self.rc.cells:
            twice = 0
            for loop in c.loops:
                for ki, fwd in loop:
                    k = self.rc.curves[ki]
                    a, b = (k.a, k.b) if fwd else (k.b, k.a)
                    (xa, ya), (xb, yb) = self.V[a], self.V[b]
                    twice += xa * yb - xb * ya
            out.append(_ex(Fraction(abs(twice), 2)))
        return out

    def _vertex_names(self) -> list:
        """Per 2D vertex, the 3D provenance names of the fine curves there (any slab), by what they hold:
        ``{0: names of curves of constant x, 1: of constant y, None: every curve}``."""
        out = [{0: set(), 1: set(), None: set()} for _ in self.V]
        for k in self.rc.curves:
            names = self._names(k.provenance)
            pa, pb = self.V[k.a], self.V[k.b]
            for v in (k.a, k.b):
                out[v][None] |= names
                for axis in (0, 1):
                    if pa[axis] == pb[axis]:
                        out[v][axis] |= names
        return [{key: frozenset(n) for key, n in d.items()} for d in out]

    @staticmethod
    def _exists(sa, sb) -> bool:
        """A face lies between two sides when their regions differ (or one is outside) and one side is meshed."""
        if sa == sb:
            return False
        if (sa is None or sa[2]) and (sb is None or sb[2]):
            return False
        if sa is not None and sb is not None and sa[0] == sb[0]:
            return False
        return True

    def _cells_of(self, fines, s) -> frozenset:
        if s < 0 or s >= len(self.levels) - 1:
            return frozenset()
        return frozenset(self.cell_at[(ci, s)] for ci in fines)

    def _horizontal(self, faces: list, side) -> None:
        rc, L, P = self.rc, self.levels, self.P
        for s, z in enumerate(L):
            key = {}
            for c in rc.cells:
                below, above = side(c.index, s - 1), side(c.index, s)
                if not self._exists(below, above):
                    continue
                prov = set()
                if z == self.dom[4]:
                    prov.add("domain.z0")
                if z == self.dom[5]:
                    prov.add("domain.z1")
                for k in c.membership:
                    if k < 0:
                        continue
                    b = P[k].bounds
                    if b[4] == z:
                        prov.add(P[k].part("z0"))
                    if b[5] == z:
                        prov.add(P[k].part("z1"))
                key[c.index] = (below, above, frozenset(prov))
            for group in _groups(rc, key):
                k0 = key[group[0]]
                loops2 = _merged_loops(rc, self.V, set(group), self.keep)
                cells_minus = self._cells_of(group, s - 1)
                cells_plus = self._cells_of(group, s)
                ext = k0[0] is None or k0[0][2] or k0[1] is None or k0[1][2]
                for loops in loops2:
                    pts = [[(x, y, z) for x, y in loop] for loop in loops]
                    faces.append(Face3D(len(faces), 2, z, pts, k0[2], cells_minus, cells_plus, ext,
                                        area=_loops_area(loops)))

    def _vertical(self, faces: list, side) -> None:
        rc, L, V = self.rc, self.levels, self.V
        nslab = len(L) - 1
        runs = {}           # (axis, coord, s0, s1, key) -> [(lo, hi, curve)]
        for k in rc.curves:
            (xa, ya), (xb, yb) = V[k.a], V[k.b]
            left, right = k.left, k.right
            if ya == yb:                           # along x; normal y
                axis, coord = 1, ya
                lo, hi = xa, xb
                # going +x, the left side is +y
                minus, plus = (right, left) if xa < xb else (left, right)
            elif xa == xb:                         # along y; normal x
                axis, coord = 0, xa
                lo, hi = ya, yb
                # going +y, the left side is -x
                minus, plus = (left, right) if ya < yb else (right, left)
            else:                                  # sloped: one quad per fine curve (split at every 2D vertex)
                axis, coord = SLOPED, k.index
                lo, hi = 0, 1
                minus, plus = right, left
            if lo > hi:
                lo, hi = hi, lo
            s = 0
            while s < nslab:
                sm, sp = side(minus, s), side(plus, s)
                if not self._exists(sm, sp):
                    s += 1
                    continue
                key = (sm, sp, self._names(k.provenance, s))
                t = s
                while t + 1 < nslab and (side(minus, t + 1), side(plus, t + 1),
                                          self._names(k.provenance, t + 1)) == key:
                    t += 1
                runs.setdefault((axis, coord, s, t, key), []).append((lo, hi, minus, plus))
                s = t + 1
        for (axis, coord, s0, s1, key), pieces in sorted(runs.items(), key=lambda kv: kv[0][:4]):
            pieces.sort()
            merged = []
            for lo, hi, minus, plus in pieces:
                at = (lo, coord) if axis == 1 else (coord, lo)
                if merged and merged[-1][1] == lo and at not in self.keep:
                    merged[-1][1] = hi
                    merged[-1][2].add(minus)
                    merged[-1][3].add(plus)
                else:
                    merged.append([lo, hi, {minus}, {plus}])
            za, zb = L[s0], L[s1 + 1]
            ext = key[0] is None or key[0][2] or key[1] is None or key[1][2]
            if axis == SLOPED:
                k = rc.curves[coord]
                (xa, ya), (xb, yb) = V[k.a], V[k.b]
                loop = [(xa, ya, za), (xb, yb, za), (xb, yb, zb), (xa, ya, zb)]
                (_, _, mins, plus), = merged
                cm = frozenset(self.cell_at[(ci, s)] for ci in mins if ci is not None for s in range(s0, s1 + 1))
                cp = frozenset(self.cell_at[(ci, s)] for ci in plus if ci is not None for s in range(s0, s1 + 1))
                nx, ny = yb - ya, xa - xb
                faces.append(Face3D(len(faces), SLOPED, None, [loop], key[2], cm, cp, ext,
                                    area=math.hypot(float(xb - xa), float(yb - ya)) * float(zb - za),
                                    plane=(nx, ny, nx * xa + ny * ya)))
                continue
            for lo, hi, mins, plus in merged:
                if axis == 1:
                    loop = [(lo, coord, za), (hi, coord, za), (hi, coord, zb), (lo, coord, zb)]
                else:
                    loop = [(coord, lo, za), (coord, hi, za), (coord, hi, zb), (coord, lo, zb)]
                cm = frozenset(self.cell_at[(ci, s)] for ci in mins if ci is not None for s in range(s0, s1 + 1))
                cp = frozenset(self.cell_at[(ci, s)] for ci in plus if ci is not None for s in range(s0, s1 + 1))
                faces.append(Face3D(len(faces), axis, coord, [loop], key[2], cm, cp, ext, area=(hi - lo) * (zb - za)))


def _plan_vertices(rc) -> list:
    """The 2D vertices (pm, exact rationals; ints where integer). The engine's vertices of lines are
    rational: profiles of straight edges only."""
    out = []
    for x, y in rc.vertices:
        if x.b or y.b:
            raise GeometryError("internal: an irrational vertex in a 3d component's footprints")
        out.append((_ex(x.a), _ex(y.a)))
    return out


def _groups(rc, key: dict) -> list[list[int]]:
    """Fine cells with one key, joined across the fine curves between them."""
    parent = {c: c for c in key}

    def find(c):
        while parent[c] != c:
            parent[c] = parent[parent[c]]
            c = parent[c]
        return c

    for k in rc.curves:
        a, b = k.left, k.right
        if a is not None and b is not None and a in key and b in key and key[a] == key[b]:
            parent[find(a)] = find(b)
    out: dict = {}
    for c in sorted(key):
        out.setdefault(find(c), []).append(c)
    return list(out.values())


def _direction(p, q):
    """The exact pseudo-angle of p -> q in [0, 4): 0, 1, 2, 3 along +x, +y, -x, -y, monotone in the angle."""
    dx, dy = q[0] - p[0], q[1] - p[1]
    t = Fraction(dy) / (abs(dx) + abs(dy))
    if dx >= 0 and dy >= 0:
        return _ex(t)
    if dx < 0:
        return _ex(2 - t)
    return _ex(4 + t)


def _merged_loops(rc, V, group: set, keep=frozenset()) -> list[list]:
    """The faces of a group of fine cells: ``[[outer, hole, ...], ...]`` of 2D pm points.

    One face with its holes when its boundary is simple; when the boundary meets itself at a
    vertex (a pinch), the group is split into rectangles instead (axis-aligned boundaries), or into
    its fine cells, a pinched fine cell into triangles (``_cell_faces``), so that every loop handed
    on is simple."""
    out_edges: dict = {}
    for k in rc.curves:
        inl = k.left in group if k.left is not None else False
        inr = k.right in group if k.right is not None else False
        if inl == inr:
            continue
        a, b = (k.a, k.b) if inl else (k.b, k.a)
        out_edges.setdefault(a, []).append(b)
    used = set()
    loops = []
    for a0 in sorted(out_edges):
        for b0 in out_edges[a0]:
            if (a0, b0) in used:
                continue
            loop = [a0]
            a, b = a0, b0
            used.add((a, b))
            while b != a0:
                loop.append(b)
                back = (_direction(V[a], V[b]) + 2) % 4
                cands = [c for c in out_edges[b] if (b, c) not in used]
                nxt = min(cands, key=lambda c: (back - _direction(V[b], V[c])) % 4 or 4)
                a, b = b, nxt
                used.add((a, b))
            loops.append([V[v] for v in loop])
    loops = [_simplify(lp, keep) for lp in loops]
    seen, pinch = set(), False
    for lp in loops:
        for p in lp:
            if p in seen:
                pinch = True
            seen.add(p)
    outers = [lp for lp in loops if _signed_area2(lp) > 0]
    if pinch or len(outers) != 1:
        if all(_axis_aligned(lp) for lp in loops):
            return [[r] for r in _rectangles(loops)]
        return [face for ci in sorted(group) for face in _cell_faces(rc, V, ci)]
    holes = [lp for lp in loops if _signed_area2(lp) < 0]
    return [[outers[0], *holes]]


def _simplify(loop: list, keep=frozenset()) -> list:
    """Drop the vertices of a closed loop where it goes straight on along an axis. A vertex on a sloped
    run is kept: the sloped sides are split at every 2D vertex, and a point cannot be put back into a
    sloped edge after rounding. So is a vertex in ``keep`` (an end of a sloped curve), where a sloped
    quad's vertical edge meets the loop."""
    n = len(loop)
    out = []
    for i in range(n):
        d0, d1 = _direction(loop[i - 1], loop[i]), _direction(loop[i], loop[(i + 1) % n])
        if d0 != d1 or not isinstance(d0, int) or loop[i] in keep:
            out.append(loop[i])
    return out


def _axis_aligned(loop: list) -> bool:
    n = len(loop)
    return all(loop[i][0] == loop[(i + 1) % n][0] or loop[i][1] == loop[(i + 1) % n][1] for i in range(n))


def _cell_loops(rc, V, ci: int) -> list:
    """The loops of one fine cell, as lists of 2D pm points."""
    out = []
    for loop in rc.cells[ci].loops:
        pts = []
        for ki, fwd in loop:
            k = rc.curves[ki]
            pts.append(V[k.a] if fwd else V[k.b])
        out.append(pts)
    return out


def _cell_faces(rc, V, ci: int) -> list:
    """The faces of one fine cell: the cell with its holes, or its triangles when its loops meet
    themselves or each other at a vertex."""
    loops = _cell_loops(rc, V, ci)
    pts = [p for lp in loops for p in lp]
    if len(pts) == len(set(pts)):
        return [loops]
    outer, holes = loops[0], loops[1:]
    return [[t] for t in _triangulate(outer, holes)]


def _orient(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def _crosses(a, b, c, d) -> bool:
    """Segments ab and cd share a point other than a common end point."""
    if {a, b} & {c, d}:
        shared = ({a, b} & {c, d}).pop()
        p = a if b == shared else b
        q = c if d == shared else d
        # collinear and overlapping beyond the shared end point
        return _orient(shared, p, q) == 0 and (p[0] - shared[0]) * (q[0] - shared[0]) + \
            (p[1] - shared[1]) * (q[1] - shared[1]) > 0
    o1, o2, o3, o4 = _orient(a, b, c), _orient(a, b, d), _orient(c, d, a), _orient(c, d, b)
    if o1 * o2 < 0 and o3 * o4 < 0:
        return True

    def on(p, q, r):            # r on the closed segment pq (collinear)
        return min(p[0], q[0]) <= r[0] <= max(p[0], q[0]) and min(p[1], q[1]) <= r[1] <= max(p[1], q[1])
    return ((o1 == 0 and on(a, b, c)) or (o2 == 0 and on(a, b, d)) or (o3 == 0 and on(c, d, a))
            or (o4 == 0 and on(c, d, b)))


def _triangulate(outer: list, holes: list) -> list:
    """Triangles (counter-clockwise, on the loops' own vertices) of a polygon with holes whose loops may
    touch at vertices, used for pinched cells only: the triangulation whose smallest altitude
    (2 area / longest edge) is largest, exactly (``_best_triangulation``). The holes are bridged into the
    outer loop: a lone hole by every valid bridge, the best kept (every triangulation of a polygon with
    one hole holds such an edge, so the result is optimal over all of them); with more holes, each by its
    shortest valid bridge (optimal among the triangulations that hold those bridges). A loop may pass
    through a vertex more than once (two features touching there); a bridge then uses the occurrence
    whose interior angle holds it, at both of its ends."""
    if _signed_area2(outer) < 0:
        outer = outer[::-1]
    holes = [h[::-1] if _signed_area2(h) > 0 else list(h) for h in holes]
    loops_all = [outer] + holes
    edges = [(lp[i], lp[(i + 1) % len(lp)]) for lp in loops_all for i in range(len(lp))]

    def bridges(poly, hole, earlier=(), wedge=False):
        out = []
        for hi, m in enumerate(hole):
            for pi, q in enumerate(poly):
                if _chord(m, q, edges + list(earlier), loops_all) and \
                        (not wedge or (_in_wedge(poly, pi, m) and _in_wedge(hole, hi, q))):
                    out.append(((m[0] - q[0]) ** 2 + (m[1] - q[1]) ** 2, hi, pi))
        if not out:
            raise GeometryError("internal: no bridge from a hole to its outer loop")
        return out

    def joined(poly, hole, hi, pi):
        return poly[:pi + 1] + hole[hi:] + hole[:hi + 1] + poly[pi:pi + 1] + poly[pi + 1:], (hole[hi], poly[pi])

    if len(holes) == 1:
        best = None
        for _, hi, pi in bridges(outer, holes[0]):
            poly, bridge = joined(outer, holes[0], hi, pi)
            found = _best_triangulation(poly, edges + [bridge], loops_all)
            if found is not None and (best is None or found[0] > best[0]):
                best = found
    else:
        poly, extra = list(outer), []
        for hole in sorted(holes, key=lambda h: -max(p[0] for p in h)):
            # a bridge crosses no earlier bridge, and at each end it lies in the interior angle of the
            # occurrence it uses: on the polygon a vertex repeats where an earlier bridge ends, on the
            # hole where two features touch at a vertex (one hole loop through it twice). Otherwise the
            # joined polygon overlaps itself and has no triangulation
            _, hi, pi = min(bridges(poly, hole, extra, wedge=True))
            poly, bridge = joined(poly, hole, hi, pi)
            extra.append(bridge)
        best = _best_triangulation(poly, edges + extra, loops_all)
    if best is None:
        raise GeometryError("internal: a pinched face of the complex has no triangulation")
    tris = best[1]
    if sum(_orient(*t) for t in tris) != sum(_signed_area2(lp) for lp in loops_all):
        raise GeometryError("internal: a pinched face's triangles do not cover it")
    return tris


def _in_wedge(poly: list, i: int, m) -> bool:
    """Whether the direction from ``poly[i]`` to ``m`` lies strictly inside the interior angle of the
    counter-clockwise, weakly simple polygon at that occurrence of the vertex (exact). A vertex that
    occurs more than once (the end of a bridge to a hole) has one interior angle per occurrence.
    The same rule holds for a hole loop, which runs clockwise: the cell is on the left of its edges
    too, and a hole vertex where two features touch occurs twice, with one angle per occurrence."""
    prev, cur, nxt = poly[i - 1], poly[i], poly[(i + 1) % len(poly)]
    left_of_out, left_of_in = _orient(cur, nxt, m) > 0, _orient(prev, cur, m) > 0
    return (left_of_out and left_of_in) if _orient(prev, cur, nxt) > 0 else (left_of_out or left_of_in)


def _chord(a, b, edges, loops_all) -> bool:
    """Segment ab joins two vertices through the polygon's interior: not a point, crossing no loop edge,
    its midpoint inside (exact)."""
    if a == b or any(_crosses(a, b, c, d) for c, d in edges):
        return False
    return _inside_loops((Fraction(a[0]) + b[0]) / 2, (Fraction(a[1]) + b[1]) / 2, loops_all)


def _altitude2(a, b, c) -> Fraction:
    """The squared smallest altitude of triangle abc, 4 area^2 / longest edge^2 (exact)."""
    area2 = _orient(a, b, c)
    longest = max((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 for p, q in ((a, b), (b, c), (c, a)))
    return Fraction(area2 * area2) / longest


def _best_triangulation(poly: list, edges: list, loops_all: list):
    """``(squared smallest altitude, triangles)`` of the triangulation of the weakly simple polygon ``poly``
    (counter-clockwise) whose smallest altitude is largest, or None: dynamic programming over its
    sub-polygons, a triangle (i, k, j) taken when it is counter-clockwise and its sides are sides of
    ``poly`` or chords (``_chord``). Ties keep the smallest k (deterministic)."""
    n = len(poly)
    chord: dict = {}

    def ok(i, j):
        if j - i == 1 or (i == 0 and j == n - 1):
            return True
        if (i, j) not in chord:
            chord[(i, j)] = _chord(poly[i], poly[j], edges, loops_all)
        return chord[(i, j)]

    best: dict = {}
    for span in range(2, n):
        for i in range(n - span):
            j = i + span
            top = None
            for k in range(i + 1, j):
                if (k - i > 1 and (i, k) not in best) or (j - k > 1 and (k, j) not in best):
                    continue
                if _orient(poly[i], poly[k], poly[j]) <= 0 or not ok(i, k) or not ok(k, j):
                    continue
                q = _altitude2(poly[i], poly[k], poly[j])
                for sub in ((i, k), (k, j)):
                    if sub[1] - sub[0] > 1:
                        q = min(q, best[sub][0])
                if top is None or q > top[0]:
                    top = (q, k)
            if top is not None:
                best[(i, j)] = top
    if (0, n - 1) not in best:
        return None
    tris, stack = [], [(0, n - 1)]
    while stack:
        i, j = stack.pop()
        k = best[(i, j)][1]
        tris.append([poly[i], poly[k], poly[j]])
        stack += [sub for sub in ((i, k), (k, j)) if sub[1] - sub[0] > 1]
    return best[(0, n - 1)][0], tris


def _signed_area2(loop: list) -> int:
    n = len(loop)
    return sum(loop[i][0] * loop[(i + 1) % n][1] - loop[(i + 1) % n][0] * loop[i][1] for i in range(n))


def _loops_area(loops: list):
    """Exact area (pm^2) of an outer loop minus its holes, whatever their orientations."""
    twice = abs(_signed_area2(loops[0])) - sum(abs(_signed_area2(lp)) for lp in loops[1:])
    return _ex(Fraction(twice, 2))


def _rectangles(loops: list) -> list[list]:
    """The region bounded by these axis-aligned loops (even-odd), as counter-clockwise rectangles:
    one per strip between consecutive vertex x values and interval inside it."""
    xs = sorted({p[0] for lp in loops for p in lp})
    horizontals = []
    for lp in loops:
        n = len(lp)
        for i in range(n):
            p, q = lp[i], lp[(i + 1) % n]
            if p[1] == q[1]:
                horizontals.append((min(p[0], q[0]), max(p[0], q[0]), p[1]))
    out = []
    for xa, xb in zip(xs, xs[1:]):
        ys = sorted(y for lo, hi, y in horizontals if lo <= xa and xb <= hi)
        for ya, yb in zip(ys[::2], ys[1::2]):
            out.append([(xa, ya), (xb, ya), (xb, yb), (xa, yb)])
    return out


# ----------------------------------------------------------------------------- tags and selectors

def _default_tags(cx: Complex3D) -> None:
    sides = {f"domain.{t}": t for t in SIDE_TAGS}
    for f in cx.faces:
        if f.exterior:
            f.tag = next((sides[n] for n in sorted(f.provenance) if n in sides), VOID_TAG)


def _apply_boundary_tags(cx: Complex3D, comp: Component) -> None:
    tagged: set = set()
    sides = {f.tag for f in cx.faces if f.exterior}   # before any entry takes a face
    for n, entry in enumerate(comp.boundary_tags):
        tag = entry["tag"]
        try:
            chosen = _resolve_boundary(cx, comp, entry["select"]["boundary"], f"boundary_tags {tag!r}", ())
        except GeometryError as exc:
            _place(exc, f"geometry.components.{comp.name}.boundary_tags[{n}].select")
            raise
        _refuse_empty(cx, comp, entry["select"]["boundary"], "boundary", chosen,
                      f"component {comp.name!r}: boundary_tags[{n}] {tag!r}",
                      f"geometry.components.{comp.name}.boundary_tags[{n}].select",
                      entry["select"].get("optional", False), sides)
        for i in chosen:
            f = cx.faces[i]
            if f.exterior and i not in tagged:
                f.tag = tag
                tagged.add(i)


def _refuse_empty(cx, comp: Component, expr, kind: str, chosen, where: str, path: str | None = None,
                  optional: bool | None = False, taken=frozenset()) -> None:
    """``refuse_empty`` of the geometry document on this complex, which keeps what an ``optional`` allowed. A name
    in ``taken`` counts as matched: a side whose edges or faces earlier ``boundary_tags`` entries took."""
    def resolve(e, k):
        if k == "boundary" and isinstance(e, str) and e in taken:
            return taken
        if taken and isinstance(e, dict) and "any" in e:
            return set().union(*(resolve(m, k) for m in e["any"]))
        return (_resolve_region if k == "region" else _resolve_boundary)(cx, comp, e, where, ())
    cx.absent += refuse_empty(comp, expr, kind, chosen or resolve(expr, kind), resolve,
                              lambda: {p for f in cx.faces for p in f.provenance}, where, path, optional)


def _resolve_selections(cx: Complex3D, comp: Component) -> dict:
    out = {}
    for name, sel in comp.selections.items():
        kind = "region" if "region" in sel else "boundary"
        resolve = _resolve_region if kind == "region" else _resolve_boundary
        path = f"geometry.components.{comp.name}.selections.{name}"
        try:
            chosen = resolve(cx, comp, sel[kind], f"selection {name!r}", (name,))
        except GeometryError as exc:
            _place(exc, path)
            raise
        _refuse_empty(cx, comp, sel[kind], kind, chosen, f"component {comp.name!r}: selection {name!r}",
                      f"geometry.components.{comp.name}.selections.{name}", sel.get("optional", False))
        out[name] = (kind, frozenset(chosen))
    return out


def _feature_by_id(comp: Component, fid: str):
    for i, f in enumerate(comp.features):
        if f.id == fid:
            return i, f
    return None, None


def _named(comp: Component, expr: str, kind: str, where: str, stack: tuple):
    sel = comp.selections.get(expr)
    if sel is None or kind not in sel:
        return None
    if expr in stack:
        raise GeometryError(f"{where}: selection {expr!r} refers to itself")
    return sel[kind]


def _regions(cx: Complex3D, comp: Component) -> set:
    return {p.region for p in cx.prisms} | {"background"}


#: selector keys only the boundary reader takes; any other key the region reader does not take is unknown
_BOUNDARY_ONLY_KEYS = ("provenance", "of", "between")


def _resolve_region(cx: Complex3D, comp: Component, expr, where: str, stack: tuple) -> set:
    if isinstance(expr, str):
        hits = []
        inner = _named(comp, expr, "region", where, stack)
        if inner is not None:
            hits.append(("selection", _resolve_region(cx, comp, inner, where, stack + (expr,))))
        regions = _regions(cx, comp)
        i, f = _feature_by_id(comp, expr)
        if expr in regions:
            hits.append(("region", {c.index for c in cx.cells if c.region == expr}))
        if f is not None and not (expr in regions and f.type != "layers" and f.region == expr):
            hits.append(("feature", {c.index for c in cx.cells if c.feature_index == i}))
        if len(hits) > 1:
            raise GeometryError(f"{where}: {expr!r} is both a {hits[0][0]} and a {hits[1][0]}")
        if not hits:
            raise GeometryError(f"{where}: {expr!r} is not a selection, a region or a feature id")
        return hits[0][1]
    (k, v), = expr.items()
    if k == "feature":
        i, f = _feature_by_id(comp, v)
        if f is None:
            raise GeometryError(f"{where}: no feature {v!r}")
        return {c.index for c in cx.cells if c.feature_index == i}
    if k == "material":
        return {c.index for c in cx.cells if c.material == v}
    if k == "any":
        out: set = set()
        for e in any_members(v, where):
            out |= _resolve_region(cx, comp, e, where, stack)
        return out
    if k in _BOUNDARY_ONLY_KEYS:
        raise GeometryError(f"{where}: {k!r} selects boundaries, not regions")
    raise GeometryError(f"{where}: unknown selector key {k!r}")


def _tags(comp: Component) -> set:
    return set(SIDE_TAGS) | {VOID_TAG} | {e["tag"] for e in comp.boundary_tags}


def _resolve_boundary(cx: Complex3D, comp: Component, expr, where: str, stack: tuple) -> set:
    if isinstance(expr, str):
        inner = _named(comp, expr, "boundary", where, stack)
        if inner is not None:
            return _resolve_boundary(cx, comp, inner, where, stack + (expr,))
        if expr in _tags(comp):
            return {f.index for f in cx.faces if f.tag == expr}
        if "." in expr:
            return set(cx.faces_with(expr))
        _i, f = _feature_by_id(comp, expr)
        if f is None:
            raise GeometryError(f"{where}: {expr!r} is not a selection, a tag, a provenance name or a feature id")
        return _faces_of_feature(cx, f.id)
    (k, v), = expr.items()
    if k == "feature":
        _i, f = _feature_by_id(comp, v)
        if f is None:
            raise GeometryError(f"{where}: no feature {v!r}")
        return _faces_of_feature(cx, f.id)
    if k == "provenance":
        return set(cx.faces_with(v))
    if k == "material":
        return _boundary_of(cx, {c.index for c in cx.cells if c.material == v})
    if k == "of":
        return _boundary_of(cx, _resolve_region(cx, comp, v, where, stack))
    if k == "between":
        a, b = v
        sa = None if a == "exterior" else _resolve_region(cx, comp, a, where, stack)
        sb = None if b == "exterior" else _resolve_region(cx, comp, b, where, stack)
        return {f.index for f in cx.faces
                if (_side_in(f.minus, sa) and _side_in(f.plus, sb)) or (_side_in(f.minus, sb) and _side_in(f.plus, sa))}
    if k == "any":
        out: set = set()
        for e in any_members(v, where):
            out |= _resolve_boundary(cx, comp, e, where, stack)
        return out
    raise GeometryError(f"{where}: unknown selector key {k!r}")


def _side_in(cells: frozenset, selection) -> bool:
    if selection is None:
        return not cells
    return bool(cells & selection)


def _boundary_of(cx: Complex3D, cells: set) -> set:
    return {f.index for f in cx.faces if bool(f.minus & cells) != bool(f.plus & cells)}


def _faces_of_feature(cx: Complex3D, fid: str) -> set:
    prefix = fid + "."
    return {f.index for f in cx.faces if any(p.startswith(prefix) for p in f.provenance)}


# ----------------------------------------------------------------------------- the meshloom hand-off

@lru_cache(maxsize=1 << 16)                    # the mesh's faces ask for the same few coordinates again and again
def _metres(k: int) -> float:
    """Rule H1: a pm value in metres, rounded once."""
    return float(Fraction(k, PM_PER_M))


def _exact_decimal(q) -> str:
    """A rational as its exact decimal (no exponent, no trailing zeros), or as ``p/q`` when it has none."""
    q = Fraction(q)
    d, twos, fives = q.denominator, 0, 0
    while d % 2 == 0:
        d, twos = d // 2, twos + 1
    while d % 5 == 0:
        d, fives = d // 5, fives + 1
    if d != 1:
        return f"{q.numerator}/{q.denominator}"
    places = max(twos, fives)
    digits = abs(q.numerator) * 10 ** places // q.denominator
    text = str(digits).rjust(places + 1, "0")
    whole, frac = (text[:-places], text[-places:].rstrip("0")) if places else (text, "")
    return ("-" if q < 0 else "") + whole + ("." + frac if frac else "")


def _rounding_names(cx: Complex3D, comp: Component, a: int) -> dict:
    """Axis ``a``'s defining values and the part that holds each: ``{value pm: (feature id, name, feature
    index or -1)}``. Box and slab bounds by their part, the domain by its side; an extrude's x and y values by
    its profile's 2D vertices, derived ones included (intersections of sloped edges). A vertex's coordinate is
    named by a curve whose own value it is (a line of constant x for an x value, the smallest such name); only
    where none passes (a corner of sloped edges, or a derived vertex) by the curves that meet there, leaving out
    those of constant other coordinate (they do not hold this value), joined with "/"; the left-out curves then
    say where the vertex is, after "at"."""
    dom, axis = comp.domain, "xyz"[a]
    lo, hi = dom[f"{axis}min"], dom[f"{axis}max"]
    named: dict = {lo: ("domain", f"domain.{axis}0", -1), hi: ("domain", f"domain.{axis}1", -1)}
    for p in cx.prisms:
        if p.profiled and a < 2:
            continue                    # an extrude's x and y values are its profile's vertices (below)
        for j, part in ((2 * a, f"{axis}0"), (2 * a + 1, f"{axis}1")):
            v = p.bounds[j]
            if lo <= v <= hi and v not in named:
                named[v] = (p.feature_id, p.part(part), p.feature_index)
    if a < 2 and any(p.profiled for p in cx.prisms):
        names: dict = {}
        for v, by in zip(_plan_vertices(cx._plan), cx._vertex_names):
            if by[a]:
                n = min(by[a])
            else:
                held, left = by[None] - by[1 - a], by[None] & by[1 - a]
                n = "/".join(sorted(held or by[None]))
                if held and left:
                    n += " at " + "/".join(sorted(left))
            if n:
                names[v[a]] = min(names[v[a]], n) if v[a] in names else n
        for v in sorted(names):
            if v not in named:
                fid = names[v].split(".", 1)[0]
                i, _f = _feature_by_id(comp, fid)
                named[v] = (fid, names[v], -1 if i is None else i)
    return named


def _check_rounding(cx: Complex3D, comp: Component) -> None:
    """Refuse two distinct defining values of one axis that round to one metre double (rule H1). The words name
    the two parts that hold the values (``_rounding_names``) and give the values as written, exactly, in the
    component's unit."""
    for a, axis in enumerate("xyz"):
        named = _rounding_names(cx, comp, a)
        values = sorted(named)
        for u, w in zip(values, values[1:]):
            if _metres(u) == _metres(w):
                (_, na, ia), (_, nb, ib) = named[u], named[w]
                later = max(ia, ib)
                path = (_feature_path(comp, later) if later >= 0 else f"geometry.components.{comp.name}.domain")
                _refuse(f"{na} and {nb} round to the same coordinate {_metres(u)!r} m ({axis} = "
                        f"{_exact_decimal(Fraction(u) / comp.pm_per_unit)} {comp.length_unit} and "
                        f"{_exact_decimal(Fraction(w) / comp.pm_per_unit)} {comp.length_unit})", path)


def _check_small_pieces(cx: Complex3D, comp: Component) -> None:
    """Refuse a piece of the arrangement below the mesher tolerance (the contract's "What the grid does
    not fix": ``MESHER_RELATIVE_TOLERANCE`` of the component's bounding-box diagonal), as the parser
    refuses a whole feature: the distance from a 2D vertex to a fine curve that does not end there
    (a short curve, or a thin neck between two curves), the height of a slab between two z levels
    that a meshed face spans, and the width (2 area / perimeter) of a meshed horizontal face. The
    later feature whose part bounds the piece is named. Runs after ``_check_rounding``."""
    dom = cx.domain
    diag2 = sum((dom[f"{a}max"] - dom[f"{a}min"]) ** 2 for a in "xyz")
    limit2 = Fraction(MESHER_RELATIVE_TOLERANCE) ** 2 * diag2
    index = {f.id: i for i, f in enumerate(comp.features)}

    def later(ids) -> str | None:
        ids = sorted(set(ids) - {"domain"}, key=lambda i: index.get(i, -1))
        if ids and ids[-1] not in index:        # a side of a matched layer
            return ids[-1]
        return comp.features[index[ids[-1]]].name if ids else None

    def plan_ids(engine_names):         # the 2D plan names its curves p<k>.<part>, k a prism index
        out = set()
        for n in engine_names:
            fid = n.split(".", 1)[0]
            out.add("domain" if fid == "domain" else cx.prisms[int(fid[1:])].feature_id)
        return out

    found = []                                  # (size^2, name)
    rc = cx._plan
    V = _plan_vertices(rc)                      # exact rationals: an extrude derives non-integer vertices
    names_at = [set() for _ in V]
    for k in rc.curves:
        for v in (k.a, k.b):
            names_at[v] |= set(k.provenance)
    for k in rc.curves:
        (ax, ay), (bx, by) = V[k.a], V[k.b]
        dx, dy = bx - ax, by - ay
        L2 = dx * dx + dy * dy
        for v, (px, py) in enumerate(V):
            if v in (k.a, k.b):
                continue
            t = Fraction((px - ax) * dx + (py - ay) * dy, L2)
            t = min(max(t, Fraction(0)), Fraction(1))
            ex, ey = ax + t * dx - px, ay + t * dy - py
            d2 = ex * ex + ey * ey
            if d2 < limit2:
                found.append((d2, later(plan_ids(set(k.provenance) | names_at[v]))))
    meshed = [f for f in cx.faces if _meshed(cx, f)]
    for za, zb in zip(cx.levels, cx.levels[1:]):
        if (zb - za) ** 2 < limit2 and any(f.axis != 2 and f.loops[0][0][2] <= za and
                                           max(p[2] for p in f.loops[0]) >= zb for f in meshed):
            prisms = [p for p in cx.prisms if za in p.bounds[4:] or zb in p.bounds[4:]]
            found.append(((zb - za) ** 2, later({p.feature_id for p in prisms})))
    for f in meshed:
        if f.axis == 2:
            perimeter = sum(math.dist(lp[i][:2], lp[(i + 1) % len(lp)][:2]) for lp in f.loops for i in range(len(lp)))
            width = 2 * float(f.area) / perimeter
            if width * width < limit2:
                found.append((Fraction(width) ** 2, later({n.split(".", 1)[0] for n in f.provenance})))
    if not found:
        return
    d2, name = min(found, key=lambda e: e[0])
    size = math.sqrt(d2)
    size = int(round(size)) if abs(size - round(size)) < 1e-9 * max(1.0, size) else float(f"{size:.4g}")
    raise small_feature_error(f"geometry.components.{comp.name}", name or "domain", size, size / math.sqrt(diag2),
                              located=True)


@dataclass
class _Handoff:
    points: list                    # (x, y, z) pm
    facets: list                    # each [outer, hole, ...] of point indices
    face_of_facet: list             # facet -> complex face index
    region_points: list             # [((x, y, z) metres, name or None)]
    h: object                       # float or {region: float}, metres
    max_points: int
    estimate: float                 # tetrahedra
    h_field: object = None          # the distance gradings as meshloom's h_field (metres), or None
    notes: tuple = ()               # I-MESH-GRADING-CAPPED diagnostics of the gradings
    estimate_is_lower_bound: bool = False       # the count stopped as certainly over the limit
    #: (tetrahedra without the grading to the conductor edges, the smallest size there in pm), or None
    conductor_edges: tuple | None = None


def _handoff(cx: Complex3D, comp: Component, mesh_opts: dict) -> _Handoff:
    # loops with every PLC point that lies on an edge put into the edge
    loops_of = [f.loops for f in cx.faces if _meshed(cx, f)]
    face_ids = [f.index for f in cx.faces if _meshed(cx, f)]
    allpts = sorted({p for loops in loops_of for lp in loops for p in lp})
    lines: dict = {}
    for p in allpts:
        for a in range(3):
            key = (a,) + tuple(p[b] for b in range(3) if b != a)
            lines.setdefault(key, []).append(p[a])
    for v in lines.values():
        v.sort()
    index = {p: i for i, p in enumerate(allpts)}
    facets = []
    for loops in loops_of:
        out = []
        for lp in loops:
            full = []
            n = len(lp)
            for i in range(n):
                p, q = lp[i], lp[(i + 1) % n]
                full.append(index[p])
                differ = [b for b in range(3) if p[b] != q[b]]
                if len(differ) != 1:
                    continue                  # a sloped edge: no point lies inside it (split at every 2D vertex)
                a = differ[0]
                key = (a,) + tuple(p[b] for b in range(3) if b != a)
                line = lines[key]
                lo, hi = sorted((p[a], q[a]))
                i0, i1 = bisect.bisect_right(line, lo), bisect.bisect_left(line, hi)
                between = line[i0:i1]
                if p[a] > q[a]:
                    between = between[::-1]
                for c in between:
                    r = list(p)
                    r[a] = c
                    full.append(index[tuple(r)])
            out.append(full)
        facets.append(out)
    region_points = _region_points(cx)
    h, estimate = _sizes(cx, comp, mesh_opts)
    from . import mesh3d_grading
    gradings = mesh3d_grading.resolve(cx, comp, mesh_opts.get("gradings") or [])
    lower_bound, plain, edge_notes = False, None, ()
    if mesh_opts.get("conductor_edges") is not None:        # em.driven3d: void regions are perfect conductors
        from . import conductor_edges
        _edges, to_edges, edge_notes = conductor_edges.of_complex(cx, comp, region_sizes(cx, comp, mesh_opts)[0],
                                                                  mesh_opts["conductor_edges"])
    else:
        to_edges = []
    if gradings or to_edges:            # no grading: no term, the estimate is unchanged
        sizes = h if isinstance(h, dict) else dict.fromkeys((c.region for c in cx.cells if not c.void), h)
        base, limit = estimate, mesh_opts["element_count_limit"]
        if to_edges:                    # the count without them, for the words of a refusal
            plain = base + TETRAHEDRA_PER_VOLUME * mesh3d_grading.excess(
                cx, sizes, gradings, max_cells=int(mesh3d_grading.QUADRATURE_CELLS_PER_LIMIT * limit))
        gradings = gradings + to_edges
        # the work of the count is bounded by the document's own limit: a cell limit, and a stop as
        # soon as a lower bound of the estimate is over the limit (mesh3d_grading.excess)
        added = mesh3d_grading.excess(
            cx, sizes, gradings, max_cells=int(mesh3d_grading.QUADRATURE_CELLS_PER_LIMIT * limit),
            certainly_over=(lambda value: base + TETRAHEDRA_PER_VOLUME * value > limit)
            if mesh3d_grading.EARLY_STOP else None)
        estimate = base + TETRAHEDRA_PER_VOLUME * added
        lower_bound = bool(getattr(added, "lower_bound", False))
    field = mesh3d_grading.size_function(gradings)
    return _Handoff(allpts, facets, face_ids, region_points, h, mesh_opts["element_count_limit"], estimate, field,
                    tuple(mesh3d_grading.notes(comp, gradings)) + edge_notes, lower_bound,
                    None if plain is None else (float(plain), min(g.asked_pm[0] for g in to_edges)))


def _meshed(cx: Complex3D, f: Face3D) -> bool:
    return any(not cx.cells[c].void for c in f.minus | f.plus)


def _region_points(cx: Complex3D) -> list:
    """One exact interior point per bounded component of the complex (cells joined where no face
    separates them), named by its region, or None for an enclosed void."""
    rc, L = cx._plan, cx.levels
    nslab = len(L) - 1
    cells = cx.cells
    at = {(c.fine, c.slab): c.index for c in cells}
    parent = list(range(len(cells)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def joined(i, j):
        a, b = cells[i], cells[j]
        return (a.void and b.void) or (not a.void and not b.void and a.region == b.region)

    touches = [False] * len(cells)            # a void cell on the domain boundary
    for k in rc.curves:
        for s in range(nslab):
            if k.left is None or k.right is None:
                inside = k.left if k.right is None else k.right
                touches[at[(inside, s)]] = True
                continue
            i, j = at[(k.left, s)], at[(k.right, s)]
            if joined(i, j):
                parent[find(i)] = find(j)
    for c in cells:
        if c.slab == 0 or c.slab == nslab - 1:
            touches[c.index] = True
        if c.slab + 1 < nslab:
            j = at[(c.fine, c.slab + 1)]
            if joined(c.index, j):
                parent[find(c.index)] = find(j)
    comps: dict = {}
    for c in cells:
        comps.setdefault(find(c.index), []).append(c.index)
    rects = _cell_rectangles(cx) if cx._rectilinear else None
    V = _plan_vertices(rc)
    out = []
    for root in sorted(comps, key=lambda r: min(comps[r])):
        members = comps[root]
        first = cells[min(members)]
        if first.void and any(touches[i] for i in members):
            continue                               # open to the outside: not a bounded component
        if rects is not None:
            (xa, xb, ya, yb) = rects[first.fine]
            x, y = _inside(xa, xb), _inside(ya, yb)
        else:
            x, y = _cell_point(_cell_loops(rc, V, first.fine))
        point = (x, y, _inside(L[first.slab], L[first.slab + 1]))
        out.append((point, None if first.void else first.region))
    return out


def _cell_point(loops: list):
    """A point (metre doubles) strictly inside a fine cell, also after rule H1 rounds its loops: the
    middle of the widest interval of the horizontal line half-way between two vertex heights."""
    ys = sorted({p[1] for lp in loops for p in lp})
    best = None
    for ya, yb in zip(ys, ys[1:]):
        y = Fraction(ya + yb) / 2
        xs = []
        for lp in loops:
            n = len(lp)
            for i in range(n):
                (x0, y0), (x1, y1) = lp[i], lp[(i + 1) % n]
                if (y0 > y) != (y1 > y):
                    xs.append(x0 + (y - y0) * Fraction(x1 - x0) / (y1 - y0))
        xs.sort()
        for xa, xb in zip(xs[::2], xs[1::2]):
            score = min(xb - xa, yb - ya)
            if score > 0 and (best is None or score > best[0]):
                best = (score, (xa + xb) / 2, y)
    if best is None:
        raise GeometryError("internal: a fine cell of the complex has no interior")
    x, y = _metres(best[1]), _metres(best[2])
    rounded = [[(Fraction(_metres(p[0])), Fraction(_metres(p[1]))) for p in lp] for lp in loops]
    if not _inside_loops(Fraction(x), Fraction(y), rounded):
        raise GeometryError(f"no double lies inside the cell at ({x!r}, {y!r}) m; the geometry is below the "
                            "resolution of doubles there")
    return x, y


def _inside(lo: int, hi: int) -> float:
    """A double strictly between the metre doubles of two pm values."""
    a, b = _metres(lo), _metres(hi)
    m = float((Fraction(a) + Fraction(b)) / 2)
    if not a < m < b:
        raise GeometryError(f"no double lies strictly between {a!r} m and {b!r} m; the geometry is below the "
                            "resolution of doubles there")
    return m


def _cell_rectangles(cx: Complex3D) -> list:
    """For every fine cell, one grid rectangle (x0, x1, y0, y1) in pm that lies inside it (``_grid_cells``)."""
    xs, ys = _grid_lines(cx)
    grid = _grid_cells(cx, xs, ys)
    out: list = [None] * len(cx._plan.cells)
    for i in range(len(xs) - 1):
        for j in range(len(ys) - 1):
            c = grid[i][j]
            if c is not None and out[c] is None:
                out[c] = (xs[i], xs[i + 1], ys[j], ys[j + 1])
    return out


def _grid_lines(cx: Complex3D):
    V = _plan_vertices(cx._plan)
    return sorted({v[0] for v in V}), sorted({v[1] for v in V})


def _is_selection(expr) -> bool:
    """Whether ``expr`` has the form of a selection: a name, or an object with exactly one selector
    key (the members of ``any`` likewise). What it selects is the selector's to say.

    Under ``any`` the members of a list or a tuple are judged; anything else (a string, an object,
    a set, a one-pass iterable, a number, null) has no form: ``any`` takes a list."""
    if isinstance(expr, str):
        return True
    if not isinstance(expr, dict) or len(expr) != 1:
        return False
    (key, value), = expr.items()
    if key == "any":
        return isinstance(value, (list, tuple)) and all(_is_selection(v) for v in value)
    return isinstance(key, str)


#: ``mesh.cylinder_rings``: meshloom's rings rotated by half a step (strictly Delaunay), or all at the same
#: directions so that every side triangle is parallel to the axis (``aligned_rings``; worse tetrahedra near
#: the side). Never chosen for the document: only what it writes.
CYLINDER_RINGS = ("staggered", "aligned")


#: a tetrahedron with less than this part of the cube of its longest edge has no volume but rounding (the next smallest of
#: 200 sampled components had 1e-4)
FLAT_RATIO = 1e-12


def without_flat(comp, raw: dict, h) -> dict:
    """``meshloom.generate3d``'s answer without the tetrahedra whose four nodes lie in one plane; the same object when there are none.

    meshloom moves only nodes inside a body to repair a sliver, so one whose nodes all lie on surfaces can stay, as between two
    equal cylinders. A solver refuses it, or solves with a stiffness of 1e14 beside it. It goes as in Studio's CAD meshes
    (``studio.cad_flat``): its neighbours are joined anew, a node may be added, no face changes. ``h``: the element size in m, or one per region."""
    import numpy as np
    nodes, cells = np.asarray(raw["nodes"], dtype=np.float64), np.asarray(raw["tetrahedra"], dtype=np.int64)

    def flat_cells():
        a, b, c = (nodes[cells[:, k]] - nodes[cells[:, 0]] for k in (1, 2, 3))
        six = (a[:, 0]*(b[:, 1]*c[:, 2] - b[:, 2]*c[:, 1]) - a[:, 1]*(b[:, 0]*c[:, 2] - b[:, 2]*c[:, 0])
               + a[:, 2]*(b[:, 0]*c[:, 1] - b[:, 1]*c[:, 0]))
        longest = np.max([np.einsum("ij,ij->i", e, e) for e in (a, b, c, b - a, c - a, c - b)], axis=0)
        return ~(six/6 >= FLAT_RATIO*longest**1.5)
    flat = flat_cells()
    if not flat.any():
        return raw
    from .studio import cad_flat

    def is_flat(points, _region):
        longest = max(sum((p - q)**2 for p, q in zip(points[i], points[j])) for i in range(4) for j in range(i))
        return not cad_flat.volume6(*points)/6 >= FLAT_RATIO*longest**1.5
    count, where = int(flat.sum()), nodes[cells[flat][0]].mean(axis=0)
    facets = [f for faces in raw["facet_faces"] for f in np.asarray(faces, dtype=np.int64).reshape(-1, 3).tolist()]
    found = cad_flat.remove(nodes.tolist(), cells.tolist(), np.asarray(raw["regions"]).tolist(), facets, is_flat)
    if found is not None:
        added = len(found[0]) - len(nodes)
        nodes, cells = np.asarray(found[0], dtype=np.float64), np.asarray(found[1], dtype=np.int64)
        if not flat_cells().any():
            return dict(raw, nodes=nodes, tetrahedra=cells, regions=np.asarray(found[2], dtype=np.int64),
                        node_source=np.concatenate([np.asarray(raw["node_source"], dtype=np.int64), np.full(added, -1)]))
    raise Mesh3DError(f"component {comp.name!r}: the mesh has {count} tetrahedra without volume that could not be removed, one near "
                      f"({', '.join(f'{v:.4g}' for v in where)}) m; no solver can use them. Another mesh.element_size, such as "
                      f"{0.8*(min(h.values()) if isinstance(h, dict) else h):.3g} m, usually avoids them", path="mesh.element_size")


def sliver_warnings(raw: dict, opts_or_rings) -> list:
    """``W-MESH-SLIVERS`` when cylinder sides were sampled with aligned rings and meshloom left tetrahedra
    whose smallest dihedral angle is below its 15 degree sliver bound (its ``slivers_left``). With the default
    rings nothing is reported: meshloom's count is the mesh report there."""
    from physmat.units import Diagnostic
    rings = opts_or_rings.get("cylinder_rings") if isinstance(opts_or_rings, dict) else opts_or_rings
    n = int((raw.get("stats") or {}).get("slivers_left", 0))
    if rings != "aligned" or n <= 0:
        return []
    total = len(raw["tetrahedra"])
    return [Diagnostic("W-MESH-SLIVERS", "mesh.cylinder_rings",
                       f"{n} of {total} tetrahedra have a smallest dihedral angle below 15 degrees (meshloom's count "
                       "of the slivers it could not remove). Cylinder sides sampled with aligned rings "
                       "(mesh.cylinder_rings) leave them, and the solution near them is less accurate. Another "
                       "mesh.element_size may avoid them; use the default rings when nothing translates along a "
                       "cylinder's axis")]


def _mesh_options(document: dict, comp: Component) -> dict:
    """``mesh.element_size``, ``mesh.element_count_limit``, ``mesh.controls`` and ``mesh.cylinder_rings``
    of a format 0.3 document, lengths in pm."""
    from . import matched_layer
    mesh = document.get("mesh") or {}
    if not isinstance(mesh, dict):
        raise GeometryError("mesh: expected an object", path="mesh", code="E-VALUE-FORM")
    if mesh.get("element_type") == "hexahedron":        # never meshed with tetrahedra instead
        raise GeometryError('mesh.element_type: "hexahedron" is meshed and solved by simcase.run only '
                            "(simcase.build_hexahedra3d gives the grid); this mesh is of tetrahedra",
                            path="mesh.element_type", code="E-CONTRACT")
    reader = _Reader(document)
    size = None
    if "element_size" in mesh:
        size = reader.element_size(mesh["element_size"], "mesh.element_size")
        if size <= 0:
            raise GeometryError("mesh.element_size: must be positive", path="mesh.element_size", code="E-DOMAIN")
    limit = mesh.get("element_count_limit", DEFAULT_ELEMENT_COUNT_LIMIT)
    if isinstance(limit, bool) or not isinstance(limit, int) or limit <= 0:
        raise GeometryError("mesh.element_count_limit: a positive integer", path="mesh.element_count_limit",
                            code="E-VALUE-FORM")
    rings = mesh.get("cylinder_rings", "staggered")
    if rings not in CYLINDER_RINGS:
        raise GeometryError(f"mesh.cylinder_rings: one of {', '.join(map(repr, CYLINDER_RINGS))}, got {written(rings)}",
                            path="mesh.cylinder_rings", code="E-VALUE-FORM")
    if rings == "aligned" and not any(f.type == "cylinder" for f in comp.features):
        raise GeometryError(f'mesh.cylinder_rings: "aligned" lays out the rings of cylinder sides, and component '
                            f"{comp.name!r} has no cylinder", path="mesh.cylinder_rings", code="E-CONTRACT")
    controls, gradings = [], []
    raw = mesh.get("controls") or []
    if not isinstance(raw, list):
        raise GeometryError("mesh.controls: expected a list", path="mesh.controls", code="E-VALUE-FORM")
    for i, entry in enumerate(raw):
        where = f"mesh.controls[{i}]"
        if not isinstance(entry, dict) or "select" not in entry:
            raise GeometryError(f"{where}: expected {{\"select\": ..., <one control>}}", path=where,
                                code="E-VALUE-FORM")
        if not _is_selection(entry["select"]):
            raise GeometryError(f"{where}.select: expected a region selection, a name or an object with one "
                                f"selector key such as {{\"feature\": id}}, got {written(entry['select'])}",
                                path=f"{where}.select", code="E-VALUE-FORM")
        if "circle_segment_count" in entry or "circle_segments" in entry:
            _refuse(f"mesh.controls: circle_segments on {entry['select']!r} is not taken for 3d surfaces yet; "
                    "use size", where)
        _keys(entry, {"select"}, {"element_size", "near", "far", "refinement_distance", "z_divisions"}, where)
        if "z_divisions" in entry:
            raise GeometryError(f"{where}.z_divisions: not taken for 3d components yet; use element_size",
                                path=f"{where}.z_divisions")
        given = sorted(set(entry) - {"select"})
        if set(given) & set(GRADING_KEYS):
            if set(given) != set(GRADING_KEYS):
                raise GeometryError(f"{where}: a distance grading needs near, far and refinement_distance "
                                    f"together, got {given}", path=where, code="E-CONTRACT")
            # the registry refuses a length that is not positive (E-DOMAIN), as for the 2D grading's slots
            lengths = {key: reader.element_size(entry[key], f"{where}.{key}",
                                                "refinement_distance" if key == "refinement_distance"
                                                else "element_size") for key in GRADING_KEYS}
            for key in GRADING_KEYS:                # positive for the registry, yet 0 on the engine's pm grid
                if lengths[key] <= 0:
                    raise GeometryError(f"{where}.{key}: {written(entry[key])} is below the engine's length "
                                        "resolution (1 pm)", path=f"{where}.{key}", code="E-DOMAIN")
            gradings.append({"select": entry["select"], "near": lengths["near"], "far": lengths["far"],
                             "distance": lengths["refinement_distance"], "path": where})
            continue
        if "element_size" not in entry:
            raise GeometryError(f"{where}: give element_size", path=where, code="E-KEY-MISSING")
        control = reader.element_size(entry["element_size"], f"{where}.element_size")
        if control <= 0:                            # a size of at most half a picometre has the count 0
            raise GeometryError(f"{where}.element_size: must be positive", path=f"{where}.element_size", code="E-DOMAIN")
        controls.append({"select": entry["select"], "size": control, "path": where})
    return {"size": size, "element_count_limit": limit, "controls": controls, "gradings": gradings,
            "cylinder_rings": rings, "conductor_edges": _conductor_edges(document, mesh, reader),
            "layer": matched_layer.sizes(comp, matched_layer.order_of(document)) if comp.matched_layer else {}}


def _conductor_edges(document: dict, mesh: dict, reader) -> dict | None:
    """``{"size": mesh.conductor_edge_size in pm or None, "open": port and absorbing names}`` of an
    ``em.driven3d`` document, whose void regions are perfect conductors; None for every other document."""
    from . import conductor_edges as ce
    if ce.entry_of(document) is None:
        return None
    size = None
    if "conductor_edge_size" in mesh:
        size = reader.element_size(mesh["conductor_edge_size"], ce.KEY)
        if size <= 0:
            raise GeometryError(f"{ce.KEY}: must be positive", path=ce.KEY, code="E-DOMAIN")
    return {"size": size, "open": ce.open_names(document)}


def region_sizes(cx: Complex3D, comp: Component, opts: dict) -> tuple[dict, dict]:
    """``({region: h pm}, {region: volume pm^3})`` of the meshed regions: a region takes the smallest
    size of its cells (a feature's or the background's ``element_size``, ``mesh.controls``, else
    ``mesh.element_size``)."""
    size_of = {}
    for c in cx.cells:
        size_of[c.index] = c.mesh_size if c.mesh_size is not None else opts["size"]
    for ctl in opts["controls"]:
        kind, chosen = cx.select(ctl["select"])
        if kind != "region":
            raise GeometryError(f"{ctl['path']}.element_size: a size on a boundary selection is not taken yet",
                                path=f"{ctl['path']}.element_size")
        if not chosen and not (isinstance(ctl["select"], str)
                               and comp.selections.get(ctl["select"], {}).get("optional", False)):
            raise GeometryError(f"{ctl['path']}: select {written(ctl['select'])} selects no region of component "
                                f"{comp.name!r}; an element_size needs a region to size", path=ctl["path"],
                                code="E-CONTRACT")
        if chosen and all(cx.cells[ci].void for ci in chosen):
            raise GeometryError(f"{ctl['path']}: select {written(ctl['select'])} is void, which is not meshed, so an "
                                "element_size there does nothing; to refine the mesh around it, give near, far and "
                                "refinement_distance", path=f"{ctl['path']}.element_size", code="E-CONTRACT")
        for ci in chosen:
            size_of[ci] = ctl["size"]
    for c in cx.cells:                      # a matched layer has its own number of elements through its thickness
        largest = opts.get("layer", {}).get(c.region)
        if largest is not None and size_of[c.index] is not None:
            size_of[c.index] = min(size_of[c.index], largest)
    region_h: dict = {}
    volume: dict = {}
    for c in cx.cells:
        if c.void:
            continue
        h = size_of[c.index]
        if h is None:
            raise GeometryError(f"component {comp.name!r}: region {c.region!r} has no element size; give "
                                "mesh.element_size", path="mesh.element_size", code="E-KEY-MISSING")
        region_h[c.region] = min(region_h.get(c.region, h), h)
        volume[c.region] = volume.get(c.region, 0) + c.volume
    return region_h, volume


def _sizes(cx: Complex3D, comp: Component, opts: dict):
    """meshloom's ``h`` (metres: one number, or one per region) and the estimate
    T = 6.3 (sum(V_r / h_r^3) + ``_thin_excess`` + the transition terms): 6.3 integral(dV / s^3),
    s = min(h, 1.2 lfs), plus the graded layer beside a finer region (``transition_measures``)."""
    region_h, volume = region_sizes(cx, comp, opts)
    estimate = TETRAHEDRA_PER_VOLUME * (sum(float(Fraction(volume[r], region_h[r] ** 3)) for r in volume)
                                        + _thin_excess(cx, region_h))
    faces, edges = transition_measures(cx, region_h)
    if faces or edges:                  # one size everywhere: no term, the estimate is unchanged
        estimate += TETRAHEDRA_PER_VOLUME * (TRANSITION_FACE * faces + TRANSITION_EDGE * edges)
    hs = {r: _metres(h) for r, h in region_h.items()}
    if len(set(hs.values())) == 1:
        return next(iter(hs.values())), estimate
    return hs, estimate


def transition_measures(cx: Complex3D, region_h: dict) -> tuple[float, float]:
    """The two sums of the estimate's transition terms, ``(sum_F A_F (1/h_f^2 - 1/h_c^2),
    sum_e L_e (1/h_f - 1/h_c,e))``, dimensionless (pm over pm).

    meshloom triangulates a face shared by a fine region (h_f) and a coarser one (h_c) at the fine size
    and grades the coarse side back up from it; ``sum V_r / h_r^3`` does not count that layer. F runs
    over the meshed faces between two meshed regions of different size, h_f the smaller. e runs over
    the edges where two non-coplanar such faces of the same fine region meet (their common length), and
    h_c,e is the smaller of their two coarse sizes. A face on the domain boundary or against void never
    counts, so with one size everywhere both sums are 0."""
    faces = Fraction(0)
    runs: dict = {}                          # (fine region, line) -> [(face axis, h_c, lo, hi)]
    for f in cx.faces:
        if f.exterior or not f.minus or not f.plus:
            continue
        a = cx.cells[next(iter(f.minus))]
        b = cx.cells[next(iter(f.plus))]
        if a.void or b.void:
            continue
        ha, hb = region_h[a.region], region_h[b.region]
        if ha == hb:
            continue
        fine, h_f, h_c = (a.region, ha, hb) if ha < hb else (b.region, hb, ha)
        faces += Fraction(f.area) * (Fraction(1, h_f ** 2) - Fraction(1, h_c ** 2))
        for loop in f.loops:
            for p, q in zip(loop, loop[1:] + loop[:1]):
                d = next(i for i in range(3) if p[i] != q[i])
                line = (d,) + tuple(p[i] for i in range(3) if i != d)
                lo, hi = sorted((p[d], q[d]))
                runs.setdefault((fine, line), []).append((f.axis, h_c, lo, hi))
    edges = Fraction(0)
    for (fine, _line), segments in runs.items():
        h_f = region_h[fine]
        for i, (ax1, hc1, lo1, hi1) in enumerate(segments):
            for ax2, hc2, lo2, hi2 in segments[i + 1:]:
                if ax1 == ax2:
                    continue
                overlap = min(hi1, hi2) - max(lo1, lo2)
                if overlap > 0:
                    edges += overlap * (Fraction(1, h_f) - Fraction(1, min(hc1, hc2)))
    return float(faces), float(edges)


def _thin_excess(cx: Complex3D, region_h: dict) -> float:
    """What thin features add to sum(V / h^3): the integral of 1 / s^3 - 1 / h^3 over the meshed
    volume, s = min(h, LFS_SIZE_FACTOR * lfs), added up over the three axes.

    meshloom takes one size per region, but its refinement (encroachment and the radius-edge
    bound) makes tetrahedra as small as the local feature size near faces closer than h, graded
    back to h away from them. The component is cut on the grid of every x, y plane and z level
    (every feature is a box or a slab, so each grid block lies in one cell). Along each grid line
    through a block, the meshed crossings are the block faces whose two sides differ in region
    with one side meshed (``_Builder._exists``), the domain's bounds included, up to the first void or
    outside block (refinement does not reach across void); lfs(u) there is the
    distance to the second-nearest crossing: between t/2 and t inside a gap of width t, d + t at
    a distance d outside it, which grades the size. Each axis counts its own lines and the three
    are added, which counts high where two axes are thin at once; the grading around a small
    feature is seen only along the lines through it. Faces closer than ``LFS_FLOOR`` of the domain
    diagonal count as one: a sliver that thin may make meshloom not return (a meshloom backlog
    item), which no count describes; Studio's job is cancellable there."""
    total = 0.0
    for _a, _ib, _ic, area, pos, m, e, line, cross in _grid_runs(cx):
        for q in range(m, e):
            total += area * _line_excess(cross, pos[q], pos[q + 1], float(region_h[line[q]]))
    return total


def _grid_runs(cx: Complex3D):
    """The runs of meshed grid blocks along every grid line, in the order ``_thin_excess`` adds them:
    ``(axis, ib, ic, area, pos, m, e, line, cross)`` with ``pos`` the grid coordinates along the
    axis (pm), ``line[q]`` the region of block q (None: void or outside), the run the blocks
    m <= q < e, ``area`` the line's cross-section (pm^2, a float) and ``cross`` the run's sorted
    meshed crossings (its two ends and every change of region, less those closer than the floor)."""
    xs, ys = _grid_lines(cx)
    grid = _grid_cells(cx, xs, ys)
    zs = cx.levels
    cell_at = {(c.fine, c.slab): c for c in cx.cells}
    nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
    key = {}                                       # block -> region of a meshed block, or None
    for i in range(nx):
        for j in range(ny):
            fine = grid[i][j]
            for k in range(nz):
                c = None if fine is None else cell_at.get((fine, k))
                key[(i, j, k)] = None if c is None or c.void else c.region
    coords = (xs, ys, zs)
    dom = cx.domain
    floor = LFS_FLOOR * math.sqrt(sum((dom[f"{a}max"] - dom[f"{a}min"]) ** 2 for a in "xyz"))
    for a in range(3):
        b, c = [d for d in range(3) if d != a]
        n = (nx, ny, nz)
        for ib in range(n[b]):
            for ic in range(n[c]):
                def at(m):
                    idx = [0, 0, 0]
                    idx[a], idx[b], idx[c] = m, ib, ic
                    return key[tuple(idx)]
                line = [at(m) for m in range(n[a])]
                if all(r is None for r in line):
                    continue
                pos = coords[a]
                area = float(coords[b][ib + 1] - coords[b][ib]) * float(coords[c][ic + 1] - coords[c][ic])
                m = 0
                while m < n[a]:                    # each run of meshed blocks: refinement does not cross void
                    if line[m] is None:
                        m += 1
                        continue
                    e = m
                    while e < n[a] and line[e] is not None:
                        e += 1
                    cross = [pos[m]]
                    for q in [q for q in range(m + 1, e) if line[q - 1] != line[q]] + [e]:
                        if pos[q] - cross[-1] >= floor:   # a sliver below the floor is not counted
                            cross.append(pos[q])
                    yield a, ib, ic, area, pos, m, e, line, cross
                    m = e


def _line_excess(cross: list, lo: int, hi: int, h: float) -> float:
    """The integral over [lo, hi] of 1 / s(u)^3 - 1 / h^3, s = min(h, LFS_SIZE_FACTOR * lfs(u)) and
    lfs(u) the distance to the second-nearest of the sorted crossings (none lies inside (lo, hi))."""
    k = LFS_SIZE_FACTOR
    i = bisect.bisect_right(cross, lo)
    below = [float(x) for x in cross[max(0, i - 2):i]][::-1]            # nearest first
    j = bisect.bisect_left(cross, hi)
    above = [float(x) for x in cross[j:j + 2]]
    lo, hi = float(lo), float(hi)
    # lfs is the second smallest of the linear distances u - below, above - u: piecewise linear with
    # breaks where two of them meet; split there and where k lfs = h, and integrate each linear piece
    lines = [(1.0, -x) for x in below] + [(-1.0, x) for x in above]     # distance = slope u + offset
    if len(lines) < 2:
        return 0.0
    breaks = {lo, hi}
    for p in range(len(lines)):
        for q in range(p + 1, len(lines)):
            (s1, o1), (s2, o2) = lines[p], lines[q]
            if s1 != s2:
                u = (o2 - o1) / (s1 - s2)
                if lo < u < hi:
                    breaks.add(u)
    pts = sorted(breaks)

    def lfs_piece(u0, u1):
        mid = 0.5 * (u0 + u1)
        vals = sorted((s * mid + o, s, o) for s, o in lines)
        return vals[1][1], vals[1][2]

    out = 0.0
    for u0, u1 in zip(pts, pts[1:]):
        if u1 <= u0:
            continue
        sl, off = lfs_piece(u0, u1)
        g0, g1 = sl * u0 + off, sl * u1 + off
        cut = h / k                                # s < h where lfs < cut
        if g0 >= cut and g1 >= cut:
            continue
        if sl == 0.0:
            out += (u1 - u0) * (1.0 / (k * g0) ** 3 - 1.0 / h ** 3)
            continue
        # the sub-interval where g < cut
        uc = (cut - off) / sl
        a0, a1 = (u0, min(u1, uc)) if sl > 0 else (max(u0, uc), u1)
        if a1 <= a0:
            continue
        ga, gb = sl * a0 + off, sl * a1 + off
        out += (1.0 / ga ** 2 - 1.0 / gb ** 2) / (2.0 * sl * k ** 3) - (a1 - a0) / h ** 3
    return out


# ----------------------------------------------------------------------------- the mesh

@dataclass
class Mesh3DResult:
    """``build_mesh3d``'s result.

    ``mesh`` is the shared ``galerkin.Mesh3D`` in metres: ``tagged_faces`` by default tag
    (``x0``-``z1``, ``void``) or ``boundary_tags`` tag, ``interfaces`` by sorted region-name pair
    (wound from the first to the second), and ``mesh.provenance_faces``. ``provenance_faces`` maps
    each provenance name to the (F, 3) mesh faces of every complex face that carries it, exterior
    and interior. ``selections`` maps each named selection to ``("region", tetrahedron indices)``
    or ``("boundary", (F, 3) faces)``, and ``selection_nodes`` to its node indices. ``facet_faces``
    gives the mesh faces of every hand-off facet, ``face_of_facet`` its complex face. ``diagnostics``
    holds ``I-MESH-ESTIMATE``: the estimated tetrahedra and the estimated meshing time (``mesh3d_estimate.mesh_seconds``)."""

    mesh: object
    complex: Complex3D
    provenance_faces: dict
    selections: dict
    selection_nodes: dict
    facet_faces: list
    face_of_facet: list
    estimate: float
    handoff: object = field(repr=False, default=None)
    raw: dict = field(repr=False, default=None)
    diagnostics: list = field(default_factory=list)


def build_mesh3d(document, component: str | None = None) -> Mesh3DResult:
    """Mesh a ``3d`` component of boxes and slab layers through meshloom (stage 5; experimental).

    ``document`` is a format 0.3 document (a dict, or a ``simcase.Document``) with a version 1
    geometry block and an optional ``mesh`` block: ``element_size`` (the size of regions that give
    none), ``element_count_limit`` (default 600000; checked against the estimate
    T = 6.3 integral(dV / s^3), s = min(h_r, 1.2 lfs), before meshing (``_thin_excess``: thin layers
    and gaps mesh finer than h), and divided by 3 into meshloom's point cap (``point_cap``), as
    meshloom counts points) and
    ``controls`` (``element_size`` on a region selection)."""
    return _build(document, component, through_meshloom=False)


def _build(document, component=None, *, through_meshloom: bool = False) -> Mesh3DResult:
    """``build_mesh3d``; ``through_meshloom`` (tests only) sends a lone slab ``layers`` feature through
    meshloom instead of refusing it for the extrude route."""
    cx, comp, ho, info = _prepare(document, component, through_meshloom=through_meshloom)
    need_meshloom(comp, document)
    if cx is None:                                  # cylinders and spheres in a meshloom builder shape
        from . import geometry_builders3d as builders
        return builders.mesh(comp, ho, info)
    if getattr(cx, "curved", False):                # general cylinders and spheres (slice 5)
        from . import geometry_curved3d as curved
        return curved.mesh(cx, comp, ho, info)
    result = _mesh(cx, comp, ho)
    check_element_count(comp, len(result.mesh.tets), ho)
    result.diagnostics.append(info)
    result.diagnostics.extend(ho.notes)                                               # I-MESH-GRADING-CAPPED
    from . import mesh3d_thin
    result.diagnostics.extend(mesh3d_thin.meshloom_route(cx, comp, result.mesh))      # I-THIN-LAYER
    return result


def point_cap(limit: int) -> int:
    """meshloom's ``max_points`` for ``mesh.element_count_limit`` = ``limit`` tetrahedra:
    ceil(limit / ``TETRAHEDRA_PER_POINT_FLOOR``)."""
    return -(-int(limit) // TETRAHEDRA_PER_POINT_FLOOR)


def point_cap_note(text: str, limit: int) -> str:
    """The sentence a meshloom message about its point cap gets: where the cap comes from."""
    if "(max_points)" not in text:
        return ""
    return (f"; the cap is mesh.element_count_limit ({limit} tetrahedra) / {TETRAHEDRA_PER_POINT_FLOOR} = "
            f"{point_cap(limit)} points, as a mesh of more than 1,000 tetrahedra has "
            f"{TETRAHEDRA_PER_POINT_FLOOR} or more tetrahedra per point")


def check_element_count(comp: Component, count: int, ho) -> None:
    """``E-MESH-COUNT`` when meshloom built more tetrahedra than ``mesh.element_count_limit``.

    The limit is checked against the estimate before meshing, and meshloom's point cap is derived from
    it (``point_cap``); an estimate that under-counts would otherwise let a larger mesh through.
    ``ho.max_points`` is the limit, in tetrahedra, on every route. A count equal to the limit is taken."""
    if count > ho.max_points:
        raise GeometryError(f"component {comp.name!r}: the mesh has {count} tetrahedra, over the limit of "
                            f"{ho.max_points} (mesh.element_count_limit); the estimate was about {ho.estimate:.0f}. "
                            "Make the element sizes larger or raise mesh.element_count_limit",
                            path="mesh.element_count_limit", code="E-MESH-COUNT")


def _strip_edges(f: Face3D):
    for lp in f.loops:
        q = [tuple(p[a] for a in range(3) if a != f.axis) for p in lp]
        for i in range(len(q)):
            yield q[i], q[(i + 1) % len(q)]


def _share_segment(f: Face3D, g: Face3D) -> bool:
    """Two coplanar faces share a piece of boundary of positive length (exact)."""
    for a, b in _strip_edges(f):
        ux, uy = b[0] - a[0], b[1] - a[1]
        L2 = ux * ux + uy * uy
        for c, d in _strip_edges(g):
            if ux * (c[1] - a[1]) - uy * (c[0] - a[0]) or ux * (d[1] - a[1]) - uy * (d[0] - a[0]):
                continue
            t0 = Fraction((c[0] - a[0]) * ux + (c[1] - a[1]) * uy, L2)
            t1 = Fraction((d[0] - a[0]) * ux + (d[1] - a[1]) * uy, L2)
            if min(max(t0, t1), 1) - max(min(t0, t1), 0) > 0:
                return True
    return False


def _covered_strips(cx: Complex3D) -> list:
    """The covered face strips of a complex: ``(strip, width, neighbours)``. A strip is a meshed
    axis-aligned face with a coplanar meshed neighbour sharing boundary with it that has the same
    regions on each side, the same exterior flag and tag and another provenance, the strip being the
    narrower of the two (width 2 area / perimeter, as ``_check_small_pieces``): without the
    provenance the two would be one face."""
    def sides(f):
        reg = lambda cells: frozenset((cx.cells[c].region, cx.cells[c].void) for c in cells)
        return reg(f.minus), reg(f.plus), f.exterior, f.tag

    def width(f):
        return 2 * float(f.area) / sum(math.dist(a, b) for a, b in _strip_edges(f))

    planes: dict = {}
    for f in cx.faces:
        if f.axis in (0, 1, 2) and _meshed(cx, f):
            planes.setdefault((f.axis, f.coord), []).append(f)
    out: dict = {}
    for fs in planes.values():
        for i, f in enumerate(fs):
            for g in fs[i + 1:]:
                if f.provenance == g.provenance or sides(f) != sides(g) or not _share_segment(f, g):
                    continue
                wf, wg = width(f), width(g)
                strip, other, w = (f, g, wf) if wf < wg else (g, f, wg)
                out.setdefault(strip.index, (strip, w, []))[2].append(other)
    return list(out.values())


def _check_covered_strips(cx: Complex3D, comp: Component, limit: int) -> None:
    """``E-MESH-ESTIMATE`` before meshloom when the covered face strips alone cost more tetrahedra
    than ``limit``: ``COVERED_STRIP_TETRAHEDRA`` per (area / width^2) of each strip."""
    found = _covered_strips(cx)
    cost = COVERED_STRIP_TETRAHEDRA * sum(float(s.area) / w ** 2 for s, w, _ in found)
    if not found or cost <= limit:
        return
    fid = lambda n: n.split(".", 1)[0]
    covered, owners, names = set(), set(), set()
    for s, _, others in found:
        names |= s.provenance
        for o in others:
            covered |= {fid(n) for n in s.provenance - o.provenance}
            owners |= {fid(n) for n in o.provenance}
    index = {f.id: i for i, f in enumerate(comp.features)}
    owners = sorted((owners - covered) & set(index), key=index.get) or sorted(owners & set(index), key=index.get)
    covered = sorted(covered & set(index), key=index.get)
    unit = comp.length_unit
    w = min(w for _, w, _ in found)
    length = sum(float(s.area) / w_ for s, w_, _ in found)
    quote = lambda ids: ", ".join(repr(i) for i in ids)
    error = GeometryError(
        f"component {comp.name!r}: {len(found)} face strips about {comp.to_unit(w):.2g} {unit} wide, "
        f"{comp.to_unit(length):.4g} {unit} long in all, where feature {quote(covered)} ends inside a face of "
        f"feature {quote(owners)} ({', '.join(sorted(n for n in names if fid(n) != 'domain'))}); meshing them "
        f"takes about {cost:.0f} tetrahedra ({COVERED_STRIP_TETRAHEDRA} per length / width), over the limit of "
        f"{limit} (mesh.element_count_limit). Let the faces meet without a strip: align them, or overlap by more",
        path=_feature_path(comp, index[owners[-1]]) if owners else f"geometry.components.{comp.name}",
        code="E-MESH-ESTIMATE")
    # as the estimate's refusal: the number of the message, not a lower bound; and that it is the strips',
    # which no element size changes (Studio gives no size advice for it)
    error.tetrahedra, error.lower_bound, error.covered_strips = int(f"{cost:.0f}"), False, len(found)
    raise error


def _prepare(document, component=None, *, through_meshloom: bool = False):
    """Everything ``build_mesh3d`` does before meshloom: the complex, its checks and the hand-off.
    Returns ``(complex, component, hand-off, I-MESH-ESTIMATE diagnostic)``. For cylinders and spheres
    in a meshloom builder shape the complex is None and the hand-off is the builder's
    (``geometry_builders3d.Handoff``); the estimate and the limit refusal come before any meshing."""
    data = getattr(document, "data", document)
    model = parse(data)
    comp = _pick(model, component)
    opts = _mesh_options(data, comp)
    from . import geometry_builders3d as builders
    if comp.dimension == "3d" and builders.has_curved(comp):
        if builders.builder_shape(comp) is None:      # general cylinders and spheres (slice 5)
            from . import geometry_curved3d as curved
            cx, ho, info = curved.prepare(comp, opts)
            return cx, comp, ho, info
        ho, info = builders.prepare(data, comp, opts)
        return None, comp, ho, info
    # the test-only hook also takes a lone stack of footprint layers through meshloom (slice 5b, E-L);
    # display_complex3d keeps refusing it
    cx = _evaluate(comp, through_meshloom=through_meshloom, lone_footprint=through_meshloom)
    if all(c.void for c in cx.cells):
        raise GeometryError(f"component {comp.name!r} has nothing to mesh: every cell is void (material null)",
                            path=f"geometry.components.{comp.name}")
    _check_rounding(cx, comp)
    _check_small_pieces(cx, comp)
    ho = _handoff(cx, comp, opts)
    from physmat.units import Diagnostic
    from .mesh3d_estimate import mesh_seconds_text
    info = Diagnostic("I-MESH-ESTIMATE", f"geometry.components.{comp.name}",
                      f"about {ho.estimate:.0f} tetrahedra from the element sizes "
                      f"(T = 6.3 sum(V/s^3), s the element size, smaller in thin layers and gaps); meshing takes "
                      + mesh_seconds_text(ho.estimate))
    if ho.estimate > opts["element_count_limit"]:
        # a count that stopped as certainly over the limit holds a lower bound: "at least", never "about"
        about, stopped = (("at least", "; the count stopped once it was certainly over the limit")
                          if ho.estimate_is_lower_bound else ("about", ""))
        error = GeometryError(f"component {comp.name!r}: {about} {ho.estimate:.0f} tetrahedra from the element sizes "
                              f"(T = 6.3 sum(V/s^3), s the element size, smaller in thin layers and gaps{stopped}); "
                              f"the limit is {opts['element_count_limit']} "
                              "(mesh.element_count_limit)" + _layer_words(data, comp, opts) + _edges_words(comp, ho) + _fewer_cells(comp, document), path="mesh.element_count_limit", code="E-MESH-ESTIMATE")
        # for callers that show their own words: the number of the message, and whether it is a lower bound
        error.tetrahedra, error.lower_bound = int(f"{ho.estimate:.0f}"), ho.estimate_is_lower_bound
        raise error
    _check_covered_strips(cx, comp, opts["element_count_limit"])
    return cx, comp, ho, info


def _layer_words(data: dict, comp: Component, opts: dict) -> str:
    """What a matched layer adds to a refused count; "" without one."""
    if not comp.matched_layer:
        return ""
    from . import matched_layer
    words = matched_layer.thin_words(comp, matched_layer.order_of(data), opts["size"])
    return "." + words if words else ""


def _edges_words(comp: Component, ho: _Handoff) -> str:
    """What the grading to the conductor edges adds to a refused count, and what to change; "" without one."""
    if ho.conductor_edges is None:
        return ""
    from .conductor_edges import length
    plain, near = ho.conductor_edges
    return (f". The mesh is graded to {length(comp, near)} at the sharp conductor edges; without that it is about "
            f"{plain:.0f} tetrahedra. Use a larger mesh.conductor_edge_size or a larger mesh.element_size")


def _mesh(cx: Complex3D, comp: Component, ho: _Handoff) -> Mesh3DResult:
    import numpy as np
    import meshloom
    from galerkin.mesh3d import Mesh3D

    points = np.array([[_metres(c) for c in p] for p in ho.points], dtype=np.float64)
    tags = [f"f{i}" for i in range(len(ho.facets))]
    try:
        graded = {} if ho.h_field is None else {"h_field": ho.h_field}
        raw = meshloom.generate3d(points, ho.facets, h=ho.h, region_points=ho.region_points, facet_tags=tags,
                                  max_points=point_cap(ho.max_points), **graded)
    except (meshloom.KernelUnavailable,) as exc:
        raise Mesh3DError(f"component {comp.name!r}: {exc}", cause=exc) from exc
    except ValueError as exc:
        raise _meshloom_error(cx, comp, ho, points, exc) from exc
    raw = without_flat(comp, raw, ho.h)
    names = list(raw["region_names"])
    regions = np.asarray(raw["regions"], dtype=np.int64)
    tets = np.asarray(raw["tetrahedra"], dtype=np.int64)
    nodes = np.asarray(raw["nodes"], dtype=np.float64)
    facet_faces = [np.zeros((0, 3), dtype=np.int64) for _ in ho.facets]
    for t, faces in raw["boundary_faces"].items():
        facet_faces[int(t[1:])] = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
    interfaces = {}
    plane_facets: dict = {}
    polygons: dict = {}                         # of the facets asked so far: their loops in metres, exact
    for fi, face_index in enumerate(ho.face_of_facet):
        f = cx.faces[face_index]
        key = (SLOPED, None) if f.axis == SLOPED else (f.axis, _metres(f.coord))
        plane_facets.setdefault(key, []).append(fi)
    interior: dict = {fi: [] for fi in range(len(ho.facets))}
    for (ia, ib), faces in raw["interfaces"].items():
        faces = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
        na, nb = names[ia], names[ib]
        key = tuple(sorted((na, nb)))
        interfaces[key] = faces if key == (na, nb) else faces[:, [0, 2, 1]]
        for face in faces:
            fi = _facet_of(cx, ho, plane_facets, polygons, nodes[face])
            interior[fi].append(face)
    for fi, faces in interior.items():
        if faces:
            facet_faces[fi] = np.concatenate([facet_faces[fi], np.array(faces, dtype=np.int64).reshape(-1, 3)])
    tagged: dict = {}
    for t, faces in raw["boundary_faces"].items():
        f = cx.faces[ho.face_of_facet[int(t[1:])]]
        tagged.setdefault(f.tag, []).append(np.asarray(faces, dtype=np.int64).reshape(-1, 3))
    tagged = {t: np.concatenate(v) for t, v in sorted(tagged.items())}
    provenance: dict = {}
    for fi, face_index in enumerate(ho.face_of_facet):
        for name in cx.faces[face_index].provenance:
            provenance.setdefault(name, []).append(facet_faces[fi])
    provenance = {n: np.concatenate(v) for n, v in sorted(provenance.items())}
    mesh = Mesh3D(nodes, tets, regions=regions, region_names=names, tagged_faces=tagged, interfaces=interfaces)
    mesh.provenance_faces = provenance
    selections, selection_nodes = _mesh_selections(cx, ho, mesh, facet_faces)
    return Mesh3DResult(mesh, cx, provenance, selections, selection_nodes, facet_faces, list(ho.face_of_facet),
                        ho.estimate, ho, raw)


def _facet_of(cx: Complex3D, ho: _Handoff, plane_facets: dict, polygons: dict, xyz) -> int:
    """The facet an interior mesh face lies in: the facet of its axis-aligned plane (exact equality of
    the doubles) whose polygon holds the face's centroid (exact)."""
    for a in range(3):
        if xyz[0][a] == xyz[1][a] == xyz[2][a]:
            cands = plane_facets.get((a, float(xyz[0][a])), [])
            if len(cands) == 1:
                return cands[0]
            cen = [sum(Fraction(float(xyz[i][b])) for i in range(3)) / 3 for b in range(3)]
            u, v = [b for b in range(3) if b != a]
            for fi in cands:
                if fi not in polygons:
                    polygons[fi] = [[(Fraction(_metres(p[u])), Fraction(_metres(p[v]))) for p in lp]
                                    for lp in cx.faces[ho.face_of_facet[fi]].loops]
                if _inside_loops(cen[u], cen[v], polygons[fi]):
                    return fi
    # a sloped facet: the vertical quad whose base segment (rounded) is nearest the face's centroid
    cen = [sum(float(xyz[i][b]) for i in range(3)) / 3 for b in range(3)]
    best = None
    for fi in plane_facets.get((SLOPED, None), []):
        (xa, ya, za), (xb, yb, _), (_, _, zb), _ = cx.faces[ho.face_of_facet[fi]].loops[0]
        ax, ay, bx, by = _metres(xa), _metres(ya), _metres(xb), _metres(yb)
        z0, z1 = sorted((_metres(za), _metres(zb)))
        dx, dy = bx - ax, by - ay
        L2 = dx * dx + dy * dy
        t = ((cen[0] - ax) * dx + (cen[1] - ay) * dy) / L2
        if not (-1e-9 <= t <= 1 + 1e-9 and z0 <= cen[2] <= z1):
            continue
        dist = abs((cen[0] - ax) * dy - (cen[1] - ay) * dx) / math.sqrt(L2)
        if best is None or dist < best[0]:
            best = (dist, fi, math.sqrt(L2))
    if best is not None and best[0] <= 1e-9 * best[2]:
        return best[1]
    raise GeometryError("internal: an interface face of the mesh lies in no hand-off facet")


def _inside_loops(x, y, loops) -> bool:
    inside = False
    for lp in loops:
        n = len(lp)
        for i in range(n):
            (x0, y0), (x1, y1) = lp[i], lp[(i + 1) % n]
            if (y0 > y) != (y1 > y) and x < x0 + (y - y0) * (x1 - x0) / (y1 - y0):
                inside = not inside
    return inside


def _mesh_selections(cx: Complex3D, ho: _Handoff, mesh, facet_faces):
    import numpy as np
    facets_of_face: dict = {}
    for fi, face_index in enumerate(ho.face_of_facet):
        facets_of_face.setdefault(face_index, []).append(fi)
    sel, nodes = {}, {}
    cell_of_tet = None
    for name, (kind, chosen) in cx.selections.items():
        if kind == "boundary":
            parts = [facet_faces[fi] for i in sorted(chosen) for fi in facets_of_face.get(i, [])]
            faces = np.concatenate(parts) if parts else np.zeros((0, 3), dtype=np.int64)
            sel[name] = ("boundary", faces)
            nodes[name] = np.unique(faces)
        else:
            if cell_of_tet is None:
                cell_of_tet = _locate_tets(cx, mesh)
            tets = np.flatnonzero(np.isin(cell_of_tet, sorted(chosen)))
            sel[name] = ("region", tets)
            nodes[name] = np.unique(mesh.tets[tets])
    return sel, nodes


def _locate_tets(cx: Complex3D, mesh):
    """The complex cell of every tetrahedron, from its centroid: slab by the rounded levels, fine
    cell by the grid of rounded vertex coordinates."""
    import numpy as np
    if not cx._rectilinear:
        return _locate_tets_in_cells(cx, mesh)
    xs, ys = _grid_lines(cx)
    grid = _grid_cells(cx, xs, ys)
    cen = mesh.nodes[mesh.tets].mean(axis=1)
    xi = np.searchsorted([_metres(x) for x in xs], cen[:, 0]) - 1
    yi = np.searchsorted([_metres(y) for y in ys], cen[:, 1]) - 1
    zi = np.searchsorted([_metres(z) for z in cx.levels], cen[:, 2]) - 1
    at = {(c.fine, c.slab): c.index for c in cx.cells}
    return np.array([at[(grid[i][j], s)] for i, j, s in zip(xi.tolist(), yi.tolist(), zi.tolist())],
                    dtype=np.int64)


def _locate_tets_in_cells(cx: Complex3D, mesh):
    """``_locate_tets`` for footprints with sloped curves: the fine cell of each centroid by an
    even-odd test against every fine cell's rounded loops."""
    import numpy as np
    rc = cx._plan
    V = _plan_vertices(rc)
    cen = mesh.nodes[mesh.tets].mean(axis=1)
    fine = np.full(len(cen), -1, dtype=np.int64)
    X, Y = cen[:, 0], cen[:, 1]
    for c in rc.cells:
        inside = np.zeros(len(cen), dtype=bool)
        for lp in _cell_loops(rc, V, c.index):
            pts = [(_metres(p[0]), _metres(p[1])) for p in lp]
            for (x0, y0), (x1, y1) in zip(pts, pts[1:] + pts[:1]):
                if y0 == y1:
                    continue
                crosses = (y0 > Y) != (y1 > Y)
                inside ^= crosses & (X < x0 + (Y - y0) * (x1 - x0) / (y1 - y0))
        fine[inside & (fine < 0)] = c.index
    if (fine < 0).any():
        raise GeometryError("internal: a tetrahedron's centroid lies in no fine cell")
    zi = np.searchsorted([_metres(z) for z in cx.levels], cen[:, 2]) - 1
    at = {(c.fine, c.slab): c.index for c in cx.cells}
    return np.array([at[(f, s)] for f, s in zip(fine.tolist(), zi.tolist())], dtype=np.int64)


def _grid_cells(cx: Complex3D, xs, ys) -> list:
    """The fine cell of every grid rectangle between consecutive vertex x and y values (None outside
    the domain). Walking up each column from below, a rectangle belongs to the cell below it unless
    a fine curve separates them; then it belongs to that curve's upper side."""
    rc = cx._plan
    V = _plan_vertices(rc)
    cover: dict = {}
    for k in rc.curves:
        (xa, ya), (xb, yb) = V[k.a], V[k.b]
        if ya != yb:
            continue
        above = k.left if xa < xb else k.right
        lo, hi = sorted((xa, xb))
        for i in range(bisect.bisect_left(xs, lo), bisect.bisect_left(xs, hi)):
            cover[(i, ya)] = above
    grid = []
    for i in range(len(xs) - 1):
        col, cell = [], None
        for j in range(len(ys) - 1):
            if (i, ys[j]) in cover:
                cell = cover[(i, ys[j])]
            col.append(cell)
        grid.append(col)
    return grid


_FACET_RE = re.compile(r"facets? (\d+)")
_POINTS_RE = re.compile(r"points (\d+) and (\d+)")
_COORD_RE = re.compile(r"\[\s*([-+0-9.eE]+),\s*([-+0-9.eE]+),\s*([-+0-9.eE]+)\s*\]")


def _meshloom_error(cx: Complex3D, comp: Component, ho: _Handoff, points, exc) -> Mesh3DError:
    """A meshloom error, re-reported with the features of the facets involved (facet -> provenance)."""
    text = str(exc)
    facets: set = set()
    witness = getattr(exc, "witness", None)
    if isinstance(witness, dict):
        for key in ("facet", "facets"):
            v = witness.get(key)
            if isinstance(v, int):
                facets.add(v)
            elif isinstance(v, (list, tuple)):
                facets.update(int(x) for x in v if isinstance(x, int))
    facets.update(int(m) for m in _FACET_RE.findall(text))
    vertices = {int(v) for m in _POINTS_RE.findall(text) for v in m if int(v) < len(ho.points)}
    if vertices:
        facets.update(fi for fi, f in enumerate(ho.facets) if vertices & {v for lp in f for v in lp})
    for m in _COORD_RE.findall(text):
        p = [float(c) for c in m]
        for fi, f in enumerate(ho.facets):
            box = points[[v for lp in f for v in lp]]
            span = float((box.max(axis=0) - box.min(axis=0)).max()) or 1.0
            if all(box[:, a].min() - 1e-9 * span <= p[a] <= box[:, a].max() + 1e-9 * span for a in range(3)):
                facets.add(fi)
    facets = sorted(fi for fi in facets if 0 <= fi < len(ho.facets))
    prov = sorted({n for fi in facets for n in cx.faces[ho.face_of_facet[fi]].provenance})
    features = sorted({n.split(".", 1)[0] for n in prov})
    where = f"; the facets involved carry {', '.join(prov)} (features {', '.join(features)})" if prov else ""
    named = [i for i, f in enumerate(comp.features) if f.id in features]
    path = _feature_path(comp, max(named)) if named else f"geometry.components.{comp.name}"
    return Mesh3DError(f"component {comp.name!r}: meshloom {type(exc).__name__}: {text}{where}"
                       f"{point_cap_note(text, ho.max_points)}", cause=exc, facets=facets, provenance=prov, path=path)
