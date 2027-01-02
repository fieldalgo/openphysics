# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady heat documents with named material regions (EM-style geometry).

A thermal.steady2d document whose geometry has ``background``/``shapes`` (or a version 1
component with features or a background material) takes its conductivity from a
``materials`` table: every shape and the background name a material, and every used
material gives ``thermal_conductivity``. The mesh follows the region boundaries (meshine,
``mesh.element_size``). Heat documents read format 0.3, as do the electric, Joule and mechanics
region kinds that share these helpers; the format 0.2 region readers are gone (units batch C7).
See docs/packages/simcase/thermal_regions2d.md.
"""
import copy
from dataclasses import dataclass, replace
import math
import time
from types import SimpleNamespace

import numpy as np

from . import views
from .mesh_limits import MESH_ORDER
from .schema import Document, DocumentError
from .thermal import PHYSICS, ThermalRunResult, _number, in_celsius, through_boundary

SIDES = ('left', 'right', 'bottom', 'top')


def has_region_geometry(data, physics_type):
    """A document of physics_type that declares region geometry (exported by ``simcase``; Studio
    decides the region path with it)."""
    if not isinstance(data, dict) or not isinstance(data.get('physics'), dict):
        return False
    typed = any(isinstance(p, dict) and p.get('type') == physics_type for p in data['physics'].values())
    geometry = data.get('geometry')
    if not typed or not isinstance(geometry, dict):
        return False
    if 'version' in geometry:
        return _version_1_has_regions(geometry)
    return 'shapes' in geometry or 'background' in geometry


def _version_1_has_regions(geometry):
    """A raw version 1 block that Document.from_dict keeps as a 2D region component: its one
    component has features or a background material. A homogeneous rectangle (neither) is
    compiled to the flat rectangle form at load and takes the rectangle path, as does a 3D
    component (cavity form). A block of another shape is left to the reader to refuse and
    counted as a region block, so the refusal names it."""
    components = geometry.get('components')
    if not isinstance(components, dict) or len(components) != 1:
        return True
    (component,) = components.values()
    if not isinstance(component, dict):
        return True
    if component.get('dimension') == '3d':
        return False
    background = component.get('background')
    features = component.get('features')
    return (isinstance(features, list) and bool(features)) or (isinstance(background, dict) and 'material' in background)


def is_region_thermal(data):
    """A steady heat document that declares region geometry."""
    return has_region_geometry(data, PHYSICS)


def is_axisymmetric(doc):
    """A version 1 document whose component is axisymmetric: its mesh is (r, z)."""
    return bool(getattr(doc, 'is_version_1', False)) and doc.component.dimension == 'axisymmetric'


def exterior_sides(doc):
    """The mesh tags of the domain sides of this document, and those that may carry data.

    A 2D document has the four sides. An axisymmetric document whose domain starts at
    r = 0 has ``axis`` in place of ``left``; the axis is the symmetry axis, which carries
    natural regularity and no Dirichlet, flux or convection data (galerkin rejects them),
    so it is a side of the mesh but not a side a document may name. An annulus (xmin > 0)
    keeps ``left`` as a physical side."""
    if is_axisymmetric(doc) and doc.domain['xmin'] == 0:
        return ('axis', 'right', 'bottom', 'top'), ('right', 'bottom', 'top')
    return SIDES, SIDES


def boundary_names(doc):
    """The boundary names a region heat document may give data to, beyond its domain sides.

    A version 1 document adds the exterior mesh tags its complex declares (a ``boundary_tags``
    name, ``outer`` on the border of a void feature or a sliver gap) and its boundary
    selections. Returns ``(tags, exterior_selections, interior_selections)``; a selection is
    exterior when every curve it holds borders the exterior (the domain or a void), interior
    otherwise. Dirichlet data may name the tags and every selection (galerkin fixes interior
    nodes too, HQ decision 2026-11-08: a prescribed temperature on an interface); flux and
    convection the tags and the exterior selections only, an interior one being refused by
    name. A flat block has none. An unnamed exterior boundary is insulated (HQ decision
    2026-11-08: a void border is insulated unless named)."""
    if not getattr(doc, 'is_version_1', False):
        return set(), set(), set()
    rc = doc.complex()
    exterior = set(rc.exterior_curves())
    # "outer" is always declared: a sliver gap, left out of the mesh at the hand-off, gets it
    # too; a name without mesh edges is refused by name at mesh time
    tags = ({rc.curves[i].tag for i in exterior} | {'outer'}) - set(SIDES) - {'axis'}
    outside, inside = set(), set()
    for name, (kind, chosen) in rc.selections.items():
        if kind != 'boundary':
            continue
        (outside if set(chosen) <= exterior else inside).add(name)
    return tags, outside, inside


def void_area(doc):
    """The area of a format 0.3 version 1 document's void cells in square metres (holes in the
    mesh); 0.0 without a version 1 block. (``void_area_m2`` before units batch C11a: no unit
    suffix in API names.)"""
    if not getattr(doc, 'is_version_1', False):
        return 0.0
    return sum(c.area for c in doc.complex().cells if c.void) / 1e24       # the engine works in pm


def _version_1_region_geometry(doc, label='heat'):
    """The region checks of a version 1 block: the reader has checked the geometry itself;
    here the domain must be finite in metres, the background needs a material, a void feature
    (``material: null``) is a hole whose border is an exterior boundary (insulated unless named,
    HQ decision 2026-11-08), and a feature that the domain cuts away or that is a sliver is
    refused by name, as a dropped flat shape is. A feature that later features cover is not.
    Returns the names of the material regions."""
    from fractions import Fraction
    for key, k in doc.component.domain.items():
        _number(float(Fraction(k, 10 ** 12)), f'geometry.domain.{key} in metres')
    if not isinstance(doc.background.get('material'), str) or not doc.background['material']:
        raise DocumentError(f'geometry.background.material: expected a material name (region {label} takes no void '
                            'background)')
    names = {r['name'] for r in doc.regions() if r['material'] is not None}
    from .geometry import dropped_features
    dropped = dropped_features(doc)
    if dropped:
        raise DocumentError(' '.join(dropped) + f' A {label} region document refuses a feature that contributes no '
                            'material.')
    return names


def refuse_dropped_shapes(doc, label='heat'):
    """Refuse a named shape that lies outside the domain or below the sliver limit.

    geometry.resolve_regions drops such a shape and leaves a note in doc.notes, which
    no run log prints (electromagnetic documents drop it the same way). A heat region
    document would then run without that material and say nothing, so the note
    becomes an error here. A shape that
    later shapes cover completely is not refused ("later wins"); the run log names it.
    """
    from .geometry import resolve_regions
    saved, doc.notes = doc.notes, []
    try:
        resolve_regions(doc)
        dropped = list(doc.notes)
    finally:
        doc.notes = saved
    if dropped:
        raise DocumentError(' '.join(dropped)+f' A {label} region document refuses a shape that '
                            'contributes no material.')


def covered_shapes(doc, mesh):
    """Shapes with no triangles in the mesh: fully covered by later shapes (a void region is
    never meshed and is not listed)."""
    return [s['name'] for s in doc.regions() if s['material'] is not None and s['name'] not in mesh.region_names]


# -- format 0.3 -----------------------------------------------------------------------------------
# Region and axisymmetric heat documents read "openphysics": "0.3" (units batch C5b; phase-2 spec
# §4.1, §4.2). The checks read the resolved SI tree (``doc.si``, pm counts for shape numbers) and
# name the format 0.3 keys. The checks that need the geometry read its region view
# (``handoff_03``); the mesher receives the document's micrometre frame (``views.region_mesh``,
# hazards H2, H11; decision D-1 keeps the mesh routes). The electric and Joule (C6) and mechanics
# (C7) region kinds use the same helpers.

#: the keys each flat shape type takes (beside type, name, material and element_size)
SHAPE_TYPES = {'rect': {'x', 'y', 'w', 'h'}, 'circle': {'cx', 'cy', 'r'}, 'polygon': {'points'}}

RESULT_FORMAT_03 = 'thermal.steady2d-regions-result-v2'
FIELD_LAYOUT_03 = 'thermal2d-p1-node-cell-regions-v2'
AXISYMMETRIC_RESULT_FORMAT_03 = 'thermal.axisymmetric-regions-result-v2'
AXISYMMETRIC_FIELD_LAYOUT_03 = 'thermal-axisymmetric-p1-node-cell-regions-v2'
#: with radiation or natural convection: v2 plus their inputs and outward heat rates
NONLINEAR_VERSIONS_03 = (('thermal.steady2d-regions-result-v3', 'thermal2d-p1-node-cell-regions-v3'),
                         ('thermal.axisymmetric-regions-result-v3', 'thermal-axisymmetric-p1-node-cell-regions-v3'))
#: the format 0.2 keys that the shared mesh-time checks name, under their format 0.3 names
NAMES_03 = {'dirichlet_temperature_k': 'prescribed_temperature', 'outward_flux_w_m2': 'inward_heat_flux',
            'convection': 'convection', 'heat_source_w_m3': 'heat_source_density',
            'initial_temperature_k': 'initial_temperature'}
_FORMAT_02 = ('format 0.2 region heat documents are not read: units now travel with each value ("300 K", '
              '"45 W/(m K)"), the geometry declares its length_unit and element sizes are element_size '
              'quantities. Write "openphysics": "0.3" (docs/packages/simcase/thermal_regions2d.md)')


def refuse_format_02():
    raise DocumentError(_FORMAT_02, path='openphysics', code='E-FORMAT')


def _refuse(message, path=None, code='E-CONTRACT'):
    """A coded refusal. An E-CONTRACT message names its own path; any other code is shown as
    ``<path>: <message> (<code>)``, so its message does not repeat the path."""
    if code != 'E-CONTRACT' and path and message.startswith(path + ': '):
        message = message[len(path) + 2:]
    raise DocumentError(message, path=path, code=code)


class RegionHandOff(Document):
    """The region view of a validated format 0.3 region document (``handoff_03``): the geometry
    block that the mesh-time checks read (regions, sides, boundary names, dropped and covered
    shapes) in the component's length unit, and the document it was made from (``source``),
    whose micrometre frame the mesher receives (``views.region_mesh``). A flat block holds each
    shape and domain number as its 1 pm grid value; a version 1 block is read through the
    document's exact model. It carries no physics, is never validated or written, and no user
    writes it."""
    is_handoff = True
    #: the format 0.3 document the view was made from
    source = None
    #: the component's length_unit and its grid points per unit, exactly
    unit = None
    ppu = None

    @property
    def length_unit(self) -> str:
        return self.unit

    def _pm_per_unit(self):
        return self.ppu

    def controls_pm(self) -> list[dict]:
        """The ``mesh.controls`` entries in integer pm, from the document's exact values."""
        return self.source.controls_pm()


def _plain(value):
    """An authored tree with each decimal as the double its JSON text gives (integers stay)."""
    from decimal import Decimal
    if isinstance(value, dict):
        return {k: _plain(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_plain(v) for v in value]
    if isinstance(value, Decimal):
        return float(value)
    return copy.deepcopy(value)


def component_03(doc):
    """``(base path, authored block, SI block)`` of the region geometry of a format 0.3 document:
    the flat block, or the one component of a version 1 block."""
    g, si = doc.data['geometry'], doc.si['geometry']
    if 'version' not in g:
        return 'geometry', g, si
    if len(g['components']) != 1:
        _refuse('geometry.components: a region heat document has exactly one component', 'geometry.components')
    (name, block), = g['components'].items()
    return f'geometry.components.{name}', block, si['components'][name]


def depth_03(doc):
    """The planar depth in metres (None: per metre of depth); None for an axisymmetric component."""
    return component_03(doc)[2].get('depth')


def handoff_03(doc):
    """The ``RegionHandOff`` of a format 0.3 region document (kept on the document while its
    tree is unchanged). Flat shape and domain numbers are their 1 pm grid values in the
    component's length unit (``float(Fraction(k) / pm per unit)``: the authored double when it
    lies on the grid, the rounded value that I-/W-PM-ROUNDING reports when it does not), element
    sizes are given in that unit from their exact values; a version 1 block is the document's
    exact model, whose segments are checked against the mesher's hand-off here."""
    from fractions import Fraction
    from physmat.units import convert
    key = doc.canonical_json()
    cached = getattr(doc, '_region_handoff', None)
    if cached is not None and cached[0] == key:
        return cached[1]
    base, block, _ = component_03(doc)
    unit = block['length_unit']
    per_unit = Fraction(convert(f'1 {unit}', 'length').exact)
    ppu = per_unit * 10 ** 12
    pm = doc._need_v03('handoff_03()').pm

    def sized(item, path, keep):
        out = {k: _plain(v) for k, v in item.items() if k in keep}
        if 'element_size' in item:
            try:
                out['mesh_size'] = float(Fraction(doc.exact(f'{path}.element_size')) / per_unit)
            except OverflowError:               # a size in metres whose count of length units is no double
                from physmat.units import Diagnostic
                from .checks import too_large
                # as a diagnostic, so the text of the refusal names the path and the code where no
                # reader stands between it and the caller (em.modes2d makes this view when it meshes)
                raise DocumentError(diagnostics=[Diagnostic(
                    'E-DOMAIN', f'{path}.element_size', too_large(item['element_size']))]) from None
        return out

    def on_grid(value, path):
        # a shape number is the grid value the reader stored (spec §2 rule 4); the other leaves
        # (names, types, materials) as written
        if isinstance(value, dict):
            return {k: on_grid(v, f'{path}.{k}') for k, v in value.items()}
        if isinstance(value, list):
            return [on_grid(v, f'{path}[{i}]') for i, v in enumerate(value)]
        k = pm.get(path)
        return _plain(value) if k is None else float(Fraction(k) / ppu)

    g = doc.data['geometry']
    if 'version' in g:
        geometry = _plain(g)
    else:
        geometry = {'domain': on_grid(g['domain'], 'geometry.domain')}
        if 'background' in g:
            geometry['background'] = sized(g['background'], 'geometry.background', {'material'})
        geometry['shapes'] = [on_grid(sized(s, f'geometry.shapes[{i}]', set(s) - {'element_size'}),
                                      f'geometry.shapes[{i}]')
                              for i, s in enumerate(g.get('shapes') or [])]
    h = RegionHandOff({'name': doc.si['name'], 'geometry': geometry})
    h.source, h.unit, h.ppu = doc, unit, ppu
    if 'version' in g:
        h.geometry_model = doc.geometry_model
        if any(f.type == 'segment' for f in h.component.features):
            from .geometry_document import GeometryError
            from .geometry_engine import check_handoff
            try:
                check_handoff(h.complex())
            except GeometryError as exc:
                raise DocumentError(str(exc)) from None
    doc._region_handoff = (key, h)
    return h


def _shape_03(doc, s, i, names):
    where = f'geometry.shapes[{i}]'
    t = s.get('type')
    if t not in SHAPE_TYPES:
        _refuse(f'{where}.type: a region heat document takes rect, circle or polygon shapes', f'{where}.type')
    extra = sorted(set(s) - ({'type', 'name', 'material', 'element_size'} | SHAPE_TYPES[t]))
    if extra:
        _refuse(f'a {t} shape does not take {extra[0]!r} (unsupported keys {extra})', f'{where}.{extra[0]}',
                'E-KEY-UNKNOWN')
    missing = sorted(SHAPE_TYPES[t] - set(s))
    if missing:
        _refuse(f'a {t} shape needs {missing}', f'{where}.{missing[0]}', 'E-KEY-MISSING')
    name = s['name']
    if name == 'background' or name in names:
        _refuse(f'{where}.name: expected a unique name other than "background"', f'{where}.name', 'E-ID-CLASH')
    names.add(name)
    if t == 'polygon':
        points = s['points']
        if len(points) < 3 or any(not isinstance(q, list) or len(q) != 2 for q in points):
            _refuse(f'{where}.points: expected at least three [x, y] points', f'{where}.points')
        from shapely.geometry import Polygon
        corners = [(doc.pm(f'{where}.points[{j}][0]'), doc.pm(f'{where}.points[{j}][1]')) for j in range(len(points))]
        if not Polygon(corners).is_valid:
            _refuse(f'{where}.points: polygon must not self-intersect', f'{where}.points')
    else:
        for k in ('w', 'h', 'r'):
            if k in SHAPE_TYPES[t] and doc.pm(f'{where}.{k}') <= 0:
                _refuse(f'{where}.{k}: expected a positive length', f'{where}.{k}', 'E-DOMAIN')


def region_geometry_03(doc, h, label='heat'):
    """The format 0.3 region geometry checks (``region_geometry`` of format 0.2): a positive
    domain extent on pm counts, a background material, the shapes, and no shape or feature that
    contributes no material (refused by name). Returns the names of the material regions."""
    base, block, _ = component_03(doc)
    if h.is_version_1:
        return _version_1_region_geometry(h, label)
    dom = block['domain']
    extra = sorted(set(dom) - {'xmin', 'xmax', 'ymin', 'ymax'})
    if extra:
        _refuse(f'unsupported keys {extra}; a region {label} document is 2D',
                f'geometry.domain.{extra[0]}', 'E-KEY-UNKNOWN')
    for axis in 'xy':
        if not doc.pm(f'geometry.domain.{axis}min') < doc.pm(f'geometry.domain.{axis}max'):
            _refuse(f'geometry.domain.{axis} extent: expected a positive extent ({axis}min < {axis}max)',
                    f'geometry.domain.{axis}max')
    if not isinstance(block.get('background'), dict) or 'material' not in block['background']:
        _refuse(f'geometry.background.material: a region {label} document needs a background material',
                'geometry.background.material', 'E-KEY-MISSING')
    names = set()
    for i, s in enumerate(block.get('shapes') or []):
        _shape_03(doc, s, i, names)
    refuse_dropped_shapes(h, label)
    return names


def region_materials_table_03(doc, h, required, label, properties='thermal properties', left_out=frozenset()):
    """Every material a region uses is defined in ``materials`` and gives the ``required``
    properties (``E-PROPERTY-MISSING``); the reader has checked the values and flags the
    properties no physics of the run reads (``I-UNUSED-PROPERTY``). Returns the used material
    names, in use order (``properties`` names them in the refusal of an undefined material); those of ``left_out``,
    whose regions the physics does not solve, give nothing."""
    base = component_03(doc)[0]
    materials = doc.si.get('materials') or {}
    used = [(f'{base}.background.material', h.background['material'])]
    used += [(f'geometry.shapes[{i}].material' if not h.is_version_1 else f'region {r["name"]!r}', r['material'])
             for i, r in enumerate(h.regions()) if r['material'] is not None]
    used = [(where, mname) for where, mname in used if mname not in left_out]
    for where, mname in used:
        if mname.startswith('physmat:'):
            from .materials import _same_material, library_property_note
            for key in required:
                if key not in (materials.get(mname) or {}):
                    other = "".join(f'write "physmat:{n}", or ' for n in _same_material(mname[len("physmat:"):], (key,))[:1])
                    _refuse(f'{where}: {library_property_note(mname[len("physmat:"):], key)}; {label} needs one '
                            f'constant {key}: {other}describe the material as a local record in materials with your '
                            'value', where if where.startswith('geometry') else 'materials', 'E-PROPERTY-MISSING')
            continue
        if mname not in materials:
            _refuse(f'{where}: material {mname!r} is not defined in materials ({properties} are never taken '
                    'from library materials)', where if where.startswith('geometry') else 'materials',
                    'E-MATERIAL-UNKNOWN')
        for key in required:
            if key not in materials[mname]:
                _refuse(f'materials.{mname}.{key}: required by {label}', f'materials.{mname}.{key}',
                        'E-PROPERTY-MISSING')
    return list(dict.fromkeys(mname for _where, mname in used))


def region_source_03(p, names, path):
    """``heat_source_density``: absent (no source), one value, or {region name: value} over the
    shape names and ``background``."""
    source = p.get('heat_source_density')
    if isinstance(source, dict):
        allowed = names | {'background'}
        for region in source:
            if region not in allowed:
                _refuse(f'{path}.heat_source_density.{region}: no shape or background of that name; expected one of '
                        f'{sorted(allowed)}',
                        f'{path}.heat_source_density.{region}', 'E-SELECTION-UNKNOWN')


def _named_sides_03(value, allowed, path, interior=()):
    """The boundary names a document gives this data to; the axis, a left side at r = 0, an
    interior selection given flux or convection and an unknown name are refused by name."""
    for key in value:
        where = f'{path}.{key}'
        if key == 'axis' and key not in allowed:
            _refuse(f"{where}: 'axis' is the symmetry axis of an axisymmetric component; it carries natural "
                    "regularity and takes no prescribed temperature, flux or convection", where)
        if key == 'left' and key not in allowed:
            _refuse(f"{where}: an axisymmetric component whose domain starts at r = 0 has no left side; its r = 0 "
                    "side is the axis", where)
        if key in interior and key not in allowed:
            _refuse(f"{where}: selection {key!r} lies on an interface between two regions; flux and convection "
                    "apply to exterior boundaries only (a prescribed temperature may fix it)", where)
        if key not in allowed:
            hint = ''
            if '.' in key:                     # a 2D feature side such as water.left is named through a selection
                hint = (f'. If {key!r} is a side of a geometry feature, a 2D document names it through a selection: '
                        f'geometry...selections: {{"<name>": {{"boundary": "{key}"}}}}, then "<name>" here '
                        '(3D documents take such names directly)')
            _refuse(f'{where}: no side, boundary tag or selection of that name; expected one of {sorted(allowed)}'
                    + hint, where, 'E-SELECTION-UNKNOWN')


def sides_03(p, name, allowed=SIDES, names=(set(), set(), set()), transient=False, anchor=True):
    """The format 0.3 boundary checks (``_sides`` of format 0.2) on SI values: the names, the
    corner agreement of side temperatures, a prescribed-temperature or positive-convection
    anchor (steady; ``anchor=False`` leaves it out for a kind whose problem in time is well posed without one),
    and no natural condition on a fully prescribed side."""
    path = f'physics.{name}'
    tags, outside, inside = names
    prescribed = p.get('prescribed_temperature', {})
    _named_sides_03(prescribed, set(allowed) | tags | outside | inside, f'{path}.prescribed_temperature')
    if transient:
        return
    for a in ('left', 'right'):
        for b in ('bottom', 'top'):
            if a in prescribed and b in prescribed and prescribed[a] != prescribed[b]:
                _refuse(f'{path}.prescribed_temperature: conflicting corner temperatures on {a}/{b}',
                        f'{path}.prescribed_temperature.{b}')
    flux, robin = p.get('inward_heat_flux', {}), p.get('convection', {})
    radiation, natural = p.get('radiation', {}), p.get('natural_convection', {})
    _named_sides_03(flux, set(allowed) | tags | outside, f'{path}.inward_heat_flux', inside)
    _named_sides_03(robin, set(allowed) | tags | outside, f'{path}.convection', inside)
    _named_sides_03(radiation, set(allowed) | tags | outside, f'{path}.radiation', inside)
    _named_sides_03(natural, set(allowed) | tags | outside, f'{path}.natural_convection', inside)
    enclosure = p.get('enclosure_radiation', {})
    _named_sides_03(enclosure, set(allowed) | tags | outside, f'{path}.enclosure_radiation', inside)
    from .thermal_nonlinear import anchoring, check_enclosure, check_values, has_nonlinear
    check_values(p, path, _refuse)
    check_enclosure(p, path, _refuse)
    if anchor and not prescribed and has_nonlinear(p) and not anchoring(p):
        _refuse('a steady region document requires a prescribed-temperature anchor, a positive convection or '
                'natural_convection coefficient or a positive radiation emissivity; pure Neumann is unsupported',
                f'{path}.prescribed_temperature', 'E-KEY-MISSING')
    if anchor and not prescribed and not has_nonlinear(p) and not any(c['heat_transfer_coefficient'] > 0
                                                                       for c in robin.values()):
        _refuse('a steady region document requires a prescribed-temperature or positive-convection anchor; pure '
                'Neumann is unsupported', f'{path}.prescribed_temperature', 'E-KEY-MISSING')
    overlap = sorted(set(prescribed) & (set(flux) | set(robin) | set(radiation) | set(natural) | set(enclosure)))
    if overlap:
        _refuse(f'{path}: natural condition overlaps a fully prescribed-temperature side', f'{path}.{overlap[0]}')


def default_boundaries_03(doc, name, p, sides, h=None):
    """``I-DEFAULT-BOUNDARY`` for each exterior side that no condition names: it is insulated."""
    from physmat.units import Diagnostic
    from ._unheld_boundaries import open_boundaries
    named = (set(p.get('prescribed_temperature', {})) | set(p.get('inward_heat_flux', {})) | set(p.get('convection', {}))
             | set(p.get('radiation', {})) | set(p.get('natural_convection', {})) | set(p.get('enclosure_radiation', {})))
    for side, what in open_boundaries(h, sides, named, 'side'):
        where = f'physics.{name}.inward_heat_flux.{side}'
        doc.diagnostics.append(Diagnostic('I-DEFAULT-BOUNDARY', where, f'{what} has no condition: it is '
                                                                       'insulated (inward_heat_flux 0 W/m^2)'))


def region_mesh_settings_03(doc, label='a region document'):
    """``mesh.element_size`` is required; ``minimum_angle`` is at most 33 degrees;
    ``subdivision_count`` belongs to rectangles."""
    import math
    mesh = doc.si.get('mesh') or {}
    if 'subdivision_count' in mesh:
        _refuse(f'mesh.subdivision_count: {label} is meshed by element_size; subdivision_count belongs to '
                'rectangle documents', 'mesh.subdivision_count', 'E-KEY-UNKNOWN')
    if 'cell_diagonals' in mesh:
        _refuse(f'mesh.cell_diagonals: {label} has no grid cells to cut; cell_diagonals belongs to rectangle '
                'documents', 'mesh.cell_diagonals', 'E-KEY-UNKNOWN')
    if 'element_size' not in mesh:
        _refuse(f'mesh.element_size: required by {label} (for example "2 mm")', 'mesh.element_size',
                'E-KEY-MISSING')
    if mesh.get('controls') and 'version' not in doc.data['geometry']:
        _refuse('mesh.controls needs a version 1 geometry block with a 2D region component; a flat geometry block '
                'has no selections to control', 'mesh.controls')
    if mesh['minimum_angle'] > math.radians(33):
        _refuse('mesh.minimum_angle: at most 33 deg (refinement need not terminate above)', 'mesh.minimum_angle',
                'E-DOMAIN')


def _sizes_a_mesh(rc, chosen):
    """Whether an element size on these cells acts on the mesh: one of them has material, or an edge with a cell that has."""
    void = {i for i, cell in enumerate(rc.cells) if cell.void}
    return any(i not in void for i in chosen) or any(
        a in chosen and b is not None and b not in void for k in rc.curves for a, b in ((k.left, k.right), (k.right, k.left)))


def mesh_controls_03(doc, h):
    """Each ``mesh.controls`` entry selects something the component has (an empty selection is refused
    unless it is a named selection marked ``optional``); an element_size goes on a region that is meshed, or on a
    void beside one, whose edge it acts on (the reader has checked the entries' own values)."""
    from .geometry_document import GeometryError, written
    for i, entry in enumerate((doc.si.get('mesh') or {}).get('controls') or []):
        where = f'mesh.controls[{i}]'
        select = entry['select']
        try:
            # the refusal names its path once: mesh.controls[i].select: select <as written>: ...
            kind, chosen = h.complex().select(select, where=f'select {written(select)}')
        except GeometryError as exc:
            _refuse(f'{where}.select: {exc}', f'{where}.select', 'E-SELECTION-UNKNOWN')
        optional = isinstance(select, str) and h.component.selections.get(select, {}).get('optional', False)
        if not chosen and not optional:
            # as an empty named selection is refused: a control on nothing would grade nothing
            _refuse(f'{where}.select: select {written(select)} selects nothing in component {h.component.name!r}',
                    f'{where}.select', 'E-SELECTION-UNKNOWN')
        if 'element_size' in entry and kind == 'region' and chosen and not _sizes_a_mesh(h.complex(), chosen):
            _refuse(f'{where}: select {written(select)} is void and no meshed region touches it, so an element_size on it '
                    'sizes nothing', f'{where}.select')
        if 'element_size' in entry and kind != 'region':
            _refuse(f"{where}: select {entry['select']!r} is a boundary selection; an element_size on a boundary is "
                    "not implemented yet (give it to a region)", f'{where}.select')


def _region_entry_03(doc, kind_label, allowed_keys):
    """``(name, SI entry, path)`` of the one physics entry of a region document; the material
    properties are refused on it by name."""
    doc.sole_physics()
    name, p = next(iter(doc.si['physics'].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse('physics: name must be an identifier', f'physics.{name}')
    path = f'physics.{name}'
    for key in ('thermal_conductivity', 'volumetric_heat_capacity'):
        if key in p:
            _refuse(f'{path}.{key}: a region document takes {key} from materials.<m>', f'{path}.{key}')
    extra = sorted(set(p) - allowed_keys)
    if extra:
        _refuse(f'{path}.{extra[0]}: {kind_label} on regions does not take {extra[0]} (a rectangle does)',
                f'{path}.{extra[0]}', 'E-KEY-UNKNOWN')
    return name, p, path


def validate_region_thermal_03(doc):
    """thermal.steady2d on regions and axisymmetric regions, format 0.3."""
    name, p, path = _region_entry_03(doc, 'steady heat', {'type', 'heat_source_density', 'prescribed_temperature',
                                                          'inward_heat_flux', 'convection', 'radiation',
                                                          'natural_convection', 'enclosure_radiation'})
    region_mesh_settings_03(doc)
    from . import rectangle_mesh_check
    h = handoff_03(doc)
    rectangle_mesh_check.validate_regions(doc, is_axisymmetric(h))
    if is_axisymmetric(h):
        from .thermal_nonlinear import refuse_enclosure
        refuse_enclosure(p, path, _refuse, "an axisymmetric component has no view factors between surfaces of "
                                           "revolution here")
    names = region_geometry_03(doc, h)
    mesh_controls_03(doc, h)
    region_materials_table_03(doc, h, ('thermal_conductivity',), 'steady heat')
    region_source_03(p, names, path)
    sides = exterior_sides(h)[1]
    sides_03(p, name, sides, boundary_names(h))
    default_boundaries_03(doc, name, p, sides, h)
    if doc.si['study'] != {'type': 'single'}:
        _refuse('study: thermal.steady2d supports only {"type": "single"}', 'study.type')
    if doc.si['results'].get('plots'):
        _refuse('results.plots: thermal.steady2d is headless; plots=true is not supported', 'results.plots')


def region_summary_03(doc, label, lines, versions):
    """The summary text of a format 0.3 region heat document."""
    from .thermal import _authored
    h = handoff_03(doc)
    name, p = next(iter(doc.si['physics'].items()))
    where = f'physics.{name}'
    base, block, _ = component_03(doc)
    dom = ', '.join(f'{k} {_plain(block["domain"][k])}' for k in ('xmin', 'xmax', 'ymin', 'ymax'))
    out = [f'{doc.si["name"]} (openphysics 0.3)', f'  physics {name}: {label}',
           f'  domain {dom} ({block["length_unit"]}); element_size {_authored(doc, "mesh.element_size")}',
           f'  background: {h.background["material"]}']
    out += [f'  region {r["name"]}: {r["type"]}, {r["material"] if r["material"] is not None else "void (hole)"}'
            for r in h.regions()]
    for mname, spec in doc.si['materials'].items():
        if mname.startswith('physmat:'):
            from .materials import library_table_note, library_value_note
            props = ', '.join(library_table_note(mname[len("physmat:"):], k, spec[k]) if isinstance(spec[k], dict)
                              else f'{k} {spec[k]:g} W/(m K) ({library_value_note(mname[len("physmat:"):], k)})'
                              for k in spec)
        else:
            from .materials import library_table_note
            props = ', '.join(f'{k} {_authored(doc, f"materials.{mname}.{k}")}'
                              + (f' ({library_table_note(spec[k]["record"][len("physmat:"):], k, spec[k])})'
                                 if isinstance(spec[k], dict) and 'record' in spec[k] else '')
                              for k in spec if k != 'source')
        out.append(f'  material {mname}: {props}')
    source = p.get('heat_source_density')
    coupled_source = doc._resolution is not None and 'heat_source_density' in doc._resolution.coupled_inputs
    if coupled_source:
        out.append('  heat_source_density: coupled element Joule power density')
    elif source is None:
        out.append('  no heat_source_density')
    elif isinstance(source, dict):
        out.append('  heat_source_density ' + str({r: _authored(doc, f'{where}.heat_source_density.{r}')
                                                   for r in source}))
    else:
        out.append(f'  heat_source_density {_authored(doc, where + ".heat_source_density")}')
    temperatures = {tag: _authored(doc, f'{where}.prescribed_temperature.{tag}')
                    for tag in p.get('prescribed_temperature', {})}
    flux = {tag: _authored(doc, f'{where}.inward_heat_flux.{tag}') for tag in p.get('inward_heat_flux', {})}
    convection = {tag: {k: _authored(doc, f'{where}.convection.{tag}.{k}') for k in c}
                  for tag, c in p.get('convection', {}).items()}
    out.append(f'  prescribed_temperature {temperatures}' + (f'; inward_heat_flux {flux}' if flux else '')
               + (f'; convection {convection}' if convection else '')
               + '; other exterior boundaries insulated')
    out += lines
    out.append(f'  result: {versions[0]}; layout: {versions[1]}')
    rate = 'W (full revolution; axisymmetric (r, z))' if is_axisymmetric(h) else 'W/m of depth'
    out.append(f'  output: SI (node_coordinates m, temperature K, heat_flux W/m^2, nodal heat rates {rate}, '
               'triangle_regions)')
    return '\n'.join(out)


def region_result_versions_03(doc):
    """The (result_format, field_layout) pair a format 0.3 steady region document saves."""
    from .thermal_nonlinear import has_nonlinear
    axisymmetric = is_axisymmetric(handoff_03(doc))
    if has_nonlinear(next(iter(doc.si['physics'].values()))):
        return NONLINEAR_VERSIONS_03[1 if axisymmetric else 0]
    if axisymmetric:
        return AXISYMMETRIC_RESULT_FORMAT_03, AXISYMMETRIC_FIELD_LAYOUT_03
    return RESULT_FORMAT_03, FIELD_LAYOUT_03


def build_region_mesh_03(doc, limits=None, periodic=None):
    """The 0.3 ``build_region_mesh``: the region mesh of the document's hand-off (``handoff_03``)
    in SI metres, its region materials and the diagnostic triangulation. The mesher's findings
    reach the document as coded diagnostics (``mesh_diagnostics_03``). ``periodic`` is meshine's:
    the pairs of domain sides that shall carry the same nodes."""
    h = handoff_03(doc)
    meshed = build_region_mesh(h, limits, periodic)
    mesh_diagnostics_03(doc, component_03(doc)[0], h.notes)
    return meshed


def build_region_mesh(doc, limits=None, periodic=None):
    """meshine mesh in SI metres with named regions and box-side tags, of the region view of a
    format 0.3 document (``handoff_03``; ``build_region_mesh_03`` takes the document itself).

    ``limits`` (simcase.mesh_limits._MeshLimits) bounds the loop vertices of the micrometre
    frame that is meshed before meshine builds its domain, passes max_nodes to meshine
    as max_points, and compares the exact node and triangle counts after meshing; each
    check whose limit is None is skipped, and without limits the mesh is made exactly as
    before."""
    mesh, region_materials, tri, _canonical = region_mesh_um(doc, limits, periodic)
    # Keep the diagnostic triangulation in the component's length unit, as before.
    tri = replace(tri, nodes=views.from_micrometres(tri.nodes, doc.length_unit))
    return mesh, region_materials, tri


def region_mesh_um(doc, limits=None, periodic=None):
    """``build_region_mesh`` with the meshine mesh as generated, in micrometres, and the
    micrometre frame it was generated from (whose ``geometry_complex`` is the meshed complex of
    a version 1 block). The galerkin mesh's nodes are the meshine mesh's, in the same order."""
    from galerkin.mesh import Mesh
    from meshine import generate
    from .geometry import build_domain
    if not getattr(doc, 'is_handoff', False):
        raise TypeError('build_region_mesh and region_mesh_um take the region hand-off of a format 0.3 document '
                        '(handoff_03); use build_region_mesh_03(document)')
    grid = views.region_mesh(doc)
    canonical = grid.canonical
    if limits is None:
        domain, namer, region_materials = build_domain(canonical)
        paired = {} if periodic is None else {'periodic': periodic}
        from meshine import MeshSizeLimitError
        try:
            tri = generate(domain, namer, min_angle=grid.minimum_angle_deg, candidate_order=MESH_ORDER,
                           **_grading(canonical), **paired)
        except MeshSizeLimitError as exc:
            raise DocumentError(f"the mesh reached the mesher's limit ({exc.args[0].split(';')[0]}). Give a larger mesh.element_size, "
                                "and finer mesh.controls only where the field needs them", path="mesh.element_size",
                                code="E-MESH-COUNT") from exc
    elif periodic is not None:
        raise ValueError('region_mesh_um: periodic sides are not meshed under limits')
    else:
        tri, region_materials = _limited_mesh(grid, limits, generate)
    # the frame is made fresh for this mesh: its notes are the mesher's findings on it
    doc.notes.extend(note for note in canonical.notes if note not in doc.notes)
    if tri.num_triangles == 0:
        raise DocumentError('meshing produced no triangles; check mesh.size against the domain')
    sides = set(exterior_sides(doc)[0])
    declared = sides | boundary_names(doc)[0]
    tags = set(tri.boundary_edges)
    # a side that borders a void feature only has no mesh edge and is absent; a tag the
    # geometry does not declare is a defect of the hand-off
    if not tags <= declared or (not doc.is_version_1 and tags != sides):
        raise DocumentError(f'mesh: exterior edges must lie on the domain sides {sorted(sides)} and the boundaries '
                            f'the geometry declares {sorted(declared - sides)}; found tags {sorted(tags)}')
    if limits is not None:
        from .mesh_limits import MeshLimitError
        if limits.max_nodes is not None and tri.num_nodes > limits.max_nodes:
            raise MeshLimitError('nodes', limits.max_nodes, int(tri.num_nodes))
        if limits.max_triangles is not None and tri.num_triangles > limits.max_triangles:
            raise MeshLimitError('triangles', limits.max_triangles, int(tri.num_triangles))
    # Convert the canonical mesh directly to SI, never through document units.
    from .geometry import provenance_edges_of, selection_edges_of
    boundary = {k: np.asarray(v) for k, v in tri.boundary_nodes.items()}
    boundary_edges = {k: np.asarray(v) for k, v in tri.boundary_edges.items()}
    selections = selection_edges_of(canonical, tri)
    if selections:
        # a boundary selection names its nodes for Dirichlet data; an exterior one also tags its
        # edges for flux and convection, beside the side or outer tag the same edges carry
        _tags, outside, _inside = boundary_names(doc)
        listed = {tuple(sorted(e)): e for edges in boundary_edges.values() for e in np.asarray(edges, dtype=int).reshape(-1, 2).tolist()}
        on_axis = (np.asarray(tri.nodes, dtype=float)[:, 0] == 0.0) if 'axis' in exterior_sides(doc)[0] else None
        for name, edges in selections.items():
            edges = np.asarray(edges, dtype=int).reshape(-1, 2)
            nodes = np.unique(edges)
            if on_axis is not None:
                # the symmetry axis is not a physical boundary: a selection's nodes on it carry
                # no Dirichlet data (galerkin refuses axis-only Dirichlet nodes); the end faces
                # may still fix an axis end point through their own tag
                nodes = nodes[~on_axis[nodes]]
            if len(nodes) == 0:
                continue                                  # without a mesh node: no data (refused by name)
            if name in boundary or name in boundary_edges:
                raise DocumentError(f'selection {name!r} shares its name with a mesh tag')
            boundary[name] = nodes                                       # Dirichlet nodes, interior too
            if name in outside:
                # flux and convection; each edge in the direction its side lists it, which gives the wall shear its sign
                boundary_edges[name] = np.array([listed.get(tuple(sorted(e)), e) for e in edges.tolist()], dtype=int).reshape(-1, 2)
    mesh = Mesh(views.handback_m(tri.nodes), tri.triangles,
                boundary=boundary, boundary_edges=boundary_edges,
                regions=np.asarray(tri.regions), region_names=list(tri.region_names),
                provenance_edges=provenance_edges_of(canonical, tri), selection_edges=selections)
    region_materials = {r: region_materials[r] for r in mesh.region_names}
    return mesh, region_materials, tri, canonical


def _grading(canonical):
    """meshine's ``size_fn`` keyword for a version 1 document's distance gradings, after its
    domain is built; empty otherwise (a flat block), so its call is exactly as before."""
    from .geometry import size_function
    size_fn = size_function(canonical)
    return {} if size_fn is None else {'size_fn': size_fn}


def _limited_mesh(grid, limits, generate):
    """(meshine mesh, region materials) of the region mesh view ``grid`` (views.RegionMesh) under
    ``limits``: the loop vertices of its micrometre frame are counted before Domain.build,
    and max_points is passed only when max_nodes is set, so meshine otherwise keeps its own
    default cap."""
    from .geometry import _domain_from_regions
    from .mesh_limits import MeshLimitError
    doc = grid.canonical
    domain, namer, region_materials, _count = _domain_from_regions(
        doc, max_input_vertices=limits.max_input_vertices)
    grading = _grading(doc)
    if limits.max_nodes is None:
        return generate(domain, namer, min_angle=grid.minimum_angle_deg, candidate_order=MESH_ORDER,
                        **grading), region_materials
    from meshine import MeshSizeLimitError     # here: an older meshine fails only limited runs
    try:
        tri = generate(domain, namer, min_angle=grid.minimum_angle_deg, max_points=limits.max_nodes,
                       candidate_order=MESH_ORDER, **grading)
    except MeshSizeLimitError as exc:
        raise MeshLimitError('nodes', limits.max_nodes) from exc
    return tri, region_materials


def region_inputs(doc, mesh, region_materials, heat=None, names=None):
    """solve_steady_heat keyword arguments for a meshed format 0.3 region document, from its
    ``heat`` view (``views.region_heat_03``). ``names`` maps the keys the messages name to the
    document's own keys (``NAMES_03``)."""
    name, _ = doc.sole_physics()
    path = f'physics.{name}'
    key = (lambda k: k) if names is None else (lambda k: names.get(k, k))      # noqa: E731
    if heat is None:
        raise TypeError('region_inputs takes the heat inputs of a format 0.3 document (views.region_heat_03)')
    from .thermal_conductivity_table import conductivity_argument
    # a constant k, or galerkin's k(T) model of a temperature_table (thermal.steady2d only, slots.MATERIAL_MODELS)
    conductivity = {r: conductivity_argument(heat.conductivity[m]) for r, m in region_materials.items()}
    source = heat.heat_source   # a Joule document has none (simcase.joule_regions)
    if isinstance(source, dict):
        dropped = set(source)-set(mesh.region_names)
        if dropped:
            raise DocumentError(f'{path}.{key("heat_source_w_m3")}: regions {sorted(dropped)} are not in the meshed '
                                'geometry (fully covered by later shapes or smaller than the sliver limit)',
                                path=f'{path}.{key("heat_source_w_m3")}')
        source = {r: float(source.get(r, 0.0)) for r in mesh.region_names}
    else:
        source = float(source)
    prescribed, prescribed_by = {}, {}
    for label, table, given in (('dirichlet_temperature_k', mesh.boundary, heat.dirichlet),
                                ('outward_flux_w_m2', mesh.boundary_edges, heat.outward_flux),
                                ('convection', mesh.boundary_edges, heat.convection),
                                ('radiation', mesh.boundary_edges, heat.radiation or {}),
                                ('natural_convection', mesh.boundary_edges, heat.natural_convection or {}),
                                ('enclosure_radiation', mesh.boundary_edges, heat.enclosure_radiation or {})):
        for tag in given:
            if tag not in table:
                raise DocumentError(f'{path}.{key(label)}.{tag}: no mesh edge lies on {tag!r} (a side or boundary '
                                    'that borders a void feature only, or a selection without mesh edges)',
                                    path=f'{path}.{key(label)}.{tag}')
    for tag, value in heat.dirichlet.items():
        for node in mesh.boundary[tag]:
            if int(node) in prescribed and prescribed[int(node)] != value:
                raise DocumentError(f'{path}.{key("dirichlet_temperature_k")}: {prescribed_by[int(node)]!r} and '
                                    f'{tag!r} share node {node} with different temperatures',
                                    path=f'{path}.{key("dirichlet_temperature_k")}')
            prescribed[int(node)] = float(value)
            prescribed_by[int(node)] = tag
    flux = {tag: float(v) for tag, v in heat.outward_flux.items()}
    convection = {tag: (float(h), float(ambient)) for tag, (h, ambient) in heat.convection.items()}
    nonlinear = {label: getattr(heat, label) or {} for label in ('radiation', 'natural_convection', 'enclosure_radiation')}
    _refuse_doubled_edges(mesh, path, flux, convection, heat.dirichlet, key, nonlinear)
    # every connected part needs a fixed temperature or a positive convection coefficient
    # (galerkin.thermal refuses it by component number; here the regions are named)
    held = set(prescribed)
    holding = [*convection.items(), *(heat.radiation or {}).items(), *(heat.natural_convection or {}).items()]
    for tag, value in holding:          # a positive coefficient or emissivity holds a part
        if value[0] > 0:
            held.update(int(n) for n in np.asarray(mesh.boundary_edges[tag]).ravel())
    floating = unheld_regions(mesh, held)
    if floating:
        raise DocumentError(f'{path}.{key("dirichlet_temperature_k")}: a part with regions {floating} has no '
                            f'fixed temperature and no {key("convection")} with a positive coefficient (it is '
                            'surrounded by void); give one of its boundaries a temperature or a convection',
                            path=f'{path}.{key("dirichlet_temperature_k")}')
    out = dict(conductivity=conductivity, dirichlet=dict(sorted(prescribed.items())),
               heat_source=source, outward_flux=flux, convection=convection)
    for name_ in ('radiation', 'natural_convection', 'enclosure_radiation'):   # steady only; absent: no change
        if getattr(heat, name_, None):
            out[name_] = dict(getattr(heat, name_))
    return out


def unheld_regions(mesh, held):
    """The region names, sorted, of the connected parts of ``mesh`` (triangles that share a
    node) that contain no node of ``held``."""
    t = np.asarray(mesh.triangles)
    parent = np.arange(len(mesh.nodes))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for a, b, c in t:
        for u, v in ((a, b), (b, c)):
            ru, rv = root(int(u)), root(int(v))
            if ru != rv:
                parent[ru] = rv
    anchored = {root(int(n)) for n in held}
    return sorted({mesh.region_names[int(r)] for tri, r in zip(t, mesh.regions) if root(int(tri[0])) not in anchored})


def _refuse_doubled_edges(mesh, path, flux, convection, dirichlet, key=lambda k: k, nonlinear=None):
    """A mesh edge may carry one flux and one convection entry, and one entry of each table of
    ``nonlinear`` ({label: {tag: data}}): a side tag and an exterior selection on the same edges, both
    given data, would apply it twice. It radiates by one model: ``radiation`` or ``enclosure_radiation``."""
    nonlinear = nonlinear or {}
    tables = (('outward_flux_w_m2', flux), ('convection', convection), *nonlinear.items())
    def edge_sets(tags):
        return {tag: {tuple(sorted(map(int, e))) for e in np.asarray(mesh.boundary_edges[tag]).reshape(-1, 2)}
                for tag in tags}
    for label, table in tables:
        edges = edge_sets(table)
        names = sorted(edges)
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                if edges[a] & edges[b]:
                    raise DocumentError(f'{path}.{key(label)}: {a!r} and {b!r} share mesh edges; give that '
                                        'boundary one entry', path=f'{path}.{key(label)}')
    enclosed, open_ = edge_sets(nonlinear.get('enclosure_radiation') or ()), edge_sets(nonlinear.get('radiation') or ())
    for a, e in enclosed.items():
        for b, f in open_.items():
            if e & f:
                where = f'{path}.enclosure_radiation.{a}'
                raise DocumentError(f'{where}: {a!r} shares mesh edges with {b!r}, which has a radiation entry; a boundary '
                                    'takes one radiation model, radiation (to the surroundings alone) or '
                                    'enclosure_radiation (with the listed surfaces)', path=where, code='E-CONTRACT')
    # a natural condition on a fully Dirichlet edge is refused by the solver; here by name,
    # for a side tag and a selection that carry the same edges (names alone are checked at
    # load). A selection without an edge tag (an interface selection that touches a side) is
    # read through its selection edges, so a side's flux under a fixed selection is named too.
    selected = getattr(mesh, 'selection_edges', None) or {}
    fixed = {}
    for tag in dirichlet:
        edges = mesh.boundary_edges.get(tag, selected.get(tag))
        if edges is not None:
            fixed[tag] = {tuple(sorted(map(int, e))) for e in np.asarray(edges).reshape(-1, 2)}
    for label, table in tables:
        for a, e in edge_sets(table).items():
            for b, f in fixed.items():
                if a != b and e & f:
                    fixed_word = 'Dirichlet' if key is None or key('dirichlet_temperature_k') == \
                        'dirichlet_temperature_k' else 'prescribed-temperature'
                    raise DocumentError(f'{path}.{key(label)}.{a}: {a!r} shares mesh edges with the {fixed_word} '
                                        f'boundary {b!r}; a natural condition does not apply on a {fixed_word} edge',
                                        path=f'{path}.{key(label)}.{a}')


def per_depth_name(key):
    """The planar (``_per_depth``) name of a saved array or summary key of an axisymmetric
    result, which uses the plain name for its full-revolution value."""
    from .thermal import FIELDS_03
    return key + '_per_depth' if key + '_per_depth' in FIELDS_03 or key in _PLAIN_TOTALS else key


#: the plain names of the axisymmetric balance values (their planar names end in _per_depth)
_PLAIN_TOTALS = ('generated_heat_rate', 'outward_prescribed_heat_rate', 'outward_convective_heat_rate',
                 'outward_radiative_heat_rate', 'outward_natural_convective_heat_rate',
                 'outward_reaction_heat_rate', 'outward_heat_rate', 'heat_rate_imbalance', 'maximum_residual_heat_rate',
                 'heat_storage_rate', 'stored_heat', 'thermal_energy_functional')


def plain_name(key):
    """``generated_heat_rate_per_depth`` -> ``generated_heat_rate`` (full revolution)."""
    return key[:-len('_per_depth')] if key.endswith('_per_depth') else key


def mesh_diagnostics_03(doc, base, notes):
    """The mesher's findings on a format 0.3 document, as coded diagnostics at their paths: a
    piece of a region left out of the mesh (``W-PIECE-DROPPED``), a raised circle segment
    count (``I-MESH-CONTROL-RAISED``) and a circle with the fewest sides (``I-CIRCLE-SIDES``, once
    for a circle whose radius an optimisation moves). Each note names its own path before the colon."""
    from physmat.units import Diagnostic
    seen = {(d.code, d.path, d.message) for d in doc.diagnostics}
    for note in notes:
        where, _, _text = note.partition(':')
        if where == 'mesh.element_size':
            circle = note.partition(' (radius ')[0]
            if not any(d.code == 'I-CIRCLE-SIDES' and d.message.startswith(circle + ' (radius ') for d in doc.diagnostics):
                doc.diagnostics.append(Diagnostic('I-CIRCLE-SIDES', where, note))
            continue
        code = 'I-MESH-CONTROL-RAISED' if where == 'mesh.controls' else \
            'W-PIECE-DROPPED' if where == 'geometry.features' else 'W-SHAPE-DROPPED'
        path = f'{base}.features' if where == 'geometry.features' else where
        if (code, path, note) not in seen:
            doc.diagnostics.append(Diagnostic(code, path, note))
            seen.add((code, path, note))


class RegionThermalRunResult(ThermalRunResult):
    """ThermalRunResult of a format 0.3 region document: the arrays under registry names with
    the triangle regions and the boundary rates, and the summary of section 5.3.1."""

    def __post_init__(self):
        super().__post_init__()
        self._regions_snapshot = np.array(self.mesh.regions, copy=True)
        self._names_snapshot = list(self.mesh.region_names)
        self._result_format, self._field_layout = region_result_versions_03(self.doc)

    @property
    def boundary_enabled(self):
        return True

    @property
    def triangle_regions(self):
        return self.mesh.regions

    @property
    def region_names(self):
        return list(self.mesh.region_names)

    def _raw_arrays(self):
        if (not np.array_equal(self.mesh.regions, self._regions_snapshot)
                or list(self.mesh.region_names) != self._names_snapshot):
            raise ValueError('thermal result regions changed after the solve')
        arrays = super()._raw_arrays()
        regions = np.asarray(self.mesh.regions)
        if (regions.shape != (len(arrays['triangles']),) or regions.dtype.kind not in 'iu'
                or np.any(regions < 0) or np.any(regions >= len(self._names_snapshot))):
            raise ValueError('thermal triangle_regions: expected one valid region id per triangle')
        arrays['triangle_regions'] = regions.astype(np.int64)
        return arrays

    _components = ['x', 'y']
    _area = 'area'

    def summary(self):
        from .thermal import FIELDS_03, strict_timing, strict_value as vo
        from .steady_boundary_contract import LOAD_DEFINITION_03, OUTWARD_SIGN_03, REACTION_SIGN_03
        from . import results_common
        arrays = self._raw_arrays()
        doc = self.doc
        name, p = next(iter(doc.si['physics'].items()))
        fields = {}
        for key, a in arrays.items():
            if key == 'triangle_regions':
                quantity, location, components = None, 'triangles', None
            else:
                quantity, location, components = FIELDS_03[per_depth_name(key)]
                if quantity is not None and key != per_depth_name(key):
                    quantity = plain_name(quantity)
                components = None if components is None else list(self._components)
            fields[key] = {'quantity': quantity, 'location': location, 'shape': list(a.shape),
                           'components': components}
        maps = results_common.field_maps(fields)
        del maps['field_time_axes']                      # a steady result has no time axis
        materials = doc.si['materials']
        from .thermal_conductivity_table import describe, is_table
        tables = {m: describe(materials[m]['thermal_conductivity']) for m in sorted(set(self.region_materials.values()))
                  if is_table(materials[m].get('thermal_conductivity'))}
        if tables:              # k(T): the per-triangle k the converged Newton solve used
            k = np.asarray(self.solution.thermal_conductivity, dtype=float)
        else:
            k = self.mesh.by_region({r: materials[m]['thermal_conductivity'] for r, m in self.region_materials.items()})
        areas = self.mesh.areas()
        result = {'name': doc.si['name'], 'physics_name': name, 'physics_type': PHYSICS,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=strict_timing(self.timings)),
                  **maps,
                  'region_names': self.region_names,
                  'regions': {r: {'material': self.region_materials[r],
                                  'triangles': int(np.sum(self.mesh.regions == i)),
                                  self._area: vo(float(areas[self.mesh.regions == i].sum()), self._area)}
                              for i, r in enumerate(self.region_names)},
                  'materials': results_common.material_summary(materials),
                  'reaction_sign': self._text(REACTION_SIGN_03), 'outward_sign': self._text(OUTWARD_SIGN_03),
                  'load_definition': self._text(LOAD_DEFINITION_03),
                  'mesh': {'nodes': len(self.mesh.nodes), 'triangles': len(self.mesh.triangles)},
                  'study': {'type': 'single'}}
        source = p.get('heat_source_density')
        if isinstance(source, dict):
            result['heat_source_density'] = {r: vo(v, 'heat_source_density') for r, v in source.items()}
        elif source is not None:
            result['heat_source_density'] = vo(source, 'heat_source_density')
        result['prescribed_temperature'] = {tag: vo(v, 'prescribed_temperature')
                                            for tag, v in p.get('prescribed_temperature', {}).items()}
        result['inward_heat_flux'] = {tag: vo(v, 'inward_heat_flux') for tag, v in p.get('inward_heat_flux', {}).items()}
        result['convection'] = {tag: {'heat_transfer_coefficient': vo(c['heat_transfer_coefficient'],
                                                                      'heat_transfer_coefficient'),
                                      'ambient_temperature': vo(c['ambient_temperature'], 'ambient_temperature')}
                                for tag, c in p.get('convection', {}).items()}
        from .thermal_nonlinear import summary_inputs
        result.update(summary_inputs(p, vo))
        result['prescribed_nodes'] = len(self.dirichlet_node_ids)
        result['minimum_thermal_conductivity'] = vo(k.min(), 'minimum_thermal_conductivity')
        result['maximum_thermal_conductivity'] = vo(k.max(), 'maximum_thermal_conductivity')
        if tables:
            result['thermal_conductivity_model'] = tables
            result['newton_residuals'] = [float(v) for v in (self.solution.newton_residuals or ())]
        result['minimum_temperature'] = vo(self.solution.temperature.min(), 'minimum_temperature')
        result['maximum_temperature'] = vo(self.solution.temperature.max(), 'maximum_temperature')
        for key, value in self.diagnostics.items():
            result[key] = vo(value, key)
        self._axisymmetric_keys(result)
        results_common.dumps_summary(result)            # finite JSON only
        return result

    def _axisymmetric_keys(self, result):
        from . import results_common
        results_common.add_depth_totals(result, depth_03(self.doc))
        if self.mesh_check is not None:
            result['mesh_check'] = self.mesh_check.summary()

    @staticmethod
    def _text(text):
        return text


class AxisymmetricRegionThermalRunResult(RegionThermalRunResult):
    """The result of an axisymmetric run: the same arrays with the nodal rates in W over the
    full revolution under their plain names (``generated_heat_rate``, never ``_per_depth``),
    (r, z) coordinates and the meridional area of each region."""
    _components = ['r', 'z']
    _area = 'meridional_area'

    def _raw_arrays(self):
        return {plain_name(key): a for key, a in super()._raw_arrays().items()}

    # the full-revolution rates under their plain names (the planar names are refused below)
    @property
    def generated_heat_rate(self): return self.solution.generated_heat_rate

    @property
    def reaction_heat_rate(self): return self.solution.reaction_heat_rate

    @property
    def residual_heat_rate(self): return self.solution.residual_heat_rate

    @property
    def outward_prescribed_heat_rate(self): return self.solution.outward_prescribed_heat_rate

    @property
    def ambient_convective_heat_rate(self): return self.solution.ambient_convective_heat_rate

    @property
    def outward_convective_heat_rate(self): return self.solution.outward_convective_heat_rate

    @property
    def applied_heat_rate(self): return self.solution.applied_heat_rate

    @staticmethod
    def _text(text):
        return text.replace('_per_depth', '')      # full-revolution rates under their plain names

    def _axisymmetric_keys(self, result):
        result['coordinate_system'] = 'axisymmetric'
        result['coordinates'] = '(r, z) in metres; volume measure 2*pi*r dr dz, full revolution'


def _planar_name(name):
    def refused(self):
        raise AttributeError(f'{name} is a per-depth name; an axisymmetric result reads {plain_name(name)}')
    return property(refused)


for _name in ('generated_heat_rate_per_depth', 'reaction_heat_rate_per_depth', 'residual_heat_rate_per_depth',
              'outward_prescribed_heat_rate_per_depth', 'ambient_convective_heat_rate_per_depth',
              'outward_convective_heat_rate_per_depth', 'applied_heat_rate_per_depth'):
    setattr(AxisymmetricRegionThermalRunResult, _name, _planar_name(_name))


@dataclass
class CoupledRegion:
    """A solved stage's region mesh inputs, prepared before same_mesh transfer."""
    view: Document
    handoff: RegionHandOff
    mesh: object
    region_materials: dict
    triangulation: object
    mesh_time: float

    @property
    def triangle_regions(self):
        return np.asarray(self.mesh.region_names, dtype=object)[np.asarray(self.mesh.regions)]


def prepare_coupled_region(view):
    start = time.perf_counter()
    handoff = handoff_03(view)
    mesh, materials, tri = build_region_mesh(handoff)
    return CoupledRegion(view, handoff, mesh, materials, tri, time.perf_counter() - start)


def _flag_coupled_source(doc, mesh, arguments, temperature, element_source) -> None:
    """``W-SOURCE-RESOLUTION`` for a heat source per element that came through a coupling (a chain's heat entry): the check
    ``joule.steady2d`` makes of its own heat (``edge_curvature``), with the same numbers. It knows a conductivity of one value
    per region, convection and a heat flux; the edges on a side with radiation, natural convection or radiation exchange are
    left out, as those on a side of given temperature are. With a conductivity that depends on the temperature the check is
    not made, nor in an axisymmetric solve."""
    from collections.abc import Mapping

    from . import edge_curvature
    conductivity = arguments["thermal_conductivity"]
    if any(hasattr(k, "evaluate") or np.ndim(k) for k in (conductivity.values() if isinstance(conductivity, Mapping)
                                                           else [conductivity])):
        return
    entry = doc.si["physics"][next(iter(doc.si["physics"]))]
    keys = ("prescribed_temperature", "radiation", "natural_convection", "enclosure_radiation")
    held = [edge_curvature.sides(mesh, tag) for key in keys for tag in entry.get(key) or ()]
    edge_curvature.flag(doc, mesh, arguments, temperature, element_source, held, coupled=True)


def run_region_thermal(doc, verbose=True, *, mesh_limits=None, prepared=None, element_source=None):
    from galerkin.thermal import solve_steady_heat
    from .thermal import log_lines_03
    doc.validate()
    given, doc = doc, doc.copy()
    doc.validate()
    name, _ = doc.sole_physics()
    t0 = time.perf_counter()
    if prepared is None:
        h = handoff_03(doc)
        mesh, region_materials, tri = build_region_mesh(h, mesh_limits)
    else:
        h, mesh, region_materials, tri = (prepared.handoff, prepared.mesh, prepared.region_materials,
                                         prepared.triangulation)
    # the mesher's findings reach the caller's document as coded diagnostics
    for target in (given, doc):
        mesh_diagnostics_03(target, component_03(doc)[0], h.notes)
    kwargs = region_inputs(doc, mesh, region_materials, views.region_heat_03(doc), NAMES_03)
    if element_source is not None:
        from galerkin.heat_source import ElementHeatSource
        kwargs['heat_source'] = ElementHeatSource(mesh, element_source)
    t_mesh = time.perf_counter()-t0 + (prepared.mesh_time if prepared is not None else 0.0)
    calculation_json = doc.canonical_json(separators=(',', ':'))
    axisymmetric = is_axisymmetric(h)
    t0 = time.perf_counter()
    from galerkin.thermal import HeatNewtonError
    from .thermal_nonlinear import newton_refusal
    arguments = views.galerkin_heat_arguments(kwargs)
    from .thermal_conductivity_table import input_refusal
    refusal = input_refusal(arguments, region_materials, doc.si.get('materials') or {}, mesh)
    if refusal is not None:
        raise refusal
    try:
        solution = solve_steady_heat(mesh, **arguments,
                                     coordinate_system='axisymmetric' if axisymmetric else 'cartesian')
    except HeatNewtonError as exc:
        from .thermal_conductivity_table import bound_words, is_table, range_refusal
        refusal = range_refusal(exc, region_materials, doc.si['materials'], mesh,
                                **bound_words(doc, name, PHYSICS, element_source is not None))
        tables = any(is_table(r.get('thermal_conductivity')) for r in (doc.si.get('materials') or {}).values()
                     if isinstance(r, dict))
        raise (refusal or newton_refusal(name, PHYSICS, exc, tables=tables)) from exc
    except (ValueError, RuntimeError) as exc:
        from .thermal_conductivity_table import bound_words, range_refusal
        refusal = range_refusal(exc, region_materials, doc.si.get('materials') or {}, mesh,
                                **bound_words(doc, name, PHYSICS, element_source is not None))
        if refusal is not None:
            raise refusal from exc
        raise ValueError(f'physics.{name} ({PHYSICS}): {exc}') from exc
    t_solve = time.perf_counter()-t0
    from . import convection_corner
    convection_corner.flag(doc, mesh, arguments, solution.temperature, axisymmetric)
    if doc.canonical_json(separators=(',', ':')) != calculation_json:
        raise ValueError('thermal calculation inputs changed during the solve')
    from . import conductivity_resolution, source_resolution
    source_resolution.flag(doc, mesh, arguments, solution.temperature)
    if element_source is not None and not axisymmetric:
        _flag_coupled_source(doc, mesh, arguments, solution.temperature, element_source)
    conductivity_resolution.flag(doc, mesh, arguments, solution.temperature, region_materials)
    from . import heat_resolution
    heat_resolution.flag(doc, mesh, arguments, solution.temperature, lambda finer, **given: solve_steady_heat(
        finer, **given, coordinate_system='axisymmetric' if axisymmetric else 'cartesian'))
    fixed = np.array(list(kwargs['dirichlet']), dtype=int)
    G = views.heat_field(solution, 'outward_prescribed_heat_rate_per_depth')
    C = views.heat_field(solution, 'outward_convective_heat_rate_per_depth')
    load = views.heat_field(solution, 'generated_heat_rate_per_depth')
    reaction = views.heat_field(solution, 'reaction_heat_rate_per_depth')
    from .thermal_nonlinear import NONLINEAR_RATES
    rates = (*NONLINEAR_RATES, ('enclosure_radiation', 'outward_enclosure_radiative_heat_rate'))
    nonlinear = {field: views.heat_field(solution, field + '_per_depth') for key, field in rates
                 if doc.si['physics'][name].get(key)}
    # what the faces of a cavity send to each other stays in the body: only its sum, which leaves through an opening, crosses
    ways = [G, C, -np.asarray(reaction), *(np.array([a.sum()]) if field == 'outward_enclosure_radiative_heat_rate' else a
                                           for field, a in nonlinear.items())]
    source_heat = float(load.sum())
    outward = float(G.sum())+float(C.sum())-float(reaction.sum())+sum(float(a.sum()) for a in nonlinear.values())
    scale = max(float(sum(np.sum(abs(a)) for a in (load, reaction, G, C, *nonlinear.values()))),
                np.finfo(float).tiny)
    free = np.setdiff1d(np.arange(mesh.num_nodes), fixed)
    rate = '' if axisymmetric else '_per_depth'
    diagnostics = {f'generated_heat_rate{rate}': source_heat,
                   f'outward_prescribed_heat_rate{rate}': float(G.sum()),
                   f'outward_convective_heat_rate{rate}': float(C.sum()),
                   f'outward_reaction_heat_rate{rate}': -float(reaction.sum()),
                   **{f'{field}{rate}': float(a.sum()) for field, a in nonlinear.items()},
                   f'outward_heat_rate{rate}': outward,
                   f'heat_rate_imbalance{rate}': outward-source_heat,
                   'relative_conservation_residual': abs(outward-source_heat)/scale,
                   f'maximum_residual_heat_rate{rate}': (
                       float(np.max(abs(views.heat_field(solution, 'residual_heat_rate_per_depth')[free])))
                       if len(free) else 0.),
                   'minimum_triangle_angle': math.radians(float(tri.min_angle()))}
    covered = covered_shapes(h, mesh)
    unit = 'W' if axisymmetric else 'W/m'
    printed = [doc.summary(),
               f'mesh: {mesh.num_nodes} nodes, {len(mesh.triangles)} triangles, regions {mesh.region_names}',
               *([f'shapes fully covered by later shapes (no triangles): {covered}'] if covered else []),
               f'temperature: {solution.temperature.min():.12g} K to {solution.temperature.max():.12g} K'
               + in_celsius(doc, solution.temperature),
               f'generated_heat_rate{rate} {source_heat:.12g} {unit}; outward_heat_rate{rate} {outward:.12g} {unit}'
               + (' (full revolution)' if axisymmetric else ''),
               through_boundary(unit, *ways)]
    from . import rectangle_mesh_check
    check = None
    if rectangle_mesh_check.asked(doc):
        def read(m, s):
            return rectangle_mesh_check.Solved(m, np.asarray(s.temperature), np.asarray(s.reaction_heat_rate_per_depth),
                                               flux=np.asarray(s.heat_flux))

        def again(other, fine):
            split = SimpleNamespace(handoff=h, mesh=fine, region_materials=region_materials, triangulation=tri, mesh_time=0.0)
            return read(fine, run_region_thermal(other, verbose=False, prepared=split).solution)
        check = rectangle_mesh_check.run_regions(doc, read(mesh, solution), again, limits=mesh_limits)
        printed.append('mesh check: ' + check.statement())
    if verbose:
        print('\n'.join(printed))
    cls = AxisymmetricRegionThermalRunResult if axisymmetric else RegionThermalRunResult
    result = cls(doc, mesh, solution, fixed, np.array([kwargs['dirichlet'][int(i)] for i in fixed], dtype=float),
                 diagnostics, {'mesh': t_mesh, 'solve': t_solve}, log_lines_03(doc, printed), check)
    result.region_materials = region_materials
    result.summary()
    return result
