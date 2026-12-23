# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Strict headless adapters for the existing 2D elasticity and thermoelastic solvers.

A document whose geometry declares material regions (flat ``background``/``shapes`` or a
version 1 region component) takes the region path of mechanics_regions.py; the rest of this
module is the rectangle contract below.

One homogeneous isotropic rectangle, plane stress or plane strain, side-constant prescribed
displacement components and global Cartesian side tractions, an optional constant body force.
``mechanics.elasticity2d`` is the isothermal solve; ``mechanics.thermoelastic2d`` first solves
steady heat with side-constant boundary data on the same mesh, freezes the nodal temperature
and solves the prescribed-temperature mechanical stage with TOTAL physical side tractions. The
runners build the mesh once in metres and call ``galerkin`` with no new discretization.

Both kinds read ``"openphysics": "0.3"`` (units batch C7; phase-2 spec sections 4.6 and 4.7):
values carry their units, keys are registry names, and a format 0.2 document is refused by
name. galerkin receives the document's SI doubles under its registry keywords
(``youngs_modulus``, ``prescribed_displacement``, ``body_force_density``,
``stress_free_temperature``, ``linear_expansion_coefficient``; the thermal stage the inward heat
flux through ``views.galerkin_heat_arguments``, hazard H1; an absent body force or heat source as
today's zeros, H8). Results save their arrays under registry names with the summary of section
5.3.3: numeric balances under ``balance``, every coded diagnostic under ``diagnostics``.
"""
import copy
import time

import numpy as np

from physmat.kernels import told_apart

from .schema import DocumentError
from .steady_boundary_contract import SIDES, boundary_kwargs, natural_conditions_03, rect_geometry_03, rectangle_03
from .thermal import _OwnedOutput, _authored, model_bytes_03, log_lines_03
from . import rectangle_mesh_check, results_common, views
from ._small_strain import note_time
from .registry import PhysicsKind, register

ELASTIC = 'mechanics.elasticity2d'
THERMOELASTIC = 'mechanics.thermoelastic2d'
TYPES = {ELASTIC, THERMOELASTIC}
#: ends the refusals of supports that leave a free motion: the obvious remedy for a sliding beam clamps it
CLAMPS = ("; a whole side held along its own normal cannot turn, so on the end of a simply supported beam it makes a clamped "
          "end: where the model is symmetric, keep one half and hold the line of symmetry instead")
FIELD_LAYOUTS = {ELASTIC: 'mechanics2d-p1-v2', THERMOELASTIC: 'thermoelastic2d-p1-v2'}
FIELD_LAYOUT = FIELD_LAYOUTS[ELASTIC]
RESULT_FORMAT = ELASTIC+'-result-v2'
MAX_TRIANGLES = 200_000
PLANES = ('stress', 'strain')
COMPONENTS = ('x', 'y')
_FORMAT_02 = ('format 0.2 mechanics documents are not read: units now travel with each value ("200 GPa", "0 mm", '
              '"1 MPa"), the geometry declares its length_unit and the keys are registry names (youngs_modulus, '
              'prescribed_displacement, traction, stress_free_temperature). Write "openphysics": "0.3" '
              '(docs/packages/simcase/mechanics2d.md)')
#: the summary's sign sentence of a gauge pressure (region documents; section 5.3.3 of the batch)
GAUGE_PRESSURE_SIGN = 'traction = \u2212gauge_pressure \u00b7 n, n the outward normal; positive pushes into the body'

_STRAIN = ['strain_xx', 'strain_yy', 'engineering_shear_strain_xy']
#: saved array -> (registry quantity, or None for a structural array; location; components)
FIELDS = {
    'node_coordinates': ('node_coordinates', 'nodes', ['x', 'y']),
    'triangles': (None, 'triangle_connectivity', None),
    'triangle_regions': (None, 'triangles', None),
    'temperature': ('temperature', 'nodes', None),
    'heat_flux': ('heat_flux', 'triangle_centroids', ['x', 'y']),
    'generated_heat_rate_per_depth': ('generated_heat_rate_per_depth', 'nodes', None),
    'reaction_heat_rate_per_depth': ('reaction_heat_rate_per_depth', 'nodes', None),
    'residual_heat_rate_per_depth': ('residual_heat_rate_per_depth', 'nodes', None),
    'outward_prescribed_heat_rate_per_depth': ('outward_prescribed_heat_rate_per_depth', 'nodes', None),
    'ambient_convective_heat_rate_per_depth': ('ambient_convective_heat_rate_per_depth', 'nodes', None),
    'outward_convective_heat_rate_per_depth': ('outward_convective_heat_rate_per_depth', 'nodes', None),
    'applied_heat_rate_per_depth': ('applied_heat_rate_per_depth', 'nodes', None),
    'thermal_prescribed_node_ids': (None, 'thermal_prescribed_nodes', None),
    'prescribed_temperature': ('prescribed_temperature', 'thermal_prescribed_nodes', None),
    'displacement': ('displacement', 'nodes', ['x', 'y']),
    'strain': ('strain', 'triangle_centroids', _STRAIN),
    'thermal_strain': ('thermal_strain', 'triangle_centroids',
                       ['thermal_strain_xx', 'thermal_strain_yy', 'engineering_shear_thermal_strain_xy']),
    'elastic_strain': ('elastic_strain', 'triangle_centroids',
                       ['elastic_strain_xx', 'elastic_strain_yy', 'engineering_shear_elastic_strain_xy']),
    'stress': ('stress', 'triangle_centroids', ['stress_xx', 'stress_yy', 'stress_xy']),
    'stress_zz': ('stress_zz', 'triangle_centroids', None),
    'strain_zz': ('strain_zz', 'triangle_centroids', None),
    'applied_force_per_depth': ('applied_force_per_depth', 'nodes', ['x', 'y']),
    'thermal_equivalent_force_per_depth': ('thermal_equivalent_force_per_depth', 'nodes', ['x', 'y']),
    'applied_body_force_per_depth': ('applied_body_force_per_depth', 'nodes', ['x', 'y']),
    'applied_traction_force_per_depth': ('applied_traction_force_per_depth', 'nodes', ['x', 'y']),
    'reaction_force_per_depth': ('reaction_force_per_depth', 'nodes', ['x', 'y']),
    'residual_force_per_depth': ('residual_force_per_depth', 'nodes', ['x', 'y']),
    'prescribed_node_ids': (None, 'prescribed_dofs', None),
    'prescribed_components': (None, 'prescribed_dofs', None),
    'prescribed_displacement': ('prescribed_displacement', 'prescribed_dofs', None),
}
#: galerkin's heat result attribute of each heat-stage array
HEAT_ARRAYS = tuple((name, name) for name in (
    'temperature', 'heat_flux', 'generated_heat_rate_per_depth', 'reaction_heat_rate_per_depth',
    'residual_heat_rate_per_depth', 'outward_prescribed_heat_rate_per_depth', 'ambient_convective_heat_rate_per_depth',
    'outward_convective_heat_rate_per_depth', 'applied_heat_rate_per_depth'))
#: galerkin's result attribute of each mechanical array, per kind, in the saved order (the same
#: registry names since the galerkin step)
ELASTIC_ARRAYS = tuple((name, name) for name in (
    'displacement', 'strain', 'stress', 'applied_force_per_depth', 'reaction_force_per_depth',
    'residual_force_per_depth'))
THERMOELASTIC_ARRAYS = tuple((name, name) for name in (
    'displacement', 'strain', 'thermal_strain', 'elastic_strain', 'stress', 'stress_zz', 'strain_zz',
    'applied_force_per_depth', 'thermal_equivalent_force_per_depth', 'applied_body_force_per_depth',
    'applied_traction_force_per_depth', 'reaction_force_per_depth', 'residual_force_per_depth'))
#: the thermal stage's physics keys; an elasticity document refuses each by name (K4)
HEAT_KEYS = ('stress_free_temperature', 'linear_expansion_coefficient', 'thermal_conductivity',
             'prescribed_temperature', 'inward_heat_flux', 'convection', 'heat_source_density')


def is_mechanics(data):
    return isinstance(data, dict) and isinstance(data.get('physics'), dict) and any(
        isinstance(p, dict) and p.get('type') in TYPES for p in data['physics'].values())


def _refuse(message, path=None, code='E-CONTRACT'):
    """A coded refusal. An E-CONTRACT message names its own path; any other code does not repeat it."""
    if code != 'E-CONTRACT' and path and message.startswith(path + ': '):
        message = message[len(path) + 2:]
    raise DocumentError(message, path=path, code=code)


# -- slots (format 0.3) ---------------------------------------------------------------------------

_OUTWARD_INPUT = ('inputs are inward_: write inward_heat_flux (positive into the body, so an outward value is '
                  'written negated, such as "-2 W/m^2")')
_NO_THERMAL_STAGE = 'a mechanics.elasticity2d document has no thermal stage; use mechanics.thermoelastic2d'


def mechanics_slots():
    """The physics slots of the two kinds (``simcase.slots``), data only."""
    out = []
    for kind in sorted(TYPES):
        p = 'physics.*{' + kind + '}'

        def q(key, quantity, forms=('QS', 'AV'), slot_kind='quantity', **extra):
            return {'pattern': f'{p}.{key}', 'kind': slot_kind, 'quantity': quantity, 'forms': list(forms), **extra}

        def obj(key, **extra):
            return {'pattern': f'{p}.{key}', 'kind': 'structural', 'forms': ['OBJECT'], **extra}

        def refused(key, message, code='E-CONTRACT'):
            return {'pattern': f'{p}.{key}', 'kind': 'refused', 'code': code, 'message': message}

        out += [{'pattern': f'{p}.type', 'kind': 'enum', 'values': [kind], 'required': True},
                {'pattern': f'{p}.plane', 'kind': 'enum', 'values': list(PLANES), 'required': True},
                # a rectangle gives the material on the physics entry; regions take it from materials.<m>
                q('youngs_modulus', 'youngs_modulus', slot_kind='material_property'),
                q('poisson_ratio', 'poisson_ratio', ('BD', 'AV'), slot_kind='material_property'),
                obj('prescribed_displacement', required=True),
                q('prescribed_displacement.*', 'prescribed_displacement', ('CO',), components=list(COMPONENTS)),
                obj('traction'), q('traction.*', 'traction', ('SL', 'TA')),
                obj('gauge_pressure'), q('gauge_pressure.*', 'gauge_pressure'),
                q('body_force_density', 'body_force_density', ('SL', 'TA'), default=None,
                  default_reason='absent: no body force (no value is assumed)'),
                refused('absolute_pressure', 'an absolute pressure is not a load; give the gauge_pressure (the '
                        'pressure above the surroundings)', 'E-ABSOLUTE-AS-LOAD'),
                refused('force', 'point loads are not supported; give a traction on a boundary'),
                refused('force_per_depth', 'point loads are not supported; give a traction on a boundary'),
                refused('gravitational_acceleration', 'gravity needs mass_density, which this release does not '
                        'read; give the weight as body_force_density (such as ["0 N/m^3", "-77000 N/m^3"])')]
        if kind == THERMOELASTIC:
            out += [q('stress_free_temperature', 'stress_free_temperature', required=True),
                    q('linear_expansion_coefficient', 'linear_expansion_coefficient', slot_kind='material_property'),
                    q('thermal_conductivity', 'thermal_conductivity', slot_kind='material_property'),
                    # a constant, or on region documents {region name: value}
                    q('heat_source_density', 'heat_source_density', ('QS', 'AV', 'OBJECT'), default=None,
                      default_reason='absent: no volumetric heat source (no value is assumed)'),
                    q('heat_source_density.*', 'heat_source_density'),
                    obj('prescribed_temperature'), q('prescribed_temperature.*', 'prescribed_temperature'),
                    obj('inward_heat_flux'), q('inward_heat_flux.*', 'inward_heat_flux'),
                    obj('convection'), obj('convection.*'),
                    q('convection.*.heat_transfer_coefficient', 'heat_transfer_coefficient', required=True),
                    q('convection.*.ambient_temperature', 'ambient_temperature', required=True),
                    refused('outward_heat_flux', _OUTWARD_INPUT, 'E-KEY-UNKNOWN'),
                    refused('mean_linear_expansion_coefficient', 'mean_linear_expansion_coefficient is not read in '
                            'this release; give linear_expansion_coefficient'),
                    refused('volumetric_expansion_coefficient', 'volumetric_expansion_coefficient is not read in '
                            'this release; give linear_expansion_coefficient')]
        else:
            out += [refused(key, _NO_THERMAL_STAGE) for key in HEAT_KEYS]
        out += crack_slots(kind, p)
    reads = {ELASTIC: ['youngs_modulus', 'poisson_ratio'],
             THERMOELASTIC: ['youngs_modulus', 'poisson_ratio', 'linear_expansion_coefficient', 'thermal_conductivity']}
    results = {'save_fields': True, 'plots': False}
    out += [{'pattern': 'materials.*', 'kind': 'override', 'library': 'none', 'reads': reads},
            {'pattern': 'name', 'kind': 'override', 'default': 'untitled',
             'default_reason': 'structural default: the document has no name'},
            {'pattern': 'results', 'kind': 'override', 'default': results,
             'default_reason': 'structural default of mechanics documents'},
            {'pattern': 'results.save_fields', 'kind': 'override', 'default': True,
             'default_reason': 'structural default of mechanics documents'},
            {'pattern': 'results.plots', 'kind': 'override', 'default': False,
             'default_reason': 'structural default of mechanics documents (headless)'},
            {'pattern': 'study', 'kind': 'override', 'default': {'type': 'single'},
             'default_reason': 'structural default: one static solve'}]
    return tuple(out)


# -- edge crack (crack-tip post-processing) -------------------------------------------------------

EDGE_CRACK = 'edge_crack'
#: the inward crack direction of an edge crack from each side
CRACK_DIRECTIONS = {'left': (1.0, 0.0), 'right': (-1.0, 0.0), 'bottom': (0.0, 1.0), 'top': (0.0, -1.0)}
#: the crack-face notch: the copied crack-line nodes move this fraction of the smaller grid spacing off the
#: crack line (galerkin refuses coincident nodes; galerkin.fracture counts a face within 1e-6 of the tip
#: element size as a crack face)
CRACK_NOTCH = 1e-7
_GRID = 1e-9                     # a mouth or tip within this fraction of a grid spacing of a grid line
_CRACK_THERMAL = ('edge_crack: crack-tip post-processing reads mechanics.elasticity2d rectangles in this release; '
                  'a thermoelastic crack is not supported yet')


def crack_slots(kind, p):
    """The ``edge_crack`` entry of an elasticity rectangle (refused by name on a thermoelastic one)."""
    if kind == THERMOELASTIC:
        return [{'pattern': f'{p}.{EDGE_CRACK}', 'kind': 'refused', 'code': 'E-CONTRACT', 'message': _CRACK_THERMAL}]
    c = f'{p}.{EDGE_CRACK}'
    return [{'pattern': c, 'kind': 'structural', 'forms': ['OBJECT']},
            {'pattern': f'{c}.side', 'kind': 'enum', 'values': list(CRACK_DIRECTIONS), 'required': True},
            {'pattern': f'{c}.mouth_position', 'kind': 'quantity', 'quantity': 'position', 'forms': ['SL', 'TA'],
             'required': True},
            {'pattern': f'{c}.length', 'kind': 'quantity', 'quantity': 'length', 'forms': ['QS', 'AV'],
             'required': True},
            {'pattern': f'{c}.integration_annulus_radii', 'kind': 'quantity', 'quantity': 'integration_annulus_radii',
             'forms': ['TA'], 'required': True}]


def _grid_index(value, origin, spacing, count, path, what):
    """The grid line index of ``value``; refused unless it is a grid line within ``_GRID`` of a spacing."""
    index = (value - origin) / spacing
    nearest = int(round(index))
    if abs(index - nearest) > _GRID or not 0 <= nearest <= count:
        _refuse(f'{path}: the {what} must lie on a grid line of mesh.subdivision_count (spacing '
                f'{spacing:.12g} m from {origin:.12g} m); got {value:.12g} m', path, 'E-DOMAIN')
    return nearest


def crack_geometry(doc):
    """The validated edge crack of an elasticity rectangle, or None: ``dict(side, direction, mouth, tip,
    radii)`` with grid indices ``mouth_index``/``tip_index`` (i, j) and SI coordinates."""
    name, p = next(iter(doc.si['physics'].items()))
    crack = p.get(EDGE_CRACK)
    if crack is None:
        return None
    path = f'physics.{name}.{EDGE_CRACK}'
    grid = views.rectangle_mesh(doc, 'corners')
    (x0, y0), (w, h), (nx, ny) = grid.origin, grid.lengths, grid.subdivisions
    dx, dy = w / nx, h / ny
    side = crack['side']
    direction = CRACK_DIRECTIONS[side]
    mouth = [float(v) for v in crack['mouth_position']]
    if len(mouth) != 2:
        _refuse(f'{path}.mouth_position: an [x, y] position of two entries', f'{path}.mouth_position', 'E-VALUE-FORM')
    i = _grid_index(mouth[0], x0, dx, nx, f'{path}.mouth_position', 'mouth x')
    j = _grid_index(mouth[1], y0, dy, ny, f'{path}.mouth_position', 'mouth y')
    on_side = {'left': i == 0, 'right': i == nx, 'bottom': j == 0, 'top': j == ny}[side]
    corner = (i in (0, nx)) and (j in (0, ny))
    if not on_side or corner:
        _refuse(f'{path}.mouth_position: the mouth must be a grid node of side {side!r} other than a corner',
                f'{path}.mouth_position', 'E-DOMAIN')
    length = float(crack['length'])
    if not length > 0:
        _refuse(f'{path}.length: expected a positive crack length', f'{path}.length', 'E-DOMAIN')
    spacing = dx if direction[1] == 0 else dy
    steps = length / spacing
    n = int(round(steps))
    if abs(steps - n) > _GRID or n < 1:
        _refuse(f'{path}.length: the crack length must be a whole number of grid spacings ({spacing:.12g} m)',
                f'{path}.length', 'E-DOMAIN')
    ti, tj = i + n * int(direction[0]), j + n * int(direction[1])
    if not (0 < ti < nx if direction[1] == 0 else 0 < tj < ny):
        _refuse(f'{path}.length: the tip must lie inside the rectangle (the crack may not reach the opposite side)',
                f'{path}.length', 'E-DOMAIN')
    tip = (x0 + ti * dx, y0 + tj * dy)
    radii = np.asarray(crack['integration_annulus_radii'], dtype=float)
    where = f'{path}.integration_annulus_radii'
    if radii.ndim != 2 or radii.shape[1] != 2 or len(radii) == 0:
        _refuse(f'{where}: one or more [r_in, r_out] pairs (values [[r_in, r_out], ...])', where, 'E-VALUE-FORM')
    diagonal = float(np.hypot(dx, dy))
    # the disc r < r_out may meet the boundary only along the crack faces: the distance to every side
    reach = min(tip[0] - x0, x0 + w - tip[0], tip[1] - y0, y0 + h - tip[1])
    for r_in, r_out in radii.tolist():
        if not r_in > diagonal:
            told = told_apart(r_in, diagonal, spec=".12g")
            _refuse(f'{where}: r_in {told[0]} m must exceed the grid cell diagonal {told[1]} m (the largest '
                    'edge of the triangles at the tip)', where, 'E-DOMAIN')
        if not r_out > r_in:
            _refuse(f'{where}: r_out must exceed r_in (got {r_in:.12g} m, {r_out:.12g} m)', where, 'E-DOMAIN')
        if not r_out < reach:
            told = told_apart(r_out, reach, spec=".12g")
            _refuse(f'{where}: r_out {told[0]} m must stay below the distance from the tip to the nearest side '
                    f'({told[1]} m)', where, 'E-DOMAIN')
    return dict(side=side, direction=direction, mouth=(x0 + i * dx, y0 + j * dy), tip=tip, mouth_index=(i, j),
                tip_index=(ti, tj), steps=n, radii=radii, grid=(nx, ny), spacing=(dx, dy))


def validate_crack_03(doc, path, p):
    """The edge crack's own checks and the load conditions it needs (an elasticity rectangle)."""
    crack = crack_geometry(doc)
    if crack is None:
        return
    side = crack['side']
    if side in p['prescribed_displacement']:
        _refuse(f'{path}.{EDGE_CRACK}.side: the crack mouth side {side!r} has a prescribed displacement; a crack '
                'opens from a traction-free or loaded side', f'{path}.{EDGE_CRACK}.side')
    body = p.get('body_force_density')
    if body is not None and any(float(v) != 0 for v in body):
        _refuse(f'{path}.body_force_density: the J-integral needs no body force around the tip; an edge crack '
                'takes none', f'{path}.body_force_density')


def crack_line_nodes(crack):
    """The grid nodes of the crack line from the mouth to the last one before the tip; their copies end the cut mesh."""
    (i, j), (di, dj) = crack['mouth_index'], crack['direction']
    return np.array([(j + k * int(dj)) * (crack['grid'][0] + 1) + (i + k * int(di)) for k in range(crack['steps'])], dtype=int)


def cut_edge_crack(mesh, crack):
    """The rectangle ``mesh`` (``galerkin.rectangle_mesh`` node order) with a slit from the mouth to the tip.

    The crack-line nodes behind the tip are copied for the triangles on the negative side of the crack
    (normal n = (-d_y, d_x)); the copies move ``CRACK_NOTCH`` of the smaller grid spacing along -n. The
    mouth side's node and edge tags take the mouth copy in place of the mouth on the negative side's edge;
    the crack faces are tagged ``crack`` (no load)."""
    from galerkin import Mesh
    nx, _ = crack['grid']
    (i, j), (di, dj), n = crack['mouth_index'], crack['direction'], crack['steps']
    line = crack_line_nodes(crack)
    nodes = np.array(mesh.nodes, dtype=float, copy=True)
    tris = np.array(mesh.triangles, dtype=int, copy=True)
    normal = np.array([-dj, di])
    centroids = nodes[tris].mean(axis=1)
    negative = (centroids - nodes[line[0]]) @ normal < 0
    copies = nodes[line] - CRACK_NOTCH * min(crack['spacing']) * normal
    mapping = np.arange(len(nodes))
    mapping[line] = len(nodes) + np.arange(n)
    tris[negative] = mapping[tris[negative]]
    nodes = np.vstack([nodes, copies])
    side, mouth, mouth_copy = crack['side'], int(line[0]), len(mesh.nodes)
    boundary = {tag: np.array(ids, dtype=int, copy=True) for tag, ids in mesh.boundary.items()}
    edges = {tag: np.array(e, dtype=int, copy=True) for tag, e in mesh.boundary_edges.items()}
    # the side edge at the mouth on the negative side now ends at the copy
    side_edges = edges[side]
    at_mouth = np.flatnonzero((side_edges == mouth).any(axis=1))
    for row in at_mouth:
        other = side_edges[row][side_edges[row] != mouth][0]
        if (nodes[other] - nodes[mouth]) @ normal < 0:
            side_edges[row][side_edges[row] == mouth] = mouth_copy
    boundary[side] = np.sort(np.append(boundary[side], mouth_copy))
    upper = np.column_stack([line, np.append(line[1:], -1)])[:-1]
    lower = mapping[upper]
    tip = (j + n * int(dj)) * (nx + 1) + (i + n * int(di))
    faces = np.vstack([upper, lower, [[line[-1], tip]], [[mapping[line[-1]], tip]]])
    boundary['crack'] = np.unique(faces)
    edges['crack'] = faces
    return Mesh(nodes, tris, boundary, edges), int(tip)


def crack_tip_block(mesh, solved, inputs, crack, tip):
    """``galerkin.fracture.crack_tip_integrals`` at the tip of the cut mesh, as the summary's ``crack_tip``."""
    from galerkin.fracture import crack_tip_integrals
    r = crack_tip_integrals(solved, mesh, position=np.array(mesh.nodes[tip]), crack_direction=np.array(crack['direction']),
                            youngs_modulus=inputs['youngs_modulus'], poisson_ratio=inputs['poisson_ratio'],
                            plane=inputs['plane'], integration_annulus_radii=crack['radii'],
                            body_force_density=inputs['body_force_density'], traction=inputs['traction'] or {})
    ta = results_common.tagged_array
    return r, {'side': crack['side'], 'position': ta([float(v) for v in mesh.nodes[tip]], 'position'),
               'crack_direction': [float(v) for v in crack['direction']],
               'integration_annulus_radii': {'unit': ta([], 'integration_annulus_radii')['unit'],
                                             'values': [[float(a), float(b)] for a, b in crack['radii']]},
               'j_integral': ta(r.j_integral.tolist(), 'j_integral'),
               'opening_stress_intensity_factor': ta(r.opening_stress_intensity_factor.tolist(),
                                                     'opening_stress_intensity_factor'),
               'sliding_stress_intensity_factor': ta(r.sliding_stress_intensity_factor.tolist(),
                                                     'sliding_stress_intensity_factor'),
               'energy_release_rate': ta(r.energy_release_rate.tolist(), 'energy_release_rate'),
               'loads_checked': bool(r.loads_checked)}


#: an estimated error of K_I above this is warned about; it is low enough that no error above 5 % went unseen
CRACK_ERROR_WARNED = 0.042
#: the grid the warning names is to bring the estimate to this
CRACK_ERROR_AIM = 0.03
CRACK_GRID = 'W-CRACK-GRID'
CRACK_CLOSED = 'W-CRACK-FACES-OVERLAP'


def shorter_side_of_tip(crack):
    """``(cells, their size)`` along the crack line, in the crack or in the width ahead of it, whichever has fewer."""
    along = 0 if crack['direction'][0] else 1
    return min(crack['steps'], crack['grid'][along] - crack['steps']), float(crack['spacing'][along])


def crack_error_estimate(mesh, stress, crack, tip, *, poisson_ratio, plane):
    """Estimated part by which the grid puts K_I off, nearly always too low.

    The energy of the difference between each triangle's stress and its nodal average, over the energy of the stress,
    in the disc around the tip that reaches the mouth or the far side, whichever is nearer. In plane strain the
    average hides part of the locking of these triangles as nu approaches 0.5; the last factor, fitted to closed-form
    cases, adds it."""
    tri, nu = np.asarray(mesh.triangles), float(poisson_ratio)
    corners = np.asarray(mesh.nodes, dtype=float)[tri]
    a, b = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
    area = np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) / 2
    s = np.asarray(stress, dtype=float)[:, :3]
    s = s / (np.abs(s).max() or 1.0)
    weight, average = np.zeros(len(mesh.nodes)), np.zeros((len(mesh.nodes), 3))
    for corner in tri.T:
        np.add.at(weight, corner, area)
        np.add.at(average, corner, area[:, None] * s)
    off = (average / weight[:, None])[tri] - s[:, None]
    ratio = nu / (1 - nu) if plane == 'strain' else nu             # plane strain is plane stress with nu / (1 - nu)

    def energy(v):
        return v[..., 0] ** 2 + v[..., 1] ** 2 - 2 * ratio * v[..., 0] * v[..., 1] + 2 * (1 + ratio) * v[..., 2] ** 2
    cells, size = shorter_side_of_tip(crack)
    reach = cells * size
    near = np.linalg.norm(corners.mean(axis=1) - mesh.nodes[tip], axis=1) < reach
    whole = float((energy(s) * area)[near].sum())
    if not whole > 0:
        return 0.0
    between = (off + np.roll(off, 1, axis=1)) / 2                  # at the middles of the edges, exact for a square
    locking = 1.3 * (1 / np.sqrt(1 - 2 * nu) - 1) / cells if plane == 'strain' and nu > 0 else 0.0
    return float((energy(between).mean(axis=1) * area)[near].sum()) / whole * (1 + locking)


def warn_crack_closed(doc, block, displacement, crack):
    """``W-CRACK-FACES-OVERLAP`` where the faces of the crack pass through each other.

    At the tip: K_I < 0 beyond 1 % of the tip's K, on any annulus, as for a 3D front. Behind it: a pair of face nodes
    whose opening is below -2 % of the largest relative displacement of the pairs."""
    from physmat.units import Diagnostic
    opening, sliding = (np.asarray(block[f'{mode}_stress_intensity_factor']['values'], dtype=float)
                        for mode in ('opening', 'sliding'))
    line, (dx, dy) = crack_line_nodes(crack), crack['direction']
    moved = np.asarray(displacement, dtype=float)
    apart = moved[line] - moved[len(moved) - len(line):]
    normal = apart @ np.array([-dy, dx])
    worst = int(normal.argmin())
    if np.any(opening < -0.01 * np.hypot(opening, sliding)):
        text = 'K_I < 0 at the crack tip: the crack faces overlap there, because contact between them is not modelled'
    elif normal[worst] < -0.02 * np.linalg.norm(apart, axis=1).max():
        text = (f'the crack faces overlap by up to {-normal[worst]:.3g} m, {worst * crack["spacing"][0 if dx else 1]:.3g} m from '
                'the mouth, although K_I is not negative at the tip, because contact between them is not modelled')
    else:
        return
    doc.diagnostics.append(Diagnostic(CRACK_CLOSED, f'physics.{next(iter(doc.si["physics"]))}.{EDGE_CRACK}', text))


def warn_crack_grid(doc, mesh, solved, inputs, crack, tip):
    """``W-CRACK-GRID`` where the grid is too coarse for the K_I of the document's edge crack."""
    from physmat.units import Diagnostic
    nu, plane = float(inputs['poisson_ratio']), inputs['plane']
    error = crack_error_estimate(mesh, solved.stress, crack, tip, poisson_ratio=nu, plane=plane)
    if not error > CRACK_ERROR_WARNED:
        return
    cells, _size = shorter_side_of_tip(crack)
    times = int(np.ceil(error / CRACK_ERROR_AIM))
    nx, ny = (times * int(n) for n in crack['grid'])
    much = f'by about {100 * error:.2g} %' if error < 0.5 else 'by about half or more'
    text = (f'K_I at the crack tip is off {much}, nearly always too low, and J twice as far: the shorter of the crack '
            f'and the width ahead of it has {cells} cell{"s" * (cells > 1)}. ')
    if plane == 'strain' and nu > 0.4:
        text += f'These triangles are also too stiff in plane strain at a poisson_ratio of {nu:g}'
        text += '. ' if doc.si['mesh'].get('cell_diagonals') == 'alternating' else '; mesh.cell_diagonals "alternating" helps. '
    text += f'About [{nx}, {ny}] should bring the error below 5 %; double it to check, above all when the crack is not simply pulled open'
    if 2 * nx * ny > MAX_TRIANGLES:
        text += (f', but the limit is {MAX_TRIANGLES:,} triangles: shorten the body along the load where the ends do not '
                 'matter, or do not use these values')
    doc.diagnostics.append(Diagnostic(CRACK_GRID, 'mesh.subdivision_count', text))


# -- validation (format 0.3) ----------------------------------------------------------------------

def rigid_modes_fixed(fixed):
    """Whether side-constant constraints hold all three planar rigid-body motions.

    ``fixed`` holds (side, component) keys. A rigid motion is u = (a - t*y, b + t*x).
    Fixing x on left or right (y varies along the side) or y on bottom or top
    kills the rotation t; so does fixing x on both bottom and top, or y on both
    left and right. Fixing only x on one horizontal side and y on one vertical
    side leaves a hinge about their corner, and is refused.
    """
    x_sides = {side for side, c in fixed if c == 'x'}
    y_sides = {side for side, c in fixed if c == 'y'}
    if not x_sides or not y_sides:
        return False
    return bool(x_sides & {'left', 'right'} or y_sides & {'bottom', 'top'}
                or {'bottom', 'top'} <= x_sides or {'left', 'right'} <= y_sides)


def entry_03(doc):
    """``(name, SI entry, path, kind)`` of the one physics entry."""
    doc.sole_physics()
    name, p = next(iter(doc.si['physics'].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse('physics: name must be an identifier', f'physics.{name}')
    return name, p, f'physics.{name}', p['type']


def vector_03(value, path, key):
    """A [x, y] vector (a traction or the body force): exactly two entries."""
    if len(value) != 2:
        _refuse(f'{path}: {key} is a global [x, y] vector of two entries' + (
            '; for a normal load on a region boundary use gauge_pressure' if key == 'traction' else ''), path,
            'E-VALUE-FORM')
    return [float(v) for v in value]


def displacement_components_03(p, path):
    """Each prescribed_displacement entry fixes x and/or y (the reader refused other components)."""
    for tag, components in p['prescribed_displacement'].items():
        if not components:
            _refuse(f'{path}.prescribed_displacement.{tag}: expected x and/or y',
                    f'{path}.prescribed_displacement.{tag}', 'E-KEY-MISSING')


def default_traction_free_03(doc, name, p, sides, h=None):
    """``I-DEFAULT-BOUNDARY`` for each exterior side that no displacement, traction or gauge
    pressure names: it is traction free."""
    from physmat.units import Diagnostic
    from ._unheld_boundaries import open_boundaries
    named = set(p['prescribed_displacement']) | set(p.get('traction', {})) | set(p.get('gauge_pressure', {}))
    for side, what in open_boundaries(h, sides, named, 'side'):
        where = f'physics.{name}.traction.{side}'
        doc.diagnostics.append(Diagnostic('I-DEFAULT-BOUNDARY', where, f'{what} has no condition: it is '
                                          'traction free (traction ["0 Pa", "0 Pa"])'))


def single_study_03(doc, kind):
    if doc.si['study'] != {'type': 'single'}:
        _refuse(f'study: {kind} supports only {{"type": "single"}}', 'study.type')
    if doc.si['results'].get('plots'):
        _refuse(f'results.plots: {kind} is headless; plots=true is not supported', 'results.plots')


def validate_rectangle_03(doc):
    """The two kinds on a rectangle (flat, or a homogeneous version 1 component, D-1): the checks
    of today's contract on SI values."""
    name, p, path, kind = entry_03(doc)
    thermal = kind == THERMOELASTIC
    required = ['youngs_modulus', 'poisson_ratio']
    if thermal:
        required += ['linear_expansion_coefficient', 'thermal_conductivity', 'prescribed_temperature']
    homogeneous = ('youngs_modulus, poisson_ratio, linear_expansion_coefficient and thermal_conductivity are '
                   'homogeneous' if thermal else 'youngs_modulus and poisson_ratio are homogeneous')
    rectangle_03(doc, kind, tuple(required), noun='mechanics', homogeneous=homogeneous)
    nx, ny = doc.si['mesh']['subdivision_count']
    if 2*nx*ny > MAX_TRIANGLES:
        _refuse(f'mesh.subdivision_count: at most {MAX_TRIANGLES} triangles supported', 'mesh.subdivision_count',
                'E-DOMAIN')
    single_study_03(doc, kind)
    if p.get('gauge_pressure') is not None:
        _refuse(f'{path}.gauge_pressure: a rectangle takes no gauge pressure; give a traction, or use a region '
                'document (whose boundaries take gauge_pressure)', f'{path}.gauge_pressure')
    if not p['youngs_modulus'] > 0:
        _refuse('youngs_modulus: expected a positive modulus', f'{path}.youngs_modulus', 'E-DOMAIN')
    body = p.get('body_force_density')
    if body is not None:
        vector_03(body, f'{path}.body_force_density', 'body_force_density')
    displacement = p['prescribed_displacement']
    extra = sorted(set(displacement) - set(SIDES))
    if extra:
        _refuse(f'{path}.prescribed_displacement.{extra[0]}: a rectangle takes the sides {list(SIDES)}',
                f'{path}.prescribed_displacement.{extra[0]}', 'E-SELECTION-UNKNOWN')
    displacement_components_03(p, path)
    fixed = {(side, c): v for side, components in displacement.items() for c, v in components.items()}
    for a in ('left', 'right'):
        for b in ('bottom', 'top'):
            for c in COMPONENTS:
                if (a, c) in fixed and (b, c) in fixed and fixed[a, c] != fixed[b, c]:
                    _refuse(f'{path}.prescribed_displacement: conflicting {c} displacement at the {a}/{b} corner',
                            f'{path}.prescribed_displacement.{b}.{c}')
    if not rigid_modes_fixed(fixed):
        _refuse(f'{path}.prescribed_displacement: constraints leave a rigid-body motion free; fix x and y, and '
                'block rotation (x on left/right, y on bottom/top, x on both bottom and top, or y on both left and '
                f'right){CLAMPS}', f'{path}.prescribed_displacement')
    traction = p.get('traction', {})
    extra = sorted(set(traction) - set(SIDES))
    if extra:
        _refuse(f'{path}.traction.{extra[0]}: a rectangle takes the sides {list(SIDES)}',
                f'{path}.traction.{extra[0]}', 'E-SELECTION-UNKNOWN')
    for side, vector in traction.items():
        t = vector_03(vector, f'{path}.traction.{side}', 'traction')
        for i, c in enumerate(COMPONENTS):
            if (side, c) in fixed and t[i] != 0:
                _refuse(f'{path}.traction.{side}: nonzero {c} traction on a side whose {c} displacement is '
                        'prescribed', f'{path}.traction.{side}')
    default_traction_free_03(doc, name, p, SIDES)
    if not thermal:
        validate_crack_03(doc, path, p)
        rectangle_mesh_check.validate(doc)
        return
    if not p['thermal_conductivity'] > 0:
        _refuse('thermal_conductivity: expected a positive conductivity', f'{path}.thermal_conductivity', 'E-DOMAIN')
    temperatures = p['prescribed_temperature']
    extra = sorted(set(temperatures) - set(SIDES))
    if extra:
        _refuse(f'{path}.prescribed_temperature.{extra[0]}: a rectangle takes the sides {list(SIDES)}',
                f'{path}.prescribed_temperature.{extra[0]}', 'E-SELECTION-UNKNOWN')
    for a in ('left', 'right'):
        for b in ('bottom', 'top'):
            if a in temperatures and b in temperatures and temperatures[a] != temperatures[b]:
                _refuse(f'{path}.prescribed_temperature: conflicting corner temperatures on {a}/{b}',
                        f'{path}.prescribed_temperature.{b}')
    _flux, convection = natural_conditions_03(p, path, temperatures)
    if not temperatures and not any(h > 0 for h, _ in convection.values()):
        _refuse(f'{path}: requires a prescribed-temperature or positive-convection anchor; pure Neumann is '
                'unsupported', f'{path}.prescribed_temperature', 'E-KEY-MISSING')
    from .thermal_regions import default_boundaries_03
    default_boundaries_03(doc, name, p, SIDES)
    rectangle_mesh_check.validate(doc)


def validate_mechanics(doc):
    """Format 0.3 rectangles and regions. A format 0.2 document is refused by name."""
    if doc.si is None:
        raise DocumentError(_FORMAT_02, path='openphysics', code='E-FORMAT')
    from .mechanics_regions import is_region_mechanics, validate_region_mechanics
    if is_region_mechanics(doc.data):
        name, p = next(iter(doc.si['physics'].items()))
        if isinstance(p, dict) and p.get(EDGE_CRACK) is not None:
            _refuse(f'physics.{name}.{EDGE_CRACK}: an edge crack is cut in a rectangle document; region documents '
                    'take none in this release', f'physics.{name}.{EDGE_CRACK}')
        validate_region_mechanics(doc)
    else:
        validate_rectangle_03(doc)


# -- summary text ---------------------------------------------------------------------------------

def boundary_text_03(doc, where, p):
    """The boundary data of a mechanics entry, as written."""
    displacement = {tag: {c: _authored(doc, f'{where}.prescribed_displacement.{tag}.{c}') for c in components}
                    for tag, components in p['prescribed_displacement'].items()}
    traction = {tag: _authored(doc, f'{where}.traction.{tag}') for tag in p.get('traction', {})}
    pressure = {tag: _authored(doc, f'{where}.gauge_pressure.{tag}') for tag in p.get('gauge_pressure', {})}
    out = f'  prescribed_displacement {displacement}'
    if traction:
        out += f'; traction {traction}'
    if pressure:
        out += f'; gauge_pressure {pressure}'
    return out + '; other boundaries traction free'


def heat_text_03(doc, where, p):
    temperatures = {tag: _authored(doc, f'{where}.prescribed_temperature.{tag}') for tag in p.get('prescribed_temperature', {})}
    flux = {tag: _authored(doc, f'{where}.inward_heat_flux.{tag}') for tag in p.get('inward_heat_flux', {})}
    convection = {tag: {k: _authored(doc, f'{where}.convection.{tag}.{k}') for k in c}
                  for tag, c in p.get('convection', {}).items()}
    source = p.get('heat_source_density')
    if isinstance(source, dict):
        source_text = str({r: _authored(doc, f'{where}.heat_source_density.{r}') for r in source})
    else:
        source_text = 'none' if source is None else _authored(doc, f'{where}.heat_source_density')
    return (f'  thermal stage: stress_free_temperature {_authored(doc, where + ".stress_free_temperature")}; '
            f'prescribed_temperature {temperatures}' + (f'; inward_heat_flux {flux}' if flux else '')
            + (f'; convection {convection}' if convection else '') + f'; heat_source_density {source_text}; '
            'other boundaries insulated')


def rectangle_summary_03(doc):
    name, p, where, kind = entry_03(doc)
    thermal = kind == THERMOELASTIC
    g = rect_geometry_03(doc)[1]
    dom = ', '.join(f'{k} {g["domain"][k]}' for k in ('xmin', 'xmax', 'ymin', 'ymax'))
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f'  physics {name}: {kind}, headless single static rectangle, plane {p["plane"]}'
           + (', steady heat then prescribed-temperature mechanics' if thermal else ''),
           f'  domain {dom} ({g["length_unit"]}); subdivision_count {doc.si["mesh"]["subdivision_count"]}'
           + (f'; cell_diagonals {doc.si["mesh"]["cell_diagonals"]}' if 'cell_diagonals' in doc.si['mesh'] else '')]
    material = (f'  youngs_modulus {_authored(doc, where + ".youngs_modulus")}; poisson_ratio '
                f'{_authored(doc, where + ".poisson_ratio")}')
    if thermal:
        material += (f'; linear_expansion_coefficient {_authored(doc, where + ".linear_expansion_coefficient")}; '
                     f'thermal_conductivity {_authored(doc, where + ".thermal_conductivity")}')
    out.append(material)
    body = p.get('body_force_density')
    out.append(boundary_text_03(doc, where, p) + ('' if body is None else
                                                  f'; body_force_density {_authored(doc, where + ".body_force_density")}'))
    if thermal:
        out.append(heat_text_03(doc, where, p))
    if p.get(EDGE_CRACK) is not None:
        c = f'{where}.{EDGE_CRACK}'
        out.append(f'  edge_crack: side {p[EDGE_CRACK]["side"]}; mouth_position {_authored(doc, c + ".mouth_position")}; '
                   f'length {_authored(doc, c + ".length")}; integration_annulus_radii '
                   f'{_authored(doc, c + ".integration_annulus_radii")}; crack-tip J, K_I, K_II per annulus')
    out.append(f'  result: {kind}-result-v2; layout: {FIELD_LAYOUTS[kind]}')
    out.append('  output: SI (displacement m, strain 1, stress Pa; nodal forces N/m of depth'
               + ('; temperature K, heat rates W/m of depth)' if thermal else ')'))
    return '\n'.join(out)


def document_summary(doc):
    from .mechanics_regions import is_region_mechanics, region_mechanics_summary
    doc.validate()
    if is_region_mechanics(doc.data):
        return region_mechanics_summary(doc)
    return rectangle_summary_03(doc)


# -- solver inputs --------------------------------------------------------------------------------

def _fixed_dofs(mesh, displacement):
    """{(node, component): m} sorted by (node, component); corners agree by validation."""
    fixed = {}
    for side, components in displacement.items():
        for component, value in components.items():
            for node in mesh.boundary[side]:
                fixed[int(node), COMPONENTS.index(component)] = float(value)
    return dict(sorted(fixed.items()))


def _norm(a):
    return float(np.max(abs(np.asarray(a)), initial=0.))


def heat_view_03(doc):
    """The steady heat inputs (``views.HeatInputs``) of a validated thermoelastic rectangle: SI
    values in document order; ``inward_heat_flux`` as the outward flux ``0.0 - value`` (H1), an
    absent source as 0.0 (H8)."""
    name, p = next(iter(doc.si['physics'].items()))
    temperatures = {tag: float(v) for tag, v in p['prescribed_temperature'].items()}
    flux, convection = natural_conditions_03(p, f'physics.{name}', temperatures)
    source = p.get('heat_source_density')
    return views.HeatInputs(conductivity=float(p['thermal_conductivity']),
                            heat_source=0.0 if source is None else float(source),
                            dirichlet=temperatures, outward_flux=flux, convection=convection)


#: the heat inputs an elasticity rectangle checks its mesh with (no heat is solved)
_MESH_CHECK = views.HeatInputs(conductivity=1., heat_source=0.0, dirichlet={'left': 0.}, outward_flux={},
                               convection={})


def heat_inputs(doc, mesh):
    """The ``solve_steady_heat`` keyword arguments of a thermoelastic document on ``mesh``."""
    return boundary_kwargs(views.rectangle_mesh(doc, 'difference'), heat_view_03(doc), mesh)


def solver_inputs(doc, mesh):
    """The mechanical keyword arguments of a validated document on ``mesh``.

    For ``mechanics.elasticity2d`` these are the ``solve_elasticity`` arguments; a
    thermoelastic document adds ``stress_free_temperature`` and ``linear_expansion_coefficient``
    for ``solve_thermoelasticity``, whose temperature snapshot comes from the heat solve. Prescribed DOFs are sorted by (node, component); the
    body force is a (2,) tuple, (0.0, 0.0) when the document gives none (H8); each traction
    a global Cartesian [tx, ty] list in Pa in document order (H6). ``mesh`` must be the
    document's rectangle in metres (``build_rectangle``); the shared rectangle mesh checks run
    on it first. The values come from the document's internal SI view
    (``simcase.views.rectangle_mechanics``).
    """
    doc.sole_physics()      # one physics entry, refused by name before any mesh check
    boundary_kwargs(views.rectangle_mesh(doc, 'difference'), _MESH_CHECK, mesh)
    m = views.rectangle_mechanics(doc)
    traction = {side: [float(v) for v in vector] for side, vector in m.traction.items()}
    inputs = dict(youngs_modulus=float(m.young_modulus), poisson_ratio=float(m.poisson_ratio),
                  plane=m.plane, prescribed_displacement=_fixed_dofs(mesh, m.displacement),
                  body_force_density=tuple(float(v) for v in m.body_force),
                  traction=traction or None)
    if m.thermoelastic:
        inputs.update(stress_free_temperature=float(m.reference_temperature),
                      linear_expansion_coefficient=float(m.thermal_expansion))
    return inputs


def build_rectangle(doc):
    """The document's structured rectangle mesh in metres, nodes offset to the domain origin; the
    side lengths subtract the converted corners (views.LENGTH_FORMULAS). ``mesh.cell_diagonals`` cuts its
    cells: "one_direction" (absent) or "alternating"."""
    from galerkin import rectangle_mesh
    grid = views.rectangle_mesh(doc, 'corners')
    alternating = doc.si['mesh'].get('cell_diagonals') == 'alternating'
    mesh = rectangle_mesh(*grid.lengths, *grid.subdivisions, diagonals='alternating' if alternating else 'uniform')
    mesh.nodes += grid.origin
    return mesh


# -- results --------------------------------------------------------------------------------------

def result_arrays(mesh, solved, fixed, *, thermal, regions=None, heat=None, heat_fixed=None):
    """The saved arrays, in today's order under the registry names (bytes unchanged)."""
    arrays = {'node_coordinates': np.asarray(mesh.nodes), 'triangles': np.asarray(mesh.triangles)}
    if regions is not None:
        arrays['triangle_regions'] = np.asarray(regions)
    if heat is not None:
        for key, attr in HEAT_ARRAYS:
            arrays[key] = np.asarray(getattr(heat, attr))
        arrays['thermal_prescribed_node_ids'] = np.array(list(heat_fixed), dtype=int)
        arrays['prescribed_temperature'] = np.asarray(list(heat_fixed.values()))
    for key, attr in (THERMOELASTIC_ARRAYS if thermal else ELASTIC_ARRAYS):
        arrays[key] = np.asarray(getattr(solved, attr))
    arrays['prescribed_node_ids'] = np.array([node for node, _ in fixed], dtype=int)
    arrays['prescribed_components'] = np.array([component for _, component in fixed], dtype=int)
    arrays['prescribed_displacement'] = np.asarray(list(fixed.values()))
    return arrays


def balance_03(arrays, solved, mesh, *, thermal, heat=None, heat_fixed=None):
    """The ``balance`` values of section 5.3.3 (SI, per metre of depth; a vector as a list)."""
    free = np.ones((mesh.num_nodes, 2), dtype=bool)
    free[arrays['prescribed_node_ids'], arrays['prescribed_components']] = False
    u, reaction, residual = arrays['displacement'], arrays['reaction_force_per_depth'], arrays['residual_force_per_depth']
    # the 0.2 load: the elastic load, or external plus thermal-equivalent (no + 0: -0.0 stays -0.0)
    load = (arrays['applied_force_per_depth'] + arrays['thermal_equivalent_force_per_depth'] if thermal
            else arrays['applied_force_per_depth'])
    out = {'applied_force_per_depth': [float(v) for v in arrays['applied_force_per_depth'].sum(axis=0)]}
    if thermal:
        out['thermal_equivalent_force_per_depth'] = [float(v) for v in
                                                     arrays['thermal_equivalent_force_per_depth'].sum(axis=0)]
    out['reaction_force_per_depth'] = [float(v) for v in reaction.sum(axis=0)]
    out['force_imbalance_per_depth'] = [float(v) for v in (load+reaction).sum(axis=0)]
    out['maximum_residual_force_per_depth'] = _norm(residual[free])
    energy = float(.5*np.sum(u*(load+residual)))
    if thermal:
        out['stiffness_energy_functional_per_depth'] = energy
        out['strain_energy_per_depth'] = float(solved.strain_energy_per_depth)
    else:
        out['strain_energy_per_depth'] = energy
    out['maximum_displacement'] = float(np.max(np.hypot(u[:, 0], u[:, 1]), initial=0.))
    out['maximum_stress'] = _norm(arrays['stress'])
    if heat is not None:
        free_t = np.setdiff1d(np.arange(mesh.num_nodes), list(heat_fixed))
        source = float(heat.generated_heat_rate_per_depth.sum())
        outward = float(np.sum(-heat.reaction_heat_rate_per_depth+heat.outward_prescribed_heat_rate_per_depth
                               + heat.outward_convective_heat_rate_per_depth))
        out.update(generated_heat_rate_per_depth=source, outward_heat_rate_per_depth=outward,
                   heat_rate_imbalance_per_depth=outward-source,
                   maximum_residual_heat_rate_per_depth=_norm(heat.residual_heat_rate_per_depth[free_t]),
                   minimum_temperature=float(heat.temperature.min()),
                   maximum_temperature=float(heat.temperature.max()))
    return out


def summary_03(doc, *, result_format, field_layout, arrays, balance, timings, mesh, depth, inputs=None,
               snapshot=None, extra=None, minimum_angle=None):
    """The section 5.3.3 summary: the common envelope, the field maps, the material and load
    echoes of a rectangle (``inputs``; region documents pass theirs in ``extra``), the temperature
    snapshot, ``balance`` (value objects; with a depth, each per-depth value is followed by its
    total)."""
    import galerkin
    import scipy
    from . import __version__
    name, p, _, kind = entry_03(doc)
    vo, ta = results_common.value_object, results_common.tagged_array
    fields = {key: {'quantity': FIELDS[key][0], 'location': FIELDS[key][1], 'shape': list(a.shape),
                    'components': FIELDS[key][2]} for key, a in arrays.items()}
    maps = results_common.field_maps(fields)
    del maps['field_time_axes']                      # a static result has no time axis
    out = {'name': doc.si['name'], 'physics_name': name, 'physics_type': kind, 'status': 'solved',
           **results_common.envelope(doc, result_format=result_format, field_layout=field_layout,
                                     timing_=results_common.timing_of(timings)),
           **maps, 'plane': p['plane']}
    if inputs is not None:
        out['youngs_modulus'] = vo(inputs['youngs_modulus'], 'youngs_modulus')
        out['poisson_ratio'] = inputs['poisson_ratio']
        if kind == THERMOELASTIC:
            out['linear_expansion_coefficient'] = vo(inputs['linear_expansion_coefficient'],
                                                     'linear_expansion_coefficient')
            out['thermal_conductivity'] = vo(p['thermal_conductivity'], 'thermal_conductivity')
    out.update(extra or {})
    if kind == THERMOELASTIC:
        out['stress_free_temperature'] = vo(p['stress_free_temperature'], 'stress_free_temperature')
    if p.get('body_force_density') is not None:
        out['body_force_density'] = ta(p['body_force_density'], 'body_force_density')
    if snapshot is not None:
        out['temperature_snapshot'] = dict(mesh_hash=snapshot.mesh_hash, temperature_hash=snapshot.temperature_hash,
                                           snapshot_hash=snapshot.snapshot_hash)
    mesh_block = {'nodes': int(mesh.num_nodes), 'triangles': int(len(mesh.triangles))}
    if 'cell_diagonals' in (doc.si.get('mesh') or {}):
        mesh_block['cell_diagonals'] = doc.si['mesh']['cell_diagonals']
    if minimum_angle is not None:
        mesh_block['minimum_triangle_angle'] = vo(minimum_angle, 'minimum_triangle_angle')
    values = {key: ta(value, key) if isinstance(value, list) else vo(value, key) for key, value in balance.items()}
    results_common.add_depth_totals(values, depth)
    out.update({'mesh': mesh_block, 'study': {'type': 'single'}, 'balance': values,
                'software_versions': dict(simcase=__version__, galerkin=galerkin.__version__, numpy=np.__version__,
                                          scipy=scipy.__version__)})
    results_common.dumps_summary(out)                # finite JSON only
    return out


class MechanicsRunResult:
    """Owned numeric evidence. Public field/summary access returns independent copies."""

    def __init__(self, doc, arrays, metadata, log):
        self.doc = doc.copy()
        self.doc.validate()
        self._document_json = self.doc.canonical_json(separators=(', ', ': '))
        self._arrays = {k: np.array(v, copy=True) for k, v in arrays.items()}
        for key, array in self._arrays.items():
            if array.dtype.kind not in 'iuf' or not np.isfinite(array).all():
                raise ValueError(f'{key}: expected finite real numeric array')
            array.setflags(write=False)
        results_common.dumps_summary(metadata)           # finite JSON only
        self._metadata = copy.deepcopy(metadata)
        self._log = tuple(log)

    @property
    def fields(self):
        return {k: a.copy() for k, a in self._arrays.items()}

    @property
    def result_format(self):
        return self._metadata['result_format']

    @property
    def field_layout(self):
        return self._metadata['field_layout']

    def summary(self):
        if self.doc.canonical_json(separators=(', ', ': ')) != self._document_json:
            raise ValueError('mechanics result document changed after the solve; run again')
        return copy.deepcopy(self._metadata)

    def save(self, outdir):
        summary = self.summary()
        encoded = results_common.dumps_summary(summary).encode('utf-8')
        owned = _OwnedOutput(outdir)
        try:
            owned.write('.incomplete', lambda f: f.write(b'incomplete mechanics result\n'))
            owned.write('model.json', lambda f: f.write(model_bytes_03(self.doc)))
            owned.write('log.txt', lambda f: f.write(('\n'.join(self._log)+'\n').encode('utf-8')))
            if self.doc.si['results']['save_fields']:
                arrays = dict(self._arrays, result_format=summary['result_format'],
                              field_layout=summary['field_layout'], metadata_json=results_common.metadata_json(summary))
                owned.write('fields.npz', lambda f: np.savez_compressed(f, **arrays))
            owned.write('summary.json', lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def solve_03(mesh, inputs, heat_args, thermal, label=None, *, temperature=None, doc=None):
    """Solve the heat stage (thermoelastic) and the mechanical stage on ``mesh``; returns
    ``(solved, heat, snapshot)``. ``label`` prefixes a solver refusal with the physics entry
    (region documents). The heat solve's ``W-CONVECTION-CORNER`` goes to ``doc``."""
    from galerkin.elasticity import solve_elasticity
    from galerkin.thermal import solve_steady_heat
    from galerkin.thermoelasticity import freeze_temperature, solve_thermoelasticity
    heat = snapshot = None
    try:
        if thermal:
            if temperature is None:
                heat = solve_steady_heat(mesh, **views.galerkin_heat_arguments(heat_args))
                temperature = heat.temperature
                if doc is not None:
                    from . import convection_corner
                    convection_corner.flag(doc, mesh, views.galerkin_heat_arguments(heat_args), temperature)
            snapshot = freeze_temperature(mesh, temperature=temperature)
            solved = solve_thermoelasticity(mesh, snapshot, **inputs)
        else:
            solved = solve_elasticity(mesh, **inputs)
    except (ValueError, RuntimeError) as exc:
        if label is None:
            raise
        raise ValueError(f'{label}: {exc}') from exc
    return solved, heat, snapshot


def note_limits(doc, mesh, solved, inputs, snapshot, where):
    """``W-P1-LOCKING`` when the solution's own stress says that its linear triangles are too stiff, and
    ``W-SMALL-STRAIN``; returns the time of a second solve (``_small_strain.note_stretching``)."""
    from . import _small_strain, _stiff_cells
    scale = 0.0 if snapshot is None else _stiff_cells.thermal_stress(inputs, snapshot.temperature)
    _stiff_cells.note(doc, mesh, solved, inputs, where, 'second-order triangles in Python (galerkin, element_order=2)',
                      plane=inputs['plane'], scale=scale)
    _small_strain.note_cells(doc, mesh.nodes, mesh.triangles, solved.displacement,
                             instead='a 3D body of mechanics.hyperelasticity3d, which follows large deformation')
    if snapshot is None:
        return _small_strain.note_stretching(doc, mesh, solved.displacement, inputs, plane=inputs['plane'])
    return {}


def _solved_for_check(mesh, arrays, crack_tip, inputs):
    from .rectangle_mesh_check import Solved
    stress, zz = np.asarray(arrays['stress']), arrays.get('stress_zz')
    if zz is None:                                       # an elasticity result: from the plane's own law
        nu = inputs['poisson_ratio']
        if isinstance(nu, dict):
            nu = np.array([nu[r] for r in mesh.region_names])[np.asarray(mesh.regions)]
        zz = nu * (stress[:, 0] + stress[:, 1]) if inputs['plane'] == 'strain' else np.zeros(len(stress))
    return Solved(mesh, arrays.get('temperature'), arrays.get('reaction_heat_rate_per_depth'), arrays['displacement'],
                  arrays['reaction_force_per_depth'], crack_tip, arrays.get('heat_flux'), stress, zz)


def _solve_for_check(doc):
    """One more run of a rectangle document, for ``results.mesh_check``."""
    result = run_mechanics(doc, verbose=False)
    fields = result.fields
    crack = crack_geometry(result.doc)
    mesh = build_rectangle(result.doc)
    if crack is not None:
        mesh = cut_edge_crack(mesh, crack)[0]
    return _solved_for_check(mesh, fields, result.summary().get('crack_tip'), solver_inputs(result.doc, build_rectangle(result.doc)))


def run_mechanics(doc, verbose=True, *, mesh_limits=None):
    from .mechanics_regions import is_region_mechanics, run_region_mechanics
    if is_region_mechanics(doc.data):
        return run_region_mechanics(doc, verbose=verbose, mesh_limits=mesh_limits)
    doc.validate()
    doc = doc.copy()
    doc.validate()
    name, p, _, kind = entry_03(doc)
    thermal = kind == THERMOELASTIC
    start = time.perf_counter()
    mesh = build_rectangle(doc)
    inputs = solver_inputs(doc, mesh)
    heat_args = heat_inputs(doc, mesh) if thermal else None
    crack = None if thermal else crack_geometry(doc)
    if crack is not None:
        mesh, tip = cut_edge_crack(mesh, crack)
    mesh_time = time.perf_counter()-start
    start = time.perf_counter()
    solved, heat, snapshot = solve_03(mesh, inputs, heat_args, thermal, doc=doc)
    extra = None
    if crack is not None:
        extra = {'crack_tip': crack_tip_block(mesh, solved, inputs, crack, tip)[1]}
        warn_crack_grid(doc, mesh, solved, inputs, crack, tip)
        warn_crack_closed(doc, extra['crack_tip'], solved.displacement, crack)
    solve_time = time.perf_counter()-start
    checked = note_limits(doc, mesh, solved, inputs, snapshot, 'mesh.subdivision_count')
    fixed = inputs['prescribed_displacement']
    arrays = result_arrays(mesh, solved, fixed, thermal=thermal, heat=heat,
                           heat_fixed=None if heat_args is None else heat_args['dirichlet'])
    balance = balance_03(arrays, solved, mesh, thermal=thermal, heat=heat,
                         heat_fixed=None if heat_args is None else heat_args['dirichlet'])
    check = None
    if rectangle_mesh_check.asked(doc):
        own = _solved_for_check(mesh, arrays, (extra or {}).get('crack_tip'), inputs)
        check = rectangle_mesh_check.run(doc, own, _solve_for_check, inputs=inputs, kind_limit=MAX_TRIANGLES,
                                         crack_steps=0 if crack is None else crack['steps'])
        extra = {**(extra or {}), 'mesh_check': check.summary()}
    metadata = summary_03(doc, result_format=kind+'-result-v2', field_layout=FIELD_LAYOUTS[kind], arrays=arrays,
                          balance=balance, timings={'mesh': mesh_time, 'solve': solve_time, **checked}, mesh=mesh,
                          depth=rect_geometry_03(doc)[2], inputs=inputs, snapshot=snapshot, extra=extra)
    printed = [doc.summary(), solved_line(mesh, balance, thermal)]
    printed += note_time(checked)
    if crack is not None:
        printed.append(crack_line(extra['crack_tip']))
    if check is not None:
        printed.append('mesh check: ' + check.statement())
    if verbose:
        print('\n'.join(printed))
    return MechanicsRunResult(doc, arrays, metadata, log_lines_03(doc, printed))


def crack_line(block):
    """The log line of the crack-tip values, one annulus after another."""
    rows = zip(block['integration_annulus_radii']['values'], block['j_integral']['values'],
               block['opening_stress_intensity_factor']['values'], block['sliding_stress_intensity_factor']['values'])
    return 'Crack tip at {} m: '.format(block['position']['values']) + '; '.join(
        f'annulus ({a:.6g} m, {b:.6g} m): j_integral {j:.12g} N/m, K_I {k1:.12g} N/m^(3/2), K_II {k2:.12g} N/m^(3/2)'
        for (a, b), j, k1, k2 in rows)


def solved_line(mesh, balance, thermal):
    line = (f'Solved {mesh.num_nodes} nodes, {mesh.num_triangles} triangles; maximum_displacement '
            f'{balance["maximum_displacement"]:.12g} m, strain_energy_per_depth '
            f'{balance["strain_energy_per_depth"]:.12g} J/m (J per metre of depth)')
    if thermal:
        line += (f'\nTemperature {balance["minimum_temperature"]:.12g} K to {balance["maximum_temperature"]:.12g} K; '
                 f'outward_heat_rate_per_depth {balance["outward_heat_rate_per_depth"]:.12g} W/m')
    return line


def _accepts_mesh_limits(data):
    """Region documents take mesh limits (simcase.mesh_limits); rectangle documents do not."""
    from .mechanics_regions import is_region_mechanics
    return is_region_mechanics(data)


def _coupling_prepare(doc, name):
    from .thermal_regions import prepare_coupled_region
    return prepare_coupled_region(doc.views[name])


def _coupling_solve(state, inputs, verbose):
    from .mechanics_regions import run_region_mechanics
    field = inputs.get('temperature')
    temperature = None if field is None else field.values
    return run_region_mechanics(state.view, verbose, prepared=state, temperature=temperature), {}


def _coupling_check(view, name, coupled, materials):
    from physmat.units import Diagnostic
    from .mechanics_regions import is_region_mechanics
    if not is_region_mechanics(view.data):
        yield Diagnostic('E-CONTRACT', f'physics.{name}', 'coupled mechanics requires planar 2D region geometry')


def _coupling():
    from .multiphysics import CouplingHook
    return CouplingHook(prepare=_coupling_prepare, solve=_coupling_solve, check=_coupling_check,
                        ignored_mesh_keys=frozenset({'grading'}), outputs=frozenset(),
                        types=frozenset({THERMOELASTIC}))


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name='mechanics', types=frozenset(TYPES), precedence=15,
    validate=validate_mechanics, run=run_mechanics, summary=document_summary,
    result_types=(MechanicsRunResult,), fresh_output=True,
    stage_refusal='{stage} is an EM stage; use run(document) for mechanics physics',
    accepts_mesh_limits=_accepts_mesh_limits, slots=mechanics_slots(), coupling=_coupling()))
