# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Headless transient heat adapter and versioned, numeric history output.

Output directories require caller-exclusive access through save and cleanup.
Observed replacements are preserved; this is not atomic protection against
external writers replacing a pathname between an ownership check and use.
"""
from dataclasses import dataclass, field
import time

import numpy as np

from . import results_common, views
from .schema import DocumentError
from .thermal import (_OwnedOutput, log_lines_03, model_bytes_03, refuse_format_02,
                      require_fresh_output, strict_series, strict_timing, strict_value)
from .steady_boundary_contract import (
    FORMS_03, OUTWARD_SIGN_03, REACTION_SIGN_03, rect_geometry_03, has_natural_conditions_03, heat_slots,
)
from .transient_thermal_contract import (
    PHYSICS, V1_03, V2_03, transient_solver_inputs,
    transient_thermal_summary, validate_transient_rectangle_03,
)
from .heat_range import add_range_note, add_time_note
from .registry import PhysicsKind, register


_FIELD_SPEC = {
    'nodes_m': ('m', 'nodes', 'static'),
    'triangles': ('1', 'triangle_connectivity', 'static'),
    'time_s': ('s', 'requested_times', 'time_s'),
    'temperature_k': ('K', 'nodes', 'time_s'),
    'heat_flux_w_m2': ('W/m^2', 'triangle_centroids', 'time_s'),
    'source_load_w_per_m': ('W/m', 'nodes', 'time_s'),
    'reaction_w_per_m': ('W/m', 'nodes', 'time_s[1:]'),
    'residual_w_per_m': ('W/m', 'nodes', 'time_s[1:]'),
    'storage_rate_w_per_m': ('W/m', 'nodes', 'time_s[1:]'),
    'heat_content_j_per_m': ('J/m', 'domain', 'time_s'),
    'quadratic_functional_jk_per_m': ('J K/m', 'domain', 'time_s'),
    'dirichlet_node_ids': ('1', 'dirichlet_nodes', 'static'),
    'dirichlet_temperatures_k': ('K', 'dirichlet_nodes', 'time_s'),
}
# Added by the boundary layout V2_03 (inward_heat_flux or convection present): the
# engine's per-step prescribed outward load G and convective outward C_n=H*T_n-B.
_BOUNDARY_FIELD_SPEC = {
    'prescribed_outward_load_w_per_m': ('W/m', 'nodes', 'time_s[1:]'),
    'convective_outward_w_per_m': ('W/m', 'nodes', 'time_s[1:]'),
}


# Format 0.3 rectangle results: the same arrays under registry names (bytes unchanged).
ARRAY_NAMES_03 = {
    'nodes_m': 'node_coordinates', 'triangles': 'triangles', 'time_s': 'time', 'temperature_k': 'temperature',
    'heat_flux_w_m2': 'heat_flux', 'source_load_w_per_m': 'generated_heat_rate_per_depth',
    'reaction_w_per_m': 'reaction_heat_rate_per_depth', 'residual_w_per_m': 'residual_heat_rate_per_depth',
    'storage_rate_w_per_m': 'heat_storage_rate_per_depth', 'heat_content_j_per_m': 'stored_heat_per_depth',
    'quadratic_functional_jk_per_m': 'thermal_energy_functional_per_depth',
    'dirichlet_node_ids': 'prescribed_node_ids', 'dirichlet_temperatures_k': 'prescribed_temperature',
    'prescribed_outward_load_w_per_m': 'outward_prescribed_heat_rate_per_depth',
    'convective_outward_w_per_m': 'outward_convective_heat_rate_per_depth'}
_SOLUTION_03 = {new: old for old, new in ARRAY_NAMES_03.items()}
#: array name -> (registry quantity or None (structural), location, time axis or None, components)
FIELDS_03 = {
    'node_coordinates': ('node_coordinates', 'nodes', None, ['x', 'y']),
    'triangles': (None, 'triangle_connectivity', None, None),
    'time': ('time', 'requested_times', 'time', None),
    'temperature': ('temperature', 'nodes', 'time', None),
    'heat_flux': ('heat_flux', 'triangle_centroids', 'time', ['x', 'y']),
    'generated_heat_rate_per_depth': ('generated_heat_rate_per_depth', 'nodes', 'time', None),
    'reaction_heat_rate_per_depth': ('reaction_heat_rate_per_depth', 'nodes', 'time[1:]', None),
    'residual_heat_rate_per_depth': ('residual_heat_rate_per_depth', 'nodes', 'time[1:]', None),
    'heat_storage_rate_per_depth': ('heat_storage_rate_per_depth', 'nodes', 'time[1:]', None),
    'stored_heat_per_depth': ('stored_heat_per_depth', 'domain', 'time', None),
    'thermal_energy_functional_per_depth': ('thermal_energy_functional_per_depth', 'domain', 'time', None),
    'prescribed_node_ids': (None, 'prescribed_nodes', None, None),
    'prescribed_temperature': ('prescribed_temperature', 'prescribed_nodes', 'time', None),
    'outward_prescribed_heat_rate_per_depth': ('outward_prescribed_heat_rate_per_depth', 'nodes', 'time[1:]', None),
    'outward_convective_heat_rate_per_depth': ('outward_convective_heat_rate_per_depth', 'nodes', 'time[1:]', None)}
BALANCE_EQUATION_03 = ('sum(heat_storage_rate_per_depth) = sum(generated_heat_rate_per_depth at the step end) + '
                       'sum(reaction_heat_rate_per_depth)')
BOUNDARY_BALANCE_EQUATION_03 = (BALANCE_EQUATION_03 + ' - sum(outward_prescribed_heat_rate_per_depth) - '
                                'sum(outward_convective_heat_rate_per_depth)')
NATURAL_CONDITION_03 = ('q.n = -inward_heat_flux + h (T - ambient_temperature) on the selected sides; '
                        'time-independent')
STORED_HEAT_DEFINITION_03 = 'stored_heat_per_depth = 1^T M T; J/m, zero at 0 K'
FUNCTIONAL_DEFINITION_03 = 'thermal_energy_functional_per_depth = 0.5 T^T M T; J K/m; not stored heat'


@dataclass(frozen=True)
class TransientThermalRunResult:
    """Existing solver's owned read-only histories, plus a document snapshot.

    No interpolation, clamping, normalization or initial projection is applied.
    Full history memory remains O(Nt*(N+M)); save makes validation copies.
    Arrays are structurally revalidated before save, not re-solved or certified.
    The copied document is bound to its construction-time JSON snapshot: later
    value edits, including name/results, are refused. Set options before run.
    This detects ordinary document mutation, not hostile object reconstruction.
    A document with ``inward_heat_flux`` or ``convection`` saves the pair
    ``V2_03`` with two more per-step arrays; every other document saves ``V1_03``.
    """
    doc: object
    solution: object
    timings: dict
    log: tuple
    _document_json: str = field(init=False, repr=False, compare=False)

    def __post_init__(self):
        # Keep the existing input-lifetime guarantee for direct construction too.
        doc = self.doc.copy()
        doc.validate()
        object.__setattr__(self, 'doc', doc)
        object.__setattr__(self, '_document_json', self._current_document_json())

    def _current_document_json(self):
        try:
            return self.doc.canonical_json(separators=(',', ':'))
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError('transient result document must remain finite JSON') from exc

    def _validate_document_snapshot(self):
        # No re-interpretation of old solver histories using a newer model.
        if self._current_document_json() != self._document_json:
            raise ValueError('transient result document changed after run; rerun the model')

    @property
    def boundary_enabled(self):
        """True when the document selects the boundary pair ``V2_03`` (key presence)."""
        return has_natural_conditions_03(next(iter(self.doc.si['physics'].values())))

    # Saved identifiers; the region-document result overrides them with its own.
    @property
    def result_format(self):
        return (V2_03 if self.boundary_enabled else V1_03)[0]

    @property
    def field_layout(self):
        return (V2_03 if self.boundary_enabled else V1_03)[1]

    def _field_spec(self):
        return {**_FIELD_SPEC, **_BOUNDARY_FIELD_SPEC} if self.boundary_enabled else _FIELD_SPEC

    def __getattr__(self, name):
        if name.startswith('_') or name in ('doc', 'solution'):
            raise AttributeError(name)
        old = _SOLUTION_03.get(name)
        if old is not None and (old in _FIELD_SPEC or (old in _BOUNDARY_FIELD_SPEC and self.boundary_enabled)):
            return views.heat_field(self.solution, name)
        if name in _FIELD_SPEC or name in _BOUNDARY_FIELD_SPEC:
            raise AttributeError(f'{name} is the format 0.2 name; read {ARRAY_NAMES_03[name]}')
        raise AttributeError(name)

    @property
    def mesh_nodes_m(self):
        raise AttributeError('mesh_nodes_m is the format 0.2 name; read node_coordinates')

    @property
    def mesh_triangles(self):
        return self.solution.triangles

    def _raw_arrays(self):
        return {ARRAY_NAMES_03[key]: a for key, a in self._checked_arrays().items()}

    def _checked_arrays(self):
        # Freeze the values used by this save before writing any artifact.
        spec = self._field_spec()
        # simcase's own array keys; galerkin's planar field of each is its format 0.3 name
        arrays = {key: np.array(views.heat_field(self.solution, ARRAY_NAMES_03[key]), copy=True) for key in spec}
        for key, a in arrays.items():
            if a.dtype.kind not in 'iuf' or not np.isfinite(a).all():
                raise ValueError(f'transient raw array {key}: expected finite real numeric values')
        nodes, tri, times, fixed = (arrays[k] for k in
                                   ('nodes_m', 'triangles', 'time_s', 'dirichlet_node_ids'))
        if nodes.ndim != 2 or nodes.shape[1] != 2 or len(nodes) < 3:
            raise ValueError('transient nodes_m: expected (N,2) SI coordinates')
        if tri.ndim != 2 or tri.shape[1] != 3 or not len(tri) or tri.dtype.kind not in 'iu':
            raise ValueError('transient triangles: expected integer (M,3)')
        if np.any(tri < 0) or np.any(tri >= len(nodes)):
            raise ValueError('transient triangle indices outside mesh')
        if fixed.ndim != 1 or fixed.dtype.kind not in 'iu':
            raise ValueError('transient dirichlet_node_ids: expected integer (D,)')
        if (np.any(fixed < 0) or np.any(fixed >= len(nodes))
                or (len(fixed) > 1 and np.any(fixed[1:] <= fixed[:-1]))):
            raise ValueError('transient Dirichlet indices must be valid, unique and sorted')
        with np.errstate(over='ignore', invalid='ignore'):
            steps = np.diff(times) if times.ndim == 1 else np.array([])
        if (times.ndim != 1 or len(times) < 2 or np.any(times < 0)
                or not np.isfinite(steps).all() or np.any(steps <= 0)):
            raise ValueError('transient time_s: require nonnegative strictly increasing finite times/dt')
        n, m, nt, d = len(nodes), len(tri), len(times), len(fixed)
        shapes = {'temperature_k': (nt, n), 'heat_flux_w_m2': (nt, m, 2),
                  'source_load_w_per_m': (nt, n), 'reaction_w_per_m': (nt-1, n),
                  'residual_w_per_m': (nt-1, n), 'storage_rate_w_per_m': (nt-1, n),
                  'heat_content_j_per_m': (nt,), 'quadratic_functional_jk_per_m': (nt,),
                  'dirichlet_temperatures_k': (nt, d)}
        for key in _BOUNDARY_FIELD_SPEC:
            if key in spec:
                shapes[key] = (nt-1, n)
        for key, shape in shapes.items():
            if arrays[key].shape != shape:
                raise ValueError(f'transient raw array {key}: expected shape {shape}')
        with np.errstate(over='ignore', invalid='ignore'):
            v = nodes[tri][:, 1:]-nodes[tri][:, :1]
            det = v[:, 0, 0]*v[:, 1, 1]-v[:, 0, 1]*v[:, 1, 0]
        if not np.isfinite(det).all() or np.any(det <= 0):
            raise ValueError('transient triangles must be finite, nondegenerate and CCW')
        # No extra nonnegative-K rule: the linear engine explicitly allows it.
        return arrays

    def _summary_03(self, arrays):
        self._validate_document_snapshot()
        doc = self.doc
        doc.validate()
        name, p = next(iter(doc.si['physics'].items()))
        times = arrays['time']
        if not np.array_equal(times, np.asarray(doc.si['study']['time'])):
            raise ValueError('transient result time does not match the document')
        for value, expected, label in (
                (self.solution.thermal_conductivity, p['thermal_conductivity'], 'thermal_conductivity'),
                (self.solution.volumetric_heat_capacity, p['volumetric_heat_capacity'],
                 'volumetric_heat_capacity')):
            if not np.isfinite(value) or value <= 0 or value != expected:
                raise ValueError(f'transient result {label} does not match the document')
        source = arrays['generated_heat_rate_per_depth'].sum(axis=1)
        storage = arrays['heat_storage_rate_per_depth'].sum(axis=1)
        reaction = arrays['reaction_heat_rate_per_depth'].sum(axis=1)
        boundary = self.boundary_enabled
        if boundary:
            # Returned engine terms: storage_n = f_n + reaction_n - G - C_n.
            prescribed = arrays['outward_prescribed_heat_rate_per_depth'].sum(axis=1)
            convective = arrays['outward_convective_heat_rate_per_depth'].sum(axis=1)
            outward = prescribed+convective-reaction
            defect = storage-source[1:]-reaction+prescribed+convective
        else:
            outward, defect = -reaction, storage-source[1:]-reaction
        vo, ta = strict_value, strict_series
        fields = {key: {'quantity': FIELDS_03[key][0], 'location': FIELDS_03[key][1], 'shape': list(a.shape),
                        'time_axis': FIELDS_03[key][2], 'components': FIELDS_03[key][3]}
                  for key, a in arrays.items()}
        result = {
            'name': doc.si['name'], 'physics_name': name, 'physics_type': PHYSICS,
            **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                      timing_=strict_timing(self.timings)),
            **results_common.field_maps(fields),
            'mesh': {'nodes': len(arrays['node_coordinates']), 'triangles': len(arrays['triangles'])},
            'study': {'type': 'transient', 'time': ta(times.tolist(), 'time')},
            'thermal_conductivity': vo(p['thermal_conductivity'], 'thermal_conductivity'),
            'volumetric_heat_capacity': vo(p['volumetric_heat_capacity'], 'volumetric_heat_capacity')}
        if 'heat_source_density' in p:
            result['heat_source_density'] = vo(p['heat_source_density'], 'heat_source_density')
        result.update({
            'prescribed_nodes': len(arrays['prescribed_node_ids']),
            'minimum_temperature': ta(arrays['temperature'].min(axis=1).tolist(), 'minimum_temperature'),
            'maximum_temperature': ta(arrays['temperature'].max(axis=1).tolist(), 'maximum_temperature'),
            'generated_heat_rate_per_depth': ta(source.tolist(), 'generated_heat_rate_per_depth'),
            'heat_storage_rate_per_depth': ta(storage.tolist(), 'heat_storage_rate_per_depth'),
            'outward_heat_rate_per_depth': ta(outward.tolist(), 'outward_heat_rate_per_depth'),
            'heat_rate_imbalance_per_depth': ta(defect.tolist(), 'heat_rate_imbalance_per_depth'),
            'stored_heat_per_depth': ta(arrays['stored_heat_per_depth'].tolist(), 'stored_heat_per_depth'),
            'thermal_energy_functional_per_depth': ta(arrays['thermal_energy_functional_per_depth'].tolist(),
                                                      'thermal_energy_functional_per_depth')})
        if boundary:
            result.update({
                'inward_heat_flux': {tag: vo(v, 'inward_heat_flux') for tag, v in p.get('inward_heat_flux', {}).items()},
                'convection': {tag: {'heat_transfer_coefficient': vo(c['heat_transfer_coefficient'],
                                                                     'heat_transfer_coefficient'),
                                     'ambient_temperature': vo(c['ambient_temperature'], 'ambient_temperature')}
                               for tag, c in p.get('convection', {}).items()},
                'outward_prescribed_heat_rate_per_depth': ta(prescribed.tolist(),
                                                             'outward_prescribed_heat_rate_per_depth'),
                'outward_convective_heat_rate_per_depth': ta(convective.tolist(),
                                                             'outward_convective_heat_rate_per_depth'),
                'outward_reaction_heat_rate_per_depth': ta((-reaction).tolist(),
                                                           'outward_reaction_heat_rate_per_depth'),
                'reaction_sign': REACTION_SIGN_03, 'outward_sign': OUTWARD_SIGN_03,
                'balance_equation': BOUNDARY_BALANCE_EQUATION_03, 'natural_condition': NATURAL_CONDITION_03})
        else:
            result.update({'reaction_sign': REACTION_SIGN_03, 'balance_equation': BALANCE_EQUATION_03})
        result.update({'heat_content_definition': STORED_HEAT_DEFINITION_03,
                       'quadratic_functional_definition': FUNCTIONAL_DEFINITION_03,
                       'save_fields': doc.si['results']['save_fields']})
        results_common.add_depth_totals(result, rect_geometry_03(doc)[2])
        results_common.dumps_summary(result)            # finite JSON only
        return result

    def _summary(self, arrays):
        return self._summary_03(arrays)

    def summary(self):
        return self._summary(self._raw_arrays())

    def save(self, outdir):
        """Fresh output only; summary last, known-owned cleanup, no crash rollback.

        Caller must exclude external writers until save/cleanup returns. Reuses
        the shared Windows/POSIX ownership implementation, including required
        file identity checks and native-handle lifetime handling.
        """
        owned = _OwnedOutput(outdir)
        try:
            owned.write('.incomplete', lambda f: f.write(b'incomplete transient heat result\n'))
            arrays = self._raw_arrays()
            summary = self._summary(arrays)
            encoded = results_common.dumps_summary(summary).encode('utf-8')
            model = model_bytes_03(self.doc)
            extra = dict(metadata_json=np.asarray(results_common.metadata_json(summary)))
            log = ('\n'.join(self.log)+'\n').encode('utf-8')
            owned.write('model.json', lambda f: f.write(model))
            owned.write('log.txt', lambda f: f.write(log))
            if summary['save_fields']:
                arrays.update(result_format=np.asarray(self.result_format), field_layout=np.asarray(self.field_layout),
                              **extra)
                if any(a.dtype.hasobject for a in arrays.values()):
                    raise ValueError('transient raw arrays must not contain Python objects')
                owned.write('fields.npz', lambda f: np.savez_compressed(f, **arrays))
            owned.write('summary.json', lambda f: f.write(encoded))
            owned.finish()
        except BaseException:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def run_transient_thermal(doc, verbose=True, *, mesh_limits=None):
    """Validate a document snapshot and call the existing transient engine once."""
    from .transient_regions import is_transient_region_thermal, run_transient_region_thermal
    if is_transient_region_thermal(doc.data):
        return run_transient_region_thermal(doc, verbose=verbose, mesh_limits=mesh_limits)
    from galerkin import rectangle_mesh
    from galerkin.transient_heat import solve_transient_heat
    doc.validate()
    given, doc = doc, doc.copy()
    doc.validate()
    name, p = doc.sole_physics()
    if p['type'] != PHYSICS:
        raise DocumentError(f'expected {PHYSICS}')
    started = time.perf_counter()
    # the mesh subtracts the converted corners (views.LENGTH_FORMULAS); numpy scalars, as always
    grid = views.rectangle_mesh(doc, 'corners')
    mesh = rectangle_mesh(*np.asarray(grid.lengths), *grid.subdivisions)
    mesh.nodes += np.array(grid.origin)
    inputs = transient_solver_inputs(doc, mesh)
    mesh_seconds = time.perf_counter()-started
    started = time.perf_counter()
    try:
        solution = solve_transient_heat(mesh, **views.galerkin_heat_arguments(inputs))
    except (ValueError, RuntimeError) as exc:
        raise ValueError(f'physics.{name} ({PHYSICS}): {exc}') from exc
    solve_seconds = time.perf_counter()-started
    from . import convection_corner
    convection_corner.flag(doc, mesh, views.galerkin_heat_arguments(inputs), solution.temperature)
    printed = (doc.summary(), f'transient heat: {len(solution.time)} requested times; full histories retained')
    if has_natural_conditions_03(p):
        printed += (f'boundary layout {V2_03[1]}: per-step outward_prescribed_heat_rate_per_depth and '
                    'outward_convective_heat_rate_per_depth; inward_heat_flux and convection are constant',)
    entry = next(iter(doc.si['physics'].values()))
    add_range_note((given, doc), entry, solution.time, solution.temperature, mesh.nodes, mesh.triangles,
                   entry['thermal_conductivity'] / entry['volumetric_heat_capacity'])
    add_time_note((given, doc), entry, solution.time, solution.temperature, mesh.nodes,
                  entry['thermal_conductivity'] / entry['volumetric_heat_capacity'], solution.prescribed_node_ids)
    log = tuple(log_lines_03(doc, printed))
    result = TransientThermalRunResult(doc, solution, {'mesh': mesh_seconds, 'solve': solve_seconds}, log)
    result.summary()  # reject malformed/nonfinite results even when no save is requested
    if verbose:
        print('\n'.join(printed))
    return result


def _validate(doc):
    """Format 0.3 rectangles, regions and axisymmetric regions. A format 0.2 heat document is
    refused by name; a homogeneous version 1 rectangle compiles to the flat form (D-1)."""
    from .thermal_regions import refuse_format_02 as refuse_regions_02
    from .transient_regions import is_transient_region_thermal, validate_transient_region_thermal_03
    if doc.si is not None:
        if is_transient_region_thermal(doc.data):
            validate_transient_region_thermal_03(doc)
            return
        validate_transient_rectangle_03(doc)
        return
    if is_transient_region_thermal(doc.data):
        refuse_regions_02()
    refuse_format_02(doc, 'thermal_transient2d')


def _accepts_mesh_limits(data):
    """Region documents take mesh limits (simcase.mesh_limits); rectangle documents do not."""
    from .transient_regions import is_transient_region_thermal
    return is_transient_region_thermal(data)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name='thermal.transient2d', types=frozenset({PHYSICS}), precedence=20,
    validate=_validate, run=run_transient_thermal, summary=transient_thermal_summary,
    result_types=(TransientThermalRunResult,), fresh_output=True,
    stage_refusal='{stage} is an EM 2D stage; use run(document) for thermal.transient2d',
    accepts_mesh_limits=_accepts_mesh_limits, slots=heat_slots(PHYSICS, transient=True), forms_03=FORMS_03))
