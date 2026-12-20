# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit SI, isolated same-mesh steady heat then thermoelastic mechanics, and their gap coupling.

No persistence, unit conversion, source authentication, or thermodynamic coupling.
Import this submodule explicitly; existing component APIs remain unchanged.
Quantities are keyword-only registry names in SI units (the units convention of the
galerkin step); a str for a quantity raises TypeError. The manifest's keys are
registry names (schema ``galerkin-steady-thermoelasticity-v2``).
"""
from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType, SimpleNamespace
import json
import numbers
import numpy as np

from .mesh import Mesh
from .core.checks import real_array, real_scalar, refuse_live
from .coupling import Field, OneWayChain, transfer
from ._thermal_mechanical_common import check_mesh_unchanged, dirichlet_supports, isolated_mesh, mesh_state
from .materials import is_per_region, region_property
from .thermal import solve_steady_heat_outward
from .thermoelasticity import freeze_temperature, solve_thermoelasticity
from ._public import ResultSurface, refuse_text
from ._gap_coupling import GapEdges

__all__ = ["WorkflowStageError", "SteadyThermoelasticResult", "solve_steady_thermoelasticity",
           "GapCouplingError", "GapCoupledThermoelasticResult", "solve_gap_coupled_thermoelasticity"]

#: the manifest schema; v2 (the galerkin step, L2 commit 8) writes registry names where v1 wrote
#: unit-suffixed keys (conductivity_w_mk, young_modulus_pa, ...) and drops the units= argument
SCHEMA = 'galerkin-steady-thermoelasticity-v2'
#: the canonical unit of each quantity the manifest's inputs name (node_coordinates: the mesh
#: its 'mesh' section hashes)
INPUT_UNITS = MappingProxyType({
    'node_coordinates': 'm', 'thermal_conductivity': 'W/(m K)', 'youngs_modulus': 'Pa', 'poisson_ratio': '1',
    'linear_expansion_coefficient': '1/K', 'stress_free_temperature': 'K', 'prescribed_temperature': 'K',
    'prescribed_displacement': 'm', 'heat_source_density': 'W/m^3', 'body_force_density': 'N/m^3'})


class WorkflowStageError(ValueError):
    """Failure of input, heat, transfer, mechanics, or manifest; cause retained."""
    def __init__(self, stage, message):
        self.stage = stage
        super().__init__(f"steady thermoelasticity [{stage}]: {message}")


def _stage_error(stage, exc):
    return WorkflowStageError(stage, str(exc))


def _material(mesh, value, name, **bounds):
    """Validated scalar float, or a {region name: float} dict (sorted keys)."""
    if is_per_region(value):
        region_property(mesh, value, name, **bounds)
        return {str(k): float(value[k]) for k in sorted(value)}
    return real_scalar(value, name)


def _input_record(value):
    if callable(value):
        return {'kind': 'callable', 'origin': 'caller_provided', 'fingerprinted': False}
    if isinstance(value, dict):
        return {'kind': 'per_region', 'value': dict(value)}
    return {'kind': 'constant', 'value': np.asarray(value).tolist()}


@dataclass(frozen=True)
class SteadyThermoelasticResult(ResultSurface):
    """Aggregate at return time; component arrays/owned mesh remain mutable.

    temperature_snapshot and canonical manifest JSON are immutable copies.
    There is no post-return certification of mutable component results.
    Its fields are objects (``.units`` is empty); ``heat.units`` and ``mechanics.units``
    give the units of the stage results.
    """
    UNITS = MappingProxyType({})
    BASIS = "planar"

    reference_mesh: Mesh
    heat: object
    temperature_snapshot: object
    mechanics: object
    manifest_json: str = field(repr=False)

    @property
    def manifest(self):
        """Return a fresh dictionary; editing it cannot change canonical JSON."""
        return json.loads(self.manifest_json)


def _checked_inputs(mesh, thermal_conductivity, prescribed_temperature, heat_source, youngs_modulus,
                    poisson_ratio, plane, linear_expansion_coefficient, stress_free_temperature,
                    prescribed_displacement, body_force):
    """The input stage: the owned mesh, its state, the checked materials and supports, the manifest inputs."""
    owned = isolated_mesh(mesh)
    state = mesh_state(owned)
    k = _material(owned, thermal_conductivity, 'thermal_conductivity', positive=True)
    e = _material(owned, youngs_modulus, 'youngs_modulus', positive=True)
    nu = _material(owned, poisson_ratio, 'poisson_ratio', lower=-1., upper=.5)
    alpha = _material(owned, linear_expansion_coefficient, 'linear_expansion_coefficient')
    tref = real_scalar(stress_free_temperature, 'stress_free_temperature')
    scalars = [v for v in (k, e) if not isinstance(v, dict)]
    if (any(v <= 0 for v in scalars) or (not isinstance(nu, dict) and not -1 < nu < .5)
            or tref < 0 or plane not in ('stress', 'strain')):
        raise ValueError('require thermal_conductivity > 0, youngs_modulus > 0, -1 < poisson_ratio < 0.5, '
                         "stress_free_temperature >= 0 K and plane 'stress' or 'strain'")
    heat_bc = dirichlet_supports(prescribed_temperature)
    mechanical_bc = dirichlet_supports(prescribed_displacement, vector=True)
    source = (heat_source if callable(heat_source)
              else _material(owned, heat_source, 'heat_source_density'))
    body = body_force if callable(body_force) else real_array(body_force, 'body_force_density')
    if not callable(body) and body.shape != (2,):
        raise ValueError('constant body_force_density must have shape (2,)')
    # Capture configuration before external callbacks can mutate caller inputs.
    inputs = {'materials': {'thermal_conductivity': k, 'youngs_modulus': e,
                           'poisson_ratio': nu, 'linear_expansion_coefficient': alpha,
                           'stress_free_temperature': tref, 'plane': plane},
              'prescribed_temperature': [[i, v] for i, v in sorted(heat_bc.items())],
              'prescribed_displacement': [[i, c, v] for (i, c), v in sorted(mechanical_bc.items())],
              'heat_source_density': _input_record(source), 'body_force_density': _input_record(body)}
    return SimpleNamespace(owned=owned, state=state, k=k, e=e, nu=nu, alpha=alpha, tref=tref,
                           heat_bc=heat_bc, mechanical_bc=mechanical_bc, source=source, body=body,
                           inputs=inputs)


def _transferred_temperature(owned, state, heat):
    """The transfer stage: the checked nodal Kelvin field of heat, frozen for mechanics."""
    raw = np.asarray(heat.temperature)
    if raw.shape != (len(owned.nodes),):
        raise ValueError(f'heat temperature must have shape ({len(owned.nodes)},), got {raw.shape}')
    if raw.dtype.kind not in 'iuf':
        raise ValueError('heat temperature must be a real numeric nodal array')
    invalid = np.flatnonzero(~np.isfinite(raw))
    if len(invalid):
        node = int(invalid[0])
        raise ValueError(f'nonfinite temperature transfer at node {node}: {raw[node]} K')
    with np.errstate(over='ignore', invalid='ignore'):
        temperature = np.array(raw, dtype=float, copy=True)
    invalid = np.flatnonzero(~np.isfinite(temperature))
    if len(invalid):
        raise ValueError(f'temperature transfer exceeds finite numeric range at node {int(invalid[0])}')
    minimum_node = int(np.argmin(temperature))
    if temperature[minimum_node] < 0:
        raise ValueError(f'temperature transfer requires nonnegative Kelvin; minimum {temperature[minimum_node]} K at node {minimum_node}')
    check_mesh_unchanged(owned, state)
    # Same-mesh identity transfer of the nodal Kelvin field; the snapshot
    # below adds its immutable fingerprinted form for mechanics.
    nodal = transfer(Field(owned, temperature, location='node', unit='K',
                           name='heat temperature'), owned)
    snapshot = freeze_temperature(owned, temperature=nodal.values)
    if not np.array_equal(snapshot.temperature, temperature):
        raise ValueError('temperature transfer did not preserve exact nodal values')
    return snapshot


#: the quantity parameters of solve_steady_thermoelasticity, refused as text (SI numbers only)
_QUANTITIES = ('thermal_conductivity', 'prescribed_temperature', 'heat_source_density', 'youngs_modulus',
               'poisson_ratio', 'linear_expansion_coefficient', 'stress_free_temperature', 'prescribed_displacement',
               'body_force_density')


def solve_steady_thermoelasticity(mesh, *, thermal_conductivity, prescribed_temperature,
                                 heat_source_density=None, youngs_modulus, poisson_ratio,
                                 plane, linear_expansion_coefficient, stress_free_temperature,
                                 prescribed_displacement, body_force_density=None, motion=None):
    """Run existing heat/freeze/mechanics APIs on one isolated SI reference mesh.

    SI only, no conversion or inference. Constant thermal_conductivity W/(m K),
    youngs_modulus Pa, poisson_ratio, signed linear_expansion_coefficient 1/K,
    nonnegative stress_free_temperature K. thermal_conductivity, youngs_modulus,
    poisson_ratio, linear_expansion_coefficient and a constant heat_source_density
    (W/m^3) may each be {region name: value} over mesh.region_names (piecewise
    constant; docs/packages/galerkin/multimaterial.md). heat_source_density=None is
    no source. Heat uses prescribed_temperature + insulation. Mechanics uses the
    component prescribed_displacement and zero total natural traction;
    body_force_density None (no body force), a constant (2,) or a callable, N/m^3.
    See the complete EN/KO guide.
    motion=galerkin.shape.MeshMotion(design_velocity=W, t=t) solves on the nodes X0 +
    t*W, solving the heat stage again on the moving mesh, and every heat and
    mechanics result carries the derivative with respect to the JAX or PyTorch
    scalar t (docs/packages/galerkin/shape_derivative.md).
    """
    for name, value in zip(_QUANTITIES, (thermal_conductivity, prescribed_temperature, heat_source_density,
                                         youngs_modulus, poisson_ratio, linear_expansion_coefficient,
                                         stress_free_temperature, prescribed_displacement, body_force_density)):
        refuse_text(name, value)
    heat_source = 0.0 if heat_source_density is None else heat_source_density
    body_force = (0., 0.) if body_force_density is None else body_force_density
    if motion is not None:
        from ._moving import solve_steady_thermoelasticity_moving
        return solve_steady_thermoelasticity_moving(
            mesh, motion, thermal_conductivity=thermal_conductivity, prescribed_temperature=prescribed_temperature,
            heat_source_density=heat_source, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
            plane=plane, linear_expansion_coefficient=linear_expansion_coefficient,
            stress_free_temperature=stress_free_temperature, prescribed_displacement=prescribed_displacement,
            body_force_density=body_force)
    chain = OneWayChain(_stage_error)
    with chain.stage('input'):
        checked = _checked_inputs(mesh, thermal_conductivity, prescribed_temperature, heat_source, youngs_modulus,
                                  poisson_ratio, plane, linear_expansion_coefficient, stress_free_temperature,
                                  prescribed_displacement, body_force)
        owned, state, k, e, nu, alpha, tref = (checked.owned, checked.state, checked.k, checked.e, checked.nu,
                                               checked.alpha, checked.tref)
        heat_bc, mechanical_bc, source, body, inputs = (checked.heat_bc, checked.mechanical_bc, checked.source,
                                                        checked.body, checked.inputs)
    with chain.stage('heat'):
        heat = solve_steady_heat_outward(owned, conductivity=k, dirichlet=heat_bc, heat_source=source)
        # The mechanical stage computes with NumPy; a live heat input would lose its derivative.
        refuse_live(heat.temperature, "solve_steady_thermoelasticity heat inputs")
        check_mesh_unchanged(owned, state)
    with chain.stage('transfer'):
        snapshot = _transferred_temperature(owned, state, heat)
    with chain.stage('mechanics'):
        mechanics = solve_thermoelasticity(owned, snapshot, stress_free_temperature=tref,
            linear_expansion_coefficient=alpha, youngs_modulus=e, poisson_ratio=nu, plane=plane,
            prescribed_displacement=mechanical_bc, body_force_density=body)
        check_mesh_unchanged(owned, state)
    with chain.stage('manifest'):
        manifest = {'schema': SCHEMA,
            'units': {**INPUT_UNITS, **heat.units, **mechanics.units}, 'inputs': inputs,
            'mesh': {'nodes': len(owned.nodes), 'triangles': len(owned.triangles),
                     'mesh_hash': snapshot.mesh_hash,
                     'boundary': {k: v.tolist() for k, v in state[2].items()},
                     'boundary_edges': {k: v.tolist() for k, v in state[3].items()},
                     'regions': None if state[4] is None else state[4].tolist(), 'region_names': state[5]},
            'transfer': {'policy': 'same_mesh_exact_nodal_P1_copy', 'schema_version': snapshot.schema_version,
                         'temperature_hash': snapshot.temperature_hash, 'snapshot_hash': snapshot.snapshot_hash},
            'stages': {stage: 'completed' for stage in chain.completed if stage != 'input'},
            'origin': 'workflow_owned_heat_call', 'authentication': 'not_certified',
            'callback_policy': 'caller_provided_unfingerprinted',
            'post_return_integrity': 'not_certified_mutable_component_results'}
        encoded = json.dumps(manifest, sort_keys=True, separators=(',', ':'), allow_nan=False)
    return SteadyThermoelasticResult(owned, heat, snapshot, mechanics, encoded)


class GapCouplingError(RuntimeError):
    """The gap-coupled fixed point did not give a result.

    ``reason`` is "iteration_limit", "gap_closed" or "nonfinite". ``history`` holds one
    record per iteration (iteration, max_increment m, relative_residual, min_gap m);
    ``last_heat`` and ``last_mechanics`` are the stage results of the last iteration run.
    """
    def __init__(self, reason, message, history, last_heat=None, last_mechanics=None):
        self.reason = reason
        self.history = tuple(history)
        self.last_heat = last_heat
        self.last_mechanics = last_mechanics
        super().__init__(f"gap-coupled thermoelasticity [{reason}]: {message}")


@dataclass(frozen=True)
class GapCoupledThermoelasticResult(ResultSurface):
    """The converged iteration of solve_gap_coupled_thermoelasticity.

    heat and mechanics are the stage results of the converged iteration (heat solved with
    the gap of the iteration before it). gap_nodes is (E, 2) node indices of the gap edges
    of every tag in tag order; gap (E, 2) is the gap at each edge's endpoints and
    heat_transfer_coefficient (E,) the coefficient of each edge, k_gas over the mean of its
    endpoint gaps, for the gap the converged mechanics gives. gap_increments (m) and
    relative_residuals hold one value per iteration.
    """
    UNITS = MappingProxyType({'gap': 'm', 'heat_transfer_coefficient': 'W/(m^2 K)', 'gap_increments': 'm',
                              'relative_residuals': '1'})
    BASIS = "planar"

    reference_mesh: Mesh
    heat: object
    temperature_snapshot: object
    mechanics: object
    gap_nodes: np.ndarray
    gap: np.ndarray
    heat_transfer_coefficient: np.ndarray
    iterations: int
    gap_increments: tuple
    relative_residuals: tuple


def _gap_tags(owned, gap_conductance, heat_bc):
    if not isinstance(gap_conductance, Mapping) or not gap_conductance:
        raise ValueError('gap_conductance must be a nonempty mapping {tag: (gas thermal conductivity W/(m K), '
                         'initial gap m, wall temperature K)}')
    sides = []
    for tag, value in gap_conductance.items():
        if not isinstance(tag, str) or tag not in owned.boundary_edges or not len(owned.boundary_edges[tag]):
            raise ValueError(f'gap_conductance tag {tag!r} is not a nonempty tag of mesh.boundary_edges')
        if not isinstance(value, (tuple, list)) or len(value) != 3:
            raise ValueError(f'gap_conductance[{tag!r}] must be (gas thermal conductivity, initial gap, wall temperature)')
        k_gas = real_scalar(value[0], f'gap_conductance[{tag!r}] gas thermal conductivity')
        g0 = real_scalar(value[1], f'gap_conductance[{tag!r}] initial gap')
        wall = real_scalar(value[2], f'gap_conductance[{tag!r}] wall temperature')
        if not (np.isfinite(k_gas) and np.isfinite(g0) and np.isfinite(wall)) or k_gas < 0 or g0 <= 0 or wall < 0:
            raise ValueError(f'gap_conductance[{tag!r}] requires gas thermal conductivity >= 0, initial gap > 0 m '
                             'and wall temperature >= 0 K, all finite')
        side = GapEdges(owned, tag, k_gas, g0, wall)
        shared = sorted(set(side.edges.ravel().tolist()) & set(heat_bc))
        if shared:
            raise ValueError(f'gap_conductance tag {tag!r} has prescribed temperature at node {shared[0]}')
        sides.append(side)
    seen = set()
    for side in sides:
        for a, b in side.edges:
            key = frozenset((int(a), int(b)))
            if key in seen:
                raise ValueError(f'gap_conductance edge ({a}, {b}) is in more than one tag')
            seen.add(key)
    return sides


def _iteration_controls(relaxation_factor, relative_tolerance, iteration_limit):
    omega = real_scalar(relaxation_factor, 'relaxation_factor')
    rtol = real_scalar(relative_tolerance, 'relative_tolerance')
    if not 0 < omega <= 1:
        raise ValueError('relaxation_factor must satisfy 0 < relaxation_factor <= 1')
    if not 0 < rtol < 1:
        raise ValueError('relative_tolerance must satisfy 0 < relative_tolerance < 1')
    if isinstance(iteration_limit, (bool, np.bool_)) or not isinstance(iteration_limit, numbers.Integral) \
            or iteration_limit < 1:
        raise ValueError('iteration_limit must be a positive integer')
    return omega, rtol, int(iteration_limit)


def solve_gap_coupled_thermoelasticity(mesh, *, thermal_conductivity, prescribed_temperature,
                                       heat_source_density=None, youngs_modulus, poisson_ratio, plane,
                                       linear_expansion_coefficient, stress_free_temperature,
                                       prescribed_displacement, body_force_density=None, gap_conductance,
                                       relaxation_factor=1.0, relative_tolerance=1e-10, iteration_limit=100):
    """Steady heat and thermoelasticity coupled both ways through a gas gap to a rigid wall.

    Every keyword of solve_steady_thermoelasticity (except motion) has its meaning there.
    gap_conductance maps boundary_edges tags to (gas thermal conductivity W/(m K) >= 0,
    initial gap g0 m > 0, wall temperature K >= 0): those edges face a rigid wall at that
    temperature across a gap g = g0 - u.n at each edge end (u the nodal displacement, n the
    edge's outward unit normal), and lose q.n = h (T - T_wall) with h = k_gas over the mean
    of the edge's two end gaps, constant on the edge.
    No gap edge node may have a prescribed temperature. gap_conductance=None returns
    solve_steady_thermoelasticity's result for the same inputs.

    Fixed point on the endpoint gaps of the gap edges from g0: heat with h(g), mechanics
    with that temperature, the unrelaxed gap g~ = g0 - u.n and its increment d = g~ - g.
    Converged when max|d| <= relative_tolerance * max(g0) and the gap heat residual
    (the heat of T through the gap edges with h(g~) less that with h(g), two-point Gauss
    per edge) is at most relative_tolerance times the largest nodal gap heat. Otherwise
    g += relaxation_factor * d (0 < relaxation_factor <= 1); the residual test needs every
    g~ > 0. Raises GapCouplingError with reason "gap_closed" when a relaxed gap g <= 0
    (no contact model), "nonfinite", or
    "iteration_limit" after iteration_limit heat and mechanics solves. A failing stage
    raises WorkflowStageError naming the stage and iteration.
    See docs/packages/galerkin/thermal_mechanical_workflow.md.
    """
    for name, value in zip(_QUANTITIES, (thermal_conductivity, prescribed_temperature, heat_source_density,
                                         youngs_modulus, poisson_ratio, linear_expansion_coefficient,
                                         stress_free_temperature, prescribed_displacement, body_force_density)):
        refuse_text(name, value)
    for name, value in (('gap_conductance', gap_conductance), ('relaxation_factor', relaxation_factor),
                        ('relative_tolerance', relative_tolerance), ('iteration_limit', iteration_limit)):
        refuse_text(name, value)
    if gap_conductance is None:
        _iteration_controls(relaxation_factor, relative_tolerance, iteration_limit)
        return solve_steady_thermoelasticity(
            mesh, thermal_conductivity=thermal_conductivity, prescribed_temperature=prescribed_temperature,
            heat_source_density=heat_source_density, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
            plane=plane, linear_expansion_coefficient=linear_expansion_coefficient,
            stress_free_temperature=stress_free_temperature, prescribed_displacement=prescribed_displacement,
            body_force_density=body_force_density)
    heat_source = 0.0 if heat_source_density is None else heat_source_density
    body_force = (0., 0.) if body_force_density is None else body_force_density
    with OneWayChain(_stage_error).stage('input'):
        c = _checked_inputs(mesh, thermal_conductivity, prescribed_temperature, heat_source, youngs_modulus,
                            poisson_ratio, plane, linear_expansion_coefficient, stress_free_temperature,
                            prescribed_displacement, body_force)
        sides = _gap_tags(c.owned, gap_conductance, c.heat_bc)
        omega, rtol, limit = _iteration_controls(relaxation_factor, relative_tolerance, iteration_limit)
    owned, state = c.owned, c.state
    num_nodes = len(owned.nodes)
    gap_scale = max(side.initial_gap for side in sides)
    gaps = [np.full((len(side.edges), 2), side.initial_gap) for side in sides]
    history, heat, mechanics = [], None, None
    for iteration in range(1, limit + 1):
        chain = OneWayChain(lambda stage, exc, **context: WorkflowStageError(
            f"{stage}, iteration {context['iteration']}", str(exc)))
        with chain.stage('heat', iteration=iteration):
            convection = {side.tag: (side.coefficient(g), side.wall_temperature) for side, g in zip(sides, gaps)}
            heat = solve_steady_heat_outward(owned, conductivity=c.k, dirichlet=c.heat_bc, heat_source=c.source,
                                             convection=convection)
            refuse_live(heat.temperature, "solve_gap_coupled_thermoelasticity heat inputs")
            check_mesh_unchanged(owned, state)
        with chain.stage('transfer', iteration=iteration):
            snapshot = _transferred_temperature(owned, state, heat)
        with chain.stage('mechanics', iteration=iteration):
            mechanics = solve_thermoelasticity(owned, snapshot, stress_free_temperature=c.tref,
                linear_expansion_coefficient=c.alpha, youngs_modulus=c.e, poisson_ratio=c.nu, plane=plane,
                prescribed_displacement=c.mechanical_bc, body_force_density=c.body)
            check_mesh_unchanged(owned, state)
        displacement = np.asarray(mechanics.displacement, dtype=float)
        temperature = snapshot.temperature
        unrelaxed = [side.gap_of(displacement) for side in sides]
        increment = max(float(np.max(np.abs(u - g))) for u, g in zip(unrelaxed, gaps))
        if not all(np.all(np.isfinite(u)) for u in unrelaxed) or not np.isfinite(increment):
            history.append({'iteration': iteration, 'max_increment': increment, 'relative_residual': np.nan,
                            'min_gap': np.nan})
            raise GapCouplingError('nonfinite', f'nonfinite gap at iteration {iteration}', history, heat, mechanics)
        open_gap = all(np.all(u > 0) for u in unrelaxed)
        relative = np.inf          # h(g~) is undefined where the unrelaxed gap is not positive
        if open_gap:
            residual = np.zeros(num_nodes)
            through = np.zeros(num_nodes)
            for side, u, g in zip(sides, unrelaxed, gaps):
                before = side.nodal_heat(g, temperature, num_nodes)
                residual += side.nodal_heat(u, temperature, num_nodes) - before
                through += before
            scale = float(np.max(np.abs(through)))
            size = float(np.max(np.abs(residual)))
            relative = size / scale if scale > 0 else (0.0 if size == 0 else np.inf)
            if np.isnan(relative):
                history.append({'iteration': iteration, 'max_increment': increment, 'relative_residual': relative,
                                'min_gap': min(float(np.min(u)) for u in unrelaxed)})
                raise GapCouplingError('nonfinite', f'nonfinite heat residual at iteration {iteration}',
                                       history, heat, mechanics)
        history.append({'iteration': iteration, 'max_increment': increment, 'relative_residual': relative,
                        'min_gap': min(float(np.min(u)) for u in unrelaxed)})
        if open_gap and increment <= rtol * gap_scale and relative <= rtol:
            final = np.concatenate(unrelaxed)
            coefficient = np.concatenate([side.gas_conductivity / side.edge_gap(u) for side, u in zip(sides, unrelaxed)])
            return GapCoupledThermoelasticResult(
                owned, heat, snapshot, mechanics, np.concatenate([side.edges for side in sides]), final,
                coefficient, iteration, tuple(r['max_increment'] for r in history),
                tuple(r['relative_residual'] for r in history))
        gaps = [g + omega * (u - g) for u, g in zip(unrelaxed, gaps)]
        smallest = min(float(np.min(g)) for g in gaps)
        if smallest <= 0:
            raise GapCouplingError('gap_closed', f'the gap closed at iteration {iteration} (minimum relaxed gap '
                                   f'{smallest} m); contact is not modelled', history, heat, mechanics)
    raise GapCouplingError('iteration_limit', f'not converged after {limit} iterations (last max increment '
                           f"{history[-1]['max_increment']} m, relative residual "
                           f"{history[-1]['relative_residual']})", history, heat, mechanics)
