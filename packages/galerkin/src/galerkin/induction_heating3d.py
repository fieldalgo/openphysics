# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D induction heating: the element loss of a 3D eddy-current solve as the heat source of a 3D heat solve.

``induction_loss_density_3d`` turns a ``galerkin.eddy_current3d`` result and its port drive into the time-averaged
induced loss of every tetrahedron, q_t = 1/2 sigma_t int_t |E_h|^2 dV / V_t (W/m^3), from the exact Whitney mass
of the solve: sum_t q_t V_t is 1/2 Re(e^H M_sigma e) to rounding. ``solve_steady_induction_heat_3d`` hands it to
``galerkin.thermal3d.solve_steady_heat_3d`` on the same tetrahedra (one way, nothing interpolated), and
``solve_steady_temperature_induction_heat_3d`` iterates sigma(T) by relaxed Picard steps, as
``galerkin.steady_joule_heat3d`` does for the DC case. The winding resistance of stranded coils is outside the
mesh and is not part of the source. Port phasors are in the public exp(-i omega t) convention; the loss is real and
does not depend on it. See docs/packages/galerkin/induction_heating_3d.md. NumPy and SciPy only.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from ._conventions import to_kernel, to_public
from ._public import ResultSurface, refuse_text
from ._tetra_materials import refuse_live_3d, refuse_tensor
from .core import kernels
from .core.checks import finite_scalar, one_of, positive_integer, positive_real, readonly_copy, real_array
from .core.materials import evaluate_conductivity
from .core.tets import tet_gradients as _tet_gradients
from .eddy_current3d import EddyCurrent3DResult, electric_field_at_centroids, port_coefficients, solve_eddy_current_3d
from .mesh3d import Mesh3D
from .temperature_joule_heating import ConductivityModel, JouleConvergenceError
from .thermal3d import SteadyHeat3DResult, solve_steady_heat_3d

__all__ = ["InductionConvergenceError", "SteadyInductionHeat3DResult", "SteadyInductionIteration3D",
           "SteadyTemperatureInductionHeat3DResult", "induction_current_density_3d", "induction_flux_density_3d",
           "induction_loss_density_3d",
           "induction_port_impedance_3d", "solve_steady_induction_heat_3d", "solve_steady_temperature_induction_heat_3d"]

_UNITS = {"loss_density": "W/m^3", "induced_power": "W", "region_power": "W", "generated_heat_rate": "W",
          "outward_heat_rate": "W"}


@dataclass(frozen=True, eq=False)
class SteadyInductionHeat3DResult(ResultSurface):
    """One-way 3D induction heating.

    ``eddy_current`` is the EddyCurrent3DResult passed in (not copied) and ``thermal`` the SteadyHeat3DResult of
    the heat solve. loss_density (T,) W/m^3 (read-only) is the heat source; induced_power its volume integral and
    region_power {region name: W} its part in each named region (W). generated_heat_rate is the heat the thermal
    stage received and outward_heat_rate the heat leaving through Dirichlet, flux and convection boundaries (W);
    in a steady state both equal induced_power.
    """
    eddy_current: EddyCurrent3DResult
    thermal: SteadyHeat3DResult
    loss_density: np.ndarray
    induced_power: float
    region_power: Mapping
    generated_heat_rate: float
    outward_heat_rate: float

    BASIS = "3d"
    PER_DEPTH_KIND = "heat rates"
    UNITS = MappingProxyType(dict(_UNITS))


@dataclass(frozen=True)
class SteadyInductionIteration3D(ResultSurface):
    """One Picard iteration, judged at the temperature T_i it starts from: iteration_count (1-based),
    temperature_change max |H(T_i) - T_i| (K), relative_electrical_conductivity_change max
    |sigma(H) - sigma(T_i)| / max(sigma(H), sigma(T_i)) over conducting tetrahedra, minimum_temperature and
    maximum_temperature of H(T_i) (K), induced_power at sigma(T_i) (W)."""
    iteration_count: int
    temperature_change: float
    relative_electrical_conductivity_change: float
    minimum_temperature: float
    maximum_temperature: float
    induced_power: float

    BASIS = "3d"
    UNITS = MappingProxyType({
        "iteration_count": "1", "temperature_change": "K", "relative_electrical_conductivity_change": "1",
        "minimum_temperature": "K", "maximum_temperature": "K", "induced_power": "W"})


@dataclass(frozen=True, eq=False)
class SteadyTemperatureInductionHeat3DResult(ResultSurface):
    """The converged state: ``eddy_current`` at sigma(T_i), ``thermal`` = H(T_i) heated by its loss_density (T,)
    W/m^3, induced_power and region_power (W), ``evaluation_temperature`` T_i (N,) K (read-only), and
    ``history`` the SteadyInductionIteration3D records in order."""
    eddy_current: EddyCurrent3DResult
    thermal: SteadyHeat3DResult
    loss_density: np.ndarray
    induced_power: float
    region_power: Mapping
    evaluation_temperature: np.ndarray
    history: tuple

    BASIS = "3d"
    UNITS = MappingProxyType({"loss_density": "W/m^3", "induced_power": "W", "region_power": "W",
                              "evaluation_temperature": "K"})


class InductionConvergenceError(JouleConvergenceError):
    """The sigma(T) iteration of solve_steady_temperature_induction_heat_3d failed or reached its limit:
    ``reason``, ``history`` (SteadyInductionIteration3D records) and ``last_temperature`` (K), as
    JouleConvergenceError."""


# -- the loss density ---------------------------------------------------------------------------------------

def _element_conductivity(mesh, value):
    """(T,) sigma >= 0 from a scalar, a (T,) array or {region name: sigma} over every region."""
    refuse_text("electrical_conductivity", value)
    refuse_live_3d(value, "electrical_conductivity")
    if isinstance(value, Mapping):
        names = list(mesh.region_names or ())
        if mesh.regions is None or set(value) != set(names):
            raise ValueError("electrical_conductivity by region must name every mesh.region_names entry exactly")
        sigma = np.empty(mesh.num_tets)
        regions = np.asarray(mesh.regions)
        for i, name in enumerate(names):
            sigma[regions == i] = finite_scalar(value[name], f"electrical_conductivity[{name!r}]")
    else:
        sigma = real_array(value, "electrical_conductivity").astype(float)
        if sigma.ndim == 0:
            sigma = np.full(mesh.num_tets, float(sigma))
        if sigma.shape != (mesh.num_tets,):
            raise ValueError(f"electrical_conductivity must be a scalar, ({mesh.num_tets},) or a region table")
    if not np.all(np.isfinite(sigma)) or np.any(sigma < 0):
        raise ValueError("electrical_conductivity must be finite and >= 0")
    return sigma


def _drive(result, current, electric_potential, columns_of=None):
    """Edge dofs e (E,) complex, exp(+j omega t), of the field the port drive selects; with ``columns_of``
    (an array whose last axis is the result's excitation columns), the same superposition of that array."""
    field = result.electric_field if columns_of is None else columns_of
    for name, value in (("current", current), ("electric_potential", electric_potential)):
        refuse_text(name, value)
        refuse_live_3d(value, name)
    columns = result.electric_field.shape[1]
    ports = result.impedance.shape[0]
    if current is None and electric_potential is None:
        if columns != 1:
            raise ValueError(f"the eddy-current result has {columns} excitation columns: give current or "
                             f"electric_potential for its {ports} ports")
        return field[..., 0]
    if current is not None and electric_potential is not None:
        raise ValueError("give at most one of current and electric_potential")
    if ports == 0:
        raise ValueError("the eddy-current result has no ports to drive")
    name, value = ("current", current) if current is not None else ("electric_potential", electric_potential)
    phasors = np.asarray(value)
    if phasors.dtype.kind not in "biufc":
        raise ValueError(f"{name} must be numbers, one per port")
    phasors = np.atleast_1d(phasors).astype(complex)
    if phasors.shape != (ports,) or not np.all(np.isfinite(phasors)):
        raise ValueError(f"{name} must be finite with shape ({ports},): one phasor per port, solid conductors first")
    phasors = to_kernel(phasors)
    weights = port_coefficients(result, **({"currents": phasors} if name == "current" else {"voltages": phasors}))
    return field[..., :ports] @ weights


def _loss(result, sigma, field):
    """(q (T,), volumes (T,)): q_t = 1/2 sigma_t (Re e_t^T M_t Re e_t + Im e_t^T M_t Im e_t) / V_t, exact."""
    space = result.space
    local = np.asarray(kernels.nedelec3d_mass(space, 1.0))          # (T, 6, 6), signs and V/20 included
    _, volumes = _tet_gradients(result.mesh)
    re, im = field.real[space.tet_edges], field.imag[space.tet_edges]
    energy = np.einsum("ta,tab,tb->t", re, local, re) + np.einsum("ta,tab,tb->t", im, local, im)
    q = 0.5 * sigma * energy / volumes
    q[sigma == 0] = 0.0
    return q, volumes


def _checked_sigma(result, electrical_conductivity):
    sigma = _element_conductivity(result.mesh, electrical_conductivity)
    from .edge3d import assemble_edge_mass_3d
    difference = abs(assemble_edge_mass_3d(result.space, sigma) - result.conductance)
    scale = abs(result.conductance).max() if result.conductance.nnz else 0.0
    if difference.nnz and difference.max() > 1e-12 * max(scale, np.finfo(float).tiny):
        raise ValueError("electrical_conductivity differs from the conductivity of the eddy-current solve")
    return sigma


def induction_loss_density_3d(eddy_current_result, *, electrical_conductivity, current=None, electric_potential=None):
    """Time-averaged induced loss of every tetrahedron, (T,) W/m^3 (read-only).

    eddy_current_result: a ``galerkin.eddy_current3d.EddyCurrent3DResult``. electrical_conductivity: the sigma of
    that solve in S/m (a scalar, one value per tetrahedron, or {region name: sigma} over every region); it is
    checked against the solve's conductivity mass. current (A) or electric_potential (the port voltages, V): one
    phasor per port (solid conductors first, exp(-i omega t)) driving the superposed field through
    ``port_coefficients``; with neither,
    the result must have exactly one excitation column (for example a wall field). q_t is the volume mean of
    1/2 sigma |E_h|^2 on tetrahedron t from the exact Whitney mass, 0 where sigma = 0; sum q_t V_t equals
    1/2 Re(e^H M_sigma e) to rounding. Stranded-coil resistance losses are not included.
    """
    if not isinstance(eddy_current_result, EddyCurrent3DResult):
        raise ValueError("eddy_current_result must be a galerkin.eddy_current3d.EddyCurrent3DResult")
    sigma = _checked_sigma(eddy_current_result, electrical_conductivity)
    q, _ = _loss(eddy_current_result, sigma, _drive(eddy_current_result, current, electric_potential))
    return readonly_copy(q)


def induction_flux_density_3d(eddy_current_result, *, current=None, electric_potential=None):
    """Magnetic flux density of the port drive at every tetrahedron, (T, 3) complex T (read-only), exp(-i omega t).

    eddy_current_result: a ``galerkin.eddy_current3d.EddyCurrent3DResult``. current (A) or electric_potential (the
    port voltages, V): one phasor per port (solid conductors first, exp(-i omega t)), superposed through
    ``port_coefficients`` as in ``induction_loss_density_3d``; with neither, the result must have exactly one
    excitation column. B is the result's per-column ``magnetic_flux_density`` (constant on each tetrahedron) under
    those weights, converted once to the public convention.
    """
    if not isinstance(eddy_current_result, EddyCurrent3DResult):
        raise ValueError("eddy_current_result must be a galerkin.eddy_current3d.EddyCurrent3DResult")
    b = _drive(eddy_current_result, current, electric_potential,
               columns_of=np.asarray(eddy_current_result.magnetic_flux_density))
    return readonly_copy(to_public(b))


def induction_current_density_3d(eddy_current_result, *, electrical_conductivity, current=None,
                                 electric_potential=None):
    """Induced and conduction current density sigma E at every tetrahedron centroid, (T, 3) complex A/m^2
    (read-only), exp(-i omega t).

    eddy_current_result, electrical_conductivity, current and electric_potential as ``induction_loss_density_3d``
    (the conductivity is checked against the solve's). E is the result's per-column field at the centroids
    (``electric_field_at_centroids``) under the port drive; 0 where sigma = 0. A stranded coil's own current is not
    included.
    """
    if not isinstance(eddy_current_result, EddyCurrent3DResult):
        raise ValueError("eddy_current_result must be a galerkin.eddy_current3d.EddyCurrent3DResult")
    sigma = _checked_sigma(eddy_current_result, electrical_conductivity)
    e = _drive(eddy_current_result, current, electric_potential,
               columns_of=np.asarray(electric_field_at_centroids(eddy_current_result)))
    return readonly_copy(to_public(sigma[:, None] * e))


def induction_port_impedance_3d(eddy_current_result):
    """Port impedance matrix (p, p) complex ohm (read-only), exp(-i omega t): R - i omega L.

    eddy_current_result: a ``galerkin.eddy_current3d.EddyCurrent3DResult``; its ``impedance`` (R + j omega L,
    solid conductors first) converted once to the public convention.
    """
    if not isinstance(eddy_current_result, EddyCurrent3DResult):
        raise ValueError("eddy_current_result must be a galerkin.eddy_current3d.EddyCurrent3DResult")
    return readonly_copy(to_public(np.asarray(eddy_current_result.impedance, dtype=complex)))


# -- the coupled solves -------------------------------------------------------------------------------------

def _same_mesh(mesh, other):
    if not isinstance(mesh, Mesh3D):
        raise TypeError("mesh takes a galerkin.Mesh3D")
    if (mesh.num_nodes != other.num_nodes or not np.array_equal(mesh.nodes, other.nodes)
            or not np.array_equal(mesh.tets, other.tets)
            or not np.array_equal(mesh.regions if mesh.regions is not None else [],
                                  other.regions if other.regions is not None else [])):
        raise ValueError("the heat mesh must have the nodes, tetrahedra and regions of the eddy-current mesh "
                         "(only its face tags may differ)")


def _region_power(mesh, power):
    if mesh.regions is None or mesh.region_names is None:
        return MappingProxyType({})
    regions = np.asarray(mesh.regions)
    return MappingProxyType({name: float(np.sum(power[regions == i])) for i, name in enumerate(mesh.region_names)})


def _agree(actual, expected, name, scale):
    if not (np.isfinite(actual) and np.isfinite(expected)):
        raise ValueError(f"{name} must be finite")
    if abs(actual - expected) > 1e-10 * max(abs(expected), scale, np.finfo(float).tiny):
        raise ValueError(f"{name} disagrees with the integrated induced loss")


def _heat(mesh, q, volumes, heat_kw):
    heat = solve_steady_heat_3d(mesh, heat_source_density=q, **heat_kw)
    power = float(np.sum(q * volumes))
    generated = float(np.sum(heat.generated_heat_rate))
    _agree(generated, power, "the generated heat rate", 0.0)
    rates = [-np.asarray(heat.reaction_heat_rate)]
    for extra in (heat.outward_prescribed_heat_rate, heat.outward_convective_heat_rate):
        if extra is not None:
            rates.append(np.asarray(extra))
    outward = float(sum(np.sum(r) for r in rates))
    _agree(outward, generated, "the outward heat rate", float(sum(np.sum(abs(r)) for r in rates)))
    return heat, power, generated, outward


def solve_steady_induction_heat_3d(mesh, *, eddy_current_result, electrical_conductivity, thermal_conductivity,
                                   prescribed_temperature, current=None, electric_potential=None, inward_heat_flux=None,
                                   convection=None, thermal_contact_conductance=None):
    """Heat a body by its 3D eddy-current loss, one way, in SI.

    First solve ``galerkin.eddy_current3d.solve_eddy_current_3d``; pass its result, its electrical_conductivity
    and the port drive (current or electric_potential, as ``induction_loss_density_3d``). mesh: the heat mesh, a Mesh3D with
    the nodes, tetrahedra and regions of the eddy-current mesh and its own face tags; nothing is interpolated.
    thermal_conductivity (W/(m K): a scalar, {region name: k} over every region, or a ThermalConductivityModel),
    prescribed_temperature ({node: K}), inward_heat_flux ({face tag: W/m^2, positive in}), convection
    ({face tag: (h, ambient K)}) and thermal_contact_conductance are ``solve_steady_heat_3d``'s; the heat equation
    is solved on the whole mesh, air and coils included.

    Returns a SteadyInductionHeat3DResult. The solve checks that the heat received equals the integrated loss and
    that the heat leaving the boundary equals it, each to 1e-10 relative. A str for a quantity raises TypeError.
    """
    for name, value in (("electrical_conductivity", electrical_conductivity),
                        ("thermal_conductivity", thermal_conductivity), ("prescribed_temperature", prescribed_temperature),
                        ("current", current), ("electric_potential", electric_potential),
                        ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection), ("thermal_contact_conductance", thermal_contact_conductance)):
        refuse_text(name, value)
    refuse_tensor(thermal_conductivity, "thermal_conductivity", "solve_steady_induction_heat_3d")
    if not isinstance(eddy_current_result, EddyCurrent3DResult):
        raise ValueError("eddy_current_result must be a galerkin.eddy_current3d.EddyCurrent3DResult")
    _same_mesh(mesh, eddy_current_result.mesh)
    sigma = _checked_sigma(eddy_current_result, electrical_conductivity)
    q, volumes = _loss(eddy_current_result, sigma, _drive(eddy_current_result, current, electric_potential))
    q = readonly_copy(q)
    heat_kw = dict(thermal_conductivity=thermal_conductivity, prescribed_temperature=prescribed_temperature,
                   inward_heat_flux=inward_heat_flux, convection=convection,
                   thermal_contact_conductance=thermal_contact_conductance)
    heat, power, generated, outward = _heat(mesh, q, volumes, heat_kw)
    return SteadyInductionHeat3DResult(eddy_current_result, heat, q, power,
                                       _region_power(mesh, np.asarray(q) * volumes), generated, outward)


def _sigma_at(mesh, electrical_conductivity, temperature):
    """(T,) sigma at each tetrahedron's mean nodal temperature; constants >= 0 (0 for air)."""
    if isinstance(electrical_conductivity, Mapping):
        names = list(mesh.region_names or ())
        if mesh.regions is None or set(electrical_conductivity) != set(names):
            raise ValueError("electrical_conductivity by region must name every mesh.region_names entry exactly")
        regions = np.asarray(mesh.regions)
        groups = [(name, regions == i, electrical_conductivity[name]) for i, name in enumerate(names)]
    else:
        groups = [("all", slice(None), electrical_conductivity)]
    sigma = np.empty(mesh.num_tets)
    for name, cells, law in groups:
        if not isinstance(law, ConductivityModel):
            value = finite_scalar(law, f"electrical_conductivity[{name!r}]")
            if value < 0:
                raise ValueError(f"electrical_conductivity[{name!r}] must be >= 0")
            sigma[cells] = value
            continue
        nodal = temperature[mesh.tets[cells]]
        if not nodal.size:
            continue
        lo, hi = law.temperature_range
        if np.any((nodal < lo) | (nodal > hi)):
            raise ValueError(f"material {name!r}: temperature [{nodal.min()}, {nodal.max()}] K outside [{lo}, {hi}] K")
        sigma[cells] = evaluate_conductivity(law, np.sum(nodal / 4., axis=1), name)
    return sigma


def solve_steady_temperature_induction_heat_3d(
        mesh, *, frequency, electrical_conductivity, thermal_conductivity, prescribed_temperature,
        initial_temperature, temperature_tolerance, relative_permeability=1.0, flux_walls=(), conductors=(),
        stranded_coils=(), current=None, electric_potential=None, relative_tolerance=1e-10, iteration_limit=100,
        relaxation_factor=0.5, inward_heat_flux=None, convection=None, heat_mesh=None, solver="direct"):
    """3D induction heating with sigma(T), by relaxed Picard iteration, in SI.

    The eddy-current problem is ``solve_eddy_current_3d``'s on ``mesh`` at ``frequency`` (Hz):
    relative_permeability, flux_walls, conductors, stranded_coils and solver as there, driven by fixed port
    phasors (current or electric_potential, as ``induction_loss_density_3d``). electrical_conductivity is a constant S/m
    (>= 0), a ``ConductivityModel`` or {region name: either} over every region. The heat problem is
    ``solve_steady_heat_3d``'s on ``heat_mesh`` (default ``mesh``; the same nodes, tetrahedra and regions with its
    own face tags): thermal_conductivity, prescribed_temperature, inward_heat_flux and convection.
    initial_temperature (K, a scalar or (N,)) and temperature_tolerance (K) are required.

    Each iteration evaluates sigma at each tetrahedron's mean nodal T_i (inside the model's range), solves the eddy
    currents, the loss density and the heat H(T_i). It stops when max |H - T_i| <= temperature_tolerance +
    relative_tolerance max(|T_i|, |H|) (nodewise) and the relative conductivity change <= relative_tolerance;
    otherwise T_(i+1) = T_i + relaxation_factor (H - T_i). With no ConductivityModel the first iteration is
    returned. Any Exception during an evaluation, and reaching iteration_limit, raise InductionConvergenceError with
    the records so far and the state; the original exception is ``__cause__``.
    """
    for name, value in (("frequency", frequency), ("electrical_conductivity", electrical_conductivity),
                        ("thermal_conductivity", thermal_conductivity),
                        ("prescribed_temperature", prescribed_temperature),
                        ("initial_temperature", initial_temperature), ("temperature_tolerance", temperature_tolerance),
                        ("relative_permeability", relative_permeability), ("current", current),
                        ("electric_potential", electric_potential),
                        ("relative_tolerance", relative_tolerance), ("iteration_limit", iteration_limit),
                        ("relaxation_factor", relaxation_factor), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_text(name, value)
    refuse_tensor(thermal_conductivity, "thermal_conductivity", "solve_steady_temperature_induction_heat_3d")
    one_of(solver, ("direct", "hx-pcg"), "solver")
    if not isinstance(mesh, Mesh3D):
        raise TypeError("mesh takes a galerkin.Mesh3D")
    heat_mesh = mesh if heat_mesh is None else heat_mesh
    if heat_mesh is not mesh:
        _same_mesh(heat_mesh, mesh)
    for name, value in (("frequency", frequency), ("initial_temperature", initial_temperature),
                        ("temperature_tolerance", temperature_tolerance), ("relative_tolerance", relative_tolerance),
                        ("relaxation_factor", relaxation_factor)):
        refuse_live_3d(value, name)
    omega = 2 * np.pi * positive_real(frequency, "frequency")
    atol = positive_real(temperature_tolerance, "temperature_tolerance")
    rtol = positive_real(relative_tolerance, "relative_tolerance")
    limit = positive_integer(iteration_limit, "iteration_limit")
    relax = positive_real(relaxation_factor, "relaxation_factor")
    if relax > 1:
        raise ValueError("relaxation_factor must be in (0, 1]")
    if np.ndim(initial_temperature) == 0:
        state = np.full(mesh.num_nodes, finite_scalar(initial_temperature, "initial_temperature"))
    else:
        state = real_array(initial_temperature, "initial_temperature").astype(float, copy=True)
        if state.shape != (mesh.num_nodes,) or not np.all(np.isfinite(state)):
            raise ValueError("initial_temperature must be a finite scalar or (N,) array in K")
    if not isinstance(prescribed_temperature, Mapping):
        raise ValueError("prescribed_temperature maps node indices to K")
    for node, value in prescribed_temperature.items():
        state[int(node)] = finite_scalar(value, f"prescribed_temperature[{node}]")
    laws = (electrical_conductivity.values() if isinstance(electrical_conductivity, Mapping)
            else (electrical_conductivity,))
    dependent = any(isinstance(law, ConductivityModel) for law in laws)
    eddy_kw = dict(angular_frequency=omega, relative_permeability=relative_permeability, flux_walls=flux_walls,
                   conductors=conductors, stranded_coils=stranded_coils, solver=solver)
    heat_kw = dict(thermal_conductivity=thermal_conductivity, prescribed_temperature=prescribed_temperature,
                   inward_heat_flux=inward_heat_flux, convection=convection)
    history = []
    failed = state
    try:
        for count in range(1, limit + 1):
            failed = state
            sigma = _sigma_at(mesh, electrical_conductivity, state)
            eddy = solve_eddy_current_3d(mesh, electrical_conductivity=sigma, **eddy_kw)
            q, volumes = _loss(eddy, sigma, _drive(eddy, current, electric_potential))
            q = readonly_copy(q)
            heat, power, _, _ = _heat(heat_mesh, q, volumes, heat_kw)
            trial = np.asarray(heat.temperature, dtype=float)
            failed = trial
            sigma_trial = _sigma_at(mesh, electrical_conductivity, trial)
            defect = np.abs(trial - state)
            larger = np.maximum(sigma_trial, sigma)
            conducting = larger > 0
            change = float(np.max(np.abs(sigma_trial - sigma)[conducting] / larger[conducting], initial=0.0))
            history.append(SteadyInductionIteration3D(count, float(defect.max()), change, float(trial.min()),
                                                      float(trial.max()), power))
            converged = (np.all(defect <= atol + rtol * np.maximum(np.abs(state), np.abs(trial))) and change <= rtol)
            if converged or not dependent:
                return SteadyTemperatureInductionHeat3DResult(
                    eddy, heat, q, power, _region_power(mesh, np.asarray(q) * volumes), readonly_copy(state),
                    tuple(history))
            state = state + relax * (trial - state)
            failed = state
    except Exception as exc:
        raise InductionConvergenceError(f"steady 3D induction iteration {len(history) + 1}: {exc}", history,
                                        temperature=failed) from exc
    last = history[-1]
    raise InductionConvergenceError(
        f"steady 3D induction heating did not converge after {limit} iterations (temperature change "
        f"{last.temperature_change:.6g} K, relative conductivity change "
        f"{last.relative_electrical_conductivity_change:.6g})", history, temperature=state)
